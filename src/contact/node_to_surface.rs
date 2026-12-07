//! Node-to-surface penalty contact as ccx does it (node-to-face penalty contact:
//! tiefaccont.f, findsurface.f, gencontelem_n2f.f).
//!
//! Every slave node stands for a part of the slave faces around it. Whenever the contact
//! elements are made, each slave node looks for the master face it lies in front of and
//! gets a contact element with it unless it is too far away.
//!
//! With `*FRICTION` every slave node has a state (what it is displaced by tangentially and
//! what of that it slid), which it keeps whether it has a contact element or not.

use std::cell::{Cell, RefCell};
use std::collections::{HashMap, HashSet};

use super::element::PointState;
use super::master::Master;
use super::node_element::{Friction, NodeContact, Spring};
use super::{ContactElement, IncrementTime, face_nodes, position, projection, surface_faces};
use crate::analysis::ContactElementResult;
use crate::elements::{FaceShape, face_sample};
use crate::material::dot;
use crate::model::{self, Model, NodeId, Step};

/// A face that gives slave nodes their area.
struct SlaveFace {
    /// Its nodes in the order of ccx's contact routines.
    nodes: Vec<NodeId>,
    shape: FaceShape,
    /// The integration points ccx measures its area with.
    points: &'static [([f64; 2], f64)],
}

struct SlaveNode {
    node: NodeId,
    /// The slave faces the node takes area from, with the share of each (ccx `inoels`,
    /// `xnoels`), in the order ccx sums them.
    shares: Vec<(usize, f64)>,
    /// The penetration at the very start of the first step (ccx `springarea(2)`, negative);
    /// ccx takes it off over the first increment and forgets it then.
    initial_penetration: f64,
}

/// A contact element: a slave node and the master face it was found in front of.
struct Element {
    /// Index of its contact pair.
    pair: usize,
    /// Index of the slave node in the pair.
    slave: usize,
    /// Index of the master face in the pair.
    face: usize,
    /// The area the node stands for (ccx `springarea(1)`). A node without slave area gets
    /// one from the master face when the element is first evaluated, and keeps it until the
    /// elements are made anew.
    area: Cell<f64>,
}

/// A contact pair: its master surface, its slave nodes and the faces they take area from.
struct Pair {
    behavior: Spring,
    /// `*FRICTION` of the surface interaction.
    friction: Option<model::Friction>,
    master: Master,
    faces: Vec<SlaveFace>,
    /// The slave nodes in ascending order.
    nodes: Vec<SlaveNode>,
    /// The number of slave nodes of the pairs before this one (ccx `nslavnode`).
    first_node: usize,
}

/// The node-to-surface contact pairs of a model during a step.
pub(crate) struct NodeToSurface {
    pairs: Vec<Pair>,
    /// The contact elements have been made before in this step.
    started: bool,
    /// The contact elements, pair by pair in deck order, then by slave node.
    elements: Vec<Element>,
    /// Per slave node of all pairs, the spring energy of its contact element when the
    /// elements were last evaluated with one at that node, in whatever iteration, attempt,
    /// increment or step that was; zero if there has been none. Kept because ccx prints the
    /// energy of the n-th slave node for the n-th contact element, and never resets it
    /// (nonlingeo.c zeroes `ener` where the first step with contact starts).
    energies: RefCell<Vec<f64>>,
    /// Per slave node of all pairs, the state variables of friction at the start of the
    /// increment (ccx `xstateini`).
    start: Vec<PointState>,
    /// The same when the elements were last evaluated with one at that node (ccx `xstate`).
    /// As in ccx a node keeps its state while it has no contact element, also the one of an
    /// iteration that was not the last of its increment, and takes it up when it gets an
    /// element again.
    states: RefCell<Vec<PointState>>,
    /// Whether the step has had a contact element of a pair with friction (ccx `nasym`).
    unsymmetric: bool,
}

/// What node-to-surface contact keeps per slave node from one step to the next.
#[derive(Debug, Default)]
pub(crate) struct NodeCommitted {
    /// The spring energies, which ccx keeps for the whole job.
    energies: Vec<f64>,
    /// The state variables of friction.
    states: Vec<PointState>,
}

/// ccx tiefaccont.f: the share of a face's area that goes to its node `local`. On faces with
/// midside nodes ccx moves from the shares of a uniform pressure (nothing or less at the
/// corners) to small positive ones, so that no node of a face is left without area.
fn area_share(shape: FaceShape, local: usize) -> f64 {
    match shape {
        FaceShape::Tri3 => 1.0 / 3.0,
        FaceShape::Quad4 => 1.0 / 4.0,
        FaceShape::Tri6 if local < 3 => 1.0 / 999.0,
        FaceShape::Tri6 => 332.0 / 999.0,
        FaceShape::Quad8 if local < 4 => 1.0 / 100.0,
        FaceShape::Quad8 => 24.0 / 100.0,
    }
}

fn corners(shape: FaceShape) -> usize {
    match shape {
        FaceShape::Tri3 | FaceShape::Tri6 => 3,
        FaceShape::Quad4 | FaceShape::Quad8 => 4,
    }
}

/// The face `face` (from 1) of element `id`.
fn slave_face(model: &Model, id: usize, face: usize) -> SlaveFace {
    let element = &model.elements[model.element_index[&id]];
    let spec = &element.kind.spec().faces[face - 1];
    let nodes = face_nodes(element.kind, face);
    SlaveFace {
        nodes: nodes.iter().map(|&n| element.nodes[n]).collect(),
        shape: spec.shape,
        points: spec.points,
    }
}

/// ccx tiefaccont.f for a slave surface of element faces: its faces, and every node of them
/// as a slave node.
fn from_faces(model: &Model, surface: &[(usize, usize)]) -> (Vec<SlaveFace>, Vec<SlaveNode>) {
    let faces: Vec<SlaveFace> = surface
        .iter()
        .map(|&(id, face)| slave_face(model, id, face))
        .collect();
    let mut shares: HashMap<NodeId, Vec<(usize, f64)>> = HashMap::new();
    for (index, face) in faces.iter().enumerate() {
        for (local, &node) in face.nodes.iter().enumerate() {
            let share = area_share(face.shape, local);
            shares.entry(node).or_default().push((index, share));
        }
    }
    (faces, slave_nodes(shares))
}

/// ccx findsurface.f and tiefaccont.f for a slave surface of nodes: the faces of the mesh
/// that belong to one element only and have a slave node among their corners. ccx
/// catalogues the faces by their corners, so a slave node in the middle of an edge takes no
/// area from them.
fn from_nodes(model: &Model, surface: &[NodeId]) -> (Vec<SlaveFace>, Vec<SlaveNode>) {
    let mut ids: Vec<usize> = model.elements.iter().map(|element| element.id).collect();
    ids.sort_unstable();
    // The faces by their sorted corners; one found a second time is inside the mesh.
    let mut external: HashMap<Vec<NodeId>, (usize, usize)> = HashMap::new();
    for &id in &ids {
        let element = &model.elements[model.element_index[&id]];
        for (index, face) in element.kind.spec().faces.iter().enumerate() {
            let mut key: Vec<NodeId> = face.nodes[..corners(face.shape)]
                .iter()
                .map(|&n| element.nodes[n])
                .collect();
            key.sort_unstable();
            if external.remove(&key).is_none() {
                external.insert(key, (id, index + 1));
            }
        }
    }
    // ccx walks the faces by their lowest node, the ones of a node from the last found.
    let mut found: Vec<(Vec<NodeId>, (usize, usize))> = external.into_iter().collect();
    found.sort_by(|(a, face_a), (b, face_b)| a[0].cmp(&b[0]).then(face_b.cmp(face_a)));
    let mut faces = Vec::new();
    let mut shares: HashMap<NodeId, Vec<(usize, f64)>> = HashMap::new();
    let surface_nodes: HashSet<NodeId> = surface.iter().copied().collect();
    for (key, (id, face)) in found {
        let slaves: Vec<NodeId> = key
            .into_iter()
            .filter(|node| surface_nodes.contains(node))
            .collect();
        if slaves.is_empty() {
            continue;
        }
        let face = slave_face(model, id, face);
        for node in slaves {
            let local = face.nodes.iter().position(|&n| n == node).expect("corner");
            let share = area_share(face.shape, local);
            shares.entry(node).or_default().push((faces.len(), share));
        }
        faces.push(face);
    }
    for &node in surface {
        shares.entry(node).or_default();
    }
    (faces, slave_nodes(shares))
}

/// The slave nodes in ascending order; ccx sums the shares of a node from the last found.
fn slave_nodes(shares: HashMap<NodeId, Vec<(usize, f64)>>) -> Vec<SlaveNode> {
    let mut nodes: Vec<SlaveNode> = shares
        .into_iter()
        .map(|(node, mut shares)| {
            shares.reverse();
            SlaveNode {
                node,
                shares,
                initial_penetration: 0.0,
            }
        })
        .collect();
    nodes.sort_unstable_by_key(|slave| slave.node);
    nodes
}

impl NodeToSurface {
    /// The node-to-surface pairs of `model` with their interactions as they hold in `step`
    /// and with what the last step ended with, nothing before the first step.
    pub fn new(model: &Model, step: &Step, committed: NodeCommitted) -> Self {
        let NodeCommitted {
            mut energies,
            mut states,
        } = committed;
        let mut pairs: Vec<Pair> = Vec::new();
        let mut first_node = 0;
        for pair in &model.contact_pairs {
            let interaction = step.surface_interaction(model, pair.interaction);
            let Some(behavior) = interaction.behavior else {
                unreachable!("the reader checks the behaviour of the interaction of a pair");
            };
            // ccx looks for a surface of nodes first, then for one of element faces.
            let (faces, nodes) = match model.node_surfaces.get(&pair.slave) {
                Some(surface) => from_nodes(model, surface),
                None => from_faces(model, &model.surfaces[&pair.slave]),
            };
            let count = nodes.len();
            pairs.push(Pair {
                behavior: Spring::of(behavior),
                friction: interaction.friction,
                master: Master::new(surface_faces(model, &pair.master)),
                faces,
                nodes,
                first_node,
            });
            first_node += count;
        }
        energies.resize(first_node, 0.0);
        states.resize(first_node, PointState::default());
        NodeToSurface {
            pairs,
            started: false,
            elements: Vec::new(),
            energies: RefCell::new(energies),
            start: states.clone(),
            states: RefCell::new(states),
            unsymmetric: false,
        }
    }

    /// What the next step takes over.
    pub fn into_committed(self) -> NodeCommitted {
        NodeCommitted {
            energies: self.energies.into_inner(),
            states: self.states.into_inner(),
        }
    }

    /// Whether the tangent of the step is to be solved as an unsymmetric matrix: as in ccx
    /// from the moment the step has a contact element of a pair with friction, to its end.
    /// From then on ccx also leaves the tangent of every contact element as it is, without
    /// taking the mean with its transpose.
    pub fn unsymmetric(&self) -> bool {
        self.unsymmetric
    }

    /// Starts an attempt of an increment from the displacements `u` of the end of the last
    /// one. ccx keeps a penetration it finds at the very start of the first step, takes it
    /// off in proportion to what is left of the step during the first attempt of the first
    /// increment, and drops it at the start of every other attempt. A `reattempt` after a
    /// cutback starts from the friction state the abandoned attempt started from.
    pub fn start_increment(
        &mut self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
        reattempt: bool,
    ) {
        let first = time.first_step && !self.started;
        self.started = true;
        if reattempt {
            self.states.get_mut().clone_from(&self.start);
        } else {
            self.start.clone_from(self.states.get_mut());
        }
        for slave in self.pairs.iter_mut().flat_map(|pair| &mut pair.nodes) {
            slave.initial_penetration = 0.0;
        }
        self.generate(model, u, time, first);
    }

    /// Makes the contact elements anew at the displacements `u` of an iteration.
    pub fn regenerate(&mut self, model: &Model, u: &[[f64; 3]], time: IncrementTime) {
        self.generate(model, u, time, false);
    }

    /// ccx gencontelem_n2f.f; `first` at the very start of the first step.
    fn generate(&mut self, model: &Model, u: &[[f64; 3]], time: IncrementTime, first: bool) {
        let position = |node: NodeId| position(model, u, node);
        self.elements.clear();
        for (pair_index, pair) in self.pairs.iter_mut().enumerate() {
            let planes = pair.master.planes(position);
            let areas: Vec<f64> = pair
                .faces
                .iter()
                .map(|face| {
                    let nodes: Vec<[f64; 3]> = face.nodes.iter().map(|&n| position(n)).collect();
                    let area = |&(natural, weight): &([f64; 2], f64)| {
                        let normal = face_sample(face.shape, &nodes, natural, 1.0).normal;
                        weight * dot(normal, normal).sqrt()
                    };
                    face.points.iter().map(area).sum()
                })
                .collect();
            for (index, slave) in pair.nodes.iter_mut().enumerate() {
                let area: f64 = slave
                    .shares
                    .iter()
                    .map(|&(face, share)| areas[face] * share)
                    .sum();
                let point = position(slave.node);
                // The tolerance lets structures that fit exactly at their borders be found.
                let Some(triangle) = planes.facing(&pair.master, point, 1e-3 * area.sqrt()) else {
                    continue;
                };
                let master_face = pair.master.triangles[triangle].face;
                let face = &pair.master.faces[master_face];
                let nodes: Vec<[f64; 3]> = face.nodes.iter().map(|&n| position(n)).collect();
                let foot = projection::project(face.shape, &nodes, point);
                let normal = face_sample(face.shape, &nodes, foot.natural, 1.0).normal;
                let apart: [f64; 3] = std::array::from_fn(|i| point[i] - foot.position[i]);
                let mut clearance = dot(apart, normal) / dot(normal, normal).sqrt();
                if first && clearance < 0.0 {
                    slave.initial_penetration = clearance;
                }
                clearance -= slave.initial_penetration * (1.0 - time.end);
                // Beyond this clearance a slave node gets no contact element.
                let reach = match pair.behavior {
                    Spring::Exponential { clearance, .. } => clearance,
                    Spring::Linear { clearance, .. } if area.abs() > 0.0 => clearance * area.sqrt(),
                    Spring::Linear { .. } => 1e-10,
                };
                if clearance > reach {
                    continue;
                }
                self.unsymmetric |= pair.friction.is_some();
                self.elements.push(Element {
                    pair: pair_index,
                    slave: index,
                    face: master_face,
                    area: Cell::new(area),
                });
            }
        }
    }

    /// The number of contact elements.
    pub fn count(&self) -> usize {
        self.elements.len()
    }

    /// The contact elements at the displacements `u`.
    ///
    /// The spring energy in the result of the n-th element is the one ccx prints for it
    /// (printout.f reads `ener` by element number, resultsmech.f stores it by the position
    /// of the slave node): that of the n-th slave node, which is the element's own only
    /// while every slave node before it has an element too.
    pub fn elements(
        &self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
    ) -> Vec<ContactElement> {
        let mut elements: Vec<ContactElement> = self
            .elements
            .iter()
            .map(|element| {
                let pair = &self.pairs[element.pair];
                let slave = &pair.nodes[element.slave];
                let face = &pair.master.faces[element.face];
                let master: Vec<[f64; 3]> = face
                    .nodes
                    .iter()
                    .map(|&node| position(model, u, node))
                    .collect();
                let point = position(model, u, slave.node);
                let slot = pair.first_node + element.slave;
                let friction = pair.friction.map(|friction| Friction {
                    coefficient: friction.coefficient,
                    stick_slope: friction.stick_slope,
                    undeformed: (face.nodes.iter())
                        .chain([&slave.node])
                        .map(|&node| model.node(node).expect("validated node"))
                        .collect(),
                    start: self.start[slot],
                });
                let mut contact = NodeContact {
                    master_shape: face.shape,
                    area: element.area.get(),
                    penetration: slave.initial_penetration * (1.0 - time.end),
                    behavior: pair.behavior,
                    friction,
                };
                contact.area = contact.area_at(&master, point);
                element.area.set(contact.area);
                let state = if self.unsymmetric {
                    contact.unsymmetrized(&master, point)
                } else {
                    contact.state(&master, point)
                };
                ContactElement {
                    nodes: face.nodes.iter().copied().chain([slave.node]).collect(),
                    forces: state.forces,
                    tangent: state.tangent,
                    result: ContactElementResult {
                        slave_node: Some(slave.node),
                        element: 0,
                        face: 0,
                        natural: [0.0; 2],
                        pair: element.pair,
                        position: point,
                        normal: [0.0; 3],
                        area: contact.area,
                        clearance: state.clearance,
                        slip: state.slip,
                        pressure: state.pressure,
                        shear: state.shear,
                        energy: state.energy,
                    },
                    state: state.point,
                }
            })
            .collect();
        let mut energies = self.energies.borrow_mut();
        let mut states = self.states.borrow_mut();
        for (element, evaluated) in self.elements.iter().zip(&elements) {
            let pair = &self.pairs[element.pair];
            let position = pair.first_node + element.slave;
            energies[position] = evaluated.result.energy;
            if pair.friction.is_some() {
                states[position] = evaluated.state;
            }
        }
        for (element, &energy) in elements.iter_mut().zip(energies.iter()) {
            element.result.energy = energy;
        }
        elements
    }
}
