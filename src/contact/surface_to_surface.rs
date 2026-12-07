//! Surface-to-surface penalty contact as ccx does it (face-to-face penalty contact:
//! precontact.c, gencontelem_f2f.f, springforc_f2f.f, springstiff_f2f.f).
//!
//! At the start of an increment every slave face gets integration points that depend on the
//! master faces opposite to it, and each point is paired with a master face: its projection
//! onto the face and the normal there stay as they are for the whole increment. A contact
//! element is one such point with a clearance that is not positive. The elements are made
//! anew in every iteration from the pairing of the increment.
//!
//! Tied surfaces (PRESSURE-OVERCLOSURE=TIED) have an element at every paired point, whatever
//! its clearance, and the element also holds the point in the tangential directions. What it
//! is displaced by tangentially adds up over the increments, so the state of the points at
//! the end of an increment is carried to the points of the next one.
//!
//! With `*FRICTION` on surfaces that are not tied a point sticks the same way until its shear
//! force reaches the friction coefficient times its normal force, and slides from there. A
//! sliding point makes the tangent unsymmetric.

use std::cell::RefCell;

use super::element::{ContactPoint, PointState, Stick};
use super::master::Master;
use super::{
    ContactElement, IncrementTime, SurfaceFace, points, position, projection, state, surface_faces,
    unit,
};
use crate::analysis::ContactElementResult;
use crate::elements::face_sample;
use crate::error::{Error, Result};
use crate::material::dot;
use crate::model::{Model, NodeId, PressureOverclosure, Step};

/// The slave integration points of the last converged increment and their state variables,
/// per contact pair and slave face: what the points of the next increment start from (ccx
/// `pslavsurfold` and `xstate`). Empty before the first increment and where no contact pair
/// has points with a state.
pub(super) type CommittedPoints = Vec<Vec<FacePoints>>;

/// The slave integration points of a slave face, by their natural coordinates, and their
/// state variables.
type FacePoints = Vec<([f64; 2], PointState)>;

/// A slave integration point of the current increment.
struct Point {
    /// Index of its contact pair.
    pair: usize,
    /// Index of its slave face in the pair.
    face: usize,
    natural: [f64; 2],
    pairing: Option<Pairing>,
    /// The state variables at the start of the increment (ccx `xstateini`).
    start: PointState,
}

/// The master face opposite a slave integration point, as found at the start of the
/// increment.
struct Pairing {
    /// Index of the master face in the pair.
    face: usize,
    natural: [f64; 2],
    normal: [f64; 3],
    /// The slave area the point stands for.
    area: f64,
    /// The slave point less its projection in the undeformed model.
    undeformed_apart: [f64; 3],
    /// The penetration at the start of the first step, scaled to the start of the step (ccx
    /// `springarea(2)`); it is taken off in proportion to what is left of the step.
    initial_penetration: f64,
}

/// A contact pair: the faces of its slave surface and its master surface.
struct Pair {
    slope: f64,
    /// PRESSURE-OVERCLOSURE=TIED: every paired point has a contact element.
    tied: bool,
    /// The stick slope of `*FRICTION`.
    stick_slope: Option<f64>,
    /// The friction coefficient of `*FRICTION` on surfaces that are not tied.
    friction_coefficient: Option<f64>,
    slave: Vec<SurfaceFace>,
    master: Master,
}

/// The surface-to-surface contact pairs of a model during a step.
pub(crate) struct SurfaceToSurface {
    pairs: Vec<Pair>,
    committed: CommittedPoints,
    /// The slave integration points of the increment, pair by pair in deck order.
    points: Vec<Point>,
    /// The points that have a contact element, in point order.
    elements: Vec<usize>,
    /// Per point of the increment, the spring energy of its contact element when the
    /// elements were last evaluated with one at that point; zero if there was none in this
    /// increment (the part of ccx `ener` after the solid elements). Kept because ccx prints
    /// the energy of the n-th point for the n-th contact element.
    energies: RefCell<Vec<f64>>,
    /// Whether the step has had a contact element of a pair with friction that is not tied
    /// (ccx `nasym`).
    unsymmetric: bool,
}

impl SurfaceToSurface {
    /// The contact pairs of `model`, if it has any, with their interactions as they hold in
    /// `step` and the contact points the last step ended with.
    pub(super) fn new(model: &Model, step: &Step, committed: CommittedPoints) -> Option<Self> {
        let pairs: Vec<Pair> = model
            .contact_pairs
            .iter()
            .map(|pair| {
                let interaction = step.surface_interaction(model, pair.interaction);
                let Some(
                    PressureOverclosure::Linear { slope, .. } | PressureOverclosure::Tied { slope },
                ) = interaction.behavior
                else {
                    unreachable!(
                        "the reader checks that the interaction of a pair has a behaviour"
                    );
                };
                let tied = matches!(interaction.behavior, Some(PressureOverclosure::Tied { .. }));
                Pair {
                    slope,
                    tied,
                    stick_slope: interaction.friction.map(|friction| friction.stick_slope),
                    friction_coefficient: (interaction.friction)
                        .filter(|_| !tied)
                        .map(|friction| friction.coefficient),
                    slave: surface_faces(model, &pair.slave),
                    master: Master::new(surface_faces(model, &pair.master)),
                }
            })
            .collect();
        (!pairs.is_empty()).then(|| SurfaceToSurface {
            pairs,
            committed,
            points: Vec::new(),
            elements: Vec::new(),
            energies: RefCell::default(),
            unsymmetric: false,
        })
    }

    /// Whether the tangent of the step is to be solved as an unsymmetric matrix: as in ccx
    /// from the moment the step has a contact element with friction whose surfaces are not
    /// tied, until the end of the step.
    pub fn unsymmetric(&self) -> bool {
        self.unsymmetric
    }

    /// Starts an attempt of an increment from the displacements `u` of the end of the last
    /// one: places the slave integration points, pairs each with the master face it faces and
    /// makes the contact elements. A `reattempt` keeps the spring energies the points had in
    /// the attempt before: ccx zeroes them only where an increment is new (nonlingeo.c).
    ///
    /// With friction a point that had an element at the end of the last increment gets one
    /// whatever its clearance in a reattempt, and also where no point of its pair penetrates
    /// (ccx gencontelem_f2f.f: contact lost at the start of an increment).
    pub fn start_increment(
        &mut self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
        reattempt: bool,
    ) -> Result<()> {
        let position = |node: NodeId| position(model, u, node);
        let undeformed = |nodes: &[NodeId]| -> Vec<[f64; 3]> {
            let nodes = nodes
                .iter()
                .map(|&n| model.node(n).expect("validated node"));
            nodes.collect()
        };
        let failed = |message: String| Error::Model(format!("contact: {message}"));
        self.points.clear();
        let mut penetrating = Vec::new();
        let planes: Vec<_> = (self.pairs.iter())
            .map(|pair| pair.master.planes(position))
            .collect();
        let slave_faces = self
            .pairs
            .iter()
            .enumerate()
            .flat_map(|(pair_index, pair)| {
                let faces = pair.slave.iter().enumerate();
                faces.map(move |(index, face)| (pair_index, pair, index, face))
            });
        for (pair_index, pair, index, face) in slave_faces {
            let (master, planes) = (&pair.master, &planes[pair_index]);
            let nodes: Vec<[f64; 3]> = face.nodes.iter().map(|&n| position(n)).collect();
            let slave_undeformed = undeformed(&face.nodes);
            let slave_shape = face.shape;
            let points = points::slave_points(face, master, planes, &position).map_err(failed)?;
            // ccx interpolatestate.f: the state of the points of the last increment, carried
            // to where the points of this one are.
            let naturals: Vec<[f64; 2]> = points.iter().map(|point| point.natural).collect();
            let old = self
                .committed
                .get(pair_index)
                .and_then(|faces| faces.get(index));
            let starts = match old {
                Some(old) if pair.stick_slope.is_some() => {
                    state::interpolate(old, &naturals).map_err(|m| failed(m.to_string()))?
                }
                _ => vec![PointState::default(); naturals.len()],
            };
            for (point, start) in points.into_iter().zip(starts) {
                let on_slave = face_sample(face.shape, &nodes, point.natural, 1.0);
                let area = dot(on_slave.normal, on_slave.normal).sqrt() * point.weight;
                // The tolerance lets structures that fit exactly at their borders be found.
                let facing = planes.facing(master, on_slave.position, 1e-3 * area.sqrt());
                let pairing = facing.map(|triangle| {
                    let master_face = master.triangles[triangle].face;
                    let face = &master.faces[master_face];
                    let nodes: Vec<[f64; 3]> = face.nodes.iter().map(|&n| position(n)).collect();
                    let projection = projection::project(face.shape, &nodes, on_slave.position);
                    let normal =
                        unit(face_sample(face.shape, &nodes, projection.natural, 1.0).normal);
                    let apart: [f64; 3] =
                        std::array::from_fn(|i| on_slave.position[i] - projection.position[i]);
                    let mut clearance = dot(apart, normal);
                    let mut initial_penetration = 0.0;
                    if time.first_step {
                        if clearance < 0.0 {
                            initial_penetration = clearance / (1.0 - time.start);
                        } else if clearance < 1.0 / pair.slope {
                            clearance = 0.0;
                        }
                    }
                    clearance -= initial_penetration * (1.0 - time.end);
                    let on_undeformed_slave =
                        face_sample(slave_shape, &slave_undeformed, point.natural, 1.0);
                    let on_undeformed_master = face_sample(
                        face.shape,
                        &undeformed(&face.nodes),
                        projection.natural,
                        1.0,
                    );
                    let pairing = Pairing {
                        face: master_face,
                        natural: projection.natural,
                        normal,
                        area,
                        undeformed_apart: std::array::from_fn(|i| {
                            on_undeformed_slave.position[i] - on_undeformed_master.position[i]
                        }),
                        initial_penetration,
                    };
                    (pairing, pair.tied || clearance <= 0.0)
                });
                if matches!(pairing, Some((_, true))) {
                    penetrating.push(self.points.len());
                }
                self.points.push(Point {
                    pair: pair_index,
                    face: index,
                    natural: point.natural,
                    pairing: pairing.map(|(pairing, _)| pairing),
                    start,
                });
            }
        }
        let energies = self.energies.get_mut();
        if !reattempt {
            energies.clear();
        }
        energies.resize(self.points.len(), 0.0);
        let kept: Vec<bool> = (0..self.pairs.len())
            .map(|pair| {
                let penetrated = (penetrating.iter()).any(|&index| self.points[index].pair == pair);
                reattempt || !penetrated
            })
            .collect();
        let mut penetrating = penetrating.into_iter().peekable();
        self.elements = (0..self.points.len())
            .filter(|&index| {
                let penetrates = penetrating.next_if_eq(&index).is_some();
                penetrates || (kept[self.points[index].pair] && self.was_in_contact(index))
            })
            .collect();
        self.note_elements();
        Ok(())
    }

    /// Makes the contact elements anew at the displacements `u` of an iteration: one for every
    /// paired point whose clearance is not positive, or that is tied; in a `reattempt` with
    /// friction also for every point that had one at the end of the last increment.
    pub fn regenerate(
        &mut self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
        reattempt: bool,
    ) {
        let elements = (0..self.points.len())
            .filter(|&index| {
                self.contact_point(index, time).is_some_and(|point| {
                    let (master, slave) = self.faces_of(model, u, index);
                    let tied = self.pairs[self.points[index].pair].tied;
                    tied || point.clearance(&master, &slave) <= 0.0
                        || (reattempt && self.was_in_contact(index))
                })
            })
            .collect();
        self.elements = elements;
        self.note_elements();
    }

    fn slides(&self, index: usize) -> bool {
        let pair = &self.pairs[self.points[index].pair];
        pair.friction_coefficient.is_some()
    }

    /// Whether a paired point of a pair with friction had a contact element at the end of
    /// the last increment, which ccx reads off its state.
    fn was_in_contact(&self, index: usize) -> bool {
        let point = &self.points[index];
        let relative = point.start.relative;
        point.pairing.is_some() && self.slides(index) && dot(relative, relative).sqrt() >= 1e-30
    }

    fn note_elements(&mut self) {
        if self.elements.iter().any(|&index| self.slides(index)) {
            self.unsymmetric = true;
        }
    }

    /// Whether the surfaces of a contact pair are tied. ccx looks for tension at the end of a
    /// step only where no contact pair is tied (checktruecontact.f).
    pub fn tied(&self) -> bool {
        self.pairs.iter().any(|pair| pair.tied)
    }

    /// The number of contact elements.
    pub fn count(&self) -> usize {
        self.elements.len()
    }

    /// The contact elements at the displacements `u`, with the slope of the
    /// pressure-overclosure divided by `softening` (ccx `kscale`).
    ///
    /// The spring energy in the result of the n-th element is the one ccx prints for it
    /// (printout.f reads `ener` by element number, resultsmech.f stores it by integration
    /// point number): that of the n-th slave integration point of the increment, which is the
    /// element's own only while every point before it has an element too. For a point without
    /// one it is what the point had when it last had one in this increment, else zero.
    pub fn elements(
        &self,
        model: &Model,
        u: &[[f64; 3]],
        time: IncrementTime,
        softening: f64,
    ) -> Vec<ContactElement> {
        let mut elements: Vec<ContactElement> = self
            .elements
            .iter()
            .map(|&index| {
                let mut point = self
                    .contact_point(index, time)
                    .expect("an element is paired");
                point.slope /= softening;
                if let Some(stick) = &mut point.stick {
                    stick.slope /= softening;
                }
                let (master, slave) = self.faces_of(model, u, index);
                let state = point.state(&master, &slave);
                let position =
                    face_sample(point.slave_shape, &slave, point.slave_natural, 1.0).position;
                let slave_point = &self.points[index];
                let pair = &self.pairs[slave_point.pair];
                let pairing = slave_point.pairing.as_ref().expect("paired");
                let slave_face = &pair.slave[slave_point.face];
                let nodes = pair.master.faces[pairing.face]
                    .nodes
                    .iter()
                    .chain(&slave_face.nodes)
                    .copied()
                    .collect();
                ContactElement {
                    nodes,
                    forces: state.forces,
                    tangent: state.tangent,
                    result: ContactElementResult {
                        slave_node: None,
                        element: slave_face.code / 10,
                        face: slave_face.code % 10,
                        natural: slave_point.natural,
                        pair: slave_point.pair,
                        position,
                        normal: pairing.normal,
                        area: pairing.area,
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
        for (&index, element) in self.elements.iter().zip(&elements) {
            energies[index] = element.result.energy;
        }
        for (element, &energy) in elements.iter_mut().zip(energies.iter()) {
            element.result.energy = energy;
        }
        elements
    }

    fn contact_point(&self, index: usize, time: IncrementTime) -> Option<ContactPoint> {
        let point = &self.points[index];
        let pair = &self.pairs[point.pair];
        let pairing = point.pairing.as_ref()?;
        Some(ContactPoint {
            slave_shape: pair.slave[point.face].shape,
            slave_natural: point.natural,
            master_shape: pair.master.faces[pairing.face].shape,
            master_natural: pairing.natural,
            normal: pairing.normal,
            area: pairing.area,
            penetration: pairing.initial_penetration * (1.0 - time.end),
            slope: pair.slope,
            stick: pair.stick_slope.map(|slope| Stick {
                slope,
                coefficient: pair.friction_coefficient,
                undeformed_apart: pairing.undeformed_apart,
                start: point.start,
            }),
        })
    }

    /// Ends a converged increment with the contact `elements` of its last iteration: their
    /// state is what the points of the next increment start from. A point without an
    /// element ends with a state of zero, as in ccx gencontelem_f2f.f.
    pub fn commit(&mut self, elements: &[ContactElement]) {
        if self.pairs.iter().all(|pair| pair.stick_slope.is_none()) {
            return;
        }
        let mut faces: Vec<Vec<FacePoints>> = (self.pairs.iter())
            .map(|pair| vec![Vec::new(); pair.slave.len()])
            .collect();
        let mut states = self.elements.iter().zip(elements).peekable();
        for (index, point) in self.points.iter().enumerate() {
            let state = states
                .next_if(|(element, _)| **element == index)
                .map(|(_, element)| element.state)
                .unwrap_or_default();
            faces[point.pair][point.face].push((point.natural, state));
        }
        self.committed = faces;
    }

    /// The contact points the step ends with, for the next step.
    pub(super) fn into_committed(self) -> CommittedPoints {
        self.committed
    }

    /// The positions of the master and the slave face nodes of a paired point.
    fn faces_of(
        &self,
        model: &Model,
        u: &[[f64; 3]],
        index: usize,
    ) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let point = &self.points[index];
        let pair = &self.pairs[point.pair];
        let pairing = point.pairing.as_ref().expect("a paired point");
        let positions = |face: &SurfaceFace| -> Vec<[f64; 3]> {
            face.nodes
                .iter()
                .map(|&node| position(model, u, node))
                .collect()
        };
        (
            positions(&pair.master.faces[pairing.face]),
            positions(&pair.slave[point.face]),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::{self, Deck, DeckSource};

    /// The deck contact_friction_block: a block (nodes from 101 on) on a base, with friction.
    fn friction_block() -> Deck {
        let path = format!(
            "{}/tests/decks/contact_friction_block.inp",
            env!("CARGO_MANIFEST_DIR")
        );
        input::read_deck(&DeckSource::file_system(), &path, &mut Vec::new()).unwrap()
    }

    fn contact_of(deck: &Deck) -> SurfaceToSurface {
        SurfaceToSurface::new(&deck.model, &deck.steps[0], CommittedPoints::default()).unwrap()
    }

    /// Displacements that move every node of the block by `by` of its position.
    fn block_moved(model: &Model, by: impl Fn([f64; 3]) -> [f64; 3]) -> Vec<[f64; 3]> {
        let mut u = vec![[0.0; 3]; model.nodes.len()];
        for (node, u) in u.iter_mut().enumerate().skip(101) {
            if let Some(position) = model.node(node) {
                *u = by(position);
            }
        }
        u
    }

    const TIME: IncrementTime = IncrementTime {
        first_step: false,
        start: 0.0,
        end: 1.0,
    };

    /// Runs an increment in which the block is pressed onto the base and moved along x;
    /// returns the number of contact elements it ends with.
    fn press(model: &Model, contact: &mut SurfaceToSurface) -> usize {
        let pressed = block_moved(model, |_| [1e-6, 0.0, -1e-6]);
        contact
            .start_increment(model, &pressed, TIME, false)
            .unwrap();
        let elements = contact.elements(model, &pressed, TIME, 1.0);
        contact.commit(&elements);
        contact.count()
    }

    #[test]
    fn an_increment_in_which_no_point_penetrates_starts_with_the_elements_of_the_last_one() {
        let deck = friction_block();
        let model = &deck.model;
        let mut contact = contact_of(&deck);
        let before = press(model, &mut contact);
        assert!(before > 0);
        let lifted = block_moved(model, |_| [1e-6, 0.0, 1e-3]);

        contact
            .start_increment(model, &lifted, TIME, false)
            .unwrap();

        assert_eq!(contact.count(), before);
        // From the second iteration on the clearance decides.
        contact.regenerate(model, &lifted, TIME, false);
        assert_eq!(contact.count(), 0);
    }

    #[test]
    fn points_that_were_never_in_contact_get_no_element_while_they_are_open() {
        let deck = friction_block();
        let model = &deck.model;
        let mut contact = contact_of(&deck);
        let lifted = block_moved(model, |_| [1e-6, 0.0, 1e-3]);

        contact.start_increment(model, &lifted, TIME, true).unwrap();

        assert_eq!(contact.count(), 0);
        contact.regenerate(model, &lifted, TIME, true);
        assert_eq!(contact.count(), 0);
    }

    #[test]
    fn where_a_point_penetrates_only_a_reattempt_keeps_the_elements_of_the_open_points() {
        let deck = friction_block();
        let model = &deck.model;
        // Tilted about the line x = 0.3: the points before it penetrate, the others are open.
        let tilted = block_moved(model, |[x, ..]| [1e-6, 0.0, 1e-3 * (x - 0.3)]);

        let mut contact = contact_of(&deck);
        let before = press(model, &mut contact);
        contact
            .start_increment(model, &tilted, TIME, false)
            .unwrap();
        let penetrating = contact.count();
        assert!(0 < penetrating && penetrating < before, "{penetrating}");

        let mut contact = contact_of(&deck);
        press(model, &mut contact);
        contact.start_increment(model, &tilted, TIME, true).unwrap();
        assert_eq!(contact.count(), before);
        // A reattempt keeps them in every iteration.
        contact.regenerate(model, &tilted, TIME, true);
        assert_eq!(contact.count(), before);
    }

    #[test]
    fn softening_divides_the_stick_slope_like_the_slope_of_the_pressure_overclosure() {
        let deck = friction_block();
        let model = &deck.model;
        let mut contact = contact_of(&deck);
        // Far below the friction limit: every point sticks.
        let pressed = block_moved(model, |_| [1e-8, 0.0, -1e-4]);
        contact
            .start_increment(model, &pressed, TIME, false)
            .unwrap();

        let stiff = contact.elements(model, &pressed, TIME, 1.0);
        let soft = contact.elements(model, &pressed, TIME, 100.0);

        assert!(!stiff.is_empty());
        for (stiff, soft) in stiff.iter().zip(&soft) {
            let (stiff, soft) = (&stiff.result, &soft.result);
            assert!(stiff.shear[0].abs() > 0.0);
            let shear = stiff.shear[0] / soft.shear[0];
            assert!((shear - 100.0).abs() < 1e-9, "{shear}");
            let pressure = stiff.pressure / soft.pressure;
            assert!((pressure - 100.0).abs() < 1e-9, "{pressure}");
        }
    }
}
