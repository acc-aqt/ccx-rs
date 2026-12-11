//! The expansion of beam elements (ccx gen3dnor.f, gen3dfrom1d.f, gen3dboun.f, gen3dforc.f,
//! gen3dconnect.f): solids with the cross-section of the beam.

use std::collections::BTreeMap;

use super::truss::{CORNERS, POSITIONS, tangent};
use super::{
    Knots, Place, SAME_THICKNESS, add_mpc, by_element_id, solid_elements, thickness_at, tie_mean,
};
use crate::constraints::Equations;
use crate::elements::Family;
use crate::error::{Error, Result};
use crate::material::{cross, dot, normalized};
use crate::model::{
    BeamSection, BeamShape, Dof, ElementId, Model, NodeId, Step, StructuralElement,
};

/// A direction across the beam that is shorter is none (gen3dnor.f).
const SMALLEST_DIRECTION: f64 = 1e-10;

/// Beams whose tangents or whose cross-sections turn by more do not share expanded nodes: the
/// cosine of 20 degrees (gen3dnor.f).
const SHARED_DIRECTION: f64 = 0.939693;

/// The same where `*NORMAL` gives the second direction of one of them: 0.5 degrees
/// (gen3dnor.f).
const SAME_DIRECTION: f64 = 0.999962;

/// Offsets that differ by less are the same (gen3dnor.f).
const SAME_OFFSET: f64 = 1e-10;

/// The middles of the edges of a cross-section, each with the corners at the ends of its edge
/// (gen3dboun.f `midfix`), as places among the expanded nodes.
const EDGES: [[usize; 3]; 4] = [[4, 0, 1], [5, 1, 2], [6, 2, 3], [7, 3, 0]];

/// The cross-section of a beam at one of its original nodes.
#[derive(Clone, Copy)]
struct CrossSection {
    tangent: [f64; 3],
    /// The direction of the second thickness.
    second: [f64; 3],
    /// Whether `*NORMAL` gives the second direction.
    given: bool,
    thickness: [f64; 2],
    offsets: [f64; 2],
    shape: BeamShape,
}

impl CrossSection {
    fn new(model: &Model, place: Place) -> Result<Self> {
        let (index, local) = place;
        let element = &model.structural_elements[&index];
        let section = section_of(element);
        let tangent = tangent(model, place)?;
        let given = element.given_normals.get(&local).copied();
        let second = match given {
            Some(second) => second,
            None => {
                let across = cross(tangent, section.direction);
                let size = dot(across, across).sqrt();
                if size < SMALLEST_DIRECTION {
                    return Err(Error::Model(format!(
                        "the first direction of the section of the {} element {} is along the \
                         beam at node {}",
                        element.spec.label, model.elements[index].id, element.nodes[local]
                    )));
                }
                across.map(|x| x / size)
            }
        };
        Ok(Self {
            tangent,
            second,
            given: given.is_some(),
            thickness: [thickness_at(model, place), element.second_thickness[local]],
            offsets: section.offsets,
            shape: section.shape,
        })
    }

    fn shares_nodes_with(&self, other: &Self, smallest_dot: f64) -> bool {
        dot(self.tangent, other.tangent) > smallest_dot
            && dot(self.second, other.second) > smallest_dot
            && (0..2).all(|i| (self.thickness[i] - other.thickness[i]).abs() < SAME_THICKNESS)
            && (0..2).all(|i| (self.offsets[i] - other.offsets[i]).abs() < SAME_OFFSET)
            && self.shape == other.shape
    }
}

fn section_of(element: &StructuralElement) -> &BeamSection {
    element.beam.as_ref().expect("a beam has a section")
}

/// Beams at a node that share its expanded nodes.
pub(super) struct BeamGroup {
    places: Vec<Place>,
    /// The id of the element that the others were compared with.
    pub(super) reference: ElementId,
    /// Whether `*NORMAL` gives the second direction of the group: ccx makes such groups
    /// first.
    pub(super) given: bool,
    /// The vectors from the original node to the expanded nodes; none for those that no
    /// beam of the group has, which ccx leaves at the origin: the middles of the edges if
    /// only linear beams are in it, all if a later group took all of them.
    offsets: [Option<[f64; 3]>; 8],
}

impl BeamGroup {
    /// Makes the expanded nodes of the beams at `node` and returns them.
    pub(super) fn add_nodes(
        &self,
        model: &mut Model,
        node: NodeId,
        expanded: &mut BTreeMap<Place, [NodeId; 8]>,
    ) -> [NodeId; 8] {
        let at = model.node(node).expect("validated node");
        let transform = model.node_transforms.get(&node).copied();
        let nodes = self.offsets.map(|offset| {
            let x = offset.map_or([0.0; 3], |offset| {
                std::array::from_fn(|i| at[i] + offset[i])
            });
            let added = model.add_node(x);
            if let Some(transform) = transform {
                model.node_transforms.insert(added, transform);
            }
            added
        });
        expanded.extend(self.places.iter().map(|&place| (place, nodes)));
        nodes
    }
}

/// The directions of the section of a group of beams: across the beam in the first and the
/// second direction of the section.
type Edges = [[f64; 3]; 2];

/// The groups of the beams at `places`, which are in ascending order of the elements, in the
/// order in which ccx makes them (gen3dnor.f). The reference of the next group is the highest
/// element left whose second direction `*NORMAL` gives, else the lowest one left. As in ccx a
/// group takes every beam that fits its reference, also one of an earlier group, which keeps
/// its expanded nodes, and the sections of the group are the mean over all of them.
fn split(model: &Model, places: &[Place]) -> Result<Vec<BeamGroup>> {
    let sections = places
        .iter()
        .map(|&place| CrossSection::new(model, place))
        .collect::<Result<Vec<_>>>()?;
    let mut owner: Vec<Option<usize>> = vec![None; places.len()];
    let mut made: Vec<(usize, Edges)> = Vec::new();
    loop {
        let left = |k: &usize| owner[*k].is_none();
        let given = (0..places.len())
            .rev()
            .find(|k| left(k) && sections[*k].given);
        let Some(reference) = given.or_else(|| (0..places.len()).find(left)) else {
            break;
        };
        let first = sections[reference];
        let smallest_dot = if first.given {
            SAME_DIRECTION
        } else {
            SHARED_DIRECTION
        };
        let members: Vec<usize> = (0..places.len())
            .filter(|&k| k == reference || sections[k].shares_nodes_with(&first, smallest_dot))
            .collect();
        for &k in &members {
            owner[k] = Some(made.len());
        }
        made.push((reference, edges(&sections, &members, reference)));
    }
    let groups = made
        .into_iter()
        .enumerate()
        .map(|(number, (reference, edges))| {
            let members: Vec<usize> = (0..places.len())
                .filter(|&k| owner[k] == Some(number))
                .collect();
            let quadratic = members
                .iter()
                .any(|&k| model.structural_elements[&places[k].0].spec.quadratic());
            let first = sections[reference];
            let offsets = std::array::from_fn(|k| {
                let corner = k < CORNERS;
                let scale = match first.shape {
                    BeamShape::Circle if corner => 0.5_f64.sqrt(),
                    _ => 1.0,
                };
                let [a, b] = [0, 1].map(|i| {
                    first.thickness[i] * (0.5 * scale * POSITIONS[k][i] - first.offsets[i])
                });
                let offset = std::array::from_fn(|i| a * edges[0][i] + b * edges[1][i]);
                (!members.is_empty() && (corner || quadratic)).then_some(offset)
            });
            BeamGroup {
                places: members.iter().map(|&k| places[k]).collect(),
                reference: model.elements[places[reference].0].id,
                given: first.given,
                offsets,
            }
        });
    Ok(groups.collect())
}

/// The directions of the section of the beams `members` of `sections`: the tangent is their
/// mean, the second direction that of `reference` if `*NORMAL` gives it, else their mean, made
/// square to the tangent.
fn edges(sections: &[CrossSection], members: &[usize], reference: usize) -> Edges {
    let sum = |of: fn(&CrossSection) -> [f64; 3]| -> [f64; 3] {
        let vectors = members.iter().map(|&k| of(&sections[k]));
        vectors.fold([0.0; 3], |sum, v| std::array::from_fn(|i| sum[i] + v[i]))
    };
    let tangent = normalized(sum(|section| section.tangent))
        .expect("the beams are less than 90 degrees apart");
    let first = sections[reference];
    let second = if first.given {
        first.second
    } else {
        sum(|section| section.second)
    };
    let along = dot(second, tangent);
    let second = normalized(std::array::from_fn(|i| second[i] - along * tangent[i]))
        .expect("a direction across the beam");
    [cross(second, tangent), second]
}

/// For each node of beams the groups of them there, in the order in which ccx makes them.
pub(super) fn groups(model: &Model) -> Result<BTreeMap<NodeId, Vec<BeamGroup>>> {
    let mut places: BTreeMap<NodeId, Vec<Place>> = BTreeMap::new();
    for (index, element) in beams(model) {
        for (local, &node) in element.nodes.iter().enumerate() {
            places.entry(node).or_default().push((index, local));
        }
    }
    let groups = places
        .into_iter()
        .map(|(node, places)| Ok((node, split(model, &places)?)));
    groups.collect()
}

/// The beams with their indices, by ascending element id.
pub(super) fn beams(model: &Model) -> impl Iterator<Item = (usize, &StructuralElement)> {
    let elements = by_element_id(model).into_iter();
    elements.filter(|(_, element)| element.spec.family == Family::Beam)
}

/// The expanded nodes of each original node of beams.
fn cross_sections(model: &Model) -> BTreeMap<NodeId, [NodeId; 8]> {
    beams(model)
        .flat_map(|(_, beam)| beam.nodes.iter().zip(beam.expanded.cross_sections()))
        .map(|(&node, &section)| (node, section))
        .collect()
}

/// Ties the corners of the cross-sections to the original node, as their mean, in the DOFs that
/// a solid element, a boundary condition, an `*EQUATION` or a load uses, but at knots, which
/// tie them. ccx does so step by
/// step, here they are tied from the first step on: until a step uses it, such a DOF of the
/// original node follows the corners.
pub(super) fn tie_original_nodes(
    model: &Model,
    equations: &mut Equations,
    knots: &Knots,
    steps: &[Step],
) -> Result<()> {
    let in_solids = solid_elements(model)
        .flat_map(|element| &element.nodes)
        .flat_map(|&node| (1..=3).map(move |dof| (node, dof)));
    let boundaries = steps.iter().flat_map(|s| s.prescribed_displacements.keys());
    let loads = steps.iter().flat_map(|s| s.concentrated_loads.keys());
    // A transformed node moves along its own axes: in all global directions.
    let in_steps = boundaries.chain(loads).flat_map(|&(node, dof)| {
        let transformed = model.node_transforms.contains_key(&node);
        let dofs: std::ops::RangeInclusive<Dof> = if transformed { 1..=3 } else { dof..=dof };
        dofs.map(move |dof| (node, dof))
    });
    let terms = equations.as_slice().iter().flat_map(|e| &e.terms);
    let used: Vec<(NodeId, Dof)> = in_solids
        .chain(terms.map(|term| (term.node, term.dof)))
        .chain(in_steps)
        .collect();
    let sections = cross_sections(model);
    for (node, dof) in used {
        let Some(corners) = sections.get(&node).map(|section| &section[..CORNERS]) else {
            continue;
        };
        if knots.contains_key(&node) {
            continue;
        }
        if !equations.is_dependent(corners[0], dof) {
            tie_mean(equations, corners, Some(node), dof)?;
        }
    }
    Ok(())
}

/// Keeps the middles of the edges of the cross-section at `node` halfway between the corners,
/// as ccx does where a step fixes a rotation of a quadratic beam (gen3dboun.f), from the step
/// with the number `first_step` on.
pub(super) fn keep_edges_straight(
    model: &Model,
    equations: &mut Equations,
    steps: &mut [Step],
    node: NodeId,
    first_step: usize,
) -> Result<()> {
    let mut at_node = beams(model).filter(|(_, beam)| beam.nodes.contains(&node));
    // As in ccx the highest element at the node decides.
    if !at_node
        .by_ref()
        .last()
        .is_some_and(|(_, beam)| beam.spec.quadratic())
    {
        return Ok(());
    }
    let section = cross_sections(model)[&node];
    let nonlinear = steps.iter().any(Step::nonlinear);
    for [middle, a, b] in EDGES.map(|edge| edge.map(|k| section[k])) {
        for dof in 1..=3 {
            if equations.is_dependent(middle, dof) {
                continue;
            }
            if first_step > 0 && nonlinear {
                return Err(Error::Model(format!(
                    "the first rotation fixed at node {node} of a quadratic beam in a step after \
                     the first one is not supported in a deck with a nonlinear step"
                )));
            }
            add_mpc(
                equations,
                [(middle, dof, 2.0), (a, dof, -1.0), (b, dof, -1.0)],
            )?;
            for step in &mut steps[..first_step] {
                step.later_mpcs.insert((middle, dof));
            }
        }
    }
    Ok(())
}
