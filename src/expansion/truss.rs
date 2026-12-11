//! The expansion of truss elements (ccx gen3dnor.f, gen3dfrom1d.f, gen3dtruss.f): a bar of
//! square cross-section, hinged at its original nodes.

use std::collections::BTreeMap;

use super::{Place, by_element_id, elements_2d, tie_mean};
use crate::constraints::{Equations, fix_section_rotation};
use crate::elements::{Family, StructuralSpec};
use crate::error::{Error, Result};
use crate::material::{cross, dot};
use crate::model::{ElementId, MeanRotation, Model, NodeId, Step};

/// The expanded nodes of an original node: the corners of the cross-section, which come
/// first, and then the middles of its edges.
pub(super) const CORNERS: usize = 4;

/// Where the expanded nodes lie, along the two directions of the cross-section, in half
/// sides of it.
pub(super) const POSITIONS: [[f64; 2]; 8] = [
    [-1.0, 1.0],
    [-1.0, -1.0],
    [1.0, -1.0],
    [1.0, 1.0],
    [-1.0, 0.0],
    [0.0, -1.0],
    [1.0, 0.0],
    [0.0, 1.0],
];

/// A direction has a component above this, 1/sqrt(3) rounded down (solidsections.f).
const LARGE_COMPONENT: f64 = 0.57;

/// A tangent that is shorter is none (gen3dnor.f).
const SMALLEST_TANGENT: f64 = 1e-10;

/// The cross-section of a truss at one of its original nodes.
pub(super) struct CrossSection {
    pub(super) place: Place,
    /// The id of the truss.
    pub(super) element: ElementId,
    node: NodeId,
    tangent: [f64; 3],
    /// The directions of its edges.
    edges: [[f64; 3]; 2],
    side: f64,
}

impl CrossSection {
    fn new(model: &Model, place: Place) -> Result<Self> {
        let (index, local) = place;
        let element = &model.structural_elements[&index];
        let x: Vec<[f64; 3]> = (element.nodes.iter())
            .map(|&node| model.node(node).expect("validated node"))
            .collect();
        let last = x.len() - 1;
        let chord = std::array::from_fn(|i| x[last][i] - x[0][i]);
        let tangent = tangent(model, place)?;
        let across = across(direction(model, place, chord)?);
        let second = direction(model, place, cross(tangent, across))?;
        Ok(Self {
            place,
            element: model.elements[index].id,
            node: element.nodes[local],
            tangent,
            edges: [cross(second, tangent), second],
            side: element.thickness[local],
        })
    }

    /// Makes the expanded nodes, and then the axis node of the cross-section (see
    /// [`axis_node`]).
    pub(super) fn add_nodes(&self, model: &mut Model) -> [NodeId; 8] {
        let at = model.node(self.node).expect("validated node");
        let half = 0.5 * self.side;
        let expanded = POSITIONS.map(|position| {
            let offset = self.combine(position);
            model.add_node(std::array::from_fn(|i| at[i] + half * offset[i]))
        });
        model.add_node(self.tangent);
        expanded
    }

    fn combine(&self, [a, b]: [f64; 2]) -> [f64; 3] {
        let [first, second] = self.edges;
        std::array::from_fn(|i| a * first[i] + b * second[i])
    }
}

/// The node whose coordinates are the axis of the mean rotation of a cross-section, made
/// right after its `expanded` nodes.
fn axis_node(expanded: &[NodeId; 8]) -> NodeId {
    expanded[7] + 1
}

/// The unit vector along `v`, a direction of the element at `place`.
fn direction(model: &Model, (index, local): Place, v: [f64; 3]) -> Result<[f64; 3]> {
    let size = dot(v, v).sqrt();
    if size < SMALLEST_TANGENT {
        let element = &model.structural_elements[&index];
        return Err(Error::Model(format!(
            "the {} element {} has no direction at node {}",
            element.spec.label, model.elements[index].id, element.nodes[local]
        )));
    }
    Ok(v.map(|x| x / size))
}

/// The unit vector along a truss or a beam at one of its original nodes.
pub(super) fn tangent(model: &Model, place: Place) -> Result<[f64; 3]> {
    let (index, local) = place;
    let nodes = &model.structural_elements[&index].nodes;
    let weights = match (nodes.len(), local) {
        (3, 0) => vec![-1.5, 2.0, -0.5],
        (3, 1) => vec![-0.5, 0.0, 0.5],
        (3, _) => vec![0.5, -2.0, 1.5],
        _ => vec![-0.5, 0.5],
    };
    let mut along = [0.0; 3];
    for (weight, &node) in weights.iter().zip(nodes) {
        let x = model.node(node).expect("validated node");
        along = std::array::from_fn(|i| along[i] + weight * x[i]);
    }
    direction(model, place, along)
}

/// The direction across a truss that its cross-section is aligned with (solidsections.f).
fn across([x, y, z]: [f64; 3]) -> [f64; 3] {
    if x.abs() > LARGE_COMPONENT {
        [-z, 0.0, x]
    } else if y.abs() > LARGE_COMPONENT {
        [y, -x, 0.0]
    } else {
        [0.0, z, -y]
    }
}

/// For each node of trusses their cross-sections there, by ascending element id.
pub(super) fn cross_sections(model: &Model) -> Result<BTreeMap<NodeId, Vec<CrossSection>>> {
    let mut sections: BTreeMap<NodeId, Vec<CrossSection>> = BTreeMap::new();
    for (index, element) in by_element_id(model) {
        if element.spec.family != Family::Truss {
            continue;
        }
        for (local, &node) in element.nodes.iter().enumerate() {
            let section = CrossSection::new(model, (index, local))?;
            sections.entry(node).or_default().push(section);
        }
    }
    Ok(sections)
}

/// The original node moves as the mean of the corners, a hinge between elements. In a deck
/// with 2D elements the corners have no mean displacement in z. The corners do not turn about
/// the axis of the truss on average: a mean rotation MPC (ccx MEANROTBS, nonlinear under
/// NLGEOM) whose angle is held at zero in every step.
pub(super) fn tie_corners(
    model: &Model,
    equations: &mut Equations,
    sections: &BTreeMap<NodeId, Vec<CrossSection>>,
    steps: &mut [Step],
) -> Result<()> {
    let in_plane = elements_2d(model).next().is_some();
    for section in sections.values().flatten() {
        let (index, local) = section.place;
        let element = &model.structural_elements[&index];
        let expanded = &element.expanded.cross_sections()[local];
        let corners = &expanded[..CORNERS];
        for dof in 1..=3 {
            let hinged = dof < 3 || !in_plane;
            tie_mean(equations, corners, hinged.then_some(section.node), dof)?;
        }
        let rotation = MeanRotation {
            nodes: corners.iter().rev().copied().collect(),
            axis_node: axis_node(expanded),
        };
        let made = fix_section_rotation(model, equations, &rotation).map_err(|reason| {
            Error::Model(format!(
                "the {} element {} cannot be held against turning about its axis at node {}: \
                 {reason}",
                element.spec.label, model.elements[index].id, section.node
            ))
        })?;
        if made {
            for step in steps.iter_mut() {
                step.prescribed_displacements
                    .insert((rotation.axis_node, 1), 0.0);
            }
        }
    }
    Ok(())
}

/// The nodes of the solid, in its order (gen3dfrom1d.f). `sections` are the expanded nodes of
/// the truss or beam at each original node.
pub(super) fn solid_nodes(spec: &StructuralSpec, sections: &[[NodeId; 8]]) -> Vec<NodeId> {
    const BRICK: [[usize; 2]; 8] = [
        [1, 0],
        [1, 2],
        [2, 2],
        [2, 0],
        [4, 0],
        [4, 2],
        [3, 2],
        [3, 0],
    ];
    const MIDSIDES: [[usize; 2]; 12] = [
        [1, 1],
        [5, 2],
        [2, 1],
        [5, 0],
        [4, 1],
        [7, 2],
        [3, 1],
        [7, 0],
        [8, 0],
        [8, 2],
        [6, 2],
        [6, 0],
    ];
    let midsides: &[[usize; 2]] = if spec.quadratic() { &MIDSIDES } else { &[] };
    let last = sections.len() - 1;
    (BRICK.iter().chain(midsides))
        .map(|&[number, end]| sections[end.min(last)][number - 1])
        .collect()
}
