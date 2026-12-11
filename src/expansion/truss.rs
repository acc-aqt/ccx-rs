//! The expansion of truss elements (ccx gen3dnor.f, gen3dfrom1d.f, gen3dtruss.f): a bar of
//! square cross-section, hinged at its original nodes.

use std::collections::BTreeMap;

use super::{Place, by_element_id, plane_elements};
use crate::constraints::Equations;
use crate::error::{Error, Result};
use crate::material::{cross, dot};
use crate::model::{Dof, Equation, EquationTerm, Model, NodeId, Step, StructuralElement};

/// The expanded nodes of an original node: the corners of the cross-section, which come
/// first, and then the middles of its edges.
pub(super) const CORNERS: usize = 4;

/// Where the expanded nodes lie, along the two directions of the cross-section, in half
/// sides of it.
const POSITIONS: [[f64; 2]; 8] = [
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
        let weights = match (last, local) {
            (2, 0) => vec![-1.5, 2.0, -0.5],
            (2, 1) => vec![-0.5, 0.0, 0.5],
            (2, _) => vec![0.5, -2.0, 1.5],
            _ => vec![-0.5, 0.5],
        };
        let along = std::array::from_fn(|i| weights.iter().zip(&x).map(|(w, x)| w * x[i]).sum());
        let chord = std::array::from_fn(|i| x[last][i] - x[0][i]);
        let node = element.nodes[local];
        let direction = |v: [f64; 3]| {
            let size = dot(v, v).sqrt();
            if size < SMALLEST_TANGENT {
                return Err(Error::Model(format!(
                    "the {} element {} has no direction at node {node}",
                    element.spec.label, model.elements[index].id
                )));
            }
            Ok(v.map(|x| x / size))
        };
        let tangent = direction(along)?;
        let second = direction(cross(tangent, across(direction(chord)?)))?;
        Ok(Self {
            place,
            node,
            tangent,
            edges: [cross(second, tangent), second],
            side: element.thickness[local],
        })
    }

    /// Makes the expanded nodes, and the rotation node of the cross-section, which nothing
    /// is tied to.
    pub(super) fn add_nodes(&self, model: &mut Model) -> Vec<NodeId> {
        let at = model.node(self.node).expect("validated node");
        let half = 0.5 * self.side;
        let expanded = POSITIONS.map(|position| {
            let offset = self.combine(position);
            model.add_node(std::array::from_fn(|i| at[i] + half * offset[i]))
        });
        model.add_node(self.tangent);
        expanded.to_vec()
    }

    fn combine(&self, [a, b]: [f64; 2]) -> [f64; 3] {
        let [first, second] = self.edges;
        std::array::from_fn(|i| a * first[i] + b * second[i])
    }

    /// The MPC that the corners do not turn about the axis of the truss in the mean. Its
    /// terms are those of ccx's mean rotation but for a factor. The first corner is the
    /// dependent node of the MPCs of [`tie_corners`], so the dependent DOF is one that keeps
    /// a coefficient when those are put in.
    fn no_mean_rotation(&self, corners: &[NodeId]) -> Equation {
        let turns: Vec<[f64; 3]> = POSITIONS[..CORNERS]
            .iter()
            .map(|&position| cross(self.tangent, self.combine(position)))
            .collect();
        let kept = |i: usize| (turns[CORNERS - 1][i] - turns[0][i]).abs();
        let largest = (0..3).max_by(|&a, &b| kept(a).total_cmp(&kept(b)));
        let dependent = (CORNERS - 1, largest.expect("three directions"));
        let mut places: Vec<(usize, usize)> = (0..CORNERS)
            .flat_map(|corner| (0..3).map(move |direction| (corner, direction)))
            .filter(|&place| place != dependent)
            .collect();
        places.insert(0, dependent);
        let terms = places.into_iter().map(|(corner, direction)| EquationTerm {
            node: corners[corner],
            dof: direction + 1,
            coefficient: turns[corner][direction],
        });
        Equation::homogeneous(terms.collect())
    }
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
        if !element.spec.truss() {
            continue;
        }
        for (local, &node) in element.nodes.iter().enumerate() {
            let section = CrossSection::new(model, (index, local))?;
            sections.entry(node).or_default().push(section);
        }
    }
    Ok(sections)
}

/// Fails on a truss in a deck with a nonlinear step, where ccx makes the mean rotation anew
/// in every iteration.
pub(super) fn check_linear(model: &Model, steps: &[Step]) -> Result<()> {
    let mut trusses = model.structural_elements.iter();
    let truss = trusses.find(|(_, element)| element.spec.truss());
    match truss {
        Some((&index, element)) if steps.iter().any(Step::nonlinear) => Err(Error::Model(format!(
            "the {} element {} in a deck with a nonlinear step is not supported",
            element.spec.label, model.elements[index].id
        ))),
        _ => Ok(()),
    }
}

/// The original node moves as the mean of the corners, a hinge between elements. In a deck
/// with plane elements the corners have no mean displacement in z.
pub(super) fn tie_corners(model: &Model, equations: &mut Equations) -> Result<()> {
    let in_plane = plane_elements(model).next().is_some();
    for section in cross_sections(model)?.into_values().flatten() {
        let (index, local) = section.place;
        let corners = &model.structural_elements[&index].expanded[local][..CORNERS];
        for dof in 1..=3 {
            let hinged = dof < 3 || !in_plane;
            let equation = mean(corners, hinged.then_some(section.node), dof);
            equations.push(equation).map_err(Error::Model)?;
        }
        let equation = section.no_mean_rotation(corners);
        equations.push(equation).map_err(Error::Model)?;
    }
    Ok(())
}

/// The MPC that the mean of `dof` of the corners is that of `original`, or zero.
fn mean(corners: &[NodeId], original: Option<NodeId>, dof: Dof) -> Equation {
    let corners = corners.iter().map(|&node| (node, 1.0));
    let original = original.map(|node| (node, -(CORNERS as f64)));
    let terms = corners
        .chain(original)
        .map(|(node, coefficient)| EquationTerm {
            node,
            dof,
            coefficient,
        });
    Equation::homogeneous(terms.collect())
}

/// The nodes of the solid, in its order (gen3dfrom1d.f).
pub(super) fn solid_nodes(element: &StructuralElement) -> Vec<NodeId> {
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
    let quadratic = element.spec.quadratic();
    let midsides: &[[usize; 2]] = if quadratic { &MIDSIDES } else { &[] };
    let last = element.nodes.len() - 1;
    (BRICK.iter().chain(midsides))
        .map(|&[number, end]| element.expanded[end.min(last)][number - 1])
        .collect()
}
