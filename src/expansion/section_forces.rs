//! The section forces of beams and trusses on their original nodes, from the stresses at the
//! nodes of their solids (ccx map3dto1d2d.f with `SECTION FORCES`).

use std::collections::BTreeMap;

use super::by_element_id;
use crate::elements::{
    ElementType, FaceShape, Family, SectionPoints, cross_section_points, face_sample,
};
use crate::material::{cross, dot, normalized};
use crate::model::{Model, NodeId, StructuralElement};

/// The nodes of the end faces of the solid, by their place in it: those at the first end, then
/// those at the second, each with the corners first (map3dto1d2d.f `node3m`). The faces of a
/// linear solid have the first four.
const END_FACES: [[usize; 8]; 2] = [[0, 4, 7, 3, 16, 15, 19, 11], [2, 6, 5, 1, 18, 13, 17, 9]];

/// Replaces the nodal stresses of the original nodes of beams and trusses with their section
/// forces and moments: at each end of an element the stress at the deformed end face
/// integrated over it, the mean over the elements at a node, and in the middle node of a
/// quadratic element the mean of its ends. In the order of a tensor: the forces along the
/// first and second direction of the face and along the beam, then the moments about the
/// beam, the second direction and the first direction (written as SXY, SZX and SYZ).
/// `stresses` holds the nodal stresses of the solids at the expanded nodes.
pub fn take_section_forces(model: &Model, displacements: &[[f64; 3]], stresses: &mut [[f64; 6]]) {
    let elements: Vec<(usize, &StructuralElement)> = by_element_id(model)
        .into_iter()
        .filter(|(_, element)| matches!(element.spec.family, Family::Beam | Family::Truss))
        .collect();
    let mut sums: BTreeMap<NodeId, ([f64; 6], f64)> = BTreeMap::new();
    for &(index, element) in &elements {
        let last = element.nodes.len() - 1;
        for (end, &node) in [element.nodes[0], element.nodes[last]].iter().enumerate() {
            let forces = end_forces(model, index, element, end, displacements, stresses);
            let (sum, count) = sums.entry(node).or_insert(([0.0; 6], 0.0));
            for (sum, force) in sum.iter_mut().zip(forces) {
                *sum += force;
            }
            *count += 1.0;
        }
    }
    for &(_, element) in &elements {
        for &node in &element.nodes {
            stresses[node] = [0.0; 6];
        }
    }
    for (node, (sum, count)) in sums {
        stresses[node] = sum.map(|value| value / count);
    }
    for &(_, element) in &elements {
        if let [first, middle, last] = element.nodes[..] {
            let ends = [stresses[first], stresses[last]];
            for (k, value) in stresses[middle].iter_mut().enumerate() {
                *value += (ends[0][k] + ends[1][k]) / 2.0;
            }
        }
    }
}

/// The section forces at end `end` (0 or 1) of the element with index `index` in the model.
fn end_forces(
    model: &Model,
    index: usize,
    element: &StructuralElement,
    end: usize,
    displacements: &[[f64; 3]],
    stresses: &[[f64; 6]],
) -> [f64; 6] {
    let solid = &model.elements[index];
    let (shape, count) = if element.spec.quadratic() {
        (FaceShape::Quad8, 8)
    } else {
        (FaceShape::Quad4, 4)
    };
    let nodes: Vec<NodeId> = END_FACES[end][..count]
        .iter()
        .map(|&local| solid.nodes[local])
        .collect();
    let coords: Vec<[f64; 3]> = nodes
        .iter()
        .map(|&node| {
            let x = model.node(node).expect("expanded node");
            std::array::from_fn(|i| x[i] + displacements[node][i])
        })
        .collect();
    let [x1, x2, x3, x4] = [0, 1, 2, 3].map(|i| coords[i]);
    let center: [f64; 3] = std::array::from_fn(|i| (x1[i] + x2[i] + x3[i] + x4[i]) / 4.0);
    let e1: [f64; 3] = std::array::from_fn(|i| {
        let along = x1[i] + x4[i] - x2[i] - x3[i];
        if end == 0 { along } else { -along }
    });
    let e1 = unit(e1);
    let e2: [f64; 3] = std::array::from_fn(|i| x3[i] + x4[i] - x1[i] - x2[i]);
    let projection = dot(e1, e2);
    let e2 = unit(std::array::from_fn(|i| e2[i] - projection * e1[i]));
    let e3 = if end == 0 {
        cross(e2, e1)
    } else {
        cross(e1, e2)
    };
    let mut forces = [0.0; 6];
    for (natural, weight) in face_points(solid.kind, end) {
        let sample = face_sample(shape, &coords, natural, weight);
        let s: [f64; 6] = std::array::from_fn(|k| {
            let terms = sample.shape.iter().zip(&nodes);
            terms.map(|(n, &node)| n * stresses[node][k]).sum()
        });
        let a = sample.normal;
        let traction = [
            (s[0] * a[0] + s[3] * a[1] + s[4] * a[2]) * weight,
            (s[3] * a[0] + s[1] * a[1] + s[5] * a[2]) * weight,
            (s[4] * a[0] + s[5] * a[1] + s[2] * a[2]) * weight,
        ];
        let arm: [f64; 3] = std::array::from_fn(|i| sample.position[i] - center[i]);
        let moment = cross(arm, traction);
        let terms = [
            dot(e1, traction),
            dot(e2, traction),
            dot(e3, traction),
            dot(e3, moment),
            dot(e2, moment),
            dot(e1, moment),
        ];
        for (force, term) in forces.iter_mut().zip(terms) {
            *force += term;
        }
    }
    forces
}

/// The points of the end face `end` in its natural coordinates, with their weights: those of
/// a pipe or box section, else 2x2 Gauss points of weight 1. The face runs along the third
/// natural coordinate of the solid, then along the second, against it at the second end.
fn face_points(kind: ElementType, end: usize) -> Vec<([f64; 2], f64)> {
    match kind {
        ElementType::C3D20RBeam(
            section @ (SectionPoints::Pipe { .. } | SectionPoints::Box { .. }),
        ) => {
            let points = cross_section_points(section).into_iter();
            points
                .map(|([_, eta, zeta], weight)| {
                    let eta = if end == 0 { eta } else { -eta };
                    ([zeta, eta], weight)
                })
                .collect()
        }
        _ => {
            let g = 1.0 / 3f64.sqrt();
            [[-g, -g], [g, -g], [-g, g], [g, g]]
                .map(|point| (point, 1.0))
                .to_vec()
        }
    }
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    normalized(a).expect("an end face of a beam has a size")
}
