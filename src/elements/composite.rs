//! The solids of composite shells: C3D15 of S6 and C3D20R of S8R. Each layer is integrated
//! with its own points over its part of the thickness (ccx e_c3d.f, resultsmech.f), and the
//! output shows it as a solid of its own (extrapolate.f, map3dtolayer.f). The thicknesses of
//! the layers are given from the bottom up.

use super::c3d15::{self, Wedge15};
use super::c3d20::{self, Hex20, Integration};
use super::isoparametric::{self, Point, Shape};
use super::{BodyForce, ElementState, ElementStiffness, ElementType, Evaluation};
use crate::material::ElasticityMatrix;

fn shape(kind: ElementType) -> &'static dyn Shape {
    match kind {
        ElementType::C3D15 => &Wedge15,
        ElementType::C3D20R => &Hex20,
        _ => unreachable!("composite shells are S6 or S8R"),
    }
}

/// The integration points of each layer, in the local coordinates of the whole solid.
fn layer_rules(kind: ElementType, thicknesses: &[f64]) -> Vec<Vec<Point>> {
    let rule = match kind {
        ElementType::C3D15 => c3d15::LAYER_RULE.to_vec(),
        ElementType::C3D20R => c3d20::integration_points(Integration::Reduced),
        _ => unreachable!("composite shells are S6 or S8R"),
    };
    let total: f64 = thicknesses.iter().sum();
    let mut below = 0.0;
    let mut rules = Vec::with_capacity(thicknesses.len());
    for &thickness in thicknesses {
        let in_layer = |&([xi, eta, zeta], weight): &Point| {
            let height = below + (zeta + 1.0) / 2.0 * thickness;
            let zeta = 2.0 * height / total - 1.0;
            ([xi, eta, zeta], weight * thickness / total)
        };
        rules.push(rule.iter().map(in_layer).collect());
        below += thickness;
    }
    rules
}

/// See [`super::stiffness`]; `layers` holds the thickness and the elasticity of each layer.
pub fn stiffness(
    kind: ElementType,
    coords: &[[f64; 3]],
    layers: &[(f64, ElasticityMatrix)],
) -> Result<ElementStiffness, String> {
    let thicknesses: Vec<f64> = layers.iter().map(|layer| layer.0).collect();
    let size = 3 * coords.len();
    let mut values = vec![0.0; size * size];
    for (rule, (_, d)) in layer_rules(kind, &thicknesses).iter().zip(layers) {
        let layer = isoparametric::stiffness(shape(kind), rule, coords, d)?;
        for (sum, value) in values.iter_mut().zip(layer.values) {
            *sum += value;
        }
    }
    Ok(ElementStiffness { size, values })
}

/// See [`super::element_state`]; `layers` holds the thickness and the evaluation of each layer.
/// The points of the layers follow each other, in the committed points too.
pub fn element_state(
    kind: ElementType,
    coords: &[[f64; 3]],
    u: &[f64],
    layers: &[(f64, Evaluation<'_>)],
) -> Result<ElementState, String> {
    let thicknesses: Vec<f64> = layers.iter().map(|layer| layer.0).collect();
    let rules = layer_rules(kind, &thicknesses);
    let evaluations = layers.iter().map(|(_, evaluation)| evaluation);
    let layers: Vec<_> = rules.iter().map(Vec::as_slice).zip(evaluations).collect();
    isoparametric::layered_element_state(shape(kind), &layers, coords, u)
}

/// See [`super::body_forces`]; `layers` holds the thickness and the body force of each layer.
pub fn body_forces(
    kind: ElementType,
    coords: &[[f64; 3]],
    layers: &[(f64, BodyForce)],
) -> Result<Vec<f64>, String> {
    let thicknesses: Vec<f64> = layers.iter().map(|layer| layer.0).collect();
    let mut forces = vec![0.0; 3 * coords.len()];
    for (rule, (_, force)) in layer_rules(kind, &thicknesses).iter().zip(layers) {
        let layer = isoparametric::body_forces(shape(kind), rule, coords, force)?;
        for (sum, value) in forces.iter_mut().zip(layer) {
            *sum += value;
        }
    }
    Ok(forces)
}

/// See [`super::integration_point_coordinates`].
pub fn integration_point_coordinates(
    kind: ElementType,
    coords: &[[f64; 3]],
    thicknesses: &[f64],
) -> Vec<[f64; 3]> {
    let rules = layer_rules(kind, thicknesses);
    isoparametric::point_coordinates(shape(kind), &rules.concat(), coords)
}

/// See [`super::extrapolate_to_nodes`]: from the points of one layer to the nodes of its solid.
pub fn extrapolate_layer(kind: ElementType, at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    match kind {
        ElementType::C3D15 => c3d15::extrapolate_layer(at_points),
        ElementType::C3D20R => c3d20::extrapolate(Integration::Reduced, at_points),
        _ => unreachable!("composite shells are S6 or S8R"),
    }
}

/// The vector at the local coordinates `at` of the whole solid, from those at its nodes.
pub fn interpolate(kind: ElementType, at: [f64; 3], at_nodes: &[[f64; 3]]) -> [f64; 3] {
    isoparametric::interpolate(&shape(kind).values(at), at_nodes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_layers_share_the_weight_by_their_thickness_from_the_bottom_up() {
        for (kind, volume) in [(ElementType::C3D15, 1.0), (ElementType::C3D20R, 8.0)] {
            let [lower, upper] = layer_rules(kind, &[0.3, 0.1]).try_into().unwrap();
            let weight = |rule: &[Point]| rule.iter().map(|point| point.1).sum::<f64>();
            assert!((weight(&lower) - 0.75 * volume).abs() < 1e-12, "{kind:?}");
            assert!((weight(&upper) - 0.25 * volume).abs() < 1e-12, "{kind:?}");
            assert!(lower.iter().all(|([_, _, zeta], _)| *zeta < 0.5));
            assert!(upper.iter().all(|([_, _, zeta], _)| *zeta > 0.5));
        }
    }

    #[test]
    fn a_layer_extrapolates_a_stress_linear_over_its_thickness_to_its_outer_nodes() {
        let gauss = 1.0 / 3.0_f64.sqrt();
        for (kind, corners) in [(ElementType::C3D15, 3), (ElementType::C3D20R, 4)] {
            let at = |zeta: f64| vec![[zeta, 0.0, 0.0, 0.0, 0.0, 0.0]; corners];
            let points = [at(-gauss), at(gauss)].concat();
            let nodes = extrapolate_layer(kind, &points);
            for (node, expected) in [(0, -1.0), (corners, 1.0)] {
                assert!((nodes[node][0] - expected).abs() < 1e-4, "{kind:?}");
            }
        }
    }
}
