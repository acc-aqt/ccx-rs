//! C3D20 / C3D20R: 20-node serendipity hexahedron (ccx shape20h.f). C3D20 uses 3x3x3 Gauss
//! (gauss3d3) and 3x3 face pressure (gauss2d3); C3D20R uses 2x2x2 (gauss3d2) without
//! hourglass control and 2x2 face pressure (gauss2d2) (e_c3d.f).

use super::face::{self, FacePoint, QUAD_GAUSS_2X2, QUAD_GAUSS_3X3};
use super::isoparametric::{self, Point, Shape};
use super::{BodyForce, ElementState, ElementStiffness, Kinematics, c3d8};
use crate::material::{ElasticityMatrix, MaterialLaw};

const NODES: usize = 20;

#[derive(Debug, Clone, Copy)]
pub enum Integration {
    Full,
    Reduced,
}

/// Natural coordinates of the nodes: corners, then midsides 9(1-2) 10(2-3) 11(3-4) 12(4-1)
/// 13(5-6) 14(6-7) 15(7-8) 16(8-5) 17(1-5) 18(2-6) 19(3-7) 20(4-8).
const NATURAL: [[f64; 3]; NODES] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
    [0.0, -1.0, -1.0],
    [1.0, 0.0, -1.0],
    [0.0, 1.0, -1.0],
    [-1.0, 0.0, -1.0],
    [0.0, -1.0, 1.0],
    [1.0, 0.0, 1.0],
    [0.0, 1.0, 1.0],
    [-1.0, 0.0, 1.0],
    [-1.0, -1.0, 0.0],
    [1.0, -1.0, 0.0],
    [1.0, 1.0, 0.0],
    [-1.0, 1.0, 0.0],
];

/// Face node tables (ccx e_c3d.f `ifaceq`, 0-based): corners, then midsides; outward normal.
pub(super) const FACES: [[usize; 8]; 6] = [
    [3, 2, 1, 0, 10, 9, 8, 11],
    [4, 5, 6, 7, 12, 13, 14, 15],
    [0, 1, 5, 4, 8, 17, 12, 16],
    [1, 2, 6, 5, 9, 18, 13, 17],
    [2, 3, 7, 6, 10, 19, 14, 18],
    [3, 0, 4, 7, 11, 16, 15, 19],
];

struct Hex20;

impl Shape for Hex20 {
    fn values(&self, point: [f64; 3]) -> Vec<f64> {
        shape_functions(point)
    }

    fn derivatives(&self, point: [f64; 3]) -> Vec<[f64; 3]> {
        local_derivatives(point)
    }
}

/// Tensor-product Gauss rule, xi fastest, then eta, then zeta (gauss3d2 / gauss3d3).
fn integration_points(integration: Integration) -> Vec<Point> {
    let g3 = 0.6f64.sqrt();
    let g2 = 1.0 / 3f64.sqrt();
    let rule: &[(f64, f64)] = match integration {
        Integration::Full => &[(-g3, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g3, 5.0 / 9.0)],
        Integration::Reduced => &[(-g2, 1.0), (g2, 1.0)],
    };
    let mut points = Vec::with_capacity(rule.len().pow(3));
    for &(zeta, wz) in rule {
        for &(eta, wy) in rule {
            for &(xi, wx) in rule {
                points.push(([xi, eta, zeta], wx * wy * wz));
            }
        }
    }
    points
}

pub(super) fn face_points(integration: Integration) -> &'static [FacePoint] {
    match integration {
        Integration::Full => &QUAD_GAUSS_3X3,
        Integration::Reduced => &QUAD_GAUSS_2X2,
    }
}

/// Index of the natural coordinate that is zero for a midside node.
fn midside_direction(node: &[f64; 3]) -> Option<usize> {
    node.iter().position(|&c| c == 0.0)
}

fn shape_functions(point: [f64; 3]) -> Vec<f64> {
    NATURAL
        .iter()
        .map(|node| {
            let p = |i: usize| 1.0 + node[i] * point[i];
            match midside_direction(node) {
                None => {
                    let sum: f64 = (0..3).map(|i| node[i] * point[i]).sum();
                    p(0) * p(1) * p(2) * (sum - 2.0) / 8.0
                }
                Some(d) => {
                    let (e, f) = ((d + 1) % 3, (d + 2) % 3);
                    (1.0 - point[d] * point[d]) * p(e) * p(f) / 4.0
                }
            }
        })
        .collect()
}

fn local_derivatives(point: [f64; 3]) -> Vec<[f64; 3]> {
    NATURAL
        .iter()
        .map(|node| {
            let p = |i: usize| 1.0 + node[i] * point[i];
            let mut dn = [0.0; 3];
            match midside_direction(node) {
                None => {
                    let sum: f64 = (0..3).map(|i| node[i] * point[i]).sum();
                    for (i, dni) in dn.iter_mut().enumerate() {
                        let (e, f) = ((i + 1) % 3, (i + 2) % 3);
                        *dni = node[i] * p(e) * p(f) * (sum - 2.0 + p(i)) / 8.0;
                    }
                }
                Some(d) => {
                    let (e, f) = ((d + 1) % 3, (d + 2) % 3);
                    let bubble = 1.0 - point[d] * point[d];
                    dn[d] = -2.0 * point[d] * p(e) * p(f) / 4.0;
                    dn[e] = bubble * node[e] * p(f) / 4.0;
                    dn[f] = bubble * p(e) * node[f] / 4.0;
                }
            }
            dn
        })
        .collect()
}

pub fn stiffness(
    integration: Integration,
    coords: &[[f64; 3]],
    d: &ElasticityMatrix,
) -> Result<ElementStiffness, String> {
    isoparametric::stiffness(&Hex20, &integration_points(integration), coords, d)
}

pub fn element_state(
    integration: Integration,
    kinematics: Kinematics,
    coords: &[[f64; 3]],
    u: &[f64],
    law: &dyn MaterialLaw,
) -> Result<ElementState, String> {
    isoparametric::element_state(
        &Hex20,
        &integration_points(integration),
        kinematics,
        coords,
        u,
        law,
    )
}

pub fn pressure_forces(
    integration: Integration,
    coords: &[[f64; 3]],
    face: usize,
    pressure: f64,
) -> Vec<f64> {
    let nodes = FACES[face - 1];
    let face_coords = nodes.map(|n| coords[n]);
    let face_forces = face::quad8_pressure(&face_coords, pressure, face_points(integration));
    face::scatter(NODES, &nodes, &face_forces)
}

pub fn body_forces(
    integration: Integration,
    coords: &[[f64; 3]],
    force: &BodyForce,
) -> Result<Vec<f64>, String> {
    isoparametric::body_forces(&Hex20, &integration_points(integration), coords, force)
}

pub fn integration_point_coordinates(
    integration: Integration,
    coords: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    isoparametric::point_coordinates(&Hex20, &integration_points(integration), coords)
}

/// Corners of the edges of midside nodes 9..20, 0-based (extrapolate.f `nonei20`).
pub const MIDSIDE_EDGES: [[usize; 2]; 12] = [
    [0, 1],
    [1, 2],
    [2, 3],
    [3, 0],
    [4, 5],
    [5, 6],
    [6, 7],
    [7, 4],
    [0, 4],
    [1, 5],
    [2, 6],
    [3, 7],
];

/// ccx extrapolate.f `a27`: 3x3x3 integration points to all 20 nodes, literal values,
/// `A27[node][ip]`.
#[rustfmt::skip]
const A27: [[f64; 27]; NODES] = [
    [2.37499, -0.31246, -0.12559, -0.31246, -0.48824, 0.31481, -0.12559, 0.31481, -0.16145, -0.31246, -0.48824, 0.31481, -0.48824, -0.29630, 0.22898, 0.31481, 0.22898, -0.16902, -0.12559, 0.31481, -0.16145, 0.31481, 0.22898, -0.16902, -0.16145, -0.16902, 0.11575],
    [-0.12559, -0.31246, 2.37499, 0.31481, -0.48824, -0.31246, -0.16145, 0.31481, -0.12559, 0.31481, -0.48824, -0.31246, 0.22898, -0.29630, -0.48824, -0.16902, 0.22898, 0.31481, -0.16145, 0.31481, -0.12559, -0.16902, 0.22898, 0.31481, 0.11575, -0.16902, -0.16145],
    [-0.16145, 0.31481, -0.12559, 0.31481, -0.48824, -0.31246, -0.12559, -0.31246, 2.37499, -0.16902, 0.22898, 0.31481, 0.22898, -0.29630, -0.48824, 0.31481, -0.48824, -0.31246, 0.11575, -0.16902, -0.16145, -0.16902, 0.22898, 0.31481, -0.16145, 0.31481, -0.12559],
    [-0.12559, 0.31481, -0.16145, -0.31246, -0.48824, 0.31481, 2.37499, -0.31246, -0.12559, 0.31481, 0.22898, -0.16902, -0.48824, -0.29630, 0.22898, -0.31246, -0.48824, 0.31481, -0.16145, -0.16902, 0.11575, 0.31481, 0.22898, -0.16902, -0.12559, 0.31481, -0.16145],
    [-0.12559, 0.31481, -0.16145, 0.31481, 0.22898, -0.16902, -0.16145, -0.16902, 0.11575, -0.31246, -0.48824, 0.31481, -0.48824, -0.29630, 0.22898, 0.31481, 0.22898, -0.16902, 2.37499, -0.31246, -0.12559, -0.31246, -0.48824, 0.31481, -0.12559, 0.31481, -0.16145],
    [-0.16145, 0.31481, -0.12559, -0.16902, 0.22898, 0.31481, 0.11575, -0.16902, -0.16145, 0.31481, -0.48824, -0.31246, 0.22898, -0.29630, -0.48824, -0.16902, 0.22898, 0.31481, -0.12559, -0.31246, 2.37499, 0.31481, -0.48824, -0.31246, -0.16145, 0.31481, -0.12559],
    [0.11575, -0.16902, -0.16145, -0.16902, 0.22898, 0.31481, -0.16145, 0.31481, -0.12559, -0.16902, 0.22898, 0.31481, 0.22898, -0.29630, -0.48824, 0.31481, -0.48824, -0.31246, -0.16145, 0.31481, -0.12559, 0.31481, -0.48824, -0.31246, -0.12559, -0.31246, 2.37499],
    [-0.16145, -0.16902, 0.11575, 0.31481, 0.22898, -0.16902, -0.12559, 0.31481, -0.16145, 0.31481, 0.22898, -0.16902, -0.48824, -0.29630, 0.22898, -0.31246, -0.48824, 0.31481, -0.12559, 0.31481, -0.16145, -0.31246, -0.48824, 0.31481, 2.37499, -0.31246, -0.12559],
    [0.32628, 1.28439, 0.32628, -0.27072, 0.05556, -0.27072, 0.11111, -0.19444, 0.11111, -0.27072, 0.05556, -0.27072, -0.22222, -0.11111, -0.22222, 0.15961, 0.05556, 0.15961, 0.11111, -0.19444, 0.11111, 0.15961, 0.05556, 0.15961, -0.10405, -0.00661, -0.10405],
    [0.11111, -0.27072, 0.32628, -0.19444, 0.05556, 1.28439, 0.11111, -0.27072, 0.32628, 0.15961, -0.22222, -0.27072, 0.05556, -0.11111, 0.05556, 0.15961, -0.22222, -0.27072, -0.10405, 0.15961, 0.11111, -0.00661, 0.05556, -0.19444, -0.10405, 0.15961, 0.11111],
    [0.11111, -0.19444, 0.11111, -0.27072, 0.05556, -0.27072, 0.32628, 1.28439, 0.32628, 0.15961, 0.05556, 0.15961, -0.22222, -0.11111, -0.22222, -0.27072, 0.05556, -0.27072, -0.10405, -0.00661, -0.10405, 0.15961, 0.05556, 0.15961, 0.11111, -0.19444, 0.11111],
    [0.32628, -0.27072, 0.11111, 1.28439, 0.05556, -0.19444, 0.32628, -0.27072, 0.11111, -0.27072, -0.22222, 0.15961, 0.05556, -0.11111, 0.05556, -0.27072, -0.22222, 0.15961, 0.11111, 0.15961, -0.10405, -0.19444, 0.05556, -0.00661, 0.11111, 0.15961, -0.10405],
    [0.11111, -0.19444, 0.11111, 0.15961, 0.05556, 0.15961, -0.10405, -0.00661, -0.10405, -0.27072, 0.05556, -0.27072, -0.22222, -0.11111, -0.22222, 0.15961, 0.05556, 0.15961, 0.32628, 1.28439, 0.32628, -0.27072, 0.05556, -0.27072, 0.11111, -0.19444, 0.11111],
    [-0.10405, 0.15961, 0.11111, -0.00661, 0.05556, -0.19444, -0.10405, 0.15961, 0.11111, 0.15961, -0.22222, -0.27072, 0.05556, -0.11111, 0.05556, 0.15961, -0.22222, -0.27072, 0.11111, -0.27072, 0.32628, -0.19444, 0.05556, 1.28439, 0.11111, -0.27072, 0.32628],
    [-0.10405, -0.00661, -0.10405, 0.15961, 0.05556, 0.15961, 0.11111, -0.19444, 0.11111, 0.15961, 0.05556, 0.15961, -0.22222, -0.11111, -0.22222, -0.27072, 0.05556, -0.27072, 0.11111, -0.19444, 0.11111, -0.27072, 0.05556, -0.27072, 0.32628, 1.28439, 0.32628],
    [0.11111, 0.15961, -0.10405, -0.19444, 0.05556, -0.00661, 0.11111, 0.15961, -0.10405, -0.27072, -0.22222, 0.15961, 0.05556, -0.11111, 0.05556, -0.27072, -0.22222, 0.15961, 0.32628, -0.27072, 0.11111, 1.28439, 0.05556, -0.19444, 0.32628, -0.27072, 0.11111],
    [0.32628, -0.27072, 0.11111, -0.27072, -0.22222, 0.15961, 0.11111, 0.15961, -0.10405, 1.28439, 0.05556, -0.19444, 0.05556, -0.11111, 0.05556, -0.19444, 0.05556, -0.00661, 0.32628, -0.27072, 0.11111, -0.27072, -0.22222, 0.15961, 0.11111, 0.15961, -0.10405],
    [0.11111, -0.27072, 0.32628, 0.15961, -0.22222, -0.27072, -0.10405, 0.15961, 0.11111, -0.19444, 0.05556, 1.28439, 0.05556, -0.11111, 0.05556, -0.00661, 0.05556, -0.19444, 0.11111, -0.27072, 0.32628, 0.15961, -0.22222, -0.27072, -0.10405, 0.15961, 0.11111],
    [-0.10405, 0.15961, 0.11111, 0.15961, -0.22222, -0.27072, 0.11111, -0.27072, 0.32628, -0.00661, 0.05556, -0.19444, 0.05556, -0.11111, 0.05556, -0.19444, 0.05556, 1.28439, -0.10405, 0.15961, 0.11111, 0.15961, -0.22222, -0.27072, 0.11111, -0.27072, 0.32628],
    [0.11111, 0.15961, -0.10405, -0.27072, -0.22222, 0.15961, 0.32628, -0.27072, 0.11111, -0.19444, 0.05556, -0.00661, 0.05556, -0.11111, 0.05556, 1.28439, 0.05556, -0.19444, 0.11111, 0.15961, -0.10405, -0.27072, -0.22222, 0.15961, 0.32628, -0.27072, 0.11111],
];

/// Integration-point tensors extrapolated to the 20 nodes (extrapolate.f): C3D20 maps its 27
/// points straight to all nodes; C3D20R maps its 8 points to the corners like C3D8 and
/// gives each midside node the mean of its edge corners.
pub fn extrapolate(integration: Integration, at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    match integration {
        Integration::Full => super::extrapolate_with(&A27, at_points),
        Integration::Reduced => {
            let mut nodal = c3d8::extrapolate(at_points);
            super::push_midside_means(&mut nodal, &MIDSIDE_EDGES);
            nodal
        }
    }
}
