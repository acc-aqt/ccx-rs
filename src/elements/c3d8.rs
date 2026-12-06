//! C3D8: 8-node trilinear hexahedron, full 2x2x2 Gauss integration (ccx shape8h.f,
//! gauss3d2, e_c3d.f). Strain order xx, yy, zz, xy, xz, yz with engineering shear.

use super::face::{self, FacePoint, QUAD_GAUSS_2X2};
use super::isoparametric::{self, Point, Shape};
use super::{BodyForce, ElementState, ElementStiffness, Kinematics};
use crate::material::{ElasticityMatrix, MaterialLaw};

pub(super) const NODES: usize = 8;

/// Natural coordinates of the corner nodes (Abaqus/ccx numbering).
const CORNERS: [[f64; 3]; NODES] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
];

/// Face node tables (ccx e_c3d.f `ifaceq`, 0-based), ordered for an outward normal.
pub(super) const FACES: [[usize; 4]; 6] = [
    [3, 2, 1, 0],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [3, 0, 4, 7],
];

/// ccx extrapolate.f `a8` (literal rounded values), rows = nodes, columns = integration
/// points in gauss3d2 order.
const EXTRAPOLATION: [[f64; 8]; NODES] = [
    [2.549, -0.683, -0.683, 0.183, -0.683, 0.183, 0.183, -0.04904],
    [-0.683, 2.549, 0.183, -0.683, 0.183, -0.683, -0.04904, 0.183],
    [0.183, -0.683, -0.683, 2.549, -0.04904, 0.183, 0.183, -0.683],
    [-0.683, 0.183, 2.549, -0.683, 0.183, -0.04904, -0.683, 0.183],
    [-0.683, 0.183, 0.183, -0.04904, 2.549, -0.683, -0.683, 0.183],
    [0.183, -0.683, -0.04904, 0.183, -0.683, 2.549, 0.183, -0.683],
    [-0.04904, 0.183, 0.183, -0.683, 0.183, -0.683, -0.683, 2.549],
    [0.183, -0.04904, -0.683, 0.183, -0.683, 0.183, 2.549, -0.683],
];

pub(super) struct Hex8;

impl Shape for Hex8 {
    fn values(&self, [xi, eta, zeta]: [f64; 3]) -> Vec<f64> {
        CORNERS
            .iter()
            .map(|[a, b, c]| (1.0 + a * xi) * (1.0 + b * eta) * (1.0 + c * zeta) / 8.0)
            .collect()
    }

    fn derivatives(&self, [xi, eta, zeta]: [f64; 3]) -> Vec<[f64; 3]> {
        CORNERS
            .iter()
            .map(|[a, b, c]| {
                [
                    a * (1.0 + b * eta) * (1.0 + c * zeta) / 8.0,
                    b * (1.0 + a * xi) * (1.0 + c * zeta) / 8.0,
                    c * (1.0 + a * xi) * (1.0 + b * eta) / 8.0,
                ]
            })
            .collect()
    }
}

/// gauss3d2 order: xi fastest, then eta, then zeta; all weights are 1.
pub(super) fn integration_points() -> [Point; 8] {
    let g = 1.0 / 3f64.sqrt();
    std::array::from_fn(|index| {
        let sign = |bit: usize| if index >> bit & 1 == 0 { -g } else { g };
        ([sign(0), sign(1), sign(2)], 1.0)
    })
}

pub fn stiffness(coords: &[[f64; 3]], d: &ElasticityMatrix) -> Result<ElementStiffness, String> {
    isoparametric::stiffness(&Hex8, &integration_points(), coords, d)
}

pub fn element_state(
    kinematics: Kinematics,
    coords: &[[f64; 3]],
    u: &[f64],
    law: &dyn MaterialLaw,
) -> Result<ElementState, String> {
    isoparametric::element_state(&Hex8, &integration_points(), kinematics, coords, u, law)
}

pub fn pressure_forces(coords: &[[f64; 3]], face: usize, pressure: f64) -> Vec<f64> {
    quad_face_forces(coords, face, pressure, &QUAD_GAUSS_2X2)
}

/// Nodal forces of a pressure on a quad face, integrated with `points` (C3D8 and C3D8R).
pub(super) fn quad_face_forces(
    coords: &[[f64; 3]],
    face: usize,
    pressure: f64,
    points: &[FacePoint],
) -> Vec<f64> {
    let nodes = FACES[face - 1];
    let corners = nodes.map(|n| coords[n]);
    let face_forces = face::quad4_pressure(&corners, pressure, points);
    face::scatter(coords.len(), &nodes, &face_forces)
}

pub fn body_forces(coords: &[[f64; 3]], force: &BodyForce) -> Result<Vec<f64>, String> {
    isoparametric::body_forces(&Hex8, &integration_points(), coords, force)
}

pub fn integration_point_coordinates(coords: &[[f64; 3]]) -> Vec<[f64; 3]> {
    isoparametric::point_coordinates(&Hex8, &integration_points(), coords)
}

/// Integration-point tensors extrapolated to the nodes.
pub fn extrapolate(at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    super::extrapolate_with(&EXTRAPOLATION, at_points)
}
