//! C3D6: 6-node linear wedge, 2-point rule gauss3d7 (ccx shape6w.f, e_c3d.f).
//! Triangle (xi, eta) with node 1 at (0,0), 2 at (1,0), 3 at (0,1); zeta = -1 for
//! nodes 1-3 and +1 for nodes 4-6.

use super::face::{self, Face, FaceShape};
use super::isoparametric::{self, Point, Shape};
use super::{BodyForce, ElementState, ElementStiffness, Evaluation};
use crate::material::ElasticityMatrix;

/// ccx gauss3d7 / weight3d7 literals: triangle centroid at zeta = -+1/sqrt(3).
const RULE: [Point; 2] = {
    const T: f64 = 0.333_333_333_333_333;
    const G: f64 = 0.577_350_269_189_626;
    [([T, T, -G], 0.5), ([T, T, G], 0.5)]
};

/// ccx extrapolate.f `a2` literals (rows = nodes, columns = integration points). ccx maps
/// the upper point to nodes 2, 4 and 6; reproduced as is so the .frd matches ccx.
const EXTRAPOLATION: [[f64; 2]; 6] = [
    [1.1455, -0.1455],
    [-0.1455, 1.1455],
    [1.1455, -0.1455],
    [-0.1455, 1.1455],
    [1.1455, -0.1455],
    [-0.1455, 1.1455],
];

struct Wedge6;

impl Shape for Wedge6 {
    fn values(&self, [xi, eta, zeta]: [f64; 3]) -> Vec<f64> {
        let a = 1.0 - xi - eta;
        let (lo, hi) = (0.5 * (1.0 - zeta), 0.5 * (1.0 + zeta));
        vec![a * lo, xi * lo, eta * lo, a * hi, xi * hi, eta * hi]
    }

    fn derivatives(&self, [xi, eta, zeta]: [f64; 3]) -> Vec<[f64; 3]> {
        let a = 1.0 - xi - eta;
        let (lo, hi) = (0.5 * (1.0 - zeta), 0.5 * (1.0 + zeta));
        vec![
            [-lo, -lo, -0.5 * a],
            [lo, 0.0, -0.5 * xi],
            [0.0, lo, -0.5 * eta],
            [-hi, -hi, 0.5 * a],
            [hi, 0.0, 0.5 * xi],
            [0.0, hi, 0.5 * eta],
        ]
    }
}

pub fn stiffness(coords: &[[f64; 3]], d: &ElasticityMatrix) -> Result<ElementStiffness, String> {
    isoparametric::stiffness(&Wedge6, &RULE, coords, d)
}

pub fn element_state(
    evaluation: &Evaluation<'_>,
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<ElementState, String> {
    isoparametric::element_state(&Wedge6, &RULE, evaluation, coords, u)
}

pub fn body_forces(coords: &[[f64; 3]], force: &BodyForce) -> Result<Vec<f64>, String> {
    isoparametric::body_forces(&Wedge6, &RULE, coords, force)
}

pub fn integration_point_coordinates(coords: &[[f64; 3]]) -> Vec<[f64; 3]> {
    isoparametric::point_coordinates(&Wedge6, &RULE, coords)
}

pub fn pressure_forces(coords: &[[f64; 3]], face: &Face, pressure: f64) -> Vec<f64> {
    let face_forces = match face.shape {
        FaceShape::Tri3 => {
            face::tri3_pressure(&face.coords(coords), pressure, face.points).to_vec()
        }
        FaceShape::Quad4 => {
            face::quad4_pressure(&face.coords(coords), pressure, face.points).to_vec()
        }
        FaceShape::Tri6 | FaceShape::Quad8 => unreachable!("C3D6 faces are linear"),
    };
    face::scatter(coords.len(), face.nodes, &face_forces)
}

/// Integration-point tensors extrapolated to the six nodes (extrapolate.f).
pub fn extrapolate(at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    super::extrapolate_with(&EXTRAPOLATION, at_points)
}
