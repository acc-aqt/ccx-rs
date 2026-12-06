//! C3D15: 15-node quadratic wedge, 9-point rule gauss3d8 (ccx shape15w.f, e_c3d.f).
//! Corners as C3D6; midsides 7(1-2) 8(2-3) 9(3-1) 10(4-5) 11(5-6) 12(6-4) 13(1-4)
//! 14(2-5) 15(3-6).

use super::face::{self, QUAD_GAUSS_2X2, TRI_GAUSS_3};
use super::isoparametric::{self, Point, Shape};
use super::{BodyForce, ElementState, ElementStiffness, Kinematics};
use crate::material::{ElasticityMatrix, MaterialLaw};

/// ccx gauss3d8 / weight3d8 literals: 3-point triangle rule (fastest) times 3-point Gauss
/// in zeta.
const RULE: [Point; 9] = {
    const A: f64 = 0.166_666_666_666_667;
    const B: f64 = 0.666_666_666_666_667;
    const G: f64 = 0.774_596_669_241_483;
    const W1: f64 = 0.092_592_592_592_593;
    const W2: f64 = 0.148_148_148_148_148;
    [
        ([A, A, -G], W1),
        ([B, A, -G], W1),
        ([A, B, -G], W1),
        ([A, A, 0.0], W2),
        ([B, A, 0.0], W2),
        ([A, B, 0.0], W2),
        ([A, A, G], W1),
        ([B, A, G], W1),
        ([A, B, G], W1),
    ]
};

struct Wedge15;

impl Shape for Wedge15 {
    fn values(&self, point: [f64; 3]) -> Vec<f64> {
        shape_functions(point).0
    }

    fn derivatives(&self, point: [f64; 3]) -> Vec<[f64; 3]> {
        shape_functions(point).1
    }
}

/// shape15w.f: N and dN/d(xi, eta, zeta).
fn shape_functions([xi, et, ze]: [f64; 3]) -> (Vec<f64>, Vec<[f64; 3]>) {
    let a = 1.0 - xi - et;
    let (zm, zp, zz) = (1.0 - ze, 1.0 + ze, 1.0 - ze * ze);
    let n = vec![
        -0.5 * a * zm * (2.0 * xi + 2.0 * et + ze),
        0.5 * xi * zm * (2.0 * xi - 2.0 - ze),
        0.5 * et * zm * (2.0 * et - 2.0 - ze),
        -0.5 * a * zp * (2.0 * xi + 2.0 * et - ze),
        0.5 * xi * zp * (2.0 * xi - 2.0 + ze),
        0.5 * et * zp * (2.0 * et - 2.0 + ze),
        2.0 * xi * a * zm,
        2.0 * xi * et * zm,
        2.0 * et * a * zm,
        2.0 * xi * a * zp,
        2.0 * xi * et * zp,
        2.0 * et * a * zp,
        a * zz,
        xi * zz,
        et * zz,
    ];
    let dn = vec![
        [
            0.5 * zm * (4.0 * xi + 4.0 * et + ze - 2.0),
            0.5 * zm * (4.0 * xi + 4.0 * et + ze - 2.0),
            a * (xi + et + ze - 0.5),
        ],
        [0.5 * zm * (4.0 * xi - ze - 2.0), 0.0, xi * (-xi + ze + 0.5)],
        [0.0, 0.5 * zm * (4.0 * et - ze - 2.0), et * (-et + ze + 0.5)],
        [
            0.5 * zp * (4.0 * xi + 4.0 * et - ze - 2.0),
            0.5 * zp * (4.0 * xi + 4.0 * et - ze - 2.0),
            a * (-xi - et + ze + 0.5),
        ],
        [0.5 * zp * (4.0 * xi + ze - 2.0), 0.0, xi * (xi + ze - 0.5)],
        [0.0, 0.5 * zp * (4.0 * et + ze - 2.0), et * (et + ze - 0.5)],
        [
            2.0 * zm * (1.0 - 2.0 * xi - et),
            -2.0 * xi * zm,
            -2.0 * xi * a,
        ],
        [2.0 * et * zm, 2.0 * xi * zm, -2.0 * xi * et],
        [
            -2.0 * et * zm,
            2.0 * zm * (1.0 - xi - 2.0 * et),
            -2.0 * et * a,
        ],
        [
            2.0 * zp * (1.0 - 2.0 * xi - et),
            -2.0 * xi * zp,
            2.0 * xi * a,
        ],
        [2.0 * et * zp, 2.0 * xi * zp, 2.0 * xi * et],
        [
            -2.0 * et * zp,
            2.0 * zp * (1.0 - xi - 2.0 * et),
            2.0 * et * a,
        ],
        [-zz, -zz, -2.0 * a * ze],
        [zz, 0.0, -2.0 * xi * ze],
        [0.0, zz, -2.0 * et * ze],
    ];
    (n, dn)
}

/// Face node tables (ccx e_c3d.f `ifacew`, 0-based), corners then midsides, ordered for an
/// outward normal. Faces 1-2 are triangles, 3-5 quads.
pub(super) const TRIANGLES: [[usize; 6]; 2] = [[0, 2, 1, 8, 7, 6], [3, 4, 5, 9, 10, 11]];
pub(super) const QUADS: [[usize; 8]; 3] = [
    [0, 1, 4, 3, 6, 13, 9, 12],
    [1, 2, 5, 4, 7, 14, 10, 13],
    [3, 5, 2, 0, 11, 14, 8, 12],
];

pub fn stiffness(coords: &[[f64; 3]], d: &ElasticityMatrix) -> Result<ElementStiffness, String> {
    isoparametric::stiffness(&Wedge15, &RULE, coords, d)
}

pub fn element_state(
    kinematics: Kinematics,
    coords: &[[f64; 3]],
    u: &[f64],
    law: &dyn MaterialLaw,
) -> Result<ElementState, String> {
    isoparametric::element_state(&Wedge15, &RULE, kinematics, coords, u, law)
}

pub fn body_forces(coords: &[[f64; 3]], force: &BodyForce) -> Result<Vec<f64>, String> {
    isoparametric::body_forces(&Wedge15, &RULE, coords, force)
}

pub fn integration_point_coordinates(coords: &[[f64; 3]]) -> Vec<[f64; 3]> {
    isoparametric::point_coordinates(&Wedge15, &RULE, coords)
}

/// Triangular faces use the 3-point gauss2d5 rule, quad faces 2x2 gauss2d2.
pub fn pressure_forces(coords: &[[f64; 3]], face: usize, pressure: f64) -> Vec<f64> {
    let (nodes, face_forces): (&[usize], Vec<[f64; 3]>) = if face <= 2 {
        let nodes = &TRIANGLES[face - 1];
        let points = nodes.map(|n| coords[n]);
        (
            nodes,
            face::tri6_pressure(&points, pressure, &TRI_GAUSS_3).to_vec(),
        )
    } else {
        let nodes = &QUADS[face - 3];
        let points = nodes.map(|n| coords[n]);
        (
            nodes,
            face::quad8_pressure(&points, pressure, &QUAD_GAUSS_2X2).to_vec(),
        )
    };
    face::scatter(coords.len(), nodes, &face_forces)
}

/// Midside nodes 7..15 as 0-based (corner, corner) pairs (extrapolate.f `nonei15`).
pub const MIDSIDE_EDGES: [[usize; 2]; 9] = [
    [0, 1],
    [1, 2],
    [2, 0],
    [3, 4],
    [4, 5],
    [5, 3],
    [0, 3],
    [1, 4],
    [2, 5],
];

/// ccx extrapolate.f `a9` (literal values, rows = corner nodes, columns = gauss3d8 points).
const EXTRAPOLATION: [[f64; 9]; 6] = [
    [
        1.63138, -0.32628, -0.32628, 0.55556, -0.11111, -0.11111, -0.52027, 0.10405, 0.10405,
    ],
    [
        -0.32628, 1.63138, -0.32628, -0.11111, 0.55556, -0.11111, 0.10405, -0.52027, 0.10405,
    ],
    [
        -0.32628, -0.32628, 1.63138, -0.11111, -0.11111, 0.55556, 0.10405, 0.10405, -0.52027,
    ],
    [
        -0.52027, 0.10405, 0.10405, 0.55556, -0.11111, -0.11111, 1.63138, -0.32628, -0.32628,
    ],
    [
        0.10405, -0.52027, 0.10405, -0.11111, 0.55556, -0.11111, -0.32628, 1.63138, -0.32628,
    ],
    [
        0.10405, 0.10405, -0.52027, -0.11111, -0.11111, 0.55556, -0.32628, -0.32628, 1.63138,
    ],
];

/// Integration-point tensors extrapolated to the corners; midside nodes get the mean of
/// their edge corners.
pub fn extrapolate(at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    let mut nodes = super::extrapolate_with(&EXTRAPOLATION, at_points);
    super::push_midside_means(&mut nodes, &MIDSIDE_EDGES);
    nodes
}
