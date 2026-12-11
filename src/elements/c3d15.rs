//! C3D15: 15-node quadratic wedge, 9-point rule gauss3d8 (ccx shape15w.f, e_c3d.f).
//! Corners as C3D6; midsides 7(1-2) 8(2-3) 9(3-1) 10(4-5) 11(5-6) 12(6-4) 13(1-4)
//! 14(2-5) 15(3-6).

use super::face::{self, Face, FaceShape};
use super::isoparametric::{self, Point, Shape};
use super::{BodyForce, ElementState, ElementStiffness, ElementType, Evaluation};
use crate::material::ElasticityMatrix;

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

pub(super) struct Wedge15;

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

pub fn stiffness(coords: &[[f64; 3]], d: &ElasticityMatrix) -> Result<ElementStiffness, String> {
    isoparametric::stiffness(&Wedge15, &RULE, coords, d)
}

pub fn element_state(
    evaluation: &Evaluation<'_>,
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<ElementState, String> {
    isoparametric::element_state(&Wedge15, &RULE, evaluation, coords, u)
}

pub fn body_forces(coords: &[[f64; 3]], force: &BodyForce) -> Result<Vec<f64>, String> {
    isoparametric::body_forces(&Wedge15, &RULE, coords, force)
}

pub fn integration_point_coordinates(coords: &[[f64; 3]]) -> Vec<[f64; 3]> {
    isoparametric::point_coordinates(&Wedge15, &RULE, coords)
}

pub fn pressure_forces(coords: &[[f64; 3]], face: &Face, pressure: f64) -> Vec<f64> {
    let face_forces = match face.shape {
        FaceShape::Tri6 => {
            face::tri6_pressure(&face.coords(coords), pressure, face.points).to_vec()
        }
        FaceShape::Quad8 => {
            face::quad8_pressure(&face.coords(coords), pressure, face.points).to_vec()
        }
        FaceShape::Tri3 | FaceShape::Quad4 => unreachable!("C3D15 faces are quadratic"),
    };
    face::scatter(coords.len(), face.nodes, &face_forces)
}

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

/// ccx gauss3d10 / weight3d10 literals, the rule of a layer of a composite S6: 3-point triangle
/// rule (fastest) times 2-point Gauss in zeta.
pub(super) const LAYER_RULE: [Point; 6] = {
    const A: f64 = 0.166_666_666_666_667;
    const B: f64 = 0.666_666_666_666_667;
    const G: f64 = 0.577_350_269_189_626;
    const W: f64 = 0.166_666_666_666_666;
    [
        ([A, A, -G], W),
        ([B, A, -G], W),
        ([A, B, -G], W),
        ([A, A, G], W),
        ([B, A, G], W),
        ([A, B, G], W),
    ]
};

/// ccx extrapolate.f `a6` (literal values, rows = corner nodes, columns = gauss3d10 points).
#[rustfmt::skip]
const LAYER_EXTRAPOLATION: [[f64; 6]; 6] = [
    [2.04904, -0.34151, -0.34151, -0.54904, 0.09151, 0.09151],
    [0.0, 1.70753, -0.34151, 0.0, -0.45753, 0.09151],
    [0.0, -0.34151, 1.70753, 0.0, 0.09151, -0.45753],
    [-0.54904, 0.09151, 0.09151, 2.04904, -0.34151, -0.34151],
    [0.0, -0.45753, 0.09151, 0.0, 1.70753, -0.34151],
    [0.0, 0.09151, -0.45753, 0.0, -0.34151, 1.70753],
];

/// As [`extrapolate`], from the points of one layer of a composite S6 to the solid the `.frd`
/// file shows for it.
pub(super) fn extrapolate_layer(at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    let mut nodes = super::extrapolate_with(&LAYER_EXTRAPOLATION, at_points);
    super::push_midside_means(&mut nodes, ElementType::C3D15.spec().midside_edges);
    nodes
}

/// Integration-point tensors extrapolated to the corners; midside nodes get the mean of
/// their edge corners.
pub fn extrapolate(at_points: &[[f64; 6]]) -> Vec<[f64; 6]> {
    let mut nodes = super::extrapolate_with(&EXTRAPOLATION, at_points);
    super::push_midside_means(&mut nodes, ElementType::C3D15.spec().midside_edges);
    nodes
}
