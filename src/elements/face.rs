//! Face-load integration shared by the solid elements (ccx e_c3d.f face loop,
//! shape4q.f). Face nodes are given in the element's face-table order, which makes
//! `t_xi x t_eta` the outward normal scaled by the area Jacobian.

use super::isoparametric::interpolate;
use crate::material::cross;

/// A face integration point: natural coordinates (xi, eta) and weight.
pub type FacePoint = ([f64; 2], f64);

/// ccx gauss2d2: 2x2 Gauss, xi fastest; all weights are 1.
pub const QUAD_GAUSS_2X2: [FacePoint; 4] = {
    const G: f64 = 0.577_350_269_189_625_8;
    [
        ([-G, -G], 1.0),
        ([G, -G], 1.0),
        ([-G, G], 1.0),
        ([G, G], 1.0),
    ]
};

/// ccx gauss2d1: one point at the face centre, weight 4.
pub const QUAD_GAUSS_1: [FacePoint; 1] = [([0.0, 0.0], 4.0)];

/// Natural coordinates of the 4-node quad face corners (shape4q.f).
pub const QUAD4_CORNERS: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];

/// Nodal forces on a bilinear quad face: `f_a = -N_a p (t_xi x t_eta) w` summed over `points`.
pub fn quad4_pressure(
    corners: &[[f64; 3]; 4],
    pressure: f64,
    points: &[FacePoint],
) -> [[f64; 3]; 4] {
    let mut forces = [[0.0; 3]; 4];
    for &([xi, eta], weight) in points {
        let (shape, derivatives) = shape_functions(FaceShape::Quad4, xi, eta);
        add_face_point(&mut forces, corners, &shape, &derivatives, pressure, weight);
    }
    forces
}

/// ccx gauss2d4: 1-point triangle rule in area coordinates (xi, eta), ccx literals.
pub const TRI_GAUSS_1: [FacePoint; 1] = [([0.333_333_333_333_333, 0.333_333_333_333_333], 0.5)];

/// ccx gauss2d5: 3-point triangle rule, ccx literals.
pub const TRI_GAUSS_3: [FacePoint; 3] = {
    const A: f64 = 0.166_666_666_666_667;
    const B: f64 = 0.666_666_666_666_667;
    const W: f64 = 0.166_666_666_666_666;
    [([A, A], W), ([B, A], W), ([A, B], W)]
};

/// Nodal forces on a linear triangle face (shape3tri.f, corners 1, 2, 3 at (0,0), (1,0),
/// (0,1)): `f_a = -N_a p (t_xi x t_eta) w` summed over `points`.
pub fn tri3_pressure(
    corners: &[[f64; 3]; 3],
    pressure: f64,
    points: &[FacePoint],
) -> [[f64; 3]; 3] {
    let mut forces = [[0.0; 3]; 3];
    for &([xi, eta], weight) in points {
        let (shape, derivatives) = shape_functions(FaceShape::Tri3, xi, eta);
        add_face_point(&mut forces, corners, &shape, &derivatives, pressure, weight);
    }
    forces
}

/// Nodal forces on a quadratic triangle face (shape6tri.f): corners 1-3, then midside
/// nodes 4 (1-2), 5 (2-3), 6 (3-1).
pub fn tri6_pressure(nodes: &[[f64; 3]; 6], pressure: f64, points: &[FacePoint]) -> [[f64; 3]; 6] {
    let mut forces = [[0.0; 3]; 6];
    for &([xi, eta], weight) in points {
        let (shape, derivatives) = shape_functions(FaceShape::Tri6, xi, eta);
        add_face_point(&mut forces, nodes, &shape, &derivatives, pressure, weight);
    }
    forces
}

/// Adds one integration point's `-N_a p (t_xi x t_eta) w` to `forces`, given the face shape
/// functions and their (xi, eta) derivatives at the point.
fn add_face_point(
    forces: &mut [[f64; 3]],
    nodes: &[[f64; 3]],
    shape: &[f64],
    derivatives: &[[f64; 2]],
    pressure: f64,
    weight: f64,
) {
    let normal = area_normal(nodes, derivatives);
    for (force, n_a) in forces.iter_mut().zip(shape) {
        for j in 0..3 {
            force[j] -= n_a * pressure * normal[j] * weight;
        }
    }
}

/// `t_xi x t_eta`: the outward normal scaled by the area Jacobian (ccx `xsj2`).
fn area_normal(nodes: &[[f64; 3]], derivatives: &[[f64; 2]]) -> [f64; 3] {
    let mut t_xi = [0.0; 3];
    let mut t_eta = [0.0; 3];
    for (&[dn_dxi, dn_deta], x) in derivatives.iter().zip(nodes) {
        for j in 0..3 {
            t_xi[j] += dn_dxi * x[j];
            t_eta[j] += dn_deta * x[j];
        }
    }
    cross(t_xi, t_eta)
}

/// ccx gauss2d3: 3x3 Gauss, xi fastest; weights are products of 5/9, 8/9, 5/9.
pub const QUAD_GAUSS_3X3: [FacePoint; 9] = {
    const G: f64 = 0.774_596_669_241_483_4;
    const COORDS: [f64; 3] = [-G, 0.0, G];
    const WEIGHTS: [f64; 3] = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0];
    let mut points = [([0.0; 2], 0.0); 9];
    let mut index = 0;
    while index < 9 {
        let (i, j) = (index % 3, index / 3);
        points[index] = ([COORDS[i], COORDS[j]], WEIGHTS[i] * WEIGHTS[j]);
        index += 1;
    }
    points
};

/// Nodal forces on an 8-node serendipity quad face (shape8q.f: corners 1-4, then midsides
/// 5(1-2) 6(2-3) 7(3-4) 8(4-1)).
pub fn quad8_pressure(nodes: &[[f64; 3]; 8], pressure: f64, points: &[FacePoint]) -> [[f64; 3]; 8] {
    let mut forces = [[0.0; 3]; 8];
    for &([xi, eta], weight) in points {
        let (shape, derivatives) = quad8_shape(xi, eta);
        add_face_point(&mut forces, nodes, &shape, &derivatives, pressure, weight);
    }
    forces
}

/// The interpolation of a face: number of nodes and shape-function family.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaceShape {
    /// shape3tri.f: corners at (0,0), (1,0), (0,1).
    Tri3,
    /// shape6tri.f: corners, then midsides 4 (1-2), 5 (2-3), 6 (3-1).
    Tri6,
    /// shape4q.f.
    Quad4,
    /// shape8q.f.
    Quad8,
}

impl FaceShape {
    /// The number of corner nodes; they come first in the node list of a face.
    pub fn corners(self) -> usize {
        match self {
            FaceShape::Tri3 | FaceShape::Tri6 => 3,
            FaceShape::Quad4 | FaceShape::Quad8 => 4,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Face {
    /// Element-local nodes in face-table order (outward normal).
    pub nodes: &'static [usize],
    pub shape: FaceShape,
    /// The integration rule of a pressure on the face; section prints use it too.
    pub points: &'static [FacePoint],
}

impl Face {
    /// The coordinates of the face's `N` nodes, in face-table order.
    pub fn coords<const N: usize>(&self, coords: &[[f64; 3]]) -> [[f64; 3]; N] {
        std::array::from_fn(|i| coords[self.nodes[i]])
    }
}

/// Face shape functions and their (xi, eta) derivatives at one point.
fn shape_functions(shape: FaceShape, xi: f64, eta: f64) -> (Vec<f64>, Vec<[f64; 2]>) {
    match shape {
        FaceShape::Tri3 => (
            vec![1.0 - xi - eta, xi, eta],
            vec![[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]],
        ),
        FaceShape::Tri6 => {
            let a = 1.0 - xi - eta;
            let shape = vec![
                a * (2.0 * a - 1.0),
                xi * (2.0 * xi - 1.0),
                eta * (2.0 * eta - 1.0),
                4.0 * xi * a,
                4.0 * xi * eta,
                4.0 * eta * a,
            ];
            let derivatives = vec![
                [1.0 - 4.0 * a, 1.0 - 4.0 * a],
                [4.0 * xi - 1.0, 0.0],
                [0.0, 4.0 * eta - 1.0],
                [4.0 * (a - xi), -4.0 * xi],
                [4.0 * eta, 4.0 * xi],
                [-4.0 * eta, 4.0 * (a - eta)],
            ];
            (shape, derivatives)
        }
        FaceShape::Quad4 => QUAD4_CORNERS
            .iter()
            .map(|&[a_xi, a_eta]| {
                let shape = (1.0 + a_xi * xi) * (1.0 + a_eta * eta) / 4.0;
                let dn_dxi = a_xi * (1.0 + a_eta * eta) / 4.0;
                let dn_deta = a_eta * (1.0 + a_xi * xi) / 4.0;
                (shape, [dn_dxi, dn_deta])
            })
            .unzip(),
        FaceShape::Quad8 => {
            let (shape, derivatives) = quad8_shape(xi, eta);
            (shape.to_vec(), derivatives.to_vec())
        }
    }
}

/// One face integration point as ccx printoutface.f uses it.
#[derive(Debug, Clone)]
pub struct FaceSample {
    /// Face shape functions, in face-node order.
    pub shape: Vec<f64>,
    pub position: [f64; 3],
    /// `t_xi x t_eta`: outward normal scaled by the area Jacobian (not by the weight).
    pub normal: [f64; 3],
    pub weight: f64,
}

/// The integration points of a face with nodes `nodes` (face-table order).
pub fn samples(shape: FaceShape, nodes: &[[f64; 3]], points: &[FacePoint]) -> Vec<FaceSample> {
    points
        .iter()
        .map(|&(point, weight)| sample(shape, nodes, point, weight))
        .collect()
}

/// The face with nodes `nodes` (face-table order) at the natural coordinates `(xi, eta)`.
pub fn sample(
    shape: FaceShape,
    nodes: &[[f64; 3]],
    [xi, eta]: [f64; 2],
    weight: f64,
) -> FaceSample {
    let (shape, derivatives) = shape_functions(shape, xi, eta);
    FaceSample {
        normal: area_normal(nodes, &derivatives),
        position: interpolate(&shape, nodes),
        shape,
        weight,
    }
}

/// Serendipity shape functions and their (xi, eta) derivatives.
fn quad8_shape(xi: f64, eta: f64) -> ([f64; 8], [[f64; 2]; 8]) {
    let mut shape = [0.0; 8];
    let mut derivatives = [[0.0; 2]; 8];
    for (a, [a_xi, a_eta]) in QUAD4_CORNERS.into_iter().enumerate() {
        let (p, q) = (1.0 + a_xi * xi, 1.0 + a_eta * eta);
        let r = a_xi * xi + a_eta * eta - 1.0;
        shape[a] = p * q * r / 4.0;
        derivatives[a] = [a_xi * q * (r + p) / 4.0, a_eta * p * (r + q) / 4.0];
    }
    // Midsides 5 and 7 lie on eta = -1 / +1, 6 and 8 on xi = +1 / -1.
    for (a, a_eta) in [(4, -1.0), (6, 1.0)] {
        let q = 1.0 + a_eta * eta;
        shape[a] = (1.0 - xi * xi) * q / 2.0;
        derivatives[a] = [-xi * q, a_eta * (1.0 - xi * xi) / 2.0];
    }
    for (a, a_xi) in [(5, 1.0), (7, -1.0)] {
        let p = 1.0 + a_xi * xi;
        shape[a] = p * (1.0 - eta * eta) / 2.0;
        derivatives[a] = [a_xi * (1.0 - eta * eta) / 2.0, -eta * p];
    }
    (shape, derivatives)
}

/// Element nodal forces (node-major, `3 * node_count`) from the forces on a face's nodes,
/// given as element-local node indices.
pub fn scatter(node_count: usize, face_nodes: &[usize], face_forces: &[[f64; 3]]) -> Vec<f64> {
    let mut forces = vec![0.0; 3 * node_count];
    for (&node, force) in face_nodes.iter().zip(face_forces) {
        forces[3 * node..3 * node + 3].copy_from_slice(force);
    }
    forces
}
