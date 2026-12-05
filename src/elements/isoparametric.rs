//! Generic isoparametric solid kernels (ccx e_c3d.f, resultsmech.f) for any node count:
//! an element supplies its integration rule and shape functions in natural coordinates.
//! Strain order xx, yy, zz, xy, xz, yz with engineering shear; DOFs node-major.

use super::{BodyForce, ElementStiffness};
use crate::material::ElasticityMatrix;

/// An integration point: natural coordinates and weight.
pub type Point = ([f64; 3], f64);

/// Shape functions N and their natural derivatives dN/d(xi, eta, zeta) at a point.
pub trait Shape {
    fn values(&self, point: [f64; 3]) -> Vec<f64>;
    fn derivatives(&self, point: [f64; 3]) -> Vec<[f64; 3]>;
}

pub fn stiffness(
    shape: &impl Shape,
    rule: &[Point],
    coords: &[[f64; 3]],
    d: &ElasticityMatrix,
) -> Result<ElementStiffness, String> {
    let nodes = coords.len();
    let size = 3 * nodes;
    let mut k = vec![0.0; size * size];
    for &(point, weight) in rule {
        let (dn, det) = global_derivatives(coords, &shape.derivatives(point))?;
        let b: Vec<NodeB> = dn.iter().map(node_b).collect();
        // (D·B_b)·det·w per node b; then the 3x3 block K_ab += B_aᵀ·(D·B_b), b >= a.
        let db: Vec<NodeB> = b
            .iter()
            .map(|bb| {
                std::array::from_fn(|i| {
                    std::array::from_fn(|j| {
                        (0..6).map(|m| d[i][m] * bb[m][j]).sum::<f64>() * det * weight
                    })
                })
            })
            .collect();
        for (a, ba) in b.iter().enumerate() {
            for (bn, dbb) in db.iter().enumerate().skip(a) {
                for r in 0..3 {
                    for c in 0..3 {
                        k[(3 * a + r) * size + 3 * bn + c] +=
                            (0..6).map(|i| ba[i][r] * dbb[i][c]).sum::<f64>();
                    }
                }
            }
        }
    }
    for r in 0..size {
        for c in 0..r - r % 3 {
            k[r * size + c] = k[c * size + r];
        }
    }
    Ok(ElementStiffness { size, values: k })
}

/// The 6x3 block of the strain-displacement matrix for one node.
type NodeB = [[f64; 3]; 6];

fn node_b(&[dx, dy, dz]: &[f64; 3]) -> NodeB {
    [
        [dx, 0.0, 0.0],
        [0.0, dy, 0.0],
        [0.0, 0.0, dz],
        [dy, dx, 0.0],
        [dz, 0.0, dx],
        [0.0, dz, dy],
    ]
}

/// `f_a = sum_ip N_a * f(x_ip) * det J * w`, `x_ip = sum_a N_a x_a`.
pub fn body_forces(
    shape: &impl Shape,
    rule: &[Point],
    coords: &[[f64; 3]],
    force: &BodyForce,
) -> Result<Vec<f64>, String> {
    let mut forces = vec![0.0; 3 * coords.len()];
    for &(point, weight) in rule {
        let (_, det) = global_derivatives(coords, &shape.derivatives(point))?;
        let n = shape.values(point);
        let force_per_volume = force.at(interpolate(&n, coords));
        for (a, n_a) in n.into_iter().enumerate() {
            for j in 0..3 {
                forces[3 * a + j] += force_per_volume[j] * n_a * det * weight;
            }
        }
    }
    Ok(forces)
}

/// `sum_a N_a x_a`: the global position of a point with shape function values `n`.
pub fn interpolate(n: &[f64], coords: &[[f64; 3]]) -> [f64; 3] {
    std::array::from_fn(|j| n.iter().zip(coords).map(|(n_a, x)| n_a * x[j]).sum())
}

/// Engineering strains at the points of `rule`, in rule order.
pub fn strains(
    shape: &impl Shape,
    rule: &[Point],
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<Vec<[f64; 6]>, String> {
    rule.iter()
        .map(|&(point, _)| {
            let (dn, _) = global_derivatives(coords, &shape.derivatives(point))?;
            let b = b_matrix(&dn);
            Ok(b.map(|row| row.iter().zip(u).map(|(bi, ui)| bi * ui).sum()))
        })
        .collect()
}

/// Global coordinates `x = Σ N_a x_a` of the points of `rule`, in rule order.
pub fn point_coordinates(shape: &impl Shape, rule: &[Point], coords: &[[f64; 3]]) -> Vec<[f64; 3]> {
    rule.iter()
        .map(|&(point, _)| {
            let n = shape.values(point);
            [0, 1, 2].map(|i| n.iter().zip(coords).map(|(n_a, x)| n_a * x[i]).sum())
        })
        .collect()
}

/// Global derivatives dN/dx and det J; fails on a non-positive Jacobian like ccx.
fn global_derivatives(
    coords: &[[f64; 3]],
    local: &[[f64; 3]],
) -> Result<(Vec<[f64; 3]>, f64), String> {
    let (inverse, det) = invert3(&jacobian(coords, local));
    if det < 1e-20 {
        return Err(format!("nonpositive jacobian ({det:e})"));
    }
    let global = local
        .iter()
        .map(|dn| [0, 1, 2].map(|j| (0..3).map(|i| inverse[j][i] * dn[i]).sum()))
        .collect();
    Ok((global, det))
}

/// `det J · dN/dx` and det J (adjugate form, no inversion, no Jacobian check): C3D8R
/// sums these over its points to get the volume-averaged gradient.
pub(super) fn det_scaled_derivatives(
    coords: &[[f64; 3]],
    local: &[[f64; 3]],
) -> (Vec<[f64; 3]>, f64) {
    let (adjugate, det) = adjugate3(&jacobian(coords, local));
    let scaled = local
        .iter()
        .map(|dn| [0, 1, 2].map(|j| (0..3).map(|i| adjugate[j][i] * dn[i]).sum()))
        .collect();
    (scaled, det)
}

/// `jacobian[i][j] = d x_j / d xi_i`.
fn jacobian(coords: &[[f64; 3]], local: &[[f64; 3]]) -> [[f64; 3]; 3] {
    let mut jacobian = [[0.0; 3]; 3];
    for (dn, x) in local.iter().zip(coords) {
        for i in 0..3 {
            for j in 0..3 {
                jacobian[i][j] += dn[i] * x[j];
            }
        }
    }
    jacobian
}

fn invert3(m: &[[f64; 3]; 3]) -> ([[f64; 3]; 3], f64) {
    let (adjugate, det) = adjugate3(m);
    (adjugate.map(|row| row.map(|value| value / det)), det)
}

/// Adjugate (transposed cofactor matrix) and determinant: `inverse = adjugate / det`.
fn adjugate3(m: &[[f64; 3]; 3]) -> ([[f64; 3]; 3], f64) {
    let cofactor = |r: usize, c: usize| {
        let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
        let (c1, c2) = ((c + 1) % 3, (c + 2) % 3);
        m[r1][c1] * m[r2][c2] - m[r1][c2] * m[r2][c1]
    };
    let det = (0..3).map(|c| m[0][c] * cofactor(0, c)).sum::<f64>();
    let mut adjugate = [[0.0; 3]; 3];
    for (r, row) in adjugate.iter_mut().enumerate() {
        for (c, value) in row.iter_mut().enumerate() {
            *value = cofactor(c, r);
        }
    }
    (adjugate, det)
}

/// Strain-displacement matrix, 6 rows of `3 * nodes`.
pub(super) fn b_matrix(dn: &[[f64; 3]]) -> [Vec<f64>; 6] {
    let mut b: [Vec<f64>; 6] = std::array::from_fn(|_| vec![0.0; 3 * dn.len()]);
    for (a, &[dx, dy, dz]) in dn.iter().enumerate() {
        let (ux, uy, uz) = (3 * a, 3 * a + 1, 3 * a + 2);
        b[0][ux] = dx;
        b[1][uy] = dy;
        b[2][uz] = dz;
        b[3][ux] = dy;
        b[3][uy] = dx;
        b[4][ux] = dz;
        b[4][uz] = dx;
        b[5][uy] = dz;
        b[5][uz] = dy;
    }
    b
}
