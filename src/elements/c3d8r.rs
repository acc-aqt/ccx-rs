//! C3D8R: 8-node hexahedron with one-point mean-strain integration and Flanagan-Belytschko
//! hourglass control (ccx shape8hr.f, hgstiffness.f). Shares geometry with C3D8.

use super::c3d8::{self, Hex8, NODES};
use super::face::QUAD_GAUSS_1;
use super::isoparametric::{self, Shape};
use super::{BodyForce, ElementState, ElementStiffness, Evaluation};
use crate::material::ElasticityMatrix;

const SIZE: usize = 3 * NODES;

/// Hourglass base vectors (shape8hr.f `gb`), one row per node.
const HOURGLASS_BASE: [[f64; 4]; NODES] = [
    [1.0, 1.0, 1.0, -1.0],
    [1.0, -1.0, -1.0, 1.0],
    [-1.0, -1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0, 1.0],
    [-1.0, -1.0, 1.0, 1.0],
    [-1.0, 1.0, -1.0, -1.0],
    [1.0, 1.0, 1.0, 1.0],
    [1.0, -1.0, -1.0, -1.0],
];

/// Abaqus/ccx default hourglass scaling.
const HOURGLASS_SCALE: f64 = 0.005;

/// Mean-strain gradient `(dV/dx_a) / V` (the volume average of dN/dx, which 2x2x2 Gauss
/// integrates exactly) and the volume.
fn mean_gradient(coords: &[[f64; 3]]) -> Result<([[f64; 3]; NODES], f64), String> {
    let mut sum = [[0.0; 3]; NODES];
    let mut volume = 0.0;
    for (point, _) in c3d8::integration_points() {
        let (scaled, det) = isoparametric::det_scaled_derivatives(coords, &Hex8.derivatives(point));
        for (s, g) in sum.iter_mut().zip(scaled) {
            for j in 0..3 {
                s[j] += g[j];
            }
        }
        volume += det;
    }
    if volume / 8.0 < 1e-20 {
        return Err(format!("nonpositive jacobian ({:e})", volume / 8.0));
    }
    Ok((sum.map(|g| g.map(|v| v / volume)), volume))
}

/// Hourglass shape vectors `gamma = gb - b (X^T gb)` and the factor `0.005 |b|^2 V`.
fn hourglass(coords: &[[f64; 3]], b: &[[f64; 3]; NODES], volume: f64) -> ([[f64; 4]; NODES], f64) {
    let mut x_gb = [[0.0; 4]; 3];
    for (x, base) in coords.iter().zip(HOURGLASS_BASE) {
        for j in 0..3 {
            for k in 0..4 {
                x_gb[j][k] += x[j] * base[k];
            }
        }
    }
    let mut gamma = HOURGLASS_BASE;
    for (g, b_a) in gamma.iter_mut().zip(b) {
        for k in 0..4 {
            g[k] -= (0..3).map(|j| b_a[j] * x_gb[j][k]).sum::<f64>();
        }
    }
    let norm: f64 = b.iter().flatten().map(|v| v * v).sum();
    (gamma, HOURGLASS_SCALE * norm * volume)
}

/// `hourglass_modulus` is ccx `stiff(1)`: E for isotropic material, else D1111 in global axes.
pub fn stiffness(
    coords: &[[f64; 3]],
    d: &ElasticityMatrix,
    hourglass_modulus: f64,
) -> Result<ElementStiffness, String> {
    let (gradient, volume) = mean_gradient(coords)?;
    let b = isoparametric::b_matrix(&gradient);
    let mut k = vec![0.0; SIZE * SIZE];
    let mut db = [[0.0; SIZE]; 6];
    for i in 0..6 {
        for c in 0..SIZE {
            db[i][c] = (0..6).map(|j| d[i][j] * b[j][c]).sum::<f64>() * volume;
        }
    }
    for r in 0..SIZE {
        for c in 0..SIZE {
            k[r * SIZE + c] = (0..6).map(|i| b[i][r] * db[i][c]).sum::<f64>();
        }
    }
    let hourglass = hourglass_stiffness(coords, &gradient, volume, hourglass_modulus);
    add_hourglass(&mut k, &hourglass);
    Ok(ElementStiffness {
        size: SIZE,
        values: k,
    })
}

/// Mean-gradient forces and tangent (ccx resultsmech.f, e_c3d.f) plus the
/// hourglass stiffness and the hourglass forces of the total displacements (hgforce.f), both
/// on the reference geometry and scaled by the law's hourglass modulus at the point.
pub fn element_state(
    evaluation: &Evaluation<'_>,
    coords: &[[f64; 3]],
    u: &[f64],
) -> Result<ElementState, String> {
    let (gradient, volume) = mean_gradient(coords)?;
    let mut state = isoparametric::empty_state(NODES, 1);
    let tangent =
        isoparametric::add_point(&mut state, evaluation, &gradient, volume, 1.0, u, None)?;
    isoparametric::mirror_upper_blocks(&mut state.tangent.values, SIZE);
    let modulus = evaluation.law.hourglass_modulus(&tangent);
    let hourglass = hourglass_stiffness(coords, &gradient, volume, modulus);
    add_hourglass(&mut state.tangent.values, &hourglass);
    // resultsmech.f hands hgforce.f all displacements, also in a linear first iteration, where
    // `u` is their change only.
    let start = |dof: usize| evaluation.linear_from.map_or(0.0, |start| start[dof]);
    for (a, row) in hourglass.iter().enumerate() {
        for (bn, value) in row.iter().enumerate() {
            for j in 0..3 {
                let dof = 3 * bn + j;
                state.forces[3 * a + j] += value * (u[dof] + start(dof));
            }
        }
    }
    Ok(state)
}

/// `modulus * 0.005 |b|^2 V * gamma_a . gamma_b` per node pair (ccx hgstiffness.f).
fn hourglass_stiffness(
    coords: &[[f64; 3]],
    gradient: &[[f64; 3]; NODES],
    volume: f64,
    modulus: f64,
) -> [[f64; NODES]; NODES] {
    let (gamma, factor) = hourglass(coords, gradient, volume);
    gamma.map(|gamma_a| {
        gamma.map(|gamma_b| modulus * factor * (0..4).map(|m| gamma_a[m] * gamma_b[m]).sum::<f64>())
    })
}

/// Adds the node-pair hourglass values on the diagonal of each 3x3 block.
fn add_hourglass(k: &mut [f64], hourglass: &[[f64; NODES]; NODES]) {
    for (a, row) in hourglass.iter().enumerate() {
        for (bn, value) in row.iter().enumerate() {
            for j in 0..3 {
                k[(3 * a + j) * SIZE + 3 * bn + j] += value;
            }
        }
    }
}

/// One-point face rule (ccx gauss2d1), unlike C3D8's 2x2.
pub fn pressure_forces(coords: &[[f64; 3]], face: usize, pressure: f64) -> Vec<f64> {
    c3d8::quad_face_forces(coords, face, pressure, &QUAD_GAUSS_1)
}

/// One-point rule with N = 1/8 at the centroid of the nodes (ccx shape8hr.f): each node
/// carries V/8 of the force there.
pub fn body_forces(coords: &[[f64; 3]], force: &BodyForce) -> Result<Vec<f64>, String> {
    let (_, volume) = mean_gradient(coords)?;
    let force_per_volume = force.at(centre(coords));
    Ok((0..SIZE)
        .map(|i| force_per_volume[i % 3] * volume / 8.0)
        .collect())
}

/// The single point at the centroid (ccx gauss3d1), where every N = 1/8.
pub fn integration_point_coordinates(coords: &[[f64; 3]]) -> Vec<[f64; 3]> {
    vec![centre(coords)]
}

fn centre(coords: &[[f64; 3]]) -> [f64; 3] {
    isoparametric::interpolate(&[1.0 / 8.0; NODES], coords)
}
