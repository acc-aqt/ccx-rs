//! A small-strain law at finite strain (ccx umat_abaqusnl_total.f): the law is given the
//! corotational logarithmic strain `ln U`, its stress is taken as the corotational Cauchy
//! stress, and stress and tangent are pulled back to the second Piola-Kirchhoff stress and
//! its derivative by the Green-Lagrange strain.
//!
//! Only the strain at the end of the increment is converted ("total"): the committed strain
//! and stress reach the law as they are, so the law must depend on the strain and its own
//! state only, not on a strain increment.
//!
//! The material axes of an `*ORIENTATION` are handed to the law unchanged; ccx's own rotation
//! of the strain into them and of the stress and tangent back is not built (no law that goes
//! through here has directions yet).

use super::law::IDENTITY;
use super::{
    ElasticityMatrix, Kinematics, LawFailure, LawInput, MaterialLaw, MaterialResponse, PAIRS,
};

/// The law `L` evaluated at the logarithmic strain (see [`evaluate`]).
pub struct LogarithmicStrain<L>(pub L);

impl<L: MaterialLaw> MaterialLaw for LogarithmicStrain<L> {
    fn state_variables(&self) -> usize {
        self.0.state_variables()
    }

    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        evaluate(&self.0, input, state)
    }
}

type Tensor = [[f64; 3]; 3];
type Tensor4 = [[[[f64; 3]; 3]; 3]; 3];

/// Evaluates the small-strain `law` at the logarithmic strain of `input.strain` and returns
/// the second Piola-Kirchhoff stress and the tangent ccx builds from the law's response.
///
/// The tangent is the symmetric part of the derivative of that stress: ccx symmetrises it
/// (the Cauchy stress of a law in the logarithmic strain is not the derivative of a potential
/// by the Green-Lagrange strain), so it is not the exact derivative.
///
/// In ccx's linear first iteration ([`Kinematics::Small`]) the strain is the linear one and is
/// converted all the same; the stress is then scaled by `det F` instead of `det U`.
pub fn evaluate(
    law: &dyn MaterialLaw,
    input: &LawInput<'_>,
    state: &mut [f64],
) -> Result<MaterialResponse, LawFailure> {
    let strain = tensor_of_strain(&input.strain);
    let (strain_values, directions) = eigen_symmetric(&strain);
    if strain_values.iter().any(|&value| value < -0.5) {
        return Err(LawFailure::Stop(
            "negative eigenvalue of the Cauchy-Green tensor".to_string(),
        ));
    }
    // The squares of the principal stretches.
    let w = strain_values.map(|value| 2.0 * value + 1.0);
    let logarithm = w.map(|w| w.ln() / 2.0);
    let inverse_stretch = w.map(|w| 1.0 / w.sqrt());
    let logarithmic_strain = spectral(&directions, &logarithm);
    let um1 = spectral(&directions, &inverse_stretch);

    let small = LawInput {
        strain: PAIRS.map(|(i, j)| {
            let value = logarithmic_strain[i][j];
            if i == j { value } else { 2.0 * value }
        }),
        kinematics: Kinematics::Small,
        ..*input
    };
    let response = law.evaluate(&small, state)?;

    let factor = match input.kinematics {
        Kinematics::Large => (w[0] * w[1] * w[2]).sqrt(),
        Kinematics::Small => {
            let f = &input.deformation_gradient;
            // The ratio of the total to the mechanical stretch, 1 up to the quadratic terms
            // the linear strain leaves out.
            let expansion_squared = (0..3)
                .map(|i| {
                    let total: f64 = (0..3).map(|k| f[k][i] * f[k][i]).sum();
                    total / (2.0 * strain[i][i] + 1.0)
                })
                .sum::<f64>()
                / 3.0;
            determinant(f) / expansion_squared
        }
    };
    let cauchy = tensor_of_stress(&response.stress);
    let stress = PAIRS.map(|(a, b)| factor * sandwich(&um1, &cauchy, a, b));

    let inverse_stretch_derivative = isotropic_function_derivative(&directions, |i, j| {
        -inverse_stretch[i] * inverse_stretch[j] / (w[i].sqrt() + w[j].sqrt())
    });
    let logarithm_derivative = isotropic_function_derivative(&directions, |i, j| {
        // (ln w_i - ln w_j) / (2 (w_i - w_j)), by its series where the two nearly coincide.
        let ratio = (w[i] - w[j]) / (w[i] + w[j]);
        if ratio.abs() < 1e-3 {
            (1.0 + ratio.powi(2) / 3.0 + ratio.powi(4) / 5.0) / (w[i] + w[j])
        } else {
            (logarithm[i] - logarithm[j]) / (w[i] - w[j])
        }
    });
    let law_tangent = tensor_of_tangent(&response.tangent);
    let cauchy_um1 = product(&cauchy, &um1);
    let inverse_cauchy_green = product(&um1, &um1);
    let um1_cauchy_um1 = product(&um1, &cauchy_um1);
    // dS/dE with S = det U · U⁻¹ σ U⁻¹: the derivative of det U, of the two U⁻¹ and of σ.
    let derivative = |(j1, j2): (usize, usize), (j3, j4): (usize, usize)| {
        let volume = um1_cauchy_um1[j1][j2] * inverse_cauchy_green[j3][j4];
        let stretch: f64 = (0..3)
            .map(|m| {
                inverse_stretch_derivative[j1][m][j3][j4] * cauchy_um1[m][j2]
                    + inverse_stretch_derivative[j2][m][j3][j4] * cauchy_um1[m][j1]
            })
            .sum();
        let mut material = 0.0;
        for m in 0..3 {
            for n in 0..3 {
                for s in 0..3 {
                    for t in 0..3 {
                        material += um1[j1][m]
                            * law_tangent[m][n][s][t]
                            * logarithm_derivative[s][t][j3][j4]
                            * um1[n][j2];
                    }
                }
            }
        }
        (volume + 2.0 * (stretch + material)) * factor
    };
    let mut tangent: ElasticityMatrix = [[0.0; 6]; 6];
    for (row, &first) in PAIRS.iter().enumerate() {
        for (column, &second) in PAIRS.iter().enumerate().skip(row) {
            let value = if row == column {
                derivative(first, second)
            } else {
                (derivative(first, second) + derivative(second, first)) / 2.0
            };
            tangent[row][column] = value;
            tangent[column][row] = value;
        }
    }
    Ok(MaterialResponse { stress, tangent })
}

/// The derivative of an isotropic tensor function `sum_i g(c_i) N_i N_i` by its symmetric
/// argument with eigenvectors `directions` (Daleckii-Krein): `divided(i, j)` is the divided
/// difference `(g(c_i) - g(c_j)) / (c_i - c_j)`, the derivative of `g` where the two coincide.
fn isotropic_function_derivative(
    directions: &Tensor,
    divided: impl Fn(usize, usize) -> f64,
) -> Tensor4 {
    let z = directions;
    let mut derivative = [[[[0.0; 3]; 3]; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let weight = divided(i, j) / 2.0;
            for j1 in 0..3 {
                for j2 in 0..3 {
                    for j3 in 0..3 {
                        for j4 in 0..3 {
                            derivative[j1][j2][j3][j4] += weight
                                * z[j1][i]
                                * z[j2][j]
                                * (z[j3][i] * z[j4][j] + z[j4][i] * z[j3][j]);
                        }
                    }
                }
            }
        }
    }
    derivative
}

/// `sum_k values[k] N_k N_k` with `N_k` the columns of `directions`.
fn spectral(directions: &Tensor, values: &[f64; 3]) -> Tensor {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (0..3)
                .map(|k| values[k] * directions[i][k] * directions[j][k])
                .sum()
        })
    })
}

/// Component `(a, b)` of `outer · inner · outer` for a symmetric `outer`.
fn sandwich(outer: &Tensor, inner: &Tensor, a: usize, b: usize) -> f64 {
    (0..3)
        .flat_map(|i| (0..3).map(move |j| (i, j)))
        .map(|(i, j)| outer[a][i] * inner[i][j] * outer[b][j])
        .sum()
}

fn product(a: &Tensor, b: &Tensor) -> Tensor {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn determinant(m: &Tensor) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// The strain tensor of a 6-vector with engineering shear.
fn tensor_of_strain(strain: &[f64; 6]) -> Tensor {
    let mut tensor = [[0.0; 3]; 3];
    for (value, &(i, j)) in strain.iter().zip(&PAIRS) {
        tensor[i][j] = if i == j { *value } else { value / 2.0 };
        tensor[j][i] = tensor[i][j];
    }
    tensor
}

fn tensor_of_stress(stress: &[f64; 6]) -> Tensor {
    let mut tensor = [[0.0; 3]; 3];
    for (value, &(i, j)) in stress.iter().zip(&PAIRS) {
        tensor[i][j] = *value;
        tensor[j][i] = *value;
    }
    tensor
}

/// The tensor components `C_ijkl` of a tangent for engineering shear.
fn tensor_of_tangent(tangent: &ElasticityMatrix) -> Tensor4 {
    let mut tensor = [[[[0.0; 3]; 3]; 3]; 3];
    for (row, &(i, j)) in PAIRS.iter().enumerate() {
        for (column, &(k, l)) in PAIRS.iter().enumerate() {
            let value = tangent[row][column];
            for (i, j) in [(i, j), (j, i)] {
                tensor[i][j][k][l] = value;
                tensor[i][j][l][k] = value;
            }
        }
    }
    tensor
}

/// Eigenvalues and eigenvectors (the columns of the returned matrix) of a symmetric tensor,
/// by cyclic Jacobi rotations.
fn eigen_symmetric(tensor: &Tensor) -> ([f64; 3], Tensor) {
    let mut a = *tensor;
    let mut vectors = IDENTITY;
    let scale: f64 = a.iter().flatten().map(|value| value * value).sum();
    for _sweep in 0..50 {
        let off_diagonal = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        if off_diagonal <= f64::EPSILON * f64::EPSILON * scale {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q] == 0.0 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            for row in &mut a {
                (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
            }
            let (row_p, row_q) = (a[p], a[q]);
            for k in 0..3 {
                a[p][k] = c * row_p[k] - s * row_q[k];
                a[q][k] = s * row_p[k] + c * row_q[k];
            }
            for row in &mut vectors {
                (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2]], vectors)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::lin_iso_el::LinIsoEl;
    use crate::material::tangent_check::{input_at, stress_derivative};

    fn hencky() -> LogarithmicStrain<LinIsoEl> {
        LogarithmicStrain(LinIsoEl::new(&[210_000.0, 0.3]).unwrap())
    }

    /// Lame constants of E = 210000, nu = 0.3.
    const LAMBDA: f64 = 121_153.846_153_846_15;
    const MU: f64 = 80_769.230_769_230_77;

    #[test]
    fn a_stretch_along_x_gives_the_pulled_back_stress_of_the_logarithmic_strain() {
        let stretch: f64 = 1.2;
        let green_lagrange = [(stretch * stretch - 1.0) / 2.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let input = input_at(green_lagrange, Kinematics::Large);
        let response = hencky().evaluate(&input, &mut []).unwrap();
        // Cauchy stress of the strain (ln 1.2, 0, 0); S = det U · U⁻¹ σ U⁻¹, U = diag(1.2, 1, 1).
        let log = stretch.ln();
        let expected = [
            (LAMBDA + 2.0 * MU) * log / stretch,
            LAMBDA * log * stretch,
            LAMBDA * log * stretch,
            0.0,
            0.0,
            0.0,
        ];
        for (actual, expected) in response.stress.iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-9, "{:?}", response.stress);
        }
    }

    #[test]
    fn at_zero_strain_the_response_is_the_one_of_the_small_strain_law() {
        let input = input_at([0.0; 6], Kinematics::Large);
        let response = hencky().evaluate(&input, &mut []).unwrap();
        let small = LinIsoEl::new(&[210_000.0, 0.3]).unwrap();
        let expected = small.evaluate(&input, &mut []).unwrap().tangent;
        assert_eq!(response.stress, [0.0; 6]);
        for row in 0..6 {
            for column in 0..6 {
                let difference = response.tangent[row][column] - expected[row][column];
                assert!(difference.abs() < 1e-9, "[{row}][{column}]: {difference}");
            }
        }
    }

    #[test]
    fn the_tangent_is_the_symmetric_part_of_the_derivative_of_the_stress() {
        let input = input_at([0.08, -0.03, 0.05, 0.04, -0.06, 0.02], Kinematics::Large);
        let law = hencky();
        let tangent = law.evaluate(&input, &mut []).unwrap().tangent;
        let derivative = stress_derivative(&law, &input);
        let mut asymmetry: f64 = 0.0;
        for row in 0..6 {
            for column in 0..6 {
                let symmetric = (derivative[row][column] + derivative[column][row]) / 2.0;
                assert!(
                    (tangent[row][column] - symmetric).abs() < 1e-6 * 210_000.0,
                    "[{row}][{column}]: tangent {}, finite difference {symmetric}",
                    tangent[row][column]
                );
                asymmetry = asymmetry.max((derivative[row][column] - symmetric).abs());
            }
        }
        // Why the plain tangent check cannot hold for a law that goes through here.
        assert!(asymmetry > 1e-3 * 210_000.0, "{asymmetry}");
    }

    #[test]
    fn a_strain_that_inverts_the_material_stops_the_run() {
        let input = input_at([-0.6, 0.0, 0.0, 0.0, 0.0, 0.0], Kinematics::Small);
        let failure = hencky().evaluate(&input, &mut []).unwrap_err();
        assert!(matches!(failure, LawFailure::Stop(_)), "{failure:?}");
    }

    #[test]
    fn the_eigenvectors_rebuild_the_tensor() {
        let tensor = [[0.3, -0.1, 0.2], [-0.1, 0.05, 0.07], [0.2, 0.07, -0.4]];
        let (values, vectors) = eigen_symmetric(&tensor);
        let rebuilt = spectral(&vectors, &values);
        for i in 0..3 {
            for j in 0..3 {
                assert!((rebuilt[i][j] - tensor[i][j]).abs() < 1e-15, "{rebuilt:?}");
            }
        }
    }
}
