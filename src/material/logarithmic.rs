//! The change of measure ccx puts around a small-strain routine at finite strain
//! (umat_abaqusnl.f, and umat_abaqusnl_total.f for ccx's own laws under NLGEOM): the routine
//! gets the corotational logarithmic strain `ln U` and returns the corotational Cauchy stress
//! `s'`, which is pulled back to the second Piola-Kirchhoff stress `S = J U^-1 s' U^-1`.
//!
//! 6-vectors are xx, yy, zz, xy, xz, yz; strains carry engineering shear.

use super::{ElasticityMatrix, LawFailure, PAIRS};

type Matrix = [[f64; 3]; 3];
type Tensor4 = [[[[f64; 3]; 3]; 3]; 3];

/// Row of a 6-vector or 6x6 matrix for the tensor components `i`, `j`.
const VOIGT: [[usize; 3]; 3] = [[0, 3, 4], [3, 1, 5], [4, 5, 2]];

/// The right stretch tensor `U` of a Green-Lagrange strain, by its principal stretches and
/// directions.
pub struct Stretch {
    /// Squares of the principal stretches: the eigenvalues of `C = 2 E + 1`, ascending.
    squares: [f64; 3],
    /// The principal directions, one per column.
    directions: Matrix,
}

impl Stretch {
    /// The stretch of the Green-Lagrange `strain`. As in ccx the run stops if the strain has
    /// an eigenvalue below -0.5, which no deformation gives.
    pub fn of(strain: &[f64; 6]) -> Result<Self, LawFailure> {
        let (values, directions) = eigen(tensor(strain, 0.5));
        if values.iter().any(|&value| value < -0.5) {
            return Err(LawFailure::Stop(
                "negative eigenvalue of the Cauchy-Green tensor".to_string(),
            ));
        }
        Ok(Stretch {
            squares: values.map(|value| 2.0 * value + 1.0),
            directions,
        })
    }

    /// The corotational logarithmic strain `ln U`, engineering shear.
    pub fn logarithmic_strain(&self) -> [f64; 6] {
        vector(&self.function(|square| square.ln() / 2.0), 2.0)
    }

    /// `U`.
    pub fn right(&self) -> Matrix {
        self.function(f64::sqrt)
    }

    /// `U^-1`.
    pub fn inverse(&self) -> Matrix {
        self.function(|square| 1.0 / square.sqrt())
    }

    /// `J = det U`.
    pub fn jacobian(&self) -> f64 {
        self.squares.iter().product::<f64>().sqrt()
    }

    /// `U S U` of the second Piola-Kirchhoff stress `pk2`: the corotational Cauchy stress
    /// times `J`.
    pub fn push_forward(&self, pk2: &[f64; 6]) -> [f64; 6] {
        vector(&sandwich(&self.right(), &tensor(pk2, 1.0)), 1.0)
    }

    /// The second Piola-Kirchhoff stress `S = J U^-1 s' U^-1` of the corotational Cauchy
    /// stress `cauchy`.
    pub fn second_piola_kirchhoff(&self, cauchy: &[f64; 6]) -> [f64; 6] {
        let jacobian = self.jacobian();
        vector(&sandwich(&self.inverse(), &tensor(cauchy, 1.0)), 1.0)
            .map(|stress| stress * jacobian)
    }

    /// The tangent `dS/dE` of [`Stretch::second_piola_kirchhoff`] for a routine that returned
    /// the corotational Cauchy stress `cauchy` with the symmetric Jacobian `ddsdde` to the
    /// logarithmic strain: the derivative of `J U^-1 s'(ln U) U^-1`, of which ccx keeps the
    /// symmetric part (its tangent has 21 terms).
    pub fn tangent(&self, cauchy: &[f64; 6], ddsdde: &ElasticityMatrix) -> ElasticityMatrix {
        let um1 = self.inverse();
        let scc = tensor(cauchy, 1.0);
        let sccum1 = product(&scc, &um1);
        let um1sccum1 = product(&um1, &sccum1);
        let cm1 = product(&um1, &um1);
        let dum1dc = self.derivative(|a, b| -1.0 / ((a * b).sqrt() * (a.sqrt() + b.sqrt())));
        let delndc = self.derivative(half_logarithm_difference);

        // ddsdde : d(ln U)/dC
        let mut routine: Tensor4 = [[[[0.0; 3]; 3]; 3]; 3];
        for (m, n, k, l) in indices() {
            routine[m][n][k][l] = pairs()
                .map(|(s, t)| ddsdde[VOIGT[m][n]][VOIGT[s][t]] * delndc[s][t][k][l])
                .sum();
        }

        let jacobian = self.jacobian();
        let mut full: Tensor4 = [[[[0.0; 3]; 3]; 3]; 3];
        for (i, j, k, l) in indices() {
            let volume = um1sccum1[i][j] * cm1[k][l];
            let stretch: f64 = (0..3)
                .map(|m| dum1dc[i][m][k][l] * sccum1[m][j] + dum1dc[j][m][k][l] * sccum1[m][i])
                .sum();
            let stress: f64 = pairs()
                .map(|(m, n)| um1[i][m] * routine[m][n][k][l] * um1[n][j])
                .sum();
            full[i][j][k][l] = jacobian * (volume + 2.0 * (stretch + stress));
        }
        std::array::from_fn(|r| {
            std::array::from_fn(|c| {
                let ((i, j), (k, l)) = (PAIRS[r], PAIRS[c]);
                (full[i][j][k][l] + full[k][l][i][j]) / 2.0
            })
        })
    }

    /// The tensor with the eigenvalues `f(square)` on the principal directions.
    fn function(&self, f: impl Fn(f64) -> f64) -> Matrix {
        let values = self.squares.map(f);
        let n = &self.directions;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| (0..3).map(|p| values[p] * n[i][p] * n[j][p]).sum())
        })
    }

    /// The derivative to `C` of the tensor function of `C` whose eigenvalue function has the
    /// divided differences `divided_difference(square_p, square_q)` (the derivative for equal
    /// arguments), by the Daleckii-Krein theorem as in ccx.
    fn derivative(&self, divided_difference: impl Fn(f64, f64) -> f64) -> Tensor4 {
        let n = &self.directions;
        let w = &self.squares;
        let mut result: Tensor4 = [[[[0.0; 3]; 3]; 3]; 3];
        for (i, j, k, l) in indices() {
            result[i][j][k][l] = pairs()
                .map(|(p, q)| {
                    n[i][p] * n[j][q] * (n[k][p] * n[l][q] + n[l][p] * n[k][q]) / 2.0
                        * divided_difference(w[p], w[q])
                })
                .sum();
        }
        result
    }
}

/// `(ln(a)/2 - ln(b)/2) / (a - b)`, with ccx's series where `a` and `b` are close or equal.
fn half_logarithm_difference(a: f64, b: f64) -> f64 {
    let v = (a - b) / (a + b);
    if v.abs() < 1e-3 {
        (1.0 + v.powi(2) / 3.0 + v.powi(4) / 5.0) / (a + b)
    } else {
        (a.ln() - b.ln()) / (2.0 * (a - b))
    }
}

fn pairs() -> impl Iterator<Item = (usize, usize)> {
    (0..3).flat_map(|i| (0..3).map(move |j| (i, j)))
}

fn indices() -> impl Iterator<Item = (usize, usize, usize, usize)> {
    pairs().flat_map(|(i, j)| pairs().map(move |(k, l)| (i, j, k, l)))
}

/// The symmetric tensor of a 6-vector whose shear components are `shear` times the tensor's.
fn tensor(vector: &[f64; 6], shear: f64) -> Matrix {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| vector[VOIGT[i][j]] * if i == j { 1.0 } else { shear })
    })
}

/// The 6-vector of a symmetric tensor, its shear components `shear` times the tensor's.
fn vector(tensor: &Matrix, shear: f64) -> [f64; 6] {
    PAIRS.map(|(i, j)| tensor[i][j] * if i == j { 1.0 } else { shear })
}

pub fn product(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

/// `a b a` for symmetric `a`.
fn sandwich(a: &Matrix, b: &Matrix) -> Matrix {
    product(a, &product(b, a))
}

/// Eigenvalues (ascending) and eigenvectors (one per column) of a symmetric matrix, by cyclic
/// Jacobi rotations (ccx eigsymd.f calls LAPACK; the vectors of equal eigenvalues are as
/// arbitrary there as here).
pub(super) fn eigen(mut a: Matrix) -> ([f64; 3], Matrix) {
    let mut v: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _sweep in 0..50 {
        let off_diagonal = a[0][1].abs() + a[0][2].abs() + a[1][2].abs();
        let diagonal = a[0][0].abs() + a[1][1].abs() + a[2][2].abs();
        if off_diagonal <= f64::EPSILON * 1e-3 * diagonal {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q] == 0.0 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
            let c = 1.0 / t.hypot(1.0);
            let s = t * c;
            for row in &mut a {
                (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
            }
            let (row_p, row_q) = (a[p], a[q]);
            a[p] = std::array::from_fn(|k| c * row_p[k] - s * row_q[k]);
            a[q] = std::array::from_fn(|k| s * row_p[k] + c * row_q[k]);
            for row in &mut v {
                (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
            }
        }
    }
    let mut order = [0, 1, 2];
    order.sort_by(|&p, &q| a[p][p].total_cmp(&a[q][q]));
    (
        order.map(|p| a[p][p]),
        std::array::from_fn(|i| order.map(|p| v[i][p])),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
        for (a, e) in actual.iter().zip(expected) {
            assert!((a - e).abs() <= tolerance, "{actual:?} is not {expected:?}");
        }
    }

    /// Stretches 1.2, 0.9 and 1.5 along the global axes.
    fn along_the_axes() -> Stretch {
        let green_lagrange = [1.2_f64, 0.9, 1.5].map(|stretch| (stretch * stretch - 1.0) / 2.0);
        let [xx, yy, zz] = green_lagrange;
        Stretch::of(&[xx, yy, zz, 0.0, 0.0, 0.0]).unwrap()
    }

    /// The Green-Lagrange strain (engineering shear) of the stretch `u`.
    fn green_lagrange(u: &Matrix) -> [f64; 6] {
        let c = product(u, u);
        PAIRS.map(|(i, j)| {
            if i == j {
                (c[i][i] - 1.0) / 2.0
            } else {
                c[i][j]
            }
        })
    }

    /// A stretch with principal directions off the global axes.
    const SHEARED: Matrix = [[1.2, 0.1, -0.05], [0.1, 0.9, 0.2], [-0.05, 0.2, 1.5]];

    #[test]
    fn the_logarithmic_strain_of_stretches_along_the_axes_is_their_logarithm() {
        let strain = along_the_axes().logarithmic_strain();
        let expected = [1.2_f64.ln(), 0.9_f64.ln(), 1.5_f64.ln(), 0.0, 0.0, 0.0];
        assert_close(&strain, &expected, 1e-14);
    }

    #[test]
    fn the_stretch_of_a_strain_squares_to_its_cauchy_green_tensor() {
        let stretch = Stretch::of(&green_lagrange(&SHEARED)).unwrap();
        let u = stretch.right();
        assert_close(u.as_flattened(), SHEARED.as_flattened(), 1e-14);
        let unit = product(&u, &stretch.inverse());
        let identity: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        assert_close(unit.as_flattened(), identity.as_flattened(), 1e-14);
        // det of SHEARED by cofactors
        let determinant = 1.2 * (0.9 * 1.5 - 0.2 * 0.2)
            - 0.1 * (0.1 * 1.5 + 0.2 * 0.05)
            - 0.05 * (0.1 * 0.2 + 0.9 * 0.05);
        assert!((stretch.jacobian() - determinant).abs() < 1e-14);
    }

    #[test]
    fn the_unstrained_point_has_no_logarithmic_strain_and_the_unit_stretch() {
        let stretch = Stretch::of(&[0.0; 6]).unwrap();
        assert_close(&stretch.logarithmic_strain(), &[0.0; 6], 0.0);
        assert!((stretch.jacobian() - 1.0).abs() < 1e-15);
    }

    #[test]
    fn a_cauchy_stress_along_a_stretched_axis_is_pulled_back_by_the_stretches() {
        let stress = along_the_axes().second_piola_kirchhoff(&[100.0, 0.0, 0.0, 30.0, 0.0, 0.0]);
        let jacobian = 1.2 * 0.9 * 1.5;
        let expected = [
            jacobian * 100.0 / (1.2 * 1.2),
            0.0,
            0.0,
            jacobian * 30.0 / (1.2 * 0.9),
            0.0,
            0.0,
        ];
        assert_close(&stress, &expected, 1e-12);
    }

    #[test]
    fn pushing_a_stress_forward_and_pulling_it_back_returns_it() {
        let stretch = Stretch::of(&green_lagrange(&SHEARED)).unwrap();
        let pk2 = [120.0, -40.0, 75.0, 30.0, -20.0, 55.0];
        let cauchy = stretch
            .push_forward(&pk2)
            .map(|stress| stress / stretch.jacobian());
        let back = stretch.second_piola_kirchhoff(&cauchy);
        assert_close(&back, &pk2, 1e-11);
    }

    #[test]
    fn a_strain_no_deformation_gives_stops_the_run() {
        let Err(failure) = Stretch::of(&[-0.6, 0.0, 0.0, 0.0, 0.0, 0.0]) else {
            panic!("a strain below -0.5 was accepted");
        };
        assert!(matches!(failure, LawFailure::Stop(message) if message.contains("eigenvalue")));
    }
}
