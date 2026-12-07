//! The user materials UNDO_NLGEOM_LIN_ISO_EL and UNDO_NLGEOM_LIN_EL (ccx
//! umat_undo_nlgeom_lin_iso_el.f, umat_undo_nlgeom_lin_el.f): linear elasticity of the Biot
//! strain `U - I`, which a rigid rotation leaves at zero, inside an NLGEOM step.
//!
//! The element uses the stress as second Piola-Kirchhoff stress and the tangent as its
//! derivative with respect to the Green-Lagrange strain, as for any law. The tangent these
//! laws return is the constant elasticity matrix, the derivative with respect to the Biot
//! strain: it is the exact derivative at the undeformed point only.

use super::law::IDENTITY;
use super::linear_elastic::times;
use super::{
    ElasticityMatrix, LawFailure, LawInput, LinearElastic, MaterialLaw, MaterialResponse, PAIRS,
    Response, isotropic,
};
use crate::model::{Elastic, IsotropicElastic};

/// UNDO_NLGEOM_LIN_ISO_EL: isotropic, constants E, nu. The Biot strain is that of the
/// deformation gradient, and it is also the strain the point reports (ccx overwrites `eloc`).
pub struct UndoNlgeomLinIsoEl {
    d: ElasticityMatrix,
}

impl UndoNlgeomLinIsoEl {
    pub fn new(constants: &[f64]) -> Result<Self, String> {
        let &[youngs_modulus, poissons_ratio, ..] = constants else {
            return Err("UNDO_NLGEOM_LIN_ISO_EL needs the two constants E, nu".to_string());
        };
        Ok(UndoNlgeomLinIsoEl {
            d: isotropic(IsotropicElastic {
                youngs_modulus,
                poissons_ratio,
            }),
        })
    }

    /// The Biot strain at the deformation gradient ccx hands the routine. In the linear
    /// first iteration that is the one of the total displacements, while the element is
    /// evaluated at their change: the two displacement gradients add up.
    fn biot_strain(input: &LawInput<'_>) -> [f64; 6] {
        let mut f = input.deformation_gradient;
        if input.response == Response::Elastic {
            let start = &input.committed.deformation_gradient;
            for i in 0..3 {
                for j in 0..3 {
                    f[i][j] += start[i][j] - IDENTITY[i][j];
                }
            }
        }
        biot_strain(&right_cauchy_green(&f))
    }
}

impl MaterialLaw for UndoNlgeomLinIsoEl {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        Ok(MaterialResponse {
            stress: times(&self.d, &Self::biot_strain(input)),
            tangent: self.d,
        })
    }

    fn reported_strain(&self, input: &LawInput<'_>) -> [f64; 6] {
        Self::biot_strain(input)
    }
}

/// UNDO_NLGEOM_LIN_EL: isotropic, orthotropic or anisotropic by the number of constants (2,
/// 9 or 21, in the order of `*ELASTIC`), with the directions of the element's orientation.
/// The Biot strain is that of the Green-Lagrange strain the point is handed, which stays the
/// strain the point reports.
pub struct UndoNlgeomLinEl {
    elastic: Elastic,
}

impl UndoNlgeomLinEl {
    pub fn new(constants: &[f64]) -> Result<Self, String> {
        let elastic = match *constants {
            [youngs_modulus, poissons_ratio] => Elastic::Isotropic(IsotropicElastic {
                youngs_modulus,
                poissons_ratio,
            }),
            _ => match (constants.try_into(), constants.try_into()) {
                (Ok(nine), _) => Elastic::Orthotropic(nine),
                (_, Ok(all)) => Elastic::Anisotropic(all),
                _ => return Err("UNDO_NLGEOM_LIN_EL needs 2, 9 or 21 constants".to_string()),
            },
        };
        Ok(UndoNlgeomLinEl { elastic })
    }

    /// The right Cauchy-Green tensor `I + 2 E` of the strain ccx hands the routine. In the
    /// linear first iteration that is the Green-Lagrange strain at the start of the
    /// increment and not the strain of the displacement change, so the prescribed change
    /// gives no stress there.
    fn right_cauchy_green(input: &LawInput<'_>) -> [[f64; 3]; 3] {
        if input.response == Response::Elastic {
            return right_cauchy_green(&input.committed.deformation_gradient);
        }
        let mut c = IDENTITY;
        for (value, &(i, j)) in input.strain.iter().zip(&PAIRS) {
            c[i][j] += if i == j { 2.0 * value } else { *value };
            c[j][i] = c[i][j];
        }
        c
    }
}

impl MaterialLaw for UndoNlgeomLinEl {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let d = LinearElastic::of(&self.elastic, input.orientation).d;
        Ok(MaterialResponse {
            stress: times(&d, &biot_strain(&Self::right_cauchy_green(input))),
            tangent: d,
        })
    }
}

/// `F^T F`.
fn right_cauchy_green(f: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| f[k][i] * f[k][j]).sum()))
}

/// The Biot strain `U - I` (engineering shear) of the right Cauchy-Green tensor `c = U^2`:
/// the principal stretches give the invariants of `U`, and those `U` in closed form (Simo and
/// Hughes, as both ccx routines).
fn biot_strain(c: &[[f64; 3]; 3]) -> [f64; 6] {
    let [w1, w2, w3] = symmetric_eigenvalues(c).map(f64::sqrt);
    let v1 = w1 + w2 + w3;
    let v2 = w1 * w2 + w2 * w3 + w3 * w1;
    let v3 = w1 * w2 * w3;
    PAIRS.map(|(i, j)| {
        let c2: f64 = (0..3).map(|k| c[i][k] * c[k][j]).sum();
        let u = (-c2 + (v1 * v1 - v2) * c[i][j] + v1 * v3 * IDENTITY[i][j]) / (v1 * v2 - v3);
        if i == j { u - 1.0 } else { 2.0 * u }
    })
}

/// The eigenvalues of the symmetric matrix `a` by cyclic Jacobi rotations (ccx eigsymd.f is
/// LAPACK dsyev; only the eigenvalues are used, in any order).
fn symmetric_eigenvalues(a: &[[f64; 3]; 3]) -> [f64; 3] {
    let mut a = *a;
    for _sweep in 0..50 {
        let off_diagonal = a[0][1].abs() + a[0][2].abs() + a[1][2].abs();
        if off_diagonal == 0.0 {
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
            let r = 3 - p - q;
            let (apr, aqr) = (a[p][r], a[q][r]);
            a[p][p] -= t * a[p][q];
            a[q][q] += t * a[p][q];
            a[p][q] = 0.0;
            a[q][p] = 0.0;
            a[p][r] = c * apr - s * aqr;
            a[r][p] = a[p][r];
            a[q][r] = s * apr + c * aqr;
            a[r][q] = a[q][r];
        }
    }
    [a[0][0], a[1][1], a[2][2]]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::tangent_check::{assert_tangent_is_the_stress_derivative, input_at};
    use crate::material::{Committed, Kinematics};

    /// Lame constants of E = 210000, nu = 0.3.
    const LAMBDA: f64 = 121_153.846_153_846_15;
    const MU: f64 = 80_769.230_769_230_77;

    /// A turn of 0.6 rad about an oblique axis (Rodrigues' formula), as `R[i][j]`.
    fn rotation() -> [[f64; 3]; 3] {
        let n = [2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0];
        let (s, c) = 0.6_f64.sin_cos();
        let cross = [[0.0, -n[2], n[1]], [n[2], 0.0, -n[0]], [-n[1], n[0], 0.0]];
        std::array::from_fn(|i| {
            std::array::from_fn(|j| c * IDENTITY[i][j] + s * cross[i][j] + (1.0 - c) * n[i] * n[j])
        })
    }

    /// The right stretch tensor with the Biot strain 0.02, -0.01, 0, shear xy 0.02.
    const STRETCH: [[f64; 3]; 3] = [[1.02, 0.01, 0.0], [0.01, 0.99, 0.0], [0.0, 0.0, 1.0]];

    /// The Green-Lagrange strain `(U^2 - I) / 2` of `STRETCH`, engineering shear.
    const GREEN_LAGRANGE: [f64; 6] = [0.02025, -0.0099, 0.0, 0.0201, 0.0, 0.0];

    fn product(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
        std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
    }

    fn input_with(deformation_gradient: [[f64; 3]; 3]) -> LawInput<'static> {
        LawInput {
            deformation_gradient,
            ..input_at([0.0; 6], Kinematics::Large)
        }
    }

    fn assert_close(actual: &[f64; 6], expected: &[f64; 6], tolerance: f64) {
        for (a, e) in actual.iter().zip(expected) {
            assert!(
                (a - e).abs() < tolerance,
                "{actual:?}, expected {expected:?}"
            );
        }
    }

    fn iso() -> UndoNlgeomLinIsoEl {
        UndoNlgeomLinIsoEl::new(&[210_000.0, 0.3]).unwrap()
    }

    #[test]
    fn a_rigid_rotation_gives_the_isotropic_law_no_stress_and_no_strain() {
        let input = input_with(rotation());
        let response = iso().evaluate(&input, &mut []).unwrap();
        assert_close(&response.stress, &[0.0; 6], 1e-9);
        assert_close(&iso().reported_strain(&input), &[0.0; 6], 1e-15);
    }

    #[test]
    fn the_isotropic_law_is_hookes_law_of_the_stretch_under_a_rotation() {
        let input = input_with(product(&rotation(), &STRETCH));
        let response = iso().evaluate(&input, &mut []).unwrap();
        let expected = [
            (LAMBDA + 2.0 * MU) * 0.02 - LAMBDA * 0.01,
            LAMBDA * 0.02 - (LAMBDA + 2.0 * MU) * 0.01,
            LAMBDA * 0.01,
            MU * 0.02,
            0.0,
            0.0,
        ];
        assert_close(&response.stress, &expected, 1e-8);
        let biot = [0.02, -0.01, 0.0, 0.02, 0.0, 0.0];
        assert_close(&iso().reported_strain(&input), &biot, 1e-14);
    }

    #[test]
    fn the_isotropic_law_takes_the_total_deformation_in_the_linear_first_iteration() {
        // Evaluated at the displacement change: 1 % more stretch on a committed 1 %.
        let stretched = [[1.01, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let input = LawInput {
            committed: Committed {
                deformation_gradient: stretched,
                ..Committed::VIRGIN
            },
            kinematics: Kinematics::Small,
            response: Response::Elastic,
            ..input_with(stretched)
        };
        let response = iso().evaluate(&input, &mut []).unwrap();
        let expected = [
            (LAMBDA + 2.0 * MU) * 0.02,
            LAMBDA * 0.02,
            LAMBDA * 0.02,
            0.0,
            0.0,
            0.0,
        ];
        assert_close(&response.stress, &expected, 1e-8);
    }

    /// D1111, D1122, D2222, D1133, D2233, D3333, D1212, D1313, D2323.
    const ORTHOTROPIC: [f64; 9] = [100.0, 20.0, 90.0, 15.0, 18.0, 80.0, 30.0, 25.0, 35.0];

    #[test]
    fn two_constants_give_hookes_law_of_the_biot_strain_of_the_green_lagrange_strain() {
        let law = UndoNlgeomLinEl::new(&[210_000.0, 0.3]).unwrap();
        // The deformation gradient is not looked at.
        let input = input_at(GREEN_LAGRANGE, Kinematics::Large);
        let response = law.evaluate(&input, &mut []).unwrap();
        let expected = [
            (LAMBDA + 2.0 * MU) * 0.02 - LAMBDA * 0.01,
            LAMBDA * 0.02 - (LAMBDA + 2.0 * MU) * 0.01,
            LAMBDA * 0.01,
            MU * 0.02,
            0.0,
            0.0,
        ];
        assert_close(&response.stress, &expected, 1e-8);
        assert_eq!(law.reported_strain(&input), GREEN_LAGRANGE);
    }

    #[test]
    fn nine_constants_are_orthotropic_along_the_orientation() {
        let law = UndoNlgeomLinEl::new(&ORTHOTROPIC).unwrap();
        let input = input_at(GREEN_LAGRANGE, Kinematics::Large);
        let response = law.evaluate(&input, &mut []).unwrap();
        let expected = [
            100.0 * 0.02 - 20.0 * 0.01,
            20.0 * 0.02 - 90.0 * 0.01,
            15.0 * 0.02 - 18.0 * 0.01,
            30.0 * 0.02,
            0.0,
            0.0,
        ];
        assert_close(&response.stress, &expected, 1e-12);

        // Material axis 1 along global y, axis 2 along global -x, axis 3 along z.
        let axes = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let input = LawInput {
            orientation: Some(&axes),
            ..input
        };
        let response = law.evaluate(&input, &mut []).unwrap();
        let expected = [
            90.0 * 0.02 - 20.0 * 0.01,
            20.0 * 0.02 - 100.0 * 0.01,
            18.0 * 0.02 - 15.0 * 0.01,
            30.0 * 0.02,
            0.0,
            0.0,
        ];
        assert_close(&response.stress, &expected, 1e-12);
    }

    #[test]
    fn twenty_one_constants_are_anisotropic() {
        // D1112 = 7 couples the shear xy into the normal stress xx.
        let constants: [f64; 21] = std::array::from_fn(|i| (i + 1) as f64);
        let law = UndoNlgeomLinEl::new(&constants).unwrap();
        let input = input_at(GREEN_LAGRANGE, Kinematics::Large);
        let response = law.evaluate(&input, &mut []).unwrap();
        let expected = [
            1.0 * 0.02 - 2.0 * 0.01 + 7.0 * 0.02,
            2.0 * 0.02 - 3.0 * 0.01 + 8.0 * 0.02,
            4.0 * 0.02 - 5.0 * 0.01 + 9.0 * 0.02,
            7.0 * 0.02 - 8.0 * 0.01 + 10.0 * 0.02,
            11.0 * 0.02 - 12.0 * 0.01 + 14.0 * 0.02,
            16.0 * 0.02 - 17.0 * 0.01 + 19.0 * 0.02,
        ];
        assert_close(&response.stress, &expected, 1e-12);
    }

    #[test]
    fn another_number_of_constants_fits_no_form_of_the_law() {
        for count in [0, 1, 3, 8, 10, 20, 22] {
            let message = UndoNlgeomLinEl::new(&vec![1.0; count]).err();
            assert_eq!(
                message.as_deref(),
                Some("UNDO_NLGEOM_LIN_EL needs 2, 9 or 21 constants"),
                "{count} constants"
            );
        }
    }

    #[test]
    fn the_prescribed_change_gives_no_stress_in_the_linear_first_iteration() {
        let law = UndoNlgeomLinEl::new(&[210_000.0, 0.3]).unwrap();
        // The strain handed over is that of the change; ccx's routine gets the committed one.
        let change = LawInput {
            response: Response::Elastic,
            ..input_at([0.01, 0.0, 0.0, 0.0, 0.0, 0.0], Kinematics::Small)
        };
        let response = law.evaluate(&change, &mut []).unwrap();
        assert_eq!(response.stress, [0.0; 6]);
        assert!((response.tangent[0][0] - (LAMBDA + 2.0 * MU)).abs() < 1e-9);

        let committed = LawInput {
            committed: Committed {
                deformation_gradient: product(&rotation(), &STRETCH),
                ..Committed::VIRGIN
            },
            ..change
        };
        let response = law.evaluate(&committed, &mut []).unwrap();
        assert!(
            (response.stress[3] - MU * 0.02).abs() < 1e-8,
            "{:?}",
            response.stress
        );
    }

    #[test]
    fn the_tangent_is_the_stress_derivative_at_the_undeformed_point() {
        let input = input_at([0.0; 6], Kinematics::Large);
        assert_tangent_is_the_stress_derivative(&iso(), &input, 1e-9);
        let law = UndoNlgeomLinEl::new(&ORTHOTROPIC).unwrap();
        assert_tangent_is_the_stress_derivative(&law, &input, 1e-9);
    }

    #[test]
    fn the_eigenvalues_of_a_symmetric_matrix_are_found() {
        // Eigenvector (1,-1,0) with eigenvalue 1; the others are the roots of x^2 - 6x + 7.
        let a = [[2.0, 1.0, 1.0], [1.0, 2.0, 1.0], [1.0, 1.0, 3.0]];
        let mut values = symmetric_eigenvalues(&a);
        values.sort_by(f64::total_cmp);
        let root = 2.0_f64.sqrt();
        for (value, expected) in values.into_iter().zip([1.0, 3.0 - root, 3.0 + root]) {
            assert!((value - expected).abs() < 1e-14, "{values:?}");
        }
    }
}
