//! A small-strain law at finite strain (ccx umat_abaqusnl_total.f): the law is given the
//! corotational logarithmic strain `ln U`, its stress is taken as the corotational Cauchy
//! stress, and stress and tangent are pulled back to the second Piola-Kirchhoff stress and
//! its derivative by the Green-Lagrange strain (the change of measure of [`super::logarithmic`]).
//!
//! Only the strain at the end of the increment is converted ("total"): the committed strain
//! and stress reach the law as they are, so the law must depend on the strain and its own
//! state only, not on a strain increment.
//!
//! The material axes of an `*ORIENTATION` are handed to the law unchanged; ccx's own rotation
//! of the strain into them and of the stress and tangent back is not built: the one law with
//! directions that goes through here ([`super::orthotropic_plastic`]) stops the run when it has
//! material axes.

use super::logarithmic::Stretch;
use super::{Kinematics, LawFailure, LawInput, MaterialLaw, MaterialResponse};

/// The small-strain law `L` evaluated at the logarithmic strain (see [`evaluate`]).
pub struct AtLogarithmicStrain<L>(pub L);

impl<L: MaterialLaw> MaterialLaw for AtLogarithmicStrain<L> {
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

/// Evaluates the small-strain `law` at the logarithmic strain of `input.strain` (with
/// [`Kinematics::Small`]) and returns the second Piola-Kirchhoff stress and the tangent ccx
/// builds from the law's response.
///
/// The tangent is the symmetric part of the derivative of that stress: ccx symmetrises it
/// (the Cauchy stress of a law in the logarithmic strain is not the derivative of a potential
/// by the Green-Lagrange strain), so it is not the exact derivative.
///
/// In ccx's linear first iteration (`input.kinematics` is [`Kinematics::Small`]) the strain
/// is converted all the same, and stress and tangent are scaled by `det F` instead of `det U`.
pub fn evaluate(
    law: &dyn MaterialLaw,
    input: &LawInput<'_>,
    state: &mut [f64],
) -> Result<MaterialResponse, LawFailure> {
    let stretch = Stretch::of(&input.strain)?;
    let small = LawInput {
        strain: stretch.logarithmic_strain(),
        kinematics: Kinematics::Small,
        ..*input
    };
    // The pull-back of `Stretch` scales by det U.
    let scale = match input.kinematics {
        Kinematics::Large => 1.0,
        Kinematics::Small => small_strain_volume_ratio(input) / stretch.jacobian(),
    };
    let pulled_back = |response: &MaterialResponse| MaterialResponse {
        stress: stretch
            .second_piola_kirchhoff(&response.stress)
            .map(|value| value * scale),
        tangent: stretch
            .tangent(&response.stress, &response.tangent)
            .map(|row| row.map(|value| value * scale)),
    };
    match law.evaluate(&small, state) {
        Ok(response) => Ok(pulled_back(&response)),
        // ccx goes on after a routine that asked for a cutback, with what the routine left.
        Err(LawFailure::CutBack { factor, response }) => Err(LawFailure::CutBack {
            factor,
            response: Box::new(pulled_back(&response)),
        }),
        Err(stop) => Err(stop),
    }
}

/// ccx's stress factor without NLGEOM: `det F` over the square of the ratio of the total to
/// the mechanical stretch, which is 1 up to the quadratic terms the strain leaves out.
fn small_strain_volume_ratio(input: &LawInput<'_>) -> f64 {
    let f = &input.deformation_gradient;
    let expansion_squared = (0..3)
        .map(|i| {
            let total: f64 = (0..3).map(|k| f[k][i] * f[k][i]).sum();
            total / (2.0 * input.strain[i] + 1.0)
        })
        .sum::<f64>()
        / 3.0;
    let determinant = f[0][0] * (f[1][1] * f[2][2] - f[1][2] * f[2][1])
        - f[0][1] * (f[1][0] * f[2][2] - f[1][2] * f[2][0])
        + f[0][2] * (f[1][0] * f[2][1] - f[1][1] * f[2][0]);
    determinant / expansion_squared
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::lin_iso_el::LinIsoEl;
    use crate::material::tangent_check::{input_at, stress_derivative};

    fn hencky() -> AtLogarithmicStrain<LinIsoEl> {
        AtLogarithmicStrain(LinIsoEl::new(&[210_000.0, 0.3]).unwrap())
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
        for kinematics in [Kinematics::Large, Kinematics::Small] {
            let input = input_at([0.0; 6], kinematics);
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
    fn in_the_linear_first_iteration_the_stress_is_scaled_by_the_volume_ratio_of_the_gradient() {
        // A linear strain taken as a Green-Lagrange strain: stretches 1.2, 1, 1 for the law,
        // while the deformation gradient I + strain has the determinant 1.22.
        let strain = [0.22, 0.0, 0.0, 0.0, 0.0, 0.0];
        let large = hencky()
            .evaluate(&input_at(strain, Kinematics::Large), &mut [])
            .unwrap();
        let small = hencky()
            .evaluate(&input_at(strain, Kinematics::Small), &mut [])
            .unwrap();
        // F_xx² / (2 E_xx + 1) = 1.22² / 1.44 along x and 1 along y and z.
        let expansion_squared = (1.22 * 1.22 / 1.44 + 2.0) / 3.0;
        let ratio = 1.22 / expansion_squared / 1.2;
        for (small, large) in small.stress.iter().zip(large.stress) {
            assert!((small - ratio * large).abs() < 1e-9, "{small}, {large}");
        }
        let (small, large) = (small.tangent[0][0], large.tangent[0][0]);
        assert!((small - ratio * large).abs() < 1e-9, "{small}, {large}");
    }

    /// A law that always asks for a cutback, with the response of the Hencky law meanwhile.
    struct Failing;

    impl MaterialLaw for Failing {
        fn evaluate(
            &self,
            input: &LawInput<'_>,
            state: &mut [f64],
        ) -> Result<MaterialResponse, LawFailure> {
            let response = LinIsoEl::new(&[210_000.0, 0.3])
                .unwrap()
                .evaluate(input, state)?;
            Err(LawFailure::CutBack {
                factor: 0.25,
                response: Box::new(response),
            })
        }
    }

    #[test]
    fn the_response_of_a_law_that_asks_for_a_cutback_is_pulled_back_like_any_other() {
        let input = input_at([0.08, -0.03, 0.05, 0.04, -0.06, 0.02], Kinematics::Large);
        let failure = AtLogarithmicStrain(Failing)
            .evaluate(&input, &mut [])
            .unwrap_err();
        let LawFailure::CutBack { factor, response } = failure else {
            panic!("{failure:?}");
        };
        assert_eq!(factor, 0.25);
        assert_eq!(*response, hencky().evaluate(&input, &mut []).unwrap());
    }

    #[test]
    fn a_strain_that_inverts_the_material_stops_the_run() {
        let input = input_at([-0.6, 0.0, 0.0, 0.0, 0.0, 0.0], Kinematics::Small);
        let failure = hencky().evaluate(&input, &mut []).unwrap_err();
        assert!(matches!(failure, LawFailure::Stop(_)), "{failure:?}");
    }
}
