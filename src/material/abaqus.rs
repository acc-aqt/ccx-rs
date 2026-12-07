use super::law::IDENTITY;
use super::symmetrized;
use super::umat::{SampleUmat, UmatInput};
use super::{LawFailure, LawInput, MaterialLaw, MaterialResponse};

/// The user material ABAQUS (ccx umat_abaqus.f): ccx's interface for an Abaqus-style routine
/// without any change of measure. The routine gets ccx's mechanical strain at the start of
/// the increment and its increment (Green-Lagrange under NLGEOM) and its stress is used as it
/// is (second Piola-Kirchhoff under NLGEOM). The routine is ccx's sample umat.f.
///
/// ccx rotates strain, stress and tangent into an `*ORIENTATION` and back; that is left out,
/// since it changes nothing for the isotropic sample routine.
pub struct Abaqus {
    umat: SampleUmat,
}

impl Abaqus {
    pub fn new(constants: &[f64]) -> Result<Self, String> {
        Ok(Abaqus {
            umat: SampleUmat::new(constants)?,
        })
    }
}

impl MaterialLaw for Abaqus {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let strain = input.committed.strain;
        let output = self.umat.call(&UmatInput {
            stress: input.committed.stress,
            strain,
            strain_increment: std::array::from_fn(|i| input.strain[i] - strain[i]),
            rotation_increment: IDENTITY,
        });
        Ok(MaterialResponse {
            stress: output.stress,
            tangent: symmetrized(&output.ddsdde),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::tangent_check::{assert_tangent_is_the_stress_derivative, input_at};
    use crate::material::{Committed, Kinematics};

    fn steel() -> Abaqus {
        Abaqus::new(&[210_000.0, 0.3]).unwrap()
    }

    /// Lame constants of E = 210000, nu = 0.3.
    const LAMBDA: f64 = 121_153.846_153_846_15;
    const MU: f64 = 80_769.230_769_230_77;

    /// A point whose last converged increment ended at another strain and stress.
    fn after_an_increment(strain: [f64; 6], kinematics: Kinematics) -> LawInput<'static> {
        LawInput {
            committed: Committed {
                strain: [0.004, 0.001, -0.002, 0.01, 0.0, -0.003],
                stress: [700.0, 300.0, -100.0, 800.0, 0.0, -250.0],
                ..Committed::VIRGIN
            },
            ..input_at(strain, kinematics)
        }
    }

    #[test]
    fn the_stress_is_hookes_law_of_the_strain_at_the_end_of_the_increment() {
        let strain = [0.01, 0.0, 0.0, 0.02, 0.0, 0.0];
        let expected = [
            (LAMBDA + 2.0 * MU) * 0.01,
            LAMBDA * 0.01,
            LAMBDA * 0.01,
            MU * 0.02,
            0.0,
            0.0,
        ];
        for kinematics in [Kinematics::Small, Kinematics::Large] {
            let response = steel()
                .evaluate(&after_an_increment(strain, kinematics), &mut [])
                .unwrap();
            for (actual, expected) in response.stress.iter().zip(expected) {
                assert!((actual - expected).abs() < 1e-9, "{:?}", response.stress);
            }
        }
    }

    #[test]
    fn the_tangent_is_the_derivative_of_the_stress() {
        let strain = [0.03, -0.01, 0.02, 0.015, -0.02, 0.01];
        for kinematics in [Kinematics::Small, Kinematics::Large] {
            let input = after_an_increment(strain, kinematics);
            assert_tangent_is_the_stress_derivative(&steel(), &input, 1e-9);
        }
    }

    #[test]
    fn fewer_than_two_constants_do_not_fit_the_sample_routine() {
        let Err(message) = Abaqus::new(&[210_000.0]) else {
            panic!("one constant was accepted");
        };
        assert!(message.contains("two constants E, nu"), "{message}");
    }
}
