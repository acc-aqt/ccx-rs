use super::linear_elastic::times;
use super::{ElasticityMatrix, LawFailure, LawInput, MaterialLaw, MaterialResponse, isotropic};
use crate::model::IsotropicElastic;

/// The user material LIN_ISO_EL (ccx umat_lin_iso_el.f): isotropic linear elasticity from
/// the constants E, nu. It has no state and no directions, and does not look at the
/// kinematics: under NLGEOM it is the St. Venant-Kirchhoff material, like `*ELASTIC`. Unlike
/// `*ELASTIC` it returns the full tangent, so the hourglass modulus of a C3D8R element is
/// its first component and not E.
pub struct LinIsoEl {
    d: ElasticityMatrix,
}

impl LinIsoEl {
    pub fn new(constants: &[f64]) -> Result<Self, String> {
        let &[youngs_modulus, poissons_ratio, ..] = constants else {
            return Err("LIN_ISO_EL needs the two constants E, nu".to_string());
        };
        Ok(LinIsoEl {
            d: isotropic(IsotropicElastic {
                youngs_modulus,
                poissons_ratio,
            }),
        })
    }
}

impl MaterialLaw for LinIsoEl {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        Ok(MaterialResponse {
            stress: times(&self.d, &input.strain),
            tangent: self.d,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::Kinematics;
    use crate::material::tangent_check::{assert_tangent_is_the_stress_derivative, input_at};

    fn steel() -> LinIsoEl {
        LinIsoEl::new(&[210_000.0, 0.3]).unwrap()
    }

    /// Lame constants of E = 210000, nu = 0.3.
    const LAMBDA: f64 = 121_153.846_153_846_15;
    const MU: f64 = 80_769.230_769_230_77;

    #[test]
    fn the_stress_is_hookes_law_of_the_strain_under_both_kinematics() {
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
                .evaluate(&input_at(strain, kinematics), &mut [])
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
            let input = input_at(strain, kinematics);
            assert_tangent_is_the_stress_derivative(&steel(), &input, 1e-9);
        }
    }

    #[test]
    fn the_hourglass_modulus_is_the_first_tangent_component_and_not_youngs_modulus() {
        let law = steel();
        let input = input_at([0.0; 6], Kinematics::Small);
        let tangent = law.evaluate(&input, &mut []).unwrap().tangent;
        let modulus = law.hourglass_modulus(&tangent);
        assert!((modulus - (LAMBDA + 2.0 * MU)).abs() < 1e-9, "{modulus}");
    }
}
