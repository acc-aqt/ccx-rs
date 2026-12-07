use super::{LawFailure, LawInput, MaterialLaw, MaterialResponse};
use crate::model::RambergOsgood;

/// `*DEFORMATION PLASTICITY` at small strain (ccx umat_def_plas.f): the Ramberg-Osgood law
/// `E eps = sigma + alpha (|sigma| / sigma0)^(n-1) sigma`, a nonlinear elastic law of the
/// strain alone. ccx always evaluates it at the logarithmic strain
/// ([`super::logarithmic_strain`]).
///
/// Its one state variable is the equivalent plastic strain, recomputed from the strain at
/// every evaluation.
pub struct DeformationPlasticity {
    constants: RambergOsgood,
}

impl DeformationPlasticity {
    pub fn new(constants: RambergOsgood) -> Self {
        DeformationPlasticity { constants }
    }

    /// The Mises stress `q` of the equivalent deviatoric strain `eq`, and the term
    /// `alpha (q / sigma0)^(n-1)` it was found with, by ccx's Newton iteration on
    /// `E eq = (2 (1 + nu) / 3 + alpha (q / sigma0)^(n-1)) q`, which stops before the
    /// correction that falls below `1e-4 q`.
    fn mises_stress(&self, eq: f64) -> (f64, f64) {
        let RambergOsgood {
            youngs_modulus: e,
            poissons_ratio: nu,
            yield_stress: s0,
            exponent: n,
            yield_offset: alpha,
        } = self.constants;
        let elastic = 3.0 * e / (2.0 * (1.0 + nu)) * eq;
        let mut q = if elastic <= s0 {
            elastic
        } else {
            (s0.powf(n - 1.0) * e * eq / alpha).powf(1.0 / n)
        };
        let c1 = 2.0 * (1.0 + nu) / 3.0;
        loop {
            let c2 = alpha * (q / s0).powf(n - 1.0);
            let dq = (e * eq - (c1 + c2) * q) / (c1 + n * c2);
            if dq.abs() < q * 1e-4 || dq.abs() < 1e-10 {
                return (q, c2);
            }
            q += dq;
        }
    }
}

/// `sqrt(2/3 t:t)` of a deviatoric tensor with tensor shear components.
fn equivalent(tensor: &[f64; 6]) -> f64 {
    let normal: f64 = tensor[..3].iter().map(|value| value * value).sum();
    let shear: f64 = tensor[3..].iter().map(|value| value * value).sum();
    (2.0 / 3.0 * (normal + 2.0 * shear)).sqrt()
}

impl MaterialLaw for DeformationPlasticity {
    fn state_variables(&self) -> usize {
        1
    }

    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let RambergOsgood {
            youngs_modulus: e,
            poissons_ratio: nu,
            exponent: n,
            ..
        } = self.constants;
        let mean = (input.strain[0] + input.strain[1] + input.strain[2]) / 3.0;
        // The deviatoric strain, tensor shear.
        let deviator: [f64; 6] = std::array::from_fn(|i| {
            if i < 3 {
                input.strain[i] - mean
            } else {
                input.strain[i] / 2.0
            }
        });
        let eq = equivalent(&deviator);
        let (q, c2) = self.mises_stress(eq);

        // tangent = shear (I - coupling e e) + volumetric 1 1, with e the deviatoric strain.
        let (shear, coupling) = if eq < 1e-10 {
            (e / (1.0 + nu), 0.0)
        } else {
            let c1 = 2.0 / (3.0 * eq);
            (
                c1 * q,
                c1 * (1.0 / eq - 1.0 / (eq + (n - 1.0) * c2 * q / e)),
            )
        };
        let bulk = e / (1.0 - 2.0 * nu);
        let volumetric = (bulk - shear) / 3.0;
        let tangent = std::array::from_fn(|row| {
            std::array::from_fn(|column| {
                let identity = match (row == column, row < 3) {
                    (true, true) => 1.0,
                    (true, false) => 0.5,
                    (false, _) => 0.0,
                };
                let unit = if row < 3 && column < 3 { 1.0 } else { 0.0 };
                shear * (identity - coupling * deviator[row] * deviator[column]) + volumetric * unit
            })
        });

        let secant = if eq < 1e-10 {
            0.0
        } else {
            2.0 * q / (3.0 * eq)
        };
        let deviatoric_stress = deviator.map(|value| secant * value);
        let pressure = -bulk * mean;
        let stress = std::array::from_fn(|i| {
            if i < 3 {
                deviatoric_stress[i] - pressure
            } else {
                deviatoric_stress[i]
            }
        });

        // The part of the deviatoric strain the shear modulus does not explain.
        let compliance = (1.0 + nu) / e;
        let plastic: [f64; 6] =
            std::array::from_fn(|i| deviator[i] - deviatoric_stress[i] * compliance);
        state[0] = equivalent(&plastic);
        Ok(MaterialResponse { stress, tangent })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::tangent_check::{assert_tangent_is_the_stress_derivative, input_at};
    use crate::material::{Committed, Kinematics};

    const E: f64 = 190_000.0;
    const NU: f64 = 0.34;
    const YIELD: f64 = 900.0;
    const N: f64 = 12.0;
    const ALPHA: f64 = 0.45;

    fn law() -> DeformationPlasticity {
        DeformationPlasticity::new(RambergOsgood {
            youngs_modulus: E,
            poissons_ratio: NU,
            yield_stress: YIELD,
            exponent: N,
            yield_offset: ALPHA,
        })
    }

    fn evaluate(strain: [f64; 6]) -> (MaterialResponse, f64) {
        let mut state = [0.0];
        let response = law()
            .evaluate(&input_at(strain, Kinematics::Small), &mut state)
            .unwrap();
        (response, state[0])
    }

    #[test]
    fn uniaxial_stress_follows_the_ramberg_osgood_curve() {
        // The strain of the uniaxial stress 1000: axial from the curve, lateral from the
        // elastic contraction and the incompressible plastic part.
        let stress = 1000.0;
        let plastic = ALPHA * (stress / YIELD).powf(N - 1.0) * stress / E;
        let axial = stress / E + plastic;
        let lateral = -NU * stress / E - plastic / 2.0;
        let (response, state) = evaluate([axial, lateral, lateral, 0.0, 0.0, 0.0]);
        // ccx's iteration leaves a relative error of up to 1e-4 in the Mises stress.
        let tolerance = 1e-4 * stress;
        assert!(
            (response.stress[0] - stress).abs() < tolerance,
            "{:?}",
            response.stress
        );
        for lateral_stress in &response.stress[1..3] {
            assert!(lateral_stress.abs() < tolerance, "{:?}", response.stress);
        }
        assert!(
            (state - plastic).abs() < 1e-4 * plastic,
            "{state}, {plastic}"
        );
    }

    #[test]
    fn far_below_the_yield_stress_the_law_is_hookes() {
        let (response, state) = evaluate([1e-6, 0.0, 0.0, 2e-6, 0.0, 0.0]);
        let mu = E / (2.0 * (1.0 + NU));
        let lambda = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU));
        let expected = [
            (lambda + 2.0 * mu) * 1e-6,
            lambda * 1e-6,
            lambda * 1e-6,
            mu * 2e-6,
        ];
        for (actual, expected) in response.stress.iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-9, "{:?}", response.stress);
        }
        assert!(state < 1e-12, "{state}");
    }

    #[test]
    fn at_zero_strain_the_tangent_is_the_elastic_one() {
        let (response, _) = evaluate([0.0; 6]);
        let mu = E / (2.0 * (1.0 + NU));
        let lambda = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU));
        assert_eq!(response.stress, [0.0; 6]);
        assert!((response.tangent[0][0] - (lambda + 2.0 * mu)).abs() < 1e-9);
        assert!((response.tangent[0][1] - lambda).abs() < 1e-9);
        assert!((response.tangent[3][3] - mu).abs() < 1e-9);
    }

    /// The tangent is the exact derivative of the law, but ccx stops the iteration for the
    /// Mises stress at a relative error of 1e-4, so the stress it is compared with is only
    /// that accurate.
    #[test]
    fn the_small_strain_tangent_is_the_derivative_of_the_stress_within_the_iteration_error() {
        let strain = [0.012, -0.004, 0.003, 0.006, -0.008, 0.004];
        let input = LawInput {
            committed: Committed {
                state: &[0.0],
                ..Committed::VIRGIN
            },
            ..input_at(strain, Kinematics::Small)
        };
        assert_tangent_is_the_stress_derivative(&law(), &input, 1e-3);
    }
}
