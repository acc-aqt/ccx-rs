use std::f64::consts::PI;

use super::logarithmic::eigen;
use super::{LawFailure, LawInput, MaterialLaw, MaterialResponse, PAIRS};

/// Which principal strains the material resists.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    Tension,
    Compression,
}

/// The user materials TENSION_ONLY and COMPRESSION_ONLY (ccx umat_tension_only.f and
/// umat_compression_only.f): from the constants E and a limit, each principal strain `e` of the
/// strain it is handed gives the principal stress `E e (1/2 + atan(s e / eps) / pi)`, with
/// `eps = limit pi / E` and `s` +1 for tension, -1 for compression. Far on the resisted side the
/// stress is `E e`, far on the other side it tends to `-limit`. It has no state and no
/// directions. The tangent is the exact derivative of the stress.
pub struct OneSided {
    side: Side,
    youngs_modulus: f64,
    eps: f64,
}

impl OneSided {
    pub fn tension_only(constants: &[f64]) -> Result<Self, String> {
        Self::new(Side::Tension, constants)
    }

    pub fn compression_only(constants: &[f64]) -> Result<Self, String> {
        Self::new(Side::Compression, constants)
    }

    fn new(side: Side, constants: &[f64]) -> Result<Self, String> {
        let name = match side {
            Side::Tension => "TENSION_ONLY",
            Side::Compression => "COMPRESSION_ONLY",
        };
        let &[youngs_modulus, limit, ..] = constants else {
            return Err(format!(
                "{name} needs the two constants E and a limit stress"
            ));
        };
        if youngs_modulus < 1e-30 {
            return Err(format!("{name}: the Young's modulus is too small"));
        }
        if limit < 1e-30 {
            return Err(format!("{name}: the limit stress is too small"));
        }
        Ok(OneSided {
            side,
            youngs_modulus,
            eps: limit * PI / youngs_modulus,
        })
    }

    fn sign(&self) -> f64 {
        match self.side {
            Side::Tension => 1.0,
            Side::Compression => -1.0,
        }
    }

    /// The principal stress of the principal strain `e`.
    fn stress_of(&self, e: f64) -> f64 {
        self.youngs_modulus * e * (0.5 + (self.sign() * e / self.eps).atan() / PI)
    }

    /// The derivative of [`Self::stress_of`].
    fn slope_of(&self, e: f64) -> f64 {
        let ratio = e / self.eps;
        self.youngs_modulus
            * (0.5
                + (self.sign() * ratio).atan() / PI
                + self.sign() * ratio / (PI * (1.0 + ratio * ratio)))
    }
}

impl MaterialLaw for OneSided {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let mut strain = [[0.0; 3]; 3];
        for (value, &(i, j)) in input.strain.iter().zip(&PAIRS) {
            strain[i][j] = if i == j { *value } else { value / 2.0 };
            strain[j][i] = strain[i][j];
        }
        let (values, vectors) = eigen(strain);
        let n = |p: usize, k: usize| vectors[k][p];
        let stresses = values.map(|e| self.stress_of(e));
        let slopes = values.map(|e| self.slope_of(e));
        // The factor of the pair p, q of principal directions: the difference quotient, or the
        // slope where ccx takes the two values as equal.
        let factor = |p: usize, q: usize| {
            if p == q || (values[p] - values[q]).abs() < 1e-10 {
                slopes[q]
            } else {
                (stresses[p] - stresses[q]) / (values[p] - values[q])
            }
        };
        let stress = PAIRS.map(|(a, b)| (0..3).map(|p| stresses[p] * n(p, a) * n(p, b)).sum());
        let tangent = PAIRS.map(|(a, b)| {
            PAIRS.map(|(k, l)| {
                let mut sum = 0.0;
                for p in 0..3 {
                    for q in 0..3 {
                        sum += factor(p, q)
                            * n(p, a)
                            * n(q, b)
                            * 0.5
                            * (n(p, k) * n(q, l) + n(p, l) * n(q, k));
                    }
                }
                sum
            })
        });
        Ok(MaterialResponse { stress, tangent })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::Kinematics;
    use crate::material::tangent_check::{
        assert_close, assert_tangent_is_the_stress_derivative, input_at,
    };

    /// E = 1000 and a limit of 1: eps = pi / 1000.
    fn tension_only() -> OneSided {
        OneSided::tension_only(&[1000.0, 1.0]).unwrap()
    }

    fn compression_only() -> OneSided {
        OneSided::compression_only(&[1000.0, 1.0]).unwrap()
    }

    fn stress(law: &OneSided, strain: [f64; 6]) -> [f64; 6] {
        let input = input_at(strain, Kinematics::Small);
        law.evaluate(&input, &mut []).unwrap().stress
    }

    #[test]
    fn a_principal_strain_on_the_resisted_side_gives_nearly_the_elastic_stress() {
        // e = 0.1 = 100 eps / pi: 1000 * 0.1 * (1/2 + atan(100/pi)/pi) = 99.0002...
        let expected = 100.0 * (0.5 + (100.0 / PI).atan() / PI);
        assert_close(
            &stress(&tension_only(), [0.1, 0.0, 0.0, 0.0, 0.0, 0.0]),
            &[expected, 0.0, 0.0, 0.0, 0.0, 0.0],
            1e-12,
        );
        assert_close(
            &stress(&compression_only(), [-0.1, 0.0, 0.0, 0.0, 0.0, 0.0]),
            &[-expected, 0.0, 0.0, 0.0, 0.0, 0.0],
            1e-12,
        );
    }

    #[test]
    fn a_principal_strain_on_the_other_side_gives_at_most_the_limit_stress() {
        let compressed = stress(&tension_only(), [-0.1, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert!(
            compressed[0] < 0.0 && compressed[0] > -1.0,
            "{compressed:?}"
        );
        let stretched = stress(&compression_only(), [0.1, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert!(stretched[0] > 0.0 && stretched[0] < 1.0, "{stretched:?}");
    }

    #[test]
    fn a_pure_shear_is_resisted_along_its_stretched_direction_only() {
        // Shear gamma = 0.2: principal strains +-0.1 along the diagonals of x and y.
        let along = 100.0 * (0.5 + (100.0 / PI).atan() / PI);
        let across = -100.0 * (0.5 - (100.0 / PI).atan() / PI);
        let (normal, shear) = ((along + across) / 2.0, (along - across) / 2.0);
        assert_close(
            &stress(&tension_only(), [0.0, 0.0, 0.0, 0.2, 0.0, 0.0]),
            &[normal, normal, 0.0, shear, 0.0, 0.0],
            1e-10,
        );
    }

    #[test]
    fn the_tangent_is_the_derivative_of_the_stress() {
        let strains = [
            [0.03, -0.01, 0.02, 0.015, -0.02, 0.01],
            [0.001, -0.002, 0.0005, 0.003, 0.0, -0.001],
            [0.02, 0.02, -0.01, 0.0, 0.0, 0.0],
        ];
        for law in [tension_only(), compression_only()] {
            for strain in strains {
                for kinematics in [Kinematics::Small, Kinematics::Large] {
                    let input = input_at(strain, kinematics);
                    assert_tangent_is_the_stress_derivative(&law, &input, 1e-6);
                }
            }
        }
    }

    #[test]
    fn equal_principal_strains_give_the_slope_as_tangent() {
        let input = input_at([0.01, 0.01, 0.01, 0.0, 0.0, 0.0], Kinematics::Small);
        let law = tension_only();
        let tangent = law.evaluate(&input, &mut []).unwrap().tangent;
        let slope = law.slope_of(0.01);
        assert_close(&tangent[0], &[slope, 0.0, 0.0, 0.0, 0.0, 0.0], 1e-9);
        assert_close(&tangent[3], &[0.0, 0.0, 0.0, slope / 2.0, 0.0, 0.0], 1e-9);
    }

    #[test]
    fn constants_that_do_not_fit_the_law_are_errors() {
        assert_eq!(
            OneSided::tension_only(&[1000.0]).err().as_deref(),
            Some("TENSION_ONLY needs the two constants E and a limit stress")
        );
        assert_eq!(
            OneSided::compression_only(&[1000.0, 0.0]).err().as_deref(),
            Some("COMPRESSION_ONLY: the limit stress is too small")
        );
        assert_eq!(
            OneSided::tension_only(&[0.0, 1.0]).err().as_deref(),
            Some("TENSION_ONLY: the Young's modulus is too small")
        );
    }
}
