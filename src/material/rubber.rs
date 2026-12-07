//! The rubber and foam laws (ccx rubber.f): `*HYPERELASTIC` with NEO HOOKE and with OGDEN,
//! N=1, and `*HYPERFOAM` with N=2. The strain is always taken as a Green-Lagrange strain,
//! `C = I + 2 E`; the stress is `2 dU/dC` and the tangent `4 d2U/dC2`. The laws have no state
//! and no directions.
//!
//! Derivatives with respect to `C` are kept per Voigt component (xx, yy, zz, xy, xz, yz), as
//! ccx keeps them for `k <= l` only.

use std::f64::consts::PI;

use super::{LawFailure, LawInput, MaterialLaw, MaterialResponse, PAIRS};
use crate::model::{Hyperelastic, Hyperfoam};

/// A first derivative with respect to `C`.
type First = [f64; 6];
/// A second derivative with respect to `C`.
type Second = [[f64; 6]; 6];

impl MaterialLaw for Hyperelastic {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let invariants = Invariants::of(&input.strain);
        let volume = Scalar::volume_ratio(&invariants);
        let (deviatoric, d1) = match *self {
            Hyperelastic::NeoHooke { c10, d1 } => {
                (Scalar::first_reduced_invariant(&invariants).times(c10), d1)
            }
            Hyperelastic::Ogden { mu, alpha, d1 } => {
                let stretches = stretches(&invariants).map(|l| l.reduced(&invariants));
                (power_sum(&stretches, alpha).times(2.0 * mu / alpha), d1)
            }
        };
        // (J - 1)^2 / D1
        let j = volume.value - 1.0;
        let energy = Scalar {
            value: 0.0,
            first: first(|k| deviatoric.first[k] + 2.0 * j * volume.first[k] / d1),
            second: second(|k, m| {
                deviatoric.second[k][m]
                    + 2.0 * (volume.first[k] * volume.first[m] + j * volume.second[k][m]) / d1
            }),
        };
        Ok(energy.response())
    }
}

impl MaterialLaw for Hyperfoam {
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        _state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let invariants = Invariants::of(&input.strain);
        let volume = Scalar::volume_ratio(&invariants);
        let stretches = stretches(&invariants);
        let mut energy = Scalar::default();
        for term in &self.terms {
            let beta = term.nu / (1.0 - 2.0 * term.nu);
            let exponent = -term.alpha * beta;
            // The derivatives of J^(-alpha beta) / (alpha beta), so that beta may be zero.
            let dj = -volume.value.powf(exponent - 1.0);
            let d2j = (1.0 - exponent) * volume.value.powf(exponent - 2.0);
            let sum = power_sum(&stretches, term.alpha);
            let factor = 2.0 * term.mu / term.alpha;
            for k in 0..6 {
                energy.first[k] += factor * (sum.first[k] + dj * volume.first[k]);
                for m in 0..6 {
                    energy.second[k][m] += factor
                        * (sum.second[k][m]
                            + d2j * volume.first[k] * volume.first[m]
                            + dj * volume.second[k][m]);
                }
            }
        }
        Ok(energy.response())
    }
}

fn first(component: impl Fn(usize) -> f64) -> First {
    std::array::from_fn(component)
}

fn second(component: impl Fn(usize, usize) -> f64) -> Second {
    std::array::from_fn(|k| std::array::from_fn(|m| component(k, m)))
}

/// A scalar function of `C` with its derivatives.
#[derive(Debug, Clone, Copy, Default)]
struct Scalar {
    value: f64,
    first: First,
    second: Second,
}

impl Scalar {
    /// `J = sqrt(I3)` (ccx `v3b`).
    fn volume_ratio(invariants: &Invariants) -> Self {
        let Scalar {
            value: v3,
            first: d3,
            second: d2_3,
        } = invariants.third;
        let j = v3.sqrt();
        Scalar {
            value: j,
            first: first(|k| d3[k] / (2.0 * j)),
            second: second(|k, m| -d3[k] * d3[m] / (4.0 * v3.powf(1.5)) + d2_3[k][m] / (2.0 * j)),
        }
    }

    /// `I1 I3^(-1/3)` (ccx `v1b`).
    fn first_reduced_invariant(invariants: &Invariants) -> Self {
        let v1 = invariants.first.value;
        let d1 = &invariants.first.first;
        let Scalar {
            value: v3,
            first: d3,
            second: d2_3,
        } = invariants.third;
        let v33 = v3.powf(-1.0 / 3.0);
        Scalar {
            value: v1 * v33,
            first: first(|k| -v33.powi(4) * v1 * d3[k] / 3.0 + v33 * d1[k]),
            second: second(|k, m| {
                4.0 / 9.0 * v33.powi(7) * v1 * d3[k] * d3[m]
                    - v33.powi(4) / 3.0 * (d1[m] * d3[k] + d1[k] * d3[m])
                    - v33.powi(4) / 3.0 * v1 * d2_3[k][m]
            }),
        }
    }

    /// A principal stretch times `I3^(-1/6)` (ccx `alb`).
    fn reduced(&self, invariants: &Invariants) -> Self {
        let Scalar {
            value: v3,
            first: d3,
            second: d2_3,
        } = invariants.third;
        let v36 = v3.powf(-1.0 / 6.0);
        let (al, dl) = (self.value, &self.first);
        Scalar {
            value: al * v36,
            first: first(|k| -v36.powi(7) * al * d3[k] / 6.0 + v36 * dl[k]),
            second: second(|k, m| {
                7.0 * v36.powi(13) * al * d3[k] * d3[m] / 36.0
                    - v36.powi(7) / 6.0 * (dl[m] * d3[k] + al * d2_3[k][m] + dl[k] * d3[m])
                    + v36 * self.second[k][m]
            }),
        }
    }

    fn times(&self, factor: f64) -> Self {
        Scalar {
            value: factor * self.value,
            first: first(|k| factor * self.first[k]),
            second: second(|k, m| factor * self.second[k][m]),
        }
    }

    /// Of a strain energy: the stress `2 dU/dC` and the tangent `4 d2U/dC2`. ccx computes
    /// the upper triangle of the tangent.
    fn response(&self) -> MaterialResponse {
        MaterialResponse {
            stress: first(|k| 2.0 * self.first[k]),
            tangent: second(|k, m| 4.0 * self.second[k.min(m)][k.max(m)]),
        }
    }
}

/// The derivatives of `(l1^a + l2^a + l3^a) / a` for the stretches `l`; the value is not
/// needed.
fn power_sum(stretches: &[Scalar; 3], a: f64) -> Scalar {
    let mut sum = Scalar::default();
    for stretch in stretches {
        let slope = stretch.value.powf(a - 1.0);
        let curvature = (a - 1.0) * stretch.value.powf(a - 2.0);
        for k in 0..6 {
            sum.first[k] += slope * stretch.first[k];
            for m in 0..6 {
                sum.second[k][m] +=
                    curvature * stretch.first[k] * stretch.first[m] + slope * stretch.second[k][m];
            }
        }
    }
    sum
}

/// The invariants of `C = I + 2 E` (ccx `v1`, `v2`, `v3`) with their derivatives.
struct Invariants {
    first: Scalar,
    second: Scalar,
    third: Scalar,
}

impl Invariants {
    /// `strain` has engineering shear, so its shear components are those of `C`.
    fn of(strain: &[f64; 6]) -> Self {
        let mut c = [[0.0; 3]; 3];
        for (&value, &(k, l)) in strain.iter().zip(&PAIRS) {
            c[k][l] = if k == l { 2.0 * value + 1.0 } else { value };
            c[l][k] = c[k][l];
        }
        let v1 = c[0][0] + c[1][1] + c[2][2];
        let v2 = c[1][1] * c[2][2] + c[0][0] * c[2][2] + c[0][0] * c[1][1]
            - (c[1][2] * c[1][2] + c[0][2] * c[0][2] + c[0][1] * c[0][1]);
        let v3 = c[0][0] * (c[1][1] * c[2][2] - c[1][2] * c[1][2])
            - c[0][1] * (c[0][1] * c[2][2] - c[0][2] * c[1][2])
            + c[0][2] * (c[0][1] * c[1][2] - c[0][2] * c[1][1]);
        let mut inverse = [[0.0; 3]; 3];
        inverse[0][0] = (c[1][1] * c[2][2] - c[1][2] * c[1][2]) / v3;
        inverse[1][1] = (c[0][0] * c[2][2] - c[0][2] * c[0][2]) / v3;
        inverse[2][2] = (c[0][0] * c[1][1] - c[0][1] * c[0][1]) / v3;
        inverse[0][1] = (c[0][2] * c[1][2] - c[0][1] * c[2][2]) / v3;
        inverse[0][2] = (c[0][1] * c[1][2] - c[1][1] * c[0][2]) / v3;
        inverse[1][2] = (c[0][1] * c[0][2] - c[0][0] * c[1][2]) / v3;
        inverse[1][0] = inverse[0][1];
        inverse[2][0] = inverse[0][2];
        inverse[2][1] = inverse[1][2];
        let delta = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
        let pairs = |k: usize, m: usize| (PAIRS[k], PAIRS[m]);
        Invariants {
            first: Scalar {
                value: v1,
                first: first(|k| delta(PAIRS[k].0, PAIRS[k].1)),
                second: [[0.0; 6]; 6],
            },
            second: Scalar {
                value: v2,
                first: first(|k| {
                    let (i, j) = PAIRS[k];
                    v1 * delta(i, j) - c[i][j]
                }),
                second: second(|k, m| {
                    let ((k, l), (m, n)) = pairs(k, m);
                    delta(k, l) * delta(m, n)
                        - (delta(k, m) * delta(l, n) + delta(k, n) * delta(l, m)) / 2.0
                }),
            },
            third: Scalar {
                value: v3,
                first: first(|k| v3 * inverse[PAIRS[k].0][PAIRS[k].1]),
                second: second(|k, m| {
                    let ((k, l), (m, n)) = pairs(k, m);
                    v3 * (inverse[m][n] * inverse[k][l]
                        - (inverse[k][m] * inverse[n][l] + inverse[k][n] * inverse[m][l]) / 2.0)
                }),
            },
        }
    }
}

/// The principal stretches with their derivatives (ccx rubber.f after Simo and Hughes): the
/// roots of the characteristic polynomial of `C` in closed form, with a set of formulas each
/// for three different, two equal and three equal stretches.
fn stretches(invariants: &Invariants) -> [Scalar; 3] {
    let Invariants {
        first: Scalar {
            value: v1,
            first: d1,
            ..
        },
        second:
            Scalar {
                value: v2,
                first: d2,
                second: d2_2,
            },
        third:
            Scalar {
                value: v3,
                first: d3,
                second: d2_3,
            },
    } = invariants;
    let (v1, v2, v3) = (*v1, *v2, *v3);
    let bb = v2 - v1 * v1 / 3.0;
    let cc = -2.0 * v1.powi(3) / 27.0 + v1 * v2 / 3.0 - v3;
    if bb.abs() <= 1e-10 {
        // rubber.f takes `-cc**(1/3)`: the cube root of a positive `cc`, negated.
        let root = if cc.abs() > 1e-10 {
            -cc.powf(1.0 / 3.0)
        } else {
            0.0
        };
        let al = (root + v1 / 3.0).sqrt();
        let dl = first(|k| d1[k] / (6.0 * al));
        let equal = Scalar {
            value: al,
            first: dl,
            second: second(|k, m| -dl[k] * dl[m] / al),
        };
        return [equal; 3];
    }
    let cm = 2.0 * (-bb / 3.0).sqrt();
    let cn = (3.0 * cc / (cm * bb)).clamp(-1.0, 1.0);
    let tt = (1.0 - cn * cn).sqrt().atan2(cn) / 3.0;
    let cosines: [f64; 3] = std::array::from_fn(|i| (tt + i as f64 * 2.0 * PI / 3.0).cos());
    let two_equal = [(0, 1), (0, 2), (1, 2)]
        .iter()
        .any(|&(i, j)| (cosines[i] - cosines[j]).abs() < 1e-5);
    cosines.map(|cosine| {
        let al = (cm * cosine + v1 / 3.0).sqrt();
        if two_equal {
            let spread = v1 * v1 - 3.0 * v2;
            let slope = first(|k| 2.0 * v1 * d1[k] - 3.0 * d2[k]);
            let dl =
                first(|k| (cosine * slope[k] / (3.0 * spread.sqrt()) + d1[k] / 3.0) / (2.0 * al));
            return Scalar {
                value: al,
                first: dl,
                second: second(|k, m| {
                    cosine
                        * (-slope[k] * slope[m] / (6.0 * spread.powf(1.5))
                            + (2.0 * d1[k] * d1[m] - 3.0 * d2_2[k][m]) / (3.0 * spread.sqrt()))
                        / (2.0 * al)
                        - dl[k] * dl[m] / al
                }),
            };
        }
        let all = 6.0 * al.powi(5) - 4.0 * v1 * al.powi(3) + 2.0 * al * v2;
        let dl = first(|k| (al.powi(4) * d1[k] - al * al * d2[k] + d3[k]) / all);
        Scalar {
            value: al,
            first: dl,
            second: second(|k, m| {
                (-30.0 * al.powi(4) * dl[k] * dl[m]
                    + 4.0 * al.powi(3) * (d1[k] * dl[m] + d1[m] * dl[k])
                    + 12.0 * v1 * al * al * dl[k] * dl[m]
                    - d2_2[k][m] * al * al
                    - 2.0 * al * d2[k] * dl[m]
                    - 2.0 * v2 * dl[k] * dl[m]
                    - 2.0 * al * d2[m] * dl[k]
                    + d2_3[k][m])
                    / all
            }),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::Kinematics;
    use crate::material::tangent_check::{assert_tangent_is_the_stress_derivative, input_at};
    use crate::model::HyperfoamTerm;

    /// The constants of the suite decks beamnh, beamog (with the compressibility ccx
    /// substitutes for its zero) and beamhf.
    const NEO_HOOKE: Hyperelastic = Hyperelastic::NeoHooke {
        c10: 1.92505,
        d1: 0.026,
    };
    const OGDEN: Hyperelastic = Hyperelastic::Ogden {
        mu: 3.488,
        alpha: 2.163,
        d1: 0.1 / 3.488,
    };
    const FOAM: Hyperfoam = Hyperfoam {
        terms: [
            HyperfoamTerm {
                mu: 0.164861,
                alpha: 8.88413,
                nu: 0.0,
            },
            HyperfoamTerm {
                mu: 2.302e-5,
                alpha: -4.81798,
                nu: 0.0,
            },
        ],
    };

    /// Strains with three different, with two equal and with three equal principal
    /// stretches: ccx has a set of formulas for each.
    const DIFFERENT: [f64; 6] = [0.3, -0.1, 0.12, 0.15, -0.2, 0.1];
    const TWO_EQUAL: [f64; 6] = [0.3, -0.1, -0.1, 0.0, 0.0, 0.0];
    const EQUAL: [f64; 6] = [0.2, 0.2, 0.2, 0.0, 0.0, 0.0];
    const ALL: [[f64; 6]; 4] = [DIFFERENT, TWO_EQUAL, EQUAL, [0.0; 6]];

    fn response(law: &dyn MaterialLaw, strain: [f64; 6]) -> MaterialResponse {
        law.evaluate(&input_at(strain, Kinematics::Large), &mut [])
            .unwrap()
    }

    fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
        for (a, e) in actual.iter().zip(expected) {
            assert!((a - e).abs() <= tolerance, "{actual:?} is not {expected:?}");
        }
    }

    /// The squared principal stretches of the strain `[e1, e2, e3, 0, 0, 0]`.
    fn squared_stretches(strain: [f64; 6]) -> [f64; 3] {
        std::array::from_fn(|i| 1.0 + 2.0 * strain[i])
    }

    #[test]
    fn neo_hooke_gives_the_closed_form_stress_of_a_stretch_along_the_axes() {
        // S = 2 C10 J^(-2/3) (I - I1/3 C^-1) + 2/D1 (J - 1) J C^-1
        let strain = [0.3, -0.1, 0.12, 0.0, 0.0, 0.0];
        let c = squared_stretches(strain);
        let j = (c[0] * c[1] * c[2]).sqrt();
        let i1 = c[0] + c[1] + c[2];
        let expected: Vec<f64> = c
            .iter()
            .map(|c| {
                2.0 * 1.92505 * j.powf(-2.0 / 3.0) * (1.0 - i1 / (3.0 * c))
                    + 2.0 / 0.026 * (j - 1.0) * j / c
            })
            .chain([0.0; 3])
            .collect();
        assert_close(&response(&NEO_HOOKE, strain).stress, &expected, 1e-12);
    }

    #[test]
    fn the_undeformed_neo_hooke_point_is_stress_free_with_the_isotropic_tangent() {
        // Shear modulus 2 C10, bulk modulus 2 / D1.
        let (mu, bulk) = (2.0 * 1.92505, 2.0 / 0.026);
        let response = response(&NEO_HOOKE, [0.0; 6]);
        assert_close(&response.stress, &[0.0; 6], 1e-13);
        let t = response.tangent;
        assert_close(
            &[t[0][0], t[0][1], t[3][3], t[0][3]],
            &[bulk + 4.0 / 3.0 * mu, bulk - 2.0 / 3.0 * mu, mu, 0.0],
            1e-11,
        );
    }

    #[test]
    fn ogden_with_exponent_two_is_neo_hooke() {
        let ogden = Hyperelastic::Ogden {
            mu: 2.0 * 1.92505,
            alpha: 2.0,
            d1: 0.026,
        };
        for strain in ALL {
            let (ogden, neo_hooke) = (response(&ogden, strain), response(&NEO_HOOKE, strain));
            assert_close(&ogden.stress, &neo_hooke.stress, 1e-10);
            for (ogden, neo_hooke) in ogden.tangent.iter().zip(&neo_hooke.tangent) {
                assert_close(ogden, neo_hooke, 1e-6);
            }
        }
    }

    #[test]
    fn hyperfoam_gives_the_closed_form_stress_of_a_stretch_along_the_axes() {
        // S_i = sum 2 mu / alpha (l_i^alpha - J^(-alpha beta)) / l_i^2, beta = 0.3 / 0.4
        let foam = Hyperfoam {
            terms: FOAM.terms.map(|term| HyperfoamTerm { nu: 0.3, ..term }),
        };
        let strain = [0.3, -0.1, 0.12, 0.0, 0.0, 0.0];
        let c = squared_stretches(strain);
        let j = (c[0] * c[1] * c[2]).sqrt();
        let expected: Vec<f64> = c
            .iter()
            .map(|c| {
                let term = |t: &HyperfoamTerm| {
                    2.0 * t.mu / t.alpha * (c.powf(t.alpha / 2.0) - j.powf(-t.alpha * 0.75)) / c
                };
                foam.terms.iter().map(term).sum()
            })
            .chain([0.0; 3])
            .collect();
        assert_close(&response(&foam, strain).stress, &expected, 1e-13);
    }

    #[test]
    fn the_tangent_is_the_derivative_of_the_stress() {
        let laws: [&dyn MaterialLaw; 3] = [&NEO_HOOKE, &OGDEN, &FOAM];
        for law in laws {
            for strain in ALL {
                let input = input_at(strain, Kinematics::Large);
                assert_tangent_is_the_stress_derivative(law, &input, 1e-6);
            }
        }
    }

    #[test]
    fn the_strain_is_taken_as_green_lagrange_strain_under_both_kinematics() {
        let laws: [&dyn MaterialLaw; 3] = [&NEO_HOOKE, &OGDEN, &FOAM];
        for law in laws {
            let small = law
                .evaluate(&input_at(DIFFERENT, Kinematics::Small), &mut [])
                .unwrap();
            assert_eq!(small.stress, response(law, DIFFERENT).stress);
        }
    }
}
