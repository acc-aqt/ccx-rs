//! `*PLASTIC` and Norton `*CREEP` on `*ELASTIC, TYPE=ORTHO` (ccx material kind -54, ccx
//! ortho_plas.f; Dhondt, The Finite Element Method for Three-Dimensional Thermomechanical
//! Applications, section 5.5): orthotropic elasticity with von Mises plasticity, isotropic and
//! kinematic hardening, and the Norton law in a `*VISCO` step, where the equivalent creep
//! strain rate is `A q^n t^m` with `q` the von Mises stress above the yield stress.
//!
//! The routine is a small-strain one. Under NLGEOM ccx gives it the logarithmic strain
//! (umat_abaqusnl_total.f, here [`logarithmic_total`]); with an `*ORIENTATION` that is not
//! built and stops the run.
//!
//! The 20 state variables are ccx's: the equivalent plastic strain, the plastic strain (6),
//! the isotropic hardening variable, the kinematic hardening variable (6) and the back stress
//! (6), tensors in the order xx, yy, zz, xy, xz, yz with tensor shear. The back stress is
//! stored with ccx's sign: it is what the routine adds to the stress deviator, so it moves
//! against the plastic flow and the yield surface with it.
//!
//! The routine gives the creep criterion of `*VISCO` (CETOL) nothing and never asks for a
//! smaller increment; a singular local system stops the run.

use super::plastic::Hardening;
use super::{
    Axes, ElasticityMatrix, Kinematics, LawFailure, LawInput, MaterialLaw, MaterialResponse,
    Response, logarithmic_total, lu, orthotropic, rotate_to_global, tensor_shear,
};
use crate::model::{self, Norton};

const STATE_VARIABLES: usize = 20;
const PLASTIC_STRAIN: usize = 1;
const ISOTROPIC_VARIABLE: usize = 7;
const KINEMATIC_VARIABLE: usize = 8;
const BACK_STRESS: usize = 14;

const TWO_THIRDS: f64 = 2.0 / 3.0;

/// The most passes of the local iteration; ccx then takes what it has.
const PASSES: usize = 99;

/// A symmetric tensor: xx, yy, zz, xy, xz, yz with tensor shear.
type Tensor = [f64; 6];

/// A fourth-order tensor with the symmetries of an elasticity tensor, as the 6x6 matrix of
/// its components (`m[3][3]` is the component 1212).
type Fourth = [[f64; 6]; 6];

pub struct OrthotropicPlastic {
    /// The elasticity tensor in global axes.
    elastic: ElasticityMatrix,
    hardening: Hardening,
    creep: Option<Norton>,
}

impl OrthotropicPlastic {
    /// The law of `plastic` with its material axes along `orientation` (global axes if `None`).
    pub fn of(plastic: &model::OrthotropicPlastic, orientation: Option<&Axes>) -> Self {
        let local = orthotropic(&plastic.elastic);
        OrthotropicPlastic {
            elastic: match orientation {
                Some(axes) => rotate_to_global(&local, axes),
                None => local,
            },
            hardening: Hardening {
                isotropic: plastic.isotropic.clone(),
                kinematic: plastic.kinematic.clone(),
            },
            creep: plastic.creep,
        }
    }

    /// The yield stress and the slopes of the isotropic and the kinematic curve at the
    /// isotropic hardening variable `al1`.
    fn curves(&self, al1: f64) -> (f64, f64, f64) {
        let (fiso, dfiso) = self.hardening.isotropic(al1, 1.0);
        let (_, dfkin) = self.hardening.kinematic(al1, 1.0);
        (fiso, dfiso.unwrap_or(0.0), dfkin.unwrap_or(0.0))
    }

    /// ccx ortho_plas.f.
    fn small_strain(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let c0 = TWO_THIRDS.sqrt();
        let c = &self.elastic;
        let strain = tensor_shear(&input.strain);
        let eeq = state[0];
        let start = Internal::read(state);

        // ca and n of the Norton law over the increment.
        let creep = self.creep.filter(|_| input.creep).map(|norton| {
            let rate = norton.a * input.time.total.powf(norton.m) * input.time.increment;
            (c0 / rate, norton.n)
        });

        let (mut fiso, mut dfiso, mut dfkin) = self.curves(start.isotropic);
        let nothing_flows =
            creep.is_none() && fiso.abs() < 1e-10 && dfiso.abs() < 1e-10 && dfkin.abs() < 1e-10;

        let elastic_strain = |internal: &Internal| -> Tensor {
            std::array::from_fn(|i| strain[i] - internal.plastic_strain[i])
        };
        let mut stress = contract(c, &elastic_strain(&start));
        let (mut shifted, mut radius) = stress_radius(&stress, &start.back_stress);

        if radius - c0 * fiso <= 0.0 || input.response == Response::Elastic || nothing_flows {
            return Ok(MaterialResponse {
                stress,
                tangent: *c,
            });
        }

        let compliance = inverse(c)?;
        let mut now = start;
        let mut dg: f64 = 0.0;
        let mut ddg: f64 = 0.0;
        let mut linearisation = None;
        for pass in 1.. {
            if pass > 1 {
                (fiso, dfiso, dfkin) = self.curves(now.isotropic);
                let h2 = 2.0 * dfkin / 3.0;
                now.back_stress = std::array::from_fn(|i| {
                    start.back_stress[i] - h2 * (now.kinematic[i] - start.kinematic[i])
                });
                stress = contract(c, &elastic_strain(&now));
                (shifted, radius) = stress_radius(&stress, &now.back_stress);
            }
            let h1 = dfiso;
            let h2 = 2.0 * dfkin / 3.0;

            let yield_function = match creep {
                Some((ca, cn)) => radius + c0 * (-fiso - (ca * dg).powf(1.0 / cn)),
                None => radius - c0 * fiso,
            };
            let n = shifted.map(|value| value / radius);

            let mut residual = Residual {
                strain: std::array::from_fn(|i| {
                    start.plastic_strain[i] - now.plastic_strain[i] + dg * n[i]
                }),
                isotropic: start.isotropic - now.isotropic + dg * c0,
                kinematic: std::array::from_fn(|i| {
                    start.kinematic[i] - now.kinematic[i] + dg * n[i]
                }),
            };

            if pass > 1 {
                if (yield_function.abs() <= 1e-5 || ddg.abs() < 1e-3 * dg.abs())
                    && residual.norm() <= 1e-10
                {
                    break;
                }
                if pass == PASSES {
                    break;
                }
            }

            let creep_gradient = creep.map_or(0.0, |(ca, cn)| {
                // A finite gradient at the start: ccx takes 1e-10 for a consistency
                // parameter of zero.
                let dg = if dg > 0.0 { dg } else { 1e-10 };
                c0 * ca / cn * (dg * ca).powf(1.0 / cn - 1.0)
            });
            let pass_linearisation =
                Linearisation::of(&compliance, n, dg / radius, h1, h2, creep_gradient)?;
            let Linearisation { pn, qsn, gm1, .. } = &pass_linearisation;
            ddg = gm1
                * (yield_function
                    - (dot(pn, &residual.strain)
                        + c0 * h1 * residual.isotropic
                        + dot(qsn, &residual.kinematic)));

            for i in 0..6 {
                residual.strain[i] += ddg * n[i];
                residual.kinematic[i] += ddg * n[i];
            }
            residual.isotropic += ddg * c0;
            pass_linearisation.correct(&mut now, &compliance, &residual, n);

            dg = if dg + ddg >= 0.0 { dg + ddg } else { dg / 2.0 };
            linearisation = Some(pass_linearisation);
        }

        // The tangent, from the linearisation of the last pass that ran to its end.
        let tangent = linearisation
            .expect("the iteration stops after its first pass at the earliest")
            .tangent();

        state[0] = eeq + c0 * dg;
        now.write(state);
        Ok(MaterialResponse { stress, tangent })
    }
}

/// The internal variables of a point (ccx `ep`, `al1`, `al2`, `q2`), the state after the
/// equivalent plastic strain.
#[derive(Clone, Copy)]
struct Internal {
    plastic_strain: Tensor,
    /// The isotropic hardening variable.
    isotropic: f64,
    /// The kinematic hardening variable.
    kinematic: Tensor,
    back_stress: Tensor,
}

impl Internal {
    fn read(state: &[f64]) -> Self {
        Internal {
            plastic_strain: std::array::from_fn(|i| state[PLASTIC_STRAIN + i]),
            isotropic: state[ISOTROPIC_VARIABLE],
            kinematic: std::array::from_fn(|i| state[KINEMATIC_VARIABLE + i]),
            back_stress: std::array::from_fn(|i| state[BACK_STRESS + i]),
        }
    }

    fn write(&self, state: &mut [f64]) {
        state[PLASTIC_STRAIN..PLASTIC_STRAIN + 6].copy_from_slice(&self.plastic_strain);
        state[ISOTROPIC_VARIABLE] = self.isotropic;
        state[KINEMATIC_VARIABLE..KINEMATIC_VARIABLE + 6].copy_from_slice(&self.kinematic);
        state[BACK_STRESS..BACK_STRESS + 6].copy_from_slice(&self.back_stress);
    }
}

/// The residuals of the evolution equations of the internal variables.
struct Residual {
    strain: Tensor,
    isotropic: f64,
    kinematic: Tensor,
}

impl Residual {
    fn norm(&self) -> f64 {
        self.strain
            .iter()
            .chain(&self.kinematic)
            .fold(self.isotropic * self.isotropic, |sum, r| sum + r * r)
            .sqrt()
    }
}

/// The local equations of a pass, linearised at its flow direction `n`: what the pass solves
/// its corrections with and what it leaves for the tangent.
struct Linearisation {
    factors: Factors,
    /// `dg / radius`.
    b: f64,
    h2: f64,
    x: Fourth,
    au1: Fourth,
    pn: Tensor,
    qsn: Tensor,
    gm1: f64,
}

impl Linearisation {
    fn of(
        compliance: &Fourth,
        n: Tensor,
        b: f64,
        h1: f64,
        h2: f64,
        creep_gradient: f64,
    ) -> Result<Self, LawFailure> {
        let x: Fourth =
            std::array::from_fn(|i| std::array::from_fn(|j| b * (DEVIATORIC[i][j] - n[i] * n[j])));
        let au1: Fourth =
            std::array::from_fn(|i| std::array::from_fn(|j| h2 * x[i][j] + UNIT[i][j]));

        // The left side, equation 5.336: ccx fills its upper triangle and mirrors it.
        let upper = |i: usize, j: usize| {
            (0..6)
                .map(|k| WEIGHT[k] * au1[i][k] * compliance[k][j])
                .sum::<f64>()
                + x[i][j]
        };
        let gl: Fourth =
            std::array::from_fn(|i| std::array::from_fn(|j| WEIGHT[j] * upper(i.min(j), i.max(j))));
        let factors = Factors::of(gl)?;
        let pn = factors.solve(n);

        let c3 = -h2 / (1.0 + b * h2);
        let x_pn = contract(&x, &pn);
        let qsn: Tensor = std::array::from_fn(|i| c3 * x_pn[i] + n[i] * h2);
        let gm1 = 1.0 / (dot(&pn, &n) + TWO_THIRDS * h1 + dot(&qsn, &n) + creep_gradient);
        Ok(Linearisation {
            factors,
            b,
            h2,
            x,
            au1,
            pn,
            qsn,
            gm1,
        })
    }

    /// Adds the corrections of the pass to the internal variables, from the residuals after
    /// the change of the consistency parameter.
    fn correct(
        &self,
        internal: &mut Internal,
        compliance: &Fourth,
        residual: &Residual,
        n: Tensor,
    ) {
        let Linearisation { b, h2, x, .. } = self;
        // Equation 5.349.
        let au1_r = contract(&self.au1, &residual.strain);
        let x_r = contract(x, &residual.kinematic);
        let gr = self
            .factors
            .solve(std::array::from_fn(|i| au1_r[i] - h2 * x_r[i]));
        let strain_change = contract(compliance, &gr);
        for i in 0..6 {
            internal.plastic_strain[i] += strain_change[i];
        }
        internal.isotropic += residual.isotropic;

        // Equation 5.354.
        let c4 = 1.0 / (1.0 + b * h2);
        let c6 = c4 * b * h2;
        let c5 = c6 / 3.0;
        let au2: Fourth = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                c4 * UNIT[i][j] + if i < 3 && j < 3 { c5 } else { 0.0 } + c6 * n[i] * n[j]
            })
        });
        let au2_r = contract(&au2, &residual.kinematic);
        let x_gr = contract(x, &gr);
        for i in 0..6 {
            internal.kinematic[i] += au2_r[i] - c4 * x_gr[i];
        }
    }

    /// The tangent: ccx stores the upper triangle.
    fn tangent(&self) -> ElasticityMatrix {
        let columns: [Tensor; 6] =
            std::array::from_fn(|j| self.factors.solve(std::array::from_fn(|i| self.au1[i][j])));
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let (row, column) = (i.min(j), i.max(j));
                columns[column][row] - self.gm1 * self.pn[row] * self.pn[column]
            })
        })
    }
}
impl MaterialLaw for OrthotropicPlastic {
    fn state_variables(&self) -> usize {
        STATE_VARIABLES
    }

    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        match input.kinematics {
            Kinematics::Small => self.small_strain(input, state),
            Kinematics::Large if input.orientation.is_some() => Err(LawFailure::Stop(
                "plasticity or creep on *ELASTIC, TYPE=ORTHO with an *ORIENTATION is not \
                 supported under NLGEOM"
                    .to_string(),
            )),
            Kinematics::Large => logarithmic_total::evaluate(self, input, state),
        }
    }
}

/// The weight of a component in a contraction over a pair of indices: the shear components
/// stand for two.
const WEIGHT: [f64; 6] = [1.0, 1.0, 1.0, 2.0, 2.0, 2.0];

/// The fourth-order unit tensor on symmetric tensors.
const UNIT: Fourth = [
    [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.5, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.5, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.5],
];

/// The fourth-order tensor that takes the deviator.
const DEVIATORIC: Fourth = [
    [TWO_THIRDS, -1.0 / 3.0, -1.0 / 3.0, 0.0, 0.0, 0.0],
    [-1.0 / 3.0, TWO_THIRDS, -1.0 / 3.0, 0.0, 0.0, 0.0],
    [-1.0 / 3.0, -1.0 / 3.0, TWO_THIRDS, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.5, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.5, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.5],
];

/// `a : b`.
fn dot(a: &Tensor, b: &Tensor) -> f64 {
    (0..6).map(|i| WEIGHT[i] * a[i] * b[i]).sum()
}

/// `m : v`.
fn contract(m: &Fourth, v: &Tensor) -> Tensor {
    m.map(|row| dot(&row, v))
}

/// The deviator of `stress` plus the back stress `q2`, and its norm.
fn stress_radius(stress: &Tensor, q2: &Tensor) -> (Tensor, f64) {
    let mean = (stress[0] + stress[1] + stress[2]) / 3.0;
    let sg: Tensor = std::array::from_fn(|i| stress[i] - if i < 3 { mean } else { 0.0 } + q2[i]);
    (sg, dot(&sg, &sg).sqrt())
}

/// The inverse of the elasticity tensor `c`: `c : inverse = unit`.
fn inverse(c: &Fourth) -> Result<Fourth, LawFailure> {
    let factors = Factors::of(c.map(|row| std::array::from_fn(|j| WEIGHT[j] * row[j])))?;
    let columns: [Tensor; 6] = std::array::from_fn(|j| factors.solve(UNIT[j]));
    Ok(std::array::from_fn(|i| {
        std::array::from_fn(|j| columns[i.max(j)][i.min(j)])
    }))
}

/// The LU factors of a 6x6 matrix.
struct Factors(lu::Factors);

impl Factors {
    fn of(matrix: [[f64; 6]; 6]) -> Result<Self, LawFailure> {
        lu::Factors::of(matrix.map(|row| row.to_vec()).to_vec())
            .map(Factors)
            .ok_or_else(|| {
                LawFailure::Stop(
                    "the local equations of the orthotropic plasticity law are singular"
                        .to_string(),
                )
            })
    }

    fn solve(&self, rhs: [f64; 6]) -> [f64; 6] {
        let solution = self.0.solve(&rhs);
        std::array::from_fn(|i| solution[i])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::plastic::Plastic;
    use crate::material::tangent_check::{
        assert_is_the_derivative, assert_tangent_is_the_stress_derivative, input_at,
        stress_derivative,
    };
    use crate::material::{Committed, Time, rectangular_axes};
    use crate::model::{HardeningPoint, IsotropicElastic};

    const VIRGIN: [f64; 20] = [0.0; 20];
    const YOUNGS_MODULUS: f64 = 210_000.0;
    const POISSONS_RATIO: f64 = 0.3;
    const SHEAR_MODULUS: f64 = YOUNGS_MODULUS / (2.0 * (1.0 + POISSONS_RATIO));
    const YIELD_STRESS: f64 = 800.0;
    /// The slope of [`hardening`].
    const HARDENING: f64 = 8_000.0;
    const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

    /// The orthotropic constants of the isotropic material, with which the law must give what
    /// the law on isotropic elasticity gives.
    fn isotropic_constants() -> [f64; 9] {
        let lambda = YOUNGS_MODULUS * POISSONS_RATIO
            / ((1.0 + POISSONS_RATIO) * (1.0 - 2.0 * POISSONS_RATIO));
        let mu = SHEAR_MODULUS;
        let diagonal = lambda + 2.0 * mu;
        [
            diagonal, lambda, diagonal, lambda, lambda, diagonal, mu, mu, mu,
        ]
    }

    /// The constants of the decks anipla and beamcr3.
    const ORTHOTROPIC: [f64; 9] = [
        500_000.0, 157_200.0, 500_000.0, 157_200.0, 157_200.0, 500_000.0, 126_200.0, 126_200.0,
        126_200.0,
    ];

    /// A curve that hardens linearly from the yield stress by 800 over 10 % plastic strain.
    fn hardening() -> Vec<HardeningPoint> {
        [(0.0, YIELD_STRESS), (0.1, YIELD_STRESS + 0.1 * HARDENING)]
            .map(|(strain, stress)| HardeningPoint { strain, stress })
            .to_vec()
    }

    fn no_yield_stress() -> Vec<HardeningPoint> {
        [0.0, 10e10]
            .map(|strain| HardeningPoint {
                strain,
                stress: 0.0,
            })
            .to_vec()
    }

    fn law(
        elastic: [f64; 9],
        isotropic: Vec<HardeningPoint>,
        kinematic: Vec<HardeningPoint>,
        creep: Option<Norton>,
        orientation: Option<&Axes>,
    ) -> OrthotropicPlastic {
        OrthotropicPlastic::of(
            &model::OrthotropicPlastic {
                elastic,
                isotropic,
                kinematic,
                creep,
            },
            orientation,
        )
    }

    fn norton(a: f64, n: f64) -> Option<Norton> {
        Some(Norton { a, n, m: 0.0 })
    }

    /// A point of an increment of size 2 from the committed `state`, in a `*VISCO` step if
    /// `creep`.
    fn input(strain: [f64; 6], state: &[f64], creep: bool) -> LawInput<'_> {
        LawInput {
            committed: Committed {
                state,
                ..Committed::VIRGIN
            },
            time: Time {
                step: 2.0,
                total: 2.0,
                increment: 2.0,
            },
            creep,
            ..input_at(strain, Kinematics::Small)
        }
    }

    fn evaluate(
        law: &OrthotropicPlastic,
        strain: [f64; 6],
        committed: &[f64; 20],
        creep: bool,
    ) -> (MaterialResponse, [f64; 20]) {
        let mut state = *committed;
        let response = law
            .evaluate(&input(strain, committed, creep), &mut state)
            .unwrap();
        (response, state)
    }

    fn shear(gamma: f64) -> [f64; 6] {
        [0.0, 0.0, 0.0, gamma, 0.0, 0.0]
    }

    /// The same material on isotropic elasticity (ccx incplas_lin.f).
    fn on_isotropic_elasticity(isotropic: Vec<HardeningPoint>, creep: Option<Norton>) -> Plastic {
        let plastic = model::Plastic {
            elastic: IsotropicElastic {
                youngs_modulus: YOUNGS_MODULUS,
                poissons_ratio: POISSONS_RATIO,
            },
            isotropic,
            kinematic: Vec::new(),
        };
        match creep {
            Some(norton) => Plastic::with_creep(&model::Creep { plastic, norton }),
            None => Plastic::new(&plastic),
        }
    }

    const STRAIN: [f64; 6] = [0.008, -0.003, 0.001, 0.006, -0.004, 0.002];

    fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
        let scale = expected.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for (a, e) in actual.iter().zip(expected) {
            assert!(
                (a - e).abs() <= tolerance * scale,
                "{actual:?}\n{expected:?}"
            );
        }
    }

    #[test]
    fn below_yield_the_stress_is_hookes_law_and_the_state_stays_zero() {
        let law = law(ORTHOTROPIC, hardening(), Vec::new(), None, None);
        let (response, state) = evaluate(&law, [1e-4, 0.0, 0.0, 2e-4, 0.0, 0.0], &VIRGIN, false);
        assert_close(
            &response.stress,
            &[50.0, 15.72, 15.72, 25.24, 0.0, 0.0],
            1e-14,
        );
        assert_eq!(response.tangent, orthotropic(&ORTHOTROPIC));
        assert_eq!(state, VIRGIN);
    }

    #[test]
    fn past_yield_a_sheared_point_returns_to_the_hardened_yield_surface() {
        let law = law(isotropic_constants(), hardening(), Vec::new(), None, None);
        let gamma = 0.02;
        let (response, state) = evaluate(&law, shear(gamma), &VIRGIN, false);
        // The equivalent plastic strain `p` solves `sqrt(3) G gamma - 3 G p = yield + H p`.
        let trial = 3.0_f64.sqrt() * SHEAR_MODULUS * gamma;
        let peeq = (trial - YIELD_STRESS) / (3.0 * SHEAR_MODULUS + HARDENING);
        let stress = (YIELD_STRESS + HARDENING * peeq) / 3.0_f64.sqrt();
        assert!(
            (response.stress[3] / stress - 1.0).abs() < 1e-9,
            "{response:?}"
        );
        assert!((state[0] / peeq - 1.0).abs() < 1e-9, "{state:?}");
        // The isotropic hardening variable is the equivalent plastic strain; the plastic
        // strain is stored with tensor shear.
        assert!((state[ISOTROPIC_VARIABLE] / peeq - 1.0).abs() < 1e-9);
        let plastic_shear = 3.0_f64.sqrt() * peeq / 2.0;
        assert!((state[PLASTIC_STRAIN + 3] / plastic_shear - 1.0).abs() < 1e-9);
    }

    #[test]
    fn with_isotropic_constants_plasticity_is_the_one_on_isotropic_elasticity() {
        let orthotropic = law(isotropic_constants(), hardening(), Vec::new(), None, None);
        let (response, state) = evaluate(&orthotropic, STRAIN, &VIRGIN, false);
        let mut isotropic_state = [0.0; 13];
        let isotropic = on_isotropic_elasticity(hardening(), None)
            .evaluate(&input(STRAIN, &[0.0; 13], false), &mut isotropic_state)
            .unwrap();
        assert!(state[0] > 1e-3, "the point yields: {state:?}");
        assert_close(&response.stress, &isotropic.stress, 1e-9);
        assert_close(&state[..7], &isotropic_state[..7], 1e-9);
    }

    #[test]
    fn with_isotropic_constants_creep_is_the_one_on_isotropic_elasticity() {
        let creep = norton(1e-16, 5.0);
        let strain = STRAIN.map(|value| 0.2 * value);
        let orthotropic = law(
            isotropic_constants(),
            no_yield_stress(),
            Vec::new(),
            creep,
            None,
        );
        let (response, state) = evaluate(&orthotropic, strain, &VIRGIN, true);
        let mut isotropic_state = [0.0; 14];
        let isotropic = on_isotropic_elasticity(no_yield_stress(), creep)
            .evaluate(&input(strain, &[0.0; 14], true), &mut isotropic_state)
            .unwrap();
        assert!(state[0] > 1e-4, "the point creeps: {state:?}");
        assert_close(&response.stress, &isotropic.stress, 1e-6);
        assert_close(&state[..7], &isotropic_state[..7], 1e-6);
    }

    #[test]
    fn in_a_static_step_a_material_that_only_creeps_is_elastic() {
        let law = law(
            ORTHOTROPIC,
            no_yield_stress(),
            Vec::new(),
            norton(1e-10, 5.0),
            None,
        );
        let (response, state) = evaluate(&law, STRAIN, &VIRGIN, false);
        assert_eq!(response.tangent, orthotropic(&ORTHOTROPIC));
        assert_eq!(state, VIRGIN);
    }

    #[test]
    fn the_elastic_response_past_yield_has_the_elastic_tangent_and_keeps_the_state() {
        let law = law(ORTHOTROPIC, hardening(), Vec::new(), None, None);
        let (_, yielded) = evaluate(&law, STRAIN, &VIRGIN, false);
        assert!(yielded[0] > 1e-3);
        let further = STRAIN.map(|value| 1.5 * value);
        let mut state = yielded;
        let response = law
            .evaluate(
                &LawInput {
                    response: Response::Elastic,
                    ..input(further, &yielded, false)
                },
                &mut state,
            )
            .unwrap();
        assert_eq!(response.tangent, orthotropic(&ORTHOTROPIC));
        assert_eq!(state, yielded);
    }

    /// The shear stress and the state of a point sheared to each of `strains` in turn, one
    /// increment each.
    fn sheared_through(law: &OrthotropicPlastic, strains: &[f64]) -> (f64, [f64; 20]) {
        let mut state = VIRGIN;
        let mut stress = 0.0;
        for &gamma in strains {
            let (response, next) = evaluate(law, shear(gamma), &state, false);
            stress = response.stress[3];
            state = next;
        }
        (stress, state)
    }

    #[test]
    fn kinematic_hardening_does_not_depend_on_the_increments_and_gives_the_isotropic_stress() {
        let kinematic = law(isotropic_constants(), Vec::new(), hardening(), None, None);
        let isotropic = law(isotropic_constants(), hardening(), Vec::new(), None, None);
        let (expected, _) = sheared_through(&isotropic, &[0.02]);
        let (at_once, _) = sheared_through(&kinematic, &[0.02]);
        let (in_two, _) = sheared_through(&kinematic, &[0.012, 0.02]);
        assert!(
            (at_once / expected - 1.0).abs() < 1e-9,
            "{at_once} {expected}"
        );
        assert!(
            (in_two / expected - 1.0).abs() < 1e-9,
            "{in_two} {expected}"
        );
    }

    #[test]
    fn the_back_stress_is_stored_against_the_plastic_flow_and_the_point_yields_back_early() {
        let law = law(isotropic_constants(), Vec::new(), hardening(), None, None);
        let (loaded, state) = sheared_through(&law, &[0.02]);
        // ccx's back stress is what the routine adds to the stress deviator.
        let radius = YIELD_STRESS / 3.0_f64.sqrt();
        assert!(((loaded + state[BACK_STRESS + 3]) / radius - 1.0).abs() < 1e-9);
        assert!(state[BACK_STRESS + 3] < 0.0 && state[PLASTIC_STRAIN + 3] > 0.0);

        // Unloading by less than twice the radius is elastic, by more it yields.
        let elastic_range = 2.0 * radius / SHEAR_MODULUS;
        let (_, inside) = evaluate(&law, shear(0.02 - 0.99 * elastic_range), &state, false);
        assert_eq!(inside, state);
        let (reversed, outside) = evaluate(&law, shear(0.02 - 1.5 * elastic_range), &state, false);
        assert!(outside[0] > state[0]);
        let reversed = reversed.stress[3];
        assert!(reversed > loaded - 2.2 * radius && reversed < loaded - 2.0 * radius);
    }

    fn rotated() -> Axes {
        rectangular_axes([1.0, 0.4, -0.2], [0.1, 1.0, 0.3]).unwrap()
    }

    fn matrix(tensor: &[f64; 6]) -> [[f64; 3]; 3] {
        let mut full = [[0.0; 3]; 3];
        for (value, (i, j)) in tensor.iter().zip(PAIRS) {
            full[i][j] = *value;
            full[j][i] = *value;
        }
        full
    }

    /// The global components of the tensor with the components `local` in the axes `axes`.
    fn to_global(local: &[f64; 6], axes: &Axes) -> [f64; 6] {
        let local = matrix(local);
        PAIRS.map(|(i, j)| {
            (0..3)
                .flat_map(|a| (0..3).map(move |b| (a, b)))
                .map(|(a, b)| axes[i][a] * local[a][b] * axes[j][b])
                .sum()
        })
    }

    #[test]
    fn the_material_axes_rotate_the_response() {
        let axes = rotated();
        let oriented = law(ORTHOTROPIC, hardening(), Vec::new(), None, Some(&axes));
        let aligned = law(ORTHOTROPIC, hardening(), Vec::new(), None, None);
        let mut global_strain = to_global(&tensor_shear(&STRAIN), &axes);
        for shear in &mut global_strain[3..] {
            *shear *= 2.0;
        }
        let (expected, _) = evaluate(&aligned, STRAIN, &VIRGIN, false);
        let (response, state) = evaluate(&oriented, global_strain, &VIRGIN, false);
        assert!(state[0] > 1e-3, "the point yields: {state:?}");
        assert_close(&response.stress, &to_global(&expected.stress, &axes), 1e-9);
    }

    /// ccx builds the tangent from the linear system of the pass before the one that meets
    /// the stop test, so it lags the stress by one step of the local iteration. With
    /// isotropic constants and linear hardening the iteration is exact after one step: the
    /// tangent is then the one about the trial state, where the consistency parameter is zero.
    #[test]
    fn the_tangent_of_a_return_in_one_step_is_the_continuum_tangent() {
        let law = law(isotropic_constants(), hardening(), Vec::new(), None, None);
        let (response, state) = evaluate(&law, STRAIN, &VIRGIN, false);
        assert!(state[0] > 1e-3);
        let deviator = stress_radius(&response.stress, &[0.0; 6]).0;
        let norm = dot(&deviator, &deviator).sqrt();
        let n = deviator.map(|value| value / norm);
        let elastic = orthotropic(&isotropic_constants());
        let factor =
            4.0 * SHEAR_MODULUS * SHEAR_MODULUS / (2.0 * SHEAR_MODULUS + TWO_THIRDS * HARDENING);
        let continuum: ElasticityMatrix =
            std::array::from_fn(|i| std::array::from_fn(|j| elastic[i][j] - factor * n[i] * n[j]));
        assert_close(
            response.tangent.as_flattened(),
            continuum.as_flattened(),
            1e-9,
        );
    }

    /// The lag of the tangent (see above) is about 2e-3 of its largest component here.
    #[test]
    fn the_tangent_is_the_derivative_of_the_stress_when_yielding_up_to_its_last_pass() {
        let axes = rotated();
        for (isotropic, kinematic) in [
            (hardening(), Vec::new()),
            (Vec::new(), hardening()),
            (hardening(), hardening()),
        ] {
            let law = law(ORTHOTROPIC, isotropic, kinematic, None, Some(&axes));
            let (_, yielded) = evaluate(&law, STRAIN.map(|value| 0.6 * value), &VIRGIN, false);
            assert!(yielded[0] > 1e-4, "{yielded:?}");
            for committed in [VIRGIN, yielded] {
                let input = input(STRAIN, &committed, false);
                assert_tangent_is_the_stress_derivative(&law, &input, 5e-3);
            }
        }
    }

    /// The local iteration of the Norton law takes enough passes for the lag of the tangent
    /// to vanish, without a yield stress and above one.
    #[test]
    fn the_tangent_is_the_derivative_of_the_stress_when_creeping() {
        let axes = rotated();
        for isotropic in [no_yield_stress(), hardening()] {
            let law = law(
                ORTHOTROPIC,
                isotropic,
                Vec::new(),
                norton(1e-14, 5.0),
                Some(&axes),
            );
            let (_, crept) = evaluate(&law, STRAIN.map(|value| 0.6 * value), &VIRGIN, true);
            assert!(crept[0] > 1e-4, "{crept:?}");
            for committed in [VIRGIN, crept] {
                let input = input(STRAIN, &committed, true);
                assert_tangent_is_the_stress_derivative(&law, &input, 1e-6);
            }
        }
    }

    #[test]
    fn under_nlgeom_the_tangent_is_the_symmetric_part_of_the_stress_derivative() {
        let law = law(ORTHOTROPIC, hardening(), Vec::new(), None, None);
        let yielding = LawInput {
            committed: Committed {
                state: &VIRGIN,
                ..Committed::VIRGIN
            },
            time: Time {
                step: 2.0,
                total: 2.0,
                increment: 2.0,
            },
            ..input_at(STRAIN, Kinematics::Large)
        };
        let mut state = VIRGIN;
        let response = law.evaluate(&yielding, &mut state).unwrap();
        assert!(state[0] > 1e-3);
        // ccx symmetrises the tangent of the change of measure.
        let derivative = stress_derivative(&law, &yielding);
        let symmetric = std::array::from_fn(|i| {
            std::array::from_fn(|j| (derivative[i][j] + derivative[j][i]) / 2.0)
        });
        assert_is_the_derivative(&response.tangent, &symmetric, 1e-6);
    }

    #[test]
    fn under_nlgeom_material_axes_stop_the_run() {
        let axes = rotated();
        let law = law(ORTHOTROPIC, hardening(), Vec::new(), None, Some(&axes));
        let input = LawInput {
            orientation: Some(&axes),
            committed: Committed {
                state: &VIRGIN,
                ..Committed::VIRGIN
            },
            ..input_at(STRAIN, Kinematics::Large)
        };
        let failure = law.evaluate(&input, &mut VIRGIN.clone()).unwrap_err();
        assert!(matches!(failure, LawFailure::Stop(message) if message.contains("NLGEOM")));
    }
}
