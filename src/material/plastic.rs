//! `*PLASTIC` on isotropic `*ELASTIC` (ccx material kind -51): von Mises plasticity with the
//! hardening curves of the card, integrated by radial return. Without NLGEOM this is ccx
//! incplas_lin.f (small strain), under NLGEOM incplas.f (Simo's multiplicative plasticity).
//!
//! The 13 state variables are ccx's: the equivalent plastic strain, six components of the
//! plastic strain (tensor shear; under NLGEOM of `(I - Cp^-1) / 2`) and six of the back
//! stress, each in the order xx, yy, zz, xy, xz, yz.
//!
//! Hardening is isotropic, kinematic or both (`*CYCLIC HARDENING`), see [`Hardening`]. The
//! two routines disagree on the back stress: incplas.f moves it with the plastic flow,
//! incplas_lin.f against it, so without NLGEOM a kinematically hardened point of ccx does not
//! yield back early after a reversal and its stress depends on the increments taken. Both
//! are built as they are in ccx.
//!
//! With `*CREEP` (kind -52) the same routines integrate the Norton law in a `*VISCO` step: the
//! equivalent creep strain rate is `A q^n t^m`, with `q` the von Mises stress above the yield
//! stress, taken at the end of the increment. A 14th state variable then holds the creep
//! strain rate of the increment. In a `*STATIC` step the material is its plastic part.

use super::{
    ElasticityMatrix, Kinematics, LawFailure, LawInput, MaterialLaw, MaterialResponse, Response,
    tensor_shear,
};
use crate::model::{self, HardeningPoint};

/// Voigt index pairs in component order xx, yy, zz, xy, xz, yz.
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

const STATE_VARIABLES: usize = 13;
const PLASTIC_STRAIN: usize = 1;
const BACK_STRESS: usize = 7;
/// With creep: the equivalent creep strain rate of the increment.
const CREEP_RATE: usize = 13;

/// The factor by which a failed integration asks to cut the increment back (ccx `pnewdt`).
const CUT_BACK: f64 = 0.25;

const TWO_THIRDS: f64 = 2.0 / 3.0;

type Tensor = [[f64; 3]; 3];

pub struct Plastic {
    youngs_modulus: f64,
    poissons_ratio: f64,
    hardening: Hardening,
    creep: Option<model::Norton>,
}

impl Plastic {
    pub fn new(plastic: &model::Plastic) -> Self {
        Plastic {
            youngs_modulus: plastic.elastic.youngs_modulus,
            poissons_ratio: plastic.elastic.poissons_ratio,
            hardening: Hardening {
                isotropic: plastic.isotropic.clone(),
                kinematic: plastic.kinematic.clone(),
            },
            creep: None,
        }
    }

    /// `*CREEP` on isotropic `*ELASTIC` (ccx material kind -52).
    pub fn with_creep(creep: &model::Creep) -> Self {
        Plastic {
            creep: Some(creep.norton),
            ..Plastic::new(&creep.plastic)
        }
    }

    /// The Norton law over the increment, if creep acts in the step.
    fn creep_in(&self, input: &LawInput<'_>) -> Option<CreepIncrement> {
        let norton = self.creep.filter(|_| input.creep)?;
        let rate = (norton.a * input.time.total.powf(norton.m)).max(1e-20);
        Some(CreepIncrement {
            a1: rate * input.time.increment,
            n: norton.n,
        })
    }

    /// Whether the point takes the elastic branch whatever its stress: the procedure asked
    /// for the elastic response, the increment takes no time, or creep is all that could flow
    /// and the step has none.
    fn stays_elastic(&self, input: &LawInput<'_>) -> bool {
        input.response == Response::Elastic
            || input.time.increment < 1e-30
            || (!input.creep && self.hardening.has_no_yield_stress())
    }

    /// Twice the shear modulus and Lame's first constant.
    fn lame(&self) -> (f64, f64) {
        let um2 = self.youngs_modulus / (1.0 + self.poissons_ratio);
        let al = um2 * self.poissons_ratio / (1.0 - 2.0 * self.poissons_ratio);
        (um2, al)
    }

    /// Hooke's law on a strain with tensor shear.
    fn hooke(&self, strain: &[f64; 6]) -> [f64; 6] {
        let (um2, al) = self.lame();
        let trace = strain[0] + strain[1] + strain[2];
        std::array::from_fn(|i| um2 * strain[i] + if i < 3 { al * trace } else { 0.0 })
    }

    /// The consistency parameter of incplas_lin.f at a trial stress `dxitril` beyond the back
    /// stress, by Newton iterations from zero with ccx's stop test. `None` where ccx asks for
    /// a smaller increment.
    fn small_strain_flow(
        &self,
        dxitril: f64,
        epini: f64,
        creep: Option<CreepIncrement>,
    ) -> Option<SmallStrainFlow> {
        let (um2, _) = self.lame();
        let um = um2 / 2.0;
        let c1 = TWO_THIRDS;
        let c2 = c1.sqrt();
        let mut cop = 0.0;
        let mut fkin0 = 0.0;
        let mut iterations = 0;
        loop {
            iterations += 1;
            let ep = epini + c2 * cop;
            let (fiso, dfiso) = self.hardening.isotropic(ep, 1.0);
            let (fkin, dfkin) = self.hardening.kinematic(ep, 1.0);
            let (dfiso, dfkin) = (dfiso.unwrap_or(0.0), dfkin.unwrap_or(0.0));
            let slopes = dfiso + dfkin;
            if cop.abs() < 1e-10 {
                fkin0 = fkin;
            }
            let crept =
                creep.map(|creep| creep.at((dxitril - um2 * cop) / c2 - fiso - (fkin - fkin0)));
            let dcop = match crept {
                None => (dxitril - c2 * (fiso + fkin - fkin0) - um2 * cop) / (um2 + c1 * slopes),
                Some(crept) => {
                    (crept.strain - c2 * cop)
                        / (c2 * (crept.slope * (dfiso + um * (3.0 + dfkin / um)) + 1.0))
                }
            };
            cop += dcop;
            if dcop.abs() < cop * 1e-4 || dcop.abs() < 1e-10 {
                return Some(SmallStrainFlow {
                    cop,
                    kinematic: fkin - fkin0,
                    slopes,
                    crept,
                });
            }
            if iterations > 15 || cop <= 0.0 {
                return None;
            }
        }
    }

    /// ccx incplas_lin.f.
    fn small_strain(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let (um2, al) = self.lame();
        let um = um2 / 2.0;
        let emec = tensor_shear(&input.strain);
        let epini = state[0];
        let mut epl: [f64; 6] = std::array::from_fn(|i| state[PLASTIC_STRAIN + i]);
        let mut stbl: [f64; 6] = std::array::from_fn(|i| state[BACK_STRESS + i]);

        let trial = self.hooke(&std::array::from_fn(|i| emec[i] - epl[i]));
        let mean = (trial[0] + trial[1] + trial[2]) / 3.0;
        let xitril: [f64; 6] =
            std::array::from_fn(|i| trial[i] - if i < 3 { mean } else { 0.0 } - stbl[i]);
        let dxitril = (xitril[..3].iter().map(|x| x * x).sum::<f64>()
            + 2.0 * xitril[3..].iter().map(|x| x * x).sum::<f64>())
        .sqrt();

        let c1 = TWO_THIRDS;
        let c2 = c1.sqrt();
        let ftrial = dxitril - c2 * self.hardening.isotropic(epini, 1.0).0;
        let elastic = MaterialResponse {
            stress: trial,
            tangent: tangent_of(|i, j, k, l| isotropic_term(um, al, i, j, k, l)),
        };
        if ftrial <= 1e-10 || self.stays_elastic(input) {
            return Ok(elastic);
        }

        let Some(SmallStrainFlow {
            cop,
            kinematic,
            slopes,
            crept,
        }) = self.small_strain_flow(dxitril, epini, self.creep_in(input))
        else {
            return Err(LawFailure::CutBack {
                factor: CUT_BACK,
                response: Box::new(elastic),
            });
        };

        let back = c2 * kinematic / dxitril;
        let flow = cop / dxitril;
        for i in 0..6 {
            stbl[i] -= back * xitril[i];
            epl[i] += flow * xitril[i];
        }
        let stress = self.hooke(&std::array::from_fn(|i| emec[i] - epl[i]));

        let c7 = um2 * um2 * cop / dxitril;
        let creep_compliance = crept.map_or(0.0, |crept| 1.0 / crept.slope);
        let c8 = um2 * um2 / (um2 + c1 * (slopes + creep_compliance));
        let c3 = (c7 - c8) / (dxitril * dxitril);
        let xn = full(&xitril);
        let tangent = tangent_of(|i, j, k, l| {
            isotropic_term(um - c7 / 2.0, al + c7 / 3.0, i, j, k, l) + c3 * xn[i][j] * xn[k][l]
        });

        state[0] = epini + c2 * cop;
        state[PLASTIC_STRAIN..PLASTIC_STRAIN + 6].copy_from_slice(&epl);
        state[BACK_STRESS..BACK_STRESS + 6].copy_from_slice(&stbl);
        if let Some(crept) = crept {
            state[CREEP_RATE] = crept.strain / input.time.increment;
        }
        Ok(MaterialResponse { stress, tangent })
    }

    /// ccx incplas.f: the stress is the second Piola-Kirchhoff stress of the Green-Lagrange
    /// strain. The stresses inside are Kirchhoff stresses, so the hardening curves, which
    /// hold Cauchy stresses, are scaled by the volume ratio.
    fn finite_strain(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let (um2, al) = self.lame();
        let um = um2 / 2.0;
        let xk = al + um2 / 3.0;
        let epini = state[0];
        let mut cpl: [f64; 6] = std::array::from_fn(|i| {
            -2.0 * state[PLASTIC_STRAIN + i] + if i < 3 { 1.0 } else { 0.0 }
        });
        let mut stbl: [f64; 6] = std::array::from_fn(|i| state[BACK_STRESS + i]);

        let Metric { c, ci, vj } = Metric::of(&input.strain);
        let vj2 = vj * vj;

        // The trial stress and the trial radius of the yield surface from the isochoric
        // plastic tensor and back stress, their traces taken with the current metric.
        let vj23 = vj.powf(TWO_THIRDS);
        let mut cplb = cpl.map(|x| x / vj23);
        let mut stblb = stbl.map(|x| x / vj23);
        let umb = contraction(&c, &cplb) / 3.0;
        let umbb = contraction(&c, &stblb) / 3.0;
        for i in 0..6 {
            cplb[i] -= umb * ci[i];
            stblb[i] -= umbb * ci[i];
        }
        let stril = cplb.map(|x| um * x);
        let xitril: [f64; 6] = std::array::from_fn(|i| stril[i] - stblb[i]);
        let cf = full(&c);
        let sc = product(&full(&xitril), &cf);
        let norm2: f64 = (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| sc[i][j] * sc[j][i])
            .sum();
        let dxitril = norm2.max(0.0).sqrt();

        let c1 = TWO_THIRDS;
        let c2 = c1.sqrt();
        let ftrial = dxitril - c2 * self.hardening.isotropic(epini, vj).0;
        let umb = um * umb;
        let c8 = xk * (vj2 - 1.0) / 2.0;
        let xg = full(&ci);
        let xs = full(&stril);
        let terms = ElasticTerms { xg, xs, xk, vj2 };
        let elastic = || MaterialResponse {
            stress: std::array::from_fn(|i| c8 * ci[i] + stril[i]),
            tangent: tangent_of(|i, j, k, l| terms.at(umb, i, j, k, l)),
        };
        if ftrial <= 1e-10 || self.stays_elastic(input) {
            return Ok(elastic());
        }

        let umbb = umb - umbb;
        let consistency = Consistency {
            hardening: &self.hardening,
            epini,
            vj,
            ftrial,
            umbb,
            um,
            creep: self.creep_in(input),
        };
        let Some((cop, dfiso, dfkin, crept)) = consistency.solve() else {
            return Err(LawFailure::CutBack {
                factor: CUT_BACK,
                response: Box::new(elastic()),
            });
        };

        let c5 = 2.0 * umbb * cop / dxitril;
        let c6 = c5 / (3.0 * um);
        let stress = std::array::from_fn(|i| c8 * ci[i] + stril[i] - c5 * xitril[i]);
        for i in 0..6 {
            stbl[i] += c6 * dfkin * vj23 * xitril[i];
            cpl[i] -= c6 * 3.0 * vj23 * xitril[i];
        }

        let f0 = c5;
        let creep_compliance = crept.map_or(0.0, |crept| 1.0 / crept.slope);
        let d0 = 1.0 + (dfkin / um + (dfiso + creep_compliance) / umbb) / 3.0;
        let f1 = 1.0 / d0 - f0;
        let d1 =
            2.0 * f1 * umbb - ((1.0 + dfkin / (3.0 * um)) / d0 - 1.0) * 4.0 * cop * dxitril / 3.0;
        let d2 = 2.0 * dxitril * f1;
        let tangent = terms.flow_tangent(&cf, &xitril, dxitril, umb - f0 * umbb, [f0, d1, d2]);

        state[0] = epini + c2 * cop;
        for i in 0..6 {
            let unit = if i < 3 { 1.0 } else { 0.0 };
            state[PLASTIC_STRAIN + i] = -(cpl[i] - unit) / 2.0;
            state[BACK_STRESS + i] = stbl[i];
        }
        if let Some(crept) = crept {
            state[CREEP_RATE] = crept.strain / input.time.increment;
        }
        Ok(MaterialResponse { stress, tangent })
    }
}

/// What the local iteration of incplas_lin.f ends with.
struct SmallStrainFlow {
    /// The consistency parameter.
    cop: f64,
    /// The change of the kinematic hardening stress over the increment.
    kinematic: f64,
    /// The sum of the slopes of the isotropic and the kinematic curve.
    slopes: f64,
    /// With creep, the creep strain of the last pass.
    crept: Option<Crept>,
}

/// The right Cauchy-Green tensor `c` of a Green-Lagrange strain, its inverse `ci` and the
/// volume ratio `vj`. A deformation turned inside out is taken as none.
struct Metric {
    c: [f64; 6],
    ci: [f64; 6],
    vj: f64,
}

impl Metric {
    fn of(strain: &[f64; 6]) -> Self {
        let mut c: [f64; 6] =
            std::array::from_fn(|i| strain[i] + if i < 3 { strain[i] + 1.0 } else { 0.0 });
        let det = c[0] * (c[1] * c[2] - c[5] * c[5]) - c[3] * (c[3] * c[2] - c[5] * c[4])
            + c[4] * (c[3] * c[5] - c[1] * c[4]);
        let vj = if det > 1e-30 {
            det.sqrt()
        } else {
            c = [1.0, 1.0, 1.0, 0.0, 0.0, 0.0];
            1.0
        };
        let vj2 = vj * vj;
        let ci = [
            (c[1] * c[2] - c[5] * c[5]) / vj2,
            (c[0] * c[2] - c[4] * c[4]) / vj2,
            (c[0] * c[1] - c[3] * c[3]) / vj2,
            (c[4] * c[5] - c[3] * c[2]) / vj2,
            (c[3] * c[5] - c[1] * c[4]) / vj2,
            (c[3] * c[4] - c[0] * c[5]) / vj2,
        ];
        Metric { c, ci, vj }
    }
}

/// What the elastic and the plastic tangent of incplas.f share: the inverse metric `xg`, the
/// trial stress deviator `xs`, the bulk modulus `xk` and the squared volume ratio `vj2`.
struct ElasticTerms {
    xg: Tensor,
    xs: Tensor,
    xk: f64,
    vj2: f64,
}

impl ElasticTerms {
    /// The component `ijkl` of the shared terms, with the shear term scaled by `shear`.
    fn at(&self, shear: f64, i: usize, j: usize, k: usize, l: usize) -> f64 {
        let ElasticTerms { xg, xs, xk, vj2 } = self;
        let unit = xg[i][k] * xg[j][l] + xg[i][l] * xg[j][k];
        shear * (unit - 2.0 * xg[i][j] * xg[k][l] / 3.0)
            - 2.0 * (xs[i][j] * xg[k][l] + xg[i][j] * xs[k][l]) / 3.0
            + xk * vj2 * xg[i][j] * xg[k][l]
            - xk * (vj2 - 1.0) * unit / 2.0
    }

    /// The tangent of a yielding point: the shared terms with the shear modulus `shear`, and
    /// the terms along the trial stress `xitril` of norm `dxitril` beyond the back stress,
    /// with ccx's factors `[f0, d1, d2]`. `cf` is the right Cauchy-Green tensor.
    fn flow_tangent(
        &self,
        cf: &Tensor,
        xitril: &[f64; 6],
        dxitril: f64,
        shear: f64,
        [f0, d1, d2]: [f64; 3],
    ) -> ElasticityMatrix {
        let xg = &self.xg;
        let xx = full(xitril);
        let xn = full(&xitril.map(|x| x / dxitril));
        let mut xd = product(&product(&xn, cf), &xn);
        let trace = (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| xd[i][j] * cf[i][j])
            .sum::<f64>()
            / 3.0;
        for i in 0..3 {
            for j in 0..3 {
                xd[i][j] -= trace * xg[i][j];
            }
        }
        tangent_of(|i, j, k, l| {
            self.at(shear, i, j, k, l)
                + f0 * 2.0 * (xx[i][j] * xg[k][l] + xg[i][j] * xx[k][l]) / 3.0
                - d1 * xn[i][j] * xn[k][l]
                - d2 * (xn[i][j] * xd[k][l] + xd[i][j] * xn[k][l]) / 2.0
        })
    }
}

/// The equation of incplas.f for the consistency parameter of a yielding point.
struct Consistency<'a> {
    hardening: &'a Hardening,
    /// Equivalent plastic strain at the start of the increment.
    epini: f64,
    /// Volume ratio: scales the hardening curves to Kirchhoff stresses.
    vj: f64,
    ftrial: f64,
    umbb: f64,
    um: f64,
    /// With creep the parameter solves the Norton law in place of the yield condition.
    creep: Option<CreepIncrement>,
}

/// What the search for the consistency parameter ends with: the parameter, the slopes of the
/// isotropic and the kinematic curve, and with creep the creep strain of its last pass.
type Consistent = (f64, f64, f64, Option<Crept>);

impl Consistency<'_> {
    /// The residual at `cop` from the hardening stresses there and at `cop = 0`.
    fn residual(&self, cop: f64, (fiso, fkin): (f64, f64), (fiso0, fkin0): (f64, f64)) -> f64 {
        let c2 = TWO_THIRDS.sqrt();
        self.ftrial - c2 * (fiso - fiso0) - self.umbb * (2.0 * cop + c2 / self.um * (fkin - fkin0))
    }

    fn curves(&self, cop: f64) -> ((f64, Option<f64>), (f64, Option<f64>)) {
        let ep = self.epini + TWO_THIRDS.sqrt() * cop;
        (
            self.hardening.isotropic(ep, self.vj),
            self.hardening.kinematic(ep, self.vj),
        )
    }

    /// The consistency parameter and the slopes of the isotropic and the kinematic curve
    /// where the search ended: Newton iterations from zero with ccx's stop test, and ccx's
    /// bracketing search when they run away. `None` if that search finds no bracket.
    fn solve(&self) -> Option<Consistent> {
        let mut cop = 0.0;
        let mut start = (0.0, 0.0);
        let mut iterations = 0;
        loop {
            iterations += 1;
            let ((fiso, dfiso), (fkin, dfkin)) = self.curves(cop);
            let (dfiso, dfkin) = (dfiso.unwrap_or(0.0), dfkin.unwrap_or(0.0));
            if cop.abs() < 1e-10 {
                start = (fiso, fkin);
            }
            let residual = self.residual(cop, (fiso, fkin), start);
            let crept = self.crept(residual);
            let dcop = match crept {
                None => {
                    residual
                        / (-TWO_THIRDS * dfiso - self.umbb * (2.0 + TWO_THIRDS / self.um * dfkin))
                }
                Some(crept) => {
                    let c2 = TWO_THIRDS.sqrt();
                    let stiffness = dfiso + self.umbb * (3.0 + dfkin / self.um);
                    -(crept.strain - c2 * cop) / (c2 * (crept.slope * stiffness + 1.0))
                }
            };
            cop -= dcop;
            if dcop.abs() < cop * 1e-4 || dcop.abs() < 1e-10 {
                return Some((cop, dfiso, dfkin, crept));
            }
            if iterations > 15 || cop <= 0.0 {
                return self.bracket(dfiso, dfkin);
            }
        }
    }

    /// ccx's fallback: the parameter grows tenfold from 1e-10 until the residual changes
    /// sign, then the bracket is halved. Outside the curves the slopes keep their last
    /// values, as in ccx.
    fn bracket(&self, mut dfiso: f64, mut dfkin: f64) -> Option<Consistent> {
        let mut crept = None;
        let mut residual_at = |cop: f64, start: &mut (f64, f64)| {
            let ((fiso, slope_iso), (fkin, slope_kin)) = self.curves(cop);
            dfiso = slope_iso.unwrap_or(dfiso);
            dfkin = slope_kin.unwrap_or(dfkin);
            if cop.abs() < 1e-10 {
                *start = (fiso, fkin);
            }
            let residual = self.residual(cop, (fiso, fkin), *start);
            crept = self.crept(residual);
            match crept {
                None => residual,
                Some(crept) => crept.strain - TWO_THIRDS.sqrt() * cop,
            }
        };
        let mut start = (0.0, 0.0);
        let (mut cop1, mut fu1) = (0.0, residual_at(0.0, &mut start));
        let mut cop2 = 1e-10;
        while residual_at(cop2, &mut start) * fu1 > 0.0 {
            cop2 *= 10.0;
            if cop2 > 100.0 {
                return None;
            }
        }
        let mut cop = (cop1 + cop2) / 2.0;
        loop {
            let fu = residual_at(cop, &mut start);
            if fu * fu1 >= 0.0 {
                (cop1, fu1) = (cop, fu);
            } else {
                cop2 = cop;
            }
            cop = (cop1 + cop2) / 2.0;
            let dcop = (cop2 - cop1) / 2.0;
            if dcop.abs() < cop * 1e-4 || dcop.abs() < 1e-10 {
                break;
            }
        }
        Some((cop, dfiso, dfkin, crept))
    }

    /// With creep, the creep strain of the increment at the yield residual `residual`, which
    /// is the overstress as a Kirchhoff stress times `sqrt(2/3)`.
    fn crept(&self, residual: f64) -> Option<Crept> {
        let creep = self.creep?;
        Some(creep.at(residual / (TWO_THIRDS.sqrt() * self.vj)))
    }
}

/// The Norton law over an increment (ccx `a1`, `xxn`): the equivalent creep strain of the
/// increment is `a1 q^n` at the overstress `q`.
#[derive(Clone, Copy)]
struct CreepIncrement {
    a1: f64,
    n: f64,
}

/// The equivalent creep strain of an increment and its slope over the overstress (ccx
/// `decra(1)`, `decra(5)`).
#[derive(Clone, Copy)]
struct Crept {
    strain: f64,
    slope: f64,
}

impl CreepIncrement {
    /// At the overstress `overstress`, which ccx keeps positive.
    fn at(self, overstress: f64) -> Crept {
        let overstress = overstress.max(1e-10);
        let strain = self.a1 * overstress.powf(self.n);
        Crept {
            strain,
            slope: self.n * strain / overstress,
        }
    }
}

impl MaterialLaw for Plastic {
    fn state_variables(&self) -> usize {
        match self.creep {
            Some(_) => STATE_VARIABLES + 1,
            None => STATE_VARIABLES,
        }
    }

    /// ccx incplas.f, incplas_lin.f (`depvisc`). A point that does not flow keeps its
    /// committed creep rate and adds nothing.
    fn creep_error(&self, input: &LawInput<'_>, state: &[f64]) -> f64 {
        if self.creep_in(input).is_none() {
            return 0.0;
        }
        input.time.increment * (state[CREEP_RATE] - input.committed.state[CREEP_RATE]).abs()
    }

    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        match input.kinematics {
            Kinematics::Small => self.small_strain(input, state),
            Kinematics::Large => self.finite_strain(input, state),
        }
    }
}

/// The hardening curves of a material (ccx `plconloc`). `HARDENING=KINEMATIC` and `COMBINED`
/// fill the kinematic curve, `*CYCLIC HARDENING` adds the isotropic one to it.
pub(super) struct Hardening {
    pub(super) isotropic: Vec<HardeningPoint>,
    pub(super) kinematic: Vec<HardeningPoint>,
}

impl Hardening {
    /// The yield stress at the equivalent plastic strain `ep`, with the stresses of the
    /// curves scaled by `scale`, and its slope inside the curve (see [`lookup`]). Without an
    /// isotropic curve it is the first stress of the kinematic one.
    pub(super) fn isotropic(&self, ep: f64, scale: f64) -> (f64, Option<f64>) {
        Self::value(&self.isotropic, &self.kinematic, ep, scale)
    }

    /// The stress that drives the back stress, likewise.
    pub(super) fn kinematic(&self, ep: f64, scale: f64) -> (f64, Option<f64>) {
        Self::value(&self.kinematic, &self.isotropic, ep, scale)
    }

    /// ccx's yield curve of a `*CREEP` material without `*PLASTIC`: two points of zero stress.
    fn has_no_yield_stress(&self) -> bool {
        matches!(
            self.isotropic.as_slice(),
            [a, b] if a.stress.abs() < 1e-10 && b.stress.abs() < 1e-10
        )
    }

    fn value(
        curve: &[HardeningPoint],
        other: &[HardeningPoint],
        ep: f64,
        scale: f64,
    ) -> (f64, Option<f64>) {
        match (curve, other) {
            ([], []) => (0.0, Some(0.0)),
            ([], [first, ..]) => (scale * first.stress, Some(0.0)),
            _ => lookup(curve, ep, scale),
        }
    }
}

/// ccx's table lookup (ident.f and the code around its calls): linear between the points,
/// the first stress below the curve and the last stress at and beyond its last point. The
/// slope is `None` outside the curve: ccx takes zero there in its Newton iterations and keeps
/// the last slope in the bracketing search of incplas.f.
pub(super) fn lookup(curve: &[HardeningPoint], ep: f64, scale: f64) -> (f64, Option<f64>) {
    let id = curve.partition_point(|point| point.strain <= ep);
    if id == 0 {
        return (scale * curve[0].stress, None);
    }
    if id == curve.len() {
        return (scale * curve[id - 1].stress, None);
    }
    let (low, high) = (curve[id - 1], curve[id]);
    let slope = scale * (high.stress - low.stress) / (high.strain - low.strain);
    (scale * low.stress + slope * (ep - low.strain), Some(slope))
}

fn full(tensor: &[f64; 6]) -> Tensor {
    let mut full = [[0.0; 3]; 3];
    for (value, &(i, j)) in tensor.iter().zip(&PAIRS) {
        full[i][j] = *value;
        full[j][i] = *value;
    }
    full
}

/// `a : b` of two symmetric tensors.
fn contraction(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum::<f64>() + 2.0 * (3..6).map(|i| a[i] * b[i]).sum::<f64>()
}

fn product(a: &Tensor, b: &Tensor) -> Tensor {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

/// The 6x6 tangent for engineering shear from its tensor components `C_ijkl` (ccx
/// `stiff(21)` holds the same components).
fn tangent_of(component: impl Fn(usize, usize, usize, usize) -> f64) -> ElasticityMatrix {
    PAIRS.map(|(i, j)| PAIRS.map(|(k, l)| component(i, j, k, l)))
}

fn delta(i: usize, j: usize) -> f64 {
    if i == j { 1.0 } else { 0.0 }
}

/// `mu (d_ik d_jl + d_il d_jk) + lambda d_ij d_kl`.
fn isotropic_term(mu: f64, lambda: f64, i: usize, j: usize, k: usize, l: usize) -> f64 {
    mu * (delta(i, k) * delta(j, l) + delta(i, l) * delta(j, k))
        + lambda * delta(i, j) * delta(k, l)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::tangent_check::{assert_tangent_is_the_stress_derivative, input_at};
    use crate::material::{Committed, Time};
    use crate::model::IsotropicElastic;

    const SHEAR_MODULUS: f64 = 210_000.0 / 2.6;
    const YIELD_STRESS: f64 = 800.0;
    /// Slope of the hardening curve.
    const HARDENING: f64 = 8_000.0;

    /// Steel that yields at 800 and hardens linearly to 1600 at 10 % plastic strain.
    fn steel() -> Plastic {
        hardening_from(YIELD_STRESS, 1_600.0)
    }

    /// Steel that hardens linearly from `yield_stress` to `hardened` at 10 % plastic strain.
    fn hardening_from(yield_stress: f64, hardened: f64) -> Plastic {
        law(curve(yield_stress, hardened), Vec::new())
    }

    const INCREMENT: Time = Time {
        step: 1.0,
        total: 1.0,
        increment: 1.0,
    };

    fn input_in_an_increment(strain: [f64; 6], kinematics: Kinematics) -> LawInput<'static> {
        LawInput {
            time: INCREMENT,
            ..input_at(strain, kinematics)
        }
    }

    fn evaluate(input: &LawInput<'_>) -> (MaterialResponse, Vec<f64>) {
        let mut state = input.committed.state.to_vec();
        let response = steel().evaluate(input, &mut state).unwrap();
        (response, state)
    }

    fn shear(gamma: f64) -> [f64; 6] {
        [0.0, 0.0, 0.0, gamma, 0.0, 0.0]
    }

    /// The radial return of a shear strain `gamma` from the virgin state in closed form: the
    /// equivalent plastic strain `p` solves `sqrt(3) G gamma - 3 G p = yield + H p`.
    fn sheared_past_yield(gamma: f64) -> (f64, f64) {
        let trial = 3.0_f64.sqrt() * SHEAR_MODULUS * gamma;
        let peeq = (trial - YIELD_STRESS) / (3.0 * SHEAR_MODULUS + HARDENING);
        (peeq, (YIELD_STRESS + HARDENING * peeq) / 3.0_f64.sqrt())
    }

    #[test]
    fn below_yield_the_stress_is_hookes_law_and_the_state_stays_zero() {
        let input = LawInput {
            committed: Committed {
                state: &[0.0; 13],
                ..Committed::VIRGIN
            },
            ..input_in_an_increment(shear(0.005), Kinematics::Small)
        };
        let (response, state) = evaluate(&input);
        assert!((response.stress[3] - SHEAR_MODULUS * 0.005).abs() < 1e-9);
        assert_eq!(state, [0.0; 13]);
    }

    #[test]
    fn past_yield_the_stress_returns_to_the_hardened_yield_surface() {
        let input = LawInput {
            committed: Committed {
                state: &[0.0; 13],
                ..Committed::VIRGIN
            },
            ..input_in_an_increment(shear(0.02), Kinematics::Small)
        };
        let (response, state) = evaluate(&input);
        let (peeq, stress) = sheared_past_yield(0.02);
        assert!((response.stress[3] - stress).abs() < 1e-9, "{response:?}");
        assert!((state[0] - peeq).abs() < 1e-14, "{state:?}");
        // Plastic shear strain (tensor component) of a von Mises material in pure shear.
        let plastic_shear = 3.0_f64.sqrt() / 2.0 * peeq;
        assert!((state[PLASTIC_STRAIN + 3] - plastic_shear).abs() < 1e-14);
        // Isotropic hardening has no back stress.
        assert_eq!(state[BACK_STRESS..], [0.0; 6]);
    }

    #[test]
    fn unloading_from_a_committed_plastic_state_is_elastic_about_its_plastic_strain() {
        let loaded = LawInput {
            committed: Committed {
                state: &[0.0; 13],
                ..Committed::VIRGIN
            },
            ..input_in_an_increment(shear(0.02), Kinematics::Small)
        };
        let (_, committed) = evaluate(&loaded);
        let unloaded = LawInput {
            committed: Committed {
                state: &committed,
                ..Committed::VIRGIN
            },
            ..input_in_an_increment(shear(0.015), Kinematics::Small)
        };
        let (response, state) = evaluate(&unloaded);
        let elastic_shear = 0.015 - 2.0 * committed[PLASTIC_STRAIN + 3];
        assert!((response.stress[3] - SHEAR_MODULUS * elastic_shear).abs() < 1e-9);
        assert_eq!(state, committed);
    }

    #[test]
    fn the_elastic_response_past_yield_has_the_elastic_tangent_and_keeps_the_state() {
        let mut committed = [0.0; 13];
        committed[0] = 0.01;
        committed[PLASTIC_STRAIN + 3] = 0.008;
        for kinematics in [Kinematics::Small, Kinematics::Large] {
            let input = LawInput {
                committed: Committed {
                    state: &committed,
                    ..Committed::VIRGIN
                },
                response: Response::Elastic,
                ..input_in_an_increment(shear(0.05), kinematics)
            };
            let (response, state) = evaluate(&input);
            let elastic_shear = 0.05 - 2.0 * committed[PLASTIC_STRAIN + 3];
            let tolerance = match kinematics {
                Kinematics::Small => 1e-12,
                // The finite-strain form differs by terms of the order of the strain.
                Kinematics::Large => 0.1,
            };
            let close = |actual: f64, expected: f64| (actual / expected - 1.0).abs() < tolerance;
            assert!(close(response.stress[3], SHEAR_MODULUS * elastic_shear));
            assert!(close(response.tangent[3][3], SHEAR_MODULUS));
            assert_eq!(state, committed);
        }
    }

    #[test]
    fn the_small_strain_tangent_is_the_derivative_of_the_stress_when_yielding() {
        let strain = [0.012, -0.004, 0.003, 0.01, -0.006, 0.004];
        let input = LawInput {
            committed: Committed {
                state: &[0.0; 13],
                ..Committed::VIRGIN
            },
            ..input_in_an_increment(strain, Kinematics::Small)
        };
        let (_, state) = evaluate(&input);
        assert!(state[0] > 1e-3, "the point yields: {state:?}");
        assert_tangent_is_the_stress_derivative(&steel(), &input, 1e-7);
    }
    #[test]
    fn at_small_strains_the_finite_strain_form_agrees_with_the_small_strain_form() {
        let strain = [1.2e-3, -0.4e-3, 0.3e-3, 1e-3, -0.6e-3, 0.4e-3];
        let soft = |kinematics| {
            let law = hardening_from(80.0, 160.0);
            let mut state = [0.0; 13];
            let input = input_in_an_increment(strain, kinematics);
            (law.evaluate(&input, &mut state).unwrap(), state)
        };
        let (small, small_state) = soft(Kinematics::Small);
        let (large, large_state) = soft(Kinematics::Large);
        assert!(small_state[0] > 5e-4, "the point yields: {small_state:?}");
        // The two forms differ by terms of the order of the strain.
        let largest = small.stress.iter().fold(0.0_f64, |m, s| m.max(s.abs()));
        for i in 0..6 {
            assert!(
                (small.stress[i] - large.stress[i]).abs() < 5e-3 * largest,
                "stress {i}: {} and {}",
                small.stress[i],
                large.stress[i]
            );
            for j in 0..6 {
                assert!(
                    (small.tangent[i][j] - large.tangent[i][j]).abs() < 5e-3 * 210_000.0,
                    "tangent {i}{j}: {} and {}",
                    small.tangent[i][j],
                    large.tangent[i][j]
                );
            }
        }
        for i in 0..13 {
            assert!((small_state[i] - large_state[i]).abs() < 5e-3 * small_state[0]);
        }
    }

    #[test]
    fn the_finite_strain_tangent_is_the_derivative_of_the_stress_below_yield() {
        let strain = [1.2e-3, -0.4e-3, 0.3e-3, 1e-3, -0.6e-3, 0.4e-3];
        let input = LawInput {
            committed: Committed {
                state: &[0.0; 13],
                ..Committed::VIRGIN
            },
            ..input_in_an_increment(strain, Kinematics::Large)
        };
        let (_, state) = evaluate(&input);
        assert_eq!(state, [0.0; 13]);
        assert_tangent_is_the_stress_derivative(&steel(), &input, 1e-7);
    }

    /// ccx's finite-strain tangent of a yielding point is not the exact derivative of its
    /// stress, for two reasons, both of the order of the yield stress against the moduli. The
    /// exact derivative holds the unsymmetric term `n (x) dev(n^2)`, which ccx (as Simo) stores
    /// symmetrised in its 21 components; and ccx scales the hardening curve by the volume
    /// ratio without the derivative of that ratio. With both terms put right the tangent
    /// agrees with the finite differences to 1e-8 (tried while building this law).
    #[test]
    fn the_finite_strain_tangent_when_yielding_is_the_stress_derivative_up_to_the_yield_stress() {
        let strain = [0.012, -0.004, 0.003, 0.01, -0.006, 0.004];
        for (yield_stress, scale) in [(800.0, 1.0), (8.0, 0.01)] {
            let law = hardening_from(yield_stress, yield_stress + 800.0);
            let input = LawInput {
                committed: Committed {
                    state: &[0.0; 13],
                    ..Committed::VIRGIN
                },
                ..input_in_an_increment(strain.map(|e| e * scale), Kinematics::Large)
            };
            let mut state = [0.0; 13];
            law.evaluate(&input, &mut state).unwrap();
            assert!(state[0] > 5e-5, "the point yields: {state:?}");
            assert_tangent_is_the_stress_derivative(&law, &input, yield_stress / 250_000.0);
        }
    }

    /// ccx's yield curve of a `*CREEP` material without `*PLASTIC`: zero yield stress.
    fn no_yield_stress() -> Vec<HardeningPoint> {
        [0.0, 10e10]
            .map(|strain| HardeningPoint {
                strain,
                stress: 0.0,
            })
            .to_vec()
    }

    /// Steel with the yield curve `isotropic` that creeps at the rate `a q^n`.
    fn creeping(isotropic: Vec<HardeningPoint>, a: f64, n: f64) -> Plastic {
        Plastic::with_creep(&model::Creep {
            plastic: model::Plastic {
                elastic: IsotropicElastic {
                    youngs_modulus: 210_000.0,
                    poissons_ratio: 0.3,
                },
                isotropic,
                kinematic: Vec::new(),
            },
            norton: model::Norton { a, n, m: 0.0 },
        })
    }

    /// A creep constant that lets the overstress of the test strains relax to a fifth within
    /// the increment with the exponent 5; ccx's iterations do not get much further.
    const CREEP_A: f64 = 1e-12;

    /// A point of a `*VISCO` increment of size 2 from the committed `state`.
    fn creep_input(strain: [f64; 6], kinematics: Kinematics, state: &[f64]) -> LawInput<'_> {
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
            creep: true,
            ..input_at(strain, kinematics)
        }
    }

    fn von_mises(stress: &[f64; 6]) -> f64 {
        let mean = (stress[0] + stress[1] + stress[2]) / 3.0;
        let deviator: f64 = stress[..3].iter().map(|s| (s - mean).powi(2)).sum();
        let shear: f64 = stress[3..].iter().map(|s| s * s).sum();
        (1.5 * deviator + 3.0 * shear).sqrt()
    }

    #[test]
    fn creep_with_exponent_one_relaxes_a_sheared_point_by_the_implicit_norton_law() {
        let law = creeping(no_yield_stress(), 1e-6, 1.0);
        let mut state = [0.0; 14];
        let input = creep_input(shear(0.002), Kinematics::Small, &[0.0; 14]);
        let response = law.evaluate(&input, &mut state).unwrap();
        // The equivalent creep strain `p` of the increment solves
        // `p = A dt (sqrt(3) G gamma - 3 G p)`.
        let a1 = 1e-6 * 2.0;
        let trial = 3.0_f64.sqrt() * SHEAR_MODULUS * 0.002;
        let creep_strain = a1 * trial / (1.0 + 3.0 * SHEAR_MODULUS * a1);
        assert!((state[0] / creep_strain - 1.0).abs() < 1e-12, "{state:?}");
        let stress = (trial - 3.0 * SHEAR_MODULUS * creep_strain) / 3.0_f64.sqrt();
        assert!((response.stress[3] / stress - 1.0).abs() < 1e-12);
        // The 14th state variable is the creep strain rate of the increment.
        assert!((state[13] / (creep_strain / 2.0) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn creep_above_a_yield_stress_follows_the_norton_law_of_the_overstress() {
        let law = creeping(steel().hardening.isotropic, CREEP_A, 5.0);
        let mut state = [0.0; 14];
        let input = creep_input(CREEP_STRAIN, Kinematics::Small, &[0.0; 14]);
        let response = law.evaluate(&input, &mut state).unwrap();
        let creep_strain = state[0];
        assert!(creep_strain > 1e-4, "the point creeps: {state:?}");
        let overstress = von_mises(&response.stress) - (YIELD_STRESS + HARDENING * creep_strain);
        let norton = CREEP_A * 2.0 * overstress.powi(5);
        assert!(
            (creep_strain / norton - 1.0).abs() < 1e-6,
            "{creep_strain} against {norton}"
        );
        // ccx takes the rate from the last pass of its iterations, which stop at 1e-4.
        assert!((state[13] / (creep_strain / 2.0) - 1.0).abs() < 1e-4);
    }

    /// A strain that takes steel some 300 above its yield stress.
    const CREEP_STRAIN: [f64; 6] = [0.006, -0.002, 0.0015, 0.005, -0.003, 0.002];

    #[test]
    fn at_small_strains_creep_in_the_finite_strain_form_agrees_with_the_small_strain_form() {
        let strain = [1.2e-3, -0.4e-3, 0.3e-3, 1e-3, -0.6e-3, 0.4e-3];
        let creep = |kinematics| {
            let law = creeping(no_yield_stress(), 1e-10, 5.0);
            let mut state = [0.0; 14];
            let input = creep_input(strain, kinematics, &[0.0; 14]);
            (law.evaluate(&input, &mut state).unwrap(), state)
        };
        let (small, small_state) = creep(Kinematics::Small);
        let (large, large_state) = creep(Kinematics::Large);
        assert!(small_state[0] > 2e-4, "the point creeps: {small_state:?}");
        // The two forms differ by terms of the order of the strain.
        let largest = small.stress.iter().fold(0.0_f64, |m, s| m.max(s.abs()));
        for i in 0..6 {
            assert!(
                (small.stress[i] - large.stress[i]).abs() < 5e-3 * largest,
                "stress {i}: {} and {}",
                small.stress[i],
                large.stress[i]
            );
            for j in 0..6 {
                assert!(
                    (small.tangent[i][j] - large.tangent[i][j]).abs() < 5e-3 * 210_000.0,
                    "tangent {i}{j}: {} and {}",
                    small.tangent[i][j],
                    large.tangent[i][j]
                );
            }
        }
        for i in 0..14 {
            assert!((small_state[i] - large_state[i]).abs() < 5e-3 * small_state[0]);
        }
    }

    #[test]
    fn in_a_static_step_a_creep_material_is_its_plastic_part() {
        for kinematics in [Kinematics::Small, Kinematics::Large] {
            let input = LawInput {
                creep: false,
                ..creep_input(CREEP_STRAIN, kinematics, &[0.0; 14])
            };
            let mut state = [0.0; 14];
            let with_plastic = creeping(steel().hardening.isotropic, CREEP_A, 5.0)
                .evaluate(&input, &mut state)
                .unwrap();
            let mut plastic_state = [0.0; 13];
            let plastic = steel().evaluate(&input, &mut plastic_state).unwrap();
            assert_eq!(with_plastic, plastic);
            assert_eq!(state[..13], plastic_state);
            assert_eq!(state[13], 0.0);

            // Without `*PLASTIC` that is elastic, not a yield stress of zero.
            let law = creeping(no_yield_stress(), CREEP_A, 5.0);
            let mut state = [0.0; 14];
            let elastic = law.evaluate(&input, &mut state).unwrap();
            let trial = LawInput {
                response: Response::Elastic,
                ..input
            };
            assert_eq!(elastic, law.evaluate(&trial, &mut [0.0; 14]).unwrap());
            assert_eq!(state, [0.0; 14]);
        }
    }

    #[test]
    fn the_creep_error_is_the_creep_strain_beyond_what_the_committed_rate_gives() {
        let law = creeping(no_yield_stress(), CREEP_A, 5.0);
        let strain = shear(0.002);
        for kinematics in [Kinematics::Small, Kinematics::Large] {
            let mut first = [0.0; 14];
            let input = creep_input(strain, kinematics, &[0.0; 14]);
            law.evaluate(&input, &mut first).unwrap();
            // Within the 1e-4 at which ccx's iterations for the creep strain stop.
            let error = law.creep_error(&input, &first);
            assert!((error / first[0] - 1.0).abs() < 1e-4, "{error}");

            let mut second = first;
            let input = creep_input(strain, kinematics, &first);
            law.evaluate(&input, &mut second).unwrap();
            let creep_strain = second[0] - first[0];
            assert!(creep_strain > 0.0 && creep_strain < first[0]);
            let expected = (creep_strain - 2.0 * first[13]).abs();
            let error = law.creep_error(&input, &second);
            assert!((error / expected - 1.0).abs() < 1e-3, "{error}");

            let in_static = LawInput {
                creep: false,
                ..input
            };
            let mut state = first;
            law.evaluate(&in_static, &mut state).unwrap();
            assert_eq!(law.creep_error(&in_static, &state), 0.0);
        }
    }

    #[test]
    fn the_small_strain_tangent_is_the_derivative_of_the_stress_when_creeping() {
        for (curve, a, n) in [
            (no_yield_stress(), 1e-6, 1.0),
            (no_yield_stress(), 1e-15, 5.0),
            (steel().hardening.isotropic, CREEP_A, 5.0),
        ] {
            let law = creeping(curve, a, n);
            let input = creep_input(CREEP_STRAIN, Kinematics::Small, &[0.0; 14]);
            let mut state = [0.0; 14];
            law.evaluate(&input, &mut state).unwrap();
            assert!(state[0] > 1e-4, "the point creeps: {state:?}");
            assert_tangent_is_the_stress_derivative(&law, &input, 1e-6);
        }
    }

    /// As for plasticity, ccx's finite-strain tangent of a creeping point is not the exact
    /// derivative of its stress: it is stored symmetric where the derivative is not, and the
    /// yield curve is scaled by the volume ratio without the derivative of that ratio. The
    /// difference is of the order of the von Mises stress against the moduli, whatever the
    /// creep constants.
    #[test]
    fn the_finite_strain_tangent_when_creeping_is_the_stress_derivative_up_to_the_stress() {
        for (curve, a, n, scale) in [
            (no_yield_stress(), 1e-6, 1.0, 1.0),
            (no_yield_stress(), 1e-15, 5.0, 1.0),
            (no_yield_stress(), 1e-10, 5.0, 0.2),
            (no_yield_stress(), 1e-8, 5.0, 0.02),
            (steel().hardening.isotropic, CREEP_A, 5.0, 1.0),
        ] {
            let law = creeping(curve, a, n);
            let strain = CREEP_STRAIN.map(|e| e * scale);
            let input = creep_input(strain, Kinematics::Large, &[0.0; 14]);
            let mut state = [0.0; 14];
            let response = law.evaluate(&input, &mut state).unwrap();
            assert!(state[0] > 5e-5, "the point creeps: {state:?}");
            let tolerance = von_mises(&response.stress) / 250_000.0;
            assert_tangent_is_the_stress_derivative(&law, &input, tolerance);
        }
    }

    fn curve(yield_stress: f64, hardened: f64) -> Vec<HardeningPoint> {
        vec![
            HardeningPoint {
                strain: 0.0,
                stress: yield_stress,
            },
            HardeningPoint {
                strain: 0.1,
                stress: hardened,
            },
        ]
    }

    fn law(isotropic: Vec<HardeningPoint>, kinematic: Vec<HardeningPoint>) -> Plastic {
        Plastic::new(&model::Plastic {
            elastic: IsotropicElastic {
                youngs_modulus: 210_000.0,
                poissons_ratio: 0.3,
            },
            isotropic,
            kinematic,
        })
    }

    /// Steel whose yield surface moves: 800 at first yield, the back stress grows by 800
    /// over 10 % plastic strain.
    fn kinematic_steel() -> Plastic {
        law(Vec::new(), curve(YIELD_STRESS, 1_600.0))
    }

    /// Steel whose yield surface moves as that of [`kinematic_steel`] and grows by 400 over
    /// 10 % plastic strain (`*CYCLIC HARDENING`).
    fn combined_steel() -> Plastic {
        law(curve(YIELD_STRESS, 1_200.0), curve(YIELD_STRESS, 1_600.0))
    }

    /// The state after `strain` from the virgin state.
    fn state_after(law: &Plastic, strain: [f64; 6], kinematics: Kinematics) -> [f64; 13] {
        let mut state = [0.0; 13];
        law.evaluate(&input_in_an_increment(strain, kinematics), &mut state)
            .unwrap();
        state
    }

    #[test]
    fn kinematic_hardening_gives_the_stress_of_isotropic_hardening_in_a_first_yielding() {
        for kinematics in [Kinematics::Small, Kinematics::Large] {
            let input = LawInput {
                committed: Committed {
                    state: &[0.0; 13],
                    ..Committed::VIRGIN
                },
                ..input_in_an_increment(shear(0.02), kinematics)
            };
            let (isotropic, isotropic_state) = evaluate(&input);
            let mut state = [0.0; 13];
            let kinematic = kinematic_steel().evaluate(&input, &mut state).unwrap();
            // The finite-strain form differs by terms of the order of the strain.
            let tolerance = match kinematics {
                Kinematics::Small => 1e-12,
                Kinematics::Large => 1e-2,
            };
            for i in 0..6 {
                let difference = kinematic.stress[i] - isotropic.stress[i];
                assert!(
                    difference.abs() < tolerance * YIELD_STRESS,
                    "{i}: {difference}"
                );
            }
            assert!((state[0] / isotropic_state[0] - 1.0).abs() < tolerance);
        }
    }

    #[test]
    fn under_nlgeom_the_back_stress_follows_the_plastic_flow() {
        let state = state_after(&kinematic_steel(), shear(0.02), Kinematics::Large);
        let (peeq, _) = sheared_past_yield(0.02);
        let back_stress = HARDENING * peeq / 3.0_f64.sqrt();
        // The finite-strain form differs by terms of the order of the strain.
        assert!(
            (state[BACK_STRESS + 3] / back_stress - 1.0).abs() < 0.05,
            "{state:?}"
        );
    }

    /// incplas_lin.f subtracts the growth of the back stress where incplas.f adds it, so
    /// without NLGEOM the yield surface of ccx moves away from the stress. ccx-rs follows.
    #[test]
    fn without_nlgeom_the_back_stress_moves_against_the_plastic_flow_as_in_ccx() {
        let state = state_after(&kinematic_steel(), shear(0.02), Kinematics::Small);
        let (peeq, _) = sheared_past_yield(0.02);
        let back_stress = -HARDENING * peeq / 3.0_f64.sqrt();
        assert!(
            (state[BACK_STRESS + 3] - back_stress).abs() < 1e-9,
            "{state:?}"
        );
    }

    /// The Bauschinger effect: after a reversal the point yields once the stress has dropped
    /// by twice the size of the yield surface, which kinematic hardening leaves at the first
    /// yield stress and combined hardening grows by its isotropic part only.
    #[test]
    fn under_nlgeom_a_point_yields_back_after_twice_the_size_of_its_yield_surface() {
        let shear_stress = |law: &Plastic, gamma: f64, committed: &[f64; 13]| {
            let input = LawInput {
                committed: Committed {
                    state: committed,
                    ..Committed::VIRGIN
                },
                ..input_in_an_increment(shear(gamma), Kinematics::Large)
            };
            let mut state = *committed;
            let response = law.evaluate(&input, &mut state).unwrap();
            (response.stress[3], state[0])
        };
        for (law, isotropic_slope) in [(kinematic_steel(), 0.0), (combined_steel(), 4_000.0)] {
            let loaded = state_after(&law, shear(0.02), Kinematics::Large);
            let (stress, _) = shear_stress(&law, 0.02, &[0.0; 13]);
            let size = (YIELD_STRESS + isotropic_slope * loaded[0]) / 3.0_f64.sqrt();
            let back = |drop: f64| 0.02 - drop * 2.0 * size / SHEAR_MODULUS;
            let (before, peeq_before) = shear_stress(&law, back(0.97), &loaded);
            let (after, peeq_after) = shear_stress(&law, back(1.2), &loaded);
            assert_eq!(peeq_before, loaded[0]);
            assert!(peeq_after > loaded[0] + 1e-4);
            assert!(((stress - before) / (0.97 * 2.0 * size) - 1.0).abs() < 0.02);
            assert!(stress - after < 1.1 * 2.0 * size);
        }
    }

    #[test]
    fn the_small_strain_tangent_of_kinematic_and_combined_hardening_is_the_stress_derivative() {
        let strain = [0.012, -0.004, 0.003, 0.01, -0.006, 0.004];
        for law in [kinematic_steel(), combined_steel()] {
            let virgin = [0.0; 13];
            let yielded = state_after(&law, strain.map(|e| 0.6 * e), Kinematics::Small);
            assert!(yielded[BACK_STRESS + 3].abs() > 1.0, "{yielded:?}");
            for committed in [virgin, yielded] {
                let input = LawInput {
                    committed: Committed {
                        state: &committed,
                        ..Committed::VIRGIN
                    },
                    ..input_in_an_increment(strain, Kinematics::Small)
                };
                let mut state = committed;
                law.evaluate(&input, &mut state).unwrap();
                assert!(
                    state[0] > committed[0] + 1e-3,
                    "the point yields: {state:?}"
                );
                assert_tangent_is_the_stress_derivative(&law, &input, 1e-7);
            }
        }
    }

    /// As with isotropic hardening (see above), ccx's finite-strain tangent of a yielding
    /// point is the derivative of its stress up to terms of the order of the yield stress
    /// against the moduli; the back stress adds nothing to that.
    #[test]
    fn the_finite_strain_tangent_of_kinematic_and_combined_hardening_is_as_close_as_isotropic() {
        let strain = [0.012, -0.004, 0.003, 0.01, -0.006, 0.004];
        for (yield_stress, scale) in [(800.0, 1.0), (8.0, 0.01)] {
            let kinematic = curve(yield_stress, yield_stress + 800.0);
            let isotropic = curve(yield_stress, yield_stress + 400.0);
            for law in [
                law(Vec::new(), kinematic.clone()),
                law(isotropic, kinematic),
            ] {
                let virgin = [0.0; 13];
                let yielded = state_after(&law, strain.map(|e| 0.6 * e * scale), Kinematics::Large);
                assert!(yielded[BACK_STRESS + 3].abs() > 0.01, "{yielded:?}");
                for committed in [virgin, yielded] {
                    let input = LawInput {
                        committed: Committed {
                            state: &committed,
                            ..Committed::VIRGIN
                        },
                        ..input_in_an_increment(strain.map(|e| e * scale), Kinematics::Large)
                    };
                    let mut state = committed;
                    law.evaluate(&input, &mut state).unwrap();
                    assert!(
                        state[0] > committed[0] + 3e-5,
                        "the point yields: {state:?}"
                    );
                    assert_tangent_is_the_stress_derivative(&law, &input, yield_stress / 250_000.0);
                }
            }
        }
    }
}
