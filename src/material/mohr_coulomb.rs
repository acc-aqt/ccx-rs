//! `*MOHR COULOMB` with `*MOHR COULOMB HARDENING` on isotropic `*ELASTIC` (ccx material kind
//! -53, mohrcoulomb.f): the Mohr-Coulomb yield surface `k s1 - s3 = 2 c sqrt(k)` in the
//! principal stresses `s1 >= s2 >= s3`, with a flow rule of the same form in the dilation
//! angle and a cohesion `c` that hardens with the equivalent plastic strain. The stress is
//! returned to the surface in principal stress space: to its plane, to one of the two edges
//! the plane shares with its neighbours, or to the apex.
//!
//! The routine is a small-strain one. Under NLGEOM ccx evaluates it at the logarithmic strain
//! ([`super::logarithmic_total`]).
//!
//! The 7 state variables are ccx's: the equivalent plastic strain and six components of the
//! plastic strain. mohrcoulomb.f reads the plastic strain and writes it back unchanged, so it
//! stays zero: the trial stress of every increment is the elastic stress of the whole strain,
//! and only the cohesion carries the history. That is kept, because it is what ccx computes.

use super::logarithmic::eigen;
use super::plastic::lookup;
use super::{
    ElasticityMatrix, Kinematics, LawFailure, LawInput, MaterialLaw, MaterialResponse, Response,
    cross, dot, logarithmic_total, tensor_shear,
};
use crate::model::{self, HardeningPoint};

/// Voigt index pairs in component order xx, yy, zz, xy, xz, yz.
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

const STATE_VARIABLES: usize = 7;
const PLASTIC_STRAIN: usize = 1;

/// The factor by which a failed return asks to cut the increment back (ccx `pnewdt`).
const CUT_BACK: f64 = 0.25;

/// One yield plane of the surface in principal stress space: its normal (with the friction
/// angle) and the stress its plastic flow (with the dilation angle) takes away per unit of
/// its multiplier.
#[derive(Clone, Copy)]
struct Mechanism {
    normal: [f64; 3],
    return_direction: [f64; 3],
}

pub struct MohrCoulomb {
    youngs_modulus: f64,
    poissons_ratio: f64,
    /// `k = (1 + sin phi) / (1 - sin phi)` of the friction angle.
    friction: f64,
    /// `m = (1 + sin psi) / (1 - sin psi)` of the dilation angle.
    dilation: f64,
    cohesion: Vec<HardeningPoint>,
}

impl MohrCoulomb {
    /// `mohr_coulomb` has a hardening table (the reader checks it).
    pub fn new(mohr_coulomb: &model::MohrCoulomb) -> Self {
        let ratio = |degrees: f64| {
            let sine = degrees.to_radians().sin();
            (1.0 + sine) / (1.0 - sine)
        };
        MohrCoulomb {
            youngs_modulus: mohr_coulomb.elastic.youngs_modulus,
            poissons_ratio: mohr_coulomb.elastic.poissons_ratio,
            friction: ratio(mohr_coulomb.friction_angle),
            dilation: ratio(mohr_coulomb.dilation_angle),
            cohesion: mohr_coulomb.cohesion.clone(),
        }
    }

    /// The cohesion at the equivalent plastic strain `ep` and its slope: linear between the
    /// points of the table, constant before its first and from its last point on.
    fn cohesion(&self, ep: f64) -> (f64, f64) {
        let (cohesion, slope) = lookup(&self.cohesion, ep, 1.0);
        (cohesion, slope.unwrap_or(0.0))
    }

    /// ccx mohrcoulomb.f.
    fn small_strain(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        let hooke = Hooke::new(self.youngs_modulus, self.poissons_ratio);
        let friction = self.friction;
        let ep_start = state[0];
        let elastic = hooke.trial(input, state);

        // The trial principal stresses, largest first, and their axes in the columns of `axes`.
        let [xx, yy, zz, xy, xz, yz] = elastic.stress;
        let (ascending, vectors) = eigen([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]);
        let trial = [ascending[2], ascending[1], ascending[0]];
        let axes = vectors.map(|row| [row[2], row[1], row[0]]);

        let (cohesion, _) = self.cohesion(ep_start);
        let yield_function = friction * trial[0] - trial[2] - 2.0 * cohesion * friction.sqrt();
        if yield_function <= 1e-10
            || input.response == Response::Elastic
            || input.time.increment < 1e-30
        {
            return Ok(elastic);
        }
        let cut_back = || LawFailure::CutBack {
            factor: CUT_BACK,
            response: Box::new(elastic),
        };

        let apex = 2.0 * cohesion * friction.sqrt() / (friction - 1.0);
        let (mechanisms, count) = self.active_mechanisms(&hooke, trial.map(|s| s - apex));
        let active = &mechanisms[..count];
        let Some(flow) = self.multipliers(active, trial, ep_start) else {
            return Err(cut_back());
        };
        let principal = returned(active, trial, &flow.multipliers);
        let Some(principal_tangent) =
            self.principal_tangent(&hooke, active, flow.cohesion_slope, trial, principal)
        else {
            return Err(cut_back());
        };

        state[0] = flow.ep;
        Ok(in_global_axes(&axes, principal, &principal_tangent))
    }

    /// The planes the trial stress returns to: the plane it lies beyond (sector I) alone, with
    /// one of its neighbours II and VI (an edge) or with both (the apex). `from_apex` is the
    /// trial principal stress relative to the apex.
    fn active_mechanisms(&self, hooke: &Hooke, from_apex: [f64; 3]) -> ([Mechanism; 3], usize) {
        let (friction, dilation) = (self.friction, self.dilation);
        let mechanism = |normal: [f64; 3], flow: [f64; 3]| Mechanism {
            normal,
            return_direction: hooke.stress(flow),
        };
        let plane = mechanism([friction, 0.0, -1.0], [dilation, 0.0, -1.0]);
        let second = mechanism([0.0, friction, -1.0], [0.0, dilation, -1.0]);
        let sixth = mechanism([friction, -1.0, 0.0], [dilation, -1.0, 0.0]);
        let (s1, s2, s6) = (
            plane.return_direction,
            second.return_direction,
            sixth.return_direction,
        );

        // Where the trial stress lies relative to the planes that separate the returns to the
        // plane, to its edges (along `r1` with sector II, along `r6` with sector VI) and to
        // the apex.
        let r1 = [1.0, 1.0, friction];
        let r6 = [1.0, friction, friction];
        let beyond_second = dot(cross(s1, r1), from_apex);
        let beyond_sixth = dot(cross(s1, r6), from_apex);
        if beyond_second >= 0.0 && beyond_sixth <= 0.0 {
            ([plane, second, sixth], 1)
        } else if beyond_second <= 0.0 && dot(cross(s1, s2), from_apex) <= 0.0 {
            ([plane, second, sixth], 2)
        } else if beyond_sixth >= 0.0 && dot(cross(s6, s1), from_apex) <= 0.0 {
            ([plane, sixth, second], 2)
        } else {
            ([plane, second, sixth], 3)
        }
    }

    /// `2 sqrt(k)`, the factor of the cohesion in the yield function.
    fn cohesion_factor(&self) -> f64 {
        2.0 * self.friction.sqrt()
    }

    /// The equivalent plastic strain per unit of a multiplier.
    fn strain_factor(&self) -> f64 {
        (2.0 * (self.dilation * self.dilation + 1.0) / 3.0).sqrt()
    }

    /// The plastic multipliers of the `active` planes, by Newton iterations from zero with
    /// ccx's stop test: the correction that passes it is not applied. `None` where ccx asks
    /// for a smaller increment.
    fn multipliers(&self, active: &[Mechanism], trial: [f64; 3], ep_start: f64) -> Option<Flow> {
        let n = active.len();
        let (dk, dm) = (self.cohesion_factor(), self.strain_factor());
        let mut dlambda = [0.0; 3];
        let mut iterations = 0;
        let (ep, cohesion_slope) = loop {
            iterations += 1;
            let ep = ep_start + dm * (dlambda[0] + dlambda[1] + dlambda[2]);
            let (cohesion, cohesion_slope) = self.cohesion(ep);
            let principal = returned(active, trial, &dlambda);
            let residual: [f64; 3] = std::array::from_fn(|i| match active.get(i) {
                Some(mechanism) => dot(mechanism.normal, principal) - dk * cohesion,
                None => 0.0,
            });
            let jacobian = padded(n, |i, j| {
                -dot(active[i].normal, active[j].return_direction) - dk * dm * cohesion_slope
            });
            let (adjugate, det) = adjugate(&jacobian);
            if n == 3 && det.abs() < 1e-30 {
                return None;
            }
            let ddlambda: [f64; 3] = std::array::from_fn(|i| -dot(adjugate[i], residual) / det);
            if (0..n).all(|i| ddlambda[i].abs() < 1e-10 || ddlambda[i].abs() < 1e-4 * dlambda[i]) {
                break (ep, cohesion_slope);
            }
            for i in 0..n {
                dlambda[i] += ddlambda[i];
            }
            if iterations > 15 || dlambda[..n].iter().any(|&dl| dl <= -1e-10) {
                return None;
            }
        };
        for dl in &mut dlambda[..n] {
            *dl = dl.max(0.0);
        }
        Some(Flow {
            multipliers: dlambda,
            ep,
            cohesion_slope,
        })
    }

    /// The tangent in the principal axes: the normal block from the consistency of the
    /// `active` planes, the shear terms from the rotation of the axes between the `trial` and
    /// the returned `principal` stress. `None` where ccx asks for a smaller increment.
    fn principal_tangent(
        &self,
        hooke: &Hooke,
        active: &[Mechanism],
        cohesion_slope: f64,
        trial: [f64; 3],
        principal: [f64; 3],
    ) -> Option<ElasticityMatrix> {
        let n = active.len();
        let (dk, dm) = (self.cohesion_factor(), self.strain_factor());
        let consistency = padded(n, |i, j| {
            dot(active[i].normal, active[j].return_direction) + dk * dm * cohesion_slope
        });
        let (mut adjugate, det) = adjugate(&consistency);
        if n == 3 && det.abs() < 1e-30 {
            return None;
        }
        if n == 3 {
            // mohrcoulomb.f inverts the matrix of the apex with the wrong sign in b(1,3) and
            // b(3,1), so its tangent there is not the derivative of its stress; the
            // iterations of an increment follow from it.
            adjugate[0][2] = -adjugate[0][2];
            adjugate[2][0] = -adjugate[2][0];
        }
        let mut tangent = [[0.0; 6]; 6];
        for (p, row) in tangent.iter_mut().enumerate().take(3) {
            for (q, entry) in row.iter_mut().enumerate().take(3) {
                *entry = hooke.lame;
                for (i, flowing) in active.iter().enumerate() {
                    for (j, yielding) in active.iter().enumerate() {
                        *entry -= adjugate[i][j] / det
                            * flowing.return_direction[p]
                            * hooke.stress(yielding.normal)[q];
                    }
                }
            }
            row[p] += hooke.twice_shear;
        }
        for (shear, &(p, q)) in PAIRS.iter().enumerate().skip(3) {
            tangent[shear][shear] =
                (principal[p] - principal[q]) / (trial[p] - trial[q]) * hooke.shear;
        }
        Some(tangent)
    }
}

/// Isotropic elasticity by its Lamé constants (ccx `al`, `um`, `um2`).
struct Hooke {
    lame: f64,
    shear: f64,
    twice_shear: f64,
}

impl Hooke {
    fn new(youngs_modulus: f64, poissons_ratio: f64) -> Self {
        let twice_shear = youngs_modulus / (1.0 + poissons_ratio);
        Hooke {
            lame: twice_shear * poissons_ratio / (1.0 - 2.0 * poissons_ratio),
            shear: twice_shear / 2.0,
            twice_shear,
        }
    }

    /// The principal stress of a principal strain.
    fn stress(&self, strain: [f64; 3]) -> [f64; 3] {
        strain
            .map(|value| self.twice_shear * value + self.lame * (strain[0] + strain[1] + strain[2]))
    }

    /// The elastic response to the strain of `input` less the plastic strain in `state`.
    fn trial(&self, input: &LawInput<'_>, state: &[f64]) -> MaterialResponse {
        let strain = tensor_shear(&input.strain);
        let elastic: [f64; 6] = std::array::from_fn(|i| strain[i] - state[PLASTIC_STRAIN + i]);
        let trace = elastic[0] + elastic[1] + elastic[2];
        let stress: [f64; 6] = std::array::from_fn(|i| {
            self.twice_shear * elastic[i] + if i < 3 { self.lame * trace } else { 0.0 }
        });
        let mut tangent = [[0.0; 6]; 6];
        for i in 0..3 {
            tangent[i][..3].fill(self.lame);
            tangent[i][i] = self.lame + self.twice_shear;
            tangent[i + 3][i + 3] = self.shear;
        }
        MaterialResponse { stress, tangent }
    }
}

/// What the return to the surface found: the multipliers of the active planes, the equivalent
/// plastic strain at the end of the increment and the slope of the cohesion there.
struct Flow {
    multipliers: [f64; 3],
    ep: f64,
    cohesion_slope: f64,
}

/// The `trial` principal stress less what the `multipliers` of the `active` planes take away.
fn returned(active: &[Mechanism], trial: [f64; 3], multipliers: &[f64; 3]) -> [f64; 3] {
    std::array::from_fn(|p| {
        active
            .iter()
            .zip(multipliers)
            .fold(trial[p], |s, (m, dl)| s - dl * m.return_direction[p])
    })
}

/// A principal stress and its tangent in the principal `axes` (in the columns) as the
/// response in global axes.
fn in_global_axes(
    axes: &[[f64; 3]; 3],
    principal: [f64; 3],
    principal_tangent: &ElasticityMatrix,
) -> MaterialResponse {
    // `t` takes a global strain (engineering shear) to the principal axes, its transpose a
    // principal stress to the global axes.
    let z = axes;
    let t: [[f64; 6]; 6] = std::array::from_fn(|row| {
        let (p, q) = PAIRS[row];
        std::array::from_fn(|column| {
            let (i, j) = PAIRS[column];
            match (p == q, i == j) {
                (true, _) => z[i][p] * z[j][p],
                (false, true) => 2.0 * z[i][p] * z[i][q],
                (false, false) => z[i][p] * z[j][q] + z[i][q] * z[j][p],
            }
        })
    });
    let stress = std::array::from_fn(|i| (0..3).map(|p| t[p][i] * principal[p]).sum());
    let half_rotated: [[f64; 6]; 6] = std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..6).map(|k| principal_tangent[i][k] * t[k][j]).sum())
    });
    let rotated: [[f64; 6]; 6] = std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..6).map(|k| t[k][i] * half_rotated[k][j]).sum())
    });
    // ccx keeps the symmetric part: with a dilation angle other than the friction angle
    // the derivative of the stress is not symmetric.
    let tangent: ElasticityMatrix = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                rotated[i][i]
            } else {
                (rotated[i][j] + rotated[j][i]) / 2.0
            }
        })
    });
    MaterialResponse { stress, tangent }
}
impl MaterialLaw for MohrCoulomb {
    fn state_variables(&self) -> usize {
        STATE_VARIABLES
    }

    /// ccx mechmodel.f: mohrcoulomb.f itself without NLGEOM (and in the linear first
    /// iteration of an increment, which ccx runs with NLGEOM switched off), under NLGEOM at
    /// the logarithmic strain.
    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        match input.kinematics {
            Kinematics::Small => self.small_strain(input, state),
            Kinematics::Large => logarithmic_total::evaluate(&SmallStrain(self), input, state),
        }
    }
}

/// The small-strain routine as a law of its own, for [`logarithmic_total`].
struct SmallStrain<'a>(&'a MohrCoulomb);

impl MaterialLaw for SmallStrain<'_> {
    fn state_variables(&self) -> usize {
        STATE_VARIABLES
    }

    fn evaluate(
        &self,
        input: &LawInput<'_>,
        state: &mut [f64],
    ) -> Result<MaterialResponse, LawFailure> {
        self.0.small_strain(input, state)
    }
}

/// The 3x3 matrix with `entry(i, j)` in its leading `n` rows and columns and the unit matrix
/// in the rest, so that its determinant and the leading block of its adjugate are those of
/// the `n` x `n` matrix.
fn padded(n: usize, entry: impl Fn(usize, usize) -> f64) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| match (i < n && j < n, i == j) {
            (true, _) => entry(i, j),
            (false, true) => 1.0,
            (false, false) => 0.0,
        })
    })
}

/// The adjugate and the determinant of `a`: its inverse is the adjugate over the determinant.
/// ccx divides without looking at the determinant, except at the apex.
fn adjugate(a: &[[f64; 3]; 3]) -> ([[f64; 3]; 3], f64) {
    let cofactor = |i: usize, j: usize| {
        let (r1, r2) = ((i + 1) % 3, (i + 2) % 3);
        let (c1, c2) = ((j + 1) % 3, (j + 2) % 3);
        a[r1][c1] * a[r2][c2] - a[r1][c2] * a[r2][c1]
    };
    let det = a[0][0] * cofactor(0, 0) + a[0][1] * cofactor(0, 1) + a[0][2] * cofactor(0, 2);
    (
        std::array::from_fn(|i| std::array::from_fn(|j| cofactor(j, i))),
        det,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::tangent_check::{
        assert_tangent_is_the_stress_derivative, input_at, stress_derivative,
    };
    use crate::material::{Committed, Time};
    use crate::model::IsotropicElastic;

    const E: f64 = 21_000.0;
    const NU: f64 = 0.26;
    const COHESION: f64 = 10.0;
    /// Slope of the cohesion against the equivalent plastic strain.
    const HARDENING: f64 = 90.0;

    fn soil(friction_angle: f64, dilation_angle: f64, hardening: f64) -> MohrCoulomb {
        MohrCoulomb::new(&model::MohrCoulomb {
            elastic: IsotropicElastic {
                youngs_modulus: E,
                poissons_ratio: NU,
            },
            friction_angle,
            dilation_angle,
            cohesion: vec![
                HardeningPoint {
                    strain: 0.0,
                    stress: COHESION,
                },
                HardeningPoint {
                    strain: 1.0,
                    stress: COHESION + hardening,
                },
            ],
        })
    }

    fn ratio(degrees: f64) -> f64 {
        let sine = degrees.to_radians().sin();
        (1.0 + sine) / (1.0 - sine)
    }

    const VIRGIN_STATE: [f64; STATE_VARIABLES] = [0.0; STATE_VARIABLES];

    fn input_in_an_increment(strain: [f64; 6], kinematics: Kinematics) -> LawInput<'static> {
        LawInput {
            time: Time {
                step: 1.0,
                total: 1.0,
                increment: 1.0,
            },
            committed: Committed {
                state: &VIRGIN_STATE,
                ..Committed::VIRGIN
            },
            ..input_at(strain, kinematics)
        }
    }

    fn evaluate(law: &MohrCoulomb, input: &LawInput<'_>) -> (MaterialResponse, Vec<f64>) {
        let mut state = input.committed.state.to_vec();
        let response = law.evaluate(input, &mut state).unwrap();
        (response, state)
    }

    fn stretches(strain: [f64; 3]) -> LawInput<'static> {
        let [x, y, z] = strain;
        input_in_an_increment([x, y, z, 0.0, 0.0, 0.0], Kinematics::Small)
    }

    /// Hooke's law on principal values.
    fn hooke(strain: [f64; 3]) -> [f64; 3] {
        let mu = E / (2.0 * (1.0 + NU));
        let lambda = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU));
        strain.map(|e| 2.0 * mu * e + lambda * (strain[0] + strain[1] + strain[2]))
    }

    /// The plastic strain of a response to principal strains: what Hooke's law does not
    /// explain of the strain.
    fn plastic_strain(strain: [f64; 3], stress: &[f64; 6]) -> [f64; 3] {
        std::array::from_fn(|i| {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            strain[i] - (stress[i] - NU * (stress[j] + stress[k])) / E
        })
    }

    fn equivalent(plastic: [f64; 3]) -> f64 {
        (2.0 / 3.0 * plastic.iter().map(|e| e * e).sum::<f64>()).sqrt()
    }

    /// Stretches whose trial stress lies beyond the plane of the surface, away from its edges.
    const PLANE: [f64; 3] = [1e-3, -1e-3, -4e-3];

    fn assert_close(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} is not {expected}"
        );
    }

    #[test]
    fn below_yield_the_stress_is_hookes_law_and_the_state_stays_zero() {
        let strain = [2e-4, 1e-4, -1e-4];
        let (response, state) = evaluate(&soil(10.0, 10.0, HARDENING), &stretches(strain));
        for (actual, expected) in response.stress.iter().zip(hooke(strain)) {
            assert_close(*actual, expected, 1e-12);
        }
        assert_eq!(state, VIRGIN_STATE);
    }

    #[test]
    fn past_yield_the_stress_returns_to_the_hardened_yield_plane_along_the_flow_rule() {
        let (k, m) = (ratio(20.0), ratio(5.0));
        let strain = PLANE;
        let (response, state) = evaluate(&soil(20.0, 5.0, HARDENING), &stretches(strain));
        let [s1, s2, s3, ..] = response.stress;
        assert!(s1 > s2 && s2 > s3, "{:?}", response.stress);

        let plastic = plastic_strain(strain, &response.stress);
        // The flow rule of the plane: (m, 0, -1) times the multiplier.
        assert!(plastic[2] < -1e-4, "{plastic:?}");
        assert_close(plastic[0], -m * plastic[2], 1e-12);
        assert_close(plastic[1], 0.0, 1e-12);
        assert_close(state[0], equivalent(plastic), 1e-12);
        let cohesion = COHESION + HARDENING * state[0];
        assert_close(k * s1 - s3, 2.0 * cohesion * k.sqrt(), 1e-9);
    }

    /// On an edge two planes flow, `(m, 0, -1)` and `(0, m, -1)` or `(m, -1, 0)` times their
    /// multipliers, and ccx adds the equivalent plastic strains of the two flows, which is
    /// more than the equivalent strain of their sum.
    #[test]
    fn two_equal_large_principal_stresses_are_kept_equal_on_the_edge_of_the_surface() {
        let (k, m) = (ratio(20.0), ratio(5.0));
        // The two largest trial stresses nearly equal: the plane alone would return the
        // largest below the middle one.
        let strain = [1e-3, 0.999e-3, -3e-3];
        let (response, state) = evaluate(&soil(20.0, 5.0, HARDENING), &stretches(strain));
        let [s1, s2, s3, ..] = response.stress;
        assert_close(s1, s2, 1e-9);
        let cohesion = COHESION + HARDENING * state[0];
        assert_close(k * s1 - s3, 2.0 * cohesion * k.sqrt(), 1e-9);
        let plastic = plastic_strain(strain, &response.stress);
        let multipliers = -plastic[2];
        assert_close(plastic[0] + plastic[1], m * multipliers, 1e-12);
        assert_close(state[0], equivalent([m, 0.0, -1.0]) * multipliers, 1e-12);
    }

    #[test]
    fn two_equal_small_principal_stresses_are_kept_equal_on_the_other_edge() {
        let (k, m) = (ratio(20.0), ratio(5.0));
        let strain = [3e-3, -1e-3, -1.001e-3];
        let (response, state) = evaluate(&soil(20.0, 5.0, HARDENING), &stretches(strain));
        let [s1, s2, s3, ..] = response.stress;
        assert_close(s2, s3, 1e-9);
        let cohesion = COHESION + HARDENING * state[0];
        assert_close(k * s1 - s3, 2.0 * cohesion * k.sqrt(), 1e-9);
        let plastic = plastic_strain(strain, &response.stress);
        let multipliers = plastic[0] / m;
        assert_close(plastic[1] + plastic[2], -multipliers, 1e-12);
        assert_close(state[0], equivalent([m, 0.0, -1.0]) * multipliers, 1e-12);
    }

    #[test]
    fn a_trial_stress_beyond_the_apex_returns_to_the_apex() {
        let (k, m) = (ratio(20.0), ratio(5.0));
        // The strain of the stress at the apex plus the flows of the plane and of its two
        // neighbours.
        let apex = 2.0 * COHESION * k.sqrt() / (k - 1.0);
        let at_apex = apex * (1.0 - 2.0 * NU) / E;
        let flows = [2.0 * m, m - 1.0, -2.0].map(|flow| flow * 1e-3);
        let strain = flows.map(|flow| at_apex + flow);
        let (response, state) = evaluate(&soil(20.0, 5.0, HARDENING), &stretches(strain));
        assert!(state[0] > 1e-3, "{state:?}");
        let hardened = 2.0 * (COHESION + HARDENING * state[0]) * k.sqrt() / (k - 1.0);
        for stress in &response.stress[..3] {
            assert_close(*stress, hardened, 1e-9);
        }
    }

    #[test]
    fn the_axes_of_the_strain_do_not_matter() {
        // The stretches of the plane test along axes turned by 45 degrees about z: the stress
        // is the turned stress.
        let law = soil(20.0, 5.0, HARDENING);
        let (aligned, aligned_state) = evaluate(&law, &stretches(PLANE));
        let turned = input_in_an_increment([0.0, 0.0, -4e-3, 2e-3, 0.0, 0.0], Kinematics::Small);
        let (response, state) = evaluate(&law, &turned);
        let [s1, s2, s3, ..] = aligned.stress;
        let expected = [
            (s1 + s2) / 2.0,
            (s1 + s2) / 2.0,
            s3,
            (s1 - s2) / 2.0,
            0.0,
            0.0,
        ];
        for (actual, expected) in response.stress.iter().zip(expected) {
            assert_close(*actual, expected, 1e-9);
        }
        assert_close(state[0], aligned_state[0], 1e-12);
    }

    #[test]
    fn the_plastic_strain_is_never_stored_as_in_ccx() {
        let (_, state) = evaluate(&soil(20.0, 5.0, HARDENING), &stretches(PLANE));
        assert!(state[0] > 0.0);
        assert_eq!(state[PLASTIC_STRAIN..], [0.0; 6]);
    }

    #[test]
    fn the_cohesion_hardens_from_the_committed_equivalent_plastic_strain() {
        let k = ratio(20.0);
        let mut committed = VIRGIN_STATE;
        committed[0] = 0.1;
        let input = LawInput {
            committed: Committed {
                state: &committed,
                ..Committed::VIRGIN
            },
            ..stretches(PLANE)
        };
        let (response, state) = evaluate(&soil(20.0, 5.0, HARDENING), &input);
        assert!(state[0] > 0.1 + 1e-4, "{state:?}");
        let cohesion = COHESION + HARDENING * state[0];
        let [s1, _, s3, ..] = response.stress;
        assert_close(k * s1 - s3, 2.0 * cohesion * k.sqrt(), 1e-9);
    }

    #[test]
    fn the_elastic_response_past_yield_is_hookes_law_and_keeps_the_state() {
        let strain = PLANE;
        let law = soil(20.0, 5.0, HARDENING);
        let elastic = LawInput {
            response: Response::Elastic,
            ..stretches(strain)
        };
        let outside_an_increment = LawInput {
            time: Time::default(),
            ..stretches(strain)
        };
        for input in [elastic, outside_an_increment] {
            let (response, state) = evaluate(&law, &input);
            for (actual, expected) in response.stress.iter().zip(hooke(strain)) {
                assert_close(*actual, expected, 1e-12);
            }
            assert_close(response.tangent[3][3], E / (2.0 * (1.0 + NU)), 1e-9);
            assert_eq!(state, VIRGIN_STATE);
        }
    }

    #[test]
    fn a_cohesion_that_softens_faster_than_the_return_asks_for_a_cutback() {
        let strain = PLANE;
        let input = stretches(strain);
        let mut state = VIRGIN_STATE;
        let failure = soil(20.0, 5.0, -1e6)
            .evaluate(&input, &mut state)
            .unwrap_err();
        let LawFailure::CutBack { factor, response } = failure else {
            panic!("{failure:?}");
        };
        assert_eq!(factor, 0.25);
        // Meanwhile the point contributes its elastic trial stress and tangent.
        for (actual, expected) in response.stress.iter().zip(hooke(strain)) {
            assert_close(*actual, expected, 1e-12);
        }
        assert_close(response.tangent[3][3], E / (2.0 * (1.0 + NU)), 1e-9);
    }

    /// A strain with no axis in common with the global ones, past yield on the plane.
    const GENERAL: [f64; 6] = [1e-3, -1e-3, -4e-3, 1.5e-3, -1e-3, 5e-4];

    #[test]
    fn with_associated_flow_the_tangent_is_the_derivative_of_the_stress() {
        let law = soil(10.0, 10.0, HARDENING);
        let input = input_in_an_increment(GENERAL, Kinematics::Small);
        let (_, state) = evaluate(&law, &input);
        assert!(state[0] > 1e-4, "the point yields: {}", state[0]);
        assert_tangent_is_the_stress_derivative(&law, &input, 1e-6);
    }

    #[test]
    fn on_an_edge_with_associated_flow_the_tangent_is_the_derivative_of_the_stress() {
        let law = soil(10.0, 10.0, HARDENING);
        let input = input_in_an_increment(
            [3e-3, -1e-3, -1.05e-3, 1e-5, -2e-5, 1e-5],
            Kinematics::Small,
        );
        assert_tangent_is_the_stress_derivative(&law, &input, 1e-6);
    }

    /// With a dilation angle other than the friction angle the derivative of the stress is
    /// not symmetric, and ccx's tangent is its symmetric part.
    #[test]
    fn with_non_associated_flow_the_tangent_is_the_symmetric_part_of_the_derivative() {
        let law = soil(20.0, 0.0, HARDENING);
        let input = input_in_an_increment(GENERAL, Kinematics::Small);
        let (response, _) = evaluate(&law, &input);
        let derivative = stress_derivative(&law, &input);
        let mut asymmetry: f64 = 0.0;
        for row in 0..6 {
            for column in 0..6 {
                let symmetric = (derivative[row][column] + derivative[column][row]) / 2.0;
                assert_close(response.tangent[row][column], symmetric, 1e-6 * E);
                asymmetry = asymmetry.max((derivative[row][column] - symmetric).abs());
            }
        }
        assert!(asymmetry > 1e-2 * E, "{asymmetry}");
    }

    #[test]
    fn under_nlgeom_at_small_strains_the_law_agrees_with_its_small_strain_form() {
        let strain = GENERAL.map(|e| e * 1e-2);
        let soft = |kinematics| {
            let law = MohrCoulomb {
                cohesion: vec![HardeningPoint {
                    strain: 0.0,
                    stress: 1e-3,
                }],
                ..soil(20.0, 5.0, HARDENING)
            };
            evaluate(&law, &input_in_an_increment(strain, kinematics))
        };
        let (small, small_state) = soft(Kinematics::Small);
        let (large, large_state) = soft(Kinematics::Large);
        assert!(small_state[0] > 1e-6, "the point yields: {small_state:?}");
        assert_close(large_state[0], small_state[0], 1e-3 * small_state[0]);
        let scale = small.stress.iter().fold(0.0_f64, |m, s| m.max(s.abs()));
        for (large, small) in large.stress.iter().zip(small.stress) {
            assert_close(*large, small, 1e-3 * scale);
        }
    }
}
