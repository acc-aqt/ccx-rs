//! ccx's equilibrium check after each Newton iteration (checkconvergence.c, static
//! mechanical path, with the creep criterion of `*VISCO`) and the step-level norms it keeps
//! (nonlingeo.c).

use crate::model::{ContactFormulation, Controls};

/// What the check decides after an iteration.
#[derive(Debug, Clone, PartialEq)]
pub enum Verdict {
    /// Keep iterating.
    Continue,
    Converged,
    /// ccx reattempts the increment with its size times `factor`.
    CutBack {
        reason: &'static str,
        factor: f64,
    },
    /// ccx stops the run with this message.
    Stop(&'static str),
}

/// What the contact elements did in an iteration (ccx `iflagact`, `ne - neold`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactChange {
    /// Their number changed by more than ccx's tolerance when they were made anew.
    pub significant: bool,
    /// Their number less the number before they were last made anew.
    pub difference: i64,
}

/// Where a step with fixed increments (DIRECT) and surface-to-surface contact stops: ccx
/// has no limit of iterations there and iterates on.
pub const CONTACT_ITERATION_LIMIT_DIRECT: &str = "the limit of 60 iterations with \
    surface-to-surface contact is reached in a DIRECT step";

/// ccx `itf2f`: the iteration in which an increment with surface-to-surface contact is
/// reattempted.
const CONTACT_ITERATION_LIMIT_AT: usize = 60;

/// ccx `kscalemax`: what the contact stiffness is divided by in a reattempt.
const CONTACT_SOFTENING: f64 = 100.0;

/// The norms ccx carries through a step: residual history (`ram`), time-averaged force
/// (`qam`) and largest correction of the attempt (`uam`). The residual history and the
/// averaged force are step-level: they carry over increments and attempts.
#[derive(Debug)]
pub struct Convergence {
    controls: Controls,
    direct: bool,
    /// In a `*VISCO` step: the largest creep strain error an increment may have (`cetol`).
    creep_tolerance: Option<f64>,
    /// Largest residual of the last three iterations, newest first.
    residuals: [f64; 3],
    averaged_force: f64,
    averaged_force_at_attempt: f64,
    /// Converged increments whose forces were not zero (`jnz`).
    nonzero_increments: usize,
    largest_correction: f64,
    /// The formulation of the contact pairs of the model, if it has any. ccx's rules for
    /// surface-to-surface contact replace those of a step without contact; node-to-surface
    /// contact keeps them, and a change of the number of contact elements raises the limits
    /// `i0`, `ir` and `ic` for the rest of the attempt.
    contact: Option<ContactFormulation>,
    /// With contact, of the last three iterations, newest first: the sum of the largest
    /// residual and the one before it (ccx `ram[4]`), and the change of the number of contact
    /// elements as ccx truncates it (`(ITG)ram[5]`).
    residual_pairs: [f64; 3],
    count_changes: [i64; 3],
    /// Reattempts of the current increment (`icutb`).
    reattempts: usize,
    /// The contact stiffness is divided by ccx's factor (`kscale > 1`).
    softened: bool,
    /// `i0`, `ir` and `ic` as the step has them (ccx `i0ref`, `irref`, `icref`).
    reference_limits: (usize, usize, usize),
}

impl Convergence {
    /// At the start of a step; `previous_force` is the average force of the previous
    /// nonlinear step's last iteration (ccx `qaold`), 0 if none. `creep_tolerance` is the
    /// `CETOL` of a `*VISCO` step. `contact` is the formulation of the contact pairs of the
    /// model, if it has any.
    pub fn new(
        controls: Controls,
        direct: bool,
        previous_force: f64,
        creep_tolerance: Option<f64>,
        contact: Option<ContactFormulation>,
    ) -> Self {
        let averaged_force = [controls.qau, controls.qa0, previous_force]
            .into_iter()
            .find(|&q| q > 1e-10)
            .unwrap_or(1e-2);
        Convergence {
            controls,
            direct,
            creep_tolerance,
            residuals: [0.0; 3],
            averaged_force,
            averaged_force_at_attempt: averaged_force,
            nonzero_increments: 0,
            largest_correction: 0.0,
            contact,
            residual_pairs: [0.0; 3],
            count_changes: [0; 3],
            reattempts: 0,
            softened: false,
            reference_limits: (controls.i0, controls.ir, controls.ic),
        }
    }

    fn surface_to_surface(&self) -> bool {
        self.contact == Some(ContactFormulation::SurfaceToSurface)
    }

    fn node_to_surface(&self) -> bool {
        self.contact == Some(ContactFormulation::NodeToSurface)
    }

    /// After an attempt that is cut back: the time-averaged force goes back to its value at
    /// the start of the attempt (ccx `qam = qamold`). With surface-to-surface contact the
    /// reattempt starts with
    /// the contact stiffness divided by ccx's factor.
    pub fn cut_back(&mut self) {
        self.averaged_force = self.averaged_force_at_attempt;
        self.reattempts += 1;
        self.softened = self.surface_to_surface();
    }

    /// What the contact stiffness is divided by (ccx `kscale`): 100 from a reattempt of an
    /// increment until its iterations converge, 1 otherwise.
    pub fn contact_softening(&self) -> f64 {
        if self.softened {
            CONTACT_SOFTENING
        } else {
            1.0
        }
    }

    /// The factor on the increment size of a reattempt after divergence or too many
    /// iterations: with surface-to-surface contact the first reattempt of an increment keeps
    /// the size and only softens the contact.
    fn reattempt_factor(&self, factor: f64) -> f64 {
        if self.surface_to_surface() && self.reattempts == 0 {
            1.0
        } else {
            factor
        }
    }

    /// At the start of an attempt of an increment, with the largest predicted change of a
    /// free DOF.
    pub fn start_attempt(&mut self, prediction: f64) {
        self.averaged_force_at_attempt = self.averaged_force;
        self.largest_correction = prediction;
        (self.controls.i0, self.controls.ir, self.controls.ic) = self.reference_limits;
    }

    /// After iteration `iteration` (from 1): the largest residual over the free DOFs, the
    /// largest correction of a free DOF, the average element force, the largest creep
    /// strain error of a point (ccx `qa[3]`), and with a contact pair what the contact
    /// elements did.
    pub fn check(
        &mut self,
        iteration: usize,
        residual: f64,
        correction: f64,
        average_force: f64,
        creep_error: f64,
        contact: Option<ContactChange>,
    ) -> Verdict {
        let contact_changed = contact.is_some_and(|change| change.significant);
        if self.node_to_surface() && contact_changed {
            // ccx checkconvergence.c: the checks for divergence and for slow convergence
            // start anew, and the increment may take one iteration more.
            let limits = &mut self.controls;
            limits.i0 = limits.i0.max(iteration + 4);
            limits.ir = limits.ir.max(iteration + 8);
            limits.ic += 1;
        }
        let c = self.controls;
        if let Some(change) = contact {
            let [pair, pair1, _] = self.residual_pairs;
            self.residual_pairs = [residual + self.residuals[0], pair, pair1];
            let [count, count1, _] = self.count_changes;
            // ccx stores the change plus a half in a double and casts it to an integer.
            let truncated = (change.difference as f64 + 0.5) as i64;
            self.count_changes = [truncated, count, count1];
        }
        self.largest_correction = self.largest_correction.max(correction);
        if c.qau < 1e-10 {
            self.averaged_force = if average_force > c.ea * self.averaged_force {
                let n = self.nonzero_increments as f64;
                (self.averaged_force_at_attempt * n + average_force) / (n + 1.0)
            } else {
                self.averaged_force_at_attempt
            };
        }
        let [_, older, _] = self.residuals;
        let ram = if residual < 1e-6 { 0.0 } else { residual };
        self.residuals = [ram, self.residuals[0], older];
        let qam = self.averaged_force;
        let uam = self.largest_correction;
        let (c1, c2) = if average_force > c.ea * qam {
            (if iteration <= c.ip { c.ran } else { c.rap }, c.can)
        } else {
            (c.ea, c.cae)
        };
        let [ram, ram1, _] = self.residuals;
        if ram1 < self.residuals[2] {
            self.residuals[2] = ram1;
        }
        let ram2 = self.residuals[2];
        let cam = correction;
        // In a `*VISCO` step the creep strain error, if it is beyond the tolerance.
        let creep_excess = self
            .creep_tolerance
            .filter(|&tolerance| creep_error > tolerance)
            .map(|tolerance| creep_error / tolerance);
        let converged = iteration > 1
            && !contact_changed
            && creep_excess.is_none()
            && ram <= c1 * qam
            && (cam <= c2 * uam
                || ram * cam < c2 * uam * ram2
                || ram <= c.ral * qam
                || average_force <= c.ea * qam
                || cam < 1e-8);
        if converged {
            if !self.softened {
                return Verdict::Converged;
            }
            // ccx: iterations that converged on the softened contact go on with the contact
            // stiffness restored.
            self.softened = false;
        }
        if iteration > c.ic && !self.surface_to_surface() {
            return Verdict::Stop("too many iterations needed");
        }
        if iteration >= c.i0 || ram.abs() > 1e20 || cam.abs() > 1e20 {
            let diverging = ram1 > ram2 && ram > ram2 && ram > c1 * qam;
            if self.surface_to_surface() {
                // With contact a growing residual alone is no divergence: the residual has
                // to be huge, or the number of contact elements has to go up and down with
                // the same residuals again and again.
                let [count, count1, count2] = self.count_changes;
                let [pair, pair1, pair2] = self.residual_pairs;
                let near = |other: f64| pair > 0.98 * other && pair < 1.02 * other;
                let repetitive = count * count1 < 0 && count1 * count2 < 0;
                let allowed = ram > 1e9 || (repetitive && near(pair1) && near(pair2));
                // Where the number of contact elements is stable and the corrections are
                // small, ccx removes contact elements at random (`ialeatoric`) and iterates
                // on; here the increment is reattempted.
                let stuck = !contact_changed && cam <= c2 * uam;
                if diverging && (allowed || stuck) {
                    if self.direct {
                        return Verdict::Stop("the increment diverged");
                    }
                    return Verdict::CutBack {
                        reason: if allowed {
                            "divergence"
                        } else {
                            "a local minimum with contact"
                        },
                        factor: self.reattempt_factor(c.df),
                    };
                }
            } else if diverging {
                if self.direct {
                    return Verdict::Stop("the increment diverged");
                }
                return Verdict::CutBack {
                    reason: "divergence",
                    factor: c.df,
                };
            }
            if let Some(excess) = creep_excess {
                if self.direct {
                    return Verdict::Stop("the creep strain error exceeds CETOL");
                }
                return Verdict::CutBack {
                    reason: "exceedance of CETOL",
                    factor: c.da / excess,
                };
            }
        }
        if self.surface_to_surface() {
            // No estimate of the iterations still needed with contact: only the limit.
            if iteration == CONTACT_ITERATION_LIMIT_AT {
                if self.direct {
                    return Verdict::Stop(CONTACT_ITERATION_LIMIT_DIRECT);
                }
                return Verdict::CutBack {
                    reason: "the limit of iterations with surface-to-surface contact",
                    factor: self.reattempt_factor(c.dc),
                };
            }
        } else if iteration >= c.ir {
            // ccx casts with C's (int)ceil, which saturates on arm64; `as` does the same.
            let estimate =
                (iteration as f64 + (c.ran * qam / ram).ln() / (ram / ram1).ln()).ceil() as i64;
            if (estimate > c.ic as i64 || iteration == c.ic) && !self.direct {
                return Verdict::CutBack {
                    reason: "too slow convergence",
                    factor: c.dc,
                };
            }
        }
        Verdict::Continue
    }

    /// After a converged increment whose last iteration had this average force.
    pub fn finish_increment(&mut self, average_force: f64) {
        self.reattempts = 0;
        if average_force > self.controls.ea * self.averaged_force {
            self.nonzero_increments += 1;
        }
    }
}

/// Why the automatic incrementation stops the run.
pub const BELOW_MINIMUM: &str = "increment size smaller than minimum";
pub const TOO_MANY_CUTBACKS: &str = "too many cutbacks";

/// ccx's increment sizes over a step (checkconvergence.c), as fractions of the step: the
/// size grows after easy increments, is cut back when an attempt fails, and the last
/// increment ends the step exactly. With DIRECT only the last increment
/// is shortened.
#[derive(Debug)]
pub struct StepSize {
    controls: Controls,
    direct: bool,
    minimum: f64,
    maximum: f64,
    /// The fraction of the step done (`theta`).
    pub done: f64,
    /// The size of the current attempt (`dtheta`).
    pub size: f64,
    /// The last size chosen by the control, the base of growth and reduction (`dthetaref`).
    reference: f64,
    /// The last increment converged easily (`istab`).
    stable: bool,
    /// Cutbacks of the current increment (`icutb`).
    pub cutbacks: usize,
    /// The increment to come is the zero-size increment appended to the step (`negpres`).
    appended: bool,
    /// The formulation of the contact pairs of the model, if it has any.
    contact: Option<ContactFormulation>,
}

/// ccx nonlingeo.c: the size of the increment appended to a step that ends with tension in
/// the contact area, as a fraction of the step, and the pressure ratio below which it is.
const APPENDED_SIZE: f64 = 1e-6;
const TENSION_RATIO: f64 = -0.05;

impl StepSize {
    /// `initial`, `minimum` and `maximum` are fractions of the step; `contact` is the
    /// formulation of the contact pairs of the model, if it has any.
    pub fn new(
        mut controls: Controls,
        direct: bool,
        (initial, minimum, maximum): (f64, f64, f64),
        contact: Option<ContactFormulation>,
    ) -> Self {
        if contact == Some(ContactFormulation::SurfaceToSurface) {
            // ccx checkconvergence.c: with surface-to-surface contact an increment counts as
            // easy, and as hard, twelve iterations later.
            controls.ig += 12;
            controls.il += 12;
        }
        StepSize {
            controls,
            direct,
            minimum,
            maximum,
            done: 0.0,
            size: initial,
            reference: initial,
            stable: false,
            cutbacks: 0,
            appended: false,
            contact,
        }
    }

    /// ccx nonlingeo.c: the step is done once less than 1e-6 of it remains and no increment
    /// is appended to it.
    pub fn finished(&self) -> bool {
        1.0 - self.done <= 1e-6 && !self.appended
    }

    /// After a converged increment of a step with surface-to-surface contact (ccx
    /// nonlingeo.c, `negpres`): if it ended the step with tension in the contact area,
    /// `pressure_ratio` (the smallest contact pressure over the largest) below -0.05, a
    /// zero-size increment is appended, in which the contact elements are made anew at the
    /// loads of the end of the step. The appended increment is not checked again.
    pub fn end_contact_increment(&mut self, pressure_ratio: f64) {
        if self.appended {
            self.appended = false;
        } else if self.finished() && pressure_ratio < TENSION_RATIO {
            self.appended = true;
            self.done = 1.0 - APPENDED_SIZE;
            self.size = APPENDED_SIZE;
        }
    }

    /// The attempt failed: the increment is reattempted with its size times `factor`.
    pub fn cut_back(&mut self, factor: f64) -> Result<(), &'static str> {
        self.size *= factor;
        self.reference = self.size;
        self.stable = false;
        if self.size < self.minimum {
            return Err(BELOW_MINIMUM);
        }
        self.cutbacks += 1;
        if self.cutbacks > self.controls.ia {
            return Err(TOO_MANY_CUTBACKS);
        }
        Ok(())
    }

    /// The attempt converged in `iterations` iterations: chooses the next size. Fails if
    /// that is below the smallest size.
    pub fn converged(&mut self, iterations: usize) -> Result<(), &'static str> {
        let c = self.controls;
        self.cutbacks = 0;
        self.done += self.size;
        if iterations > c.il && !self.direct {
            // ccx shrinks the next increment by db here only with node-to-surface contact
            // (mortar=0); otherwise it keeps the size, the reference and istab.
            if self.contact == Some(ContactFormulation::NodeToSurface) {
                self.size = self.reference * c.db;
                self.reference = self.size;
                if self.size < self.minimum {
                    return Err(BELOW_MINIMUM);
                }
            }
        } else if iterations <= c.ig {
            if self.stable && !self.direct {
                self.size = self.reference * c.dd;
                self.reference = self.size;
            } else {
                self.stable = true;
                self.size = self.reference;
            }
        } else {
            self.stable = false;
            self.size = self.reference;
        }
        if self.size > self.maximum && !self.direct {
            self.size = self.maximum;
            self.reference = self.size;
        }
        if self.size >= 1.0 - self.done {
            self.size = 1.0 - self.done;
            self.reference = self.size;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CETOL: f64 = 8e-4;

    fn visco(direct: bool) -> Convergence {
        Convergence::new(Controls::default(), direct, 0.0, Some(CETOL), None)
    }

    /// Iterations in equilibrium (no residual, no correction) with the creep error `error`.
    fn verdicts(convergence: &mut Convergence, error: f64) -> Vec<Verdict> {
        convergence.start_attempt(0.0);
        (1..=4)
            .map(|iteration| convergence.check(iteration, 0.0, 0.0, 1.0, error, None))
            .collect()
    }

    #[test]
    fn a_visco_increment_converges_only_within_the_creep_tolerance() {
        let within = verdicts(&mut visco(false), CETOL);
        assert_eq!(within[1], Verdict::Converged);
        let beyond = verdicts(&mut visco(false), 2.0 * CETOL);
        assert_eq!(beyond[..3], [const { Verdict::Continue }; 3]);
    }

    #[test]
    fn beyond_the_creep_tolerance_the_increment_is_cut_back_from_iteration_i0_on() {
        let beyond = verdicts(&mut visco(false), 2.0 * CETOL);
        // ccx: the size times CETOL over the error, times the safety factor da.
        let Verdict::CutBack { factor, .. } = beyond[3] else {
            panic!("{:?}", beyond[3]);
        };
        assert!((factor - 0.5 * 0.85).abs() < 1e-15, "{factor}");
    }

    #[test]
    fn beyond_the_creep_tolerance_a_direct_step_stops() {
        let beyond = verdicts(&mut visco(true), 2.0 * CETOL);
        assert!(matches!(beyond[3], Verdict::Stop(_)), "{:?}", beyond[3]);
    }

    const SURFACE_TO_SURFACE: Option<ContactFormulation> =
        Some(ContactFormulation::SurfaceToSurface);
    const NODE_TO_SURFACE: Option<ContactFormulation> = Some(ContactFormulation::NodeToSurface);

    fn with_contact() -> Convergence {
        let mut convergence =
            Convergence::new(Controls::default(), false, 0.0, None, SURFACE_TO_SURFACE);
        convergence.start_attempt(1.0);
        convergence
    }

    const QUIET: Option<ContactChange> = Some(ContactChange {
        significant: false,
        difference: 0,
    });

    #[test]
    fn an_iteration_that_changed_the_number_of_contact_elements_does_not_converge() {
        let changed = Some(ContactChange {
            significant: true,
            difference: 3,
        });
        let mut convergence = with_contact();
        convergence.check(1, 0.0, 0.0, 1.0, 0.0, QUIET);
        assert_eq!(
            convergence.check(2, 0.0, 0.0, 1.0, 0.0, changed),
            Verdict::Continue
        );
        assert_eq!(
            convergence.check(3, 0.0, 0.0, 1.0, 0.0, QUIET),
            Verdict::Converged
        );
    }

    #[test]
    fn a_growing_residual_alone_is_no_divergence_with_contact() {
        let mut without = Convergence::new(Controls::default(), false, 0.0, None, None);
        without.start_attempt(1.0);
        let mut with = with_contact();
        for iteration in 1..=3 {
            let residual = iteration as f64;
            without.check(iteration, residual, 1.0, 1.0, 0.0, None);
            with.check(iteration, residual, 1.0, 1.0, 0.0, QUIET);
        }
        assert!(matches!(
            without.check(4, 4.0, 1.0, 1.0, 0.0, None),
            Verdict::CutBack { .. }
        ));
        assert_eq!(with.check(4, 4.0, 1.0, 1.0, 0.0, QUIET), Verdict::Continue);
    }

    /// The factor on the increment size of a verdict that reattempts the increment.
    fn reattempt(verdict: Verdict) -> f64 {
        match verdict {
            Verdict::CutBack { factor, .. } => factor,
            other => panic!("{other:?}"),
        }
    }

    /// Four iterations whose residual grows while the corrections are small and the number of
    /// contact elements is stable: where ccx removes contact elements at random.
    fn stuck(convergence: &mut Convergence) -> Verdict {
        for iteration in 1..=3 {
            let verdict = convergence.check(iteration, iteration as f64, 1e-3, 1.0, 0.0, QUIET);
            assert_eq!(verdict, Verdict::Continue);
        }
        convergence.check(4, 4.0, 1e-3, 1.0, 0.0, QUIET)
    }

    #[test]
    fn a_growing_residual_with_small_corrections_and_stable_contact_is_reattempted() {
        let mut convergence = with_contact();
        assert_eq!(reattempt(stuck(&mut convergence)), 1.0);
    }

    #[test]
    fn only_the_first_reattempt_of_an_increment_with_contact_keeps_its_size() {
        let mut convergence = with_contact();
        assert_eq!(reattempt(stuck(&mut convergence)), 1.0);
        convergence.cut_back();
        convergence.start_attempt(1.0);
        assert_eq!(reattempt(stuck(&mut convergence)), 0.25);

        convergence.finish_increment(1.0);
        convergence.start_attempt(1.0);
        assert_eq!(reattempt(stuck(&mut convergence)), 1.0);
    }

    #[test]
    fn a_reattempt_softens_the_contact_until_its_iterations_converge_and_then_iterates_on() {
        let mut convergence = with_contact();
        assert_eq!(convergence.contact_softening(), 1.0);
        convergence.cut_back();
        convergence.start_attempt(1.0);
        assert_eq!(convergence.contact_softening(), 100.0);

        // Not in equilibrium: the contact stays softened.
        assert_eq!(
            convergence.check(1, 1.0, 1.0, 1.0, 0.0, QUIET),
            Verdict::Continue
        );
        assert_eq!(convergence.contact_softening(), 100.0);
        // In equilibrium on the softened contact: no convergence, the stiffness is restored.
        assert_eq!(
            convergence.check(2, 0.0, 0.0, 1.0, 0.0, QUIET),
            Verdict::Continue
        );
        assert_eq!(convergence.contact_softening(), 1.0);
        assert_eq!(
            convergence.check(3, 0.0, 0.0, 1.0, 0.0, QUIET),
            Verdict::Converged
        );
    }

    #[test]
    fn without_contact_a_reattempt_softens_nothing() {
        let mut convergence = Convergence::new(Controls::default(), false, 0.0, None, None);
        convergence.cut_back();
        assert_eq!(convergence.contact_softening(), 1.0);
    }

    #[test]
    fn contact_elements_that_come_and_go_with_the_same_residuals_are_reattempted() {
        let mut convergence = with_contact();
        let change = |difference| {
            Some(ContactChange {
                significant: true,
                difference,
            })
        };
        let iterations = [(1.0, 0), (1.01, 2), (1.02, -2)];
        for (iteration, (residual, difference)) in iterations.into_iter().enumerate() {
            let verdict =
                convergence.check(iteration + 1, residual, 1.0, 1.0, 0.0, change(difference));
            assert_eq!(verdict, Verdict::Continue);
        }
        let verdict = convergence.check(4, 1.03, 1.0, 1.0, 0.0, change(2));
        assert_eq!(reattempt(verdict), 1.0);
    }

    #[test]
    fn one_contact_element_less_does_not_count_as_going() {
        // ccx truncates the change plus a half: -1 becomes 0.
        let mut convergence = with_contact();
        let change = |difference| {
            Some(ContactChange {
                significant: true,
                difference,
            })
        };
        let iterations = [(1.0, 0), (1.01, 1), (1.02, -1), (1.03, 1)];
        for (iteration, (residual, difference)) in iterations.into_iter().enumerate() {
            let verdict =
                convergence.check(iteration + 1, residual, 1.0, 1.0, 0.0, change(difference));
            assert_eq!(verdict, Verdict::Continue);
        }
    }

    /// The verdict of iteration 60 after 59 iterations that neither converge nor diverge.
    fn sixty_iterations(convergence: &mut Convergence) -> Verdict {
        for iteration in 1..CONTACT_ITERATION_LIMIT_AT {
            let verdict = convergence.check(iteration, 1.0, 1.0, 1.0, 0.0, QUIET);
            assert_eq!(verdict, Verdict::Continue, "iteration {iteration}");
        }
        convergence.check(CONTACT_ITERATION_LIMIT_AT, 1.0, 1.0, 1.0, 0.0, QUIET)
    }

    #[test]
    fn contact_iterates_beyond_the_iteration_limit_and_is_reattempted_at_sixty() {
        let mut convergence = with_contact();
        assert_eq!(reattempt(sixty_iterations(&mut convergence)), 1.0);
        convergence.cut_back();
        convergence.start_attempt(1.0);
        assert_eq!(reattempt(sixty_iterations(&mut convergence)), 0.5);
    }

    #[test]
    fn a_direct_step_with_contact_stops_at_sixty_iterations() {
        let mut convergence =
            Convergence::new(Controls::default(), true, 0.0, None, SURFACE_TO_SURFACE);
        convergence.start_attempt(1.0);
        assert_eq!(
            sixty_iterations(&mut convergence),
            Verdict::Stop(CONTACT_ITERATION_LIMIT_DIRECT)
        );
    }

    #[test]
    fn a_static_step_ignores_the_creep_error() {
        let mut convergence = Convergence::new(Controls::default(), false, 0.0, None, None);
        assert_eq!(verdicts(&mut convergence, 1.0)[1], Verdict::Converged);
    }

    fn with_node_to_surface_contact() -> Convergence {
        let mut convergence =
            Convergence::new(Controls::default(), false, 0.0, None, NODE_TO_SURFACE);
        convergence.start_attempt(1.0);
        convergence
    }

    const CHANGED: Option<ContactChange> = Some(ContactChange {
        significant: true,
        difference: 1,
    });

    /// The verdicts of iterations `from..=to` whose residual stays as large as the force.
    fn stalling(
        convergence: &mut Convergence,
        iterations: std::ops::RangeInclusive<usize>,
        contact: Option<ContactChange>,
    ) -> Vec<Verdict> {
        iterations
            .map(|iteration| convergence.check(iteration, 1.0, 1.0, 1.0, 0.0, contact))
            .collect()
    }

    #[test]
    fn node_to_surface_contact_keeps_the_limits_of_a_step_without_contact() {
        let mut convergence = with_node_to_surface_contact();
        let verdicts = stalling(&mut convergence, 1..=16, QUIET);
        assert_eq!(verdicts[..15], [const { Verdict::Continue }; 15]);
        assert!(
            matches!(verdicts[15], Verdict::CutBack { factor, .. } if factor == 0.5),
            "{:?}",
            verdicts[15]
        );
    }

    #[test]
    fn a_change_of_the_node_to_surface_elements_keeps_from_converging_and_raises_the_limits() {
        let mut convergence = with_node_to_surface_contact();
        stalling(&mut convergence, 1..=9, QUIET);
        // In equilibrium, but the number of contact elements changed.
        assert_eq!(
            convergence.check(10, 0.0, 0.0, 1.0, 0.0, CHANGED),
            Verdict::Continue
        );
        // ccx: the slow-convergence check moves to iteration 10 + 8 and the most iterations
        // go up by one, to 17.
        let verdicts = stalling(&mut convergence, 11..=18, QUIET);
        assert_eq!(verdicts[..7], [const { Verdict::Continue }; 7]);
        assert_eq!(verdicts[7], Verdict::Stop("too many iterations needed"));
    }

    #[test]
    fn the_raised_limits_last_for_one_attempt() {
        let mut convergence = with_node_to_surface_contact();
        stalling(&mut convergence, 1..=9, QUIET);
        convergence.check(10, 1.0, 1.0, 1.0, 0.0, CHANGED);
        convergence.cut_back();
        convergence.start_attempt(1.0);
        let verdicts = stalling(&mut convergence, 1..=16, QUIET);
        assert!(
            matches!(verdicts[15], Verdict::CutBack { .. }),
            "{:?}",
            verdicts[15]
        );
    }

    #[test]
    fn a_change_of_the_node_to_surface_elements_puts_the_divergence_check_off() {
        // A residual that grows from iteration to iteration is divergence from iteration 4.
        let growing = |convergence: &mut Convergence, change: Option<ContactChange>| {
            let verdicts: Vec<Verdict> = (1..=5)
                .map(|iteration| {
                    let contact = if iteration == 3 { change } else { QUIET };
                    convergence.check(iteration, iteration as f64, 1.0, 1.0, 0.0, contact)
                })
                .collect();
            verdicts
        };
        let steady = growing(&mut with_node_to_surface_contact(), QUIET);
        assert!(
            matches!(steady[3], Verdict::CutBack { factor, .. } if factor == 0.25),
            "{:?}",
            steady[3]
        );
        // ccx: after a change in iteration 3 not before iteration 3 + 4.
        let changed = growing(&mut with_node_to_surface_contact(), CHANGED);
        assert_eq!(changed, [const { Verdict::Continue }; 5]);
    }

    fn sizes(contact: Option<ContactFormulation>) -> StepSize {
        StepSize::new(Controls::default(), false, (0.1, 1e-5, 1.0), contact)
    }

    #[test]
    fn an_increment_of_more_than_il_iterations_makes_the_next_one_smaller_with_node_to_surface() {
        let mut with = sizes(NODE_TO_SURFACE);
        assert_eq!(with.converged(11), Ok(()));
        assert!((with.size - 0.075).abs() < 1e-15, "{}", with.size);
        assert_eq!(with.converged(10), Ok(()));
        assert!((with.size - 0.075).abs() < 1e-15, "{}", with.size);
        // Without contact ccx leaves the size as it is.
        let mut without = sizes(None);
        assert_eq!(without.converged(11), Ok(()));
        assert_eq!(without.size, 0.1);
    }

    #[test]
    fn a_next_increment_made_smaller_than_the_minimum_stops_the_run() {
        let mut sizes = StepSize::new(
            Controls::default(),
            false,
            (0.1, 0.09, 1.0),
            NODE_TO_SURFACE,
        );
        assert_eq!(sizes.converged(11), Err(BELOW_MINIMUM));
    }
}
