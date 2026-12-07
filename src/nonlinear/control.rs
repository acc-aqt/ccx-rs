//! ccx's equilibrium check after each Newton iteration (checkconvergence.c, static
//! mechanical path, with the creep criterion of `*VISCO`) and the step-level norms it keeps
//! (nonlingeo.c).

use crate::model::Controls;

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
}

impl Convergence {
    /// At the start of a step; `previous_force` is the average force of the previous
    /// nonlinear step's last iteration (ccx `qaold`), 0 if none. `creep_tolerance` is the
    /// `CETOL` of a `*VISCO` step.
    pub fn new(
        controls: Controls,
        direct: bool,
        previous_force: f64,
        creep_tolerance: Option<f64>,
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
        }
    }

    /// After an attempt that is cut back: the time-averaged force goes back to its value at
    /// the start of the attempt (ccx `qam = qamold`).
    pub fn cut_back(&mut self) {
        self.averaged_force = self.averaged_force_at_attempt;
    }

    /// At the start of an attempt of an increment, with the largest predicted change of a
    /// free DOF.
    pub fn start_attempt(&mut self, prediction: f64) {
        self.averaged_force_at_attempt = self.averaged_force;
        self.largest_correction = prediction;
    }

    /// After iteration `iteration` (from 1): the largest residual over the free DOFs, the
    /// largest correction of a free DOF, the average element force, and the largest creep
    /// strain error of a point (ccx `qa[3]`).
    pub fn check(
        &mut self,
        iteration: usize,
        residual: f64,
        correction: f64,
        average_force: f64,
        creep_error: f64,
    ) -> Verdict {
        let c = self.controls;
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
            && creep_excess.is_none()
            && ram <= c1 * qam
            && (cam <= c2 * uam
                || ram * cam < c2 * uam * ram2
                || ram <= c.ral * qam
                || average_force <= c.ea * qam
                || cam < 1e-8);
        if converged {
            return Verdict::Converged;
        }
        if iteration > c.ic {
            return Verdict::Stop("too many iterations needed");
        }
        if iteration >= c.i0 || ram.abs() > 1e20 || cam.abs() > 1e20 {
            if ram1 > ram2 && ram > ram2 && ram > c1 * qam {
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
        if iteration >= c.ir {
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
}

impl StepSize {
    /// `initial`, `minimum` and `maximum` are fractions of the step.
    pub fn new(controls: Controls, direct: bool, initial: f64, minimum: f64, maximum: f64) -> Self {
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
        }
    }

    /// ccx nonlingeo.c: the step is done once less than 1e-6 of it remains.
    pub fn finished(&self) -> bool {
        1.0 - self.done <= 1e-6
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

    /// The attempt converged in `iterations` iterations: chooses the next size.
    pub fn converged(&mut self, iterations: usize) {
        let c = self.controls;
        self.cutbacks = 0;
        self.done += self.size;
        if iterations > c.il && !self.direct {
            // ccx shrinks the next increment by db here only in contact analyses (mortar=0);
            // without contact (mortar=-2) it keeps the size, the reference and istab.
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
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CETOL: f64 = 8e-4;

    fn visco(direct: bool) -> Convergence {
        Convergence::new(Controls::default(), direct, 0.0, Some(CETOL))
    }

    /// Iterations in equilibrium (no residual, no correction) with the creep error `error`.
    fn verdicts(convergence: &mut Convergence, error: f64) -> Vec<Verdict> {
        convergence.start_attempt(0.0);
        (1..=4)
            .map(|iteration| convergence.check(iteration, 0.0, 0.0, 1.0, error))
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

    #[test]
    fn a_static_step_ignores_the_creep_error() {
        let mut convergence = Convergence::new(Controls::default(), false, 0.0, None);
        assert_eq!(verdicts(&mut convergence, 1.0)[1], Verdict::Converged);
    }
}
