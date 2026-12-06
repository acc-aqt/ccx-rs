//! ccx's equilibrium check after each Newton iteration (checkconvergence.c, static
//! mechanical path) and the step-level norms it keeps (nonlingeo.c).

/// The constants of the check (ccx `ctrl`, defaults of ini_cal.c).
#[derive(Debug, Clone, Copy)]
pub struct Controls {
    /// From this iteration on, a rising residual is divergence (`i0`).
    i0: usize,
    /// From this iteration on, the number of iterations to convergence is estimated (`ir`).
    ir: usize,
    /// Up to this iteration the residual tolerance is `ran`, after it `rap` (`ip`).
    ip: usize,
    /// Most iterations of an increment (`ic`).
    ic: usize,
    /// Cutback factor after divergence (`df`).
    df: f64,
    /// Cutback factor after too slow convergence (`dc`).
    dc: f64,
    /// Residual tolerance, a fraction of the time-averaged force (`ran`, `rap`).
    ran: f64,
    rap: f64,
    /// Correction tolerance, a fraction of the largest correction (`can`).
    can: f64,
    /// Below this fraction of the time-averaged force, forces count as zero (`ea`); then the
    /// correction tolerance is `cae`.
    ea: f64,
    cae: f64,
    /// Residual tolerance of the alternative test (`ral`).
    ral: f64,
    /// Initial (`qa0`) or fixed (`qau`) time-averaged force, if positive.
    qa0: f64,
    qau: f64,
}

impl Default for Controls {
    fn default() -> Self {
        Controls {
            i0: 4,
            ir: 8,
            ip: 9,
            ic: 16,
            df: 0.25,
            dc: 0.5,
            ran: 0.005,
            rap: 0.02,
            can: 0.01,
            ea: 1e-5,
            cae: 1e-3,
            ral: 1e-8,
            qa0: 0.0,
            qau: 0.0,
        }
    }
}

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
    /// nonlinear step's last iteration (ccx `qaold`), 0 if none.
    pub fn new(controls: Controls, direct: bool, previous_force: f64) -> Self {
        let averaged_force = [controls.qau, controls.qa0, previous_force]
            .into_iter()
            .find(|&q| q > 1e-10)
            .unwrap_or(1e-2);
        Convergence {
            controls,
            direct,
            residuals: [0.0; 3],
            averaged_force,
            averaged_force_at_attempt: averaged_force,
            nonzero_increments: 0,
            largest_correction: 0.0,
        }
    }

    /// At the start of an attempt of an increment, with the largest predicted change of a
    /// free DOF.
    pub fn start_attempt(&mut self, prediction: f64) {
        self.averaged_force_at_attempt = self.averaged_force;
        self.largest_correction = prediction;
    }

    /// After iteration `iteration` (from 1): the largest residual over the free DOFs, the
    /// largest correction of a free DOF, and the average element force.
    pub fn check(
        &mut self,
        iteration: usize,
        residual: f64,
        correction: f64,
        average_force: f64,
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
        let converged = iteration > 1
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
        if (iteration >= c.i0 || ram.abs() > 1e20 || cam.abs() > 1e20)
            && ram1 > ram2
            && ram > ram2
            && ram > c1 * qam
        {
            if self.direct {
                return Verdict::Stop("the increment diverged");
            }
            return Verdict::CutBack {
                reason: "divergence",
                factor: c.df,
            };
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
