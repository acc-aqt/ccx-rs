//! Wall-clock time per solution phase, reported by `ccx-rs -i job --timing`.

use std::time::{Duration, Instant};

use crate::solver::Selection;

#[derive(Debug, Default)]
pub struct PhaseTimes {
    pub parse: Duration,
    /// DOF numbering, element stiffness and load assembly.
    pub assemble: Duration,
    /// Fill-reducing ordering and symbolic factorization.
    pub order: Duration,
    pub factorize: Duration,
    /// Forward/backward substitution.
    pub solve: Duration,
    /// Displacements, reaction forces and integration-point stress/strain.
    pub recovery: Duration,
    /// .dat/.frd formatting (incl. nodal extrapolation and error estimator) and file writes.
    pub write: Duration,
    /// Stored values of the Cholesky factor(s), summed over steps: the fill.
    pub factor_values: usize,
}

/// Runs `f` and adds its wall-clock time to `phase`.
pub fn timed<T>(phase: &mut Duration, f: impl FnOnce() -> T) -> T {
    let start = Instant::now();
    let value = f();
    *phase += start.elapsed();
    value
}

impl PhaseTimes {
    pub fn report(&self, threads: usize, linear_solver: Selection, total: Duration) -> String {
        let rows = [
            ("parse", self.parse),
            ("assemble", self.assemble),
            ("order", self.order),
            ("factorize", self.factorize),
            ("solve", self.solve),
            ("recovery", self.recovery),
            ("write", self.write),
            ("total", total),
        ];
        let mut text = format!(
            " ccx-rs timing (wall clock, s)\n   linear_solver {:>8}\n",
            linear_solver.name()
        );
        if let Some(ordering) = linear_solver.ordering() {
            text += &format!("   ordering  {ordering:>12}\n");
        }
        text += &format!(
            "   threads   {threads:>12}\n   nnz_l     {:>12}\n",
            self.factor_values
        );
        for (name, duration) in rows {
            text += &format!("   {name:<9} {:>12.6}\n", duration.as_secs_f64());
        }
        text
    }
}
