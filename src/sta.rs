//! Writer of the status file (`.sta`, ccx writesta.f and writestadiv.f): one row per attempt
//! of an increment, with the iterations it took.

use std::fmt::Write;

use crate::analysis::Attempt;
use crate::dat::fortran_e;

/// The heading ccx writes when it opens the file (openfile.f).
pub const HEADER: &str = "SUMMARY OF JOB INFORMATION\n  \
     STEP      INC     ATT  ITRS     TOT TIME     STEP TIME      INC TIME\n";

/// Adds the row of `attempt`. An abandoned attempt is marked `U` and has the times of its
/// start, as in ccx.
pub fn write_attempt(out: &mut String, attempt: &Attempt) {
    let Attempt {
        step,
        increment,
        attempt: number,
        iterations,
        converged,
        total_time,
        step_time,
        increment_time,
    } = *attempt;
    write!(out, " {step:>5} {increment:>10} {number:>5}").unwrap();
    let back = if converged {
        write!(out, " {iterations:>5}").unwrap();
        0.0
    } else {
        write!(out, "U {iterations:>4}").unwrap();
        increment_time
    };
    for time in [total_time - back, step_time - back, increment_time] {
        write!(out, " {:>13}", fortran_e(time, 6)).unwrap();
    }
    out.push('\n');
}
