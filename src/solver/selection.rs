//! The linear solver chosen at run time by `CCX_RS_SOLVER=faer|pastix` (default faer) and,
//! for PaStiX, `CCX_RS_PASTIX_ORDERING=ccx-rs|scotch` (default ccx-rs).

use super::{FaerCholesky, LinearSolver};
use crate::error::{Error, Result};

const SOLVER_VARIABLE: &str = "CCX_RS_SOLVER";
const ORDERING_VARIABLE: &str = "CCX_RS_PASTIX_ORDERING";

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Selection {
    Faer,
    Pastix(PastixOrdering),
}

/// The elimination order PaStiX factors with.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PastixOrdering {
    /// ccx-rs's nested dissection, the order faer factors with.
    CcxRs,
    /// PaStiX's own Scotch ordering.
    Scotch,
}

impl Selection {
    /// Reads the selection from the environment. An unknown value of either variable, or
    /// PaStiX on a build without the `pastix` feature, is an error.
    pub fn from_env() -> Result<Self> {
        let solver = std::env::var(SOLVER_VARIABLE).ok();
        let ordering = std::env::var(ORDERING_VARIABLE).ok();
        Self::parse(solver.as_deref(), ordering.as_deref())
    }

    fn parse(solver: Option<&str>, ordering: Option<&str>) -> Result<Self> {
        let ordering = match ordering.unwrap_or("ccx-rs") {
            "ccx-rs" => PastixOrdering::CcxRs,
            "scotch" => PastixOrdering::Scotch,
            other => return Err(unknown(ORDERING_VARIABLE, other, "ccx-rs, scotch")),
        };
        match solver.unwrap_or("faer") {
            "faer" => Ok(Self::Faer),
            "pastix" if cfg!(feature = "pastix") => Ok(Self::Pastix(ordering)),
            "pastix" => Err(Error::Environment(format!(
                "{SOLVER_VARIABLE}=pastix needs ccx-rs built with the `pastix` Cargo feature \
                 (cargo build --release --features pastix)"
            ))),
            other => Err(unknown(SOLVER_VARIABLE, other, "faer, pastix")),
        }
    }

    /// The linear solver's name, as `CCX_RS_SOLVER` spells it.
    pub fn name(self) -> &'static str {
        match self {
            Self::Faer => "faer",
            Self::Pastix(_) => "pastix",
        }
    }

    /// PaStiX's ordering, as `CCX_RS_PASTIX_ORDERING` spells it; `None` for faer.
    pub fn ordering(self) -> Option<&'static str> {
        match self {
            Self::Faer => None,
            Self::Pastix(PastixOrdering::CcxRs) => Some("ccx-rs"),
            Self::Pastix(PastixOrdering::Scotch) => Some("scotch"),
        }
    }

    /// The linear solver with `threads` threads.
    pub fn build(self, threads: usize) -> Result<Box<dyn LinearSolver>> {
        match self {
            Self::Faer => Ok(Box::new(FaerCholesky::new(threads))),
            #[cfg(feature = "pastix")]
            Self::Pastix(ordering) => Ok(Box::new(super::pastix::PastixCholesky::new(
                threads, ordering,
            )?)),
            #[cfg(not(feature = "pastix"))]
            Self::Pastix(_) => Err(Error::Environment(
                "ccx-rs was built without the `pastix` Cargo feature".into(),
            )),
        }
    }
}

fn unknown(variable: &str, value: &str, allowed: &str) -> Error {
    Error::Environment(format!(
        "unknown {variable}={value}: the allowed values are {allowed}"
    ))
}
