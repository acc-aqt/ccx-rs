//! PaStiX 6.5 as a linear solver (Cargo feature `pastix`): LLᵀ of the Jacobi-scaled positive
//! definite system; indefinite and unsymmetric systems go to faer. This module holds all of
//! ccx-rs's FFI and `unsafe`.
//!
//! Every solve runs one PaStiX instance on one MPI process: order (with the chosen
//! [`PastixOrdering`]), symbolic factorization, numerical factorization, then a check of the
//! factorization and the solve.

use super::selection::PastixOrdering;
use super::{
    FaerCholesky, LinearSolver, SolverError, SymmetricMatrix, UnsymmetricMatrix, elimination_order,
    scale_to_unit_diagonal,
};
use crate::timing::{PhaseTimes, timed};

mod ffi;

use ffi::Int;

pub struct PastixCholesky {
    threads: usize,
    ordering: PastixOrdering,
    faer: FaerCholesky,
}

impl PastixCholesky {
    /// Starts MPI here rather than in the first solve, so that a failure shows before the
    /// deck is read and the start-up time is not counted in a solve's phases.
    pub fn new(threads: usize, ordering: PastixOrdering) -> crate::Result<Self> {
        ffi::start().map_err(crate::Error::SolverFailed)?;
        Ok(Self {
            threads,
            ordering,
            faer: FaerCholesky::new(threads),
        })
    }

    /// Orders the matrix and runs PaStiX's symbolic factorization and mapping.
    fn analyze(
        &self,
        instance: &mut ffi::Instance,
        spm: &ffi::Spm,
        matrix: &SymmetricMatrix,
    ) -> Result<(), SolverError> {
        match self.ordering {
            PastixOrdering::CcxRs => {
                let (order, inverse) = elimination_order(matrix);
                instance.analyze_with_order(spm, &indices(&inverse)?, &indices(&order)?)
            }
            PastixOrdering::Scotch => instance.analyze_with_scotch(spm),
        }
    }

    /// Checks the numerical factorization before it is used to solve. A replaced (static)
    /// pivot means a pivot below ccx-rs's tolerance on the unit-diagonal matrix: the system
    /// is singular, as faer reports it.
    fn check_factorization(&self, instance: &ffi::Instance) -> Result<(), SolverError> {
        if instance.static_pivots() > 0 {
            return Err(SolverError::Singular);
        }
        Ok(())
    }
}

impl LinearSolver for PastixCholesky {
    fn solve(
        &self,
        mut matrix: SymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError> {
        if matrix.size == 0 {
            return Ok(Vec::new());
        }
        let (scale, mut spm) = timed(&mut times.assemble, || {
            let scale = scale_to_unit_diagonal(&mut matrix, false)?;
            let spm = upper_csc(&matrix)?;
            Ok::<_, SolverError>((scale, spm))
        })?;
        let mut instance = timed(&mut times.order, || {
            let mut instance = ffi::Instance::new(self.threads)?;
            self.analyze(&mut instance, &spm, &matrix)?;
            Ok::<_, SolverError>(instance)
        })?;
        times.factor_values += instance.factor_values(matrix.size)?;
        timed(&mut times.factorize, || instance.factorize(&mut spm))?;
        self.check_factorization(&instance)?;
        let mut x: Vec<f64> = rhs.iter().zip(&scale).map(|(b, s)| b * s).collect();
        timed(&mut times.solve, || instance.solve(&mut x))?;
        Ok(x.iter().zip(&scale).map(|(y, s)| y * s).collect())
    }

    fn solve_indefinite(
        &self,
        matrix: SymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError> {
        self.faer.solve_indefinite(matrix, rhs, times)
    }

    fn solve_unsymmetric(
        &self,
        matrix: UnsymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError> {
        self.faer.solve_unsymmetric(matrix, rhs, times)
    }
}

/// The matrix for spm in compressed columns, as ccx-rs stores it (the upper triangle). PaStiX
/// builds its internal matrix from compressed columns whatever the spm's format says, so
/// compressed rows (ccx-rs's upper triangle read as the lower one) would be misread; for a
/// symmetric matrix in compressed columns it takes either triangle.
fn upper_csc(matrix: &SymmetricMatrix) -> Result<ffi::Spm, SolverError> {
    ffi::Spm::symmetric_csc(
        &indices(&matrix.col_ptr)?,
        &indices(&matrix.row_idx)?,
        &matrix.values,
    )
}

/// `values` in PaStiX's 32-bit index type.
fn indices(values: &[usize]) -> Result<Vec<Int>, SolverError> {
    values
        .iter()
        .map(|&v| Int::try_from(v))
        .collect::<Result<_, _>>()
        .map_err(|_| {
            SolverError::Failed(format!(
                "the matrix is too large for PaStiX's {}-bit indices",
                Int::BITS
            ))
        })
}
