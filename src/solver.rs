//! Linear solver interface and the faer sparse Cholesky implementation (with a pivoting
//! LBLᵀ factorization for symmetric indefinite systems).

use faer::dyn_stack::{MemBuffer, MemStack, StackReq};
use faer::linalg::cholesky::llt::factor::LltRegularization;
use faer::perm::PermRef;
use faer::sparse::linalg::SupernodalThreshold;
use faer::sparse::linalg::cholesky::{
    CholeskySymbolicParams, IntranodeLbltRef, LltRef, SymbolicCholesky, SymbolicCholeskyRaw,
    SymmetricOrdering, factorize_symbolic_cholesky,
};
use faer::sparse::{SparseColMat, SymbolicSparseColMat, SymbolicSparseColMatRef};
use faer::{Conj, MatMut, Par, Side};

use crate::ordering;
use crate::timing::{PhaseTimes, timed};

/// Symmetric matrix stored as its upper triangle (row <= col) in compressed sparse columns
/// with sorted row indices, plus the spatial position of each unknown (for the ordering).
#[derive(Clone)]
pub struct SymmetricMatrix {
    pub size: usize,
    col_ptr: Vec<usize>,
    row_idx: Vec<usize>,
    values: Vec<f64>,
    positions: Vec<[f64; 3]>,
}

impl SymmetricMatrix {
    /// Zero matrix whose pattern couples every pair of unknowns that share a group (the
    /// unknowns of one element). `groups` must be sorted and free of duplicates.
    pub fn from_groups(groups: &[Vec<usize>], positions: Vec<[f64; 3]>) -> Self {
        let size = positions.len();
        let mut group_ptr = vec![0; size + 1];
        for group in groups {
            for &unknown in group {
                group_ptr[unknown + 1] += 1;
            }
        }
        for i in 0..size {
            group_ptr[i + 1] += group_ptr[i];
        }
        let mut next = group_ptr.clone();
        let mut groups_of = vec![0; group_ptr[size]];
        for (g, group) in groups.iter().enumerate() {
            for &unknown in group {
                groups_of[next[unknown]] = g;
                next[unknown] += 1;
            }
        }

        let mut col_ptr = Vec::with_capacity(size + 1);
        let mut row_idx = Vec::new();
        let mut marker = vec![usize::MAX; size];
        col_ptr.push(0);
        for col in 0..size {
            let start = row_idx.len();
            for &g in &groups_of[group_ptr[col]..group_ptr[col + 1]] {
                for &row in groups[g].iter().take_while(|&&row| row <= col) {
                    if marker[row] != col {
                        marker[row] = col;
                        row_idx.push(row);
                    }
                }
            }
            row_idx[start..].sort_unstable();
            col_ptr.push(row_idx.len());
        }
        let values = vec![0.0; row_idx.len()];
        Self {
            size,
            col_ptr,
            row_idx,
            values,
            positions,
        }
    }

    /// Adds the upper triangle of the dense symmetric block `block` (row-major,
    /// `unknowns.len()` square) at the sorted `unknowns`, which must form one group.
    pub fn add_block(&mut self, unknowns: &[usize], block: &[f64]) {
        let m = unknowns.len();
        for (q, &col) in unknowns.iter().enumerate() {
            let rows = &self.row_idx[self.col_ptr[col]..self.col_ptr[col + 1]];
            let values = &mut self.values[self.col_ptr[col]..self.col_ptr[col + 1]];
            let mut k = 0;
            for (p, &row) in unknowns[..=q].iter().enumerate() {
                while rows[k] != row {
                    k += 1;
                }
                values[k] += block[p * m + q];
            }
        }
    }
}

#[derive(Debug)]
pub enum SolverError {
    /// The matrix is singular or not positive definite (e.g. rigid-body modes).
    Singular,
    Failed(String),
}

pub trait LinearSolver {
    /// Solves the system, adding the time spent per phase to `times` (matrix
    /// compression counts as assembly).
    fn solve(
        &self,
        matrix: SymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError>;

    /// Like [`LinearSolver::solve`], for a system that may be indefinite, such as a tangent
    /// stiffness during Newton iterations (ccx's SPOOLES factorizes with pivoting).
    fn solve_indefinite(
        &self,
        matrix: SymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError>;
}

/// Sparse LLᵀ with nested-dissection ordering (ordering.rs). The matrix is Jacobi-scaled to unit diagonal first, so a
/// pivot below `PIVOT_TOLERANCE` means a (numerically) singular system.
pub struct FaerCholesky {
    par: Par,
}

impl FaerCholesky {
    /// `threads == 1` runs faer sequentially; more threads use the global rayon pool.
    pub fn new(threads: usize) -> Self {
        let par = if threads <= 1 {
            Par::Seq
        } else {
            Par::rayon(threads)
        };
        Self { par }
    }
}

/// Relative pivot threshold on the unit-diagonal scaled matrix. Rigid-body modes give
/// round-off pivots (~1e-15); genuine pivots of supported models are far larger.
const PIVOT_TOLERANCE: f64 = 1e-12;

fn failed(e: &dyn std::fmt::Debug) -> SolverError {
    SolverError::Failed(format!("{e:?}"))
}

impl LinearSolver for FaerCholesky {
    fn solve(
        &self,
        matrix: SymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError> {
        if matrix.size == 0 {
            return Ok(Vec::new());
        }
        let symbolic = symbolic_factorization(&matrix, times, SupernodalThreshold::AUTO)?;
        self.factor_and_solve(&symbolic, matrix, rhs, times, Factorization::Llt)
    }

    fn solve_indefinite(
        &self,
        matrix: SymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError> {
        if matrix.size == 0 {
            return Ok(Vec::new());
        }
        let symbolic = symbolic_factorization(&matrix, times, SupernodalThreshold::AUTO)?;
        match self.factor_and_solve(&symbolic, matrix.clone(), rhs, times, Factorization::Llt) {
            Err(SolverError::Singular) => {
                // faer pivots only within supernodes; a simplicial LDLᵀ does not pivot.
                let symbolic = match symbolic.raw() {
                    SymbolicCholeskyRaw::Supernodal(_) => symbolic,
                    SymbolicCholeskyRaw::Simplicial(_) => symbolic_factorization(
                        &matrix,
                        times,
                        SupernodalThreshold::FORCE_SUPERNODAL,
                    )?,
                };
                self.factor_and_solve(&symbolic, matrix, rhs, times, Factorization::Lblt)
            }
            outcome => outcome,
        }
    }
}

/// The fill-reducing ordering and symbolic factorization of a nonempty matrix.
fn symbolic_factorization(
    matrix: &SymmetricMatrix,
    times: &mut PhaseTimes,
    supernodal: SupernodalThreshold,
) -> Result<SymbolicCholesky<usize>, SolverError> {
    let n = matrix.size;
    let symbolic = timed(&mut times.order, || {
        let order =
            ordering::nested_dissection(&matrix.col_ptr, &matrix.row_idx, &matrix.positions);
        let mut inverse = vec![0; n];
        for (new, &old) in order.iter().enumerate() {
            inverse[old] = new;
        }
        let perm = PermRef::new_checked(&order, &inverse, n);
        factorize_symbolic_cholesky(
            SymbolicSparseColMatRef::new_checked(n, n, &matrix.col_ptr, None, &matrix.row_idx),
            Side::Upper,
            SymmetricOrdering::Custom(perm),
            CholeskySymbolicParams {
                supernodal_flop_ratio_threshold: supernodal,
                ..Default::default()
            },
        )
    })
    .map_err(|e| failed(&e))?;
    times.factor_values += symbolic.len_val();
    Ok(symbolic)
}

/// LLᵀ for positive definite systems; LBLᵀ with Bunch-Kaufman pivoting within supernodes for
/// indefinite ones.
#[derive(Clone, Copy, PartialEq)]
enum Factorization {
    Llt,
    Lblt,
}

impl FaerCholesky {
    fn factor_and_solve(
        &self,
        symbolic: &SymbolicCholesky<usize>,
        matrix: SymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
        factorization: Factorization,
    ) -> Result<Vec<f64>, SolverError> {
        let (a, scale) = timed(&mut times.assemble, || {
            scaled_matrix(matrix, factorization == Factorization::Lblt)
        })?;
        let mut x: Vec<f64> = rhs.iter().zip(&scale).map(|(b, s)| b * s).collect();
        match factorization {
            Factorization::Llt => self.llt_solve(symbolic, a, &mut x, times)?,
            Factorization::Lblt => self.lblt_solve(symbolic, a, &mut x, times)?,
        }
        Ok(x.iter().zip(&scale).map(|(y, s)| y * s).collect())
    }

    fn llt_solve(
        &self,
        symbolic: &SymbolicCholesky<usize>,
        a: SparseColMat<usize, f64>,
        x: &mut [f64],
        times: &mut PhaseTimes,
    ) -> Result<(), SolverError> {
        let n = x.len();
        let par = self.par;
        let mut buffer = MemBuffer::try_new(StackReq::any_of(&[
            symbolic.factorize_numeric_llt_scratch::<f64>(par, Default::default()),
            symbolic.solve_in_place_scratch::<f64>(1, par),
        ]))
        .map_err(|e| failed(&e))?;
        let stack = MemStack::new(&mut buffer);
        let mut factor_values = vec![0.0; symbolic.len_val()];
        // Pivots below the tolerance are replaced by +inf, which poisons the factor; that is
        // how a singular system is detected (faer does not report the regularization count).
        let regularization = LltRegularization {
            dynamic_regularization_delta: f64::INFINITY,
            dynamic_regularization_epsilon: PIVOT_TOLERANCE,
        };
        timed(&mut times.factorize, || {
            symbolic.factorize_numeric_llt::<f64>(
                &mut factor_values,
                a.as_ref(),
                Side::Upper,
                regularization,
                par,
                stack,
                Default::default(),
            )
        })
        .map_err(|_| SolverError::Singular)?;
        if factor_values.iter().any(|v| !v.is_finite()) {
            return Err(SolverError::Singular);
        }
        let llt = LltRef::new(symbolic, &factor_values);
        timed(&mut times.solve, || {
            llt.solve_in_place_with_conj(
                Conj::No,
                MatMut::from_column_major_slice_mut(x, n, 1),
                par,
                stack,
            )
        });
        Ok(())
    }

    fn lblt_solve(
        &self,
        symbolic: &SymbolicCholesky<usize>,
        a: SparseColMat<usize, f64>,
        x: &mut [f64],
        times: &mut PhaseTimes,
    ) -> Result<(), SolverError> {
        let n = x.len();
        let par = self.par;
        let mut buffer = MemBuffer::try_new(StackReq::any_of(&[
            symbolic.factorize_numeric_intranode_lblt_scratch::<f64>(par, Default::default()),
            symbolic.solve_in_place_scratch::<f64>(1, par),
        ]))
        .map_err(|e| failed(&e))?;
        let stack = MemStack::new(&mut buffer);
        let mut factor_values = vec![0.0; symbolic.len_val()];
        let mut subdiagonal = vec![0.0; n];
        let mut forward = vec![0; n];
        let mut inverse = vec![0; n];
        timed(&mut times.factorize, || {
            symbolic.factorize_numeric_intranode_lblt::<f64>(
                &mut factor_values,
                &mut subdiagonal,
                &mut forward,
                &mut inverse,
                a.as_ref(),
                Side::Upper,
                par,
                stack,
                Default::default(),
            );
        });
        let perm = PermRef::new_checked(&forward, &inverse, n);
        let lblt = IntranodeLbltRef::new(symbolic, &factor_values, &subdiagonal, perm);
        timed(&mut times.solve, || {
            lblt.solve_in_place_with_conj(
                Conj::No,
                MatMut::from_column_major_slice_mut(x, n, 1),
                par,
                stack,
            )
        });
        if x.iter().any(|v| !v.is_finite()) {
            return Err(SolverError::Singular);
        }
        Ok(())
    }
}

/// The matrix scaled to unit diagonal, D^-1/2·A·D^-1/2, and D^-1/2; with `indefinite`, D
/// holds the magnitudes of the diagonal (1 for a zero entry), so negative and zero diagonal
/// entries are allowed.
fn scaled_matrix(
    matrix: SymmetricMatrix,
    indefinite: bool,
) -> Result<(SparseColMat<usize, f64>, Vec<f64>), SolverError> {
    let SymmetricMatrix {
        size,
        col_ptr,
        row_idx,
        mut values,
        ..
    } = matrix;
    let mut scale = vec![0.0; size];
    for col in 0..size {
        let diagonal = match row_idx[col_ptr[col]..col_ptr[col + 1]].last() {
            Some(&row) if row == col => values[col_ptr[col + 1] - 1],
            _ => 0.0,
        };
        scale[col] = match (indefinite, diagonal) {
            // The pivoting factorization copes with a zero diagonal entry: the row stays
            // unscaled.
            (true, 0.0) => 1.0,
            (true, _) => 1.0 / diagonal.abs().sqrt(),
            (false, _) if diagonal > 0.0 => 1.0 / diagonal.sqrt(),
            (false, _) => return Err(SolverError::Singular),
        };
    }
    for col in 0..size {
        for k in col_ptr[col]..col_ptr[col + 1] {
            values[k] *= scale[row_idx[k]] * scale[col];
        }
    }
    let symbolic = SymbolicSparseColMat::new_checked(size, size, col_ptr, None, row_idx);
    Ok((SparseColMat::new(symbolic, values), scale))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 2x2 symmetric matrix [[a, b], [b, c]].
    fn two_by_two(a: f64, b: f64, c: f64) -> SymmetricMatrix {
        let positions = vec![[0.0; 3], [1.0, 0.0, 0.0]];
        let mut matrix = SymmetricMatrix::from_groups(&[vec![0, 1]], positions);
        matrix.add_block(&[0, 1], &[a, b, b, c]);
        matrix
    }

    fn solve_indefinite(matrix: SymmetricMatrix, rhs: &[f64]) -> Result<Vec<f64>, SolverError> {
        FaerCholesky::new(1).solve_indefinite(matrix, rhs, &mut PhaseTimes::default())
    }

    #[test]
    fn an_indefinite_system_with_a_zero_diagonal_is_solved() {
        // [[0, 2], [2, 1]] x = [4, 5]: x1 = 2, x0 = (5 - 2) / 2.
        let x = solve_indefinite(two_by_two(0.0, 2.0, 1.0), &[4.0, 5.0]).expect("nonsingular");
        assert!(
            (x[0] - 1.5).abs() < 1e-12 && (x[1] - 2.0).abs() < 1e-12,
            "{x:?}"
        );
    }

    #[test]
    fn a_singular_system_is_singular_also_when_indefinite() {
        let outcome = solve_indefinite(two_by_two(0.0, 0.0, 1.0), &[1.0, 1.0]);
        assert!(matches!(outcome, Err(SolverError::Singular)), "{outcome:?}");
    }
}
