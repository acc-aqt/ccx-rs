//! Linear solver interface and the faer sparse Cholesky implementation (with a pivoting
//! LBLᵀ factorization for symmetric indefinite systems and an LU factorization for
//! unsymmetric ones).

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

#[cfg(feature = "pastix")]
mod pastix;
mod selection;
mod unsymmetric;

pub use selection::Selection;
pub use unsymmetric::UnsymmetricMatrix;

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
        let (col_ptr, row_idx) = group_pattern(groups, size, Triangle::Upper);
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

/// A sparse matrix that is assembled from dense blocks on groups of unknowns: the two
/// matrices of this module, so that one assembly fills either.
pub trait BlockMatrix {
    /// Zero matrix whose pattern couples every pair of unknowns that share a group, with
    /// the spatial position of each unknown. `groups` must be sorted and free of duplicates.
    fn from_groups(groups: &[Vec<usize>], positions: Vec<[f64; 3]>) -> Self;

    /// Adds the dense block `block` (row-major, `unknowns.len()` square) at the sorted
    /// `unknowns`, which must form one group.
    fn add_block(&mut self, unknowns: &[usize], block: &[f64]);
}

impl BlockMatrix for SymmetricMatrix {
    fn from_groups(groups: &[Vec<usize>], positions: Vec<[f64; 3]>) -> Self {
        Self::from_groups(groups, positions)
    }

    fn add_block(&mut self, unknowns: &[usize], block: &[f64]) {
        self.add_block(unknowns, block);
    }
}

/// The part of a matrix a pattern holds.
#[derive(Clone, Copy, PartialEq)]
enum Triangle {
    /// Row <= column.
    Upper,
    Both,
}

/// Column pointers and sorted row indices of the pattern that couples every pair of
/// unknowns that share a group. `groups` must be sorted and free of duplicates.
fn group_pattern(
    groups: &[Vec<usize>],
    size: usize,
    triangle: Triangle,
) -> (Vec<usize>, Vec<usize>) {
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
            let rows = groups[g]
                .iter()
                .take_while(|&&row| triangle == Triangle::Both || row <= col);
            for &row in rows {
                if marker[row] != col {
                    marker[row] = col;
                    row_idx.push(row);
                }
            }
        }
        row_idx[start..].sort_unstable();
        col_ptr.push(row_idx.len());
    }
    (col_ptr, row_idx)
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

    /// Like [`LinearSolver::solve`], for a system that is not symmetric, such as a tangent
    /// stiffness with sliding friction.
    fn solve_unsymmetric(
        &self,
        matrix: UnsymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError>;
}

/// Sparse LLᵀ with nested-dissection ordering (ordering.rs). The matrix is Jacobi-scaled to unit diagonal first, so a
/// pivot below `PIVOT_TOLERANCE` means a (numerically) singular system. Unsymmetric systems
/// are solved with a sparse LU with partial pivoting instead.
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

    fn solve_unsymmetric(
        &self,
        matrix: UnsymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
    ) -> Result<Vec<f64>, SolverError> {
        if matrix.size == 0 {
            return Ok(Vec::new());
        }
        self.lu_solve(matrix, rhs, times, SupernodalThreshold::AUTO)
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
        let (order, inverse) = elimination_order(matrix);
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

/// ccx-rs's nested-dissection elimination order: `order[new] = old` and its inverse,
/// `inverse[old] = new`.
fn elimination_order(matrix: &SymmetricMatrix) -> (Vec<usize>, Vec<usize>) {
    let order = ordering::nested_dissection(&matrix.col_ptr, &matrix.row_idx, &matrix.positions);
    let mut inverse = vec![0; matrix.size];
    for (new, &old) in order.iter().enumerate() {
        inverse[old] = new;
    }
    (order, inverse)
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

/// The matrix scaled to unit diagonal, D^-1/2·A·D^-1/2, and D^-1/2 (see [`scale_to_unit_diagonal`]).
fn scaled_matrix(
    mut matrix: SymmetricMatrix,
    indefinite: bool,
) -> Result<(SparseColMat<usize, f64>, Vec<f64>), SolverError> {
    let scale = scale_to_unit_diagonal(&mut matrix, indefinite)?;
    let SymmetricMatrix {
        size,
        col_ptr,
        row_idx,
        values,
        ..
    } = matrix;
    let symbolic = SymbolicSparseColMat::new_checked(size, size, col_ptr, None, row_idx);
    Ok((SparseColMat::new(symbolic, values), scale))
}

/// Scales `matrix` in place to unit diagonal, D^-1/2·A·D^-1/2, and returns D^-1/2; with
/// `indefinite`, D holds the magnitudes of the diagonal (1 for a zero entry), so negative and
/// zero diagonal entries are allowed.
fn scale_to_unit_diagonal(
    matrix: &mut SymmetricMatrix,
    indefinite: bool,
) -> Result<Vec<f64>, SolverError> {
    let SymmetricMatrix {
        size,
        col_ptr,
        row_idx,
        values,
        ..
    } = matrix;
    let size = *size;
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
    Ok(scale)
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

    fn solve(matrix: SymmetricMatrix, rhs: &[f64]) -> Result<Vec<f64>, SolverError> {
        FaerCholesky::new(1).solve(matrix, rhs, &mut PhaseTimes::default())
    }

    /// A chain of springs along x: `springs[i]` joins unknowns `i` and `i + 1`, and
    /// `support` joins unknown 0 to the ground.
    fn spring_chain(support: Option<f64>, springs: &[f64]) -> SymmetricMatrix {
        let size = springs.len() + 1;
        let mut groups = vec![vec![0]];
        groups.extend((0..springs.len()).map(|i| vec![i, i + 1]));
        let positions = (0..size).map(|i| [i as f64, 0.0, 0.0]).collect();
        let mut matrix = SymmetricMatrix::from_groups(&groups, positions);
        if let Some(k) = support {
            matrix.add_block(&[0], &[k]);
        }
        for (i, &k) in springs.iter().enumerate() {
            matrix.add_block(&[i, i + 1], &[k, -k, -k, k]);
        }
        matrix
    }

    /// Unit springs from every unknown to the ground and to its `reach` next neighbours:
    /// wide enough a band for a supernodal factorization.
    fn banded(size: usize, reach: usize) -> SymmetricMatrix {
        let groups: Vec<Vec<usize>> = (0..size - reach)
            .map(|i| (i..=i + reach).collect())
            .collect();
        let positions = (0..size).map(|i| [i as f64, 0.0, 0.0]).collect();
        let mut matrix = SymmetricMatrix::from_groups(&groups, positions);
        for i in 0..size {
            matrix.add_block(&[i], &[1.0]);
            for j in i + 1..size.min(i + reach + 1) {
                matrix.add_block(&[i, j], &[1.0, -1.0, -1.0, 1.0]);
            }
        }
        matrix
    }

    /// The entry at (`row`, `col`) of the upper triangle, if the pattern holds it.
    fn entry(matrix: &SymmetricMatrix, row: usize, col: usize) -> Option<f64> {
        let column = matrix.col_ptr[col]..matrix.col_ptr[col + 1];
        let k = matrix.row_idx[column.clone()]
            .iter()
            .position(|&r| r == row)?;
        Some(matrix.values[column.start + k])
    }

    fn multiply(matrix: &SymmetricMatrix, x: &[f64]) -> Vec<f64> {
        let mut product = vec![0.0; matrix.size];
        for col in 0..matrix.size {
            for k in matrix.col_ptr[col]..matrix.col_ptr[col + 1] {
                let row = matrix.row_idx[k];
                product[row] += matrix.values[k] * x[col];
                if row != col {
                    product[col] += matrix.values[k] * x[row];
                }
            }
        }
        product
    }

    #[test]
    fn the_unsymmetric_solve_agrees_with_the_symmetric_one_on_a_positive_definite_system() {
        let size = 400;
        let reach = 60;
        let groups: Vec<Vec<usize>> = (0..size - reach)
            .map(|i| (i..=i + reach).collect())
            .collect();
        let mut matrix = UnsymmetricMatrix::from_groups(&groups, size);
        for i in 0..size {
            matrix.add_block(&[i], &[1.0]);
            for j in i + 1..size.min(i + reach + 1) {
                matrix.add_block(&[i, j], &[1.0, -1.0, -1.0, 1.0]);
            }
        }
        let rhs: Vec<f64> = (0..size).map(|i| 1.0 + (i % 7) as f64).collect();

        let expected = solve(banded(size, reach), &rhs).expect("positive definite");
        let actual = FaerCholesky::new(1)
            .solve_unsymmetric(matrix, &rhs, &mut PhaseTimes::default())
            .expect("positive definite");
        let largest = expected.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for (i, (a, e)) in actual.iter().zip(&expected).enumerate() {
            assert!((a - e).abs() < 1e-12 * largest, "unknown {i}: {a} vs {e}");
        }
    }

    #[test]
    fn overlapping_blocks_are_summed() {
        let mut matrix = SymmetricMatrix::from_groups(&[vec![0, 1], vec![1, 2]], vec![[0.0; 3]; 3]);
        matrix.add_block(&[0, 1], &[1.0, 2.0, 2.0, 3.0]);
        matrix.add_block(&[1, 2], &[10.0, 20.0, 20.0, 30.0]);
        assert_eq!(entry(&matrix, 0, 0), Some(1.0));
        assert_eq!(entry(&matrix, 0, 1), Some(2.0));
        assert_eq!(entry(&matrix, 1, 1), Some(13.0));
        assert_eq!(entry(&matrix, 1, 2), Some(20.0));
        assert_eq!(entry(&matrix, 2, 2), Some(30.0));
        assert_eq!(entry(&matrix, 0, 2), None);
    }

    #[test]
    fn repeated_blocks_on_one_entry_add_up() {
        let mut matrix = two_by_two(1.0, 2.0, 3.0);
        matrix.add_block(&[0, 1], &[0.5, 0.25, 0.25, 0.125]);
        assert_eq!(entry(&matrix, 0, 0), Some(1.5));
        assert_eq!(entry(&matrix, 0, 1), Some(2.25));
        assert_eq!(entry(&matrix, 1, 1), Some(3.125));
    }

    #[test]
    fn scaling_gives_a_unit_diagonal() {
        let (scaled, scale) =
            scaled_matrix(two_by_two(4.0, 2.0, 16.0), false).expect("positive diagonal");
        assert_eq!(scale, [0.5, 0.25]);
        assert_eq!(scaled.val(), [1.0, 0.25, 1.0]);
    }

    #[test]
    fn a_spring_chain_under_a_tip_load_is_solved() {
        // Unit springs under a unit tip load: unknown i moves by i + 1.
        let size = 200;
        let mut rhs = vec![0.0; size];
        rhs[size - 1] = 1.0;
        let x = solve(spring_chain(Some(1.0), &vec![1.0; size - 1]), &rhs).expect("supported");
        for (i, actual) in x.iter().enumerate() {
            let expected = (i + 1) as f64;
            assert!(
                (actual - expected).abs() < 1e-9 * expected,
                "unknown {i}: {actual} vs {expected}"
            );
        }
    }

    #[test]
    fn a_supernodal_system_is_solved_on_one_and_on_several_threads() {
        let matrix = banded(400, 60);
        let symbolic = symbolic_factorization(
            &matrix,
            &mut PhaseTimes::default(),
            SupernodalThreshold::AUTO,
        )
        .expect("symbolic factorization");
        assert!(matches!(symbolic.raw(), SymbolicCholeskyRaw::Supernodal(_)));

        let expected: Vec<f64> = (0..matrix.size).map(|i| (i % 5) as f64 - 2.0).collect();
        let rhs = multiply(&matrix, &expected);
        for threads in [1, 4] {
            let x = FaerCholesky::new(threads)
                .solve(matrix.clone(), &rhs, &mut PhaseTimes::default())
                .expect("positive definite");
            for (i, (actual, expected)) in x.iter().zip(&expected).enumerate() {
                assert!(
                    (actual - expected).abs() < 1e-12,
                    "{threads} threads, unknown {i}: {actual} vs {expected}"
                );
            }
        }
    }

    #[test]
    fn a_badly_scaled_system_is_solved_to_a_small_residual() {
        // Stiffnesses falling from 1e7 at the support to 1e-7 at the tip.
        let size = 100;
        let stiffness = |i: usize| 10f64.powf(7.0 - 14.0 * i as f64 / (size - 1) as f64);
        let springs: Vec<f64> = (1..size).map(stiffness).collect();
        let matrix = spring_chain(Some(stiffness(0)), &springs);
        let diagonals: Vec<f64> = (0..size).map(|i| entry(&matrix, i, i).unwrap()).collect();
        assert!(diagonals[0] > 1e6 && diagonals[size - 1] < 1e-6);

        let rhs: Vec<f64> = (0..size).map(|i| 1.0 + (i % 3) as f64).collect();
        let x = solve(matrix.clone(), &rhs).expect("supported chain");

        // Each residual is measured against the magnitude of its own row, |K| |x| + |b|,
        // so the soft rows count as much as the stiff ones.
        let product = multiply(&matrix, &x);
        let mut magnitudes = matrix;
        magnitudes.values.iter_mut().for_each(|v| *v = v.abs());
        let x_magnitudes: Vec<f64> = x.iter().map(|v| v.abs()).collect();
        let row_scale = multiply(&magnitudes, &x_magnitudes);
        for i in 0..size {
            let residual = (rhs[i] - product[i]).abs();
            assert!(
                residual < 1e-12 * (row_scale[i] + rhs[i].abs()),
                "row {i}: residual {residual}, scale {}",
                row_scale[i]
            );
        }
    }

    #[test]
    fn a_zero_or_negative_diagonal_is_singular() {
        for diagonal in [0.0, -1.0] {
            let scaled = scaled_matrix(two_by_two(diagonal, 0.5, 1.0), false);
            assert!(
                matches!(scaled, Err(SolverError::Singular)),
                "diagonal {diagonal}"
            );
            let outcome = solve(two_by_two(diagonal, 0.5, 1.0), &[1.0, 1.0]);
            assert!(
                matches!(outcome, Err(SolverError::Singular)),
                "diagonal {diagonal}: {outcome:?}"
            );
        }
    }

    #[test]
    fn an_unsupported_spring_chain_is_singular() {
        // Uneven stiffnesses leave a round-off pivot, not an exact zero, for the rigid-body
        // mode, so only `PIVOT_TOLERANCE` can tell that the chain is free.
        for size in [3, 200] {
            let springs: Vec<f64> = (1..size).map(|i| 1.0 + 0.3 * (i % 7) as f64).collect();
            let mut rhs = vec![0.0; size];
            rhs[size - 1] = 1.0;
            let outcome = solve(spring_chain(None, &springs), &rhs);
            assert!(
                matches!(outcome, Err(SolverError::Singular)),
                "{size} unknowns: {outcome:?}"
            );
        }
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
