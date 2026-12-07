//! The unsymmetric matrix and its solution with faer's sparse LU.

use faer::dyn_stack::{MemBuffer, MemStack, StackReq};
use faer::sparse::linalg::lu::{LuSymbolicParams, NumericLu, factorize_symbolic_lu};
use faer::sparse::linalg::{LuError, SupernodalThreshold};
use faer::sparse::{SparseColMat, SymbolicSparseColMat};
use faer::{Conj, MatMut};

use super::{
    BlockMatrix, FaerCholesky, PIVOT_TOLERANCE, SolverError, Triangle, failed, group_pattern,
};
use crate::timing::{PhaseTimes, timed};

/// Square matrix stored in full in compressed sparse columns with sorted row indices. Its
/// pattern is symmetric: that of the [`SymmetricMatrix`] of the same groups, both triangles.
#[derive(Clone)]
pub struct UnsymmetricMatrix {
    pub size: usize,
    col_ptr: Vec<usize>,
    row_idx: Vec<usize>,
    values: Vec<f64>,
}

impl UnsymmetricMatrix {
    /// Zero matrix of `size` unknowns whose pattern couples every pair of unknowns that
    /// share a group. `groups` must be sorted and free of duplicates.
    pub fn from_groups(groups: &[Vec<usize>], size: usize) -> Self {
        let (col_ptr, row_idx) = group_pattern(groups, size, Triangle::Both);
        let values = vec![0.0; row_idx.len()];
        Self {
            size,
            col_ptr,
            row_idx,
            values,
        }
    }

    /// Adds the dense block `block` (row-major, `unknowns.len()` square) at the sorted
    /// `unknowns`, which must form one group.
    pub fn add_block(&mut self, unknowns: &[usize], block: &[f64]) {
        let m = unknowns.len();
        for (q, &col) in unknowns.iter().enumerate() {
            let rows = &self.row_idx[self.col_ptr[col]..self.col_ptr[col + 1]];
            let values = &mut self.values[self.col_ptr[col]..self.col_ptr[col + 1]];
            let mut k = 0;
            for (p, &row) in unknowns.iter().enumerate() {
                while rows[k] != row {
                    k += 1;
                }
                values[k] += block[p * m + q];
            }
        }
    }
}

impl BlockMatrix for UnsymmetricMatrix {
    fn from_groups(groups: &[Vec<usize>], positions: Vec<[f64; 3]>) -> Self {
        Self::from_groups(groups, positions.len())
    }

    fn add_block(&mut self, unknowns: &[usize], block: &[f64]) {
        self.add_block(unknowns, block);
    }
}

/// Largest condition number ‖A‖₁·‖A⁻¹‖₁ of the scaled matrix an unsymmetric system may
/// have. Beyond it the solution has fewer than about four correct digits; a singular matrix
/// factorized in floating point gives 1e15 or more, or no finite number at all.
const CONDITION_LIMIT: f64 = 1.0 / PIVOT_TOLERANCE;

impl FaerCholesky {
    /// Solves the system with a sparse LU with partial pivoting, on the matrix scaled as by
    /// [`scaled_unsymmetric_matrix`]. The column ordering is faer's (COLAMD).
    pub(super) fn lu_solve(
        &self,
        matrix: UnsymmetricMatrix,
        rhs: &[f64],
        times: &mut PhaseTimes,
        supernodal: SupernodalThreshold,
    ) -> Result<Vec<f64>, SolverError> {
        let n = matrix.size;
        let par = self.par;
        let (a, scale) = timed(&mut times.assemble, || scaled_unsymmetric_matrix(matrix));
        let norm = (0..n)
            .map(|col| a.as_ref().val_of_col(col).iter().map(|v| v.abs()).sum())
            .fold(0.0, f64::max);
        let symbolic = timed(&mut times.order, || {
            factorize_symbolic_lu(
                a.symbolic(),
                LuSymbolicParams {
                    supernodal_flop_ratio_threshold: supernodal,
                    ..Default::default()
                },
            )
        })
        .map_err(|e| failed(&e))?;
        let mut buffer = MemBuffer::try_new(StackReq::any_of(&[
            symbolic.factorize_numeric_lu_scratch::<f64>(par, Default::default()),
            symbolic.solve_in_place_scratch::<f64>(1, par),
            symbolic.solve_transpose_in_place_scratch::<f64>(1, par),
        ]))
        .map_err(|e| failed(&e))?;
        let stack = MemStack::new(&mut buffer);
        let mut numeric = NumericLu::new();
        let lu = timed(&mut times.factorize, || {
            symbolic.factorize_numeric_lu(&mut numeric, a.as_ref(), par, stack, Default::default())
        })
        .map_err(|e| match e {
            LuError::SymbolicSingular { .. } => SolverError::Singular,
            LuError::Generic(e) => failed(&e),
        })?;

        let mut x: Vec<f64> = rhs.iter().zip(&scale).map(|(b, s)| b * s).collect();
        // faer divides by whatever pivot it finds, so the factors of a singular matrix
        // are not finite or give an inverse that is huge against the matrix.
        let inverse_norm = timed(&mut times.solve, || {
            lu.solve_in_place_with_conj(
                Conj::No,
                MatMut::from_column_major_slice_mut(&mut x, n, 1),
                par,
                stack,
            );
            inverse_norm_estimate(n, |v, system| {
                let v = MatMut::from_column_major_slice_mut(v, n, 1);
                match system {
                    System::Plain => lu.solve_in_place_with_conj(Conj::No, v, par, stack),
                    System::Transposed => {
                        lu.solve_transpose_in_place_with_conj(Conj::No, v, par, stack)
                    }
                }
            })
        });
        // A NaN estimate is not acceptable either.
        let acceptable = norm * inverse_norm <= CONDITION_LIMIT && x.iter().all(|v| v.is_finite());
        if !acceptable {
            return Err(SolverError::Singular);
        }
        Ok(x.iter().zip(&scale).map(|(y, s)| y * s).collect())
    }
}

/// The system a solve is for: A·x = b or Aᵀ·x = b.
#[derive(Clone, Copy)]
enum System {
    Plain,
    Transposed,
}

/// A lower bound of ‖A⁻¹‖₁, usually within a small factor of it, from a few in-place solves
/// with A and Aᵀ: Hager's estimator (ACM TOMS 10, 1984), which climbs from the uniform
/// vector to the unit vector that A⁻¹ stretches most.
fn inverse_norm_estimate(n: usize, mut solve: impl FnMut(&mut [f64], System)) -> f64 {
    const MAX_STEPS: usize = 5;
    let mut x = vec![1.0 / n as f64; n];
    let mut estimate = 0.0;
    for _ in 0..MAX_STEPS {
        let mut y = x.clone();
        solve(&mut y, System::Plain);
        let norm: f64 = y.iter().map(|v| v.abs()).sum();
        if !norm.is_finite() {
            return norm;
        }
        if norm <= estimate {
            break;
        }
        estimate = norm;
        // z is the gradient of ‖A⁻¹x‖₁ at x.
        let mut z: Vec<f64> = y.iter().map(|v| 1f64.copysign(*v)).collect();
        solve(&mut z, System::Transposed);
        let (steepest, slope) =
            z.iter()
                .map(|v| v.abs())
                .enumerate()
                .fold(
                    (0, 0.0),
                    |best, (i, v)| if v > best.1 { (i, v) } else { best },
                );
        let along: f64 = z.iter().zip(&x).map(|(z, x)| z * x).sum();
        if slope <= along {
            break;
        }
        x.fill(0.0);
        x[steepest] = 1.0;
    }
    estimate
}

/// The matrix scaled with the magnitudes of its diagonal, D^-1/2·A·D^-1/2, and D^-1/2 (1 for
/// a zero diagonal entry).
fn scaled_unsymmetric_matrix(matrix: UnsymmetricMatrix) -> (SparseColMat<usize, f64>, Vec<f64>) {
    let UnsymmetricMatrix {
        size,
        col_ptr,
        row_idx,
        mut values,
    } = matrix;
    let scale: Vec<f64> = (0..size)
        .map(|col| {
            let column = col_ptr[col]..col_ptr[col + 1];
            match row_idx[column.clone()].binary_search(&col) {
                Ok(k) if values[column.start + k] != 0.0 => {
                    1.0 / values[column.start + k].abs().sqrt()
                }
                _ => 1.0,
            }
        })
        .collect();
    for col in 0..size {
        for k in col_ptr[col]..col_ptr[col + 1] {
            values[k] *= scale[row_idx[k]] * scale[col];
        }
    }
    let symbolic = SymbolicSparseColMat::new_checked(size, size, col_ptr, None, row_idx);
    (SparseColMat::new(symbolic, values), scale)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::LinearSolver;

    fn solve_unsymmetric(matrix: UnsymmetricMatrix, rhs: &[f64]) -> Result<Vec<f64>, SolverError> {
        let solver = FaerCholesky::new(1);
        let outcome = solver.solve_unsymmetric(matrix.clone(), rhs, &mut PhaseTimes::default());
        // faer chooses between a simplicial and a supernodal LU; both must agree with it.
        for variant in [
            SupernodalThreshold::FORCE_SIMPLICIAL,
            SupernodalThreshold::FORCE_SUPERNODAL,
        ] {
            let forced = solver.lu_solve(matrix.clone(), rhs, &mut PhaseTimes::default(), variant);
            match (&outcome, &forced) {
                (Ok(chosen), Ok(forced)) => {
                    let largest = chosen.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                    for (i, (c, f)) in chosen.iter().zip(forced).enumerate() {
                        assert!((c - f).abs() <= 1e-9 * largest, "unknown {i}: {c} vs {f}");
                    }
                }
                (Err(SolverError::Singular), Err(SolverError::Singular)) => {}
                _ => panic!("{outcome:?} vs {forced:?} ({variant:?})"),
            }
        }
        outcome
    }

    /// The 2x2 matrix [[a, b], [c, d]].
    fn unsymmetric_two_by_two(a: f64, b: f64, c: f64, d: f64) -> UnsymmetricMatrix {
        let mut matrix = UnsymmetricMatrix::from_groups(&[vec![0, 1]], 2);
        matrix.add_block(&[0, 1], &[a, b, c, d]);
        matrix
    }

    /// Every unknown coupled to its `reach` next neighbours on both sides, with
    /// `diagonal(i)` on the diagonal, `above` over it and `below` under it.
    fn unsymmetric_banded(
        size: usize,
        reach: usize,
        diagonal: impl Fn(usize) -> f64,
        above: f64,
        below: f64,
    ) -> UnsymmetricMatrix {
        let groups: Vec<Vec<usize>> = (0..size - reach)
            .map(|i| (i..=i + reach).collect())
            .collect();
        let mut matrix = UnsymmetricMatrix::from_groups(&groups, size);
        for i in 0..size {
            matrix.add_block(&[i], &[diagonal(i)]);
            for j in i + 1..size.min(i + reach + 1) {
                matrix.add_block(&[i, j], &[0.0, above, below, 0.0]);
            }
        }
        matrix
    }

    fn multiply_unsymmetric(matrix: &UnsymmetricMatrix, x: &[f64]) -> Vec<f64> {
        let mut product = vec![0.0; matrix.size];
        for col in 0..matrix.size {
            for k in matrix.col_ptr[col]..matrix.col_ptr[col + 1] {
                product[matrix.row_idx[k]] += matrix.values[k] * x[col];
            }
        }
        product
    }

    #[test]
    fn an_unsymmetric_block_keeps_both_triangles() {
        let mut matrix = UnsymmetricMatrix::from_groups(&[vec![0, 1], vec![1, 2]], 3);
        matrix.add_block(&[0, 1], &[1.0, 2.0, 3.0, 4.0]);
        matrix.add_block(&[1, 2], &[10.0, 20.0, 30.0, 40.0]);
        // [[1, 2, 0], [3, 14, 20], [0, 30, 40]] times [1, 1, 1].
        assert_eq!(
            multiply_unsymmetric(&matrix, &[1.0, 1.0, 1.0]),
            [3.0, 37.0, 70.0]
        );
        // Unknowns 0 and 2 share no group.
        assert_eq!(matrix.row_idx, [0, 1, 0, 1, 2, 1, 2]);
    }

    #[test]
    fn an_unsymmetric_system_is_solved() {
        // [[4, 1], [2, 3]] x = [6, 8]: x = [1, 2].
        let x = solve_unsymmetric(unsymmetric_two_by_two(4.0, 1.0, 2.0, 3.0), &[6.0, 8.0])
            .expect("nonsingular");
        assert!(
            (x[0] - 1.0).abs() < 1e-12 && (x[1] - 2.0).abs() < 1e-12,
            "{x:?}"
        );

        // Diagonally dominant by rows, with a diagonal spanning six decades.
        let size = 300;
        let reach = 40;
        let diagonal = |i: usize| 200.0 * 10f64.powf(6.0 * i as f64 / (size - 1) as f64 - 3.0);
        for threads in [1, 4] {
            let matrix = unsymmetric_banded(size, reach, diagonal, 0.5, -2.0);
            let expected: Vec<f64> = (0..size).map(|i| (i % 5) as f64 - 2.0).collect();
            let rhs = multiply_unsymmetric(&matrix, &expected);
            let x = FaerCholesky::new(threads)
                .solve_unsymmetric(matrix, &rhs, &mut PhaseTimes::default())
                .expect("nonsingular");
            for (i, (actual, expected)) in x.iter().zip(&expected).enumerate() {
                assert!(
                    (actual - expected).abs() < 1e-11,
                    "{threads} threads, unknown {i}: {actual} vs {expected}"
                );
            }
        }
    }

    #[test]
    fn an_unsymmetric_system_that_needs_pivoting_is_solved() {
        // [[0, 2], [3, 1]] x = [4, 5]: x1 = 2, x0 = (5 - 2) / 3.
        let x = solve_unsymmetric(unsymmetric_two_by_two(0.0, 2.0, 3.0, 1.0), &[4.0, 5.0])
            .expect("nonsingular");
        assert!(
            (x[0] - 1.0).abs() < 1e-12 && (x[1] - 2.0).abs() < 1e-12,
            "{x:?}"
        );

        // A diagonal far below the off-diagonal entries: eliminating without row
        // interchanges would lose every digit.
        let size = 300;
        let reach = 40;
        let matrix = unsymmetric_banded(size, reach, |i| 1e-14 * (1 + i % 3) as f64, 1.0, -2.0);
        let expected: Vec<f64> = (0..size).map(|i| (i % 5) as f64 - 2.0).collect();
        let rhs = multiply_unsymmetric(&matrix, &expected);
        let x = solve_unsymmetric(matrix, &rhs).expect("nonsingular");
        for (i, (actual, expected)) in x.iter().zip(&expected).enumerate() {
            assert!(
                (actual - expected).abs() < 1e-9,
                "unknown {i}: {actual} vs {expected}"
            );
        }
    }

    #[test]
    fn a_singular_unsymmetric_system_is_singular() {
        // Dependent rows, exactly and to round-off, and a zero matrix.
        let third = 1.0 / 3.0;
        for [a, b, c, d] in [
            [1.0, 2.0, 3.0, 6.0],
            [third, 0.1, 0.7 * third, 0.07],
            [0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 1.0],
        ] {
            let outcome = solve_unsymmetric(unsymmetric_two_by_two(a, b, c, d), &[1.0, 1.0]);
            assert!(
                matches!(outcome, Err(SolverError::Singular)),
                "[[{a}, {b}], [{c}, {d}]]: {outcome:?}"
            );
        }
    }

    #[test]
    fn a_singular_system_with_a_diagonal_far_below_its_rows_is_singular() {
        // The last row is a combination of the other two, up to round-off. The tiny
        // diagonal entries make the scaled matrix huge, and with it the round-off pivot, so
        // the inverse alone looks harmless.
        let rows = [[1e-14, 1.0, 2.0], [3.0, 2e-14, 1.0]];
        let last: [f64; 3] = std::array::from_fn(|j| rows[0][j] - (2.0 - 1e-14) * rows[1][j]);
        let mut matrix = UnsymmetricMatrix::from_groups(&[vec![0, 1, 2]], 3);
        matrix.add_block(&[0, 1, 2], &[rows[0], rows[1], last].concat());
        let outcome = solve_unsymmetric(matrix, &[1.0, 2.0, 3.0]);
        assert!(matches!(outcome, Err(SolverError::Singular)), "{outcome:?}");
    }

    #[test]
    fn an_unknown_in_no_group_is_singular() {
        let mut matrix = UnsymmetricMatrix::from_groups(&[vec![0, 1]], 3);
        matrix.add_block(&[0, 1], &[4.0, 1.0, 2.0, 3.0]);
        let outcome = solve_unsymmetric(matrix, &[1.0, 1.0, 0.0]);
        assert!(matches!(outcome, Err(SolverError::Singular)), "{outcome:?}");
    }

    #[test]
    fn an_unsupported_spring_chain_with_an_unsymmetric_part_is_singular() {
        // Springs with different stiffnesses seen from either end: the rows still sum to
        // zero, so a uniform shift is a null vector, left as a round-off pivot.
        for size in [3, 200] {
            let groups: Vec<Vec<usize>> = (0..size - 1).map(|i| vec![i, i + 1]).collect();
            let mut matrix = UnsymmetricMatrix::from_groups(&groups, size);
            for i in 0..size - 1 {
                let k = 1.0 + 0.3 * (i % 7) as f64;
                matrix.add_block(&[i, i + 1], &[k, -k, -0.7 * k, 0.7 * k]);
            }
            let mut rhs = vec![0.0; size];
            rhs[size - 1] = 1.0;
            let outcome = solve_unsymmetric(matrix, &rhs);
            assert!(
                matches!(outcome, Err(SolverError::Singular)),
                "{size} unknowns: {outcome:?}"
            );
        }
    }
}
