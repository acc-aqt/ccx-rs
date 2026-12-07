//! Dense linear equations of the local iterations of the material laws.

/// The LU factors of a square matrix with row pivoting (LAPACK dgesv as ccx uses it).
pub struct Factors {
    lu: Vec<Vec<f64>>,
    rows: Vec<usize>,
}

impl Factors {
    /// `None` if the matrix is singular.
    pub fn of(mut lu: Vec<Vec<f64>>) -> Option<Self> {
        let n = lu.len();
        let mut rows: Vec<usize> = (0..n).collect();
        for k in 0..n {
            let pivot = (k + 1..n).fold(k, |pivot, row| {
                if lu[row][k].abs() > lu[pivot][k].abs() {
                    row
                } else {
                    pivot
                }
            });
            if lu[pivot][k] == 0.0 {
                return None;
            }
            lu.swap(k, pivot);
            rows.swap(k, pivot);
            for i in k + 1..n {
                lu[i][k] /= lu[k][k];
                for j in k + 1..n {
                    lu[i][j] -= lu[i][k] * lu[k][j];
                }
            }
        }
        Some(Factors { lu, rows })
    }

    pub fn solve(&self, rhs: &[f64]) -> Vec<f64> {
        let n = self.lu.len();
        let mut x: Vec<f64> = self.rows.iter().map(|&row| rhs[row]).collect();
        for i in 1..n {
            for j in 0..i {
                x[i] -= self.lu[i][j] * x[j];
            }
        }
        for i in (0..n).rev() {
            for j in i + 1..n {
                x[i] -= self.lu[i][j] * x[j];
            }
            x[i] /= self.lu[i][i];
        }
        x
    }

    /// The inverse, as `inverse[row][column]`.
    pub fn inverse(&self) -> Vec<Vec<f64>> {
        let n = self.lu.len();
        let mut inverse = vec![vec![0.0; n]; n];
        for column in 0..n {
            let mut unit = vec![0.0; n];
            unit[column] = 1.0;
            for (row, value) in self.solve(&unit).into_iter().enumerate() {
                inverse[row][column] = value;
            }
        }
        inverse
    }
}
