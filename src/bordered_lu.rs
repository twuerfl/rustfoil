// SPDX-License-Identifier: MIT OR Apache-2.0

//! LU factorization of a square matrix whose columns are mostly sparse, bordered by a set of
//! dense columns (the Newton system of the coupling: the boundary-layer unknowns `C_tau`/`n`
//! and `theta` enter only the equations of neighbouring nodes, the mass defects enter every
//! equation through the edge velocity).
//!
//! Gaussian elimination with partial pivoting is applied to the column-permuted matrix
//! (sparse columns first): eliminating a sparse column touches only the few rows with a
//! non-zero in it. The remaining rows form a dense Schur complement in the dense columns,
//! which is factorized with `faer`. Partial pivoting is as stable for any column order, so
//! the result agrees with a dense LU up to rounding; the cost drops from about
//! `(2/3) (3N)^3` to `(2/3) N^3` for `N` dense columns.

use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};

pub(crate) struct BorderedLu {
    dim: usize,
    /// Number of sparse columns (eliminated first).
    ns: usize,
    /// Original column of permuted column `j`.
    col_of: Vec<usize>,
    /// Row-major factor storage in permuted column order.
    w: Vec<f64>,
    /// Pivot row of sparse elimination step `k`.
    pivot: Vec<usize>,
    /// Row operations of the sparse stage in order: (step, row, multiplier).
    ops: Vec<(usize, usize, f64)>,
    /// Sparse columns (> own step) with a non-zero entry, per pivot row.
    row_cols: Vec<Vec<usize>>,
    /// Rows left for the Schur complement.
    rest: Vec<usize>,
    schur: PartialPivLu<f64>,
}

impl BorderedLu {
    /// Factorizes `a`; `dense[j]` marks the dense columns. `None` if the matrix is singular.
    pub(crate) fn new(a: &Mat<f64>, dense: &[bool]) -> Option<Self> {
        let dim = a.nrows();
        let mut col_of: Vec<usize> = (0..dim).filter(|&j| !dense[j]).collect();
        let ns = col_of.len();
        col_of.extend((0..dim).filter(|&j| dense[j]));
        let mut w = vec![0.0; dim * dim];
        let mut row_cols: Vec<Vec<usize>> = vec![Vec::new(); dim];
        let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); ns];
        for (jp, &j) in col_of.iter().enumerate() {
            for i in 0..dim {
                let v = a[(i, j)];
                if v != 0.0 {
                    w[i * dim + jp] = v;
                    if jp < ns {
                        row_cols[i].push(jp);
                        col_rows[jp].push(i);
                    }
                }
            }
        }
        let mut active = vec![true; dim];
        let mut pivot = Vec::with_capacity(ns);
        let mut ops = Vec::new();
        let mut cand = Vec::new();
        for k in 0..ns {
            cand.clear();
            cand.extend(
                col_rows[k]
                    .iter()
                    .copied()
                    .filter(|&i| active[i] && w[i * dim + k] != 0.0),
            );
            cand.sort_unstable();
            cand.dedup();
            let &r = cand
                .iter()
                .max_by(|&&p, &&q| w[p * dim + k].abs().total_cmp(&w[q * dim + k].abs()))?;
            let wrk = w[r * dim + k];
            if wrk == 0.0 || !wrk.is_finite() {
                return None;
            }
            active[r] = false;
            pivot.push(r);
            // (a column can be listed twice after an exact cancellation and new fill)
            row_cols[r].retain(|&j| j > k);
            row_cols[r].sort_unstable();
            row_cols[r].dedup();
            let piv_cols = row_cols[r].clone();
            let (lo, hi) = (r * dim, (r + 1) * dim);
            let prow = w[lo..hi].to_vec();
            for &i in cand.iter().filter(|&&i| i != r) {
                let l = w[i * dim + k] / wrk;
                ops.push((k, i, l));
                let row = &mut w[i * dim..(i + 1) * dim];
                row[k] = 0.0;
                for &j in &piv_cols {
                    if row[j] == 0.0 {
                        row_cols[i].push(j);
                        col_rows[j].push(i);
                    }
                    row[j] -= l * prow[j];
                }
                for (x, p) in row[ns..].iter_mut().zip(&prow[ns..]) {
                    *x -= l * p;
                }
            }
        }
        let rest: Vec<usize> = (0..dim).filter(|&i| active[i]).collect();
        let nd = dim - ns;
        let s = Mat::<f64>::from_fn(nd, nd, |i, j| w[rest[i] * dim + ns + j]);
        let schur = PartialPivLu::new(s.as_ref());
        Some(Self {
            dim,
            ns,
            col_of,
            w,
            pivot,
            ops,
            row_cols,
            rest,
            schur,
        })
    }

    /// Solves `A x = b`.
    pub(crate) fn solve(&self, b: &[f64]) -> Vec<f64> {
        let (dim, ns) = (self.dim, self.ns);
        let mut y = b.to_vec();
        for &(k, i, l) in &self.ops {
            y[i] -= l * y[self.pivot[k]];
        }
        let nd = dim - ns;
        let rhs = Mat::<f64>::from_fn(nd, 1, |i, _| y[self.rest[i]]);
        let z = self.schur.solve(&rhs);
        let mut xp = vec![0.0; dim];
        for j in 0..nd {
            xp[ns + j] = z[(j, 0)];
        }
        for k in (0..ns).rev() {
            let r = self.pivot[k];
            let row = &self.w[r * dim..(r + 1) * dim];
            let mut acc = y[r];
            for &j in &self.row_cols[r] {
                if j < ns {
                    acc -= row[j] * xp[j];
                }
            }
            acc -= row[ns..]
                .iter()
                .zip(&xp[ns..])
                .map(|(a, x)| a * x)
                .sum::<f64>();
            xp[k] = acc / row[k];
        }
        let mut x = vec![0.0; dim];
        for (jp, &j) in self.col_of.iter().enumerate() {
            x[j] = xp[jp];
        }
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_dense_solution() {
        // Block-bidiagonal sparse part plus dense columns, with rows needing pivoting
        let dim = 30;
        let dense: Vec<bool> = (0..dim).map(|j| j % 3 == 2).collect();
        let mut seed = 12345_u64;
        let mut rnd = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) as f64 / (1u64 << 31) as f64) - 0.5
        };
        let a = Mat::<f64>::from_fn(dim, dim, |i, j| {
            if dense[j] || i / 3 == j / 3 || i / 3 == j / 3 + 1 || (i == 0 && j == dim - 3) {
                rnd()
            } else {
                0.0
            }
        });
        let b: Vec<f64> = (0..dim).map(|_| rnd()).collect();
        let x = BorderedLu::new(&a, &dense).unwrap().solve(&b);
        for i in 0..dim {
            let r: f64 = (0..dim).map(|j| a[(i, j)] * x[j]).sum::<f64>() - b[i];
            assert!(r.abs() < 1e-10, "row {i}: residual {r}");
        }
    }
}
