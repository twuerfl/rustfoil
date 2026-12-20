// SPDX-License-Identifier: MIT OR Apache-2.0

//! Square matrix whose columns are mostly sparse, bordered by a set of dense columns, and its
//! LU factorization (the Newton system of the coupling: the boundary-layer unknowns
//! `C_tau`/`n` and `theta` enter only the equations of neighbouring nodes, the mass defects
//! enter every equation through the edge velocity).
//!
//! The sparse columns are stored as short lists per row, the dense columns row by row.
//! Gaussian elimination with partial pivoting is applied to the column-permuted matrix
//! (sparse columns first): eliminating a sparse column touches only the few rows with a
//! non-zero in it. The remaining rows form a dense Schur complement in the dense columns,
//! which is factorized with `faer`. Partial pivoting is as stable for any column order, so
//! the result agrees with a dense LU up to rounding; the cost drops from about
//! `(2/3) (3N)^3` to `(2/3) N^3` for `N` dense columns.

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::lu::partial_pivoting::{factor, solve};
use faer::perm::Perm;
use faer::{Mat, Par};
use std::ops::{Index, IndexMut};

/// Position of a column among the sparse or the dense columns.
#[derive(Clone, Copy)]
enum Col {
    Sparse(usize),
    Dense(usize),
}

#[derive(Clone)]
pub(crate) struct BorderedMatrix {
    dim: usize,
    pos: Vec<Col>,
    /// Original indices of the sparse and of the dense columns (both ascending).
    sparse_cols: Vec<usize>,
    dense_cols: Vec<usize>,
    /// Per row: (sparse column position, value).
    sparse: Vec<Vec<(usize, f64)>>,
    /// Row-major `dim x dense_cols.len()`.
    dense: Vec<f64>,
}

impl BorderedMatrix {
    /// Zero matrix; `dense[j]` marks the dense columns.
    pub(crate) fn zeros(dense: &[bool]) -> Self {
        let dim = dense.len();
        let (mut pos, mut sparse_cols, mut dense_cols) = (Vec::with_capacity(dim), vec![], vec![]);
        for (j, &d) in dense.iter().enumerate() {
            if d {
                pos.push(Col::Dense(dense_cols.len()));
                dense_cols.push(j);
            } else {
                pos.push(Col::Sparse(sparse_cols.len()));
                sparse_cols.push(j);
            }
        }
        let nd = dense_cols.len();
        Self {
            dim,
            pos,
            sparse_cols,
            dense_cols,
            sparse: vec![Vec::new(); dim],
            dense: vec![0.0; dim * nd],
        }
    }

    /// Row `i` of the dense columns, indexed by their position (the `c`-th dense column).
    pub(crate) fn dense_row_mut(&mut self, i: usize) -> &mut [f64] {
        let nd = self.dense_cols.len();
        &mut self.dense[i * nd..(i + 1) * nd]
    }

    pub(crate) fn to_dense(&self) -> Mat<f64> {
        Mat::from_fn(self.dim, self.dim, |i, j| self[(i, j)])
    }
}

static ZERO: f64 = 0.0;

impl Index<(usize, usize)> for BorderedMatrix {
    type Output = f64;
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        match self.pos[j] {
            Col::Dense(c) => &self.dense[i * self.dense_cols.len() + c],
            Col::Sparse(k) => self.sparse[i]
                .iter()
                .find(|e| e.0 == k)
                .map_or(&ZERO, |e| &e.1),
        }
    }
}

impl IndexMut<(usize, usize)> for BorderedMatrix {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        match self.pos[j] {
            Col::Dense(c) => {
                let nd = self.dense_cols.len();
                &mut self.dense[i * nd + c]
            }
            Col::Sparse(k) => {
                let row = &mut self.sparse[i];
                let e = match row.iter().position(|e| e.0 == k) {
                    Some(e) => e,
                    None => {
                        row.push((k, 0.0));
                        row.len() - 1
                    }
                };
                &mut row[e].1
            }
        }
    }
}

pub(crate) struct BorderedLu {
    m: BorderedMatrix,
    /// Pivot row and pivot of sparse elimination step `k`.
    pivot: Vec<(usize, f64)>,
    /// Row operations of the sparse stage in order: (step, row, multiplier).
    ops: Vec<(usize, usize, f64)>,
    /// Rows left for the Schur complement.
    rest: Vec<usize>,
    /// In-place LU factor of the Schur complement and its row permutation (sequential: the
    /// complement is too small for threads to pay off).
    schur: Mat<f64>,
    perm: Perm<usize>,
}

impl BorderedLu {
    /// Factorizes `m`. `None` if the matrix is (numerically) singular.
    pub(crate) fn new(mut m: BorderedMatrix) -> Option<Self> {
        let (dim, ns, nd) = (m.dim, m.sparse_cols.len(), m.dense_cols.len());
        for row in m.sparse.iter_mut() {
            row.retain(|e| e.1 != 0.0);
        }
        let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); ns];
        for (i, row) in m.sparse.iter().enumerate() {
            for e in row {
                col_rows[e.0].push(i);
            }
        }
        let mut active = vec![true; dim];
        let mut pivot = Vec::with_capacity(ns);
        let mut ops = Vec::new();
        let mut cand: Vec<(usize, f64)> = Vec::new();
        let mut prow_sparse: Vec<(usize, f64)> = Vec::new();
        let mut prow_dense = vec![0.0; nd];
        for k in 0..ns {
            cand.clear();
            for &i in &col_rows[k] {
                if active[i]
                    && let Some(e) = m.sparse[i].iter().find(|e| e.0 == k)
                    && e.1 != 0.0
                    && !cand.iter().any(|c| c.0 == i)
                {
                    cand.push((i, e.1));
                }
            }
            let &(r, piv) = cand.iter().max_by(|p, q| p.1.abs().total_cmp(&q.1.abs()))?;
            if !piv.is_finite() {
                return None;
            }
            active[r] = false;
            pivot.push((r, piv));
            m.sparse[r].retain(|e| e.0 != k);
            prow_sparse.clone_from(&m.sparse[r]);
            prow_dense.copy_from_slice(&m.dense[r * nd..(r + 1) * nd]);
            for &(i, v) in cand.iter().filter(|c| c.0 != r) {
                let l = v / piv;
                ops.push((k, i, l));
                let row = &mut m.sparse[i];
                row.retain(|e| e.0 != k);
                for &(j, pv) in &prow_sparse {
                    match row.iter_mut().find(|e| e.0 == j) {
                        Some(e) => e.1 -= l * pv,
                        None => {
                            row.push((j, -l * pv));
                            col_rows[j].push(i);
                        }
                    }
                }
                for (x, p) in m.dense[i * nd..(i + 1) * nd].iter_mut().zip(&prow_dense) {
                    *x -= l * p;
                }
            }
        }
        let rest: Vec<usize> = (0..dim).filter(|&i| active[i]).collect();
        let mut schur = Mat::<f64>::from_fn(nd, nd, |i, j| m.dense[rest[i] * nd + j]);
        let (mut perm, mut perm_inv) = (vec![0usize; nd], vec![0usize; nd]);
        factor::lu_in_place(
            schur.as_mut(),
            &mut perm,
            &mut perm_inv,
            Par::Seq,
            MemStack::new(&mut MemBuffer::new(
                factor::lu_in_place_scratch::<usize, f64>(nd, nd, Par::Seq, Default::default()),
            )),
            Default::default(),
        );
        if (0..nd).any(|i| !schur[(i, i)].is_finite() || schur[(i, i)] == 0.0) {
            return None;
        }
        Some(Self {
            m,
            pivot,
            ops,
            rest,
            schur,
            perm: Perm::new_checked(perm.into_boxed_slice(), perm_inv.into_boxed_slice(), nd),
        })
    }

    /// Solves `A x = b`.
    pub(crate) fn solve(&self, b: &[f64]) -> Vec<f64> {
        let m = &self.m;
        let (dim, ns, nd) = (m.dim, m.sparse_cols.len(), m.dense_cols.len());
        let mut y = b.to_vec();
        for &(k, i, l) in &self.ops {
            y[i] -= l * y[self.pivot[k].0];
        }
        let mut z = Mat::<f64>::from_fn(nd, 1, |i, _| y[self.rest[i]]);
        // `L` and `U` share the in-place factor (unit lower / upper triangle)
        solve::solve_in_place(
            self.schur.as_ref(),
            self.schur.as_ref(),
            self.perm.as_ref(),
            z.as_mut(),
            Par::Seq,
            MemStack::new(&mut MemBuffer::new(solve::solve_in_place_scratch::<
                usize,
                f64,
            >(nd, 1, Par::Seq))),
        );
        let zd: Vec<f64> = (0..nd).map(|j| z[(j, 0)]).collect();
        let mut xs = vec![0.0; ns];
        for k in (0..ns).rev() {
            let (r, piv) = self.pivot[k];
            let mut acc = y[r];
            for &(j, v) in &m.sparse[r] {
                acc -= v * xs[j];
            }
            acc -= m.dense[r * nd..(r + 1) * nd]
                .iter()
                .zip(&zd)
                .map(|(a, x)| a * x)
                .sum::<f64>();
            xs[k] = acc / piv;
        }
        let mut x = vec![0.0; dim];
        for (k, &j) in m.sparse_cols.iter().enumerate() {
            x[j] = xs[k];
        }
        for (c, &j) in m.dense_cols.iter().enumerate() {
            x[j] = zd[c];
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
        let mut a = BorderedMatrix::zeros(&dense);
        for i in 0..dim {
            for j in 0..dim {
                if dense[j] || i / 3 == j / 3 || i / 3 == j / 3 + 1 || (i == 0 && j == dim - 3) {
                    a[(i, j)] += rnd();
                }
            }
        }
        let b: Vec<f64> = (0..dim).map(|_| rnd()).collect();
        let x = BorderedLu::new(a.clone()).unwrap().solve(&b);
        for i in 0..dim {
            let r: f64 = (0..dim).map(|j| a[(i, j)] * x[j]).sum::<f64>() - b[i];
            assert!(r.abs() < 1e-10, "row {i}: residual {r}");
        }
    }
}
