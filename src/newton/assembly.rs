// SPDX-License-Identifier: MIT OR Apache-2.0

//! Residuals and Jacobian of the coupled system.

use super::*;
use crate::bordered_lu::BorderedMatrix;

impl System<'_> {
    /// Add the residuals `r` and their derivatives `jl` (with respect to the variables of `a`
    /// and `b` and to a shift of the arc lengths, see `bl_equations::jacobian`) of equation
    /// block `row`. `shift` is the derivative of the arc lengths with respect to every
    /// mass-defect column (stagnation-point movement), if they depend on it.
    #[allow(clippy::too_many_arguments)]
    fn add_block(
        &self,
        jac: &mut BorderedMatrix,
        res: &mut [f64],
        row: usize,
        r: &[f64],
        jl: &[[f64; 9]],
        a: Option<NodeRef>,
        b: NodeRef,
        shift: Option<&[f64]>,
    ) {
        // The dense columns of `jac` are the global mass-defect columns in their order
        let xo = self.x_off;
        for (e, re) in r.iter().enumerate() {
            let rr = xo + row + e;
            res[rr] = *re;
            if let Some(ds) = shift
                && jl[e][8] != 0.0
            {
                for (x, d) in jac.dense_row_mut(rr).iter_mut().zip(ds) {
                    *x += jl[e][8] * d;
                }
            }
            for (off, nd) in [(0, a), (4, Some(b))] {
                let Some(nd) = nd else { continue };
                let bs = xo + self.base(nd);
                jac[(rr, bs)] += jl[e][off];
                jac[(rr, bs + 1)] += jl[e][off + 1];
                for (j, w) in self.m_terms(nd) {
                    jac[(rr, xo + j)] += jl[e][off + 2] * w;
                }
                let d_ue = jl[e][off + 3];
                if d_ue != 0.0 {
                    for (c, x) in jac.dense_row_mut(rr).iter_mut().enumerate() {
                        *x += d_ue * self.due_dm(nd, c);
                    }
                }
            }
        }
    }

    /// Add the time terms of an implicit step from the current state (`ble::time_jacobian`) to
    /// the derivatives of an interval ending at `b`. The residuals stay those of the steady
    /// equations.
    fn add_time_terms(&self, jl: &mut [[f64; 9]; 3], b: &Node, regime: Regime) {
        if self.inv_courant == 0.0 {
            return;
        }
        let t = ble::time_jacobian(b, regime, &self.p);
        for (row, t) in jl.iter_mut().zip(&t) {
            for (x, d) in row[4..8].iter_mut().zip(t) {
                *x += self.inv_courant * d;
            }
        }
    }

    /// Residual vector and Jacobian of the whole system (single element).
    pub(super) fn assemble(&self) -> (Vec<f64>, BorderedMatrix) {
        let mut res = vec![0.0; self.dim()];
        let mut jac = BorderedMatrix::zeros(&self.dense_columns());
        self.assemble_into(&mut res, &mut jac);
        (res, jac)
    }

    /// Add the element's residuals and Jacobian rows at offset `x_off` of the global system
    /// (dense columns: the global mass-defect columns).
    pub(super) fn assemble_into(&self, res: &mut [f64], jac: &mut BorderedMatrix) {
        let p = self.p;
        let ds_stag = self.stagnation_sensitivity();
        for (side, (idx, xi)) in self.sides().into_iter().enumerate() {
            // Arc lengths grow with the stagnation point on the upper surface and shrink on
            // the lower surface
            let sign = if side == 0 { 1.0 } else { -1.0 };
            let shift: Vec<f64> = ds_stag.iter().map(|d| sign * d).collect();
            // Stagnation node: similarity solution with the velocity gradient k at the
            // stagnation point (from the first nodes of both surfaces)
            let i0 = idx[0];
            let i_other = if side == 0 { i0 + 1 } else { i0 - 1 };
            let b0 = self.node(NodeRef::Contour(i0));
            let ue_other = self.node(NodeRef::Contour(i_other)).ue;
            let hs = (self.airfoil.s[i0] - self.airfoil.s[i_other]).abs();
            let grad = |ua: f64, ub: f64| ((ua + ub) / hs).max(1e-6);
            let r0 = ble::similarity_residuals(&b0, grad(b0.ue, ue_other), &p);
            let mut jl = [[0.0; 9]; 3];
            for v in 0..5 {
                let (mut nd, mut uo) = (b0, ue_other);
                let fld = match v {
                    0 => &mut nd.s1,
                    1 => &mut nd.theta,
                    2 => &mut nd.m,
                    3 => &mut nd.ue,
                    _ => &mut uo,
                };
                let h = 1e-7 * fld.abs().max(1e-6);
                *fld += h;
                let r1 = ble::similarity_residuals(&nd, grad(nd.ue, uo), &p);
                // Derivative with respect to the other node's velocity in the `a` slot
                let col = if v < 4 { 4 + v } else { 3 };
                for e in 0..3 {
                    jl[e][col] = (r1[e] - r0[e]) / h;
                }
            }
            let (b0r, other) = (NodeRef::Contour(i0), NodeRef::Contour(i_other));
            self.add_block(jac, res, 3 * i0, &r0, &jl, Some(other), b0r, None);
            // A node very close to the stagnation point carries no interval: the surface
            // starts at the next node, again with the similarity solution (for its own
            // velocity gradient u_e / s)
            let k0 = self.first_interval(side);
            if k0 == 2 {
                let rb = NodeRef::Contour(idx[1]);
                let b = self.node(rb);
                let res_at =
                    |nd: &Node, s: f64| ble::similarity_residuals(nd, (nd.ue / s).max(1e-6), &p);
                let r1 = res_at(&b, xi[1]);
                let mut jl = [[0.0; 9]; 3];
                for v in 0..5 {
                    let (mut nd, mut s) = (b, xi[1]);
                    let fld = match v {
                        0 => &mut nd.s1,
                        1 => &mut nd.theta,
                        2 => &mut nd.m,
                        3 => &mut nd.ue,
                        _ => &mut s,
                    };
                    let h = 1e-7 * fld.abs().max(1e-6);
                    *fld += h;
                    let rr = res_at(&nd, s);
                    let col = if v < 4 { 4 + v } else { 8 };
                    for e in 0..3 {
                        jl[e][col] = (rr[e] - r1[e]) / h;
                    }
                }
                self.add_block(jac, res, 3 * idx[1], &r1, &jl, None, rb, Some(&shift));
            }
            for k in k0..idx.len() {
                let (ra, rb) = (NodeRef::Contour(idx[k - 1]), NodeRef::Contour(idx[k]));
                let (a, b) = (self.node(ra), self.node(rb));
                let ib = idx[k];
                let sp = self.span(side, xi[k - 1], xi[k]);
                let (r, mut jl) = ble::jacobian(&a, &b, sp, self.regime[ib], &p);
                self.add_time_terms(&mut jl, &b, self.regime[ib]);
                self.add_block(jac, res, 3 * ib, &r, &jl, Some(ra), rb, Some(&shift));
            }
        }
        // First wake node
        let (iu, il) = (0, self.n - 1);
        let (nu, nl) = (
            self.node(NodeRef::Contour(iu)),
            self.node(NodeRef::Contour(il)),
        );
        let w0 = self.node(NodeRef::Wake(0));
        let (cu, cl) = (self.te_ctau(iu), self.te_ctau(il));
        let tsum = nu.theta + nl.theta;
        let ctw = (cu * nu.theta + cl * nl.theta) / tsum;
        let xo = self.x_off;
        let row = xo + self.base(NodeRef::Wake(0));
        res[row] = w0.s1 - ctw;
        res[row + 1] = w0.theta - tsum;
        jac[(row, row)] += 1.0;
        jac[(row + 1, row + 1)] += 1.0;
        for (i, nd, c) in [(iu, nu, cu), (il, nl, cl)] {
            if self.is_turbulent(i) {
                jac[(row, xo + 3 * i)] -= nd.theta / tsum;
            }
            jac[(row, xo + 3 * i + 1)] -= (c - ctw) / tsum;
            jac[(row + 1, xo + 3 * i + 1)] -= 1.0;
        }
        // Wake intervals
        for k in 1..self.nw {
            let (ra, rb) = (NodeRef::Wake(k - 1), NodeRef::Wake(k));
            let (a, b) = (self.node(ra), self.node(rb));
            let (r, mut jl) = ble::jacobian(&a, &b, self.wake_span(k), Regime::Wake, &p);
            self.add_time_terms(&mut jl, &b, Regime::Wake);
            self.add_block(jac, res, self.base(rb), &r, &jl, Some(ra), rb, None);
        }
    }
}
