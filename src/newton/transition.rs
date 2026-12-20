// SPDX-License-Identifier: MIT OR Apache-2.0

//! Regime of every interval (laminar, transition, turbulent) and forced transition.

use super::*;

/// Hysteresis of the transition interval: a transition moves upstream only if it lies
/// inside the upstream interval by this fraction, downstream only if the amplification at
/// the end node falls short of n_crit by this share of the interval's amplification.
const FT_HYSTERESIS: f64 = 0.05;

/// Residual of the lag equation (in ln C_tau) of a transition node above which its C_tau
/// is reset to satisfy the equation.
const CTAU_RESET: f64 = 0.7;

/// A node leaving the turbulent part takes over its laminar solution if that is attached
/// (shape factor up to `LAMINAR_RESET_H`) or changes the mass defect by at most
/// `LAMINAR_RESET_MAX` (relative).
const LAMINAR_RESET_H: f64 = 4.0;
const LAMINAR_RESET_MAX: f64 = 0.3;

impl System<'_> {
    /// Regime of the first turbulent node of each surface: transition interval.
    pub(super) fn mark_transition_nodes(&mut self) {
        for (side, (idx, _)) in self.sides().into_iter().enumerate() {
            let k0 = self.first_interval(side);
            for &i in &idx[..k0] {
                self.regime[i] = Regime::Laminar;
            }
            if let Some(k) = (k0..idx.len()).find(|&k| self.is_turbulent(idx[k])) {
                self.regime[idx[k]] = Regime::Transition;
                for &i in &idx[k + 1..] {
                    self.regime[i] = Regime::Turbulent;
                }
            }
        }
    }

    pub(super) fn forced_transition(&mut self) {
        let pts = &self.solver.airfoil.points;
        let sides = self.sides();
        for (side, (idx, xi)) in sides.iter().enumerate() {
            let xtr = self.xtr[side];
            self.s_forced[side] = f64::INFINITY;
            if xtr >= 1.0 {
                continue;
            }
            for k in 1..idx.len() {
                let (xa, xb) = (pts[idx[k - 1]].x, pts[idx[k]].x);
                if xb >= xtr && xa < xtr {
                    let f = (xtr - xa) / (xb - xa).max(1e-12);
                    self.s_forced[side] = xi[k - 1] + f * (xi[k] - xi[k - 1]);
                    break;
                }
            }
        }
    }

    /// Determine the regime of every interval from the current iterate; nodes changing
    /// between laminar and turbulent get a consistent first variable.
    pub(super) fn update_regimes(&mut self) {
        let p = self.p;
        let mut changed = false;
        for (side, (idx, xi)) in self.sides().into_iter().enumerate() {
            let mut turb = false;
            let k0 = self.first_interval(side);

            for &i in &idx[..k0] {
                self.regime[i] = Regime::Laminar;
            }
            for k in k0..idx.len() {
                let (ia, ib) = (idx[k - 1], idx[k]);
                let was_turb = matches!(self.regime[ib], Regime::Transition | Regime::Turbulent);
                let a = self.node(NodeRef::Contour(ia));
                let b = self.node(NodeRef::Contour(ib));
                let sp = self.span(side, xi[k - 1], xi[k]);
                if turb {
                    if !was_turb {
                        self.x[3 * ib] = a.s1;
                    }
                    self.regime[ib] = Regime::Turbulent;
                    continue;
                }
                // A node leaving the turbulent part is judged by its laminar solution for the
                // current edge velocity: with the turbulent state left behind (small shape
                // factor) disturbances would hardly be amplified and the transition would
                // keep moving downstream
                let lam = if was_turb {
                    let guess = Node {
                        s1: a.s1,
                        m: a.h() * b.ue * b.theta,
                        ..b
                    };
                    ble::solve_interval(&a, guess, sp, Regime::Laminar, &p)
                } else {
                    Some(b)
                };
                let ft = lam.map_or(0.0, |lam| ble::transition_fraction(&a, &lam, sp, &p, false));
                // Hysteresis: a transition right at a node would otherwise alternate between
                // the two intervals, every change re-initializing the node. Upstream moves
                // need the transition point inside the interval by FT_HYSTERESIS, downstream
                // moves an amplification at the end node short of n_crit by the same share
                // of the interval's amplification
                let ft_max = if was_turb { 1.0 } else { 1.0 - FT_HYSTERESIS };
                let keep = was_turb
                    && lam.is_some_and(|lam| {
                        lam.s1 >= p.n_crit - FT_HYSTERESIS * (lam.s1 - a.s1).max(0.0)
                    });
                if ft < ft_max || keep || xi[k] >= self.s_forced[side] {
                    turb = true;
                    self.regime[ib] = Regime::Transition;
                    if !was_turb {
                        self.x[3 * ib] =
                            ble::transition_ctau(b.theta, b.h().clamp(1.4, p.h_tr_max), b.ue, &p);
                    }
                    // Far from its lag equation (e.g. C_tau of a separated turbulent start
                    // state), C_tau would only shrink by the relative-change limit per step:
                    // satisfy the equation by fixed-point iteration (the lag source depends
                    // weakly on C_tau)
                    let lag_residual = |c: f64| {
                        let b = Node {
                            s1: c,
                            ..self.node(NodeRef::Contour(ib))
                        };
                        ble::residuals(&a, &b, sp, Regime::Transition, &p)[0]
                    };
                    if lag_residual(self.x[3 * ib]).abs() > CTAU_RESET {
                        let mut c = self.x[3 * ib];
                        for _ in 0..20 {
                            c *= (-lag_residual(c)).clamp(-2.0, 2.0).exp();
                        }
                        self.x[3 * ib] = c;
                    }
                } else {
                    self.regime[ib] = Regime::Laminar;
                    if was_turb && let Some(lam) = lam {
                        self.x[3 * ib] = lam.s1;
                        // In separated flow the direct laminar solution is ill-conditioned:
                        // a large change of the mass defect would upset the edge velocities
                        // of the neighbours, so the node then keeps theta and m
                        if lam.h() <= LAMINAR_RESET_H
                            || (lam.m / b.m - 1.0).abs() <= LAMINAR_RESET_MAX
                        {
                            self.x[3 * ib + 1] = lam.theta;
                            self.x[3 * ib + 2] = self.sgn(ib) * lam.m;
                            changed = true;
                        }
                    }
                }
            }
        }
        if changed {
            self.update_velocity();
            self.update_stagnation_s();
        }
    }
}
