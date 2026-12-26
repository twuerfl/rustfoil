// SPDX-License-Identifier: MIT OR Apache-2.0

//! Starting solution by quasi-simultaneous sweeps: the boundary layers are marched with an edge
//! velocity that responds to the mass defect of the station being solved,
//! `u_e,i = U_i + D_ii m_i`, where `U_i` holds the inviscid velocity and the effect of all
//! other mass defects (upstream of the current sweep, downstream of the last one). The
//! station equations then have a solution in separated flow too, where the march with a
//! prescribed velocity is singular. Principle: A. E. P. Veldman, "New, quasi-simultaneous
//! method to calculate interacting boundary layers", AIAA Journal 19 (1981), 79-85; the
//! interaction law here is the diagonal of the project's own interaction matrices.

use super::*;

/// Largest factor by which theta and m of a station may change per sweep.
const CHANGE_MAX: f64 = 2.0;

/// Smallest edge velocity seen by a station during the sweeps.
const UE_MIN: f64 = 0.02;

impl System<'_> {
    /// One downstream sweep over both surfaces and the wake, taking over the share `relaxation`
    /// of the change of `theta` and `m`. Returns the largest relative change found.
    pub(super) fn quasi_simultaneous_sweep(&mut self, relaxation: f64) -> f64 {
        let p = self.p;
        let mut change: f64 = 0.0;
        for (side, (idx, xi)) in self.sides().into_iter().enumerate() {
            let k0 = self.first_interval(side);
            let mut turbulent = false;
            for k in k0..idx.len() {
                let i = idx[k];
                let r = NodeRef::Contour(i);
                let a = self.node(NodeRef::Contour(idx[k - 1]));
                let old = self.node(r);
                let (u0, g) = self.velocity_law(r);
                let sp = self.span(side, xi[k - 1], xi[k]);
                let solve = |guess: Node, regime: Regime| {
                    let guess = with_law(guess, u0, g);
                    ble::solve_interval_coupled(&a, guess, sp, regime, (u0, g), &p)
                        .filter(|b| b.ue > UE_MIN && b.h() > H_MIN_SURFACE)
                };
                // The state of the last sweep first, then the upstream one
                let up = Node {
                    m: a.m.max(1e-9),
                    ..a
                };
                let try_both = |regime: Regime, s1: f64| {
                    solve(Node { s1, ..old }, regime).or_else(|| solve(Node { s1, ..up }, regime))
                };
                let (regime, new) = if turbulent {
                    (Regime::Turbulent, try_both(Regime::Turbulent, a.s1))
                } else {
                    let lam = try_both(Regime::Laminar, a.s1);
                    let ft = lam.map_or(1.0, |l| ble::transition_fraction(&a, &l, sp, &p, false));
                    let n_end = lam.map_or(a.s1, |l| l.s1);
                    if ft >= 1.0 && n_end < p.n_crit && xi[k] < self.s_forced[side] {
                        (Regime::Laminar, lam)
                    } else {
                        turbulent = true;
                        let l = lam.unwrap_or(old);
                        let c =
                            ble::transition_ctau(l.theta, l.h().clamp(1.4, p.h_tr_max), l.ue, &p);
                        (Regime::Transition, try_both(Regime::Transition, c))
                    }
                };
                // Without a solution the upstream shape factor and thickness are kept
                let new = new.unwrap_or_else(|| {
                    let ue = old.ue.max(UE_MIN);
                    let s1 = match regime {
                        Regime::Transition => {
                            ble::transition_ctau(a.theta, a.h().clamp(1.4, p.h_tr_max), ue, &p)
                        }
                        _ => a.s1,
                    };
                    Node {
                        s1,
                        theta: a.theta,
                        m: a.h().clamp(1.3, 10.0) * a.theta * ue,
                        ue,
                    }
                });
                self.regime[i] = regime;
                change = change.max(self.take_over(r, old, new, relaxation));
            }
        }
        for k in 1..self.nw {
            let r = NodeRef::Wake(k);
            let mut a = self.node(NodeRef::Wake(k - 1));
            if k == 1 {
                a = self.wake_start();
            }
            a.ue = a.ue.max(UE_MIN);
            let mut old = self.node(r);
            old.ue = self.velocity(r).max(UE_MIN);
            let law = self.velocity_law(r);
            let sp = self.wake_span(k);
            let solve = |guess: Node| {
                ble::solve_interval_coupled(
                    &a,
                    with_law(guess, law.0, law.1),
                    sp,
                    Regime::Wake,
                    law,
                    &p,
                )
                .filter(|b| b.ue > UE_MIN && b.h() > 1.0)
            };
            let new = solve(old).or_else(|| solve(a)).unwrap_or(a);
            change = change.max(self.take_over(r, old, new, relaxation));
        }
        change
    }

    /// Edge velocity of a node as `u0 + g m` of its own mass defect `m`, all others held.
    fn velocity_law(&self, r: NodeRef) -> (f64, f64) {
        let (inviscid, col, sign) = match r {
            NodeRef::Contour(i) => (self.sgn(i) * self.inter.gamma_inv[i], i, self.sgn(i)),
            NodeRef::Wake(k) => (self.inter.uw_inv[k], self.n + k - 1, 1.0),
        };
        let own = self.m_off + col;
        let row = |c: usize| match r {
            NodeRef::Contour(i) => self.inter.dgamma[(i, c)],
            NodeRef::Wake(k) => self.inter.duw[(k, c)],
        };
        // `m_ext` is kept up to date by `take_over`
        let others: f64 = (0..self.n_mg())
            .filter(|&c| c != own)
            .map(|c| row(c) * self.m_ext[c])
            .sum();
        let s = match r {
            NodeRef::Contour(i) => self.sgn(i),
            NodeRef::Wake(_) => 1.0,
        };
        // A negative own response would make the law unstable; it is dropped then
        (inviscid + s * others, (s * sign * row(own)).max(0.0))
    }

    /// Trailing-edge states joined to the first wake node.
    fn wake_start(&mut self) -> Node {
        let (nu, nl) = (
            self.node(NodeRef::Contour(0)),
            self.node(NodeRef::Contour(self.n - 1)),
        );
        let (cu, cl) = (self.te_ctau(0), self.te_ctau(self.n - 1));
        let theta = nu.theta + nl.theta;
        self.set_node(
            NodeRef::Wake(0),
            (cu * nu.theta + cl * nl.theta) / theta,
            theta,
        );
        let mut a = self.node(NodeRef::Wake(0));
        a.ue = self.velocity(NodeRef::Wake(0));
        a
    }

    /// Edge velocity of a node with the present mass defects.
    fn velocity(&self, r: NodeRef) -> f64 {
        let (inviscid, s) = match r {
            NodeRef::Contour(i) => (self.sgn(i) * self.inter.gamma_inv[i], self.sgn(i)),
            NodeRef::Wake(k) => (self.inter.uw_inv[k], 1.0),
        };
        inviscid
            + s * (0..self.n_mg())
                .map(|c| {
                    self.m_ext[c]
                        * match r {
                            NodeRef::Contour(i) => self.inter.dgamma[(i, c)],
                            NodeRef::Wake(k) => self.inter.duw[(k, c)],
                        }
                })
                .sum::<f64>()
    }

    /// Store the relaxed state of a station, its mass defect and its velocity; returns the
    /// relative change.
    fn take_over(&mut self, r: NodeRef, old: Node, new: Node, relaxation: f64) -> f64 {
        let mix = |o: f64, n: f64| {
            if o > 0.0 {
                o + relaxation * (n.clamp(o / CHANGE_MAX, o * CHANGE_MAX) - o)
            } else {
                n
            }
        };
        let (theta, m) = (mix(old.theta, new.theta), mix(old.m, new.m));
        self.set_node(r, new.s1, theta);
        let b = self.base(r);
        let (sign, col) = match r {
            NodeRef::Contour(i) => (self.sgn(i), i),
            NodeRef::Wake(k) => (1.0, self.n + k - 1),
        };
        self.x[b + 2] = sign * m;
        self.m_ext[self.m_off + col] = sign * m;
        let ue = self.velocity(r).max(UE_MIN);
        match r {
            NodeRef::Contour(i) => self.gamma[i] = self.sgn(i) * ue,
            NodeRef::Wake(k) => self.uw[k] = ue,
        }
        (new.theta / old.theta - 1.0)
            .abs()
            .max((new.m / old.m - 1.0).abs())
    }
}

/// `guess` with an edge velocity on the law `u0 + g m`, at its shape factor.
fn with_law(guess: Node, u0: f64, g: f64) -> Node {
    let dstar = guess.h().clamp(1.2, 10.0) * guess.theta;
    // u = u0 + g dstar u
    let q = 1.0 - g * dstar;
    let ue = if q > 0.1 { u0 / q } else { guess.ue }.max(UE_MIN);
    Node {
        ue,
        m: ue * dstar,
        ..guess
    }
}
