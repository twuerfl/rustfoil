// SPDX-License-Identifier: MIT OR Apache-2.0

//! Starting solutions of the Newton iteration.

use super::*;
use crate::turbulent::{self, TurbState};

impl<'a> System<'a> {
    /// Coupled system at `alpha_deg` with its starting solution (see `solve`).
    pub(super) fn start(
        solver: &'a PanelSolver,
        alpha_deg: f64,
        p: Params,
        xtr: [f64; 2],
        start: Start<'_>,
    ) -> Self {
        let n = solver.n_nodes;
        let nw = (n / 5).max(20);
        let inter = solver.interaction(alpha_deg, nw);
        let inv = solver.solve_alpha(alpha_deg, 0.0);
        let mut sys = System {
            solver,
            p,
            n,
            nw,
            xtr,
            s_forced: [f64::INFINITY; 2],
            stag_index: inv.stag_index.clamp(1, n - 3),
            stag_s: inv.stag_s,
            stag_zone: [false; 2],
            stag_zone_index: usize::MAX,
            regime: vec![Regime::Laminar; n],
            x: vec![0.0; 3 * n + 2 + 3 * (nw - 1)],
            gamma: inter.gamma_inv.clone(),
            uw: inter.uw_inv.clone(),
            inter,
        };
        let mut march = false;
        match start {
            Start::Previous(state) if state.x.len() == sys.x.len() => {
                // Converged state of a neighbouring operating point: same unknowns, the
                // stagnation point moves to its new panel below
                sys.x.clone_from(&state.x);
                sys.regime.clone_from(&state.regime);
                sys.stag_index = state.stag_index;
                sys.update_velocity();
            }
            Start::Previous(_) => {
                sys.locate_stagnation();
                sys.forced_transition();
                sys.initial_march();
                march = true;
            }
            Start::Hybrid(bl) => {
                sys.locate_stagnation();
                sys.forced_transition();
                sys.initial_from(bl);
            }
        }
        sys.locate_stagnation();
        sys.forced_transition();
        sys.reset_first_nodes();
        sys.update_velocity();
        sys.update_stagnation_s();
        if march {
            sys.update_regimes();
        } else {
            // Keep the transition points of the starting solution for the first step (with
            // its states, the amplification can fall short of n_crit there)
            sys.mark_transition_nodes();
        }
        sys
    }

    /// Starting solution: local march with the inviscid edge velocity on both surfaces and
    /// along the wake.
    fn initial_march(&mut self) {
        let p = self.p;
        for (side, (idx, xi)) in self.sides().into_iter().enumerate() {
            let stations: Vec<(f64, f64)> = idx
                .iter()
                .zip(&xi)
                .map(|(&i, &s)| (s, (self.sgn(i) * self.inter.gamma_inv[i]).max(1e-3)))
                .collect();
            let (nodes, regimes) = ble::march_direct(&stations, &p, self.s_forced[side]);
            for (k, &i) in idx.iter().enumerate() {
                let nd = nodes[k];
                self.set_node(NodeRef::Contour(i), nd.s1, nd.theta);
                self.x[3 * i + 2] = self.sgn(i) * nd.m;
                self.regime[i] = regimes[k];
            }
        }
        self.update_velocity();
        self.march_wake();
    }

    /// Starting solution from a boundary-layer solution of the displacement-body coupling
    /// (stations at the contour nodes); the wake is marched with the inviscid wake velocity.
    fn initial_from(&mut self, surfaces: [&SurfaceBoundaryLayer; 2]) {
        let pts = &self.solver.airfoil.points;
        let mut found = vec![false; self.n];
        for st in surfaces.iter().flat_map(|bl| bl.stations.iter()) {
            let Some(i) = (0..self.n).find(|&i| (pts[i].x - st.x).hypot(pts[i].y - st.y) < 1e-9)
            else {
                continue;
            };
            let theta = st.theta.max(1e-7);
            let h = (st.delta_star / theta).clamp(H_MIN_SURFACE, 10.0);
            let ue = st.ue.max(1e-3);
            let s1 = if st.turbulent {
                let ts = TurbState {
                    theta,
                    h: h.max(1.05),
                    ctau: 0.0,
                };
                turbulent::closure(&ts, self.p.re, ue).cq.powi(2).max(1e-6)
            } else {
                st.n_amp
            };
            self.set_node(NodeRef::Contour(i), s1, theta);
            self.x[3 * i + 2] = self.sgn(i) * ue * h * theta;
            self.regime[i] = if st.turbulent {
                Regime::Turbulent
            } else {
                Regime::Laminar
            };
            found[i] = true;
        }
        // Nodes without a station (next to the stagnation point): copy the neighbour
        for (idx, _) in self.sides() {
            for k in 1..idx.len() {
                if !found[idx[k]] && found[idx[k - 1]] {
                    let b = self.base(NodeRef::Contour(idx[k - 1]));
                    let (s1, th, m) = (self.x[b], self.x[b + 1], self.x[b + 2]);
                    self.set_node(NodeRef::Contour(idx[k]), s1, th);
                    self.x[3 * idx[k] + 2] = self.sgn(idx[k]) * self.sgn(idx[k - 1]) * m;
                    self.regime[idx[k]] = self.regime[idx[k - 1]];
                    found[idx[k]] = true;
                }
            }
        }
        self.update_velocity();
        self.reset_first_nodes();
        self.update_velocity();
        self.march_wake();
    }

    /// Wake starting solution: trailing-edge states, march with the inviscid wake velocity.
    fn march_wake(&mut self) {
        let p = self.p;
        let (nu, nl) = (
            self.node(NodeRef::Contour(0)),
            self.node(NodeRef::Contour(self.n - 1)),
        );
        let (cu, cl) = (self.te_ctau(0), self.te_ctau(self.n - 1));
        let theta = nu.theta + nl.theta;
        let mut a = Node {
            s1: (cu * nu.theta + cl * nl.theta) / theta,
            theta,
            m: nu.m + nl.m,
            ue: self.inter.uw_inv[0],
        };
        self.set_node(NodeRef::Wake(0), a.s1, a.theta);
        for k in 1..self.nw {
            let guess = Node {
                ue: self.inter.uw_inv[k],
                ..a
            };
            let b = ble::solve_interval_any(&a, guess, self.wake_span(k), Regime::Wake, &p)
                .unwrap_or(guess);
            let r = NodeRef::Wake(k);
            self.set_node(r, b.s1, b.theta);
            let bs = self.base(r);
            self.x[bs + 2] = b.m;
            a = b;
        }
        self.update_velocity();
    }
}
