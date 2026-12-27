// SPDX-License-Identifier: MIT OR Apache-2.0

//! Starting solutions of the Newton iteration.

use super::*;
use crate::turbulent::{self, TurbState};

/// Number of wake nodes for an element of `n` contour nodes.
pub(super) fn wake_nodes(n: usize) -> usize {
    let nodes = (n / 5).max(20);
    (nodes as f64 * crate::study::current().wake_node_factor).round() as usize
}

impl<'a> System<'a> {
    /// Coupled system at `alpha_deg` with its starting solution (see `solve`).
    pub(super) fn start(
        solver: &CachedSolver<'a>,
        alpha_deg: f64,
        p: Params,
        xtr: [f64; 2],
        start: Start<'_>,
    ) -> Self {
        let inter = solver.interaction(alpha_deg);
        let mut sys = System::new(&solver.solver.airfoil, inter, p, xtr, 0, 0);
        sys.initialize(start);
        sys
    }

    /// System of an element with the interaction matrices `inter` (wake included), all
    /// unknowns zero; see `System` for `x_off` and `m_off`.
    pub(super) fn new(
        airfoil: &'a Airfoil,
        inter: Rc<Interaction>,
        p: Params,
        xtr: [f64; 2],
        x_off: usize,
        m_off: usize,
    ) -> Self {
        let n = airfoil.points.len();
        let nw = inter.wake.points.len();
        let (stag_index, stag_s) = crate::panel::front_stagnation(airfoil, &inter.gamma_inv);
        System {
            airfoil,
            x_off,
            m_off,
            m_ext: vec![0.0; inter.dgamma.ncols()],
            p,
            n,
            nw,
            xtr,
            s_forced: [f64::INFINITY; 2],
            stag_index: stag_index.clamp(1, n - 3),
            stag_s,
            stag_zone: [false; 2],
            stag_zone_index: usize::MAX,
            regime: vec![Regime::Laminar; n],
            x: vec![0.0; 3 * n + 2 + 3 * (nw - 1)],
            gamma: inter.gamma_inv.clone(),
            uw: inter.uw_inv.clone(),
            inv_courant: 0.0,
            h_min_wake: iteration::H_MIN_WAKE,
            inter,
        }
    }

    /// Starting solution (see `solve`).
    pub(super) fn initialize(&mut self, start: Start<'_>) {
        let march = self.load_start(start);
        self.finish_start(march);
    }

    /// First part of `initialize`: the starting states. Returns whether they come from a
    /// local march.
    pub(super) fn load_start(&mut self, start: Start<'_>) -> bool {
        match start {
            Start::Previous(state) if state.x.len() == self.x.len() => {
                // Converged state of a neighbouring operating point: same unknowns, the
                // stagnation point moves to its new panel below
                self.x.clone_from(&state.x);
                self.regime.clone_from(&state.regime);
                self.stag_index = state.stag_index;
                self.update_velocity();
                false
            }
            Start::Previous(_) | Start::March => {
                self.locate_stagnation();
                self.forced_transition();
                self.initial_march();
                true
            }
            Start::Hybrid(bl) => {
                self.locate_stagnation();
                self.forced_transition();
                self.initial_from(bl);
                false
            }
        }
    }

    /// Second part of `initialize`: stagnation point, forced transition, first nodes and
    /// regimes for the loaded states.
    pub(super) fn finish_start(&mut self, march: bool) {
        self.locate_stagnation();
        self.forced_transition();
        self.reset_first_nodes();
        self.update_velocity();
        self.update_stagnation_s();
        if march {
            self.update_regimes();
        } else {
            // Keep the transition points of the starting solution for the first step (with
            // its states, the amplification can fall short of n_crit there)
            self.mark_transition_nodes();
        }
    }

    /// Starting solution: local march with the inviscid edge velocity on both surfaces and
    /// along the wake.
    fn initial_march(&mut self) {
        let p = self.p;
        for (side, (idx, xi)) in self.sides().into_iter().enumerate() {
            let mut stations: Vec<(f64, f64)> = idx
                .iter()
                .zip(&xi)
                .map(|(&i, &s)| (s, (self.sgn(i) * self.inter.gamma_inv[i]).max(1e-3)))
                .collect();
            // The inviscid velocity drops towards the trailing-edge stagnation value over the
            // last panel; the wake displacement of the coupled solution removes that drop.
            // Marched through it, the layer separates within one panel, and the resulting
            // jump of the mass defect induces reversed flow at the next node.
            let k = stations.len();
            if k >= 2 {
                stations[k - 1].1 = stations[k - 1].1.max(stations[k - 2].1);
            }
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
        let pts = &self.airfoil.points;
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
                    g_b: self.p.g_b,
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

    /// Starting solution from the boundary layers `c` (e.g. of a neighbouring incidence)
    /// with the stagnation point moved to arc length `stag_s`: on each surface, the arc
    /// length from the stagnation point to the trailing edge is mapped linearly onto that of
    /// `c`, and the contour states are interpolated linearly in it, laminar nodes from the
    /// laminar and turbulent nodes from the turbulent nodes of `c` only (the transition
    /// point keeps its relative position); wake states linearly in the wake arc length.
    pub(super) fn initial_stretched(&mut self, c: BlProfile<'_>, stag_s: f64) {
        let sol = c.sol;
        let (n, nc) = (self.n, c.s.len());
        self.stag_s = stag_s;
        self.stag_index = (1..n - 2)
            .find(|&i| self.airfoil.s[i + 1] > self.stag_s)
            .unwrap_or(n - 3);
        // Arc length of `c` per unit arc length of this contour, from the stagnation point
        let scales = [
            sol.stag_s / stag_s,
            (c.s[nc - 1] - sol.stag_s) / (self.airfoil.s[n - 1] - stag_s),
        ];
        let source_sides = [
            (0..=sol.stag_index).rev().collect::<Vec<_>>(),
            (sol.stag_index + 1..nc).collect(),
        ];
        for (side, (idx, xi)) in self.sides().into_iter().enumerate() {
            for (&i, &x) in idx.iter().zip(&xi) {
                let x = x * scales[side];
                let turb = x > sol.s_tr[side];
                let profile = |all: bool| -> Vec<(f64, Node)> {
                    source_sides[side]
                        .iter()
                        .filter(|&&j| all || sol.turbulent[j] == turb)
                        .map(|&j| ((c.s[j] - sol.stag_s).abs(), sol.nodes[j]))
                        .collect()
                };
                let mut pts = profile(false);
                if pts.is_empty() {
                    pts = profile(true);
                }
                let nd = interpolate_node(&pts, x);
                self.set_node(NodeRef::Contour(i), nd.s1, nd.theta);
                self.x[3 * i + 2] = self.sgn(i) * nd.m;
                self.regime[i] = if turb {
                    Regime::Turbulent
                } else {
                    Regime::Laminar
                };
            }
        }
        let pts: Vec<(f64, Node)> = c
            .wake_s
            .iter()
            .copied()
            .zip(sol.wake.iter().copied())
            .collect();
        for k in 0..self.nw {
            let nd = interpolate_node(&pts, self.inter.wake.s[k]);
            let r = NodeRef::Wake(k);
            self.set_node(r, nd.s1, nd.theta);
            if k > 0 {
                let b = self.base(r);
                self.x[b + 2] = nd.m;
            }
        }
        self.update_velocity();
    }

    /// Limit the displacement of the marched states to that of attached layers in the inviscid
    /// flow (largest shape factors `laminar`, `turbulent`); the wake gets the momentum thickness
    /// of the trailing edge.
    pub(super) fn cap_shape(&mut self, laminar: f64, turbulent: f64) {
        for i in 0..self.n {
            let h = if self.is_turbulent(i) {
                turbulent
            } else {
                laminar
            };
            let ue = (self.sgn(i) * self.inter.gamma_inv[i]).max(1e-3);
            let m = self.x[3 * i + 2].abs().min(h * ue * self.x[3 * i + 1]);
            self.x[3 * i + 2] = self.sgn(i) * m;
        }
        let theta = self.x[1] + self.x[3 * (self.n - 1) + 1];
        for k in 0..self.nw {
            let b = self.base(NodeRef::Wake(k));
            self.x[b + 1] = theta;
            if k > 0 {
                self.x[b + 2] = turbulent * self.inter.uw_inv[k].max(1e-3) * theta;
            }
        }
        self.update_velocity();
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

/// Linear interpolation of the states `pts` (abscissa, node; ascending abscissae) at `x`,
/// constant beyond the ends.
fn interpolate_node(pts: &[(f64, Node)], x: f64) -> Node {
    let k = pts.partition_point(|p| p.0 < x);
    if k == 0 || k == pts.len() {
        return pts[k.min(pts.len() - 1)].1;
    }
    let ((xa, a), (xb, b)) = (pts[k - 1], pts[k]);
    let f = ((x - xa) / (xb - xa).max(1e-14)).clamp(0.0, 1.0);
    let lerp = |u: f64, v: f64| u + f * (v - u);
    Node {
        s1: lerp(a.s1, b.s1),
        theta: lerp(a.theta, b.theta),
        m: lerp(a.m, b.m),
        ue: lerp(a.ue, b.ue),
    }
}
