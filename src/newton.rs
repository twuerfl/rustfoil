// SPDX-License-Identifier: MIT OR Apache-2.0

//! Simultaneous (Newton) viscous-inviscid coupling.
//!
//! Unknowns per boundary-layer node: `n` or `C_tau`, `theta` and the contour-signed mass
//! defect `M` (`M = -m` on the upper surface, `M = m` on the lower surface, `m = u_e delta*`
//! in the wake). The edge velocity follows from the interaction matrices of
//! `crate::interaction`, `gamma = gamma_inv + D M`, so the boundary-layer equations of
//! `crate::bl_equations` and the potential flow are solved together. Equations per node:
//!
//! - first node of each surface: stagnation-point similarity solution,
//! - every further surface or wake node: the three interval residuals from its upstream
//!   neighbour,
//! - first wake node: `theta` and `C_tau` from the two trailing-edge states (its mass defect
//!   is the sum of the trailing-edge values).
//!
//! The front stagnation point, the regime of each interval (laminar, transition, turbulent)
//! and the laminar fraction of the transition interval are updated between Newton steps.
//! The starting solution is a local march with the inviscid edge velocity.

#![allow(clippy::needless_range_loop)] // index form is clearer for the coupled system

use crate::bl_equations::{self as ble, Node, Params, Regime, Span};
use crate::bordered_lu::{BorderedLu, BorderedMatrix};
use crate::boundary_layer::{
    AeroPointResult, BlStation, OperatingConditions, PolarType, SolverMode, SurfaceBoundaryLayer,
};
use crate::error::Result;
use crate::interaction::Interaction;
use crate::panel::PanelSolver;
use crate::turbulent::{self, TurbState};
use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};
use std::cell::OnceCell;

/// Maximum number of Newton iterations.
const MAX_NEWTON: usize = 60;

/// Continuation for points not converging directly: the largest shape factor of the
/// transition shear stress starts at `H_TR_HOMOTOPY_START` (or its actual value, if
/// smaller), the additional amplification in separated flow at zero and the factor on the
/// transition shear stress at one; all are then moved to their actual values in the steps
/// `HOMOTOPY_STEPS` of the homotopy parameter.
const H_TR_HOMOTOPY_START: f64 = 6.0;
const HOMOTOPY_STEPS: [f64; 2] = [0.5, 1.0];

/// Detection of period-2 cycles (relative change of the largest residual over two
/// iterations) and the step factor applied then.
const CYCLE_TOL: f64 = 1e-3;
const CYCLE_DAMPING: f64 = 0.5;

/// Largest number of step halvings for a step moving a transition point to another interval.
const TR_HALVINGS: usize = 2;

/// Smallest factor by which `C_tau` may decrease in one step.
const CTAU_CLIP: f64 = 0.1;

/// Hysteresis of the transition interval: a transition moves upstream only if it lies
/// inside the upstream interval by this fraction, downstream only if the amplification at
/// the end node falls short of n_crit by this share of the interval's amplification.
const FT_HYSTERESIS: f64 = 0.05;

/// Largest number of iterations with the transition nodes held.
const FREEZE_MAX: usize = 30;

/// Convergence limit of the largest relative Newton update of `theta` and `m`.
const NEWTON_TOL: f64 = 2e-6;

/// Largest change of the contour velocity per Newton step.
const DGAMMA_MAX: f64 = 0.15;

/// Smallest distance of the stagnation point from a node, as a fraction of the panel.
const STAG_FRAC_MIN: f64 = 1e-6;

/// Largest increase and decrease of the amplification exponent in one Newton step (as in
/// XFOIL: amplification grows fast in laminar separation bubbles).
const DN_MAX_UP: f64 = 15.0;
const DN_MAX_DOWN: f64 = 5.0;

/// Nodes closer to the stagnation point than this fraction of the stagnation panel only
/// follow the similarity solution (see `System::first_interval`).
const STAG_ZONE: f64 = 0.2;
const STAG_ZONE_HYSTERESIS: f64 = 0.05;

/// Residual of the lag equation (in ln C_tau) of a transition node above which its C_tau
/// is reset to satisfy the equation.
const CTAU_RESET: f64 = 0.7;

/// Smallest step fraction tried when halving a step that leads to unphysical states.
const RLX_MIN: f64 = 0.02;

/// Largest relative increase of theta, delta* and C_tau per step.
const REL_UP: f64 = 2.0;

/// Lower limit of the shape factor of a valid surface state.
const H_MIN_SURFACE: f64 = 1.05;

/// Smallest incidence step [deg] of the continuation between operating points.
const CONT_STEP_MIN: f64 = 0.25;

/// Smallest admissible shape factor in the wake.
const H_MIN_WAKE: f64 = 1.01;

/// Node of the coupled system.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NodeRef {
    Contour(usize),
    Wake(usize),
}

/// Converged (or last) state of the coupled solution.
#[derive(Debug, Clone)]
pub(crate) struct NewtonSolution {
    /// Viscous contour velocity (signed, contour direction).
    pub gamma: Vec<f64>,
    /// Boundary-layer state at every contour node.
    pub nodes: Vec<Node>,
    /// Turbulent flag of every contour node.
    pub turbulent: Vec<bool>,
    /// Wake nodes (node 0 at the trailing edge).
    pub wake: Vec<Node>,
    /// Last upper-surface node index (upper surface: `0..=stag_index`).
    pub stag_index: usize,
    /// Arc length of the front stagnation point.
    pub stag_s: f64,
    /// Arc length of transition from the stagnation point (upper, lower; infinite if laminar).
    pub s_tr: [f64; 2],
    pub converged: bool,
    pub iterations: usize,
    /// Final iterate, as starting state for a neighbouring operating point.
    pub state: NewtonState,
}

/// Unknowns, regimes and stagnation panel of a Newton iterate at incidence `alpha`.
#[derive(Debug, Clone)]
pub(crate) struct NewtonState {
    alpha: f64,
    x: Vec<f64>,
    regime: Vec<Regime>,
    stag_index: usize,
}

/// Starting solution of the Newton iteration.
#[derive(Clone, Copy)]
pub(crate) enum Start<'b> {
    /// Displacement-body boundary layer (upper, lower surface).
    Hybrid([&'b SurfaceBoundaryLayer; 2]),
    /// Converged state of a neighbouring operating point.
    Previous(&'b NewtonState),
}

struct System<'a> {
    solver: &'a PanelSolver,
    inter: Interaction,
    p: Params,
    n: usize,
    nw: usize,
    /// Forced transition arc length per side, measured from the stagnation point.
    xtr: [f64; 2],
    s_forced: [f64; 2],
    stag_index: usize,
    stag_s: f64,
    /// Whether the first node of each surface lies in the stagnation zone (see
    /// `first_interval`), and the stagnation panel this was determined for.
    stag_zone: [bool; 2],
    stag_zone_index: usize,
    /// Regime of the interval ending at each contour node (first nodes: laminar).
    regime: Vec<Regime>,
    x: Vec<f64>,
    gamma: Vec<f64>,
    uw: Vec<f64>,
}

impl<'a> System<'a> {
    /// Coupled system at `alpha_deg` with its starting solution (see `solve`).
    fn start(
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

    /// Regime of the first turbulent node of each surface: transition interval.
    fn mark_transition_nodes(&mut self) {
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

    fn dim(&self) -> usize {
        3 * self.n + 2 + 3 * (self.nw - 1)
    }

    fn n_m(&self) -> usize {
        self.n + self.nw - 1
    }

    /// Marks the mass-defect columns of the Jacobian (dense through the edge velocities).
    fn dense_columns(&self) -> Vec<bool> {
        let mut dense = vec![false; self.dim()];
        for c in 0..self.n_m() {
            dense[self.m_col(c)] = true;
        }
        dense
    }

    fn base(&self, r: NodeRef) -> usize {
        match r {
            NodeRef::Contour(i) => 3 * i,
            NodeRef::Wake(0) => 3 * self.n,
            NodeRef::Wake(k) => 3 * self.n + 2 + 3 * (k - 1),
        }
    }

    /// Position of mass-defect column `c` of the interaction matrices in `x`.
    fn m_col(&self, c: usize) -> usize {
        if c < self.n {
            3 * c + 2
        } else {
            self.base(NodeRef::Wake(c - self.n + 1)) + 2
        }
    }

    /// Interval ending at wake node `k`; wake arc lengths continue the surface arc length
    /// from the stagnation point (mean of both surfaces at the trailing edge).
    fn wake_span(&self, k: usize) -> Span {
        let s_te = 0.5 * self.solver.airfoil.s[self.n - 1];
        let ws = &self.inter.wake.s;
        Span::new(s_te + ws[k - 1], s_te + ws[k])
    }

    fn upper(&self, i: usize) -> bool {
        i <= self.stag_index
    }

    /// Sign relating the contour velocity / mass defect to the boundary-layer values.
    fn sgn(&self, i: usize) -> f64 {
        if self.upper(i) { -1.0 } else { 1.0 }
    }

    /// Mass defect `m` of a node as a combination of entries of `x`.
    fn m_terms(&self, r: NodeRef) -> Vec<(usize, f64)> {
        match r {
            NodeRef::Contour(i) => vec![(3 * i + 2, self.sgn(i))],
            NodeRef::Wake(0) => vec![(3 * (self.n - 1) + 2, 1.0), (2, -1.0)],
            NodeRef::Wake(_) => vec![(self.base(r) + 2, 1.0)],
        }
    }

    /// Derivative of the edge velocity of a node with respect to mass-defect column `c`.
    fn due_dm(&self, r: NodeRef, c: usize) -> f64 {
        match r {
            NodeRef::Contour(i) => self.sgn(i) * self.inter.dgamma[(i, c)],
            NodeRef::Wake(k) => self.inter.duw[(k, c)],
        }
    }

    fn mvec(&self) -> Vec<f64> {
        (0..self.n_m()).map(|c| self.x[self.m_col(c)]).collect()
    }

    fn update_velocity(&mut self) {
        let m = self.mvec();
        let nm = m.len();
        self.gamma = (0..self.n)
            .map(|i| {
                self.inter.gamma_inv[i]
                    + (0..nm)
                        .map(|c| self.inter.dgamma[(i, c)] * m[c])
                        .sum::<f64>()
            })
            .collect();
        self.uw = (0..self.nw)
            .map(|k| {
                self.inter.uw_inv[k] + (0..nm).map(|c| self.inter.duw[(k, c)] * m[c]).sum::<f64>()
            })
            .collect();
    }

    fn node(&self, r: NodeRef) -> Node {
        let b = self.base(r);
        let m: f64 = self.m_terms(r).iter().map(|&(j, w)| w * self.x[j]).sum();
        let ue = match r {
            NodeRef::Contour(i) => self.sgn(i) * self.gamma[i],
            NodeRef::Wake(k) => self.uw[k],
        };
        Node {
            s1: self.x[b],
            theta: self.x[b + 1],
            m,
            ue,
        }
    }

    fn set_node(&mut self, r: NodeRef, s1: f64, theta: f64) {
        let b = self.base(r);
        self.x[b] = s1;
        self.x[b + 1] = theta;
    }

    /// Contour indices of both surfaces in marching order and their arc lengths from the
    /// stagnation point.
    fn sides(&self) -> [(Vec<usize>, Vec<f64>); 2] {
        let s = &self.solver.airfoil.s;
        let up: Vec<usize> = (0..=self.stag_index).rev().collect();
        let lo: Vec<usize> = (self.stag_index + 1..self.n).collect();
        let xi = |idx: &[usize]| idx.iter().map(|&i| (s[i] - self.stag_s).abs()).collect();
        let (xu, xl) = (xi(&up), xi(&lo));
        [(up, xu), (lo, xl)]
    }

    /// Locate the stagnation point from the current contour velocity. Returns true if the
    /// node layout changed.
    fn locate_stagnation(&mut self) -> bool {
        let n = self.n;
        let le = self.solver.airfoil.le_index;
        let lo = le.saturating_sub(n / 4).max(1);
        let hi = (le + n / 4).min(n - 3);
        // Keep the current panel while it encloses the sign change
        let cur = self.stag_index;
        if self.gamma[cur] <= 0.0 && self.gamma[cur + 1] >= 0.0 {
            self.update_stagnation_s();
            return false;
        }
        // Sign change closest to the previous stagnation point
        let mut best: Option<usize> = None;
        for i in lo..=hi {
            if self.gamma[i] < 0.0 && self.gamma[i + 1] >= 0.0 {
                let better = best.is_none_or(|b: usize| {
                    i.abs_diff(self.stag_index) < b.abs_diff(self.stag_index)
                });
                if better {
                    best = Some(i);
                }
            }
        }
        let i = best.unwrap_or(self.stag_index);
        let changed = i != self.stag_index;
        // Nodes changing surface keep their (laminar) state; the contour-oriented mass
        // defect changes sign
        for k in i.min(self.stag_index) + 1..=i.max(self.stag_index) {
            self.x[3 * k] = 0.0;
            self.x[3 * k + 2] = -self.x[3 * k + 2];
            self.regime[k] = Regime::Laminar;
        }
        self.stag_index = i;
        self.update_stagnation_s();
        changed
    }

    /// Stagnation-point arc length between the nodes `stag_index` and `stag_index + 1`
    /// (linear interpolation of the contour velocity).
    fn update_stagnation_s(&mut self) {
        let s = &self.solver.airfoil.s;
        let i = self.stag_index;
        let frac = self.stagnation_fraction().0;
        self.stag_s = s[i] + frac * (s[i + 1] - s[i]);
        // Distances of the first nodes in panel lengths; switching the first interval is
        // not smooth, a hysteresis band keeps Newton from cycling across the threshold
        let fresh = self.stag_zone_index != i;
        for (zone, d) in self.stag_zone.iter_mut().zip([frac, 1.0 - frac]) {
            *zone = if fresh {
                d < STAG_ZONE
            } else if *zone {
                d < STAG_ZONE + STAG_ZONE_HYSTERESIS
            } else {
                d < STAG_ZONE - STAG_ZONE_HYSTERESIS
            };
        }
        self.stag_zone_index = i;
    }

    /// Position of the stagnation point within its panel, `|g0| / (|g0| + |g1|)` (linear
    /// interpolation; continuous within the hysteresis band of a slightly wrong sign), and
    /// its derivatives with respect to the two nodal velocities.
    fn stagnation_fraction(&self) -> (f64, f64, f64) {
        let i = self.stag_index;
        let (g0, g1) = (self.gamma[i], self.gamma[i + 1]);
        let (a0, a1) = (g0.abs(), g1.abs());
        let sum = a0 + a1;
        if sum < 1e-12 {
            return (0.5, 0.0, 0.0);
        }
        let frac = a0 / sum;
        if !(STAG_FRAC_MIN..=1.0 - STAG_FRAC_MIN).contains(&frac) {
            return (frac.clamp(STAG_FRAC_MIN, 1.0 - STAG_FRAC_MIN), 0.0, 0.0);
        }
        let d0 = g0.signum() * a1 / (sum * sum);
        let d1 = -g1.signum() * a0 / (sum * sum);
        (frac, d0, d1)
    }

    fn forced_transition(&mut self) {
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

    /// Re-initialise the first node of each surface (after a stagnation-point shift).
    fn reset_first_nodes(&mut self) {
        let k = self.stagnation_gradient();
        for (side, (idx, xi)) in self.sides().into_iter().enumerate() {
            let mut nodes = vec![(idx[0], k)];
            if self.first_interval(side) == 2 {
                let ue = self.node(NodeRef::Contour(idx[1])).ue;
                nodes.push((idx[1], (ue / xi[1]).max(1e-6)));
            }
            for (i, k) in nodes {
                let ue = self.node(NodeRef::Contour(i)).ue;
                let st = ble::similarity_node(k, ue, self.p.re);
                self.set_node(NodeRef::Contour(i), 0.0, st.theta);
                self.x[3 * i + 2] = self.sgn(i) * st.m;
            }
        }
    }

    /// Velocity gradient `du_e/ds` at the stagnation point from the two enclosing nodes.
    fn stagnation_gradient(&self) -> f64 {
        let i = self.stag_index;
        let s = &self.solver.airfoil.s;
        ((self.gamma[i + 1] - self.gamma[i]) / (s[i + 1] - s[i])).max(1e-6)
    }

    /// Determine the regime of every interval from the current iterate; nodes changing
    /// between laminar and turbulent get a consistent first variable.
    fn update_regimes(&mut self) {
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
                        self.x[3 * ib + 1] = lam.theta;
                        self.x[3 * ib + 2] = self.sgn(ib) * lam.m;
                        changed = true;
                    }
                }
            }
        }
        if changed {
            self.update_velocity();
            self.update_stagnation_s();
        }
    }

    /// First boundary-layer interval of surface `side`: 2 if the first node lies within
    /// `STAG_ZONE` panel lengths of the stagnation point (the interval to it would be
    /// singular), else 1.
    fn first_interval(&self, side: usize) -> usize {
        if self.stag_zone[side] { 2 } else { 1 }
    }

    /// Whether all boundary-layer states (except the similarity nodes) are physical: positive
    /// thicknesses and edge velocities, shape factor above its lower limit.
    fn states_valid(&self) -> bool {
        let simi = self.similarity_nodes();
        (0..self.n)
            .map(NodeRef::Contour)
            .filter(|r| !simi.contains(r))
            .all(|r| {
                let nd = self.node(r);
                nd.theta > 0.0 && nd.ue > 0.0 && nd.m > H_MIN_SURFACE * nd.ue * nd.theta
            })
    }

    /// Raise the displacement thickness of nodes below the smallest admissible shape factor
    /// (below it the closures are cut off and the Newton step has no restoring direction).
    /// Returns true if a node was changed.
    fn limit_shape_factor(&mut self) -> bool {
        let simi = self.similarity_nodes();
        let mut changed = false;
        for i in 0..self.n {
            let r = NodeRef::Contour(i);
            let nd = self.node(r);
            let m_min = H_MIN_SURFACE * nd.ue.max(0.0) * nd.theta;
            if !simi.contains(&r) && nd.m < m_min {
                self.x[3 * i + 2] = self.sgn(i) * m_min;
                changed = true;
            }
        }
        for k in 1..self.nw {
            let r = NodeRef::Wake(k);
            let nd = self.node(r);
            let m_min = H_MIN_WAKE * nd.ue.max(0.0) * nd.theta;
            if nd.m < m_min {
                let b = self.base(r);
                self.x[b + 2] = m_min;
                changed = true;
            }
        }
        changed
    }

    /// Limit the decrease of `C_tau` in a step to the factor `CTAU_CLIP` at every turbulent
    /// node (`old`: unknowns before the step, `regime`: regimes before the step).
    fn clip_ctau(&mut self, old: &[f64], regime: &[Regime]) {
        let turb = |i: usize| matches!(regime[i], Regime::Transition | Regime::Turbulent);
        let mut cols: Vec<usize> = (0..self.n).filter(|&i| turb(i)).map(|i| 3 * i).collect();
        cols.extend((0..self.nw).map(|k| self.base(NodeRef::Wake(k))));
        for j in cols {
            if old[j] > 0.0 {
                self.x[j] = self.x[j].max(CTAU_CLIP * old[j]);
            }
        }
    }

    /// Amplification exponents of laminar nodes are never negative (the amplification rate
    /// is not); steps across the steep onset of the rate can overshoot below zero.
    fn limit_amplification(&mut self) {
        for i in 0..self.n {
            if !self.is_turbulent(i) && self.x[3 * i] < 0.0 {
                self.x[3 * i] = 0.0;
            }
        }
    }

    /// Nodes following the similarity solution (`m` proportional to the possibly vanishing
    /// `u_e`, so relative changes of `delta*` mean nothing there).
    fn similarity_nodes(&self) -> Vec<NodeRef> {
        self.sides()
            .iter()
            .enumerate()
            .flat_map(|(side, (idx, _))| {
                idx[..self.first_interval(side)]
                    .iter()
                    .map(|&i| NodeRef::Contour(i))
            })
            .collect()
    }

    /// Index (station counted from the stagnation point) of the first turbulent node on
    /// each surface; the number of stations if the surface is laminar.
    fn transition_stations(&self) -> [usize; 2] {
        let sides = self.sides();
        let first = |idx: &Vec<usize>| {
            idx.iter()
                .position(|&i| self.is_turbulent(i))
                .unwrap_or(idx.len())
        };
        [first(&sides[0].0), first(&sides[1].0)]
    }

    fn is_turbulent(&self, i: usize) -> bool {
        matches!(self.regime[i], Regime::Transition | Regime::Turbulent)
    }

    /// `C_tau` a trailing-edge node contributes to the wake (laminar: value at transition).
    fn te_ctau(&self, i: usize) -> f64 {
        let nd = self.node(NodeRef::Contour(i));
        if self.is_turbulent(i) {
            nd.s1
        } else {
            ble::transition_ctau(nd.theta, nd.h().clamp(1.4, self.p.h_tr_max), nd.ue, &self.p)
        }
    }

    /// Interval on surface `side` (0 upper, 1 lower) between arc lengths `sa` and `sb`.
    fn span(&self, side: usize, sa: f64, sb: f64) -> Span {
        Span::new(sa, sb).with_forced(self.s_forced[side])
    }

    /// Derivative of the stagnation-point arc length with respect to every mass-defect
    /// column (through the velocities of the two nodes enclosing the stagnation point).
    fn stagnation_sensitivity(&self) -> Vec<f64> {
        let i = self.stag_index;
        let nm = self.n_m();
        let h = self.solver.airfoil.s[i + 1] - self.solver.airfoil.s[i];
        let (_, f0, f1) = self.stagnation_fraction();
        let (d0, d1) = (h * f0, h * f1);
        (0..nm)
            .map(|c| d0 * self.inter.dgamma[(i, c)] + d1 * self.inter.dgamma[(i + 1, c)])
            .collect()
    }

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
        // The dense columns of `jac` are the mass-defect columns in their order
        for (e, re) in r.iter().enumerate() {
            let rr = row + e;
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
                let bs = self.base(nd);
                jac[(rr, bs)] += jl[e][off];
                jac[(rr, bs + 1)] += jl[e][off + 1];
                for (j, w) in self.m_terms(nd) {
                    jac[(rr, j)] += jl[e][off + 2] * w;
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

    /// Residual vector and Jacobian of the whole system.
    fn assemble(&self) -> (Vec<f64>, BorderedMatrix) {
        let dim = self.dim();
        let mut res = vec![0.0; dim];
        let mut jac = BorderedMatrix::zeros(&self.dense_columns());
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
            let hs = (self.solver.airfoil.s[i0] - self.solver.airfoil.s[i_other]).abs();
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
            self.add_block(&mut jac, &mut res, 3 * i0, &r0, &jl, Some(other), b0r, None);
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
                self.add_block(
                    &mut jac,
                    &mut res,
                    3 * idx[1],
                    &r1,
                    &jl,
                    None,
                    rb,
                    Some(&shift),
                );
            }
            for k in k0..idx.len() {
                let (ra, rb) = (NodeRef::Contour(idx[k - 1]), NodeRef::Contour(idx[k]));
                let (a, b) = (self.node(ra), self.node(rb));
                let ib = idx[k];
                let sp = self.span(side, xi[k - 1], xi[k]);
                let (r, jl) = ble::jacobian(&a, &b, sp, self.regime[ib], &p);
                self.add_block(
                    &mut jac,
                    &mut res,
                    3 * ib,
                    &r,
                    &jl,
                    Some(ra),
                    rb,
                    Some(&shift),
                );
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
        let row = self.base(NodeRef::Wake(0));
        res[row] = w0.s1 - ctw;
        res[row + 1] = w0.theta - tsum;
        jac[(row, row)] += 1.0;
        jac[(row + 1, row + 1)] += 1.0;
        for (i, nd, c) in [(iu, nu, cu), (il, nl, cl)] {
            if self.is_turbulent(i) {
                jac[(row, 3 * i)] -= nd.theta / tsum;
            }
            jac[(row, 3 * i + 1)] -= (c - ctw) / tsum;
            jac[(row + 1, 3 * i + 1)] -= 1.0;
        }
        // Wake intervals
        for k in 1..self.nw {
            let (ra, rb) = (NodeRef::Wake(k - 1), NodeRef::Wake(k));
            let (a, b) = (self.node(ra), self.node(rb));
            let (r, jl) = ble::jacobian(&a, &b, self.wake_span(k), Regime::Wake, &p);
            self.add_block(
                &mut jac,
                &mut res,
                self.base(rb),
                &r,
                &jl,
                Some(ra),
                rb,
                None,
            );
        }
        (res, jac)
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

    /// Largest admissible fraction of the Newton update `dx`.
    fn relaxation(&self, dx: &[f64]) -> f64 {
        let mut rlx: f64 = 1.0;
        // Largest fraction keeping the relative change of `value` within [-lo, hi]
        let limit = |value: f64, delta: f64, lo: f64, hi: f64| -> f64 {
            if value.abs() < 1e-30 {
                return 1.0;
            }
            let r = delta / value;
            if r < -lo {
                lo / -r
            } else if r > hi {
                hi / r
            } else {
                1.0
            }
        };
        let refs: Vec<NodeRef> = (0..self.n)
            .map(NodeRef::Contour)
            .chain((0..self.nw).map(NodeRef::Wake))
            .collect();
        let debug = std::env::var("RUSTFOIL_NEWTON_DEBUG").is_ok();
        let simi = self.similarity_nodes();
        for &r in &refs {
            let nd = self.node(r);
            let b = self.base(r);
            let old = rlx;
            rlx = rlx.min(limit(nd.theta, dx[b + 1], 0.5, REL_UP));
            let (dstar, d_dstar) = self.dstar_update(r, dx);
            if !simi.contains(&r) {
                rlx = rlx.min(limit(dstar, d_dstar, 0.5, REL_UP));
            }
            let dm = d_dstar;
            let turb = match r {
                NodeRef::Contour(i) => self.is_turbulent(i),
                NodeRef::Wake(_) => true,
            };
            if turb {
                // Decreases of C_tau are clipped per node after the step (`clip_ctau`): a
                // nearly vanishing C_tau would otherwise stall the whole step
                rlx = rlx.min(limit(nd.s1, dx[b], f64::INFINITY, REL_UP));
            } else if dx[b] > DN_MAX_UP {
                rlx = rlx.min(DN_MAX_UP / dx[b]);
            } else if dx[b] < -DN_MAX_DOWN {
                rlx = rlx.min(DN_MAX_DOWN / -dx[b]);
            }
            if debug && rlx < old && rlx < 0.6 {
                eprintln!(
                    "  limit {rlx:.3} at {r:?}: {nd:?} H {:.3} d(s1, theta, m) ({:.3e}, {:.3e}, {:.3e})",
                    nd.h(),
                    dx[b],
                    dx[b + 1],
                    dm
                );
            }
        }
        // Contour velocity change
        let nm = self.n_m();
        for i in 0..self.n {
            let dg: f64 = (0..nm)
                .map(|c| self.inter.dgamma[(i, c)] * dx[self.m_col(c)])
                .sum();
            if dg.abs() * rlx > DGAMMA_MAX {
                rlx = DGAMMA_MAX / dg.abs();
                if debug {
                    eprintln!(
                        "  dgamma limit {rlx:.3} at {i}: dg {dg:.3e} gamma {:.4}",
                        self.gamma[i]
                    );
                }
            }
        }
        rlx
    }

    /// Displacement thickness of a node and its change for the Newton update `dx`:
    /// `d delta* = (dm - delta* du_e) / u_e`.
    fn dstar_update(&self, r: NodeRef, dx: &[f64]) -> (f64, f64) {
        let nd = self.node(r);
        let ue = nd.ue.abs().max(1e-6);
        let dstar = nd.m / ue;
        let dm: f64 = self.m_terms(r).iter().map(|&(j, w)| w * dx[j]).sum();
        let due: f64 = (0..self.n_m())
            .map(|c| self.due_dm(r, c) * dx[self.m_col(c)])
            .sum();
        (dstar, (dm - dstar * due) / ue)
    }

    /// Largest relative update of `theta` and `delta*` over all nodes.
    fn update_norm(&self, dx: &[f64], rlx: f64) -> f64 {
        let mut nrm: f64 = 0.0;
        let simi = self.similarity_nodes();
        for r in (0..self.n)
            .map(NodeRef::Contour)
            .chain((0..self.nw).map(NodeRef::Wake))
        {
            let nd = self.node(r);
            let b = self.base(r);
            nrm = nrm.max((rlx * dx[b + 1] / nd.theta).abs());
            if !simi.contains(&r) {
                let (dstar, d_dstar) = self.dstar_update(r, dx);
                nrm = nrm.max((rlx * d_dstar / dstar).abs());
            }
        }
        nrm
    }
}

/// Solve the coupled boundary-layer / potential-flow problem at `alpha_deg`, starting from
/// the boundary-layer solution `start` (upper, lower surface) or, without one, from a local
/// march with the inviscid edge velocity.
pub(crate) fn solve(
    solver: &PanelSolver,
    alpha_deg: f64,
    p: Params,
    xtr: [f64; 2],
    start: Start,
    freeze: bool,
) -> NewtonSolution {
    let n = solver.n_nodes;
    let mut sys = System::start(solver, alpha_deg, p, xtr, start);
    let nw = sys.nw;

    let mut converged = false;
    let mut iterations = 0;
    let mut r_hist: Vec<f64> = Vec::new();
    // With `freeze`, the transition is first held at the starting nodes until the boundary
    // layers have settled, then released (transition moves during the first iterations can
    // tip the turbulent part onto a spurious low-H solution)
    let mut frozen = freeze;
    let max_it = if frozen {
        MAX_NEWTON + FREEZE_MAX
    } else {
        MAX_NEWTON
    };
    for it in 1..=max_it {
        iterations = it;
        let (res, jac) = sys.assemble();
        if frozen && it > FREEZE_MAX {
            frozen = false;
        }
        let dim = res.len();
        let rhs: Vec<f64> = res.iter().map(|r| -r).collect();
        // Dense LU only if the sparse elimination finds no pivot
        let dx =
            match BorderedLu::new(jac.clone()) {
                Some(lu) => lu.solve(&rhs),
                None => {
                    let sol = PartialPivLu::new(jac.to_dense().as_ref())
                        .solve(Mat::<f64>::from_fn(dim, 1, |i, _| rhs[i]));
                    (0..dim).map(|i| sol[(i, 0)]).collect()
                }
            };
        if dx.iter().any(|v| !v.is_finite()) {
            break;
        }
        let mut rlx = sys.relaxation(&dx);
        // Period-2 cycle (the same residual as two iterations before, typically from the
        // non-smooth reset of the nodes next to the stagnation point): damp the step
        let rmax = res.iter().fold(0.0_f64, |m, r| m.max(r.abs()));
        if r_hist.len() >= 2 {
            let r2 = r_hist[r_hist.len() - 2];
            if (rmax - r2).abs() < CYCLE_TOL * rmax {
                rlx *= CYCLE_DAMPING;
            }
        }
        r_hist.push(rmax);
        let nrm = sys.update_norm(&dx, rlx);
        if std::env::var("RUSTFOIL_NEWTON_DEBUG").is_ok() {
            let (imax, rmax) = res.iter().enumerate().fold((0, 0.0_f64), |b, (i, r)| {
                if r.abs() > b.1 { (i, r.abs()) } else { b }
            });
            eprintln!(
                "it {it}: |R| max {rmax:.3e} at row {imax}, rlx {rlx:.3}, dmax {nrm:.3e}, stag {}",
                sys.stag_index
            );
            let fts: Vec<String> = sys
                .sides()
                .iter()
                .enumerate()
                .filter_map(|(side, (idx, xi))| {
                    let k = idx
                        .iter()
                        .position(|&i| sys.regime[i] == Regime::Transition)?;
                    let (a, b) = (
                        sys.node(NodeRef::Contour(idx[k - 1])),
                        sys.node(NodeRef::Contour(idx[k])),
                    );
                    let sp = sys.span(side, xi[k - 1], xi[k]);
                    Some(format!(
                        "{:.4}",
                        ble::transition_fraction(&a, &b, sp, &sys.p, true)
                    ))
                })
                .collect();
            eprintln!(
                "    transition station {:?} ft {fts:?}",
                sys.transition_stations()
            );
            let dbg_nodes: Vec<usize> = std::env::var("RUSTFOIL_NEWTON_NODES")
                .ok()
                .and_then(|v| {
                    let p: Vec<usize> = v.split(',').filter_map(|t| t.parse().ok()).collect();
                    (p.len() == 2).then(|| (p[0]..p[1]).collect())
                })
                .unwrap_or_else(|| (sys.stag_index - 1..sys.stag_index + 3).collect());
            for i in dbg_nodes {
                let nd = sys.node(NodeRef::Contour(i));
                eprintln!(
                    "    node {i}: {nd:?} H {:.3} gamma {:.4e}",
                    nd.h(),
                    sys.gamma[i]
                );
            }
        }
        // Apply the step; halve it while it leads to unphysical states (the linearization
        // misses stagnation-point moves and regime changes)
        let saved = (
            sys.x.clone(),
            sys.regime.clone(),
            sys.stag_index,
            sys.s_forced,
            (sys.stag_zone, sys.stag_zone_index),
        );
        let tr_nodes = |sys: &System| -> Vec<usize> {
            (0..sys.n)
                .filter(|&i| sys.regime[i] == Regime::Transition)
                .collect()
        };
        let tr_before = tr_nodes(&sys);
        let mut tr_halvings = 0;
        loop {
            for i in 0..dim {
                sys.x[i] += rlx * dx[i];
            }
            sys.clip_ctau(&saved.0, &saved.1);
            sys.update_velocity();
            if sys.locate_stagnation() {
                sys.forced_transition();
                sys.reset_first_nodes();
                sys.update_velocity();
            }
            if frozen {
                sys.mark_transition_nodes();
            } else {
                sys.update_regimes();
            }
            // A step moving a transition to another interval is shortened (at most
            // TR_HALVINGS times): the linearization does not see the regime change, and full
            // steps tend to carry the transition back and forth between two intervals
            let valid = sys.states_valid();
            let tr_moved = valid && tr_halvings < TR_HALVINGS && tr_nodes(&sys) != tr_before;
            if (valid && !tr_moved) || rlx < RLX_MIN {
                break;
            }
            if tr_moved {
                tr_halvings += 1;
            }
            sys.x.clone_from(&saved.0);
            sys.regime.clone_from(&saved.1);
            sys.stag_index = saved.2;
            sys.s_forced = saved.3;
            (sys.stag_zone, sys.stag_zone_index) = saved.4;
            sys.update_velocity();
            sys.update_stagnation_s();
            rlx *= 0.5;
        }
        if sys.limit_shape_factor() {
            sys.update_velocity();
        }
        sys.limit_amplification();
        if nrm < NEWTON_TOL && rlx > 0.99 {
            if frozen {
                frozen = false;
                sys.update_regimes();
                continue;
            }
            converged = true;
            break;
        }
    }
    if std::env::var("RUSTFOIL_NEWTON_TRACE").is_ok() {
        eprintln!(
            "solve alpha {alpha_deg:.4} freeze {freeze}: converged {converged}, {iterations} it"
        );
    }

    let sides = sys.sides();
    let mut s_tr = [f64::INFINITY; 2];
    for (side, (idx, xi)) in sides.iter().enumerate() {
        if let Some(k) = idx
            .iter()
            .position(|&i| sys.regime[i] == Regime::Transition)
        {
            let (a, b) = (
                sys.node(NodeRef::Contour(idx[k - 1])),
                sys.node(NodeRef::Contour(idx[k])),
            );
            let sp = sys.span(side, xi[k - 1], xi[k]);
            let ft = ble::transition_fraction(&a, &b, sp, &sys.p, true);
            s_tr[side] = xi[k - 1] + ft * (xi[k] - xi[k - 1]);
        }
    }
    let nodes = (0..n).map(|i| sys.node(NodeRef::Contour(i))).collect();
    let turbulent = (0..n).map(|i| sys.is_turbulent(i)).collect();
    let wake = (0..nw).map(|k| sys.node(NodeRef::Wake(k))).collect();
    NewtonSolution {
        gamma: sys.gamma,
        nodes,
        turbulent,
        wake,
        stag_index: sys.stag_index,
        stag_s: sys.stag_s,
        s_tr,
        converged,
        iterations,
        state: NewtonState {
            alpha: alpha_deg,
            x: sys.x.clone(),
            regime: sys.regime.clone(),
            stag_index: sys.stag_index,
        },
    }
}

/// Viscous operating point with the simultaneous coupling (`SolverMode::NewtonCoupled`).
///
/// The airfoil is repaneled for the coupling (`Airfoil::repanel_for_coupling`); the
/// displacement-body solver provides the starting solution and the result if the Newton
/// iteration does not converge.
pub(crate) fn solve_viscous(
    solver: &PanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
) -> Result<AeroPointResult> {
    let coupled = coupling_solver(solver)?;
    Ok(point(&coupled, alpha_deg, cond, None)?.0)
}

/// Angle-of-attack sweep with the simultaneous coupling. Starting from the angle closest
/// to zero, every point starts from the converged state of its neighbour (continuation);
/// results are returned in the order of `alphas`.
pub(crate) fn sweep_alpha(
    solver: &PanelSolver,
    alphas: &[f64],
    cond: &OperatingConditions,
) -> Result<Vec<Result<AeroPointResult>>> {
    let coupled = coupling_solver(solver)?;
    let Some(i0) = (0..alphas.len()).min_by(|&a, &b| alphas[a].abs().total_cmp(&alphas[b].abs()))
    else {
        return Ok(Vec::new());
    };
    let chain = |order: Vec<usize>, first: Option<NewtonState>| {
        let mut prev = first;
        let mut out = Vec::with_capacity(order.len());
        for i in order {
            let r = point(&coupled, alphas[i], cond, prev.as_ref());
            if let Ok((_, Some(state))) = &r {
                prev = Some(state.clone());
            }
            out.push((i, r.map(|(res, _)| res)));
        }
        (out, prev)
    };
    // The point closest to zero first, then both directions in parallel
    let (mut first, state0) = chain(vec![i0], None);
    let (up, down) = rayon::join(
        || chain((i0 + 1..alphas.len()).collect(), state0.clone()),
        || chain((0..i0).rev().collect(), state0.clone()),
    );
    first.extend(up.0);
    first.extend(down.0);
    first.sort_by_key(|(i, _)| *i);
    Ok(first.into_iter().map(|(_, r)| r).collect())
}

/// Solver on the airfoil repaneled for the coupling.
fn coupling_solver(solver: &PanelSolver) -> Result<PanelSolver> {
    let n_panels = solver.n_nodes - 1;
    PanelSolver::new(solver.airfoil.repanel_for_coupling(n_panels)?)
}

/// One operating point on the coupling solver, starting from `prev` (converged state of a
/// neighbouring point) if given, else (and if that fails) from the displacement-body
/// result. Returns the result and, if Newton converged, its state.
fn point(
    coupled: &PanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    prev: Option<&NewtonState>,
) -> Result<(AeroPointResult, Option<NewtonState>)> {
    let start_cond = OperatingConditions {
        mode: SolverMode::HybridCoupled,
        ..*cond
    };
    // Displacement-body result: starting solution without a neighbouring state, result if
    // Newton fails, and the effective Reynolds / Mach numbers of type 2 and 3 polars (from
    // its lift). Computed only when needed.
    let hybrid: OnceCell<AeroPointResult> = OnceCell::new();
    if cond.polar_type != PolarType::Type1 {
        let _ = hybrid.set(coupled.solve_viscous(alpha_deg, &start_cond)?);
    }
    let (re, mach) = hybrid
        .get()
        .map_or((cond.reynolds, cond.mach), |s| (s.reynolds_eff, s.mach_eff));
    let target = Params::new(re, cond.n_crit);
    // Homotopy parameter t in [0, 1]: shear stress at transition and amplification in
    // separated flow between their homotopy start and their actual values
    let attempt = |alpha: f64, s: Start, t: f64, freeze: bool| {
        let h0 = H_TR_HOMOTOPY_START.min(target.h_tr_max);
        let p = Params {
            h_tr_max: h0 + t * (target.h_tr_max - h0),
            af_sep: t * target.af_sep,
            ctau_tr_factor: 1.0 + t * (target.ctau_tr_factor - 1.0),
            ..target
        };
        let sol = solve(
            coupled,
            alpha,
            p,
            [cond.xtr_upper, cond.xtr_lower],
            s,
            freeze,
        );
        sol.converged.then_some(sol)
    };
    // Free transition first; if that fails, again with the transition held at first; if
    // that fails too, with a weaker shear stress at transition in separation bubbles,
    // continued to the actual value
    let run = |alpha: f64, s: Start| {
        let direct = |h: f64| {
            [false, true]
                .into_iter()
                .find_map(|f| attempt(alpha, s, h, f))
        };
        direct(1.0).or_else(|| {
            let mut sol = direct(0.0)?;
            for &t in HOMOTOPY_STEPS.iter() {
                let s = Start::Previous(&sol.state);
                sol = attempt(alpha, s, t, false).or_else(|| attempt(alpha, s, t, true))?;
            }
            Some(sol)
        })
    };
    let sol = prev
        .and_then(|state| continuation(&run, state, alpha_deg))
        .or_else(|| {
            let start = match hybrid.get() {
                Some(s) => s,
                None => {
                    let s = coupled.solve_viscous(alpha_deg, &start_cond).ok()?;
                    hybrid.get_or_init(|| s)
                }
            };
            run(alpha_deg, Start::Hybrid([&start.upper_bl, &start.lower_bl]))
        })
        .or_else(|| {
            // Continuation from zero incidence, where the boundary layers are mildest (not
            // within sweeps: their chain has come from there already)
            if alpha_deg.abs() < CONT_STEP_MIN || prev.is_some() {
                return None;
            }
            let zero = coupled.solve_viscous(0.0, &start_cond).ok()?;
            let anchor = run(0.0, Start::Hybrid([&zero.upper_bl, &zero.lower_bl]))?;
            continuation(&run, &anchor.state, alpha_deg)
        });
    let Some(sol) = sol else {
        // Fall back to the displacement-body result (with its own convergence flag)
        if std::env::var("RUSTFOIL_NEWTON_FALLBACK").is_ok() {
            eprintln!("newton: alpha {alpha_deg} not converged, displacement-body result");
        }
        let start = match hybrid.into_inner() {
            Some(s) => s,
            None => coupled.solve_viscous(alpha_deg, &start_cond)?,
        };
        return Ok((start, None));
    };
    let state = sol.state.clone();
    let cl_inviscid = coupled.solve_alpha(alpha_deg, cond.mach).cl;
    Ok((
        result(coupled, alpha_deg, cond, re, mach, &sol, cl_inviscid),
        Some(state),
    ))
}

/// Newton solution at `alpha` starting from the converged `state`; if the step in incidence
/// is too large, it is halved recursively down to `CONT_STEP_MIN`.
fn continuation(
    run: &impl Fn(f64, Start) -> Option<NewtonSolution>,
    state: &NewtonState,
    alpha: f64,
) -> Option<NewtonSolution> {
    if let Some(sol) = run(alpha, Start::Previous(state)) {
        return Some(sol);
    }
    if (alpha - state.alpha).abs() <= CONT_STEP_MIN {
        return None;
    }
    let mid = continuation(run, state, 0.5 * (state.alpha + alpha))?;
    continuation(run, &mid.state, alpha)
}

/// Aerodynamic coefficients and boundary-layer data of a converged Newton solution.
fn result(
    coupled: &PanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    re: f64,
    mach: f64,
    sol: &NewtonSolution,
    cl_inviscid: f64,
) -> AeroPointResult {
    let inv = coupled.build_solution(alpha_deg, mach, sol.gamma.clone());
    let pts = &coupled.airfoil.points;
    let s_arc = &coupled.airfoil.s;
    let n = coupled.n_nodes;
    let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();

    // Drag from the wake end (Squire-Young), friction drag from the wall shear stress
    let w = sol.wake.last().copied().unwrap_or(sol.nodes[0]);
    let cd = 2.0 * w.theta * w.ue.max(0.0).powf(0.5 * (w.h() + 5.0));
    let surface = |indices: Vec<usize>, upper: bool| -> SurfaceBoundaryLayer {
        let mut stations = Vec::with_capacity(indices.len());
        let mut cdf = 0.0;
        for (k, &i) in indices.iter().enumerate() {
            let nd = sol.nodes[i];
            let turb = sol.turbulent[i];
            let cf = skin_friction(&nd, turb, re) * nd.ue * nd.ue;
            if k > 0 {
                let ip = indices[k - 1];
                let (dx, dy) = (pts[i].x - pts[ip].x, pts[i].y - pts[ip].y);
                cdf += 0.5
                    * (stations.last().map_or(cf, |s: &BlStation| s.cf) + cf)
                    * (dx * cos_a + dy * sin_a).abs();
            }
            stations.push(BlStation {
                x: pts[i].x,
                y: pts[i].y,
                s_stag: (s_arc[i] - sol.stag_s).abs(),
                ue: nd.ue,
                delta_star: nd.m / nd.ue.max(1e-6),
                theta: nd.theta,
                h: nd.h(),
                cf,
                n_amp: if turb { cond.n_crit } else { nd.s1 },
                turbulent: turb,
                separated: cf < 0.0,
            });
        }
        // Transition and trailing-edge separation x/c
        let s_tr = sol.s_tr[if upper { 0 } else { 1 }];
        let x_tr = stations
            .windows(2)
            .find(|w| w[1].s_stag >= s_tr)
            .map_or(1.0, |w| {
                let f = ((s_tr - w[0].s_stag) / (w[1].s_stag - w[0].s_stag)).clamp(0.0, 1.0);
                w[0].x + f * (w[1].x - w[0].x)
            });
        let x_sep = stations
            .iter()
            .rposition(|st| st.cf >= 0.0)
            .and_then(|k| stations.get(k + 1))
            .map_or(1.0, |st| st.x);
        let te = sol.nodes[*indices.last().unwrap()];
        SurfaceBoundaryLayer {
            stations,
            x_tr,
            x_sep,
            cd_surface: cd * te.theta / (sol.nodes[0].theta + sol.nodes[n - 1].theta),
            cdf_surface: cdf,
            dstar_target: Vec::new(),
        }
    };
    let upper_bl = surface((0..=sol.stag_index).rev().collect(), true);
    let lower_bl = surface((sol.stag_index + 1..n).collect(), false);
    let cdf = upper_bl.cdf_surface + lower_bl.cdf_surface;
    let cl = inv.cl;
    AeroPointResult {
        alpha_deg,
        reynolds_eff: re,
        mach_eff: mach,
        cl,
        cl_inviscid,
        cd,
        cdf,
        cdp: cd - cdf,
        cm: inv.cm_c4,
        ch: inv.ch,
        xtr_top: upper_bl.x_tr,
        xtr_bot: lower_bl.x_tr,
        xsep_top: upper_bl.x_sep,
        xsep_bot: lower_bl.x_sep,
        l_over_d: if cd > 1e-9 { cl / cd } else { 0.0 },
        iterations: sol.iterations,
        converged: true,
        upper_bl,
        lower_bl,
        cp: inv.cp,
        cp_x: pts.iter().map(|p| p.x).collect(),
        cp_y: pts.iter().map(|p| p.y).collect(),
    }
}

/// Skin-friction coefficient (based on the edge velocity) of a node.
pub(crate) fn skin_friction(nd: &Node, turbulent_node: bool, re: f64) -> f64 {
    if turbulent_node {
        let st = TurbState {
            theta: nd.theta,
            h: nd.h().max(1.05),
            ctau: nd.s1.max(1e-8),
        };
        turbulent::closure(&st, re, nd.ue).cf
    } else {
        ble::laminar_closure(nd.h(), re * nd.ue * nd.theta).1
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::builtin_airfoil;

    fn hybrid_conditions() -> OperatingConditions {
        OperatingConditions {
            mode: SolverMode::HybridCoupled,
            ..Default::default()
        }
    }

    /// Edge velocity from the mass defect of an XFOIL boundary-layer dump through the
    /// interaction matrices, compared with XFOIL's edge velocity. Diagnostic, run with
    /// `RUSTFOIL_GEOM=foil.dat RUSTFOIL_DUMP=file RUSTFOIL_ALPHA=6 cargo test --release --
    /// --ignored interaction_on_xfoil`.
    #[test]
    #[ignore]
    fn interaction_on_xfoil_dump() {
        let geom = std::env::var("RUSTFOIL_GEOM").expect("RUSTFOIL_GEOM");
        let dump = std::env::var("RUSTFOIL_DUMP").expect("RUSTFOIL_DUMP");
        let alpha: f64 = std::env::var("RUSTFOIL_ALPHA").map_or(0.0, |v| v.parse().unwrap());
        let af = crate::airfoil::Airfoil::from_dat_file(geom)
            .unwrap()
            .repanel_for_coupling(160)
            .unwrap();
        let s = PanelSolver::new(af).unwrap();
        let hyb = s.solve_viscous(alpha, &hybrid_conditions()).unwrap();
        let mut sys = System::start(
            &s,
            alpha,
            Params::new(1e6, 9.0),
            [1.0, 1.0],
            Start::Hybrid([&hyb.upper_bl, &hyb.lower_bl]),
        );
        let rows: Vec<Vec<f64>> = std::fs::read_to_string(dump)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                l.split_whitespace()
                    .filter_map(|t| t.parse().ok())
                    .collect()
            })
            .filter(|v: &Vec<f64>| v.len() >= 8)
            .collect();
        // Airfoil rows (upper TE -> lower TE), then the wake (arc length restarts at the
        // trailing edge)
        let n_foil = (1..rows.len())
            .find(|&i| rows[i][0] <= rows[i - 1][0] + 1e-9)
            .unwrap_or(rows.len());
        let (foil, wake) = rows.split_at(n_foil);
        let interp = |pts: &[(f64, f64)], t: f64| -> f64 {
            let k = pts.partition_point(|p| p.0 < t).clamp(1, pts.len() - 1);
            let (a, b) = (pts[k - 1], pts[k]);
            a.1 + (b.1 - a.1) * ((t - a.0) / (b.0 - a.0).max(1e-14)).clamp(0.0, 1.0)
        };
        // Contour: arc length normalized with the total length
        let s_max = foil.last().unwrap()[0];
        let m_foil: Vec<(f64, f64)> = foil
            .iter()
            .map(|r| (r[0] / s_max, r[3].abs() * r[4]))
            .collect();
        let ue_foil: Vec<(f64, f64)> = foil.iter().map(|r| (r[0] / s_max, r[3].abs())).collect();
        let arc = &s.airfoil.s;
        let arc_max = *arc.last().unwrap();
        for i in 0..sys.n {
            sys.x[3 * i + 2] = sys.sgn(i) * interp(&m_foil, arc[i] / arc_max);
        }
        // Wake: distance from the trailing edge
        let te = (foil[0][1], foil[0][2]);
        let m_wake: Vec<(f64, f64)> = wake
            .iter()
            .map(|r| ((r[1] - te.0).hypot(r[2] - te.1), r[3].abs() * r[4]))
            .collect();
        for k in 1..sys.nw {
            let b = sys.base(NodeRef::Wake(k));
            sys.x[b + 2] = interp(&m_wake, sys.inter.wake.s[k]);
        }
        if std::env::var("RUSTFOIL_ZERO_M").is_ok() {
            let nm = sys.n_m();
            for c in 0..nm {
                let j = sys.m_col(c);
                sys.x[j] = 0.0;
            }
        }
        for k in [0, 1, 2, sys.nw / 2, sys.nw - 1] {
            println!(
                "wake {k}: s {:.4} m {:.3e}",
                sys.inter.wake.s[k],
                sys.node(NodeRef::Wake(k)).m
            );
        }
        for i in [0, 1, sys.n / 4, sys.n / 2, sys.n - 2, sys.n - 1] {
            println!("node {i}: m {:.3e}", sys.node(NodeRef::Contour(i)).m);
        }
        sys.update_velocity();
        if std::env::var("RUSTFOIL_FROM_DUMP").is_ok() {
            // Newton from the XFOIL state (theta and mass defect; amplification, shear
            // stress and regimes of the displacement-body start)
            let th_foil: Vec<(f64, f64)> = foil.iter().map(|r| (r[0] / s_max, r[5])).collect();
            let th_wake: Vec<(f64, f64)> = wake
                .iter()
                .map(|r| ((r[1] - te.0).hypot(r[2] - te.1), r[5]))
                .collect();
            for i in 0..sys.n {
                sys.x[3 * i + 1] = interp(&th_foil, arc[i] / arc_max);
            }
            sys.x[3 * sys.n + 1] = interp(&th_wake, 0.0);
            for k in 1..sys.nw {
                let b = sys.base(NodeRef::Wake(k));
                sys.x[b + 1] = interp(&th_wake, sys.inter.wake.s[k]);
            }
            let state = NewtonState {
                alpha,
                x: sys.x.clone(),
                regime: sys.regime.clone(),
                stag_index: sys.stag_index,
            };
            let sol = solve(
                &s,
                alpha,
                Params::new(1e6, 9.0),
                [1.0, 1.0],
                Start::Previous(&state),
                false,
            );
            println!(
                "converged {} in {} it, s_tr {:?}",
                sol.converged, sol.iterations, sol.s_tr
            );
            let up: Vec<(f64, f64)> = foil.iter().map(|r| (r[0] / s_max, r[7])).collect();
            println!("    x/c   H xfoil  H newton");
            for i in (0..=sol.stag_index).rev() {
                let p = s.airfoil.points[i];
                if p.x < 0.05 {
                    println!(
                        "{:8.4}  {:7.3}  {:7.3}",
                        p.x,
                        interp(&up, arc[i] / arc_max),
                        sol.nodes[i].h()
                    );
                }
            }
            return;
        }
        println!("    x/c   side  ue xfoil  ue here  ue inviscid");
        for i in 0..sys.n {
            let p = s.airfoil.points[i];
            if p.x < 0.03 || i % 6 == 0 {
                println!(
                    "{:8.4}  {}  {:8.4}  {:8.4}  {:8.4}",
                    p.x,
                    if i <= sys.stag_index { "up" } else { "lo" },
                    interp(&ue_foil, arc[i] / arc_max),
                    sys.gamma[i].abs(),
                    sys.inter.gamma_inv[i].abs()
                );
            }
        }
    }

    /// The assembled Jacobian (local derivatives, interaction matrices, stagnation-point
    /// movement, transition fraction) matches finite differences of the global residual.
    #[test]
    fn global_jacobian_matches_finite_differences() {
        let af = builtin_airfoil("2412", 100)
            .unwrap()
            .repanel_for_coupling(100)
            .unwrap();
        let s = PanelSolver::new(af).unwrap();
        let alpha = 3.0;
        let hyb = s.solve_viscous(alpha, &hybrid_conditions()).unwrap();
        let p = Params::new(1e6, 9.0);
        let mut sys = System::start(
            &s,
            alpha,
            p,
            [1.0, 1.0],
            Start::Hybrid([&hyb.upper_bl, &hyb.lower_bl]),
        );
        sys.update_velocity();
        sys.update_stagnation_s();
        let (r0, jac) = sys.assemble();
        let dim = r0.len();
        let mut worst: (f64, usize, usize) = (0.0, 0, 0);
        for j in 0..dim {
            let x0 = sys.x[j];
            let h = 1e-6 * x0.abs() + 1e-10;
            sys.x[j] = x0 + h;
            sys.update_velocity();
            sys.update_stagnation_s();
            let (r1, _) = sys.assemble();
            sys.x[j] = x0;
            sys.update_velocity();
            sys.update_stagnation_s();
            for i in 0..dim {
                let fd = (r1[i] - r0[i]) / h;
                let err = (fd - jac[(i, j)]).abs() / (1.0 + fd.abs().max(jac[(i, j)].abs()));
                if err > worst.0 {
                    worst = (err, i, j);
                }
            }
        }
        let (e, i, j) = worst;
        assert!(e < 1e-3, "relative error {e:.3e} at row {i}, column {j}");
    }

    #[test]
    fn naca0012_converges_near_xfoil() {
        let af = builtin_airfoil("0012", 160)
            .unwrap()
            .repanel_for_coupling(160)
            .unwrap();
        let s = PanelSolver::new(af).unwrap();
        for (alpha, cl_ref, cd_ref) in [(0.0, 0.0, 0.00540), (4.0, 0.428, 0.00728)] {
            let cond = hybrid_conditions();
            let hyb = s.solve_viscous(alpha, &cond).unwrap();
            let sol = solve(
                &s,
                alpha,
                Params::new(1e6, 9.0),
                [1.0, 1.0],
                Start::Hybrid([&hyb.upper_bl, &hyb.lower_bl]),
                false,
            );
            let res = s.build_solution(alpha, 0.0, sol.gamma.clone());
            let w = sol.wake.last().unwrap();
            let cd = 2.0 * w.theta * w.ue.powf(0.5 * (w.h() + 5.0));
            println!(
                "alpha {alpha}: conv {} it {} cl {:.4} cd {cd:.5} s_tr {:?}",
                sol.converged, sol.iterations, res.cl, sol.s_tr
            );
            assert!(sol.converged);
            assert!((res.cl - cl_ref).abs() < 0.03, "Cl {}", res.cl);
            assert!((cd / cd_ref - 1.0).abs() < 0.12, "Cd {cd}");
        }
    }
}
