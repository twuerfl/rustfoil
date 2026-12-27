// SPDX-License-Identifier: MIT OR Apache-2.0

//! Newton iteration with step control: relaxation, limits on unphysical states, damping of
//! cycles and of transition moves.

use super::*;
use crate::bordered_lu::BorderedLu;
use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};

/// Maximum number of Newton iterations.
pub(super) const MAX_NEWTON: usize = 60;

/// Largest number of iterations with the transition nodes held.
pub(super) const FREEZE_MAX: usize = 30;

/// Convergence limit of the largest relative Newton update of `theta` and `m`.
pub(super) const NEWTON_TOL: f64 = 2e-6;

/// Detection of period-2 cycles (relative change of the largest residual over two
/// iterations) and the step factor applied then.
pub(super) const CYCLE_TOL: f64 = 1e-3;
pub(super) const CYCLE_DAMPING: f64 = 0.5;

/// Largest number of step halvings for a step moving a transition point to another interval.
pub(super) const TR_HALVINGS: usize = 2;

/// Smallest factor by which `C_tau` may decrease in one step.
const CTAU_CLIP: f64 = 0.1;

/// Largest change of the contour velocity per Newton step.
const DGAMMA_MAX: f64 = 0.15;

/// Largest increase and decrease of the amplification exponent in one Newton step (as in
/// XFOIL: amplification grows fast in laminar separation bubbles).
const DN_MAX_UP: f64 = 15.0;
const DN_MAX_DOWN: f64 = 5.0;

/// Smallest step fraction tried when halving a step that leads to unphysical states.
pub(super) const RLX_MIN: f64 = 0.02;

/// Largest relative increase of theta, delta* and C_tau per step.
const REL_UP: f64 = 2.0;

/// Smallest admissible shape factor in the wake of a single section.
pub(super) const H_MIN_WAKE: f64 = 1.01;
/// The same for multi-element sections: the thin wake of a flap comes down to 1.009 within the
/// length of the main element's wake; a limit above that leaves no solution. Single sections do
/// not need it and take more iterations with it.
pub(super) const H_MIN_WAKE_MULTI: f64 = 1.002;

impl System<'_> {
    /// Whether all boundary-layer states (except the similarity nodes) are physical: positive
    /// thicknesses and edge velocities, shape factor above its lower limit.
    pub(super) fn states_valid(&self) -> bool {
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
    pub(super) fn limit_shape_factor(&mut self) -> bool {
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
            let m_min = self.h_min_wake * nd.ue.max(0.0) * nd.theta;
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
    pub(super) fn clip_ctau(&mut self, old: &[f64], regime: &[Regime]) {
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
    pub(super) fn limit_amplification(&mut self) {
        for i in 0..self.n {
            if !self.is_turbulent(i) && self.x[3 * i] < 0.0 {
                self.x[3 * i] = 0.0;
            }
        }
    }

    /// Largest admissible fraction of the Newton update `dx` (own unknowns; `dmg`: update
    /// of all global mass-defect columns).
    pub(super) fn relaxation(&self, dx: &[f64], dmg: &[f64]) -> f64 {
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
            let (dstar, d_dstar) = self.dstar_update(r, dx, dmg);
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
        for i in 0..self.n {
            let dg: f64 = (0..self.n_mg())
                .map(|c| self.inter.dgamma[(i, c)] * dmg[c])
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
    fn dstar_update(&self, r: NodeRef, dx: &[f64], dmg: &[f64]) -> (f64, f64) {
        let nd = self.node(r);
        let ue = nd.ue.abs().max(1e-6);
        let dstar = nd.m / ue;
        let dm: f64 = self.m_terms(r).iter().map(|&(j, w)| w * dx[j]).sum();
        let due: f64 = (0..self.n_mg()).map(|c| self.due_dm(r, c) * dmg[c]).sum();
        (dstar, (dm - dstar * due) / ue)
    }

    /// Largest relative update of `theta` and `delta*` over all nodes.
    pub(super) fn update_norm(&self, dx: &[f64], dmg: &[f64], rlx: f64) -> f64 {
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
                let (dstar, d_dstar) = self.dstar_update(r, dx, dmg);
                nrm = nrm.max((rlx * d_dstar / dstar).abs());
            }
        }
        nrm
    }
}

/// Solve the coupled boundary-layer / potential-flow problem at `alpha_deg`, starting from
/// the boundary-layer solution `start` (upper, lower surface) or, without one, from a local
/// march with the inviscid edge velocity. Every iteration is counted in `effort`, which can
/// stop the solution.
pub(super) fn solve(
    solver: &CachedSolver,
    alpha_deg: f64,
    p: Params,
    xtr: [f64; 2],
    start: Start,
    freeze: bool,
    effort: &Effort,
) -> NewtonSolution {
    let mut sys = System::start(solver, alpha_deg, p, xtr, start);

    let mut converged = false;
    let mut iterations = 0;
    let mut last_step = f64::NAN;
    let mut r_hist: Vec<f64> = Vec::new();
    // With `freeze`, the transition is first held at the starting nodes until the boundary
    // layers have settled, then released (transition moves during the first iterations can
    // tip the turbulent part onto a spurious low-H solution)
    let mut frozen = freeze;
    let max_it = effort.max_newton.unwrap_or(if frozen {
        MAX_NEWTON + FREEZE_MAX
    } else {
        MAX_NEWTON
    });
    for it in 1..=max_it {
        if !effort.step() {
            break;
        }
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
        let dmg = sys.dm_global(&dx);
        let mut rlx = sys.relaxation(&dx, &dmg);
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
        let nrm = sys.update_norm(&dx, &dmg, rlx);
        last_step = nrm;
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
            "solve alpha {alpha_deg:.4} re {:.0} freeze {freeze}: converged {converged}, \
             {iterations} it",
            sys.p.re
        );
    }

    // An attempt stopped before its first iteration leaves the record of the one before
    if iterations > 0 {
        effort.last_step.set(last_step);
    }
    let mut sol = sys.solution(alpha_deg, converged, iterations);
    sol.last_step = last_step;
    sol.attempt = attempt(freeze);
    sol
}

/// Attempt with the transition free (`freeze` false) or held at first.
pub(super) fn attempt(freeze: bool) -> NewtonAttempt {
    if freeze {
        NewtonAttempt::HeldTransition
    } else {
        NewtonAttempt::Free
    }
}

impl System<'_> {
    /// Solution (boundary-layer states, transition points, state for continuation) of the
    /// current iterate.
    pub(super) fn solution(
        &self,
        alpha_deg: f64,
        converged: bool,
        iterations: usize,
    ) -> NewtonSolution {
        let (n, nw) = (self.n, self.nw);
        let sides = self.sides();
        let mut s_tr = [f64::INFINITY; 2];
        for (side, (idx, xi)) in sides.iter().enumerate() {
            if let Some(k) = idx
                .iter()
                .position(|&i| self.regime[i] == Regime::Transition)
            {
                let (a, b) = (
                    self.node(NodeRef::Contour(idx[k - 1])),
                    self.node(NodeRef::Contour(idx[k])),
                );
                let sp = self.span(side, xi[k - 1], xi[k]);
                let ft = ble::transition_fraction(&a, &b, sp, &self.p, true);
                s_tr[side] = xi[k - 1] + ft * (xi[k] - xi[k - 1]);
            }
        }
        let nodes = (0..n).map(|i| self.node(NodeRef::Contour(i))).collect();
        let turbulent = (0..n).map(|i| self.is_turbulent(i)).collect();
        let wake = (0..nw).map(|k| self.node(NodeRef::Wake(k))).collect();
        NewtonSolution {
            gamma: self.gamma.clone(),
            nodes,
            turbulent,
            wake,
            stag_index: self.stag_index,
            stag_s: self.stag_s,
            s_tr,
            converged,
            iterations,
            last_step: f64::NAN,
            attempt: NewtonAttempt::Free,
            state: NewtonState {
                alpha: alpha_deg,
                x: self.x.clone(),
                regime: self.regime.clone(),
                stag_index: self.stag_index,
            },
        }
    }
}
