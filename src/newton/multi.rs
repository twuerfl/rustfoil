// SPDX-License-Identifier: MIT OR Apache-2.0

//! Simultaneous coupling for multi-element airfoils: one boundary layer and wake per
//! element (`System` with its own unknowns), coupled through the edge velocities, which
//! depend on the mass defects of all elements and wakes. The Newton step is taken for all
//! elements together with the same step control as for a single element. Wakes do not
//! merge with the boundary layers of downstream elements (no confluent layers).

use super::cache::CachedMultiSolver;
use super::cascade::{
    CTAU_TR_WEAK, HOMOTOPY_STEPS, RE_CONT_FACTOR, RE_CONT_MIN, homotopy_params, re_continuation,
};
use super::iteration::{
    CYCLE_DAMPING, CYCLE_TOL, FREEZE_MAX, H_MIN_WAKE_MULTI, MAX_NEWTON, NEWTON_TOL, RLX_MIN,
    TR_HALVINGS, attempt,
};
use super::result::{squire_young, surfaces};
use super::*;
use crate::bordered_lu::{BorderedLu, BorderedMatrix};
use crate::boundary_layer::{OperatingConditions, SolverMode};
use crate::compressibility::MachCheck;
use crate::multi::{ElementViscousResult, MultiPanelSolver, MultiViscousResult};
use crate::status::{CascadeStage, PointStatus, SolutionInfo};
use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};
use std::cell::RefCell;

/// Iterations of the multi-element Newton loop (the coupling between the elements slows
/// convergence somewhat).
const MAX_NEWTON_MULTI: usize = 2 * MAX_NEWTON;

/// Converged state of all elements, for the continuation to a neighbouring point.
#[derive(Debug, Clone)]
pub(crate) struct MultiNewtonState {
    alpha: f64,
    elements: Vec<NewtonSolution>,
    /// Contour and wake arc lengths of every element.
    contour_s: Vec<Vec<f64>>,
    wake_s: Vec<Vec<f64>>,
}

impl MultiNewtonState {
    /// Boundary layers of element `k` as interpolation source.
    fn profile(&self, k: usize) -> BlProfile<'_> {
        BlProfile {
            s: &self.contour_s[k],
            wake_s: &self.wake_s[k],
            sol: &self.elements[k],
        }
    }
}

pub(crate) struct MultiNewtonSolution {
    pub elements: Vec<NewtonSolution>,
    pub converged: bool,
    pub iterations: usize,
    /// Last step and attempt, as in `NewtonSolution`.
    pub last_step: f64,
    pub attempt: NewtonAttempt,
    pub state: MultiNewtonState,
}

/// Start from the state `prev` of a neighbouring incidence (loaded into `systems`, edge
/// velocities synchronized): the stagnation point of every element is located for the new
/// edge velocities and the boundary layers of both surfaces are stretched with it, the
/// trailing edges held (`System::initial_stretched`). Keeping every state at its node instead
/// leaves the thin layers next to the old stagnation point in the fast flow of one surface,
/// with shape factors far below their limit, and a sign change of the edge velocity there
/// can be taken for the new stagnation point.
fn shift_with_stagnation(systems: &mut [System], prev: &MultiNewtonState) {
    for (k, s) in systems.iter_mut().enumerate() {
        s.locate_stagnation();
        let stag_s = s.stag_s;
        s.initial_stretched(prev.profile(k), stag_s);
    }
    sync(systems);
}

/// Distribute the mass defects of all elements to every element and update the edge
/// velocities.
fn sync(systems: &mut [System]) {
    let mut m = vec![0.0; systems[0].n_mg()];
    for s in systems.iter() {
        for c in 0..s.n_m() {
            m[s.m_off + c] = s.x[s.m_col(c)];
        }
    }
    for s in systems.iter_mut() {
        s.m_ext.clone_from(&m);
        s.update_velocity();
    }
}

/// Relaxation and largest number of the sweeps of a starting solution.
#[derive(Clone, Copy)]
pub(crate) struct Sweeps {
    relaxation: f64,
    count: usize,
}

/// Sweeps tried one after the other as starting solutions. The sweeps need not converge, and
/// which of the two leads to a solution varies from case to case: they serve as two different
/// starting points (measured on the flap benchmark, docs/newton_coupling.md).
const SWEEPS: [Sweeps; 2] = [
    Sweeps {
        relaxation: 0.4,
        count: 30,
    },
    Sweeps {
        relaxation: 1.0,
        count: 20,
    },
];

/// Sweeps before the best state is recorded (the first ones start from the states of the
/// march, their changes say little).
const SWEEPS_UNRATED: usize = 2;

/// Largest relative change at which the sweeps end; Newton does the rest.
const SWEEP_TOL: f64 = 0.03;

/// Improve the starting states by quasi-simultaneous sweeps over all elements (see `quasi`) and
/// load the states of the sweep with the smallest change.
fn sweep(systems: &mut [System], how: Sweeps, effort: &Effort) {
    let mut best = (f64::INFINITY, Vec::new());
    for it in 0..how.count {
        if effort.stopped().is_some() {
            break;
        }
        let mut change = 0.0_f64;
        for k in 0..systems.len() {
            change = change.max(systems[k].quasi_simultaneous_sweep(how.relaxation));
            sync(systems);
        }
        for s in systems.iter_mut() {
            if s.locate_stagnation() {
                s.forced_transition();
            }
            s.reset_first_nodes();
        }
        sync(systems);
        if change < best.0 && it >= SWEEPS_UNRATED {
            let states = systems
                .iter()
                .map(|s| (s.x.clone(), s.regime.clone(), s.stag_index));
            best = (change, states.collect());
        }
        if change < SWEEP_TOL {
            break;
        }
    }
    for (s, (x, regime, stag_index)) in systems.iter_mut().zip(best.1) {
        (s.x, s.regime, s.stag_index) = (x, regime, stag_index);
    }
    sync(systems);
    for s in systems.iter_mut() {
        s.locate_stagnation();
        s.forced_transition();
        s.limit_shape_factor();
        s.mark_transition_nodes();
    }
    sync(systems);
}

/// First turbulent node of each surface (upper, lower); for a laminar surface the node
/// beyond its trailing edge (-1 or `n`).
fn transition_nodes(s: &System) -> [isize; 2] {
    let [up, lo] = s
        .sides()
        .map(|(idx, _)| idx.into_iter().find(|&i| s.is_turbulent(i)));
    [
        up.map_or(-1, |i| i as isize),
        lo.map_or(s.n as isize, |i| i as isize),
    ]
}

/// Nodes by which the transition of each surface moved between `before` and `after`
/// (positive downstream).
fn transition_moves(before: [isize; 2], after: [isize; 2]) -> [isize; 2] {
    // Upper surface: node indices decrease downstream
    [before[0] - after[0], after[1] - before[1]]
}

/// Step control for the transition moves of one element (per surface). The linearization
/// does not see a regime change. A move reversing the last one tends to carry the
/// transition back and forth between two intervals, and a transition reaching or leaving the
/// trailing-edge node (laminar flow up to the trailing edge) changes the start of the wake
/// discontinuously: such steps are shortened. Other moves are taken whole, also over
/// several intervals: they are what a transition point travelling to its converged interval
/// does, and halving each of them would cut the convergence rate to one half.
#[derive(Clone, Copy, Default)]
struct TransitionMoves {
    /// Direction of the last move (+1 downstream, -1 upstream, 0 none yet).
    last: [isize; 2],
}

impl TransitionMoves {
    /// Whether the moves of `s` since `before` (see `transition_nodes`) call for a shorter
    /// step.
    fn suspect(&self, s: &System, before: [isize; 2]) -> bool {
        let after = transition_nodes(s);
        let n = s.n as isize;
        let at_te = |t: [isize; 2], side: usize| {
            if side == 0 { t[0] <= 0 } else { t[1] >= n - 1 }
        };
        let d = transition_moves(before, after);
        (0..2).any(|side| {
            d[side] != 0
                && (d[side].signum() == -self.last[side]
                    || at_te(before, side) != at_te(after, side))
        })
    }

    /// Record the accepted moves since `before`.
    fn update(&mut self, s: &System, before: [isize; 2]) {
        for (l, d) in self
            .last
            .iter_mut()
            .zip(transition_moves(before, transition_nodes(s)))
        {
            if d != 0 {
                *l = d.signum();
            }
        }
    }
}

/// Starting solution of the multi-element Newton iteration.
#[derive(Clone, Copy)]
pub(crate) enum MultiStart<'a> {
    /// Local march with the inviscid edge velocities.
    March,
    /// Local march, improved by quasi-simultaneous sweeps (`quasi`).
    Sweeps(Sweeps),
    /// Local march with the displacement of attached layers in the inviscid flow: the flow
    /// shortly after an impulsive start.
    CappedMarch,
    /// Converged state of a neighbouring operating point.
    Previous(&'a MultiNewtonState),
}

impl<'a> MultiStart<'a> {
    /// Starting solution of element `k`.
    fn element(self, k: usize) -> Start<'a> {
        match self {
            MultiStart::March | MultiStart::Sweeps(_) | MultiStart::CappedMarch => Start::March,
            MultiStart::Previous(st) => Start::Previous(&st.elements[k].state),
        }
    }
}

/// How the iterations of an attempt are carried out.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Method {
    /// Newton's method with the transition free from the start.
    Free,
    /// Newton's method with the transition held at the starting nodes at first.
    HeldTransition,
    /// Implicit steps in pseudo-time with the time terms of the unsteady boundary-layer
    /// equations (`bl_equations::time_jacobian`). The time step grows with the falling
    /// residual (switched evolution relaxation); the last steps are Newton's method, and only
    /// they can converge. The states on the way are those of a developing separation, for which
    /// Newton's linearization alone is too far from the solution.
    PseudoTime,
}

/// First and smallest Courant number of the pseudo-time steps. Smaller ones do worse: in
/// separated flow disturbances also run upstream, and the interval equations, which look
/// upstream, damp those with long steps only.
const COURANT_MIN: f64 = 1.0;
/// Largest increase and decrease of the Courant number per step.
const COURANT_UP: f64 = 2.0;
const COURANT_DOWN: f64 = 0.2;
/// Courant number from which the time terms are dropped (Newton's method).
const COURANT_NEWTON: f64 = 1e5;
/// Largest number of pseudo-time steps.
const MAX_PSEUDO: usize = 300;
/// Residual (Euclidean norm) above which an attempt is given up after `PSEUDO_TRIAL` steps.
const PSEUDO_LOST: f64 = 1e3;
const PSEUDO_TRIAL: usize = 20;

/// Largest shape factors of the capped march: attached laminar and turbulent layers.
const H_CAP_LAMINAR: f64 = 2.6;
const H_CAP_TURBULENT: f64 = 1.6;

/// Solve the coupled problem of all elements at `alpha_deg` from the starting solution
/// `start`. Every iteration is counted in `effort`, which can stop the solution.
fn solve_multi(
    solver: &CachedMultiSolver,
    alpha_deg: f64,
    p: Params,
    xtr: [f64; 2],
    start: MultiStart<'_>,
    method: Method,
    effort: &Effort,
) -> MultiNewtonSolution {
    let freeze = method == Method::HeldTransition;
    let els = &solver.solver.geometry.elements;
    let inters = solver.interactions(alpha_deg);
    let mut systems = Vec::with_capacity(els.len());
    let (mut x_off, mut m_off) = (0, 0);
    for (e, inter) in els.iter().zip(inters) {
        let mut s = System::new(e, inter, p, xtr, x_off, m_off);
        s.h_min_wake = H_MIN_WAKE_MULTI;
        x_off += s.dim();
        m_off += s.n_m();
        systems.push(s);
    }
    let dim = x_off;

    // Starting states of all elements first, then the stagnation points etc. with the
    // edge velocities of the complete configuration
    let march: Vec<bool> = systems
        .iter_mut()
        .enumerate()
        .map(|(k, s)| s.load_start(start.element(k)))
        .collect();
    if let MultiStart::CappedMarch = start {
        for s in systems.iter_mut() {
            s.cap_shape(H_CAP_LAMINAR, H_CAP_TURBULENT);
        }
    }
    sync(&mut systems);
    if let MultiStart::Previous(st) = start {
        shift_with_stagnation(&mut systems, st);
    }
    for (s, m) in systems.iter_mut().zip(march) {
        s.finish_start(m);
    }
    sync(&mut systems);
    if let MultiStart::Sweeps(how) = start {
        sweep(&mut systems, how, effort);
    }

    let mut dense = vec![false; dim];
    for s in &systems {
        for (j, d) in s.dense_columns().into_iter().enumerate() {
            dense[s.x_off + j] = d;
        }
    }
    let debug = std::env::var("RUSTFOIL_NEWTON_DEBUG").is_ok();
    let mut converged = false;
    let mut iterations = 0;
    let mut last_step = f64::NAN;
    let mut r_hist: Vec<f64> = Vec::new();
    let mut frozen = freeze;
    // Transition step control of every element
    let mut tr_moves = vec![TransitionMoves::default(); systems.len()];
    let max_it = effort.max_newton.unwrap_or(match method {
        Method::Free => MAX_NEWTON_MULTI,
        Method::HeldTransition => MAX_NEWTON_MULTI + FREEZE_MAX,
        Method::PseudoTime => MAX_PSEUDO,
    });
    let mut courant = match method {
        Method::PseudoTime => COURANT_MIN,
        _ => f64::INFINITY,
    };
    let mut r_before = f64::NAN;
    for it in 1..=max_it {
        if !effort.step() {
            break;
        }
        iterations = it;
        let mut res = vec![0.0; dim];
        let mut jac = BorderedMatrix::zeros(&dense);
        let newton = courant >= COURANT_NEWTON;
        for s in systems.iter_mut() {
            s.inv_courant = if newton { 0.0 } else { 1.0 / courant };
        }
        for s in &systems {
            s.assemble_into(&mut res, &mut jac);
        }
        if method == Method::PseudoTime {
            // Courant number of the next step
            let r = res.iter().map(|r| r * r).sum::<f64>().sqrt();
            if it > PSEUDO_TRIAL && (r > PSEUDO_LOST || !r.is_finite()) {
                break;
            }
            let ratio = (r_before / r).clamp(COURANT_DOWN, COURANT_UP);
            if ratio.is_finite() {
                courant = (courant * ratio).clamp(COURANT_MIN, COURANT_NEWTON);
            }
            r_before = r;
        }
        if frozen && it > FREEZE_MAX {
            frozen = false;
        }
        let rhs: Vec<f64> = res.iter().map(|r| -r).collect();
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
        let mut dmg = vec![0.0; systems[0].n_mg()];
        for s in &systems {
            for c in 0..s.n_m() {
                dmg[s.m_off + c] = dx[s.x_off + s.m_col(c)];
            }
        }
        let slice = |s: &System| s.x_off..s.x_off + s.dim();
        let mut rlx = systems
            .iter()
            .map(|s| s.relaxation(&dx[slice(s)], &dmg))
            .fold(1.0_f64, f64::min);
        let rmax = res.iter().fold(0.0_f64, |m, r| m.max(r.abs()));
        if r_hist.len() >= 2 {
            let r2 = r_hist[r_hist.len() - 2];
            if (rmax - r2).abs() < CYCLE_TOL * rmax {
                rlx *= CYCLE_DAMPING;
            }
        }
        r_hist.push(rmax);
        let nrm = systems
            .iter()
            .map(|s| s.update_norm(&dx[slice(s)], &dmg, rlx))
            .fold(0.0_f64, f64::max);
        last_step = nrm;
        if debug {
            let imax = (0..dim)
                .max_by(|&a, &b| res[a].abs().total_cmp(&res[b].abs()))
                .unwrap_or(0);
            let el = systems
                .iter()
                .position(|s| slice(s).contains(&imax))
                .unwrap_or(0);
            let stags: Vec<usize> = systems.iter().map(|s| s.stag_index).collect();
            let trs: Vec<[usize; 2]> = systems.iter().map(|s| s.transition_stations()).collect();
            eprintln!(
                "it {it}: |R| max {rmax:.3e} at element {el} row {}, rlx {rlx:.3}, dmax {nrm:.3e}, \
                 stag {stags:?}, transition {trs:?}",
                imax - systems[el].x_off
            );
            // RUSTFOIL_NEWTON_NODES=element,first,last
            if let Some(v) = std::env::var("RUSTFOIL_NEWTON_NODES").ok().and_then(|v| {
                let p: Vec<usize> = v.split(',').filter_map(|t| t.parse().ok()).collect();
                (p.len() == 3).then_some(p)
            }) {
                let s = &systems[v[0]];
                for i in v[1]..v[2].min(s.n) {
                    let nd = s.node(NodeRef::Contour(i));
                    let r = s.x_off + 3 * i;
                    eprintln!(
                        "    node {i}: theta {:.3e} H {:.3} ue {:.4} s1 {:.3e} {:?} R ({:.2e}, {:.2e}, {:.2e})",
                        nd.theta,
                        nd.h(),
                        nd.ue,
                        nd.s1,
                        s.regime[i],
                        res[r],
                        res[r + 1],
                        res[r + 2]
                    );
                }
            }
        }

        let saved: Vec<_> = systems
            .iter()
            .map(|s| {
                (
                    s.x.clone(),
                    s.regime.clone(),
                    s.stag_index,
                    s.s_forced,
                    (s.stag_zone, s.stag_zone_index),
                )
            })
            .collect();
        let tr_before: Vec<[isize; 2]> = systems.iter().map(transition_nodes).collect();
        let mut tr_halvings = 0;
        loop {
            for (s, sv) in systems.iter_mut().zip(&saved) {
                let r = s.x_off..s.x_off + s.dim();
                for (x, d) in s.x.iter_mut().zip(&dx[r]) {
                    *x += rlx * d;
                }
                s.clip_ctau(&sv.0, &sv.1);
            }
            sync(&mut systems);
            let mut moved = false;
            for s in systems.iter_mut() {
                if s.locate_stagnation() {
                    s.forced_transition();
                    s.reset_first_nodes();
                    moved = true;
                }
            }
            if moved {
                sync(&mut systems);
            }
            for s in systems.iter_mut() {
                if frozen {
                    s.mark_transition_nodes();
                } else {
                    s.update_regimes();
                }
            }
            let valid = systems.iter().all(|s| s.states_valid());
            // Steps with a suspect transition move are shortened (see `TransitionMoves`)
            let tr_moved = valid
                && tr_halvings < TR_HALVINGS
                && systems
                    .iter()
                    .zip(&tr_before)
                    .zip(&tr_moves)
                    .any(|((s, &b), m)| m.suspect(s, b));
            if (valid && !tr_moved) || rlx < RLX_MIN {
                break;
            }
            if tr_moved {
                tr_halvings += 1;
            }
            for (s, sv) in systems.iter_mut().zip(&saved) {
                s.x.clone_from(&sv.0);
                s.regime.clone_from(&sv.1);
                s.stag_index = sv.2;
                s.s_forced = sv.3;
                (s.stag_zone, s.stag_zone_index) = sv.4;
            }
            sync(&mut systems);
            for s in systems.iter_mut() {
                s.update_stagnation_s();
            }
            rlx *= 0.5;
        }
        for ((m, s), &b) in tr_moves.iter_mut().zip(&systems).zip(&tr_before) {
            m.update(s, b);
        }
        let mut limited = false;
        for s in systems.iter_mut() {
            limited |= s.limit_shape_factor();
        }
        if limited {
            sync(&mut systems);
        }
        for s in systems.iter_mut() {
            s.limit_amplification();
        }
        if nrm < NEWTON_TOL && rlx > 0.99 && !newton {
            // Steady in time: Newton's method from here on
            courant = COURANT_NEWTON;
            r_before = f64::NAN;
            continue;
        }
        if nrm < NEWTON_TOL && rlx > 0.99 {
            if frozen {
                frozen = false;
                for s in systems.iter_mut() {
                    s.update_regimes();
                }
                continue;
            }
            converged = true;
            break;
        }
    }
    if std::env::var("RUSTFOIL_NEWTON_TRACE").is_ok() {
        eprintln!(
            "solve_multi alpha {alpha_deg:.4} re {:.0} freeze {freeze}: converged {converged}, \
             {iterations} it",
            p.re
        );
    }
    // An attempt stopped before its first iteration leaves the record of the one before
    if iterations > 0 {
        effort.last_step.set(last_step);
    }
    let elements: Vec<NewtonSolution> = systems
        .iter()
        .map(|s| s.solution(alpha_deg, converged, iterations))
        .collect();
    let state = MultiNewtonState {
        alpha: alpha_deg,
        elements: elements.clone(),
        contour_s: systems.iter().map(|s| s.airfoil.s.clone()).collect(),
        wake_s: systems.iter().map(|s| s.inter.wake.s.clone()).collect(),
    };
    MultiNewtonSolution {
        elements,
        converged,
        iterations,
        last_step,
        attempt: match method {
            Method::PseudoTime => NewtonAttempt::PseudoTime,
            _ => attempt(freeze),
        },
        state,
    }
}

/// Fallback cascade of one operating point of a multi-element airfoil.
struct Cascade<'a> {
    solver: CachedMultiSolver<'a>,
    alpha: f64,
    cond: &'a OperatingConditions,
    /// Forced transition x of the upper and lower surfaces.
    xtr: [f64; 2],
    effort: &'a Effort<'a>,
    /// Last iterate of the first attempt if it failed, for diagnosis of points that do not
    /// converge.
    first_failed: RefCell<Option<MultiNewtonSolution>>,
}

/// Shares of the upwind weighting on the way back to the actual scheme (`pseudo_time`).
const UPWIND_STEPS: [f64; 2] = [0.5, 0.0];

/// Smallest incidence step [deg] of the continuation between operating points.
const CONT_STEP_MIN: f64 = 0.25;

impl<'a> Cascade<'a> {
    fn new(
        solver: &'a MultiPanelSolver,
        alpha: f64,
        cond: &'a OperatingConditions,
        effort: &'a Effort<'a>,
    ) -> Self {
        Self {
            solver: CachedMultiSolver::new(solver),
            alpha,
            cond,
            xtr: [cond.xtr_upper, cond.xtr_lower],
            effort,
            first_failed: RefCell::new(None),
        }
    }

    /// Free transition first, then with the transition held at first.
    fn run(&self, alpha: f64, p: Params, start: MultiStart<'_>) -> Option<MultiNewtonSolution> {
        for method in [Method::Free, Method::HeldTransition] {
            // The first attempt also provides the iterate of a failed point
            let first = self.first_failed.borrow().is_none();
            if !first && self.effort.stopped().is_some() {
                return None;
            }
            let sol = solve_multi(&self.solver, alpha, p, self.xtr, start, method, self.effort);
            if sol.converged {
                return Some(sol);
            }
            if first {
                self.first_failed.replace(Some(sol));
            }
        }
        None
    }

    /// Solution at `alpha` from the converged `state`; too large steps are halved down to
    /// `CONT_STEP_MIN`.
    fn continuation(
        &self,
        p: Params,
        state: &MultiNewtonState,
        alpha: f64,
    ) -> Option<MultiNewtonSolution> {
        self.run(alpha, p, MultiStart::Previous(state))
            .or_else(|| self.halved_continuation(p, state, alpha))
    }

    /// `continuation` over the incidence halfway.
    fn halved_continuation(
        &self,
        p: Params,
        state: &MultiNewtonState,
        alpha: f64,
    ) -> Option<MultiNewtonSolution> {
        if (alpha - state.alpha).abs() <= CONT_STEP_MIN {
            return None;
        }
        let mid = self.continuation(p, state, 0.5 * (state.alpha + alpha))?;
        self.continuation(p, &mid.state, alpha)
    }

    /// Converged solution with the parameters `p`: from `prev` by continuation if given, else
    /// from the local march at the point itself or, by continuation, at zero incidence; if
    /// that fails, the same two with the marches improved by quasi-simultaneous sweeps. In this
    /// order a point that converges without the sweeps keeps its solution (branch).
    fn solve_point(&self, p: Params, prev: Option<&MultiNewtonState>) -> Option<Staged> {
        let alpha = self.alpha;
        let from = |fresh: &dyn Fn(f64) -> Option<MultiNewtonSolution>| -> Option<Staged> {
            if let Some(sol) = fresh(alpha) {
                return Some((CascadeStage::Start, sol));
            }
            if alpha.abs() < CONT_STEP_MIN || prev.is_some() {
                return None;
            }
            let anchor = fresh(0.0)?;
            self.continuation(p, &anchor.state, alpha)
                .map(|sol| (CascadeStage::ZeroIncidence, sol))
        };
        // From the neighbour in one step, in pseudo-time, then in smaller steps
        let from_neighbour = |st: &MultiNewtonState| {
            self.run(alpha, p, MultiStart::Previous(st))
                .or_else(|| self.run_pseudo(p, MultiStart::Previous(st)))
                .or_else(|| self.halved_continuation(p, st, alpha))
        };
        prev.and_then(from_neighbour)
            .map(|sol| (CascadeStage::Neighbour, sol))
            .or_else(|| from(&|a| self.run(a, p, MultiStart::March)))
            .or_else(|| from(&|a| self.run_sweeps(a, p)))
    }

    /// Solution from the marches improved by quasi-simultaneous sweeps.
    fn run_sweeps(&self, alpha: f64, p: Params) -> Option<MultiNewtonSolution> {
        SWEEPS
            .iter()
            .find_map(|&s| self.run(alpha, p, MultiStart::Sweeps(s)))
    }

    /// Attempt in pseudo-time (`Method::PseudoTime`).
    fn run_pseudo(&self, p: Params, start: MultiStart<'_>) -> Option<MultiNewtonSolution> {
        if self.effort.stopped().is_some() {
            return None;
        }
        let method = Method::PseudoTime;
        let sol = solve_multi(
            &self.solver,
            self.alpha,
            p,
            self.xtr,
            start,
            method,
            self.effort,
        );
        sol.converged.then_some(sol)
    }

    /// Solution in pseudo-time from the local march; if that fails, from the capped march with
    /// the energy equation weighted upwind, which is then taken back to the actual scheme in
    /// the steps `UPWIND_STEPS` (without convergence there, there is no solution).
    fn pseudo_time(&self, p: Params) -> Option<Staged> {
        let upwind = |w: f64| Params {
            energy_upwind: w,
            ..p
        };
        self.run_pseudo(p, MultiStart::March)
            .or_else(|| {
                let mut sol = self.run_pseudo(upwind(1.0), MultiStart::CappedMarch)?;
                for w in UPWIND_STEPS {
                    sol = self.run_pseudo(upwind(w), MultiStart::Previous(&sol.state))?;
                }
                Some(sol)
            })
            .map(|sol| (CascadeStage::Start, sol))
    }

    /// `solve_point` with the parameters at homotopy end (`homotopy_params` with `t = 1`);
    /// if that fails, in pseudo-time (`pseudo_time`); if that fails too, from the solution at
    /// `t = 0` (no laminar-separation amplification,
    /// mild transition shear stress) in the steps `HOMOTOPY_STEPS`, as for a single element.
    fn solve_homotopy(
        &self,
        re: f64,
        ctau_scale: f64,
        prev: Option<&MultiNewtonState>,
    ) -> Option<Staged> {
        let p = |t: f64| homotopy_params(re, self.cond, t, ctau_scale);
        let direct = self.solve_point(p(1.0), prev);
        // Not for the modified closure of the last stage
        let direct = direct.or_else(|| {
            let actual = ctau_scale == 1.0;
            actual.then(|| self.pseudo_time(p(1.0))).flatten()
        });
        direct.or_else(|| {
            let (stage, mut sol) = self.solve_point(p(0.0), prev)?;
            for &t in HOMOTOPY_STEPS.iter() {
                sol = self.run(self.alpha, p(t), MultiStart::Previous(&sol.state))?;
            }
            sol.attempt = NewtonAttempt::Homotopy;
            Some((stage, sol))
        })
    }

    /// All stages, as for a single element (see `cascade::point`): the actual parameters
    /// with the homotopy in the transition parameters (`solve_homotopy`), below
    /// `RE_CONT_MIN` the continuation from a larger Reynolds number, at last a weaker shear
    /// stress at transition (`CTAU_TR_WEAK`, unless fallbacks are forbidden). Unlike a
    /// single element there is no displacement-body result to fall back to.
    fn solve(&self, prev: Option<&MultiNewtonState>) -> Option<Staged> {
        let re = self.cond.reynolds;
        self.solve_homotopy(re, 1.0, prev)
            .or_else(|| {
                if re >= RE_CONT_MIN {
                    return None;
                }
                let re_hi = (RE_CONT_FACTOR * re).max(RE_CONT_MIN);
                let (_, anchor) = self.solve_homotopy(re_hi, 1.0, None)?;
                // Every step starts from the state at the larger Reynolds number (same
                // incidence)
                let step = |r: f64, st: &MultiNewtonState| {
                    let p = homotopy_params(r, self.cond, 1.0, 1.0);
                    self.run(self.alpha, p, MultiStart::Previous(st))
                };
                re_continuation(
                    &step,
                    |s: MultiNewtonSolution| s.state,
                    anchor.state,
                    re_hi,
                    re,
                )
                .map(|sol| (CascadeStage::ReynoldsNumber, sol))
            })
            .or_else(|| {
                if self.cond.forbid_fallback {
                    return None;
                }
                self.solve_homotopy(re, CTAU_TR_WEAK, prev)
                    .map(|(_, sol)| (CascadeStage::WeakTransitionShear, sol))
            })
    }
}

/// Solution and the stage of the cascade it comes from.
type Staged = (CascadeStage, MultiNewtonSolution);

/// Incidence distance [deg] of the neighbouring points from which `multi_branches` continues.
const BRANCH_STEP: f64 = 4.0;

/// Smallest difference in lift coefficient (total or of one element) of two solutions that
/// count as different branches; converged solutions of one branch agree to about 1e-5.
const BRANCH_CL: f64 = 0.005;

/// Different solutions of the equations asked for at one operating point, found in five ways:
/// the whole cascade of `multi_point` (so that its solution is always among them), the two
/// improved marches, and continuation from the incidences `BRANCH_STEP` below and above.
/// Ordered by total lift, largest first. Every way may use the effort limit of a point.
pub(crate) fn multi_branches(
    solver: &MultiPanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
) -> Vec<MultiViscousResult> {
    let p = homotopy_params(cond.reynolds, cond, 1.0, 1.0);
    let mut out: Vec<MultiViscousResult> = Vec::new();
    let (point, _) = multi_point(solver, alpha_deg, cond, None, &Effort::new(cond, None));
    // Not one with the modified closure: those are solutions of other equations
    if point.info.status == PointStatus::Converged {
        out.push(point);
    }
    let sweeps = SWEEPS.map(|s| (Some(s), 0.0));
    let neighbours = [-BRANCH_STEP, BRANCH_STEP].map(|d| (None, d));
    for (sweeps, distance) in sweeps.into_iter().chain(neighbours) {
        let effort = Effort::new(cond, None);
        let cascade = Cascade::new(solver, alpha_deg, cond, &effort);
        let found = match sweeps {
            Some(s) => cascade
                .run(alpha_deg, p, MultiStart::Sweeps(s))
                .map(|sol| (CascadeStage::Start, sol)),
            None => cascade
                .run(alpha_deg + distance, p, MultiStart::March)
                .or_else(|| cascade.run_sweeps(alpha_deg + distance, p))
                .and_then(|sol| cascade.continuation(p, &sol.state, alpha_deg))
                .map(|sol| (CascadeStage::Neighbour, sol)),
        };
        let Some((stage, sol)) = found else {
            continue;
        };
        let info = SolutionInfo {
            stage: Some(stage),
            attempt: Some(sol.attempt),
            total_iterations: effort.used(),
            ..SolutionInfo::new(
                SolverMode::NewtonCoupled,
                PointStatus::Converged,
                sol.last_step,
            )
        };
        let res = multi_result(solver, alpha_deg, cond, &sol, info);
        let same = |o: &MultiViscousResult| {
            (o.cl - res.cl).abs() < BRANCH_CL
                && o.elements
                    .iter()
                    .zip(&res.elements)
                    .all(|(a, b)| (a.cl - b.cl).abs() < BRANCH_CL)
        };
        if !out.iter().any(same) {
            out.push(res);
        }
    }
    out.sort_by(|a, b| b.cl.total_cmp(&a.cl));
    out
}

/// Viscous operating point of a multi-element airfoil (see `Cascade`). Returns the result
/// and the state for the next point. If nothing converged, the coefficients are NaN, and
/// boundary layers and pressures are those of the last iterate of the first attempt. All
/// iterations are counted in `effort`; once it stops the point, no further attempt is
/// started.
pub(crate) fn multi_point(
    solver: &MultiPanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    prev: Option<&MultiNewtonState>,
    effort: &Effort,
) -> (MultiViscousResult, Option<MultiNewtonState>) {
    let cascade = Cascade::new(solver, alpha_deg, cond, effort);
    // `cond.mode` has no effect here, so it does not count as the mode asked for either
    let info = |status: PointStatus, last_step: f64| SolutionInfo {
        total_iterations: effort.used(),
        ..SolutionInfo::new(SolverMode::NewtonCoupled, status, last_step)
    };
    if let Some((stage, sol)) = cascade.solve(prev) {
        let status = if stage == CascadeStage::WeakTransitionShear {
            PointStatus::ModifiedClosure
        } else {
            PointStatus::Converged
        };
        let info = SolutionInfo {
            stage: Some(stage),
            attempt: Some(sol.attempt),
            ..info(status, sol.last_step)
        };
        let res = multi_result(solver, alpha_deg, cond, &sol, info);
        return (res, Some(sol.state));
    }
    if std::env::var("RUSTFOIL_NEWTON_FALLBACK").is_ok() {
        eprintln!("newton (multi): alpha {alpha_deg} not converged");
    }
    // The last iterate of a failed solve may be far off: no coefficients, only the boundary
    // layers for diagnosis
    let sol = cascade
        .first_failed
        .into_inner()
        .expect("a failed cascade keeps its first attempt");
    let status = effort.stopped().unwrap_or(PointStatus::NotConverged);
    let info = info(status, effort.last_step.get());
    let mut res = multi_result(solver, alpha_deg, cond, &sol, info);
    res.mach_check = MachCheck::default();
    for c in [&mut res.cl, &mut res.cd, &mut res.cdf, &mut res.cm] {
        *c = f64::NAN;
    }
    for e in &mut res.elements {
        for c in [&mut e.cl, &mut e.cd, &mut e.cdf, &mut e.cm] {
            *c = f64::NAN;
        }
    }
    (res, None)
}

/// Coefficients and boundary layers of a multi-element solution: lift and moment from the
/// viscous surface pressures, drag of every element from the end of its wake
/// (Squire-Young), all normalized with the reference chord.
fn multi_result(
    solver: &MultiPanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    sol: &MultiNewtonSolution,
    info: SolutionInfo,
) -> MultiViscousResult {
    let c_ref = solver.geometry.ref_chord;
    let gamma: Vec<f64> = sol
        .elements
        .iter()
        .flat_map(|e| e.gamma.iter().copied())
        .collect();
    let inv = solver.build_solution(alpha_deg, cond.mach, &gamma);
    let elements: Vec<ElementViscousResult> = solver
        .geometry
        .elements
        .iter()
        .zip(&sol.elements)
        .zip(inv.elements)
        .map(|((airfoil, es), ei)| {
            let cd = squire_young(es) / c_ref;
            let [upper_bl, lower_bl] =
                surfaces(airfoil, es, cond.n_crit, cond.reynolds, alpha_deg, cd);
            let cdf = (upper_bl.cdf_surface + lower_bl.cdf_surface) / c_ref;
            ElementViscousResult {
                cl: ei.cl,
                cd,
                cdf,
                cm: ei.cm,
                xtr_top: upper_bl.x_tr,
                xtr_bot: lower_bl.x_tr,
                xsep_top: upper_bl.x_sep,
                xsep_bot: lower_bl.x_sep,
                cp: ei.cp,
                x: ei.x,
                y: ei.y,
                upper_bl,
                lower_bl,
            }
        })
        .collect();
    let cd = elements.iter().map(|e| e.cd).sum();
    MultiViscousResult {
        alpha_deg,
        cl: inv.cl,
        cd,
        cdf: elements.iter().map(|e| e.cdf).sum(),
        cm: inv.cm,
        converged: info.status.is_converged(),
        iterations: sol.iterations,
        info,
        mach_check: inv.mach_check,
        elements,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::airfoil::{Airfoil, Point2D};
    use crate::multi::MultiAirfoil;

    /// NACA 2412 with a 0.3c NACA 0012 flap at 30 deg, incidence 0: Newton's method fails from
    /// the local march, the pseudo-time steps reach a solution with the flap separated. It
    /// solves the full equations: Newton's method started from it stays there.
    #[test]
    fn pseudo_time_ends_at_a_solution_of_the_full_equations() {
        let naca = |code: &str| Airfoil::naca4(code, 160, true).unwrap().points;
        let (sin, cos) = 30.0_f64.to_radians().sin_cos();
        let flap = naca("0012")
            .iter()
            .map(|p| {
                let (x, y) = (0.3 * p.x, 0.3 * p.y);
                Point2D::new(0.95 + x * cos + y * sin, -0.04 - x * sin + y * cos)
            })
            .collect();
        let mut geo = MultiAirfoil::from_contours("flap 30", vec![naca("2412"), flap]).unwrap();
        geo.ref_chord = 1.0;
        let solver = MultiPanelSolver::new(geo.repanel_for_coupling(240).unwrap()).unwrap();
        let cond = OperatingConditions {
            reynolds: 2.5e6,
            ..Default::default()
        };
        let effort = Effort::new(&cond, None);
        let cached = CachedMultiSolver::new(&solver);
        let p = homotopy_params(cond.reynolds, &cond, 1.0, 1.0);
        let run = |start: MultiStart<'_>, method: Method| {
            solve_multi(&cached, 0.0, p, [1.0, 1.0], start, method, &effort)
        };
        assert!(!run(MultiStart::March, Method::Free).converged);
        let sol = run(MultiStart::March, Method::PseudoTime);
        assert!(sol.converged, "last step {:.2e}", sol.last_step);
        assert_eq!(sol.attempt, NewtonAttempt::PseudoTime);
        let again = run(MultiStart::Previous(&sol.state), Method::Free);
        assert!(
            again.converged && again.iterations <= 6,
            "{}",
            again.iterations
        );
        for (a, b) in sol.elements.iter().zip(&again.elements) {
            for (x, y) in a.gamma.iter().zip(&b.gamma) {
                assert!((x - y).abs() < 1e-4, "{x} against {y}");
            }
        }
    }
}
