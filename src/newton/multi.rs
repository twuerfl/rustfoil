// SPDX-License-Identifier: MIT OR Apache-2.0

//! Simultaneous coupling for multi-element airfoils: one boundary layer and wake per
//! element (`System` with its own unknowns), coupled through the edge velocities, which
//! depend on the mass defects of all elements and wakes. The Newton step is taken for all
//! elements together with the same step control as for a single element. Wakes do not
//! merge with the boundary layers of downstream elements (no confluent layers).

use super::iteration::{
    CYCLE_DAMPING, CYCLE_TOL, FREEZE_MAX, MAX_NEWTON, NEWTON_TOL, RLX_MIN, TR_HALVINGS,
};
use super::result::{squire_young, surfaces};
use super::start::wake_nodes;
use super::*;
use crate::bordered_lu::{BorderedLu, BorderedMatrix};
use crate::boundary_layer::OperatingConditions;
use crate::multi::{ElementViscousResult, MultiPanelSolver, MultiViscousResult};
use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};

/// Iterations of the multi-element Newton loop (the coupling between the elements slows
/// convergence somewhat).
const MAX_NEWTON_MULTI: usize = 2 * MAX_NEWTON;

/// Converged state of all elements, for the continuation to a neighbouring point.
#[derive(Debug, Clone)]
pub(crate) struct MultiNewtonState {
    alpha: f64,
    elements: Vec<NewtonState>,
}

pub(crate) struct MultiNewtonSolution {
    pub elements: Vec<NewtonSolution>,
    pub converged: bool,
    pub iterations: usize,
    pub state: MultiNewtonState,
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

fn transition_nodes(s: &System) -> Vec<usize> {
    (0..s.n)
        .filter(|&i| s.regime[i] == Regime::Transition)
        .collect()
}

/// Solve the coupled problem of all elements at `alpha_deg`, starting from `prev` (state of
/// a neighbouring point) or from a local march with the inviscid edge velocities.
pub(crate) fn solve_multi(
    solver: &MultiPanelSolver,
    alpha_deg: f64,
    p: Params,
    xtr: [f64; 2],
    prev: Option<&MultiNewtonState>,
    freeze: bool,
) -> MultiNewtonSolution {
    let els = &solver.geometry.elements;
    let n_wake: Vec<usize> = els.iter().map(|e| wake_nodes(e.points.len())).collect();
    let inters = solver.interactions(alpha_deg, &n_wake);
    let mut systems = Vec::with_capacity(els.len());
    let (mut x_off, mut m_off) = (0, 0);
    for (e, inter) in els.iter().zip(inters) {
        let s = System::new(e, inter, p, xtr, x_off, m_off);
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
        .map(|(k, s)| {
            let start = prev.map_or(Start::March, |st| Start::Previous(&st.elements[k]));
            s.load_start(start)
        })
        .collect();
    sync(&mut systems);
    for (s, m) in systems.iter_mut().zip(march) {
        s.finish_start(m);
    }
    sync(&mut systems);

    let mut dense = vec![false; dim];
    for s in &systems {
        for (j, d) in s.dense_columns().into_iter().enumerate() {
            dense[s.x_off + j] = d;
        }
    }
    let debug = std::env::var("RUSTFOIL_NEWTON_DEBUG").is_ok();
    let mut converged = false;
    let mut iterations = 0;
    let mut r_hist: Vec<f64> = Vec::new();
    let mut frozen = freeze;
    let max_it = if frozen {
        MAX_NEWTON_MULTI + FREEZE_MAX
    } else {
        MAX_NEWTON_MULTI
    };
    for it in 1..=max_it {
        iterations = it;
        let mut res = vec![0.0; dim];
        let mut jac = BorderedMatrix::zeros(&dense);
        for s in &systems {
            s.assemble_into(&mut res, &mut jac);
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
        let tr_before: Vec<Vec<usize>> = systems.iter().map(transition_nodes).collect();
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
            let tr_moved = valid
                && tr_halvings < TR_HALVINGS
                && systems
                    .iter()
                    .zip(&tr_before)
                    .any(|(s, b)| transition_nodes(s) != *b);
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
    let elements: Vec<NewtonSolution> = systems
        .iter()
        .map(|s| s.solution(alpha_deg, converged, iterations))
        .collect();
    let state = MultiNewtonState {
        alpha: alpha_deg,
        elements: elements.iter().map(|e| e.state.clone()).collect(),
    };
    MultiNewtonSolution {
        elements,
        converged,
        iterations,
        state,
    }
}

/// Free transition first, then with the transition held at first.
fn run(
    solver: &MultiPanelSolver,
    alpha: f64,
    p: Params,
    xtr: [f64; 2],
    prev: Option<&MultiNewtonState>,
) -> Option<MultiNewtonSolution> {
    [false, true]
        .into_iter()
        .map(|f| solve_multi(solver, alpha, p, xtr, prev, f))
        .find(|s| s.converged)
}

/// Smallest incidence step [deg] of the continuation between operating points.
const CONT_STEP_MIN: f64 = 0.25;

/// Solution at `alpha` from the converged `state`; too large steps are halved down to
/// `CONT_STEP_MIN`.
fn continuation(
    solver: &MultiPanelSolver,
    p: Params,
    xtr: [f64; 2],
    state: &MultiNewtonState,
    alpha: f64,
) -> Option<MultiNewtonSolution> {
    if let Some(sol) = run(solver, alpha, p, xtr, Some(state)) {
        return Some(sol);
    }
    if (alpha - state.alpha).abs() <= CONT_STEP_MIN {
        return None;
    }
    let mid = continuation(solver, p, xtr, state, 0.5 * (state.alpha + alpha))?;
    continuation(solver, p, xtr, &mid.state, alpha)
}

/// Viscous operating point of a multi-element airfoil: from `prev` by continuation if
/// given, else from a local march; if that fails, by continuation from zero incidence.
/// Returns the result (`converged` false and the last iterate if nothing converged) and
/// the state for the next point.
pub(crate) fn multi_point(
    solver: &MultiPanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    prev: Option<&MultiNewtonState>,
) -> (MultiViscousResult, Option<MultiNewtonState>) {
    let p = Params::new(cond.reynolds, cond.n_crit);
    let xtr = [cond.xtr_upper, cond.xtr_lower];
    let sol = prev
        .and_then(|st| continuation(solver, p, xtr, st, alpha_deg))
        .or_else(|| run(solver, alpha_deg, p, xtr, None))
        .or_else(|| {
            if alpha_deg.abs() < CONT_STEP_MIN || prev.is_some() {
                return None;
            }
            let anchor = run(solver, 0.0, p, xtr, None)?;
            continuation(solver, p, xtr, &anchor.state, alpha_deg)
        });
    match sol {
        Some(sol) => {
            let state = sol.state.clone();
            (multi_result(solver, alpha_deg, cond, &sol), Some(state))
        }
        None => {
            if std::env::var("RUSTFOIL_NEWTON_FALLBACK").is_ok() {
                eprintln!("newton (multi): alpha {alpha_deg} not converged");
            }
            // The last iterate of a failed solve may be far off: no coefficients, only the
            // boundary layers for diagnosis
            let sol = solve_multi(solver, alpha_deg, p, xtr, prev, false);
            let mut res = multi_result(solver, alpha_deg, cond, &sol);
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
    }
}

/// Coefficients and boundary layers of a multi-element solution: lift and moment from the
/// viscous surface pressures, drag of every element from the end of its wake
/// (Squire-Young), all normalized with the reference chord.
fn multi_result(
    solver: &MultiPanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    sol: &MultiNewtonSolution,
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
        converged: sol.converged,
        iterations: sol.iterations,
        elements,
    }
}
