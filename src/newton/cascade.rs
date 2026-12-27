// SPDX-License-Identifier: MIT OR Apache-2.0

//! Operating points and sweeps: fallback cascade (transition held, homotopy in the bubble
//! parameters), continuation in incidence and in the Reynolds number, upwind weighting of the
//! energy equation, weaker shear stress at transition, and the displacement-body fallback.

use super::result::result;
use super::*;
use crate::boundary_layer::{AeroPointResult, OperatingConditions, PolarType, SolverMode};
use crate::error::Result;
use crate::status::{CascadeStage, PointStatus, SolutionInfo};
use std::cell::{Cell, OnceCell};
use std::sync::atomic::AtomicBool;

/// Continuation for points not converging directly: the largest shape factor of the
/// transition shear stress starts at `H_TR_HOMOTOPY_START` (or its actual value, if
/// smaller), the additional amplification in separated flow at zero and the factor on the
/// transition shear stress at one; all are then moved to their actual values in the steps
/// `HOMOTOPY_STEPS` of the homotopy parameter.
const H_TR_HOMOTOPY_START: f64 = 6.0;
pub(super) const HOMOTOPY_STEPS: [f64; 2] = [0.5, 1.0];

/// Factor on the transition shear stress (relative to the actual one) of the last stage of
/// the cascade. Short leading-edge bubbles of very high shape factor (NLF(1)-0215F at
/// Re 8e6, alpha <= -3.5 deg: H up to 8 within a few panels) leave no solution: the Newton
/// step wants a shape factor below its lower limit behind reattachment, as the shear stress
/// of the correlation is too strong there (XFOIL: H = 3.5 at the first turbulent node).
pub(super) const CTAU_TR_WEAK: f64 = 0.5;

/// Smallest incidence step [deg] of the continuation between operating points.
const CONT_STEP_MIN: f64 = 0.25;

/// Viscous operating point with the simultaneous coupling (`SolverMode::NewtonCoupled`).
///
/// The airfoil is repaneled for the coupling (`Airfoil::repanel_for_coupling`); the
/// displacement-body solver provides the starting solution and the result if the Newton
/// iteration does not converge.
pub(crate) fn solve_viscous(
    solver: &PanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    effort: &Effort,
) -> Result<AeroPointResult> {
    let coupled = coupling_solver(solver)?;
    Ok(point(&coupled, alpha_deg, cond, None, effort)?.0)
}

/// Angle-of-attack sweep with the simultaneous coupling. Starting from the angle closest
/// to zero, every point starts from the converged state of its neighbour (continuation);
/// results are returned in the order of `alphas`. The effort limit applies to every point,
/// `cancel` to the whole sweep.
pub(crate) fn sweep_alpha(
    solver: &PanelSolver,
    alphas: &[f64],
    cond: &OperatingConditions,
    cancel: Option<&AtomicBool>,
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
            let effort = Effort::new(cond, cancel);
            let r = point(&coupled, alphas[i], cond, prev.as_ref(), &effort);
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
pub(crate) fn coupling_solver(solver: &PanelSolver) -> Result<PanelSolver> {
    let n_panels = solver.n_nodes - 1;
    PanelSolver::new(solver.airfoil.repanel_for_coupling(n_panels)?)
}

/// One operating point on the coupling solver, starting from `prev` (converged state of a
/// neighbouring point) if given, else (and if that fails) from the displacement-body
/// result. Returns the result and, if Newton converged, its state. All iterations are
/// counted in `effort`; once it stops the point, no further attempt is started.
pub(crate) fn point(
    coupled: &PanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    prev: Option<&NewtonState>,
    effort: &Effort,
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
        let _ = hybrid.set(coupled.solve_viscous_effort(alpha_deg, &start_cond, effort)?);
    }
    let (re, mach) = hybrid
        .get()
        .map_or((cond.reynolds, cond.mach), |s| (s.reynolds_eff, s.mach_eff));
    // Displacement-body result at zero incidence, start of the anchor there
    let hybrid_zero: OnceCell<Option<AeroPointResult>> = OnceCell::new();
    let cached = CachedSolver::new(coupled);
    let ctau_scale = Cell::new(1.0);
    let energy_upwind = Cell::new(false);
    // Homotopy parameter t in [0, 1]: shear stress at transition and amplification in
    // separated flow between their homotopy start and their actual values
    let attempt_re = |re: f64, alpha: f64, s: Start, t: f64, freeze: bool| {
        if effort.stopped().is_some() {
            return None;
        }
        let mut p = homotopy_params(re, cond, t, ctau_scale.get());
        if energy_upwind.get() {
            p.energy_upwind = 1.0;
        }
        let sol = solve(
            &cached,
            alpha,
            p,
            [cond.xtr_upper, cond.xtr_lower],
            s,
            freeze,
            effort,
        );
        sol.converged.then_some(sol)
    };
    // Free transition first; if that fails, again with the transition held at first; if
    // that fails too, with a weaker shear stress at transition in separation bubbles,
    // continued to the actual value
    let run_re = |re: f64, alpha: f64, s: Start| {
        let attempt = |alpha: f64, s: Start, t: f64, f: bool| attempt_re(re, alpha, s, t, f);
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
            sol.attempt = NewtonAttempt::Homotopy;
            Some(sol)
        })
    };
    let run = |alpha: f64, s: Start| run_re(re, alpha, s);
    let at_stage = |stage: CascadeStage| move |sol: NewtonSolution| (stage, sol);
    let local = || {
        prev.and_then(|state| continuation(&run, state, alpha_deg))
            .map(at_stage(CascadeStage::Neighbour))
            .or_else(|| {
                let start = match hybrid.get() {
                    Some(s) => s,
                    None => {
                        let s = coupled
                            .solve_viscous_effort(alpha_deg, &start_cond, effort)
                            .ok()?;
                        hybrid.get_or_init(|| s)
                    }
                };
                run(alpha_deg, Start::Hybrid([&start.upper_bl, &start.lower_bl]))
                    .map(at_stage(CascadeStage::Start))
            })
            .or_else(|| {
                // Continuation from zero incidence, where the boundary layers are mildest
                // (not within sweeps: their chain has come from there already)
                if alpha_deg.abs() < CONT_STEP_MIN || prev.is_some() {
                    return None;
                }
                let zero = hybrid_zero
                    .get_or_init(|| coupled.solve_viscous_effort(0.0, &start_cond, effort).ok())
                    .as_ref()?;
                let anchor = run(0.0, Start::Hybrid([&zero.upper_bl, &zero.lower_bl]))?;
                continuation(&run, &anchor.state, alpha_deg)
                    .map(at_stage(CascadeStage::ZeroIncidence))
            })
    };
    let converged = |(stage, sol)| (stage, sol, PointStatus::Converged);
    let sol = local()
        .or_else(|| {
            // Continuation in the Reynolds number from a larger one, where long laminar
            // separation bubbles are absent (low Reynolds numbers)
            if re >= RE_CONT_MIN {
                return None;
            }
            let re_hi = (RE_CONT_FACTOR * re).max(RE_CONT_MIN);
            let hi_cond = OperatingConditions {
                reynolds: re_hi,
                ..start_cond
            };
            let hi = coupled
                .solve_viscous_effort(alpha_deg, &hi_cond, effort)
                .ok()?;
            let anchor = run_re(
                re_hi,
                alpha_deg,
                Start::Hybrid([&hi.upper_bl, &hi.lower_bl]),
            )?;
            re_continuation(
                &|re, st: &NewtonState| run_re(re, alpha_deg, Start::Previous(st)),
                |sol: NewtonSolution| sol.state,
                anchor.state,
                re_hi,
                re,
            )
            .map(at_stage(CascadeStage::ReynoldsNumber))
        })
        .map(converged)
        .or_else(|| {
            // Upwind weighting of the energy equation (modified discretization)
            if cond.forbid_fallback {
                return None;
            }
            energy_upwind.set(true);
            let sol = local();
            energy_upwind.set(false);
            sol.map(|(_, sol)| {
                (
                    CascadeStage::UpwindEnergy,
                    sol,
                    PointStatus::ModifiedDiscretization,
                )
            })
        })
        .or_else(|| {
            // Last resort: a weaker shear stress at transition (modified equations)
            if cond.forbid_fallback {
                return None;
            }
            ctau_scale.set(CTAU_TR_WEAK);
            local().map(|(_, sol)| {
                (
                    CascadeStage::WeakTransitionShear,
                    sol,
                    PointStatus::ModifiedClosure,
                )
            })
        });
    let cl_inviscid = coupled.solve_alpha(alpha_deg, cond.mach).cl;
    let Some((stage, sol, status)) = sol else {
        if cond.forbid_fallback {
            let status = effort.stopped().unwrap_or(PointStatus::NotConverged);
            let mut info = SolutionInfo::new(cond.mode, status, effort.last_step.get());
            info.total_iterations = effort.used();
            let mut res = AeroPointResult::without_solution(alpha_deg, cond, cl_inviscid, info);
            (res.reynolds_eff, res.mach_eff) = (re, mach);
            return Ok((res, None));
        }
        // Fall back to the displacement-body result (with its own status, unless the point
        // was stopped)
        if std::env::var("RUSTFOIL_NEWTON_FALLBACK").is_ok() {
            eprintln!("newton: alpha {alpha_deg} not converged, displacement-body result");
        }
        let mut res = match hybrid.into_inner() {
            Some(s) => s,
            None => coupled.solve_viscous_effort(alpha_deg, &start_cond, effort)?,
        };
        res.info.mode_requested = cond.mode;
        if res.cl.is_finite() {
            res.info.stage = Some(CascadeStage::DisplacementBody);
        } else {
            res.info.mode_used = cond.mode;
            res.info.last_step = effort.last_step.get();
        }
        if let Some(reason) = effort.stopped() {
            res.info.status = reason;
            res.converged = false;
        }
        res.info.total_iterations = effort.used();
        return Ok((res, None));
    };
    let info = SolutionInfo {
        stage: Some(stage),
        attempt: Some(sol.attempt),
        total_iterations: effort.used(),
        ..SolutionInfo::new(cond.mode, status, sol.last_step)
    };
    let state = sol.state.clone();
    Ok((
        result(coupled, alpha_deg, cond, re, mach, &sol, cl_inviscid, info),
        Some(state),
    ))
}

/// Reynolds-number continuation (only below `RE_CONT_MIN`; above, it did not help and costs
/// time): the anchor is computed at `RE_CONT_FACTOR` times the target (at least
/// `RE_CONT_MIN`), then the Reynolds number is lowered in steps of
/// `RE_CONT_STEP` (geometric); a failing step is halved (in the logarithm) down to
/// `RE_CONT_STEP_MIN`.
pub(super) const RE_CONT_FACTOR: f64 = 4.0;
pub(super) const RE_CONT_MIN: f64 = 1e6;
const RE_CONT_STEP: f64 = 0.7;
const RE_CONT_STEP_MIN: f64 = 0.95;

/// Reynolds-number continuation from the converged `state` at `re` down to `re_target`
/// (`run_re`: solution at a Reynolds number from a neighbouring state, `state_of`: its state;
/// shared by single- and multi-element solutions).
pub(super) fn re_continuation<S, R>(
    run_re: &impl Fn(f64, &S) -> Option<R>,
    state_of: impl Fn(R) -> S,
    mut state: S,
    mut re: f64,
    re_target: f64,
) -> Option<R> {
    let mut step = RE_CONT_STEP;
    loop {
        let next = (re * step).max(re_target);
        match run_re(next, &state) {
            Some(sol) if next <= re_target => return Some(sol),
            Some(sol) => {
                state = state_of(sol);
                re = next;
                step = (step * step).max(RE_CONT_STEP);
            }
            None => {
                step = step.sqrt();
                if step > RE_CONT_STEP_MIN {
                    return None;
                }
            }
        }
    }
}

/// Parameters at homotopy parameter `t` in [0, 1] (see `H_TR_HOMOTOPY_START`) for the
/// Reynolds number `re`, with the factor `ctau_scale` on the transition shear stress (see
/// `CTAU_TR_WEAK`); `t = 1` and `ctau_scale = 1` give the actual parameters.
pub(super) fn homotopy_params(
    re: f64,
    cond: &OperatingConditions,
    t: f64,
    ctau_scale: f64,
) -> Params {
    let target = Params {
        g_b: cond.turbulent_closure.g_b(),
        ..Params::new(re, cond.n_crit)
    };
    let h0 = H_TR_HOMOTOPY_START.min(target.h_tr_max);
    Params {
        h_tr_max: h0 + t * (target.h_tr_max - h0),
        af_sep: t * target.af_sep,
        ctau_tr_factor: 1.0 + t * (ctau_scale * target.ctau_tr_factor - 1.0),
        ..target
    }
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
