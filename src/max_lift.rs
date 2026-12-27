// SPDX-License-Identifier: MIT OR Apache-2.0

//! Search for the maximum (or minimum) lift: march in incidence until the lift falls, refine
//! around the best point, stop.

use crate::boundary_layer::{AeroPointResult, OperatingConditions, SolverMode};
use crate::error::{FoilError, Result};
use crate::newton::{NewtonState, coupling_solver, point};
use crate::panel::PanelSolver;
use crate::polar::PolarRow;
use crate::status::{Effort, PointStatus};
use serde::{Deserialize, Serialize};
use std::sync::atomic::AtomicBool;

/// Fall of the lift below the best value that ends the march at once; a smaller one must be
/// confirmed by the next point. Above the scatter of the iteration (last step 2e-6) and of
/// jumps of the transition point near the maximum (some 0.001).
const CL_DROP: f64 = 0.01;

/// Successive points without an accepted solution after which the march ends.
const MAX_FAILED: usize = 2;

/// Range and steps of the search, all in degrees.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MaxLiftSearch {
    /// First incidence of the march; it should lie in attached flow.
    pub alpha_start: f64,
    /// Last incidence of the march. Below `alpha_start` the march goes downwards and the
    /// search is for the minimum lift.
    pub alpha_limit: f64,
    /// Step of the march.
    pub step: f64,
    /// Step at which the refinement around the best point ends (halved from `step`).
    pub fine_step: f64,
    /// Use the results of the displacement-body coupling where Newton fails. Default `false`:
    /// they count as points without a solution, as the jump between the two modes (0.1 in
    /// lift for NLF(1)-0215F at Re 8e6) can look like a maximum. Newton solutions with a
    /// modified discretization or closure are always used, unless
    /// `OperatingConditions::forbid_fallback` is set; `info` of the best point tells.
    pub accept_displacement_body: bool,
}

impl Default for MaxLiftSearch {
    /// Maximum lift between 5 and 25 deg, steps of 1 deg refined to 0.25 deg. (Steps of 2
    /// or 4 deg need more iterations on most sections: the long steps often fail and are
    /// halved.)
    fn default() -> Self {
        Self {
            alpha_start: 5.0,
            alpha_limit: 25.0,
            step: 1.0,
            fine_step: 0.25,
            accept_displacement_body: false,
        }
    }
}

impl MaxLiftSearch {
    /// Minimum lift between 0 and -20 deg, steps as for the maximum.
    pub fn minimum() -> Self {
        Self {
            alpha_start: 0.0,
            alpha_limit: -20.0,
            ..Self::default()
        }
    }
}

/// What ended a search for the maximum lift.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MaxLiftStatus {
    /// The lift falls on both sides of the best point. A fall behind it that is seen only at
    /// points with a modified discretization or closure does not count, unless the best point
    /// is such a point itself.
    Found,
    /// The lift was still rising at the last incidence with an accepted solution; behind it
    /// the solver found none (or only modified ones, `PointStatus::is_modified`). The best point is a
    /// lower bound of what the method would give, not a maximum.
    NoSolutionBeyond,
    /// The lift was still rising at the end of the range.
    RangeEnd,
    /// The first point is the best one: the search has to start at a smaller incidence.
    RangeStart,
    /// Stopped by the caller; the best point so far.
    Cancelled,
}

/// Result of a search for the maximum or minimum lift.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MaxLift {
    pub status: MaxLiftStatus,
    /// Best point (`None` if no point had an accepted solution).
    pub best: Option<AeroPointResult>,
    /// All points computed, by incidence.
    pub rows: Vec<PolarRow>,
    /// Iterations of all points together.
    pub total_iterations: usize,
}

/// Accepted point with the Newton state to continue from.
struct Point {
    result: AeroPointResult,
    state: Option<NewtonState>,
}

/// Find the maximum lift of the airfoil of `solver` (minimum if
/// `search.alpha_limit < search.alpha_start`). The march continues from point to point like
/// `Polar::sweep_alpha`; it ends as soon as the lift has fallen, so that the expensive points
/// far behind the maximum are not computed. The steps around the best point are then halved
/// down to `search.fine_step`.
pub fn find_max_lift(
    solver: &PanelSolver,
    cond: &OperatingConditions,
    search: &MaxLiftSearch,
) -> Result<MaxLift> {
    find(solver, cond, search, None)
}

/// `find_max_lift` that stops soon after `cancel` is set by another thread.
pub fn find_max_lift_cancellable(
    solver: &PanelSolver,
    cond: &OperatingConditions,
    search: &MaxLiftSearch,
    cancel: &AtomicBool,
) -> Result<MaxLift> {
    find(solver, cond, search, Some(cancel))
}

fn find(
    solver: &PanelSolver,
    cond: &OperatingConditions,
    search: &MaxLiftSearch,
    cancel: Option<&AtomicBool>,
) -> Result<MaxLift> {
    let positive = |v: f64| v.is_finite() && v > 0.0;
    if !positive(search.step)
        || !positive(search.fine_step)
        || !search.alpha_start.is_finite()
        || !search.alpha_limit.is_finite()
    {
        return Err(FoilError::InvalidCondition(
            "the search for the maximum lift needs finite incidences and positive steps".into(),
        ));
    }
    cond.check()?;
    let sign = if search.alpha_limit < search.alpha_start {
        -1.0
    } else {
        1.0
    };
    let newton = cond.mode == SolverMode::NewtonCoupled;
    let coupled = newton.then(|| coupling_solver(solver)).transpose()?;
    let mut rows: Vec<PolarRow> = Vec::new();
    // Accepted solution at `alpha`, continued from `prev`; every point is kept in `rows`
    let mut compute = |alpha: f64, prev: Option<&NewtonState>| -> Option<Point> {
        let effort = Effort::new(cond, cancel);
        let r = match &coupled {
            Some(c) => point(c, alpha, cond, prev, &effort),
            None => solver
                .solve_viscous_effort(alpha, cond, &effort)
                .map(|r| (r, None)),
        };
        let Ok((result, state)) = r else {
            rows.push(PolarRow::failed(alpha, cond));
            return None;
        };
        rows.push(PolarRow::from(&result));
        accepted(&PolarRow::from(&result), search).then_some(Point { result, state })
    };
    let cancelled = || cancel.is_some_and(|c| c.load(std::sync::atomic::Ordering::Relaxed));

    // March
    let n = ((search.alpha_limit - search.alpha_start).abs() / search.step + 1e-9) as usize;
    let mut best: Option<Point> = None;
    let mut last: Option<NewtonState> = None;
    let (mut failed, mut lower) = (0, 0);
    for k in 0..=n {
        if cancelled() {
            break;
        }
        let alpha = search.alpha_start + sign * k as f64 * search.step;
        let Some(p) = compute(alpha, last.as_ref()) else {
            failed += 1;
            if failed >= MAX_FAILED && best.is_some() {
                break;
            }
            continue;
        };
        failed = 0;
        let gain = best
            .as_ref()
            .map_or(f64::INFINITY, |b| sign * (p.result.cl - b.result.cl));
        if gain > 0.0 {
            last = p.state.clone();
            best = Some(p);
            lower = 0;
            continue;
        }
        // Modified equations can lose lift where the actual ones do not (by 0.06 for
        // NLF(1)-0215F at Re 4.5e6, -14 deg, 320 panels): such a fall needs confirmation,
        // and the next point starts from the state before it
        let jump = modified(p.result.info.status)
            && !best
                .as_ref()
                .is_some_and(|b| modified(b.result.info.status));
        lower += 1;
        if (gain < -CL_DROP && !jump) || lower > 1 {
            break;
        }
        if !jump {
            last = p.state;
        }
    }

    // Refinement on both sides of the best point, within the range
    let (lo, hi) = (
        search.alpha_start.min(search.alpha_limit),
        search.alpha_start.max(search.alpha_limit),
    );
    let mut h = search.step;
    while h > search.fine_step * (1.0 + 1e-9) && !cancelled() {
        h *= 0.5;
        let Some(b) = &best else { break };
        let (alpha, cl) = (b.result.alpha_deg, b.result.cl);
        let better = [sign, -sign]
            .into_iter()
            .map(|s| alpha + s * h)
            .filter(|a| (lo - 1e-9..=hi + 1e-9).contains(a))
            .filter_map(|a| compute(a, b.state.as_ref()))
            .filter(|p| sign * (p.result.cl - cl) > 0.0)
            .max_by(|p, q| (sign * p.result.cl).total_cmp(&(sign * q.result.cl)));
        if better.is_some() {
            best = better;
        }
    }

    rows.sort_by(|a, b| a.alpha.total_cmp(&b.alpha));
    let status = if cancelled() {
        MaxLiftStatus::Cancelled
    } else {
        best.as_ref().map_or(MaxLiftStatus::NoSolutionBeyond, |b| {
            end_status(&rows, &b.result, sign, search)
        })
    };
    Ok(MaxLift {
        status,
        best: best.map(|p| p.result),
        total_iterations: rows.iter().map(|r| r.info.total_iterations).sum(),
        rows,
    })
}

/// Whether the search may use a point (see `MaxLiftSearch::accept_displacement_body`).
fn accepted(r: &PolarRow, search: &MaxLiftSearch) -> bool {
    r.converged
        && r.cl.is_finite()
        && (search.accept_displacement_body || r.info.mode_used == r.info.mode_requested)
}

fn modified(status: PointStatus) -> bool {
    status.is_modified()
}

/// Status of the point `best` from the accepted points on both sides of it.
fn end_status(
    rows: &[PolarRow],
    best: &AeroPointResult,
    sign: f64,
    search: &MaxLiftSearch,
) -> MaxLiftStatus {
    let alpha = best.alpha_deg;
    let beyond = |s: f64| {
        rows.iter()
            .filter(|r| accepted(r, search))
            .filter(|r| s < 0.0 || modified(best.info.status) || !modified(r.info.status))
            .any(|r| s * sign * (r.alpha - alpha) > 1e-9)
    };
    if !beyond(1.0) {
        let tried = rows.iter().any(|r| sign * (r.alpha - alpha) > 1e-9);
        if tried {
            MaxLiftStatus::NoSolutionBeyond
        } else {
            MaxLiftStatus::RangeEnd
        }
    } else if !beyond(-1.0) {
        MaxLiftStatus::RangeStart
    } else {
        MaxLiftStatus::Found
    }
}
