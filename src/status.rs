// SPDX-License-Identifier: MIT OR Apache-2.0

//! How a viscous result was obtained: mode asked for and mode that produced the values,
//! stage of the fallback cascade, status and last step of the iteration.

use crate::boundary_layer::{OperatingConditions, SolverMode};
use serde::{Deserialize, Deserializer, Serialize};
use std::cell::Cell;
use std::fmt;
use std::sync::atomic::{AtomicBool, Ordering};

/// Status of a viscous operating point. It describes the values that are returned; which
/// mode they come from says `SolutionInfo::mode_used`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum PointStatus {
    /// The iteration met its tolerance with the equations asked for.
    Converged,
    /// Displacement-body coupling only: the iteration does not settle but cycles within
    /// narrow limits (lift within 0.02); the values are the median of the last iterations.
    LimitCycle,
    /// Newton converged, but on modified equations: the last stage of the cascade halves
    /// the shear stress at transition.
    ModifiedClosure,
    /// Newton converged on the closure asked for, but the energy equation was discretized with
    /// an upwind instead of a centred weighting (`CascadeStage::UpwindEnergy`): the same
    /// differential equations with a larger discretization error behind short bubbles.
    ModifiedDiscretization,
    /// No converged solution. The values are the last iterate of the displacement-body
    /// coupling, or NaN if there is none (fallbacks forbidden, multi-element airfoils).
    NotConverged,
    /// Stopped by `OperatingConditions::max_total_iterations`. Values as for
    /// `NotConverged`; a displacement-body result completed before the stop is returned.
    EffortLimit,
    /// Stopped by the caller's cancellation flag; values as for `EffortLimit`.
    Cancelled,
    /// The point ended with an error (rows of sweeps only; values NaN).
    Failed,
    /// Not recorded (results written by a version without this field).
    #[default]
    Unknown,
}

impl PointStatus {
    /// The value of the older `converged` flag, which also accepts limit cycles, the
    /// modified closure and the modified discretization.
    pub fn is_converged(self) -> bool {
        matches!(
            self,
            Self::Converged
                | Self::LimitCycle
                | Self::ModifiedClosure
                | Self::ModifiedDiscretization
        )
    }

    /// Newton solution of equations other than those asked for.
    pub fn is_modified(self) -> bool {
        matches!(self, Self::ModifiedClosure | Self::ModifiedDiscretization)
    }
}

impl fmt::Display for PointStatus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.pad(match self {
            Self::Converged => "converged",
            Self::LimitCycle => "limit-cycle",
            Self::ModifiedClosure => "modified-closure",
            Self::ModifiedDiscretization => "modified-discretization",
            Self::NotConverged => "not-converged",
            Self::EffortLimit => "effort-limit",
            Self::Cancelled => "cancelled",
            Self::Failed => "failed",
            Self::Unknown => "unknown",
        })
    }
}

/// Stage of the fallback cascade of the Newton coupling that produced a result, in the
/// order in which the stages are tried.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CascadeStage {
    /// Continuation in incidence from the neighbouring point of a sweep.
    Neighbour,
    /// Started at the point itself: from the displacement-body boundary layers (single
    /// element) or from a local march, if need be improved by quasi-simultaneous sweeps
    /// (multi-element airfoils).
    Start,
    /// Continuation in incidence from a solution at zero incidence.
    ZeroIncidence,
    /// Continuation from a larger Reynolds number (below Re 1e6 only).
    ReynoldsNumber,
    /// Upwind weighting of the energy equation (`PointStatus::ModifiedDiscretization`; single
    /// elements only).
    UpwindEnergy,
    /// Weaker shear stress at transition (`PointStatus::ModifiedClosure`).
    WeakTransitionShear,
    /// Newton did not converge: result of the displacement-body coupling.
    DisplacementBody,
}

impl fmt::Display for CascadeStage {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.pad(match self {
            Self::Neighbour => "neighbour",
            Self::Start => "start",
            Self::ZeroIncidence => "zero-incidence",
            Self::ReynoldsNumber => "reynolds",
            Self::UpwindEnergy => "upwind-energy",
            Self::WeakTransitionShear => "weak-transition-shear",
            Self::DisplacementBody => "displacement-body",
        })
    }
}

/// How the last Newton solution of a stage was reached.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum NewtonAttempt {
    /// Transition free from the first iteration.
    Free,
    /// Transition held at the starting nodes at first, then released.
    HeldTransition,
    /// Homotopy in the transition parameters (ends at the actual values).
    Homotopy,
    /// Implicit steps in pseudo-time, the last ones Newton's method on the full equations
    /// (multi-element airfoils).
    PseudoTime,
}

impl fmt::Display for NewtonAttempt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.pad(match self {
            Self::Free => "free",
            Self::HeldTransition => "held-transition",
            Self::Homotopy => "homotopy",
            Self::PseudoTime => "pseudo-time",
        })
    }
}

/// How a viscous operating point was obtained.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SolutionInfo {
    /// Mode asked for (multi-element airfoils: always `NewtonCoupled`, the only one).
    pub mode_requested: SolverMode,
    /// Mode that produced the values (`HybridCoupled` after a fallback).
    pub mode_used: SolverMode,
    pub status: PointStatus,
    /// Stage of the cascade (`NewtonCoupled` asked for and a result found; else `None`).
    pub stage: Option<CascadeStage>,
    /// Attempt within the stage (results of the Newton coupling only).
    pub attempt: Option<NewtonAttempt>,
    /// Size of the last step of the iteration that produced the values, or of the last
    /// attempt if there are none; NaN without an iteration. Newton: largest relative change
    /// of momentum and displacement thickness (limit 2e-6). Displacement body: largest
    /// change of the displacement thickness in chords (limit 5e-5).
    #[serde(deserialize_with = "nan_if_null")]
    pub last_step: f64,
    /// Newton and displacement-body iterations of all attempts at this point together (the
    /// `iterations` of the results count the last attempt only). For a target lift, those of
    /// the whole search.
    pub total_iterations: usize,
}

impl Default for SolutionInfo {
    fn default() -> Self {
        Self::new(SolverMode::default(), PointStatus::Unknown, f64::NAN)
    }
}

impl SolutionInfo {
    /// Result produced by the mode asked for, outside the Newton cascade.
    pub(crate) fn new(mode: SolverMode, status: PointStatus, last_step: f64) -> Self {
        Self {
            mode_requested: mode,
            mode_used: mode,
            status,
            stage: None,
            attempt: None,
            last_step,
            total_iterations: 0,
        }
    }

    /// Whether another mode than the one asked for, or modified equations, produced the
    /// values. It does not say whether the point converged (a point without a solution is
    /// no fallback): that is `status`, or the `converged` flag of the results.
    pub fn is_fallback(&self) -> bool {
        self.mode_used != self.mode_requested || self.status.is_modified()
    }
}

/// Short name of a solver mode, as in the options of the command line.
pub(crate) fn mode_name(mode: SolverMode) -> &'static str {
    match mode {
        SolverMode::HybridCoupled => "hybrid",
        SolverMode::EpplerDirect => "eppler",
        SolverMode::NewtonCoupled => "newton",
        SolverMode::Inviscid => "inviscid",
    }
}

impl fmt::Display for SolutionInfo {
    /// `mode stage/attempt: status`, for example `newton start/free: converged`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", mode_name(self.mode_used))?;
        if let Some(stage) = self.stage {
            write!(f, " {stage}")?;
        }
        if let Some(attempt) = self.attempt {
            write!(f, "/{attempt}")?;
        }
        write!(f, ": {}", self.status)
    }
}

/// JSON has no NaN; it is written as `null` and read back as NaN.
pub(crate) fn nan_if_null<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
    Ok(Option::<f64>::deserialize(d)?.unwrap_or(f64::NAN))
}

/// Effort of one operating point: counts the iterations of all attempts and stops them at
/// the limit or when the caller's flag is set.
pub(crate) struct Effort<'a> {
    cancel: Option<&'a AtomicBool>,
    limit: Option<usize>,
    /// Newton iterations per attempt, if limited by the caller.
    pub max_newton: Option<usize>,
    used: Cell<usize>,
    stop: Cell<Option<PointStatus>>,
    /// Last step of the latest Newton attempt (see `SolutionInfo::last_step`).
    pub last_step: Cell<f64>,
}

impl<'a> Effort<'a> {
    pub fn new(cond: &OperatingConditions, cancel: Option<&'a AtomicBool>) -> Self {
        Self {
            cancel,
            limit: cond.max_total_iterations,
            max_newton: cond.max_newton_iterations,
            used: Cell::new(0),
            stop: Cell::new(None),
            last_step: Cell::new(f64::NAN),
        }
    }

    /// Request one more iteration; false if it must not be started.
    pub fn step(&self) -> bool {
        if self.stopped().is_some() {
            return false;
        }
        if self.limit.is_some_and(|l| self.used.get() >= l) {
            self.stop.set(Some(PointStatus::EffortLimit));
            return false;
        }
        self.used.set(self.used.get() + 1);
        true
    }

    /// Reason for the stop (`EffortLimit` or `Cancelled`), if the point was stopped.
    pub fn stopped(&self) -> Option<PointStatus> {
        if self.stop.get().is_none() && self.cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
            self.stop.set(Some(PointStatus::Cancelled));
        }
        self.stop.get()
    }

    pub fn used(&self) -> usize {
        self.used.get()
    }
}
