// SPDX-License-Identifier: MIT OR Apache-2.0

//! Hybrid Eppler / XFOIL integral boundary layer and viscous-inviscid interaction (VII) solver.
//!
//! Combines:
//! 1. **Eppler-style fast march**: Thwaites laminar boundary layer, envelope `e^N`
//!    transition (Drela-Giles amplification rate) with a laminar-separation-bubble model, and
//!    a turbulent boundary layer with the dissipation closure and shear-stress lag equation of
//!    Drela & Giles (`crate::turbulent`); drag from Squire-Young at the trailing edge.
//! 2. **Semi-inverse viscous-inviscid interaction** by the equivalent displacement body: the
//!    smoothed displacement thickness delta* is added to the contour and the panel solution
//!    is repeated (under-relaxed fixed-point iteration). Upstream of separation the boundary
//!    layer is marched in direct mode (u_e prescribed); from separation (local switch at
//!    H = H_SEP, or INVERSE_MARGIN ahead of trailing-edge separation) to the trailing edge it
//!    is marched in inverse mode (delta* prescribed, u_e computed) and delta*
//!    is updated with Carter's rule `delta*_new = delta* (1 + (u_e,BL / u_e,inv - 1))`. The
//!    wake is represented by the trailing-edge base source of the panel method plus sink panels
//!    for the closure of the wake displacement thickness. Laminar separation bubbles, flap
//!    hinge corners and trailing-edge separation up to stall thus come out of the coupled
//!    solution (lift `Cl`, pitching moment `Cm`, hinge moment `Ch`).
//!
//! The one-way `EpplerDirect` mode keeps the empirical Kirchhoff separation model.

use crate::airfoil::{Airfoil, Point2D};
use crate::compressibility::{MACH_MAX, MachCheck, check_mach};
use crate::error::{FoilError, Result};
use crate::panel::{InviscidSolution, PanelSolver};
use crate::status::{Effort, PointStatus, SolutionInfo, nan_if_null};
use crate::turbulent::{self, TurbState};
use serde::{Deserialize, Serialize};
use std::sync::atomic::AtomicBool;

/// Upper bound for the displacement thickness of the direct march added to the contour.
const DSTAR_CAP: f64 = 0.08;

/// Largest change of the separation point x/c per coupling iteration.
const XSEP_STEP: f64 = 0.03;

/// Turbulent shape factor above which the direct march is no longer used (the inverse region
/// starts there, as XFOIL's turbulent `Hk_max = 2.5`); also defines the reported x_sep.
const H_SEP: f64 = 2.5;

/// Aft of this x/c the edge velocity may not drop faster than the linear extrapolation of
/// its gradient (removes the inviscid trailing-edge stagnation dip).
const TE_UE_XREF: f64 = 0.98;

/// Convergence limit of the displacement-surface residual max|delta*_new - delta*| (chord units).
const DSTAR_TOL: f64 = 5e-5;

/// Largest Cl deviation from the mean over the final iterations for which a residual limit
/// cycle of the coupling is still reported as converged.
const CYCLE_TOL_CL: f64 = 0.02;

/// Gain of Carter's displacement-thickness update in the inverse region.
const CARTER_GAIN: f64 = 1.0;

/// With trailing-edge separation the inverse region starts this far (x/c) upstream of the
/// (relaxed) separation point, so that the switch from direct to inverse mode lies in
/// attached flow. Separated regions that reattach (flap hinge) use the local switch only.
const INVERSE_MARGIN: f64 = 0.05;

/// Arc length (chord units) over which the inverse march pulls its own delta* onto the
/// prescribed one.
const INVERSE_OFFSET_LENGTH: f64 = 0.03;

/// Upper bound for delta* in the inverse (separated) region (chord units).
const DSTAR_CAP_SEPARATED: f64 = 0.25;

/// Region of a surface where the boundary layer is solved in inverse mode.
#[derive(Clone, Copy)]
struct InverseRegion<'a> {
    /// Chordwise start x/c of the inverse region.
    x_start: f64,
    /// Prescribed displacement thickness at every contour node.
    dstar: &'a [f64],
}

/// Relaxation length of the wake displacement thickness (chord units), see
/// `wake_closure_sources`.
const WAKE_LENGTH: f64 = 1.0;

/// Largest under-relaxation factor of the displacement-surface iteration.
const OMEGA_MAX: f64 = 0.5;

/// Force coefficients `(Cl, Cd, Cdf, Cdp, Cm, Ch)`.
type Forces = (f64, f64, f64, f64, f64, Option<f64>);

/// Viscous solver mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum SolverMode {
    /// Hybrid coupled mode: Eppler-style direct boundary-layer march + displacement-body
    /// viscous-inviscid coupling (much faster, less accurate).
    HybridCoupled,
    /// Pure Eppler-style sequential one-way boundary layer integration (fastest).
    EpplerDirect,
    /// Simultaneous (Newton) coupling of boundary layer, wake and potential flow, as in
    /// XFOIL (recommended). Points that do not converge return the `HybridCoupled` result
    /// (see `SolutionInfo` and `OperatingConditions::forbid_fallback`).
    #[default]
    NewtonCoupled,
    /// Pure inviscid potential flow with zero skin friction.
    Inviscid,
}

/// Polar operating regime (XFOIL Type 1, Type 2, Type 3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum PolarType {
    /// Type 1: Constant Reynolds number `Re` and Mach number `M`.
    #[default]
    Type1,
    /// Type 2: Fixed `Re * sqrt(|Cl|)` and `M * sqrt(|Cl|)` (steady gliding / parabolic aircraft).
    Type2,
    /// Type 3: Fixed `Re * |Cl|` (constant chord & lift load).
    Type3,
}

/// Constants of the turbulent closure.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum TurbulentClosure {
    /// Aligned to wind-tunnel measurements of the lift through the stall (Re 0.7e6 to 12e6):
    /// constant B of the G-beta locus rises with the strength of the wake component of the
    /// velocity profile, i.e. with the Reynolds number based on momentum thickness. One
    /// fitted constant; tables in `docs/validation.md`. **Single sections only**: in
    /// multi-element computations the published constants are used instead, because with
    /// this closure the only usable measurement (NLR 7301) stalls 4 deg too early.
    #[default]
    Measured,
    /// The published constants (Drela & Giles 1987), for comparison with XFOIL output;
    /// maximum lift some 15 % too high.
    #[serde(alias = "Standard")]
    Published,
    /// Empirical variant for the maximum lift of single sections at Reynolds numbers of
    /// several million: constant B of the G-beta locus 1.3 times the published value, fitted
    /// to the measured maximum lift of NACA 0012 (TM 4074) and NACA 4412 (Report 824) at
    /// Re 6e6. It has no derivation and moves away from XFOIL. **Not for low Reynolds
    /// numbers** (at Re 1e5 to 4.6e5 the drag of E387 gets much worse) and not for
    /// multi-element airfoils (stall of NLR 7301 too early); tables in `docs/validation.md`.
    MaxLiftHighRe,
}

/// Factor on the constant B in `TurbulentClosure::MaxLiftHighRe`. Of 1.2, 1.3 and 1.4 the
/// one with the smallest mean deviation of the two fit sections
/// (`examples/closure_reference.rs`).
const G_B_MAX_LIFT: f64 = 1.3;

impl TurbulentClosure {
    /// Constant B of the G-beta locus.
    pub(crate) fn g_b(self) -> turbulent::LocusB {
        let k = crate::study::current();
        let (b, gain) = match self {
            Self::Measured => (k.g_b, k.g_b_gain),
            Self::Published => (k.g_b, 0.0),
            Self::MaxLiftHighRe => (G_B_MAX_LIFT * k.g_b, 0.0),
        };
        turbulent::LocusB { b, gain }
    }
}

/// Viscous operating conditions and solver settings.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct OperatingConditions {
    /// Reference Reynolds number `Re` (for Type 1: `Re`; for Type 2: `Re * sqrt(Cl)`; for Type 3: `Re * Cl`).
    pub reynolds: f64,
    /// Freestream Mach number `M` (0 to 0.85, see `check_mach`). It corrects the surface
    /// pressures only; boundary layer, transition and drag are incompressible.
    pub mach: f64,
    /// Critical amplification factor `N_crit` for `e^N` transition (default `9.0` for wind tunnel / clean air).
    pub n_crit: f64,
    /// Forced transition location `(x/c)_tr` on the upper surface (default `1.0` = free transition).
    pub xtr_upper: f64,
    /// Forced transition location `(x/c)_tr` on the lower surface (default `1.0` = free transition).
    pub xtr_lower: f64,
    /// Polar type (Type 1, 2, or 3).
    pub polar_type: PolarType,
    /// Solver coupling mode.
    pub mode: SolverMode,
    /// Maximum iterations of the displacement-body coupling (default `60`). Acts on
    /// `HybridCoupled` and, in the Newton mode, on its starting solution, its fallback and
    /// the effective Reynolds number of type 2 and 3 polars; not on the Newton iteration
    /// (`max_newton_iterations`).
    pub max_iterations: usize,
    /// Convergence tolerance of the displacement-body coupling on `Cl` and `Cd` (default
    /// `1e-4`); the Newton iteration has its own fixed limit.
    pub tolerance: f64,
    /// Largest number of Newton iterations per attempt of the cascade; `None` (default): 60
    /// for a single element, 120 for multi-element airfoils, and 30 more for attempts that
    /// hold the transition at first.
    #[serde(default)]
    pub max_newton_iterations: Option<usize>,
    /// Largest number of iterations (Newton and displacement-body) of all attempts at one
    /// operating point together, for a target lift of the whole search; `None` (default):
    /// no limit. A point that reaches it has the status `PointStatus::EffortLimit`. The
    /// starting sweeps of multi-element airfoils are not counted (at most 30 per attempt).
    #[serde(default)]
    pub max_total_iterations: Option<usize>,
    /// Newton mode: accept only solutions of the equations asked for. Neither the
    /// displacement-body result nor a modified discretization or closure is returned then; a
    /// point that does not converge has the status `PointStatus::NotConverged` and NaN
    /// coefficients.
    /// The stages of the cascade that end at the actual equations remain.
    #[serde(default)]
    pub forbid_fallback: bool,
    /// Constants of the turbulent closure, in all modes (default: the published ones).
    #[serde(default)]
    pub turbulent_closure: TurbulentClosure,
}

impl Default for OperatingConditions {
    fn default() -> Self {
        Self {
            reynolds: 1_000_000.0,
            mach: 0.0,
            n_crit: 9.0,
            xtr_upper: 1.0,
            xtr_lower: 1.0,
            polar_type: PolarType::Type1,
            mode: SolverMode::NewtonCoupled,
            max_iterations: 60,
            tolerance: 1e-4,
            max_newton_iterations: None,
            max_total_iterations: None,
            forbid_fallback: false,
            turbulent_closure: TurbulentClosure::default(),
        }
    }
}

impl OperatingConditions {
    /// These conditions for a multi-element computation: `TurbulentClosure::Measured` is
    /// aligned to single sections only and gives way to the published constants.
    pub(crate) fn for_multi_element(&self) -> Self {
        let turbulent_closure = match self.turbulent_closure {
            TurbulentClosure::Measured => TurbulentClosure::Published,
            other => other,
        };
        Self {
            turbulent_closure,
            ..*self
        }
    }

    /// Error if the conditions lie outside the range of the method.
    pub(crate) fn check(&self) -> Result<()> {
        if self.mode == SolverMode::Inviscid {
            return check_mach(self.mach);
        }
        self.check_viscous()
    }

    /// `check` for a viscous solution whatever `mode` says (multi-element airfoils).
    pub(crate) fn check_viscous(&self) -> Result<()> {
        // NaN is refused as well
        if self.reynolds.is_nan() || self.reynolds <= 100.0 {
            return Err(FoilError::InvalidCondition(format!(
                "Reynolds number must be > 100 (got {})",
                self.reynolds
            )));
        }
        check_mach(self.mach)
    }
}

/// Local boundary layer state at a single surface station.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct BlStation {
    /// Chordwise coordinate `x/c`.
    pub x: f64,
    /// Vertical coordinate `y/c`.
    pub y: f64,
    /// Arc distance `s` from the front stagnation point.
    pub s_stag: f64,
    /// Edge velocity `u_e / V_inf` (>= 0 along the boundary layer march).
    pub ue: f64,
    /// Displacement thickness `delta* / c`.
    pub delta_star: f64,
    /// Momentum thickness `theta / c`.
    pub theta: f64,
    /// Kinematic shape factor `H = delta* / theta`.
    pub h: f64,
    /// Local skin friction coefficient `Cf = tau_w / (0.5 * rho * V_inf^2)`.
    pub cf: f64,
    /// Tollmien-Schlichting amplification factor `n` (`ln(A/A_0)`).
    pub n_amp: f64,
    /// Shear stress coefficient `C_tau` of turbulent stations (Newton coupling; `0`
    /// otherwise).
    #[serde(default)]
    pub ctau: f64,
    /// True if flow at this station is turbulent.
    pub turbulent: bool,
    /// True if boundary layer is separated at this station.
    pub separated: bool,
}

/// Complete boundary layer solution along one surface (upper or lower) from stagnation to TE.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SurfaceBoundaryLayer {
    pub stations: Vec<BlStation>,
    /// Transition chordwise location `x_tr / c`.
    pub x_tr: f64,
    /// Separation chordwise location `x_sep / c` (`1.0` if attached all the way to TE).
    pub x_sep: f64,
    /// Squire-Young profile drag contribution from this surface's trailing edge.
    pub cd_surface: f64,
    /// Integrated skin friction drag contribution from this surface.
    pub cdf_surface: f64,
    /// Displacement thickness the coupling iteration should move towards, per station:
    /// the boundary-layer delta* in direct mode, the Carter update of the prescribed
    /// delta* in inverse mode.
    #[serde(skip)]
    pub dstar_target: Vec<f64>,
}

/// Complete converged aerodynamic result for one operating point.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AeroPointResult {
    pub alpha_deg: f64,
    pub reynolds_eff: f64,
    pub mach_eff: f64,
    /// Viscous lift coefficient `Cl`.
    #[serde(deserialize_with = "nan_if_null")]
    pub cl: f64,
    /// Inviscid lift coefficient `Cl_inv`.
    pub cl_inviscid: f64,
    /// Total profile drag coefficient `Cd` (Squire-Young wake momentum defect + separation pressure drag).
    #[serde(deserialize_with = "nan_if_null")]
    pub cd: f64,
    /// Skin-friction drag coefficient `Cdf`.
    #[serde(deserialize_with = "nan_if_null")]
    pub cdf: f64,
    /// Pressure (form) drag coefficient `Cdp = Cd - Cdf`.
    #[serde(deserialize_with = "nan_if_null")]
    pub cdp: f64,
    /// Quarter-chord pitching moment coefficient `Cm_c/4`.
    #[serde(deserialize_with = "nan_if_null")]
    pub cm: f64,
    /// Flap hinge moment coefficient `Ch` (if a flap is active).
    pub ch: Option<f64>,
    /// Upper surface transition `x/c`.
    #[serde(deserialize_with = "nan_if_null")]
    pub xtr_top: f64,
    /// Lower surface transition `x/c`.
    #[serde(deserialize_with = "nan_if_null")]
    pub xtr_bot: f64,
    /// Upper surface separation `x/c`.
    #[serde(deserialize_with = "nan_if_null")]
    pub xsep_top: f64,
    /// Lower surface separation `x/c`.
    #[serde(deserialize_with = "nan_if_null")]
    pub xsep_bot: f64,
    /// Glide ratio `Cl / Cd`.
    #[serde(deserialize_with = "nan_if_null")]
    pub l_over_d: f64,
    /// Number of VII iterations used.
    pub iterations: usize,
    /// Whether the coupling converged: `info.status.is_converged()`, which includes limit
    /// cycles and modified discretizations and closures.
    pub converged: bool,
    /// Mode and stage of the cascade that produced the values, status, last step, effort.
    #[serde(default)]
    pub info: SolutionInfo,
    /// Target lift coefficient of `solve_viscous_cl` and whether it was reached (within
    /// `TARGET_CL_TOL`); `None` for a given incidence.
    #[serde(default)]
    pub target_cl: Option<f64>,
    #[serde(default)]
    pub target_reached: Option<bool>,
    /// Lowest pressure, critical pressure and largest local Mach number.
    #[serde(default)]
    pub mach_check: MachCheck,
    /// Upper and lower boundary layer distributions (optional in lightweight sweeps).
    pub upper_bl: SurfaceBoundaryLayer,
    pub lower_bl: SurfaceBoundaryLayer,
    /// Final pressure distribution `Cp` at the airfoil nodes `(cp_x, cp_y)` (upper trailing
    /// edge -> leading edge -> lower trailing edge).
    pub cp: Vec<f64>,
    /// `x/c` of the nodes of `cp` (the nodes of the solver's panelling, which in the Newton
    /// mode differs from the input airfoil).
    pub cp_x: Vec<f64>,
    /// `y/c` of the nodes of `cp`.
    pub cp_y: Vec<f64>,
}

impl SurfaceBoundaryLayer {
    /// Surface without a boundary-layer solution.
    fn empty() -> Self {
        Self {
            stations: Vec::new(),
            x_tr: 1.0,
            x_sep: 1.0,
            cd_surface: 0.0,
            cdf_surface: 0.0,
            dstar_target: Vec::new(),
        }
    }
}

impl AeroPointResult {
    /// Point without a solution: coefficients NaN, no boundary layers and pressures.
    pub(crate) fn without_solution(
        alpha_deg: f64,
        cond: &OperatingConditions,
        cl_inviscid: f64,
        info: SolutionInfo,
    ) -> Self {
        Self {
            alpha_deg,
            reynolds_eff: cond.reynolds,
            mach_eff: cond.mach,
            cl: f64::NAN,
            cl_inviscid,
            cd: f64::NAN,
            cdf: f64::NAN,
            cdp: f64::NAN,
            cm: f64::NAN,
            ch: None,
            xtr_top: f64::NAN,
            xtr_bot: f64::NAN,
            xsep_top: f64::NAN,
            xsep_bot: f64::NAN,
            l_over_d: f64::NAN,
            iterations: 0,
            converged: false,
            info,
            target_cl: None,
            target_reached: None,
            mach_check: MachCheck::default(),
            upper_bl: SurfaceBoundaryLayer::empty(),
            lower_bl: SurfaceBoundaryLayer::empty(),
            cp: Vec::new(),
            cp_x: Vec::new(),
            cp_y: Vec::new(),
        }
    }
}

/// Lift tolerance within which `solve_viscous_cl` has reached its target.
pub const TARGET_CL_TOL: f64 = 2e-4;

impl PanelSolver {
    /// Solve for the viscous-inviscid aerodynamic characteristics at `alpha_deg`.
    ///
    /// The result depends on the arguments only. Points of a sweep in the Newton mode
    /// (`Polar::sweep_alpha`) start from their neighbour and can differ from it near the
    /// limit of convergence.
    pub fn solve_viscous(
        &self,
        alpha_deg: f64,
        cond: &OperatingConditions,
    ) -> Result<AeroPointResult> {
        self.solve_viscous_effort(alpha_deg, cond, &Effort::new(cond, None))
    }

    /// `solve_viscous` that stops soon after `cancel` is set by another thread (checked
    /// before every iteration), with the status `PointStatus::Cancelled`.
    pub fn solve_viscous_cancellable(
        &self,
        alpha_deg: f64,
        cond: &OperatingConditions,
        cancel: &AtomicBool,
    ) -> Result<AeroPointResult> {
        self.solve_viscous_effort(alpha_deg, cond, &Effort::new(cond, Some(cancel)))
    }

    /// `solve_viscous` counting its iterations in `effort`.
    pub(crate) fn solve_viscous_effort(
        &self,
        alpha_deg: f64,
        cond: &OperatingConditions,
        effort: &Effort,
    ) -> Result<AeroPointResult> {
        cond.check()?;

        let inv0 = self.solve_alpha(alpha_deg, cond.mach);
        if cond.mode == SolverMode::Inviscid {
            let empty_bl = SurfaceBoundaryLayer::empty();
            return Ok(AeroPointResult {
                alpha_deg,
                reynolds_eff: cond.reynolds,
                mach_eff: cond.mach,
                cl: inv0.cl,
                cl_inviscid: inv0.cl,
                cd: 0.0,
                cdf: 0.0,
                cdp: 0.0,
                cm: inv0.cm_c4,
                ch: inv0.ch,
                xtr_top: 1.0,
                xtr_bot: 1.0,
                xsep_top: 1.0,
                xsep_bot: 1.0,
                l_over_d: 0.0,
                iterations: 1,
                converged: true,
                info: SolutionInfo::new(cond.mode, PointStatus::Converged, f64::NAN),
                target_cl: None,
                target_reached: None,
                mach_check: inv0.mach_check,
                upper_bl: empty_bl.clone(),
                lower_bl: empty_bl,
                cp: inv0.cp,
                cp_x: self.airfoil.points.iter().map(|p| p.x).collect(),
                cp_y: self.airfoil.points.iter().map(|p| p.y).collect(),
            });
        }

        if cond.mode == SolverMode::NewtonCoupled {
            return crate::newton::solve_viscous(self, alpha_deg, cond, effort);
        }

        let n = self.n_nodes;
        let mut dstar = vec![0.0; n];
        let mut current_inv = inv0.clone();

        let max_iter = match cond.mode {
            SolverMode::HybridCoupled => cond.max_iterations.max(1),
            _ => 1,
        };

        let mut prev_cl = inv0.cl;
        let mut prev_cd = 0.01;
        // Under-relaxation of the displacement surface; halved whenever the lift change
        // reverses sign (oscillation, typically with trailing-edge separation).
        let mut omega = 0.4_f64;
        let mut prev_dcl = 0.0_f64;
        let mut converged = false;
        let mut iter_used = 1;

        // Transition station, frozen after a few coupling iterations: near a laminar
        // separation bubble the e^N transition point can toggle between two neighbouring
        // panels, which would keep the displacement surface from converging.
        const FREEZE_TRANSITION_AFTER: usize = 8;
        let mut xtr_frozen: Option<(f64, f64)> = None;
        let mut xsep_relaxed = (1.0_f64, 1.0_f64);

        // Force coefficients of every coupling iteration; used to report the mean over the
        // final iterations when the fixed-point iteration does not settle (massive separation).
        let mut history: Vec<Forces> = Vec::new();

        let mut last_upper_bl = None;
        let mut last_lower_bl = None;
        let mut re_eff = cond.reynolds;
        let mut mach_eff = cond.mach;
        let mut mach_held = false;
        let mut last_step = f64::NAN;

        for iter in 1..=max_iter {
            if !effort.step() {
                break;
            }
            iter_used = iter;

            // Compute effective Reynolds and Mach numbers for Type 1, Type 2, or Type 3 polars
            let cl_mag = current_inv.cl.abs().max(0.05);
            match cond.polar_type {
                PolarType::Type1 => {
                    re_eff = cond.reynolds;
                    mach_eff = cond.mach;
                }
                PolarType::Type2 => {
                    let s_cl = cl_mag.sqrt();
                    re_eff = (cond.reynolds / s_cl).clamp(5_000.0, 1e9);
                    mach_eff = (cond.mach / s_cl).clamp(0.0, MACH_MAX);
                    mach_held = cond.mach / s_cl > MACH_MAX;
                }
                PolarType::Type3 => {
                    re_eff = (cond.reynolds / cl_mag).clamp(5_000.0, 1e9);
                    mach_eff = cond.mach;
                }
            }

            // Extract upper surface path (from current stagnation index down to 0 = Upper TE)
            let stag_idx = current_inv.stag_index;
            let stag_s = current_inv.stag_s;

            let mut upper_indices: Vec<usize> = (0..=stag_idx).rev().collect();
            if upper_indices.len() < 4 {
                upper_indices = (0..=self.airfoil.le_index).rev().collect();
            }
            let lower_start = if (stag_s - self.airfoil.s[stag_idx]).abs() < 1e-6 {
                stag_idx
            } else {
                stag_idx + 1
            };
            let mut lower_indices: Vec<usize> = (lower_start..n).collect();
            if lower_indices.len() < 4 {
                lower_indices = (self.airfoil.le_index..n).collect();
            }

            // Semi-inverse coupling: aft of the (relaxed) separation point the boundary layer
            // is solved in inverse mode with the current displacement surface prescribed.
            // From the second iteration on (when a displacement surface exists) the march may
            // also switch to inverse mode locally where it separates.
            let inverse_region = |x_sep: f64| {
                (cond.mode == SolverMode::HybridCoupled && iter >= 2).then_some(InverseRegion {
                    x_start: if x_sep < 1.0 {
                        x_sep - INVERSE_MARGIN
                    } else {
                        f64::INFINITY
                    },
                    dstar: &dstar,
                })
            };
            let mut upper_bl = integrate_surface_bl(
                &self.airfoil,
                &upper_indices,
                stag_s,
                &current_inv.gamma,
                true,
                re_eff,
                if xtr_frozen.is_some() {
                    f64::INFINITY
                } else {
                    cond.n_crit
                },
                cond.turbulent_closure.g_b(),
                xtr_frozen.map_or(cond.xtr_upper, |f| f.0),
                inverse_region(xsep_relaxed.0),
            );
            let mut lower_bl = integrate_surface_bl(
                &self.airfoil,
                &lower_indices,
                stag_s,
                &current_inv.gamma,
                false,
                re_eff,
                if xtr_frozen.is_some() {
                    f64::INFINITY
                } else {
                    cond.n_crit
                },
                cond.turbulent_closure.g_b(),
                xtr_frozen.map_or(cond.xtr_lower, |f| f.1),
                inverse_region(xsep_relaxed.1),
            );

            if iter == FREEZE_TRANSITION_AFTER && xtr_frozen.is_none() {
                let first_turb = |bl: &SurfaceBoundaryLayer, forced: f64| {
                    bl.stations
                        .iter()
                        .find(|st| st.turbulent)
                        .map_or(forced, |st| st.x.min(forced))
                };
                xtr_frozen = Some((
                    first_turb(&upper_bl, cond.xtr_upper),
                    first_turb(&lower_bl, cond.xtr_lower),
                ));
            }

            if cond.mode == SolverMode::EpplerDirect {
                converged = true;
                last_upper_bl = Some(upper_bl);
                last_lower_bl = Some(lower_bl);
                break;
            }

            // The separation point (start of the inverse region) is the most sensitive state of
            // the coupling, so it starts at the trailing edge, is under-relaxed and may move at
            // most XSEP_STEP per iteration.
            let (xu, xl) = xsep_relaxed;
            let step =
                |old: f64, new: f64| old + (omega * (new - old)).clamp(-XSEP_STEP, XSEP_STEP);
            upper_bl.x_sep = step(xu, upper_bl.x_sep);
            lower_bl.x_sep = step(xl, lower_bl.x_sep);
            xsep_relaxed = (upper_bl.x_sep, lower_bl.x_sep);

            // Displacement-body coupling: the BL displacement thickness delta* is added to the
            // contour along the outward normal, and the inviscid flow is re-solved around this
            // equivalent body. The asymmetric delta* at the trailing edge then decambers the
            // section through the Kutta condition (viscous lift and moment loss, including the
            // circulation loss of separated regions from the inverse march).
            let mut new_dstar = vec![0.0_f64; n];
            for (indices, bl) in [(&upper_indices, &upper_bl), (&lower_indices, &lower_bl)] {
                let smoothed = displacement_surface(bl);
                for (k, &node_idx) in indices.iter().enumerate() {
                    new_dstar[node_idx] = new_dstar[node_idx].max(smoothed[k]);
                }
            }
            // Residual of the fixed-point iteration (largest delta* mismatch, chord units)
            let mut dstar_residual = 0.0_f64;
            for i in 0..n {
                dstar_residual = dstar_residual.max((new_dstar[i] - dstar[i]).abs());
                dstar[i] += omega * (new_dstar[i] - dstar[i]);
            }
            last_step = dstar_residual;

            let displaced_pts: Vec<Point2D> = (0..n)
                .map(|i| {
                    let p = self.airfoil.points[i];
                    let nrm = self.node_normals[i];
                    Point2D::new(p.x + dstar[i] * nrm.x, p.y + dstar[i] * nrm.y)
                })
                .collect();
            let mut displaced =
                Airfoil::from_points_unchecked(self.airfoil.name.clone(), displaced_pts)?;
            displaced.flap = self.airfoil.flap;
            // Far-wake displacement thickness ~ far-wake momentum thickness (H -> 1)
            let dstar_far = 0.5 * (upper_bl.cd_surface + lower_bl.cd_surface);
            let wake = wake_closure_sources(&displaced, alpha_deg, dstar_far);
            current_inv =
                PanelSolver::new(displaced)?.solve_alpha_with_sources(alpha_deg, mach_eff, &wake);

            let forces =
                combine_viscous_forces(alpha_deg, &inv0, &current_inv, &upper_bl, &lower_bl, true);
            let (visc_cl, visc_cd) = (forces.0, forces.1);
            history.push(forces);

            let dcl_signed = visc_cl - prev_cl;
            if iter >= 2 && dcl_signed * prev_dcl < 0.0 {
                omega = (omega * 0.5).max(0.05);
            } else {
                omega = (omega * 1.25).min(OMEGA_MAX);
            }
            prev_dcl = dcl_signed;
            let d_cl = dcl_signed.abs();
            let d_cd = (visc_cd - prev_cd).abs();
            prev_cl = visc_cl;
            prev_cd = visc_cd;

            last_upper_bl = Some(upper_bl);
            last_lower_bl = Some(lower_bl);

            if iter >= 2
                && d_cl < cond.tolerance
                && d_cd < cond.tolerance * 0.2
                && dstar_residual < DSTAR_TOL
            {
                converged = true;
                break;
            }
        }

        let stopped = if converged { None } else { effort.stopped() };
        let (Some(upper_bl), Some(lower_bl)) = (last_upper_bl, last_lower_bl) else {
            // Stopped before the first iteration
            let mut info = SolutionInfo::new(
                cond.mode,
                stopped.unwrap_or(PointStatus::NotConverged),
                last_step,
            );
            info.total_iterations = effort.used();
            return Ok(AeroPointResult::without_solution(
                alpha_deg, cond, inv0.cl, info,
            ));
        };

        let coupled = cond.mode == SolverMode::HybridCoupled;
        let (mut cl, mut cd, mut cdf, mut cdp, mut cm, mut ch) = combine_viscous_forces(
            alpha_deg,
            &inv0,
            &current_inv,
            &upper_bl,
            &lower_bl,
            coupled,
        );
        let mut limit_cycle = false;
        const AVG_WINDOW: usize = 12;
        if coupled && !converged && history.len() >= 2 * AVG_WINDOW {
            let tail = &history[history.len() - AVG_WINDOW..];
            // Median rather than mean: robust against single outlier iterations
            let mean = |f: fn(&Forces) -> f64| {
                let mut v: Vec<f64> = tail.iter().map(f).collect();
                v.sort_by(f64::total_cmp);
                0.5 * (v[(AVG_WINDOW - 1) / 2] + v[AVG_WINDOW / 2])
            };
            cl = mean(|h| h.0);
            cd = mean(|h| h.1);
            cdf = mean(|h| h.2);
            cdp = mean(|h| h.3);
            cm = mean(|h| h.4);
            if ch.is_some() {
                ch = Some(mean(|h| h.5.unwrap_or(0.0)));
            }
            // A small residual limit cycle (typically with trailing-edge separation) is
            // accepted as converged when the mean is well defined.
            let spread = |f: fn(&Forces) -> f64, m: f64| {
                tail.iter().map(|h| (f(h) - m).abs()).fold(0.0, f64::max)
            };
            limit_cycle = spread(|h| h.0, cl) < CYCLE_TOL_CL && spread(|h| h.1, cd) < 0.05 * cd;
        }
        let status = match (converged, stopped) {
            (true, _) => PointStatus::Converged,
            (false, Some(reason)) => reason,
            (false, None) if limit_cycle => PointStatus::LimitCycle,
            (false, None) => PointStatus::NotConverged,
        };
        let mut info = SolutionInfo::new(cond.mode, status, last_step);
        info.total_iterations = effort.used();

        let l_over_d = if cd > 1e-9 { cl / cd } else { 0.0 };

        Ok(AeroPointResult {
            alpha_deg,
            reynolds_eff: re_eff,
            mach_eff,
            cl,
            cl_inviscid: inv0.cl,
            cd,
            cdf,
            cdp,
            cm,
            ch,
            xtr_top: upper_bl.x_tr,
            xtr_bot: lower_bl.x_tr,
            xsep_top: upper_bl.x_sep,
            xsep_bot: lower_bl.x_sep,
            l_over_d,
            iterations: iter_used,
            converged: status.is_converged(),
            info,
            target_cl: None,
            target_reached: None,
            mach_check: current_inv.mach_check.with_clamped_mach(mach_held),
            upper_bl,
            lower_bl,
            cp: current_inv.cp,
            cp_x: self.airfoil.points.iter().map(|p| p.x).collect(),
            cp_y: self.airfoil.points.iter().map(|p| p.y).collect(),
        })
    }

    /// Solve for a specified target viscous lift coefficient `Cl`. If it is not reached (for
    /// example above the maximum lift), the last point of the search is returned with
    /// `target_reached = Some(false)`.
    pub fn solve_viscous_cl(
        &self,
        target_cl: f64,
        cond: &OperatingConditions,
    ) -> Result<AeroPointResult> {
        self.solve_viscous_cl_effort(target_cl, cond, &Effort::new(cond, None))
    }

    /// `solve_viscous_cl` with a cancellation flag (see `solve_viscous_cancellable`).
    pub fn solve_viscous_cl_cancellable(
        &self,
        target_cl: f64,
        cond: &OperatingConditions,
        cancel: &AtomicBool,
    ) -> Result<AeroPointResult> {
        self.solve_viscous_cl_effort(target_cl, cond, &Effort::new(cond, Some(cancel)))
    }

    /// `solve_viscous_cl` counting the iterations of the whole search in `effort`.
    pub(crate) fn solve_viscous_cl_effort(
        &self,
        target_cl: f64,
        cond: &OperatingConditions,
        effort: &Effort,
    ) -> Result<AeroPointResult> {
        cond.check()?;
        let mut alpha = self.alpha_for_target_cl(target_cl, cond.mach);
        let mut last_res = self.solve_viscous_effort(alpha, cond, effort)?;

        for _ in 0..8 {
            let err = target_cl - last_res.cl;
            // A point without a solution (NaN) gives no direction for the next one
            if err.abs() < TARGET_CL_TOL || !err.is_finite() || effort.stopped().is_some() {
                break;
            }
            // Secant / quasi-Newton step using ~0.105 / deg lift slope
            alpha = (alpha + err / 0.105).clamp(-20.0, 22.0);
            last_res = self.solve_viscous_effort(alpha, cond, effort)?;
        }

        last_res.target_cl = Some(target_cl);
        last_res.target_reached =
            Some(last_res.converged && (target_cl - last_res.cl).abs() < TARGET_CL_TOL);
        Ok(last_res)
    }
}

/// Sink panels along the wake that model its closure.
///
/// The trailing-edge base source of the panel method represents a wake of constant
/// thickness equal to the trailing-edge gap of the displacement body. The real wake
/// displacement thickness relaxes from that gap to the far-wake value (where `H -> 1`),
/// `delta*_w(s) = delta*_far + (gap - delta*_far) exp(-s / WAKE_LENGTH)`; its decrease is
/// a sink distribution `sigma = d(delta*_w)/ds` along the wake (straight, free-stream direction).
fn wake_closure_sources(
    displaced: &Airfoil,
    alpha_deg: f64,
    dstar_far: f64,
) -> Vec<crate::panel::SourcePanel> {
    let n = displaced.points.len();
    let (p_up, p_lo) = (displaced.points[0], displaced.points[n - 1]);
    let gap = p_up.dist(p_lo);
    let excess = gap - dstar_far;
    if excess <= 0.0 {
        return Vec::new();
    }
    let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
    let origin = Point2D::new(0.5 * (p_up.x + p_lo.x), 0.5 * (p_up.y + p_lo.y));
    let at = |s: f64| Point2D::new(origin.x + s * cos_a, origin.y + s * sin_a);
    let thickness = |s: f64| dstar_far + excess * (-s / WAKE_LENGTH).exp();
    let mut panels = Vec::new();
    let (mut s0, mut ds) = (0.0, 0.005);
    while s0 < 8.0 * WAKE_LENGTH {
        let s1 = s0 + ds;
        panels.push(crate::panel::SourcePanel {
            p1: at(s0),
            p2: at(s1),
            sigma: (thickness(s1) - thickness(s0)) / ds,
        });
        s0 = s1;
        ds *= 1.2;
    }
    panels
}

/// Displacement thickness used for the equivalent displacement body of one surface
/// (stations ordered stagnation point -> trailing edge).
///
/// The raw delta* jumps at transition and near the trailing edge from panel to panel; a
/// displacement surface with kinks would feed velocity spikes back into the boundary layer.
/// Therefore delta* is smoothed with a Gaussian of fixed width in arc length, and aft of
/// x/c = 0.9 it is kept non-decreasing towards the trailing edge (a local bump just ahead
/// of the trailing edge would act like a Gurney flap on the Kutta condition).
fn displacement_surface(bl: &SurfaceBoundaryLayer) -> Vec<f64> {
    const WIDTH: f64 = 0.04; // chord fractions
    let st = &bl.stations;
    let m = st.len();
    let raw = &bl.dstar_target;
    let mut out = vec![0.0; m];
    for k in 0..m {
        // Locally weighted linear regression: unlike a plain moving average it is unbiased at
        // the trailing edge, where the slope of delta* sets the Kutta direction.
        let (mut sw, mut swx, mut swy, mut swxx, mut swxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for j in 0..m {
            let ds = st[j].s_stag - st[k].s_stag;
            let d = ds / WIDTH;
            if d.abs() > 3.0 {
                continue;
            }
            let w = (-0.5 * d * d).exp();
            sw += w;
            swx += w * ds;
            swy += w * raw[j];
            swxx += w * ds * ds;
            swxy += w * ds * raw[j];
        }
        let det = sw * swxx - swx * swx;
        out[k] = if det > 1e-12 * sw * sw {
            ((swxx * swy - swx * swxy) / det).max(0.0)
        } else {
            swy / sw.max(1e-12)
        };
    }
    let mut running = 0.0_f64;
    for k in 0..m {
        if st[k].x > 0.9 {
            running = running.max(out[k]);
            out[k] = running;
        } else {
            running = out[k];
        }
    }
    out
}

/// Combine inviscid/coupled pressure forces and boundary layer displacement/separation effects
/// into final `Cl, Cd, Cdf, Cdp, Cm, Ch`.
fn combine_viscous_forces(
    alpha_deg: f64,
    inv0: &InviscidSolution,
    coupled_inv: &InviscidSolution,
    upper_bl: &SurfaceBoundaryLayer,
    lower_bl: &SurfaceBoundaryLayer,
    coupled: bool,
) -> Forces {
    // Trailing edge displacement thickness decambering (Kutta condition shift due to asymmetric BL)
    let st_up_te = upper_bl.stations.last().copied();
    let st_lo_te = lower_bl.stations.last().copied();

    let (dstar_up, theta_up, h_up) = st_up_te
        .map(|s| (s.delta_star, s.theta, s.h))
        .unwrap_or((0.002, 0.001, 1.5));
    let (dstar_lo, theta_lo, h_lo) = st_lo_te
        .map(|s| (s.delta_star, s.theta, s.h))
        .unwrap_or((0.002, 0.001, 1.5));

    // Coupled mode: the displacement body already contains the viscous decambering.
    // One-way (Eppler) mode: estimate it from the trailing-edge delta* asymmetry.
    let d_alpha_visc = if coupled {
        0.0
    } else {
        -0.35 * (dstar_up - dstar_lo)
    };
    let cl_attached = coupled_inv.cl + 2.0 * std::f64::consts::PI * d_alpha_visc;

    // One-way (Eppler) mode: Kirchhoff trailing-edge separation, the separated part of the
    // suction side carries (almost) no circulation. In coupled mode the semi-inverse
    // displacement surface of the separated region already contains this lift loss.
    let f_sep_up = upper_bl.x_sep.clamp(0.15, 1.0);
    let f_sep_lo = lower_bl.x_sep.clamp(0.15, 1.0);
    let f_eff = if alpha_deg >= 0.0 { f_sep_up } else { f_sep_lo };
    let kirchhoff_factor = if coupled {
        1.0
    } else {
        ((1.0 + f_eff.sqrt()) * 0.5).powi(2)
    };

    let cl = cl_attached * kirchhoff_factor;
    let _ = inv0;

    // Total skin friction drag
    let cdf = upper_bl.cdf_surface + lower_bl.cdf_surface;

    // Squire-Young wake momentum drag + separation pressure drag when flow detaches upstream of TE
    let mut cd = upper_bl.cd_surface + lower_bl.cd_surface;

    // Additional base / separation pressure drag for separated trailing edge or steep flap angles
    let sep_extent_up = (1.0 - upper_bl.x_sep).max(0.0);
    let sep_extent_lo = (1.0 - lower_bl.x_sep).max(0.0);
    // One-way (Eppler) mode only: empirical pressure drag of a separated region. In coupled
    // mode the inverse boundary layer carries the momentum loss of the separated region into
    // theta_TE and Squire-Young.
    if !coupled {
        cd += 0.18 * (sep_extent_up.powi(2) + sep_extent_lo.powi(2))
            + 0.015
                * ((h_up - 2.6).max(0.0).powi(2) + (h_lo - 2.6).max(0.0).powi(2))
                * (theta_up + theta_lo);
    }
    let cd = cd.max(cdf * 1.02);
    let cdp = (cd - cdf).max(0.0);

    // Viscous pitching moment correction (TE boundary layer asymmetry shifts aerodynamic center slightly forward)
    let cm = if coupled {
        coupled_inv.cm_c4
    } else {
        coupled_inv.cm_c4 - 0.22 * d_alpha_visc - 0.08 * (sep_extent_up - sep_extent_lo) * cl.abs()
    };

    let ch = coupled_inv.ch.map(|ch_inv| {
        // Viscous boundary layer thickens over a deflected flap, slightly reducing hinge moment magnitude
        ch_inv * (1.0 - 0.15 * (sep_extent_up + sep_extent_lo).min(0.6))
    });

    (cl, cd, cdf, cdp, cm, ch)
}

/// Integrate the laminar, transitional (including Laminar Separation Bubble), and turbulent
/// boundary layer from the stagnation point to the trailing edge along one surface.
#[allow(clippy::too_many_arguments)]
fn integrate_surface_bl(
    airfoil: &crate::airfoil::Airfoil,
    node_indices: &[usize],
    stag_s: f64,
    gamma: &[f64],
    is_upper: bool,
    re: f64,
    n_crit: f64,
    g_b: turbulent::LocusB,
    xtr_forced: f64,
    inverse: Option<InverseRegion<'_>>,
) -> SurfaceBoundaryLayer {
    let m = node_indices.len();
    let mut stations: Vec<BlStation> = Vec::with_capacity(m);
    let mut carter: Vec<Option<f64>> = vec![None; m];
    // Prescribed displacement thickness per station for the inverse region
    let dstar_presc: Vec<f64> = inverse
        .map(|inv| node_indices.iter().map(|&i| inv.dstar[i]).collect())
        .unwrap_or_default();
    let mut x_inverse = inverse.map_or(f64::INFINITY, |inv| inv.x_start);
    // Boundary-layer edge velocity of the inverse march
    let mut ue_bl = 0.0_f64;
    let mut inverse_started = false;

    // Extract arc-length s from stagnation and smooth positive edge velocity u_e(s)
    let mut s_arr = vec![0.0; m];
    let mut ue_arr = vec![0.0; m];
    let mut x_arr = vec![0.0; m];
    let mut y_arr = vec![0.0; m];

    for (k, &idx) in node_indices.iter().enumerate() {
        let p = airfoil.points[idx];
        x_arr[k] = p.x;
        y_arr[k] = p.y;
        let ds_stag = if is_upper {
            (stag_s - airfoil.s[idx]).max(0.0)
        } else {
            (airfoil.s[idx] - stag_s).max(0.0)
        };
        s_arr[k] = if k == 0 {
            ds_stag.max(1e-5)
        } else {
            ds_stag.max(s_arr[k - 1] + 1e-5)
        };
        let raw_ue = if is_upper { -gamma[idx] } else { gamma[idx] };
        ue_arr[k] = raw_ue.abs().max(0.02);
    }

    // Smooth out the inviscid trailing-edge stagnation dip over the last 3% of chord
    // (in real viscous flow, the wake prevents stagnation at the trailing edge wedge)
    // Upstream of x/c = 0.95 the gradient is taken from the inviscid solution; aft of it the
    // velocity may not fall faster than the linear extrapolation of that gradient.
    if let Some(k_ref) = (3..m).rev().find(|&k| x_arr[k] <= TE_UE_XREF && k + 1 < m) {
        let g = (ue_arr[k_ref] - ue_arr[k_ref - 3]) / (s_arr[k_ref] - s_arr[k_ref - 3]).max(1e-9);
        let g = g.min(0.0);
        for k in (k_ref + 1)..m {
            let floor = ue_arr[k_ref] + g * (s_arr[k] - s_arr[k_ref]);
            if ue_arr[k] < floor {
                ue_arr[k] = floor;
            }
        }
    }

    // Thwaites laminar momentum thickness integral:
    // theta^2(s) = (0.45 / (Re * u_e^6)) * \int_0^s u_e^5(\xi) d\xi
    let mut u5_int = 0.0;
    let mut theta = (0.075 / (re * (ue_arr[0] / s_arr[0]).max(0.5))).sqrt();
    let mut h = 2.25; // Hiemenz stagnation point shape factor
    let mut n_amp = 0.0;
    let mut turbulent = false;
    let mut separated = false;
    let mut x_tr = 1.0;
    let mut cdf_surface = 0.0;

    // Turbulent shear-stress lag entrainment coefficient C_tau
    let mut c_tau = 0.0001;

    for k in 0..m {
        let s = s_arr[k];
        let ue = ue_arr[k];
        let x = x_arr[k];
        let y = y_arr[k];

        let ds = if k == 0 {
            s
        } else {
            (s_arr[k] - s_arr[k - 1]).max(1e-6)
        };
        let du_ds = if k == 0 {
            ue / s.max(1e-5)
        } else {
            (ue_arr[k] - ue_arr[k - 1]) / ds
        };
        if !turbulent {
            // --- LAMINAR BOUNDARY LAYER (Thwaites + Drela-Giles e^N + LSB model) ---
            if k > 0 {
                let u5_prev = ue_arr[k - 1].powi(5);
                let u5_curr = ue.powi(5);
                u5_int += 0.5 * (u5_prev + u5_curr) * ds;
            } else {
                u5_int = 0.2 * ue.powi(5) * s;
            }

            theta = ((0.45 * u5_int) / (re * ue.powi(6).max(1e-8)))
                .sqrt()
                .max(1e-6);

            // Thwaites pressure gradient parameter lambda = (theta^2 * Re) * du_e/ds
            let lambda = (theta * theta * re * du_ds).clamp(-0.14, 0.25);

            // Shape factor H(lambda) and shear function S(lambda) (Cebeci-Bradshaw / Drela fit)
            h = thwaites_h(lambda);
            let s_thw = thwaites_s(lambda);

            let re_theta = (re * ue * theta).max(1.0);
            let cf_lam = 2.0 * s_thw / (re * theta).max(1.0) * ue;

            // Drela-Giles e^N envelope amplification rate:
            //   dn / ds = (dn / dRe_theta) * (dRe_theta / ds)
            // For a Falkner-Skan / Blasius laminar boundary layer, Re_theta = Re * u_e * theta
            // grows along arc length s at rate dRe_theta / ds = 0.5 * (m(H) + 1) * (Re_theta / s).
            let re_theta_crit = drela_re_theta_crit(h);
            if re_theta > re_theta_crit {
                let dn_dretheta = drela_dn_dretheta(h);
                let m_h = drela_m_h(h);
                let dretheta_ds = 0.5 * (m_h + 1.0) * re_theta / s.max(1e-4);
                let dn_ds = (dn_dretheta * dretheta_ds).max(0.0);
                n_amp += dn_ds * ds;
            }

            // Laminar separation check (lambda <= -0.090 or H >= 3.85)
            // When laminar separation occurs, a Laminar Separation Bubble (LSB) forms with fast
            // Kelvin-Helmholtz shear layer amplification, triggering transition and turbulent reattachment.
            if lambda <= -0.088 || h >= 3.80 {
                let kh_growth = 0.45 * (re * ue / theta.max(1e-5)).sqrt().min(350.0);
                n_amp += kh_growth * ds;
            }

            // Check transition criteria:
            // 1. e^N criterion: n_amp >= n_crit
            // 2. Forced transition x >= xtr_forced
            // 3. Laminar separation bubble transition (if separated and Re_theta > 120)
            let lsb_tr =
                (lambda <= -0.090 || h >= 3.85) && re_theta > 120.0 && n_amp >= 0.65 * n_crit;

            if n_amp >= n_crit || lsb_tr || x >= xtr_forced {
                turbulent = true;
                x_tr = if k > 0 && n_amp >= n_crit && (n_amp - n_crit) < 3.0 {
                    // Interpolate transition x/c within the panel
                    let prev_x = x_arr[k - 1];
                    0.5 * (prev_x + x)
                } else {
                    x
                };
                // Turbulent initial state: theta continuous, H limited (the laminar H of a
                // separation bubble is far off the turbulent range), shear stress from the
                // transition correlation of Drela & Giles.
                h = h.clamp(1.4, 2.5);
                c_tau = turbulent::ctau_at_transition(theta, h, re, ue, g_b);
            }

            let d_star = h * theta;
            if k > 0 {
                cdf_surface += 0.5 * (stations[k - 1].cf + cf_lam.max(0.0)) * ds;
            }

            stations.push(BlStation {
                x,
                y,
                s_stag: s,
                ue,
                delta_star: d_star,
                theta,
                h,
                cf: cf_lam,
                n_amp,
                ctau: 0.0,
                turbulent: false,
                separated: false,
            });
        } else if k > 0 && x >= x_inverse {
            // --- TURBULENT BOUNDARY LAYER, INVERSE MODE (semi-inverse coupling) ---
            // delta* is prescribed (current displacement surface) and the momentum and
            // entrainment equations are solved for H and u_e; the system stays regular through
            // separation, unlike the direct march with prescribed u_e (Goldstein singularity).
            if !inverse_started {
                inverse_started = true;
                ue_bl = ue_arr[k - 1];
            }
            // Prescribed slope plus a relaxation of the offset between the boundary layer's own
            // delta* and the prescribed one (they differ where the march enters inverse mode);
            // otherwise the offset would persist to the trailing edge and the Carter update
            // could never remove it.
            let offset = dstar_presc[k - 1] - h * theta;
            let d_slope =
                (dstar_presc[k] - dstar_presc[k - 1]) / ds + offset / INVERSE_OFFSET_LENGTH.max(ds);
            let n_sub = 4;
            let h_sub = ds / (n_sub as f64);
            let mut ts = TurbState {
                theta,
                h,
                ctau: c_tau,
                g_b,
            };
            for _ in 0..n_sub {
                turbulent::step_inverse(&mut ts, &mut ue_bl, re, d_slope, h_sub);
            }
            (theta, h, c_tau) = (ts.theta, ts.h, ts.ctau);
            if h >= H_SEP {
                separated = true;
            }
            let re_theta = re * ue_bl * theta;
            let cf_freestream = turbulent::cf(h, re_theta) * ue_bl * ue_bl;
            let dx_chord = (x - x_arr[k - 1]).abs().max(ds * 0.8);
            cdf_surface += 0.5 * (stations[k - 1].cf + cf_freestream) * dx_chord;

            // Carter's update: where the boundary layer needs a higher edge velocity than the
            // inviscid flow provides, the displacement surface must grow, and vice versa.
            let ratio = (ue_bl / ue.max(0.05)).clamp(0.5, 1.5);
            carter[k] = Some((dstar_presc[k] * (1.0 + CARTER_GAIN * (ratio - 1.0))).max(0.0));

            stations.push(BlStation {
                x,
                y,
                s_stag: s,
                ue: ue_bl,
                delta_star: h * theta,
                theta,
                h,
                cf: cf_freestream,
                n_amp,
                ctau: 0.0,
                turbulent: true,
                separated,
            });
            continue;
        } else {
            // --- TURBULENT BOUNDARY LAYER, DIRECT MODE (u_e prescribed) ---
            // Dissipation closure and shear-stress lag after Drela & Giles, see `turbulent`.
            let n_sub = 4;
            let h_sub = ds / (n_sub as f64);
            let ue_prev = ue_arr[k - 1];
            let mut ts = TurbState {
                theta,
                h,
                ctau: c_tau,
                g_b,
            };
            for sub in 0..n_sub {
                let frac = (sub as f64 + 0.5) / (n_sub as f64);
                let u_loc = (ue_prev + frac * (ue - ue_prev)).max(0.05);
                let dlnue = du_ds / u_loc;
                turbulent::step_direct(&mut ts, re, u_loc, dlnue, h_sub);
            }
            (theta, h, c_tau) = (ts.theta, ts.h, ts.ctau);
            if h >= H_SEP {
                separated = true;
                // Local switch to inverse mode (as XFOIL at Hk_max): the direct problem is
                // ill-posed beyond separation, so the march continues with delta* prescribed.
                if inverse.is_some() && x > 0.3 {
                    x_inverse = x_inverse.min(x);
                }
            }

            let cf_freestream = turbulent::cf(h, re * ue * theta) * ue * ue;
            if k > 0 {
                let dx_chord = (x - x_arr[k - 1]).abs().max(ds * 0.8);
                cdf_surface += 0.5 * (stations[k - 1].cf + cf_freestream) * dx_chord;
            }

            stations.push(BlStation {
                x,
                y,
                s_stag: s,
                ue,
                delta_star: h * theta,
                theta,
                h,
                cf: cf_freestream,
                n_amp,
                ctau: 0.0,
                turbulent: true,
                separated,
            });
        }
    }

    // Squire-Young formula at the trailing edge to map TE momentum thickness theta_TE
    // and velocity ue_TE to far-field wake momentum defect drag:
    //   Cd_side = 2 * theta_TE * (ue_TE)^((H_TE + 5) / 2)
    // Note: right at a finite-angle or blunt trailing edge (k = m - 1), the inviscid panel
    // velocity has a local stagnation dip, whereas Squire-Young is evaluated just upstream
    // of the trailing-edge stagnation wedge (or using the wake-relaxed velocity).
    // (The inviscid TE velocity dip was removed from u_e above, so the TE station is used.)
    let cd_surface = if let Some(st_te) = stations.last() {
        let h_te = st_te.h.clamp(1.3, 8.0);
        2.0 * st_te.theta * st_te.ue.clamp(0.5, 1.5).powf(0.5 * (h_te + 5.0))
    } else {
        0.002
    };

    // Separation point as a continuous function of the flow: first crossing of the turbulent
    // shape factor through H_SEP (linear interpolation), so that x_sep does not jump between
    // panels from one coupling iteration to the next.
    // Only trailing-edge separation counts (the separated region extending to the trailing
    // edge); a region that reattaches, e.g. behind a flap hinge, is handled by the local
    // switch to inverse mode alone.
    let mut x_sep_cont = 1.0;
    if stations
        .last()
        .is_some_and(|st| st.turbulent && st.h >= H_SEP)
    {
        for k in (1..stations.len()).rev() {
            let (a, b) = (&stations[k - 1], &stations[k]);
            if a.h < H_SEP || !a.turbulent || a.x <= 0.3 {
                let t = ((H_SEP - a.h) / (b.h - a.h).max(1e-9)).clamp(0.0, 1.0);
                x_sep_cont = a.x + t * (b.x - a.x);
                break;
            }
        }
    }
    let x_sep = x_sep_cont;

    let dstar_target = stations
        .iter()
        .zip(&carter)
        .map(|(st, c)| c.map_or(st.delta_star.min(DSTAR_CAP), |d| d.min(DSTAR_CAP_SEPARATED)))
        .collect();

    SurfaceBoundaryLayer {
        stations,
        x_tr,
        x_sep,
        cd_surface,
        cdf_surface,
        dstar_target,
    }
}

/// Thwaites laminar shape factor `H(lambda)`.
#[inline]
fn thwaites_h(lambda: f64) -> f64 {
    if lambda >= 0.0 {
        2.61 - 3.75 * lambda + 5.24 * lambda * lambda
    } else {
        let l_clamped = lambda.max(-0.098);
        2.088 + 0.0731 / (0.14 + l_clamped)
    }
}

/// Thwaites laminar shear parameter `S(lambda) = (theta / u_e) * (du/dy)_w`.
#[inline]
fn thwaites_s(lambda: f64) -> f64 {
    let l_clamped = lambda.max(-0.090);
    (l_clamped + 0.090).powf(0.62)
}

/// Drela-Giles critical momentum-thickness Reynolds number `Re_theta,0(H)` for TS wave onset.
#[inline]
fn drela_re_theta_crit(h: f64) -> f64 {
    let h_c = h.clamp(2.05, 4.0);
    let term1 = 2.492 * (1.0 / (h_c - 1.0)).powf(0.43);
    let tanh_arg = 14.0 / (h_c - 1.0) - 9.24;
    let log10_re = term1 + 0.7 * (tanh_arg.tanh() + 1.0);
    10.0_f64.powf(log10_re)
}

/// Drela-Giles envelope slope `dn / dRe_theta(H)`.
#[inline]
fn drela_dn_dretheta(h: f64) -> f64 {
    let h_c = h.clamp(2.05, 4.0);
    0.01 * ((2.4 * h_c - 3.7 + 2.5 * (1.5 * h_c - 4.65).tanh()).powi(2) + 0.25).sqrt()
}

/// Drela-Giles Falkner-Skan similarity parameter `m(H)`.
#[inline]
fn drela_m_h(h: f64) -> f64 {
    let h_c = h.clamp(2.05, 4.0);
    let l_h = (6.54 * h_c - 14.07) / (h_c * h_c);
    (0.058 * (h_c - 4.0).powi(2) / (h_c - 1.0) - 0.068) / l_h.max(0.05)
}
