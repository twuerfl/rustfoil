// SPDX-License-Identifier: MIT OR Apache-2.0

//! Polar sweep computation (alpha sweeps, Cl sweeps, flap deflection polars)
//! and export to XFOIL-compatible text tables, CSV, and JSON.

use crate::airfoil::{Airfoil, FlapSpec};
use crate::boundary_layer::{AeroPointResult, OperatingConditions, PolarType, SolverMode};
use crate::compressibility::MachCheck;
use crate::error::Result;
use crate::panel::PanelSolver;
use crate::status::{Effort, PointStatus, SolutionInfo, mode_name, nan_if_null};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::sync::atomic::AtomicBool;

/// A single row in a computed airfoil polar.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PolarRow {
    #[serde(deserialize_with = "nan_if_null")]
    pub alpha: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cl: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cd: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cdp: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cdf: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cm: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub top_xtr: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub bot_xtr: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub top_xsep: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub bot_xsep: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub l_over_d: f64,
    pub ch: Option<f64>,
    #[serde(deserialize_with = "nan_if_null")]
    pub re_eff: f64,
    /// `info.status.is_converged()`, which includes limit cycles and
    /// modified discretizations and closures.
    pub converged: bool,
    pub iterations: usize,
    /// Mode and stage of the cascade that produced the values, status, last step, effort.
    #[serde(default)]
    pub info: SolutionInfo,
    /// Target lift coefficient (`Polar::sweep_cl` only) and whether it was reached.
    #[serde(default)]
    pub target_cl: Option<f64>,
    #[serde(default)]
    pub target_reached: Option<bool>,
    /// Lowest pressure, critical pressure and largest local Mach number.
    #[serde(default)]
    pub mach_check: MachCheck,
}

impl From<&AeroPointResult> for PolarRow {
    fn from(r: &AeroPointResult) -> Self {
        Self {
            alpha: r.alpha_deg,
            cl: r.cl,
            cd: r.cd,
            cdp: r.cdp,
            cdf: r.cdf,
            cm: r.cm,
            top_xtr: r.xtr_top,
            bot_xtr: r.xtr_bot,
            top_xsep: r.xsep_top,
            bot_xsep: r.xsep_bot,
            l_over_d: r.l_over_d,
            ch: r.ch,
            re_eff: r.reynolds_eff,
            converged: r.converged,
            iterations: r.iterations,
            info: r.info,
            target_cl: r.target_cl,
            target_reached: r.target_reached,
            mach_check: r.mach_check,
        }
    }
}

impl PolarRow {
    /// Hinge moment for the text formats: 0 without a flap, NaN for a point without a
    /// solution.
    fn ch_or_default(&self) -> f64 {
        self.ch
            .unwrap_or(if self.cl.is_nan() { f64::NAN } else { 0.0 })
    }

    /// Row of a point that ended with an error: all values NaN, status `Failed`.
    pub(crate) fn failed(alpha_deg: f64, cond: &OperatingConditions) -> Self {
        let info = SolutionInfo::new(cond.mode, PointStatus::Failed, f64::NAN);
        let point = AeroPointResult::without_solution(alpha_deg, cond, f64::NAN, info);
        Self::from(&point)
    }
}

/// Complete airfoil polar dataset with metadata and summary metrics.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Polar {
    pub airfoil_name: String,
    pub thickness_ratio: f64,
    pub max_thickness_x: f64,
    pub camber_ratio: f64,
    pub flap: Option<FlapSpec>,
    pub conditions: OperatingConditions,
    pub rows: Vec<PolarRow>,
}

impl Polar {
    /// Compute a parallel angle-of-attack sweep (`alpha_start..=alpha_end` with `alpha_step`).
    ///
    /// One row per angle; points without a solution are kept with their status
    /// (`PolarRow::info`). In the Newton mode every point starts from its neighbour, so near
    /// the limit of convergence the rows depend on the list of angles; single calls of
    /// `PanelSolver::solve_viscous` do not.
    pub fn sweep_alpha(
        airfoil: &Airfoil,
        cond: &OperatingConditions,
        alpha_start: f64,
        alpha_end: f64,
        alpha_step: f64,
    ) -> Result<Self> {
        Self::sweep_alpha_impl(airfoil, cond, (alpha_start, alpha_end, alpha_step), None)
    }

    /// `sweep_alpha` that stops soon after `cancel` is set by another thread; the angles not
    /// reached are kept as rows with the status `PointStatus::Cancelled`.
    pub fn sweep_alpha_cancellable(
        airfoil: &Airfoil,
        cond: &OperatingConditions,
        alpha_start: f64,
        alpha_end: f64,
        alpha_step: f64,
        cancel: &AtomicBool,
    ) -> Result<Self> {
        let range = (alpha_start, alpha_end, alpha_step);
        Self::sweep_alpha_impl(airfoil, cond, range, Some(cancel))
    }

    fn sweep_alpha_impl(
        airfoil: &Airfoil,
        cond: &OperatingConditions,
        (alpha_start, alpha_end, alpha_step): (f64, f64, f64),
        cancel: Option<&AtomicBool>,
    ) -> Result<Self> {
        cond.check()?;
        let solver = PanelSolver::new(airfoil.clone())?;
        let step = alpha_step.abs().max(1e-3);
        let mut alphas = Vec::new();
        if alpha_start <= alpha_end {
            let mut a = alpha_start;
            while a <= alpha_end + 1e-9 {
                alphas.push(a);
                a += step;
            }
        } else {
            let mut a = alpha_start;
            while a >= alpha_end - 1e-9 {
                alphas.push(a);
                a -= step;
            }
        }

        let row = |alpha: f64, r: Result<AeroPointResult>| {
            r.map_or_else(
                |_| PolarRow::failed(alpha, cond),
                |res| PolarRow::from(&res),
            )
        };
        let rows: Vec<PolarRow> = if cond.mode == SolverMode::NewtonCoupled {
            // Continuation from point to point (sequential in each direction)
            crate::newton::sweep_alpha(&solver, &alphas, cond, cancel)?
                .into_iter()
                .zip(&alphas)
                .map(|(r, &alpha)| row(alpha, r))
                .collect()
        } else {
            alphas
                .par_iter()
                .map(|&alpha| {
                    let effort = Effort::new(cond, cancel);
                    row(alpha, solver.solve_viscous_effort(alpha, cond, &effort))
                })
                .collect()
        };

        let (t_max, xt_max, c_max) = airfoil.thickness_and_camber();
        Ok(Self {
            airfoil_name: airfoil.name.clone(),
            thickness_ratio: t_max,
            max_thickness_x: xt_max,
            camber_ratio: c_max,
            flap: airfoil.flap.map(|(f, _)| f),
            conditions: *cond,
            rows,
        })
    }

    /// Compute a parallel lift-coefficient (`Cl`) sweep (`cl_start..=cl_end` with `cl_step`).
    /// One row per target; see `PolarRow::target_reached` and `PolarRow::info` for targets
    /// that were not reached and points without a solution.
    pub fn sweep_cl(
        airfoil: &Airfoil,
        cond: &OperatingConditions,
        cl_start: f64,
        cl_end: f64,
        cl_step: f64,
    ) -> Result<Self> {
        Self::sweep_cl_impl(airfoil, cond, (cl_start, cl_end, cl_step), None)
    }

    /// `sweep_cl` with a cancellation flag (see `sweep_alpha_cancellable`).
    pub fn sweep_cl_cancellable(
        airfoil: &Airfoil,
        cond: &OperatingConditions,
        cl_start: f64,
        cl_end: f64,
        cl_step: f64,
        cancel: &AtomicBool,
    ) -> Result<Self> {
        Self::sweep_cl_impl(airfoil, cond, (cl_start, cl_end, cl_step), Some(cancel))
    }

    fn sweep_cl_impl(
        airfoil: &Airfoil,
        cond: &OperatingConditions,
        (cl_start, cl_end, cl_step): (f64, f64, f64),
        cancel: Option<&AtomicBool>,
    ) -> Result<Self> {
        cond.check()?;
        let solver = PanelSolver::new(airfoil.clone())?;
        let step = cl_step.abs().max(1e-3);
        let mut cls = Vec::new();
        let mut c = cl_start;
        while c <= cl_end + 1e-9 {
            cls.push(c);
            c += step;
        }

        let rows: Vec<PolarRow> = cls
            .par_iter()
            .map(|&target_cl| {
                let effort = Effort::new(cond, cancel);
                solver
                    .solve_viscous_cl_effort(target_cl, cond, &effort)
                    .map_or_else(
                        |_| PolarRow {
                            target_cl: Some(target_cl),
                            target_reached: Some(false),
                            ..PolarRow::failed(f64::NAN, cond)
                        },
                        |res| PolarRow::from(&res),
                    )
            })
            .collect();

        let (t_max, xt_max, c_max) = airfoil.thickness_and_camber();
        Ok(Self {
            airfoil_name: airfoil.name.clone(),
            thickness_ratio: t_max,
            max_thickness_x: xt_max,
            camber_ratio: c_max,
            flap: airfoil.flap.map(|(f, _)| f),
            conditions: *cond,
            rows,
        })
    }

    /// Format the polar in classic XFOIL / XFLR5 text table format (including optional `Ch`
    /// column), with the mode that produced the values and the status as last columns.
    pub fn to_xfoil_table(&self) -> String {
        let mut out = String::new();
        out.push_str(
            "  ------------------------------------------------------------------------\n",
        );
        out.push_str("         RustFoil         Version 0.1 (Clean-Room Eppler/XFOIL Hybrid)\n");
        out.push_str(
            "  ------------------------------------------------------------------------\n\n",
        );
        out.push_str(&format!(" Calculated polar for: {}\n\n", self.airfoil_name));

        let pt_num = match self.conditions.polar_type {
            PolarType::Type1 => 1,
            PolarType::Type2 => 2,
            PolarType::Type3 => 3,
        };
        let mode_str = match self.conditions.mode {
            SolverMode::HybridCoupled => "Hybrid Eppler/XFOIL VII Coupled",
            SolverMode::EpplerDirect => "Eppler Direct Integral BL",
            SolverMode::Inviscid => "Inviscid Panel Method",
            SolverMode::NewtonCoupled => "Simultaneous Newton VII Coupled",
        };
        out.push_str(&format!(
            " {} {} Reynolds number   {} Mach number   ({})\n\n",
            pt_num, pt_num, pt_num, mode_str
        ));
        out.push_str(&format!(
            " xtrf =   {:.3} (top)        {:.3} (bottom)\n",
            self.conditions.xtr_upper, self.conditions.xtr_lower
        ));
        out.push_str(&format!(
            " Mach = {:7.3}     Re = {:9.3} e 6     Ncrit = {:7.3}\n",
            self.conditions.mach,
            self.conditions.reynolds / 1e6,
            self.conditions.n_crit
        ));
        if let Some(f) = self.flap {
            out.push_str(&format!(
                " Flap = {:7.2} deg @ x/c = {:.3}, y/t = {:.2}\n",
                f.deflection_deg, f.hinge_x, f.hinge_y_frac
            ));
        }
        out.push('\n');

        let has_ch = self.rows.iter().any(|r| r.ch.is_some());
        if has_ch {
            out.push_str(
                "   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr  Top_Xsep Bot_Xsep   L/D       Ch     Mode     Status\n",
            );
            out.push_str(
                "  ------ -------- --------- --------- -------- -------- -------- -------- -------- -------- --------- -------- ----------------\n",
            );
        } else {
            out.push_str(
                "   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr  Top_Xsep Bot_Xsep   L/D    Mode     Status\n",
            );
            out.push_str(
                "  ------ -------- --------- --------- -------- -------- -------- -------- -------- -------- -------- ----------------\n",
            );
        }

        for r in &self.rows {
            if has_ch {
                out.push_str(&format!(
                    "  {:6.2} {:8.4} {:9.5} {:9.5} {:8.4} {:8.4} {:8.4} {:8.4} {:8.4} {:8.2} {:9.5} {:<8} {}\n",
                    r.alpha,
                    r.cl,
                    r.cd,
                    r.cdp,
                    r.cm,
                    r.top_xtr,
                    r.bot_xtr,
                    r.top_xsep,
                    r.bot_xsep,
                    r.l_over_d,
                    r.ch_or_default(),
                    mode_name(r.info.mode_used),
                    r.info.status
                ));
            } else {
                out.push_str(&format!(
                    "  {:6.2} {:8.4} {:9.5} {:9.5} {:8.4} {:8.4} {:8.4} {:8.4} {:8.4} {:8.2} {:<8} {}\n",
                    r.alpha,
                    r.cl,
                    r.cd,
                    r.cdp,
                    r.cm,
                    r.top_xtr,
                    r.bot_xtr,
                    r.top_xsep,
                    r.bot_xsep,
                    r.l_over_d,
                    mode_name(r.info.mode_used),
                    r.info.status
                ));
            }
        }
        out
    }

    /// Format the polar as CSV. Values that do not exist are empty (NaN for the
    /// coefficients of points without a solution).
    pub fn to_csv(&self) -> String {
        let mut out = String::from(
            "alpha,CL,CD,CDp,CDf,CM,Top_Xtr,Bot_Xtr,Top_Xsep,Bot_Xsep,L_D,Ch,Re_eff,Converged,Iterations,Mode,Stage,Attempt,Status,Last_Step,Total_Iterations,Target_CL,Target_Reached,Cp_min,Cp_crit,Mach_local_max,Mach_Status\n",
        );
        fn or_empty<T: std::fmt::Display>(v: Option<T>) -> String {
            v.map_or_else(String::new, |v| v.to_string())
        }
        for r in &self.rows {
            out.push_str(&format!(
                "{:.3},{:.5},{:.6},{:.6},{:.6},{:.5},{:.4},{:.4},{:.4},{:.4},{:.3},{:.6},{:.0},{},{},{},{},{},{},{:.2e},{},{},{},{:.4},{},{:.4},{}\n",
                r.alpha,
                r.cl,
                r.cd,
                r.cdp,
                r.cdf,
                r.cm,
                r.top_xtr,
                r.bot_xtr,
                r.top_xsep,
                r.bot_xsep,
                r.l_over_d,
                r.ch_or_default(),
                r.re_eff,
                r.converged,
                r.iterations,
                mode_name(r.info.mode_used),
                or_empty(r.info.stage),
                or_empty(r.info.attempt),
                r.info.status,
                r.info.last_step,
                r.info.total_iterations,
                or_empty(r.target_cl),
                or_empty(r.target_reached),
                r.mach_check.cp_min,
                or_empty(r.mach_check.cp_critical.map(|c| format!("{c:.4}"))),
                r.mach_check.mach_local_max,
                r.mach_check.status
            ));
        }
        out
    }
}
