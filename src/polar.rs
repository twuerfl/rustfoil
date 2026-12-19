// SPDX-License-Identifier: MIT OR Apache-2.0

//! Polar sweep computation (alpha sweeps, Cl sweeps, flap deflection polars)
//! and export to XFOIL-compatible text tables, CSV, and JSON.

use crate::airfoil::{Airfoil, FlapSpec};
use crate::boundary_layer::{AeroPointResult, OperatingConditions, PolarType, SolverMode};
use crate::error::Result;
use crate::panel::PanelSolver;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// A single row in a computed airfoil polar.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PolarRow {
    pub alpha: f64,
    pub cl: f64,
    pub cd: f64,
    pub cdp: f64,
    pub cdf: f64,
    pub cm: f64,
    pub top_xtr: f64,
    pub bot_xtr: f64,
    pub top_xsep: f64,
    pub bot_xsep: f64,
    pub l_over_d: f64,
    pub ch: Option<f64>,
    pub re_eff: f64,
    pub converged: bool,
    pub iterations: usize,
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
        }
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
    pub fn sweep_alpha(
        airfoil: &Airfoil,
        cond: &OperatingConditions,
        alpha_start: f64,
        alpha_end: f64,
        alpha_step: f64,
    ) -> Result<Self> {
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

        let rows: Vec<PolarRow> = if cond.mode == SolverMode::NewtonCoupled {
            // Continuation from point to point (sequential in each direction)
            crate::newton::sweep_alpha(&solver, &alphas, cond)?
                .into_iter()
                .filter_map(|r| r.ok().map(|res| PolarRow::from(&res)))
                .collect()
        } else {
            alphas
                .par_iter()
                .filter_map(|&alpha| {
                    solver
                        .solve_viscous(alpha, cond)
                        .ok()
                        .map(|res| PolarRow::from(&res))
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
    pub fn sweep_cl(
        airfoil: &Airfoil,
        cond: &OperatingConditions,
        cl_start: f64,
        cl_end: f64,
        cl_step: f64,
    ) -> Result<Self> {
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
            .filter_map(|&target_cl| {
                solver
                    .solve_viscous_cl(target_cl, cond)
                    .ok()
                    .map(|res| PolarRow::from(&res))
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

    /// Format the polar in classic XFOIL / XFLR5 text table format (including optional `Ch` column).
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
                "   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr  Top_Xsep Bot_Xsep   L/D       Ch\n",
            );
            out.push_str(
                "  ------ -------- --------- --------- -------- -------- -------- -------- -------- -------- ---------\n",
            );
        } else {
            out.push_str(
                "   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr  Top_Xsep Bot_Xsep   L/D\n",
            );
            out.push_str(
                "  ------ -------- --------- --------- -------- -------- -------- -------- -------- --------\n",
            );
        }

        for r in &self.rows {
            if has_ch {
                out.push_str(&format!(
                    "  {:6.2} {:8.4} {:9.5} {:9.5} {:8.4} {:8.4} {:8.4} {:8.4} {:8.4} {:8.2} {:9.5}\n",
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
                    r.ch.unwrap_or(0.0)
                ));
            } else {
                out.push_str(&format!(
                    "  {:6.2} {:8.4} {:9.5} {:9.5} {:8.4} {:8.4} {:8.4} {:8.4} {:8.4} {:8.2}\n",
                    r.alpha,
                    r.cl,
                    r.cd,
                    r.cdp,
                    r.cm,
                    r.top_xtr,
                    r.bot_xtr,
                    r.top_xsep,
                    r.bot_xsep,
                    r.l_over_d
                ));
            }
        }
        out
    }

    /// Format the polar as CSV.
    pub fn to_csv(&self) -> String {
        let mut out = String::from(
            "alpha,CL,CD,CDp,CDf,CM,Top_Xtr,Bot_Xtr,Top_Xsep,Bot_Xsep,L_D,Ch,Re_eff,Converged,Iterations\n",
        );
        for r in &self.rows {
            out.push_str(&format!(
                "{:.3},{:.5},{:.6},{:.6},{:.6},{:.5},{:.4},{:.4},{:.4},{:.4},{:.3},{:.6},{:.0},{},{}\n",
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
                r.ch.unwrap_or(0.0),
                r.re_eff,
                r.converged,
                r.iterations
            ));
        }
        out
    }
}
