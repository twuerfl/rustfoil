// SPDX-License-Identifier: MIT OR Apache-2.0

//! Aerodynamic coefficients and boundary-layer output of a converged Newton solution.

use super::*;
use crate::boundary_layer::{AeroPointResult, BlStation, OperatingConditions, PolarType};
use crate::compressibility::MACH_MAX;
use crate::status::SolutionInfo;
use crate::turbulent::{self, TurbState};

/// Aerodynamic coefficients and boundary-layer data of a converged Newton solution, with
/// the record `info` of how it was obtained.
#[allow(clippy::too_many_arguments)]
pub(super) fn result(
    coupled: &PanelSolver,
    alpha_deg: f64,
    cond: &OperatingConditions,
    re: f64,
    mach: f64,
    sol: &NewtonSolution,
    cl_inviscid: f64,
    info: SolutionInfo,
) -> AeroPointResult {
    let inv = coupled.build_solution(alpha_deg, mach, sol.gamma.clone());
    let pts = &coupled.airfoil.points;
    let cd = squire_young(sol);
    let [upper_bl, lower_bl] = surfaces(&coupled.airfoil, sol, cond.n_crit, re, alpha_deg, cd);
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
        converged: info.status.is_converged(),
        info,
        target_cl: None,
        target_reached: None,
        // The effective Mach number of type 2 polars is held at the limit at low lift
        mach_check: inv
            .mach_check
            .with_clamped_mach(cond.polar_type == PolarType::Type2 && mach >= MACH_MAX),
        upper_bl,
        lower_bl,
        cp: inv.cp,
        cp_x: pts.iter().map(|p| p.x).collect(),
        cp_y: pts.iter().map(|p| p.y).collect(),
    }
}

/// Drag (per unit length of the reference chord) from the wake end, Squire-Young.
pub(super) fn squire_young(sol: &NewtonSolution) -> f64 {
    let w = sol.wake.last().copied().unwrap_or(sol.nodes[0]);
    2.0 * w.theta * w.ue.max(0.0).powf(0.5 * (w.h() + 5.0))
}

/// Boundary-layer output of the upper and lower surface; `cd` (drag of the element) is
/// split between them in proportion to their trailing-edge momentum thickness. Friction
/// drag in units of the length scale of the coordinates.
pub(super) fn surfaces(
    airfoil: &Airfoil,
    sol: &NewtonSolution,
    n_crit: f64,
    re: f64,
    alpha_deg: f64,
    cd: f64,
) -> [SurfaceBoundaryLayer; 2] {
    let pts = &airfoil.points;
    let s_arc = &airfoil.s;
    let n = pts.len();
    let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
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
                n_amp: if turb { n_crit } else { nd.s1 },
                ctau: if turb { nd.s1 } else { 0.0 },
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
    [
        surface((0..=sol.stag_index).rev().collect(), true),
        surface((sol.stag_index + 1..n).collect(), false),
    ]
}

/// Skin-friction coefficient (based on the edge velocity) of a node.
pub(crate) fn skin_friction(nd: &Node, turbulent_node: bool, re: f64) -> f64 {
    if turbulent_node {
        let st = TurbState {
            theta: nd.theta,
            h: nd.h().max(1.05),
            ctau: nd.s1.max(1e-8),
            // The friction does not depend on it
            g_b: turbulent::LocusB {
                b: turbulent::GB,
                gain: 0.0,
            },
        };
        let cf = turbulent::closure(&st, re, nd.ue).cf;
        cf.max(ble::laminar_closure(nd.h(), re * nd.ue * nd.theta).1)
    } else {
        ble::laminar_closure(nd.h(), re * nd.ue * nd.theta).1
    }
}
