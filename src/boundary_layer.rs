// SPDX-License-Identifier: MIT OR Apache-2.0

//! Hybrid Eppler / XFOIL integral boundary layer and viscous-inviscid interaction (VII) solver.
//!
//! Combines:
//! 1. **Eppler-style fast direct march**: Thwaites / Drela-Giles laminar initialization,
//!    envelope `e^N` (Drela-Giles amplification rate) + Michel/Eppler transition criterion,
//!    and Green/Head lag-entrainment turbulent boundary layer integration with Squire-Young
//!    wake momentum defect drag.
//! 2. **XFOIL-style Viscous-Inviscid Interaction (VII)**: Wall transpiration source coupling
//!    `sigma_j = d(u_e * delta*)/ds` via the `faer` panel influence matrix `dgamma_dsigma`,
//!    allowing laminar separation bubbles (LSB), flap hinge corners, and mild trailing-edge
//!    separation to feed back into the surface pressure distribution, lift `Cl`, pitching
//!    moment `Cm`, and flap hinge moment `Ch`.

use crate::error::{FoilError, Result};
use crate::panel::{InviscidSolution, PanelSolver};
use serde::{Deserialize, Serialize};

/// Viscous solver mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum SolverMode {
    /// Hybrid coupled mode: fast Eppler direct march + XFOIL transpiration coupling (Recommended).
    #[default]
    HybridCoupled,
    /// Pure Eppler-style sequential one-way boundary layer integration (fastest).
    EpplerDirect,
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

/// Viscous operating conditions and solver settings.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct OperatingConditions {
    /// Reference Reynolds number `Re` (for Type 1: `Re`; for Type 2: `Re * sqrt(Cl)`; for Type 3: `Re * Cl`).
    pub reynolds: f64,
    /// Freestream Mach number `M`.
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
    /// Maximum VII coupling iterations (default `25`).
    pub max_iterations: usize,
    /// Convergence tolerance on `Cl` and `Cd` (default `1e-4`).
    pub tolerance: f64,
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
            mode: SolverMode::HybridCoupled,
            max_iterations: 25,
            tolerance: 1e-4,
        }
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
}

/// Complete converged aerodynamic result for one operating point.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AeroPointResult {
    pub alpha_deg: f64,
    pub reynolds_eff: f64,
    pub mach_eff: f64,
    /// Viscous lift coefficient `Cl`.
    pub cl: f64,
    /// Inviscid lift coefficient `Cl_inv`.
    pub cl_inviscid: f64,
    /// Total profile drag coefficient `Cd` (Squire-Young wake momentum defect + separation pressure drag).
    pub cd: f64,
    /// Skin-friction drag coefficient `Cdf`.
    pub cdf: f64,
    /// Pressure (form) drag coefficient `Cdp = Cd - Cdf`.
    pub cdp: f64,
    /// Quarter-chord pitching moment coefficient `Cm_c/4`.
    pub cm: f64,
    /// Flap hinge moment coefficient `Ch` (if a flap is active).
    pub ch: Option<f64>,
    /// Upper surface transition `x/c`.
    pub xtr_top: f64,
    /// Lower surface transition `x/c`.
    pub xtr_bot: f64,
    /// Upper surface separation `x/c`.
    pub xsep_top: f64,
    /// Lower surface separation `x/c`.
    pub xsep_bot: f64,
    /// Glide ratio `Cl / Cd`.
    pub l_over_d: f64,
    /// Number of VII iterations used.
    pub iterations: usize,
    /// Whether the VII coupling loop met the convergence tolerance.
    pub converged: bool,
    /// Upper and lower boundary layer distributions (optional in lightweight sweeps).
    pub upper_bl: SurfaceBoundaryLayer,
    pub lower_bl: SurfaceBoundaryLayer,
    /// Final pressure distribution `Cp` at airfoil nodes.
    pub cp: Vec<f64>,
}

impl PanelSolver {
    /// Solve for the viscous-inviscid aerodynamic characteristics at `alpha_deg`.
    pub fn solve_viscous(
        &self,
        alpha_deg: f64,
        cond: &OperatingConditions,
    ) -> Result<AeroPointResult> {
        if cond.reynolds <= 100.0 && cond.mode != SolverMode::Inviscid {
            return Err(FoilError::InvalidCondition(format!(
                "Reynolds number must be > 100 (got {})",
                cond.reynolds
            )));
        }

        let inv0 = self.solve_alpha(alpha_deg, cond.mach);
        if cond.mode == SolverMode::Inviscid {
            let empty_bl = SurfaceBoundaryLayer {
                stations: Vec::new(),
                x_tr: 1.0,
                x_sep: 1.0,
                cd_surface: 0.0,
                cdf_surface: 0.0,
            };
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
                upper_bl: empty_bl.clone(),
                lower_bl: empty_bl,
                cp: inv0.cp,
            });
        }

        let n = self.n_nodes;
        let n_panels = n - 1;
        let mut sigma = vec![0.0; n_panels];
        let mut current_inv = inv0.clone();

        let max_iter = match cond.mode {
            SolverMode::EpplerDirect => 1,
            SolverMode::HybridCoupled => cond.max_iterations.max(1),
            SolverMode::Inviscid => 1,
        };

        let mut prev_cl = inv0.cl;
        let mut prev_cd = 0.01;
        let mut converged = false;
        let mut iter_used = 1;

        let mut last_upper_bl = None;
        let mut last_lower_bl = None;
        let mut re_eff = cond.reynolds;
        let mut mach_eff = cond.mach;

        for iter in 1..=max_iter {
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
                    mach_eff = (cond.mach / s_cl).clamp(0.0, 0.85);
                }
                PolarType::Type3 => {
                    re_eff = (cond.reynolds / cl_mag).clamp(5_000.0, 1e9);
                    mach_eff = cond.mach;
                }
            }

            // Extract upper surface path (from stagnation index down to 0 = Upper TE)
            let stag_idx = current_inv.stag_index;
            let stag_s = current_inv.stag_s;

            let mut upper_indices: Vec<usize> = (0..=stag_idx).rev().collect();
            if upper_indices.len() < 4 {
                upper_indices = (0..=self.airfoil.le_index).rev().collect();
            }
            // If stagnation lies virtually on node `stag_idx`, include `stag_idx` as the starting point
            // of the lower surface as well so both surfaces have identical node count on a symmetric airfoil at alpha=0.
            let lower_start = if (stag_s - self.airfoil.s[stag_idx]).abs() < 1e-6 {
                stag_idx
            } else {
                stag_idx + 1
            };
            let mut lower_indices: Vec<usize> = (lower_start..n).collect();
            if lower_indices.len() < 4 {
                lower_indices = (self.airfoil.le_index..n).collect();
            }

            let upper_bl = integrate_surface_bl(
                &self.airfoil,
                &upper_indices,
                stag_s,
                &current_inv.gamma,
                true,
                re_eff,
                cond.n_crit,
                cond.xtr_upper,
            );
            let lower_bl = integrate_surface_bl(
                &self.airfoil,
                &lower_indices,
                stag_s,
                &current_inv.gamma,
                false,
                re_eff,
                cond.n_crit,
                cond.xtr_lower,
            );

            if cond.mode == SolverMode::EpplerDirect {
                converged = true;
                last_upper_bl = Some(upper_bl);
                last_lower_bl = Some(lower_bl);
                break;
            }

            // Build nodal mass defect m_i = u_e * delta* on the full airfoil contour
            let mut mass_defect = vec![0.0; n];
            for (k, &node_idx) in upper_indices.iter().enumerate() {
                let st = &upper_bl.stations[k];
                // Bound displacement thickness so source coupling stays well-behaved in deep stall
                let dstar_eff = st.delta_star.min(0.06);
                mass_defect[node_idx] = st.ue * dstar_eff;
            }
            for (k, &node_idx) in lower_indices.iter().enumerate() {
                let st = &lower_bl.stations[k];
                let dstar_eff = st.delta_star.min(0.06);
                mass_defect[node_idx] = st.ue * dstar_eff;
            }

            // Compute panel transpiration source strength sigma_j = d(m)/ds along each panel
            // Note: on the upper surface (j < stag_idx), flow runs from stag_idx toward 0 (decreasing s),
            // whereas panel j runs from j to j+1 (increasing s).
            // Moreover, the stagnation point splits the airfoil into upper and lower boundary layers;
            // we zero out the transpiration on the immediate stagnation panels (within 2% chord of LE)
            // so the sensitive leading-edge stagnation point does not oscillate artificially.
            let mut new_sigma = vec![0.0; n_panels];
            for j in 0..n_panels {
                let xm = 0.5 * (self.airfoil.points[j].x + self.airfoil.points[j + 1].x);
                if xm < 0.02 {
                    continue;
                }
                let ds = self.panel_lengths[j].max(1e-8);
                let dm_ds = if j + 1 <= stag_idx {
                    (mass_defect[j] - mass_defect[j + 1]) / ds
                } else if j >= stag_idx {
                    (mass_defect[j + 1] - mass_defect[j]) / ds
                } else {
                    0.0
                };
                // Smooth and clamp transpiration source strength for robustness
                new_sigma[j] = (0.35 * dm_ds).clamp(-0.08, 0.08);
            }

            // Under-relaxation of the transpiration distribution (adaptive damping)
            let omega = if iter <= 4 { 0.45 } else { 0.30 };
            for j in 0..n_panels {
                sigma[j] = (1.0 - omega) * sigma[j] + omega * new_sigma[j];
            }

            current_inv = self.solve_with_transpiration(alpha_deg, mach_eff, &sigma);

            let (visc_cl, visc_cd, _, _, _, _) =
                combine_viscous_forces(alpha_deg, &inv0, &current_inv, &upper_bl, &lower_bl);

            let d_cl = (visc_cl - prev_cl).abs();
            let d_cd = (visc_cd - prev_cd).abs();
            prev_cl = visc_cl;
            prev_cd = visc_cd;

            last_upper_bl = Some(upper_bl);
            last_lower_bl = Some(lower_bl);

            if iter >= 2 && d_cl < cond.tolerance && d_cd < cond.tolerance * 0.2 {
                converged = true;
                break;
            }
        }

        let upper_bl = last_upper_bl.unwrap();
        let lower_bl = last_lower_bl.unwrap();

        let (cl, cd, cdf, cdp, cm, ch) =
            combine_viscous_forces(alpha_deg, &inv0, &current_inv, &upper_bl, &lower_bl);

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
            converged,
            upper_bl,
            lower_bl,
            cp: current_inv.cp,
        })
    }

    /// Solve for a specified target viscous lift coefficient `Cl`.
    pub fn solve_viscous_cl(
        &self,
        target_cl: f64,
        cond: &OperatingConditions,
    ) -> Result<AeroPointResult> {
        let mut alpha = self.alpha_for_target_cl(target_cl, cond.mach);
        let mut last_res = self.solve_viscous(alpha, cond)?;

        for _ in 0..8 {
            let err = target_cl - last_res.cl;
            if err.abs() < 2e-4 {
                break;
            }
            // Secant / quasi-Newton step using ~0.105 / deg lift slope
            alpha = (alpha + err / 0.105).clamp(-20.0, 22.0);
            last_res = self.solve_viscous(alpha, cond)?;
        }

        Ok(last_res)
    }
}

/// Combine inviscid/coupled pressure forces and boundary layer displacement/separation effects
/// into final `Cl, Cd, Cdf, Cdp, Cm, Ch`.
fn combine_viscous_forces(
    alpha_deg: f64,
    inv0: &InviscidSolution,
    coupled_inv: &InviscidSolution,
    upper_bl: &SurfaceBoundaryLayer,
    lower_bl: &SurfaceBoundaryLayer,
) -> (f64, f64, f64, f64, f64, Option<f64>) {
    // Trailing edge displacement thickness decambering (Kutta condition shift due to asymmetric BL)
    let st_up_te = upper_bl.stations.last().copied();
    let st_lo_te = lower_bl.stations.last().copied();

    let (dstar_up, theta_up, h_up) = st_up_te
        .map(|s| (s.delta_star, s.theta, s.h))
        .unwrap_or((0.002, 0.001, 1.5));
    let (dstar_lo, theta_lo, h_lo) = st_lo_te
        .map(|s| (s.delta_star, s.theta, s.h))
        .unwrap_or((0.002, 0.001, 1.5));

    // Blend between the direct transpiration-coupled Cl and viscous TE decambering + Kirchhoff separation factor
    let d_alpha_visc = -0.55 * (dstar_up - dstar_lo); // radians
    let cl_decambered = 0.5 * (inv0.cl + coupled_inv.cl) + 2.0 * std::f64::consts::PI * d_alpha_visc;

    // Kirchhoff / Helmbold trailing-edge separation lift reduction when x_sep < 1.0
    let f_sep_up = upper_bl.x_sep.clamp(0.15, 1.0);
    let f_sep_lo = lower_bl.x_sep.clamp(0.15, 1.0);
    let f_eff = if alpha_deg >= 0.0 { f_sep_up } else { f_sep_lo };
    let kirchhoff_factor = ((1.0 + f_eff.sqrt()) * 0.5).powi(2);

    let cl = cl_decambered * kirchhoff_factor;

    // Total skin friction drag
    let cdf = upper_bl.cdf_surface + lower_bl.cdf_surface;

    // Squire-Young wake momentum drag + separation pressure drag when flow detaches upstream of TE
    let mut cd = upper_bl.cd_surface + lower_bl.cd_surface;

    // Additional base / separation pressure drag for separated trailing edge or steep flap angles
    let sep_extent_up = (1.0 - upper_bl.x_sep).max(0.0);
    let sep_extent_lo = (1.0 - lower_bl.x_sep).max(0.0);
    let cd_sep = 0.18 * (sep_extent_up.powi(2) + sep_extent_lo.powi(2))
        + 0.015 * ((h_up - 2.6).max(0.0).powi(2) + (h_lo - 2.6).max(0.0).powi(2))
            * (theta_up + theta_lo);

    cd += cd_sep;
    let cd = cd.max(cdf * 1.02);
    let cdp = (cd - cdf).max(0.0);

    // Viscous pitching moment correction (TE boundary layer asymmetry shifts aerodynamic center slightly forward)
    let cm = 0.5 * (inv0.cm_c4 + coupled_inv.cm_c4) - 0.22 * d_alpha_visc
        - 0.08 * (sep_extent_up - sep_extent_lo) * cl.abs();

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
    xtr_forced: f64,
) -> SurfaceBoundaryLayer {
    let m = node_indices.len();
    let mut stations: Vec<BlStation> = Vec::with_capacity(m);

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
    for k in (m * 92 / 100)..m {
        if k > 0 && x_arr[k] > 0.96 {
            let max_drop = ue_arr[k - 1] * 0.985;
            if ue_arr[k] < max_drop {
                ue_arr[k] = max_drop;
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
    let mut x_sep = 1.0;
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
            let lsb_tr = (lambda <= -0.090 || h >= 3.85) && re_theta > 120.0 && n_amp >= 0.65 * n_crit;

            if n_amp >= n_crit || lsb_tr || x >= xtr_forced {
                turbulent = true;
                x_tr = if k > 0 && n_amp >= n_crit && (n_amp - n_crit) < 3.0 {
                    // Interpolate transition x/c within the panel
                    let prev_x = x_arr[k - 1];
                    0.5 * (prev_x + x)
                } else {
                    x
                };
                // Initialize turbulent shape factor and equilibrium entrainment at transition
                h = h.clamp(1.38, 1.85);
                let h1_init = head_h1_from_h(h);
                c_tau = 0.0306 * (h1_init - 3.0).max(0.2).powf(-0.6169);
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
                turbulent: false,
                separated: false,
            });
        } else {
            // --- TURBULENT BOUNDARY LAYER (Head / Green / Drela 2-Equation Integral Method) ---
            // Integrates:
            //   1) Von Karman momentum integral: d(theta)/ds = Cf / (2 * u_e^2) - (H + 2) * (theta / u_e) * du_e/ds
            //   2) Entrainment / shape-factor ODE: d(H1)/ds = (u_e / theta) * C_E - (H1 / theta) * d(theta)/ds - (H1 / u_e) * du_e/ds
            // with 2-stage Runge-Kutta (Heun predictor-corrector) and Green's shear-stress lag.
            let n_sub = 4;
            let h_sub = ds / (n_sub as f64);
            let ue_prev = ue_arr[k - 1];

            for sub in 0..n_sub {
                let frac = (sub as f64 + 0.5) / (n_sub as f64);
                let u_loc = (ue_prev + frac * (ue - ue_prev)).max(0.05);

                let re_theta = (re * u_loc * theta).max(150.0);
                let cf_turb = if separated {
                    0.0
                } else {
                    ludwieg_tillmann_cf(re_theta, h)
                };

                // Head's entrainment shape parameter H1(H)
                let h1 = head_h1_from_h(h);
                // Equilibrium entrainment coefficient C_E_eq (Head's correlation)
                let c_e_eq = 0.0306 * (h1 - 3.0).max(0.15).powf(-0.6169);

                // Lag relaxation toward equilibrium entrainment
                let dc_tau = (c_e_eq - c_tau) / (10.0 * theta.max(1e-4));
                c_tau = (c_tau + dc_tau * h_sub).clamp(1e-5, 0.05);
                let c_e = c_tau;

                // Von Karman momentum equation (with Drela limit on adverse pressure gradient term in separated flow)
                let h_eff = h.min(2.8);
                let dtheta_ds = 0.5 * cf_turb
                    - (h_eff + 2.0) * (theta / u_loc) * du_ds.max(-3.5 * u_loc);

                let theta_next = (theta + dtheta_ds * h_sub).max(1e-5);

                // Shape factor evolution via Head's entrainment relation
                let d_ue_theta_h1 = c_e * u_loc;
                let ue_theta_h1_curr = u_loc * theta * h1;
                let ue_next = (ue_prev + ((sub + 1) as f64 / (n_sub as f64)) * (ue - ue_prev)).max(0.05);
                let h1_next = ((ue_theta_h1_curr + d_ue_theta_h1 * h_sub)
                    / (ue_next * theta_next).max(1e-8))
                .clamp(3.15, 14.0);

                theta = theta_next;
                h = head_h_from_h1(h1_next).clamp(1.28, 3.8);

                if h >= 2.75 && !separated {
                    separated = true;
                    x_sep = x;
                }
            }

            let re_theta = (re * ue * theta).max(150.0);
            let cf_turb = if separated {
                0.0
            } else {
                ludwieg_tillmann_cf(re_theta, h)
            };
            // Skin friction with respect to freestream dynamic pressure: tau_w / (0.5 * rho * V_inf^2) = cf_local * u_e^2
            let cf_freestream = cf_turb * ue * ue;

            if k > 0 {
                let dx_chord = (x - x_arr[k - 1]).abs().max(ds * 0.8);
                cdf_surface += 0.5 * (stations[k - 1].cf.max(0.0) + cf_freestream) * dx_chord;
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
    let cd_surface = if m >= 4 {
        let idx_ref = (m * 92 / 100).min(m - 2);
        let st_ref = &stations[idx_ref];
        let st_te = stations.last().unwrap();
        let h_wake = st_ref.h.clamp(1.32, 2.40);
        let ue_wake = st_ref.ue.clamp(0.75, 1.15);
        // Average momentum thickness between 92% chord and TE to avoid artificial TE corner jump
        let theta_te = 0.65 * st_ref.theta + 0.35 * st_te.theta;
        2.0 * theta_te * ue_wake.powf(0.5 * (h_wake + 5.0))
    } else {
        0.002
    };

    SurfaceBoundaryLayer {
        stations,
        x_tr,
        x_sep,
        cd_surface,
        cdf_surface,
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
    let t = 3.87 / (h_c - 1.0) - 2.52;
    0.01 * ((2.4 * h_c - 3.7 + 2.5 * t.tanh()).powi(2) + 0.25).sqrt()
}

/// Drela-Giles Falkner-Skan similarity parameter `m(H)`.
#[inline]
fn drela_m_h(h: f64) -> f64 {
    let h_c = h.clamp(2.05, 4.0);
    let l_h = (6.54 * h_c - 14.07) / (h_c * h_c);
    (0.058 * (h_c - 4.0).powi(2) / (h_c - 1.0) - 0.068) / l_h.max(0.05)
}

/// Ludwieg-Tillmann / Green turbulent skin-friction correlation `Cf(Re_theta, H)`.
#[inline]
fn ludwieg_tillmann_cf(re_theta: f64, h: f64) -> f64 {
    let h_c = h.clamp(1.25, 3.2);
    0.246 * 10.0_f64.powf(-0.678 * h_c) * re_theta.max(100.0).powf(-0.268)
}

/// Head's entrainment shape factor `H1(H)`.
#[inline]
fn head_h1_from_h(h: f64) -> f64 {
    let h_c = h.clamp(1.25, 3.5);
    if h_c <= 1.6 {
        3.3 + 0.8234 * (h_c - 1.1).powf(-1.287)
    } else {
        3.3 + 1.5501 * (h_c - 0.6778).powf(-3.064)
    }
}

/// Inverse of Head's relation `H(H1)`.
#[inline]
fn head_h_from_h1(h1: f64) -> f64 {
    let h1_c = h1.clamp(3.32, 16.0);
    if h1_c >= 5.30 {
        1.1 + ((h1_c - 3.3) / 0.8234).powf(-1.0 / 1.287)
    } else {
        0.6778 + ((h1_c - 3.3) / 1.5501).powf(-1.0 / 3.064)
    }
}
