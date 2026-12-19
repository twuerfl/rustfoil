// SPDX-License-Identifier: MIT OR Apache-2.0

//! Linear-vortex and source streamfunction panel method with Kutta condition,
//! trailing-edge gap closure, Karman-Tsien compressibility correction, flap
//! hinge moment calculation, and viscous-inviscid interaction matrix `B_ij`
//! powered by `faer`.

use crate::airfoil::{Airfoil, Point2D};
use crate::error::Result;
use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Precomputed aerodynamic influence matrices for an `Airfoil` geometry.
#[derive(Debug, Clone)]
pub struct PanelSolver {
    pub airfoil: Airfoil,
    /// Number of surface nodes `N`.
    pub n_nodes: usize,
    /// Fundamental inviscid solution `gamma_0` for `alpha = 0 deg` (u_inf = 1, v_inf = 0).
    pub gamma_0: Vec<f64>,
    /// Fundamental inviscid solution `gamma_90` for `alpha = 90 deg` (u_inf = 0, v_inf = 1).
    pub gamma_90: Vec<f64>,
    /// Viscous source-to-vorticity influence matrix `d_gamma[i] / d_sigma[j]` (`N x N_panels`).
    /// Used in the coupled VII (XFOIL-style) solver to update edge velocity `u_e`
    /// when the wall transpiration `sigma = d(u_e * delta*)/ds` changes.
    pub dgamma_dsigma: Mat<f64>,
    /// Outward unit normals at each node.
    pub node_normals: Vec<Point2D>,
    /// Tangential unit vectors along increasing `s` at each node.
    pub node_tangents: Vec<Point2D>,
    /// Panel lengths `ds_j` (`N - 1`).
    pub panel_lengths: Vec<f64>,
}

/// Solution of the panel method at a specific angle of attack and Mach number.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct InviscidSolution {
    pub alpha_deg: f64,
    pub mach: f64,
    /// Tangential edge velocity `u_e / V_inf` at each surface node (positive in contour direction
    /// Upper TE -> LE -> Lower TE; negative on upper surface when marching from stagnation).
    pub gamma: Vec<f64>,
    /// Pressure coefficient `Cp` at each surface node (with Karman-Tsien correction if M > 0).
    pub cp: Vec<f64>,
    /// Arc-length `s` of the front stagnation point.
    pub stag_s: f64,
    /// Index of the node immediately before the stagnation point.
    pub stag_index: usize,
    /// Inviscid lift coefficient `Cl`.
    pub cl: f64,
    /// Inviscid quarter-chord pitching moment coefficient `Cm_c/4`.
    pub cm_c4: f64,
    /// Inviscid flap hinge moment coefficient `Ch` (if a flap is defined on the airfoil).
    pub ch: Option<f64>,
}

impl PanelSolver {
    /// Construct and factorize the streamfunction linear-vortex panel system for `airfoil` using `faer`.
    pub fn new(airfoil: Airfoil) -> Result<Self> {
        let n = airfoil.points.len();
        let n_panels = n - 1;
        let sys_dim = n + 1; // N node vortex strengths gamma_0..gamma_{N-1} + streamfunction Psi_0

        let mut panel_lengths = vec![0.0; n_panels];
        let mut panel_tangents = vec![Point2D::new(1.0, 0.0); n_panels];
        let mut panel_normals = vec![Point2D::new(0.0, 1.0); n_panels];

        for j in 0..n_panels {
            let p1 = airfoil.points[j];
            let p2 = airfoil.points[j + 1];
            let dx = p2.x - p1.x;
            let dy = p2.y - p1.y;
            let ds = dx.hypot(dy).max(1e-12);
            panel_lengths[j] = ds;
            panel_tangents[j] = Point2D::new(dx / ds, dy / ds);
            // Since contour runs CCW (Upper TE -> LE -> Lower TE), outward normal is (dy/ds, -dx/ds)
            panel_normals[j] = Point2D::new(dy / ds, -dx / ds);
        }

        let mut node_normals = vec![Point2D::new(0.0, 1.0); n];
        let mut node_tangents = vec![Point2D::new(1.0, 0.0); n];
        node_normals[0] = panel_normals[0];
        node_tangents[0] = panel_tangents[0];
        node_normals[n - 1] = panel_normals[n_panels - 1];
        node_tangents[n - 1] = panel_tangents[n_panels - 1];
        for i in 1..(n - 1) {
            let nx = 0.5 * (panel_normals[i - 1].x + panel_normals[i].x);
            let ny = 0.5 * (panel_normals[i - 1].y + panel_normals[i].y);
            let norm = nx.hypot(ny).max(1e-12);
            node_normals[i] = Point2D::new(nx / norm, ny / norm);
            node_tangents[i] = Point2D::new(ny / norm, -nx / norm);
        }

        // System matrix A (sys_dim x sys_dim) and source RHS matrix B_rhs (sys_dim x n_panels)
        let mut a_mat = Mat::<f64>::zeros(sys_dim, sys_dim);
        let mut b_rhs = Mat::<f64>::zeros(sys_dim, n_panels);

        for i in 0..n {
            let pi = airfoil.points[i];
            // Source streamfunction \Psi_sigma = +1/(2*pi) \int_0^{s_len} \arctan2(...)
            // In our system A * gamma - Psi_0 = rhs, an outward source \sigma > 0 adds +psi_sigma on the RHS:
            for j in 0..n_panels {
                let p1 = airfoil.points[j];
                let p2 = airfoil.points[j + 1];
                let (psi_g1, psi_g2, psi_sigma) =
                    panel_streamfunction_influence(pi, p1, p2, i == j, i == j + 1);
                a_mat[(i, j)] += psi_g1;
                a_mat[(i, j + 1)] += psi_g2;
                b_rhs[(i, j)] = psi_sigma;
            }

            // Trailing edge panel (from N-1 to 0) if TE has finite thickness gap
            let p_te_lo = airfoil.points[n - 1];
            let p_te_up = airfoil.points[0];
            let te_gap = p_te_lo.dist(p_te_up);
            if te_gap > 1e-7 {
                // Unit tangent vectors pointing downstream along upper and lower TE panels
                let tx_up = -panel_tangents[0].x;
                let ty_up = -panel_tangents[0].y;
                let tx_lo = panel_tangents[n_panels - 1].x;
                let ty_lo = panel_tangents[n_panels - 1].y;
                let bx = tx_up + tx_lo;
                let by = ty_up + ty_lo;
                let b_norm = bx.hypot(by).max(1e-12);
                let t_bis = Point2D::new(bx / b_norm, by / b_norm);

                let sx_te = (p_te_up.x - p_te_lo.x) / te_gap;
                let sy_te = (p_te_up.y - p_te_lo.y) / te_gap;
                // Outward normal of TE panel (from lower TE N-1 to upper TE 0) is (sy_te, -sx_te).
                // Dot product of TE outward normal with wake bisector t_bis:
                let scs = sy_te * t_bis.x - sx_te * t_bis.y;
                // Tangential component of wake bisector along TE panel:
                let sds = sx_te * t_bis.x + sy_te * t_bis.y;

                let (g1, g2, psi_src_te) =
                    panel_streamfunction_influence(pi, p_te_lo, p_te_up, i == n - 1, i == 0);
                let psi_vort_te = g1 + g2;
                a_mat[(i, 0)] += -0.5 * scs * psi_src_te - 0.5 * sds * psi_vort_te;
                a_mat[(i, n - 1)] += 0.5 * scs * psi_src_te + 0.5 * sds * psi_vort_te;
            }

            // Unknown internal streamfunction -Psi_0
            a_mat[(i, n)] = -1.0;
        }

        // Kutta condition at trailing edge: gamma_0 + gamma_{N-1} = 0
        a_mat[(n, 0)] = 1.0;
        a_mat[(n, n - 1)] = 1.0;

        // Avoid poorly conditioned interior rows near a very sharp trailing edge:
        // Replace row N-1 with a smooth third-difference condition on gamma near the lower TE
        // AND only when the TE is nearly closed; otherwise use exact collocation.
        let sharp_te = airfoil.points[n - 1].dist(airfoil.points[0]) < 1e-4 && n >= 6;
        if sharp_te {
            for j in 0..sys_dim {
                a_mat[(n - 1, j)] = 0.0;
            }
            for j in 0..n_panels {
                b_rhs[(n - 1, j)] = 0.0;
            }
            a_mat[(n - 1, n - 1)] = 1.0;
            a_mat[(n - 1, n - 2)] = -2.0;
            a_mat[(n - 1, n - 3)] = 1.0;
        }

        let lu = PartialPivLu::new(a_mat.as_ref());

        let mut rhs_0_90 = Mat::<f64>::zeros(sys_dim, 2);
        for i in 0..n {
            if sharp_te && i == n - 1 {
                rhs_0_90[(i, 0)] = 0.0;
                rhs_0_90[(i, 1)] = 0.0;
            } else {
                rhs_0_90[(i, 0)] = airfoil.points[i].y;
                rhs_0_90[(i, 1)] = -airfoil.points[i].x;
            }
        }
        let sol_0_90 = lu.solve(&rhs_0_90);

        let gamma_0: Vec<f64> = (0..n).map(|i| sol_0_90[(i, 0)]).collect();
        let gamma_90: Vec<f64> = (0..n).map(|i| sol_0_90[(i, 1)]).collect();

        // Solve for all viscous source influence columns at once using faer's multi-RHS LU solve
        let dsol = lu.solve(&b_rhs);
        let dgamma_dsigma = Mat::from_fn(n, n_panels, |i, j| dsol[(i, j)]);

        Ok(Self {
            airfoil,
            n_nodes: n,
            gamma_0,
            gamma_90,
            dgamma_dsigma,
            node_normals,
            node_tangents,
            panel_lengths,
        })
    }

    /// Evaluate the inviscid flow at a given angle of attack `alpha_deg` and Mach number.
    pub fn solve_alpha(&self, alpha_deg: f64, mach: f64) -> InviscidSolution {
        let alpha_rad = alpha_deg.to_radians();
        let (sin_a, cos_a) = alpha_rad.sin_cos();

        let mut gamma = vec![0.0; self.n_nodes];
        for i in 0..self.n_nodes {
            gamma[i] = cos_a * self.gamma_0[i] + sin_a * self.gamma_90[i];
        }

        self.build_solution(alpha_deg, mach, gamma)
    }

    /// Evaluate the flow with an additional wall transpiration source distribution `sigma`
    /// (`N - 1` panel source strengths `d(u_e * delta*)/ds`).
    pub fn solve_with_transpiration(
        &self,
        alpha_deg: f64,
        mach: f64,
        sigma: &[f64],
    ) -> InviscidSolution {
        let alpha_rad = alpha_deg.to_radians();
        let (sin_a, cos_a) = alpha_rad.sin_cos();

        let mut gamma = vec![0.0; self.n_nodes];
        for i in 0..self.n_nodes {
            let mut g = cos_a * self.gamma_0[i] + sin_a * self.gamma_90[i];
            for (j, &sig_j) in sigma.iter().enumerate() {
                g += self.dgamma_dsigma[(i, j)] * sig_j;
            }
            gamma[i] = g;
        }

        self.build_solution(alpha_deg, mach, gamma)
    }

    /// Find the angle of attack `alpha_deg` that achieves a target inviscid `Cl`.
    pub fn alpha_for_target_cl(&self, target_cl: f64, mach: f64) -> f64 {
        let sol0 = self.solve_alpha(0.0, mach);
        let sol5 = self.solve_alpha(5.0, mach);
        let dcl_da = ((sol5.cl - sol0.cl) / 5.0).max(0.05);
        let mut alpha = (target_cl - sol0.cl) / dcl_da;

        for _ in 0..6 {
            let sol = self.solve_alpha(alpha, mach);
            let err = target_cl - sol.cl;
            if err.abs() < 1e-6 {
                break;
            }
            alpha += err / dcl_da;
        }
        alpha
    }

    /// Construct pressure coefficients, stagnation point, Cl, Cm_c/4, and flap Ch from `gamma`.
    pub fn build_solution(
        &self,
        alpha_deg: f64,
        mach: f64,
        gamma: Vec<f64>,
    ) -> InviscidSolution {
        let n = self.n_nodes;
        let m_clamped = mach.clamp(0.0, 0.85);
        let beta = (1.0 - m_clamped * m_clamped).sqrt();
        let kt_factor = 0.5 * m_clamped * m_clamped / (1.0 + beta);

        let mut cp = vec![0.0; n];
        for i in 0..n {
            let cp_inc = 1.0 - gamma[i] * gamma[i];
            // Karman-Tsien compressibility correction
            cp[i] = if m_clamped > 1e-4 {
                cp_inc / (beta + kt_factor * cp_inc).max(0.15)
            } else {
                cp_inc
            };
        }

        // Locate front stagnation point where gamma changes sign from negative (upper) to positive (lower)
        let mut stag_index = self.airfoil.le_index;
        let mut stag_s = self.airfoil.le_s;
        let search_start = self.airfoil.le_index.saturating_sub(n / 4).max(1);
        let search_end = (self.airfoil.le_index + n / 4).min(n - 2);

        for i in search_start..=search_end {
            if gamma[i].abs() <= 1e-9 {
                stag_index = i;
                stag_s = self.airfoil.s[i];
                break;
            } else if gamma[i] < 0.0 && gamma[i + 1] >= -1e-9 {
                if gamma[i + 1].abs() <= 1e-9 {
                    stag_index = i + 1;
                    stag_s = self.airfoil.s[i + 1];
                } else {
                    let dg = gamma[i + 1] - gamma[i];
                    let frac = (-gamma[i] / dg).clamp(0.0, 1.0);
                    stag_s =
                        self.airfoil.s[i] + frac * (self.airfoil.s[i + 1] - self.airfoil.s[i]);
                    stag_index = i;
                }
                break;
            }
        }

        // Integrate surface pressure for Cl, Cm_c/4, and optional flap hinge moment Ch
        let alpha_rad = alpha_deg.to_radians();
        let (sin_a, cos_a) = alpha_rad.sin_cos();

        let mut cx = 0.0;
        let mut cy = 0.0;
        let mut cm_c4 = 0.0;
        let mut hm_flap = 0.0;

        for j in 0..(n - 1) {
            let p1 = self.airfoil.points[j];
            let p2 = self.airfoil.points[j + 1];
            let dx = p2.x - p1.x;
            let dy = p2.y - p1.y;
            let xm = 0.5 * (p1.x + p2.x);
            let ym = 0.5 * (p1.y + p2.y);
            let cp_m = 0.5 * (cp[j] + cp[j + 1]);

            // Pressure force dF = -Cp * n_out * ds = -Cp * (dy, -dx)
            let dfx = -cp_m * dy;
            let dfy = cp_m * dx;

            cx += dfx;
            cy += dfy;
            // Pitching moment about quarter-chord (0.25, 0.0), nose-up positive:
            cm_c4 -= (xm - 0.25) * dfy - ym * dfx;

            if let Some((spec, hinge)) = self.airfoil.flap
                && xm >= spec.hinge_x
            {
                hm_flap -= (xm - hinge.x) * dfy - (ym - hinge.y) * dfx;
            }
        }

        let cl = cy * cos_a - cx * sin_a;
        let ch = self.airfoil.flap.map(|(spec, _)| {
            let c_flap = (1.0 - spec.hinge_x).max(0.05);
            hm_flap / (c_flap * c_flap)
        });

        InviscidSolution {
            alpha_deg,
            mach,
            gamma,
            cp,
            stag_s,
            stag_index,
            cl,
            cm_c4,
            ch,
        }
    }
}

/// Compute streamfunction influence at collocation point `p` from a flat panel `p1 -> p2`
/// with linear vorticity `gamma(s)` (nodal values `gamma_1`, `gamma_2`) and constant source `sigma`.
///
/// Returns `(psi_gamma1, psi_gamma2, psi_sigma)`.
fn panel_streamfunction_influence(
    p: Point2D,
    p1: Point2D,
    p2: Point2D,
    is_node1: bool,
    is_node2: bool,
) -> (f64, f64, f64) {
    let dx = p2.x - p1.x;
    let dy = p2.y - p1.y;
    let s_len = dx.hypot(dy).max(1e-14);
    let sx = dx / s_len;
    let sy = dy / s_len;

    // Local panel coordinates:
    // Let xi in [0, s_len] be distance along panel from p1 to p2.
    // Let (xp, yp) be coordinates of field point p in the panel frame:
    //   xp = (p - p1) . t_panel
    //   yp = (p - p1) . n_inward = -(p - p1) . n_outward
    let rx = p.x - p1.x;
    let ry = p.y - p1.y;
    let xp = rx * sx + ry * sy;
    let yp = -rx * sy + ry * sx; // inward normal coordinate

    let d1 = xp; // xp - 0
    let d2 = xp - s_len; // xp - s_len

    let r1_sq = d1 * d1 + yp * yp;
    let r2_sq = d2 * d2 + yp * yp;

    let ln_r1 = if is_node1 || r1_sq < 1e-24 {
        0.0
    } else {
        0.5 * r1_sq.ln()
    };
    let ln_r2 = if is_node2 || r2_sq < 1e-24 {
        0.0
    } else {
        0.5 * r2_sq.ln()
    };

    let theta1 = if is_node1 || r1_sq < 1e-24 {
        0.0
    } else {
        yp.atan2(-d1)
    };
    let theta2 = if is_node2 || r2_sq < 1e-24 {
        0.0
    } else {
        yp.atan2(-d2)
    };

    // Exact integrals over xi in [0, s_len]:
    // Let u = xi - xp, so u in [-d1, -d2] where d1 = xp, d2 = xp - s_len.
    // Since \int ln(sqrt(u^2 + yp^2)) du = u * ln(r) - u + yp * atan2(u, yp),
    // and atan2(u, yp) + atan2(yp, u) = pi/2 (so differences of atan2(u, yp) equal differences of -atan2(yp, u)),
    // evaluating from u = -d1 to u = -d2 gives:
    //   I0 = \int_0^{s_len} ln(r) d\xi
    //      = d1 * ln(r1) - d2 * ln(r2) - s_len + yp * (atan2(yp, -d1) - atan2(yp, -d2))
    //   I1 = \int_0^{s_len} (\xi - xp) * ln(r) d\xi
    //      = 0.5 * (r2_sq * ln(r2) - r1_sq * ln(r1)) - 0.25 * (d2^2 - d1^2)
    //   \int_0^{s_len} \xi * ln(r) d\xi = xp * I0 + I1
    let i0 = d1 * ln_r1 - d2 * ln_r2 - s_len + yp * (theta1 - theta2);
    let i1 = 0.5 * (r2_sq * ln_r2 - r1_sq * ln_r1) - 0.25 * (d2 * d2 - d1 * d1);
    let i_xi = xp * i0 + i1;

    // Since \Psi_vortex = +1/(2*pi) \int_0^{s_len} \gamma(\xi) \ln(1/r) d\xi = -1/(2*pi) \int_0^{s_len} \gamma(\xi) \ln(r) d\xi
    // for a clockwise vortex (as in standard airfoil coordinates where s runs from Lower TE -> LE -> Upper TE),
    // whereas here our contour runs CCW (Upper TE -> LE -> Lower TE) and \gamma_i is the tangential velocity u_e
    // in the +s direction (so \gamma < 0 on upper surface and \gamma > 0 on lower surface, meaning a positive lift
    // circulation corresponds to \oint \gamma ds < 0!).
    // Therefore, \Psi_vortex = +1/(2*pi) \int_0^{s_len} \gamma(\xi) \ln(r) d\xi:
    let inv_2pi = 1.0 / (2.0 * PI);
    let psi_gamma1 = inv_2pi * (i0 - i_xi / s_len);
    let psi_gamma2 = inv_2pi * (i_xi / s_len);

    // Source streamfunction \Psi_sigma:
    // Using the inward angle theta1, theta2 = atan2(yp, -d) which is continuous across the interior (yp > 0):
    let psi_sigma = inv_2pi * (d1 * theta1 - d2 * theta2 + yp * (ln_r2 - ln_r1));

    (psi_gamma1, psi_gamma2, psi_sigma)
}
