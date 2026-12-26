// SPDX-License-Identifier: MIT OR Apache-2.0

//! Linear-vortex and source streamfunction panel method with Kutta condition,
//! trailing-edge gap closure, Karman-Tsien compressibility correction, flap
//! hinge moment calculation, and viscous-inviscid interaction matrix `B_ij`
//! powered by `faer`.

use crate::airfoil::{Airfoil, Point2D};
use crate::compressibility::{KarmanTsien, MachCheck};
use crate::error::Result;
use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Smallest trailing-edge gap (in chord units) used by the panel system. Sharp or nearly
/// sharp trailing edges make the collocation rows of the two TE nodes linearly dependent,
/// so they are opened symmetrically to this gap (0.05 % chord, aerodynamically negligible).
const MIN_TE_GAP: f64 = 5e-4;

/// Trailing-edge gaps below this size (in chord units) are treated as sharp.
const TE_SHARP_GAP: f64 = 1e-6;

/// Chord fraction over which the additional thickness of an opened trailing edge is blended
/// in.
const TE_OPEN_BLEND: f64 = 0.2;

/// Open a sharp (or nearly sharp) trailing edge to `MIN_TE_GAP`, normal to the trailing-edge
/// bisector. The extra thickness is blended in smoothly over the aft `TE_OPEN_BLEND` of the
/// chord: moving only the two trailing-edge nodes would put a kink into the last panels,
/// whose pressure spike corrupts the coupled boundary layer (and the Kutta condition).
pub(crate) fn open_sharp_trailing_edge(airfoil: &mut Airfoil) {
    let n = airfoil.points.len();
    let p_up = airfoil.points[0];
    let p_lo = airfoil.points[n - 1];
    let gap = p_up.dist(p_lo);
    if gap >= MIN_TE_GAP {
        return;
    }
    // Downstream bisector of the two TE panels
    let t_up = (p_up.x - airfoil.points[1].x, p_up.y - airfoil.points[1].y);
    let t_lo = (
        p_lo.x - airfoil.points[n - 2].x,
        p_lo.y - airfoil.points[n - 2].y,
    );
    let l_up = t_up.0.hypot(t_up.1).max(1e-12);
    let l_lo = t_lo.0.hypot(t_lo.1).max(1e-12);
    let bx = t_up.0 / l_up + t_lo.0 / l_lo;
    let by = t_up.1 / l_up + t_lo.1 / l_lo;
    let bl = bx.hypot(by).max(1e-12);
    // Normal to the bisector, pointing to the upper side
    let (nx, ny) = (-by / bl, bx / bl);
    let half = 0.5 * (MIN_TE_GAP - gap);
    // Chordwise coordinate from the leading edge to the trailing-edge midpoint
    let le = airfoil.le_index;
    let p_le = airfoil.points[le];
    let te_mid = Point2D::new(0.5 * (p_up.x + p_lo.x), 0.5 * (p_up.y + p_lo.y));
    let (cx, cy) = (te_mid.x - p_le.x, te_mid.y - p_le.y);
    let c2 = (cx * cx + cy * cy).max(1e-12);
    for (i, p) in airfoil.points.iter_mut().enumerate() {
        let xi = ((p.x - p_le.x) * cx + (p.y - p_le.y) * cy) / c2;
        let t = ((xi - (1.0 - TE_OPEN_BLEND)) / TE_OPEN_BLEND).clamp(0.0, 1.0);
        let f = t * t * (3.0 - 2.0 * t);
        let side = if i < le {
            1.0
        } else if i > le {
            -1.0
        } else {
            0.0
        };
        let d = side * half * f;
        *p = Point2D::new(p.x + d * nx, p.y + d * ny);
    }
    airfoil.update_metrics();
}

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
    /// Outward unit normals at each node.
    pub node_normals: Vec<Point2D>,
    /// Tangential unit vectors along increasing `s` at each node.
    pub node_tangents: Vec<Point2D>,
    /// Panel lengths `ds_j` (`N - 1`).
    pub panel_lengths: Vec<f64>,
    /// LU factorization of the panel system (for additional right-hand sides).
    pub(crate) lu: PartialPivLu<f64>,
    /// Downstream unit bisector of the trailing edge.
    pub(crate) te_dir: (f64, f64),
    /// Gap-panel factors: tangential (`sds`) and normal (`scs`) component of the bisector
    /// relative to the gap; the base source of the gap is `0.5 scs (gamma_{N-1} - gamma_0)`.
    pub(crate) te_sds: f64,
    pub(crate) te_scs: f64,
}

/// Constant-strength source panel in the field (e.g. along the wake), strength `sigma`
/// (outflow per unit length and unit free-stream speed).
#[derive(Debug, Clone, Copy)]
pub struct SourcePanel {
    pub p1: Point2D,
    pub p2: Point2D,
    pub sigma: f64,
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
    /// Lowest pressure, critical pressure and largest local Mach number.
    #[serde(default)]
    pub mach_check: MachCheck,
}

impl PanelSolver {
    /// Construct and factorize the streamfunction linear-vortex panel system for `airfoil` using `faer`.
    pub fn new(mut airfoil: Airfoil) -> Result<Self> {
        let n = airfoil.points.len();
        open_sharp_trailing_edge(&mut airfoil);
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

        // System: rows 0..N-1 are streamfunction collocation at the nodes
        //   sum_j K_ij gamma_j - Psi_0 = y_i cos(alpha) - x_i sin(alpha),
        // with K_ij = +1/(2 pi) * integral(shape_j * ln r) (the negative of the physical vortex
        // streamfunction, so Psi_0 enters with its sign absorbed), row N is the Kutta condition.
        let mut a_mat = Mat::<f64>::zeros(sys_dim, sys_dim);

        // Trailing-edge gap panel (from node N-1 to node 0). The base flow leaving the gap has the
        // mean TE velocity u_te = 0.5 * (gamma_{N-1} - gamma_0) along the wake bisector; its
        // components tangential / normal to the gap give a constant vortex and source sheet.
        let p_te_lo = airfoil.points[n - 1];
        let p_te_up = airfoil.points[0];
        let te_gap = p_te_lo.dist(p_te_up);
        let bx = -panel_tangents[0].x + panel_tangents[n_panels - 1].x;
        let by = -panel_tangents[0].y + panel_tangents[n_panels - 1].y;
        let b_norm = bx.hypot(by).max(1e-12);
        let (tbx, tby) = (bx / b_norm, by / b_norm);
        let gx = (p_te_up.x - p_te_lo.x) / te_gap.max(1e-12);
        let gy = (p_te_up.y - p_te_lo.y) / te_gap.max(1e-12);
        let sds = gx * tbx + gy * tby;
        let scs = (gx * tby - gy * tbx).abs();

        for i in 0..n {
            let pi = airfoil.points[i];
            for j in 0..n_panels {
                let (psi_g1, psi_g2) = vortex_panel_influence(
                    pi,
                    airfoil.points[j],
                    airfoil.points[j + 1],
                    i == j,
                    i == j + 1,
                );
                a_mat[(i, j)] += psi_g1;
                a_mat[(i, j + 1)] += psi_g2;
            }

            if te_gap > TE_SHARP_GAP {
                let (g1, g2) = vortex_panel_influence(pi, p_te_lo, p_te_up, i == n - 1, i == 0);
                let psi_vort_te = g1 + g2;
                // Physical source streamfunction sigma/(2 pi) * phi enters with a minus sign
                // (same convention as the vortex kernel); the branch cut of phi points downstream.
                let psi_src_te =
                    -source_panel_streamfunction(pi, p_te_lo, p_te_up, (tbx, tby)) / (2.0 * PI);
                a_mat[(i, n - 1)] += 0.5 * (sds * psi_vort_te + scs * psi_src_te);
                a_mat[(i, 0)] -= 0.5 * (sds * psi_vort_te + scs * psi_src_te);
            }

            a_mat[(i, n)] = -1.0;
        }

        // Kutta condition: equal TE velocities on both sides, gamma_0 + gamma_{N-1} = 0
        a_mat[(n, 0)] = 1.0;
        a_mat[(n, n - 1)] = 1.0;

        let lu = PartialPivLu::new(a_mat.as_ref());

        let mut rhs_0_90 = Mat::<f64>::zeros(sys_dim, 2);
        for i in 0..n {
            rhs_0_90[(i, 0)] = airfoil.points[i].y;
            rhs_0_90[(i, 1)] = -airfoil.points[i].x;
        }
        let sol_0_90 = lu.solve(&rhs_0_90);

        let gamma_0: Vec<f64> = (0..n).map(|i| sol_0_90[(i, 0)]).collect();
        let gamma_90: Vec<f64> = (0..n).map(|i| sol_0_90[(i, 1)]).collect();

        Ok(Self {
            airfoil,
            n_nodes: n,
            gamma_0,
            gamma_90,
            node_normals,
            node_tangents,
            panel_lengths,
            lu,
            te_dir: (tbx, tby),
            te_sds: sds,
            te_scs: scs,
        })
    }

    /// Inviscid flow at `alpha_deg` with additional field source panels (e.g. the wake
    /// displacement); their branch cuts point along each panel's direction `p1 -> p2`, which
    /// must lead away from the body.
    pub fn solve_alpha_with_sources(
        &self,
        alpha_deg: f64,
        mach: f64,
        sources: &[SourcePanel],
    ) -> InviscidSolution {
        let n = self.n_nodes;
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        let mut rhs = Mat::<f64>::zeros(n + 1, 1);
        for i in 0..n {
            let p = self.airfoil.points[i];
            let mut r = p.y * cos_a - p.x * sin_a;
            for sp in sources {
                let len = sp.p1.dist(sp.p2).max(1e-12);
                let dir = ((sp.p2.x - sp.p1.x) / len, (sp.p2.y - sp.p1.y) / len);
                // Same sign convention as the trailing-edge gap source in `new`
                r += sp.sigma * source_panel_streamfunction(p, sp.p1, sp.p2, dir) / (2.0 * PI);
            }
            rhs[(i, 0)] = r;
        }
        let sol = self.lu.solve(&rhs);
        let gamma: Vec<f64> = (0..n).map(|i| sol[(i, 0)]).collect();
        self.build_solution(alpha_deg, mach, gamma)
    }

    /// Evaluate the inviscid flow at a given angle of attack `alpha_deg` and Mach number.
    /// A Mach number outside the valid range (`check_mach`) is held at its limit and reported
    /// in `InviscidSolution::mach_check`.
    pub fn solve_alpha(&self, alpha_deg: f64, mach: f64) -> InviscidSolution {
        let alpha_rad = alpha_deg.to_radians();
        let (sin_a, cos_a) = alpha_rad.sin_cos();

        let gamma: Vec<f64> = self
            .gamma_0
            .iter()
            .zip(&self.gamma_90)
            .map(|(g0, g90)| cos_a * g0 + sin_a * g90)
            .collect();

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
    pub fn build_solution(&self, alpha_deg: f64, mach: f64, gamma: Vec<f64>) -> InviscidSolution {
        let n = self.n_nodes;
        let correction = KarmanTsien::new(mach);
        let mut cp = vec![0.0; n];
        let mut cp_inc_min = f64::INFINITY;
        for i in 0..n {
            let cp_inc = 1.0 - gamma[i] * gamma[i];
            cp_inc_min = cp_inc_min.min(cp_inc);
            cp[i] = correction.cp(cp_inc);
        }

        let (stag_index, stag_s) = front_stagnation(&self.airfoil, &gamma);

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
            mach_check: correction.check(cp_inc_min),
        }
    }
}

/// Front stagnation point (node index before it, arc length), where `gamma` changes sign
/// from negative (upper surface) to positive (lower surface) near the leading edge.
pub(crate) fn front_stagnation(airfoil: &Airfoil, gamma: &[f64]) -> (usize, f64) {
    let n = gamma.len();
    let mut stag_index = airfoil.le_index;
    let mut stag_s = airfoil.le_s;
    let search_start = airfoil.le_index.saturating_sub(n / 4).max(1);
    let search_end = (airfoil.le_index + n / 4).min(n - 2);

    for i in search_start..=search_end {
        if gamma[i].abs() <= 1e-9 {
            stag_index = i;
            stag_s = airfoil.s[i];
            break;
        } else if gamma[i] < 0.0 && gamma[i + 1] >= -1e-9 {
            if gamma[i + 1].abs() <= 1e-9 {
                stag_index = i + 1;
                stag_s = airfoil.s[i + 1];
            } else {
                let dg = gamma[i + 1] - gamma[i];
                let frac = (-gamma[i] / dg).clamp(0.0, 1.0);
                stag_s = airfoil.s[i] + frac * (airfoil.s[i + 1] - airfoil.s[i]);
                stag_index = i;
            }
            break;
        }
    }
    (stag_index, stag_s)
}

/// Streamfunction influence coefficients at field point `p` of a flat panel `p1 -> p2` carrying a
/// linearly varying vortex sheet (nodal strengths `gamma_1`, `gamma_2`):
/// `+1/(2 pi) * integral(shape_k(xi) * ln r) dxi`, returned as `(coef_gamma1, coef_gamma2)`.
pub(crate) fn vortex_panel_influence(
    p: Point2D,
    p1: Point2D,
    p2: Point2D,
    is_node1: bool,
    is_node2: bool,
) -> (f64, f64) {
    let dx = p2.x - p1.x;
    let dy = p2.y - p1.y;
    let s_len = dx.hypot(dy).max(1e-14);
    let sx = dx / s_len;
    let sy = dy / s_len;

    // Panel frame: xi in [0, s_len] along the panel, (xp, yp) = field point, yp along the
    // left (for a CCW contour: inward) normal.
    let rx = p.x - p1.x;
    let ry = p.y - p1.y;
    let xp = rx * sx + ry * sy;
    let yp = -rx * sy + ry * sx;

    let d1 = xp;
    let d2 = xp - s_len;
    let r1_sq = d1 * d1 + yp * yp;
    let r2_sq = d2 * d2 + yp * yp;

    let (ln_r1, theta1) = if is_node1 || r1_sq < 1e-24 {
        (0.0, 0.0)
    } else {
        (0.5 * r1_sq.ln(), yp.atan2(-d1))
    };
    let (ln_r2, theta2) = if is_node2 || r2_sq < 1e-24 {
        (0.0, 0.0)
    } else {
        (0.5 * r2_sq.ln(), yp.atan2(-d2))
    };

    // With u = xi - xp running from -d1 to -d2:
    //   I0  = integral(ln r) dxi        = d1 ln r1 - d2 ln r2 - s_len + yp (theta1 - theta2)
    //   I1  = integral(u ln r) dxi      = 0.5 (r2^2 ln r2 - r1^2 ln r1) - 0.25 (d2^2 - d1^2)
    //   Ixi = integral(xi ln r) dxi     = xp I0 + I1
    // (theta1 - theta2 is the angle subtended by the panel; its branch cut lies on the panel.)
    let i0 = d1 * ln_r1 - d2 * ln_r2 - s_len + yp * (theta1 - theta2);
    let i1 = 0.5 * (r2_sq * ln_r2 - r1_sq * ln_r1) - 0.25 * (d2 * d2 - d1 * d1);
    let i_xi = xp * i0 + i1;

    let inv_2pi = 1.0 / (2.0 * PI);
    (inv_2pi * (i0 - i_xi / s_len), inv_2pi * (i_xi / s_len))
}

/// `integral(phi) dxi` over a constant-strength source panel `p1 -> p2`, where `phi` is the polar
/// angle of `p - q(xi)`. The angle is measured so that its branch cut points along `downstream`
/// (into the wake), away from every collocation point on the body. Constant offsets of `phi`
/// are absorbed by the unknown body streamfunction.
pub(crate) fn source_panel_streamfunction(
    p: Point2D,
    p1: Point2D,
    p2: Point2D,
    downstream: (f64, f64),
) -> f64 {
    // 8-point Gauss-Legendre; the integrand is bounded (an angle), also at the panel ends.
    const GX: [f64; 8] = [
        -0.960_289_856_497_536,
        -0.796_666_477_413_627,
        -0.525_532_409_916_329,
        -0.183_434_642_495_650,
        0.183_434_642_495_650,
        0.525_532_409_916_329,
        0.796_666_477_413_627,
        0.960_289_856_497_536,
    ];
    const GW: [f64; 8] = [
        0.101_228_536_290_376,
        0.222_381_034_453_374,
        0.313_706_645_877_887,
        0.362_683_783_378_362,
        0.362_683_783_378_362,
        0.313_706_645_877_887,
        0.222_381_034_453_374,
        0.101_228_536_290_376,
    ];
    let len = p1.dist(p2);
    // Reference direction: upstream, so phi = +-pi exactly on the downstream ray.
    let (ux, uy) = (-downstream.0, -downstream.1);
    let mut sum = 0.0;
    for k in 0..8 {
        let t = 0.5 * (GX[k] + 1.0);
        let qx = p1.x + t * (p2.x - p1.x);
        let qy = p1.y + t * (p2.y - p1.y);
        let (rx, ry) = (p.x - qx, p.y - qy);
        let phi = (ux * ry - uy * rx).atan2(ux * rx + uy * ry);
        sum += 0.5 * GW[k] * phi;
    }
    sum * len
}
