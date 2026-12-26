// SPDX-License-Identifier: MIT OR Apache-2.0

//! Viscous-inviscid interaction matrix for the simultaneous (Newton) coupling.
//!
//! The edge velocity on the contour and along the wake depends linearly on the mass defect
//! `m = u_e delta*` through the source distribution `sigma = dm/ds`:
//!
//! ```text
//! gamma   = gamma_inv(alpha) + G  M        (contour, signed tangential velocity)
//! u_wake  = u_wake,inv(alpha) + W M        (wake nodes)
//! ```
//!
//! `M = [m~_0 .. m~_{N-1}, m_w1 .. m_w(Nw-1)]` holds the contour mass defect in contour sign
//! convention (`m~ = -m` on the upper surface, so that `sigma_j = (m~_{j+1} - m~_j) / ds_j` on
//! every panel, independent of the stagnation point) and the wake mass defect from the second
//! wake node on; the first wake node carries `m_w0 = m~_{N-1} - m~_0` (mass conservation).
//!
//! Contour sources enter the streamfunction boundary condition of the panel method. The
//! branch cut of each source's angle function runs outward along the panel normal, so the
//! source streamfunction is continuous inside the airfoil; the condition `psi = const` on the
//! contour then keeps the interior fluid at rest and `gamma` stays the outer tangential
//! velocity. Wake sources are linear panels with cuts downstream. See
//! `docs/newton_coupling.md`.

use crate::airfoil::Point2D;
use crate::panel::{PanelSolver, source_panel_streamfunction, vortex_panel_influence};
use faer::Mat;
use faer::linalg::solvers::Solve;
use std::f64::consts::PI;

/// Wake length behind the trailing edge (chord units).
pub(crate) const WAKE_LENGTH: f64 = 1.0;

const GAUSS_X: [f64; 8] = [
    -0.960_289_856_497_536,
    -0.796_666_477_413_627,
    -0.525_532_409_916_329,
    -0.183_434_642_495_650,
    0.183_434_642_495_650,
    0.525_532_409_916_329,
    0.796_666_477_413_627,
    0.960_289_856_497_536,
];
const GAUSS_W: [f64; 8] = [
    0.101_228_536_290_376,
    0.222_381_034_453_374,
    0.313_706_645_877_887,
    0.362_683_783_378_362,
    0.362_683_783_378_362,
    0.313_706_645_877_887,
    0.222_381_034_453_374,
    0.101_228_536_290_376,
];

/// Wake line: a streamline of the inviscid flow leaving the trailing-edge midpoint.
#[derive(Debug, Clone)]
pub(crate) struct Wake {
    pub points: Vec<Point2D>,
    /// Arc length from the trailing edge.
    pub s: Vec<f64>,
    /// Downstream unit tangents at the nodes.
    pub tangents: Vec<(f64, f64)>,
}

/// Interaction matrices for one geometry and angle of attack.
#[derive(Debug, Clone)]
pub(crate) struct Interaction {
    pub wake: Wake,
    /// Inviscid contour velocity (signed, contour direction).
    pub gamma_inv: Vec<f64>,
    /// `d gamma / d M`, `N x (N + Nw - 1)`.
    pub dgamma: Mat<f64>,
    /// Inviscid wake edge velocity at all wake nodes (node 0 = trailing edge).
    pub uw_inv: Vec<f64>,
    /// `d u_wake / d M`, `Nw x (N + Nw - 1)`.
    pub duw: Mat<f64>,
}

/// Velocity `(u, v)` induced at `p` by a unit constant-strength source panel `p1 -> p2`.
pub(crate) fn const_source_velocity(p: Point2D, p1: Point2D, p2: Point2D) -> (f64, f64) {
    let ((u1, v1), (u2, v2)) = linear_source_velocity(p, p1, p2);
    (u1 + u2, v1 + v2)
}

/// Velocity induced at `p` by a linear source panel `p1 -> p2`, as coefficients of the nodal
/// strengths `(sigma_1, sigma_2)`. Logarithms of vanishing distances are dropped; at a node
/// shared by two panels with continuous strength these singular parts cancel.
pub(crate) fn linear_source_velocity(
    p: Point2D,
    p1: Point2D,
    p2: Point2D,
) -> ((f64, f64), (f64, f64)) {
    let (dx, dy) = (p2.x - p1.x, p2.y - p1.y);
    let len = dx.hypot(dy).max(1e-14);
    let (sx, sy) = (dx / len, dy / len);
    let (rx, ry) = (p.x - p1.x, p.y - p1.y);
    let x = rx * sx + ry * sy;
    let eta = -rx * sy + ry * sx;
    let r1 = x.hypot(eta);
    let r2 = (x - len).hypot(eta);
    let ln1 = if r1 < 1e-10 { 0.0 } else { r1.ln() };
    let ln2 = if r2 < 1e-10 { 0.0 } else { r2.ln() };
    let j0u = ln1 - ln2;
    // On the panel line the normal velocity jumps by the source strength; take the
    // principal value (mean of both sides), not the side the rounding of eta picks
    let j0v = if eta.abs() < 1e-12 * len {
        0.0
    } else {
        eta.atan2(x - len) - eta.atan2(x)
    };
    let j1u = x * j0u - len + eta * j0v;
    let j1v = x * j0v - eta * j0u;
    let k = 1.0 / (2.0 * PI);
    // Local components for sigma_1 (shape 1 - xi/L) and sigma_2 (shape xi/L)
    let (a1, b1) = (k * (j0u - j1u / len), k * (j0v - j1v / len));
    let (a2, b2) = (k * j1u / len, k * j1v / len);
    let to_global = |a: f64, b: f64| (a * sx - b * sy, a * sy + b * sx);
    (to_global(a1, b1), to_global(a2, b2))
}

/// Streamfunction coefficients `integral(shape_k phi) dxi` of a linear source panel at `p`,
/// with the angle's branch cut along `downstream`.
pub(crate) fn linear_source_psi(
    p: Point2D,
    p1: Point2D,
    p2: Point2D,
    downstream: (f64, f64),
) -> (f64, f64) {
    let len = p1.dist(p2);
    let (ux, uy) = (-downstream.0, -downstream.1);
    let (mut c1, mut c2) = (0.0, 0.0);
    for k in 0..8 {
        let t = 0.5 * (GAUSS_X[k] + 1.0);
        let (qx, qy) = (p1.x + t * (p2.x - p1.x), p1.y + t * (p2.y - p1.y));
        let (rx, ry) = (p.x - qx, p.y - qy);
        let phi = (ux * ry - uy * rx).atan2(ux * rx + uy * ry);
        let w = 0.5 * GAUSS_W[k] * len * phi;
        c1 += (1.0 - t) * w;
        c2 += t * w;
    }
    (c1, c2)
}

/// Coefficients of the velocity `(u, v)` at a field point `p` induced by the vortex sheet on
/// the contour `pts` (including the vortex part of the trailing-edge gap panel with the
/// tangential factor `te_sds`), per nodal `gamma`.
pub(crate) fn vortex_velocity_coeffs(pts: &[Point2D], te_sds: f64, p: Point2D) -> Vec<(f64, f64)> {
    let n = pts.len();
    let row = |q: Point2D| {
        let mut r = vec![0.0; n];
        for j in 0..n - 1 {
            let (g1, g2) = vortex_panel_influence(q, pts[j], pts[j + 1], false, false);
            r[j] += g1;
            r[j + 1] += g2;
        }
        let (g1, g2) = vortex_panel_influence(q, pts[n - 1], pts[0], false, false);
        r[n - 1] += 0.5 * te_sds * (g1 + g2);
        r[0] -= 0.5 * te_sds * (g1 + g2);
        r
    };
    let h = 1e-6;
    let (rxp, rxm) = (
        row(Point2D::new(p.x + h, p.y)),
        row(Point2D::new(p.x - h, p.y)),
    );
    let (ryp, rym) = (
        row(Point2D::new(p.x, p.y + h)),
        row(Point2D::new(p.x, p.y - h)),
    );
    // Physical streamfunction psi = -row . gamma; u = dpsi/dy, v = -dpsi/dx
    (0..n)
        .map(|j| {
            (
                -(ryp[j] - rym[j]) / (2.0 * h),
                (rxp[j] - rxm[j]) / (2.0 * h),
            )
        })
        .collect()
}

/// Wake line from `start`: first step along `dir0`, then along the velocity field
/// `velocity` (midpoint rule); `n_wake` nodes over `length`, first spacing `ds0`,
/// geometric stretching.
pub(crate) fn trace_streamline(
    start: Point2D,
    dir0: (f64, f64),
    ds0: f64,
    n_wake: usize,
    length: f64,
    velocity: impl Fn(Point2D) -> (f64, f64),
) -> Wake {
    // Stretching ratio r with ds0 (r^(n_wake-1) - 1) / (r - 1) = length
    let total = |r: f64| ds0 * (r.powi(n_wake as i32 - 1) - 1.0) / (r - 1.0);
    let (mut lo, mut hi) = (1.0 + 1e-9, 2.0);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if total(mid) > length {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let ratio = 0.5 * (lo + hi);
    let unit = |(u, v): (f64, f64)| {
        let l = u.hypot(v).max(1e-12);
        (u / l, v / l)
    };
    let mut points = vec![start];
    let mut s = vec![0.0];
    let mut ds = ds0;
    for k in 0..n_wake - 1 {
        let p = points[k];
        let d = if k == 0 {
            dir0
        } else {
            let d1 = unit(velocity(p));
            let pm = Point2D::new(p.x + 0.5 * ds * d1.0, p.y + 0.5 * ds * d1.1);
            unit(velocity(pm))
        };
        points.push(Point2D::new(p.x + ds * d.0, p.y + ds * d.1));
        s.push(s[k] + ds);
        ds *= ratio;
    }
    let seg = |k: usize| unit((points[k + 1].x - points[k].x, points[k + 1].y - points[k].y));
    let tangents = (0..n_wake)
        .map(|k| {
            if k == 0 {
                seg(0)
            } else if k == n_wake - 1 {
                seg(k - 1)
            } else {
                let (a, b) = (seg(k - 1), seg(k));
                unit((a.0 + b.0, a.1 + b.1))
            }
        })
        .collect();
    Wake {
        points,
        s,
        tangents,
    }
}

impl PanelSolver {
    fn vortex_velocity_coeffs(&self, p: Point2D) -> Vec<(f64, f64)> {
        vortex_velocity_coeffs(&self.airfoil.points, self.te_sds, p)
    }

    /// Velocity at a field point for a given contour vortex distribution (no viscous sources).
    fn field_velocity(&self, p: Point2D, alpha_deg: f64, gamma: &[f64]) -> (f64, f64) {
        let n = self.n_nodes;
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        let (mut u, mut v) = (cos_a, sin_a);
        for (j, (cu, cv)) in self.vortex_velocity_coeffs(p).into_iter().enumerate() {
            u += cu * gamma[j];
            v += cv * gamma[j];
        }
        let sigma_gap = 0.5 * self.te_scs * (gamma[n - 1] - gamma[0]);
        let (gu, gv) = const_source_velocity(p, self.airfoil.points[n - 1], self.airfoil.points[0]);
        (u + sigma_gap * gu, v + sigma_gap * gv)
    }

    /// Wake streamline from the trailing-edge midpoint, `n_wake` nodes over `WAKE_LENGTH`,
    /// first spacing equal to the mean trailing-edge panel length, geometric stretching.
    pub(crate) fn trace_wake(&self, alpha_deg: f64, gamma: &[f64], n_wake: usize) -> Wake {
        let n = self.n_nodes;
        let pts = &self.airfoil.points;
        let start = Point2D::new(
            0.5 * (pts[0].x + pts[n - 1].x),
            0.5 * (pts[0].y + pts[n - 1].y),
        );
        let ds0 = 0.5 * (self.panel_lengths[0] + self.panel_lengths[n - 2]);
        trace_streamline(
            start,
            self.te_dir,
            ds0,
            n_wake,
            crate::study::current().wake_length,
            |p| self.field_velocity(p, alpha_deg, gamma),
        )
    }

    /// Build the interaction matrices for `alpha_deg` with `n_wake` wake nodes.
    pub(crate) fn interaction(&self, alpha_deg: f64, n_wake: usize) -> Interaction {
        let n = self.n_nodes;
        let pts = self.airfoil.points.clone();
        let gamma_inv = self.solve_alpha(alpha_deg, 0.0).gamma;
        let wake = self.trace_wake(alpha_deg, &gamma_inv, n_wake);
        let nw = n_wake;
        let dim = n + nw - 1;

        // Wake mass defect per wake node as combination of M (node 0: m~_{N-1} - m~_0)
        let wake_m = |k: usize| -> Vec<(usize, f64)> {
            if k == 0 {
                vec![(n - 1, 1.0), (0, -1.0)]
            } else {
                vec![(n + k - 1, 1.0)]
            }
        };
        // Nodal wake source strengths sigma_k = dm/ds (central differences)
        let wake_sigma: Vec<Vec<(usize, f64)>> = (0..nw)
            .map(|k| {
                let (a, b) = if k == 0 {
                    (0, 1)
                } else if k == nw - 1 {
                    (nw - 2, nw - 1)
                } else {
                    (k - 1, k + 1)
                };
                let inv_ds = 1.0 / (wake.s[b] - wake.s[a]);
                let mut c: Vec<(usize, f64)> = wake_m(b)
                    .into_iter()
                    .map(|(i, w)| (i, w * inv_ds))
                    .collect();
                c.extend(wake_m(a).into_iter().map(|(i, w)| (i, -w * inv_ds)));
                c
            })
            .collect();

        // --- Streamfunction right-hand sides per unit M -------------------------------------
        let mut rhs = Mat::<f64>::zeros(n + 1, dim);
        let inv_2pi = 1.0 / (2.0 * PI);
        for i in 0..n {
            let p = pts[i];
            // Contour panels, branch cuts along the outward panel normals
            for j in 0..n - 1 {
                let (p1, p2) = (pts[j], pts[j + 1]);
                let len = p1.dist(p2).max(1e-14);
                let normal = ((p2.y - p1.y) / len, -(p2.x - p1.x) / len);
                // sigma_j = (M_{j+1} - M_j) / len
                let c = source_panel_streamfunction(p, p1, p2, normal) / len * inv_2pi;
                rhs[(i, j + 1)] += c;
                rhs[(i, j)] -= c;
            }
            // Wake panels (linear sources, cuts downstream)
            for k in 0..nw - 1 {
                let (p1, p2) = (wake.points[k], wake.points[k + 1]);
                let (c1, c2) = linear_source_psi(p, p1, p2, wake.tangents[k]);
                for &(idx, w) in &wake_sigma[k] {
                    rhs[(i, idx)] += c1 * w * inv_2pi;
                }
                for &(idx, w) in &wake_sigma[k + 1] {
                    rhs[(i, idx)] += c2 * w * inv_2pi;
                }
            }
        }
        let sol = self.lu.solve(&rhs);
        let mut dgamma = Mat::<f64>::zeros(n, dim);
        for i in 0..n {
            for c in 0..dim {
                dgamma[(i, c)] = sol[(i, c)];
            }
        }

        // --- Wake edge velocity --------------------------------------------------------------
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        let mut uw_inv = vec![0.0; nw];
        let mut duw = Mat::<f64>::zeros(nw, dim);
        // Node 0: mean of the two trailing-edge velocities
        uw_inv[0] = 0.5 * (gamma_inv[n - 1] - gamma_inv[0]);
        for c in 0..dim {
            duw[(0, c)] = 0.5 * (dgamma[(n - 1, c)] - dgamma[(0, c)]);
        }
        for k in 1..nw {
            let p = wake.points[k];
            let t = wake.tangents[k];
            // Coefficients on gamma (vortex sheet + gap base source)
            let mut cg: Vec<f64> = self
                .vortex_velocity_coeffs(p)
                .into_iter()
                .map(|(u, v)| u * t.0 + v * t.1)
                .collect();
            let (gu, gv) = const_source_velocity(p, pts[n - 1], pts[0]);
            let gap = 0.5 * self.te_scs * (gu * t.0 + gv * t.1);
            cg[n - 1] += gap;
            cg[0] -= gap;
            let u_inf_t = cos_a * t.0 + sin_a * t.1;
            uw_inv[k] = u_inf_t + (0..n).map(|j| cg[j] * gamma_inv[j]).sum::<f64>();
            // Through gamma
            for c in 0..dim {
                duw[(k, c)] = (0..n).map(|j| cg[j] * dgamma[(j, c)]).sum::<f64>();
            }
            // Contour sources directly
            for j in 0..n - 1 {
                let (p1, p2) = (pts[j], pts[j + 1]);
                let (u, v) = const_source_velocity(p, p1, p2);
                let c = (u * t.0 + v * t.1) / p1.dist(p2);
                duw[(k, j + 1)] += c;
                duw[(k, j)] -= c;
            }
            // Wake sources
            for l in 0..nw - 1 {
                let ((u1, v1), (u2, v2)) =
                    linear_source_velocity(p, wake.points[l], wake.points[l + 1]);
                let (c1, c2) = (u1 * t.0 + v1 * t.1, u2 * t.0 + v2 * t.1);
                for &(idx, w) in &wake_sigma[l] {
                    duw[(k, idx)] += c1 * w;
                }
                for &(idx, w) in &wake_sigma[l + 1] {
                    duw[(k, idx)] += c2 * w;
                }
            }
        }

        Interaction {
            wake,
            gamma_inv,
            dgamma,
            uw_inv,
            duw,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::airfoil::Airfoil;
    use crate::catalog::builtin_airfoil;

    #[test]
    fn linear_source_psi_matches_constant_panel() {
        let (p1, p2) = (Point2D::new(1.0, 0.0), Point2D::new(1.2, 0.01));
        let p = Point2D::new(0.3, 0.05);
        let dir = (1.0, 0.05);
        let (c1, c2) = linear_source_psi(p, p1, p2, dir);
        let c = crate::panel::source_panel_streamfunction(p, p1, p2, dir);
        assert!((c1 + c2 - c).abs() < 1e-12);
    }

    #[test]
    fn linear_source_velocity_matches_point_source_far_away() {
        let (p1, p2) = (Point2D::new(0.0, 0.0), Point2D::new(0.01, 0.0));
        let p = Point2D::new(3.0, 4.0);
        let (u, v) = const_source_velocity(p, p1, p2);
        // Point source of flux 0.01 at the panel midpoint
        let (rx, ry) = (p.x - 0.005, p.y);
        let r2 = rx * rx + ry * ry;
        let k = 0.01 / (2.0 * PI * r2);
        assert!((u - k * rx).abs() < 1e-8 && (v - k * ry).abs() < 1e-8);
    }

    #[test]
    fn wake_leaves_trailing_edge_and_follows_free_stream() {
        let s = PanelSolver::new(builtin_airfoil("0012", 160).unwrap()).unwrap();
        let alpha = 4.0;
        let g = s.solve_alpha(alpha, 0.0).gamma;
        let w = s.trace_wake(alpha, &g, 30);
        assert!((w.s[29] - WAKE_LENGTH).abs() < 1e-6);
        let t = w.tangents[29];
        // Far wake is roughly aligned with the free stream (downwash makes it a bit flatter)
        let ang = t.1.atan2(t.0).to_degrees();
        assert!(ang > -1.0 && ang < alpha + 0.5, "far-wake angle {ang}");
    }

    /// Velocity change on the contour from the contour sources of a small displacement
    /// thickness `dstar(i, x)`, compared with the equivalent displacement body (first order in
    /// delta*). Returns `(max change, max error)` over 0.05 <= x/c <= 0.95.
    fn compare_with_displacement_body(dstar_fn: impl Fn(usize, f64) -> f64) -> (f64, f64) {
        let s = PanelSolver::new(builtin_airfoil("0012", 160).unwrap()).unwrap();
        let alpha = 4.0;
        let nw = 30;
        let inter = s.interaction(alpha, nw);
        let n = s.n_nodes;
        let dstar: Vec<f64> = (0..n).map(|i| dstar_fn(i, s.airfoil.points[i].x)).collect();

        // Contour-signed mass defect (flux in contour direction), wake carries the trailing-edge
        // value unchanged
        let mut m = vec![0.0; inter.dgamma.ncols()];
        for i in 0..n {
            m[i] = inter.gamma_inv[i] * dstar[i];
        }
        let m_w0 = m[n - 1] - m[0];
        for k in 1..nw {
            m[n + k - 1] = m_w0;
        }
        let gamma_lin: Vec<f64> = (0..n)
            .map(|i| {
                inter.gamma_inv[i]
                    + (0..m.len())
                        .map(|c| inter.dgamma[(i, c)] * m[c])
                        .sum::<f64>()
            })
            .collect();

        let displaced_pts: Vec<Point2D> = (0..n)
            .map(|i| {
                let (p, nrm) = (s.airfoil.points[i], s.node_normals[i]);
                Point2D::new(p.x + dstar[i] * nrm.x, p.y + dstar[i] * nrm.y)
            })
            .collect();
        let displaced = Airfoil::from_points_unchecked("d", displaced_pts).unwrap();
        let g_disp_surface = PanelSolver::new(displaced)
            .unwrap()
            .solve_alpha(alpha, 0.0)
            .gamma;
        // The displacement body gives the velocity at the displaced surface; at a wall of
        // curvature kappa the velocity there is u_wall / (1 + kappa delta*).
        let pts = &s.airfoil.points;
        let g_disp: Vec<f64> = (0..n)
            .map(|i| {
                if i == 0 || i == n - 1 {
                    return g_disp_surface[i];
                }
                let (a, b, c) = (pts[i - 1], pts[i], pts[i + 1]);
                let (t1, t2) = ((b.x - a.x, b.y - a.y), (c.x - b.x, c.y - b.y));
                let turn = (t1.0 * t2.1 - t1.1 * t2.0).atan2(t1.0 * t2.0 + t1.1 * t2.1);
                let kappa = turn / (0.5 * (a.dist(b) + b.dist(c)));
                g_disp_surface[i] * (1.0 + kappa * dstar[i])
            })
            .collect();

        let (mut max_err, mut max_change) = (0.0_f64, 0.0_f64);
        for i in 0..n {
            if (0.05..=0.95).contains(&s.airfoil.points[i].x) {
                max_err = max_err.max((gamma_lin[i] - g_disp[i]).abs());
                max_change = max_change.max((g_disp[i] - inter.gamma_inv[i]).abs());
            }
        }
        (max_change, max_err)
    }

    #[test]
    fn contour_sources_match_displacement_body() {
        // delta* on both surfaces, vanishing at the leading and trailing edge
        let (change, err) = compare_with_displacement_body(|_, x| 0.004 * (PI * x).sin());
        assert!(change > 0.003, "change {change}");
        assert!(err < 0.02 * change, "error {err} vs change {change}");
    }

    #[test]
    fn wake_velocity_recovers_towards_free_stream() {
        let s = PanelSolver::new(builtin_airfoil("0012", 160).unwrap()).unwrap();
        let inter = s.interaction(0.0, 30);
        let u = &inter.uw_inv;
        assert!(u[0] < 0.95, "trailing-edge velocity {}", u[0]);
        assert!(u[29] > 0.98 && u[29] < 1.01, "wake end velocity {}", u[29]);
        for k in 2..30 {
            assert!(
                u[k] > u[k - 1] - 1e-3,
                "wake velocity not recovering at node {k}"
            );
        }
    }

    #[test]
    fn local_bump_matches_displacement_body() {
        let le = builtin_airfoil("0012", 160).unwrap().le_index;
        let (change, err) = compare_with_displacement_body(|i, x| {
            if i < le && x > 0.3 && x < 0.5 {
                0.004 * (PI * (x - 0.3) / 0.2).sin().powi(2)
            } else {
                0.0
            }
        });
        assert!(change > 0.05, "change {change}");
        assert!(err < 0.05 * change, "error {err} vs change {change}");
    }
}
