// SPDX-License-Identifier: MIT OR Apache-2.0

//! Discretized integral boundary-layer equations for the simultaneous (Newton) coupling.
//!
//! Each node carries three unknowns: the amplification exponent `n` (laminar) or the
//! shear-stress coefficient `C_tau` (turbulent, wake), the momentum thickness `theta` and the
//! mass defect `m = u_e delta*`; the edge velocity `u_e` comes from the interaction matrix.
//! Between two nodes `a -> b` (arc length `ds`) three residuals are formed with the
//! trapezoidal rule (logarithmic differences for theta, H* and C_tau):
//!
//! ```text
//! momentum:  ln(theta_b/theta_a) + (H + 2) ln(ue_b/ue_a) - ds <Cf / (2 theta)>
//! energy:    ln(H*_b/H*_a) - (H - 1) ln(ue_b/ue_a) - ds <(2CD/H* - Cf/2) / theta>
//! laminar:   n_b - n_a - ds <dn/ds>
//! turbulent: ln(Ctau_b/Ctau_a) - ds <(dCtau/ds) / Ctau>
//! ```
//!
//! Laminar closure after Drela & Giles (1987), turbulent closure and shear-stress lag
//! equation in `crate::turbulent`. In the wake `Cf = 0` and the dissipation of the two
//! shear layers is doubled. An interval containing transition blends the laminar and the
//! turbulent source terms with the laminar fraction `f_t` of the interval.

#![allow(clippy::needless_range_loop)] // index form is clearer for the small dense systems

use crate::turbulent::{self, TurbState};

/// Flow regime of an interval (of its downstream node).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Regime {
    Laminar,
    /// Interval containing transition: node `a` laminar, node `b` turbulent.
    Transition,
    Turbulent,
    Wake,
}

/// Boundary-layer state at a node.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Node {
    /// Amplification exponent `n` (laminar) or shear-stress coefficient `C_tau`.
    pub s1: f64,
    pub theta: f64,
    /// Mass defect `m = u_e delta*`.
    pub m: f64,
    pub ue: f64,
}

impl Node {
    pub fn h(&self) -> f64 {
        (self.m / (self.ue.max(1e-6) * self.theta.max(1e-12))).max(1.02)
    }
}

/// Parameters shared by all intervals.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Params {
    pub re: f64,
    pub n_crit: f64,
}

/// Shape factor of the stagnation-point (Hiemenz) boundary layer.
const H_STAGNATION: f64 = 2.216;

/// Laminar closure after Drela & Giles: `(H*, Cf, 2CD/H*)` for shape factor `h` and
/// `Re_theta`.
pub(crate) fn laminar_closure(h: f64, rt: f64) -> (f64, f64, f64) {
    let rt = rt.max(1.0);
    let hs = if h < 4.0 {
        1.515 + 0.076 * (4.0 - h).powi(2) / h
    } else {
        1.515 + 0.040 * (h - 4.0).powi(2) / h
    };
    let cf = if h < 7.4 {
        2.0 * (-0.067 + 0.01977 * (7.4 - h).powi(2) / (h - 1.0)) / rt
    } else {
        2.0 * (-0.067 + 0.022 * (1.0 - 1.4 / (h - 6.0)).powi(2)) / rt
    };
    let d = if h < 4.0 {
        0.207 + 0.00205 * (4.0 - h).powf(5.5)
    } else {
        let x = (h - 4.0).powi(2);
        0.207 - 0.0016 * x / (1.0 + 0.02 * x)
    };
    (hs, cf, d / rt)
}

/// Envelope amplification rate `dn/ds` (Drela & Giles) with a smooth onset around the
/// critical Reynolds number.
pub(crate) fn amplification_rate(h: f64, theta: f64, rt: f64) -> f64 {
    let hc = h.clamp(1.05, 20.0);
    let hm = hc.min(4.0);
    let log_crit = {
        let a = 2.492 * (1.0 / (hm - 1.0)).powf(0.43);
        let b = 0.7 * ((14.0 / (hm - 1.0) - 9.24).tanh() + 1.0);
        a + b
    };
    let onset = 0.5 * (1.0 + ((rt.max(1.0).log10() - log_crit) / 0.04).tanh());
    if onset < 1e-12 {
        return 0.0;
    }
    let dn_drt = 0.01 * ((2.4 * hc - 3.7 + 2.5 * (1.5 * hc - 4.65).tanh()).powi(2) + 0.25).sqrt();
    // (m + 1) / 2 * l(H): growth of Re_theta per theta of the Falkner-Skan profiles
    let hmi = 1.0 / (hc - 1.0);
    let af = -0.05 + 2.7 * hmi - 5.5 * hmi * hmi + 3.0 * hmi * hmi * hmi;
    (onset * dn_drt * af / theta.max(1e-9)).max(0.0)
}

/// Source terms of one node: `(H*, Cf/(2 theta), (2CD/H* - Cf/2)/theta)`.
fn laminar_terms(nd: &Node, p: &Params) -> (f64, f64, f64) {
    let h = nd.h();
    let rt = p.re * nd.ue * nd.theta;
    let (hs, cf, di) = laminar_closure(h, rt);
    (hs, 0.5 * cf / nd.theta, (di - 0.5 * cf) / nd.theta)
}

/// Turbulent (or wake) closure of one node with `C_tau = s1`.
fn turbulent_closure(nd: &Node, p: &Params, wake: bool) -> turbulent::Closure {
    let st = TurbState {
        theta: nd.theta,
        h: nd.h().max(1.05),
        ctau: nd.s1.max(1e-8),
    };
    let mut c = turbulent::closure(&st, p.re, nd.ue);
    if wake {
        // No wall friction; two free shear layers
        c.di = 2.0 * (c.di - c.cf * c.us / c.hs);
        c.cf = 0.0;
    }
    c
}

/// Residuals of the interval `a -> b`. `ft` is the laminar fraction of a transition interval
/// (ignored otherwise).
pub(crate) fn residuals(
    a: &Node,
    b: &Node,
    ds: f64,
    regime: Regime,
    ft: f64,
    p: &Params,
) -> [f64; 3] {
    let lnu = (b.ue.max(1e-6) / a.ue.max(1e-6)).ln();
    let (ha, hb) = (a.h(), b.h());
    let hm = 0.5 * (ha + hb);
    let mom_lhs = (b.theta / a.theta).ln() + (hm + 2.0) * lnu;
    let dlnue = lnu / ds;
    match regime {
        Regime::Laminar => {
            let (hsa, fa, ga) = laminar_terms(a, p);
            let (hsb, fb, gb) = laminar_terms(b, p);
            let rate_a = amplification_rate(ha, a.theta, p.re * a.ue * a.theta);
            let rate_b = amplification_rate(hb, b.theta, p.re * b.ue * b.theta);
            [
                b.s1 - a.s1 - ds * 0.5 * (rate_a + rate_b),
                mom_lhs - ds * 0.5 * (fa + fb),
                (hsb / hsa).ln() - (hm - 1.0) * lnu - ds * 0.5 * (ga + gb),
            ]
        }
        Regime::Turbulent | Regime::Wake => {
            let wake = regime == Regime::Wake;
            let (ca, cb) = (turbulent_closure(a, p, wake), turbulent_closure(b, p, wake));
            let sta = TurbState {
                theta: a.theta,
                h: ha.max(1.05),
                ctau: a.s1.max(1e-8),
            };
            let stb = TurbState {
                theta: b.theta,
                h: hb.max(1.05),
                ctau: b.s1.max(1e-8),
            };
            let ra = turbulent::lag_rate(&sta, &ca, dlnue) / sta.ctau;
            let rb = turbulent::lag_rate(&stb, &cb, dlnue) / stb.ctau;
            [
                (stb.ctau / sta.ctau).ln() - ds * 0.5 * (ra + rb),
                mom_lhs - ds * 0.25 * (ca.cf / a.theta + cb.cf / b.theta),
                (cb.hs / ca.hs).ln()
                    - (hm - 1.0) * lnu
                    - ds * 0.5
                        * ((ca.di - 0.5 * ca.cf) / a.theta + (cb.di - 0.5 * cb.cf) / b.theta),
            ]
        }
        Regime::Transition => {
            let ft = ft.clamp(0.0, 1.0);
            // Laminar part (closure of both end states)
            let (hsa_l, fa_l, ga_l) = laminar_terms(a, p);
            let (hsb_l, fb_l, gb_l) = laminar_terms(b, p);
            // Turbulent part; node a gets the shear stress at transition
            let ctr = turbulent::ctau_at_transition(a.theta, ha.clamp(1.4, 2.5), p.re, a.ue);
            let a_t = Node { s1: ctr, ..*a };
            let (ca, cb) = (
                turbulent_closure(&a_t, p, false),
                turbulent_closure(b, p, false),
            );
            let stb = TurbState {
                theta: b.theta,
                h: hb.max(1.05),
                ctau: b.s1.max(1e-8),
            };
            let rb = turbulent::lag_rate(&stb, &cb, dlnue) / stb.ctau;
            let ctr_b = turbulent::ctau_at_transition(b.theta, hb.clamp(1.4, 2.5), p.re, b.ue);
            let f_lam = 0.5 * (fa_l + fb_l);
            let f_turb = 0.25 * (ca.cf / a.theta + cb.cf / b.theta);
            let en_lam = (hsb_l / hsa_l).ln() - (hm - 1.0) * lnu - ds * 0.5 * (ga_l + gb_l);
            let en_turb = (cb.hs / ca.hs).ln()
                - (hm - 1.0) * lnu
                - ds * 0.5 * ((ca.di - 0.5 * ca.cf) / a.theta + (cb.di - 0.5 * cb.cf) / b.theta);
            [
                (stb.ctau / ctr_b).ln() - (1.0 - ft) * ds * rb,
                mom_lhs - ds * (ft * f_lam + (1.0 - ft) * f_turb),
                ft * en_lam + (1.0 - ft) * en_turb,
            ]
        }
    }
}

/// Laminar fraction of an interval in which transition occurs: free transition where the
/// predicted amplification reaches `n_crit`, forced transition at arc length `s_forced`
/// (relative to `a`), whichever comes first.
pub(crate) fn transition_fraction(a: &Node, b: &Node, ds: f64, p: &Params, s_forced: f64) -> f64 {
    let rate_a = amplification_rate(a.h(), a.theta, p.re * a.ue * a.theta);
    let lam_b = Node { s1: a.s1, ..*b };
    let rate_b = amplification_rate(lam_b.h(), b.theta, p.re * b.ue * b.theta);
    let dn = ds * 0.5 * (rate_a + rate_b);
    let free = if dn > 1e-12 {
        (p.n_crit - a.s1) / dn
    } else {
        1.0
    };
    free.min(s_forced / ds).clamp(0.0, 1.0)
}

/// Residuals and their derivatives with respect to
/// `(a.s1, a.theta, a.m, a.ue, b.s1, b.theta, b.m, b.ue)` (finite differences).
pub(crate) fn jacobian(
    a: &Node,
    b: &Node,
    ds: f64,
    regime: Regime,
    ft: f64,
    p: &Params,
) -> ([f64; 3], [[f64; 8]; 3]) {
    let r0 = residuals(a, b, ds, regime, ft, p);
    let mut jac = [[0.0; 8]; 3];
    fn field(nd: &mut Node, idx: usize) -> &mut f64 {
        match idx {
            0 => &mut nd.s1,
            1 => &mut nd.theta,
            2 => &mut nd.m,
            _ => &mut nd.ue,
        }
    }
    for k in 0..8 {
        let (mut a1, mut b1) = (*a, *b);
        let v = if k < 4 {
            field(&mut a1, k)
        } else {
            field(&mut b1, k - 4)
        };
        let h = 1e-6 * v.abs().max(1e-8);
        *v += h;
        let r1 = residuals(&a1, &b1, ds, regime, ft, p);
        for i in 0..3 {
            jac[i][k] = (r1[i] - r0[i]) / h;
        }
    }
    (r0, jac)
}

/// Initial node at the first station (arc length `s` from the stagnation point): Thwaites /
/// Hiemenz stagnation-point flow with `u_e ~ s`.
pub(crate) fn stagnation_node(s: f64, ue: f64, re: f64) -> Node {
    let theta = (0.075 * s / (re * ue.max(1e-6))).sqrt();
    Node {
        s1: 0.0,
        theta,
        m: ue * H_STAGNATION * theta,
        ue,
    }
}

/// Solve a 3x3 linear system (Gaussian elimination with partial pivoting).
fn solve3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for c in 0..3 {
        let piv = (c..3).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[piv][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..3 {
            let f = a[r][c] / a[c][c];
            for k in c..3 {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = [0.0; 3];
    for r in (0..3).rev() {
        let s: f64 = (r + 1..3).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    Some(x)
}

/// Solve the interval equations for node `b` (edge velocity prescribed) by Newton's method,
/// starting from `guess`.
pub(crate) fn solve_interval(
    a: &Node,
    guess: Node,
    ds: f64,
    regime: Regime,
    ft: f64,
    p: &Params,
) -> Option<Node> {
    let mut b = guess;
    for _ in 0..40 {
        let (r, j) = jacobian(a, &b, ds, regime, ft, p);
        let m = [
            [j[0][4], j[0][5], j[0][6]],
            [j[1][4], j[1][5], j[1][6]],
            [j[2][4], j[2][5], j[2][6]],
        ];
        let dx = solve3(m, [-r[0], -r[1], -r[2]])?;
        // Limit relative changes of theta and m to keep the iterate physical
        let mut lim: f64 = 1.0;
        lim = lim.min(0.5 * b.theta / dx[1].abs().max(1e-300));
        lim = lim.min(0.5 * b.m / dx[2].abs().max(1e-300));
        if regime != Regime::Laminar {
            lim = lim.min(0.5 * b.s1 / dx[0].abs().max(1e-300));
        }
        let lim = lim.min(1.0);
        b.s1 += lim * dx[0];
        b.theta += lim * dx[1];
        b.m += lim * dx[2];
        let rel = (dx[1] / b.theta).abs().max((dx[2] / b.m).abs());
        if rel < 1e-10 {
            return Some(b);
        }
    }
    None
}

/// Largest shape factor of the direct march (laminar / turbulent); beyond it the march
/// switches to inverse mode.
const H_DIRECT_LAMINAR: f64 = 3.8;
const H_DIRECT_TURBULENT: f64 = 2.5;

/// Solve the interval equations for node `b` with the shape factor prescribed (`h_target`)
/// and the edge velocity free (inverse mode).
fn solve_interval_inverse(
    a: &Node,
    guess: Node,
    ds: f64,
    regime: Regime,
    ft: f64,
    h_target: f64,
    p: &Params,
) -> Option<Node> {
    let build = |x: [f64; 3]| Node {
        s1: x[0],
        theta: x[1],
        m: x[2] * h_target * x[1],
        ue: x[2],
    };
    let mut x = [guess.s1, guess.theta, guess.ue];
    for _ in 0..40 {
        let r = residuals(a, &build(x), ds, regime, ft, p);
        let mut jac = [[0.0; 3]; 3];
        for k in 0..3 {
            let mut x1 = x;
            let h = 1e-6 * x1[k].abs().max(1e-8);
            x1[k] += h;
            let r1 = residuals(a, &build(x1), ds, regime, ft, p);
            for i in 0..3 {
                jac[i][k] = (r1[i] - r[i]) / h;
            }
        }
        let dx = solve3(jac, [-r[0], -r[1], -r[2]])?;
        let mut lim: f64 = 1.0;
        lim = lim.min(0.5 * x[1] / dx[1].abs().max(1e-300));
        lim = lim.min(0.2 * x[2] / dx[2].abs().max(1e-300));
        if regime != Regime::Laminar {
            lim = lim.min(0.5 * x[0] / dx[0].abs().max(1e-300));
        }
        for k in 0..3 {
            x[k] += lim * dx[k];
        }
        if (dx[1] / x[1]).abs().max((dx[2] / x[2]).abs()) < 1e-10 {
            return Some(build(x));
        }
    }
    None
}

/// Interval solution with the edge velocity prescribed; falls back to inverse mode (target
/// shape factor rising slowly in laminar, relaxing in turbulent separated flow) where the
/// direct problem is singular (separation).
fn solve_interval_any(
    a: &Node,
    guess: Node,
    ds: f64,
    regime: Regime,
    ft: f64,
    p: &Params,
) -> Option<Node> {
    let h_max = if regime == Regime::Laminar {
        H_DIRECT_LAMINAR
    } else {
        H_DIRECT_TURBULENT
    };
    if let Some(b) = solve_interval(a, guess, ds, regime, ft, p)
        && b.h() <= h_max
    {
        return Some(b);
    }
    let ha = a.h();
    let h_target = if regime == Regime::Laminar {
        ha.max(h_max) + 0.03 * ds / a.theta
    } else {
        (ha - 0.15 * ds / a.theta).max(h_max)
    };
    solve_interval_inverse(a, guess, ds, regime, ft, h_target, p)
}

/// Direct march (edge velocity prescribed) along stations `(s, u_e)` measured from the
/// stagnation point; returns the nodes and the regime of each node (index 0: laminar start).
/// In separated regions the march switches to inverse mode, so the edge velocity of the
/// returned nodes may differ from the prescribed one there.
pub(crate) fn march_direct(
    stations: &[(f64, f64)],
    p: &Params,
    s_forced: f64,
) -> Option<(Vec<Node>, Vec<Regime>)> {
    let (s0, ue0) = stations[0];
    let mut nodes = vec![stagnation_node(s0, ue0, p.re)];
    let mut regimes = vec![Regime::Laminar];
    let mut turbulent = false;
    for k in 1..stations.len() {
        let a = nodes[k - 1];
        let (s, ue) = stations[k];
        let ds = s - stations[k - 1].0;
        let guess = Node { ue, ..a };
        let (regime, ft, guess) = if turbulent {
            (Regime::Turbulent, 1.0, guess)
        } else {
            // Try laminar first, then check for transition within the interval
            let lam = solve_interval_any(&a, guess, ds, Regime::Laminar, 1.0, p)?;
            let ft = transition_fraction(&a, &lam, ds, p, s_forced - stations[k - 1].0);
            if ft >= 1.0 && lam.s1 < p.n_crit && s < s_forced {
                nodes.push(lam);
                regimes.push(Regime::Laminar);
                continue;
            }
            let ctr = turbulent::ctau_at_transition(lam.theta, lam.h().clamp(1.4, 2.5), p.re, ue);
            (Regime::Transition, ft, Node { s1: ctr, ..lam })
        };
        let b = solve_interval_any(&a, guess, ds, regime, ft, p)?;
        turbulent = true;
        nodes.push(b);
        regimes.push(regime);
    }
    Some((nodes, regimes))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat_plate(n: usize, s_end: f64) -> Vec<(f64, f64)> {
        // Geometric spacing from s = 1e-4
        let r = (s_end / 1e-4_f64).powf(1.0 / (n as f64 - 1.0));
        (0..n).map(|k| (1e-4 * r.powi(k as i32), 1.0)).collect()
    }

    #[test]
    fn blasius_flat_plate() {
        let p = Params {
            re: 1e6,
            n_crit: 1e9,
        };
        let (nodes, _) = march_direct(&flat_plate(120, 1.0), &p, f64::INFINITY).unwrap();
        let end = nodes.last().unwrap();
        let theta_blasius = 0.664 / 1e3;
        assert!(
            (end.theta / theta_blasius - 1.0).abs() < 0.03,
            "theta {}",
            end.theta
        );
        assert!((end.h() - 2.59).abs() < 0.05, "H {}", end.h());
    }

    #[test]
    fn turbulent_flat_plate_matches_explicit_march() {
        let p = Params {
            re: 1e6,
            n_crit: 9.0,
        };
        let stations = flat_plate(150, 1.0);
        // Forced transition at s = 0.05
        let (nodes, regimes) = march_direct(&stations, &p, 0.05).unwrap();
        let k_tr = regimes
            .iter()
            .position(|&r| r == Regime::Transition)
            .unwrap();
        assert!((stations[k_tr].0 - 0.05).abs() < 0.01);
        // Explicit reference march with the same closure from the transition node on
        let mut st = TurbState {
            theta: nodes[k_tr].theta,
            h: nodes[k_tr].h(),
            ctau: nodes[k_tr].s1,
        };
        for k in k_tr + 1..stations.len() {
            turbulent::step_direct(&mut st, p.re, 1.0, 0.0, stations[k].0 - stations[k - 1].0);
        }
        let end = nodes.last().unwrap();
        assert!(
            (end.theta / st.theta - 1.0).abs() < 0.03,
            "theta {} vs {}",
            end.theta,
            st.theta
        );
        assert!((end.h() - st.h).abs() < 0.03, "H {} vs {}", end.h(), st.h);
    }

    #[test]
    fn free_transition_on_flat_plate() {
        // Blasius boundary layer: the e^9 envelope criterion gives Re_x of about 3e6
        let p = Params {
            re: 1e7,
            n_crit: 9.0,
        };
        let stations = flat_plate(200, 1.0);
        let (_, regimes) = march_direct(&stations, &p, f64::INFINITY).unwrap();
        let k_tr = regimes
            .iter()
            .position(|&r| r == Regime::Transition)
            .unwrap();
        let re_x = 1e7 * stations[k_tr].0;
        assert!(
            (2.4e6..3.6e6).contains(&re_x),
            "transition at Re_x {re_x:.3e}"
        );
    }

    /// Direct march on NACA 0012 (alpha = 0, Re = 1e6) with the inviscid edge velocity:
    /// transition location and Squire-Young drag close to XFOIL (x_tr = 0.687, Cd = 0.00540;
    /// without viscous coupling the adverse pressure gradient is steeper, so transition comes
    /// somewhat earlier and the drag is a little higher).
    #[test]
    fn naca0012_inviscid_edge_velocity_march() {
        use crate::catalog::builtin_airfoil;
        use crate::panel::PanelSolver;
        let s = PanelSolver::new(builtin_airfoil("0012", 160).unwrap()).unwrap();
        let inv = s.solve_alpha(0.0, 0.0);
        let p = Params {
            re: 1e6,
            n_crit: 9.0,
        };
        let upper: Vec<usize> = (0..=inv.stag_index)
            .rev()
            .filter(|&i| inv.stag_s - s.airfoil.s[i] > 1e-6)
            .collect();
        let stations: Vec<(f64, f64)> = upper
            .iter()
            .map(|&i| (inv.stag_s - s.airfoil.s[i], -inv.gamma[i]))
            .collect();
        let (nodes, regimes) = march_direct(&stations, &p, f64::INFINITY).unwrap();
        let k_tr = regimes
            .iter()
            .position(|&r| r == Regime::Transition)
            .unwrap();
        let x_tr = s.airfoil.points[upper[k_tr]].x;
        let te = nodes.last().unwrap();
        let cd = 2.0 * 2.0 * te.theta * te.ue.powf(0.5 * (te.h() + 5.0));
        println!(
            "x_tr {x_tr:.3} theta_te {:.5} H_te {:.3} cd {cd:.5}",
            te.theta,
            te.h()
        );
        assert!((0.55..0.75).contains(&x_tr), "transition at x {x_tr}");
        assert!((0.0045..0.0060).contains(&cd), "Cd {cd}");
    }

    #[test]
    fn jacobian_matches_residual_change() {
        let p = Params {
            re: 1e6,
            n_crit: 9.0,
        };
        let a = Node {
            s1: 0.01,
            theta: 0.002,
            m: 0.0028,
            ue: 1.1,
        };
        let b = Node {
            s1: 0.012,
            theta: 0.0022,
            m: 0.0033,
            ue: 1.05,
        };
        let (r0, j) = jacobian(&a, &b, 0.02, Regime::Turbulent, 1.0, &p);
        let b2 = Node {
            theta: b.theta * 1.001,
            ..b
        };
        let r1 = residuals(&a, &b2, 0.02, Regime::Turbulent, 1.0, &p);
        for i in 0..3 {
            let pred = r0[i] + j[i][5] * b.theta * 0.001;
            assert!((pred - r1[i]).abs() < 1e-4 * (1.0 + r1[i].abs()));
        }
    }
}
