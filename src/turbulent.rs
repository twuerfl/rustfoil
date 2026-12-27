// SPDX-License-Identifier: MIT OR Apache-2.0

//! Turbulent integral boundary layer with the dissipation (kinetic-energy) closure and
//! shear-stress lag equation published by Drela & Giles (AIAA J. 25(10), 1987) and Drela
//! (XFOIL, 1989), incompressible form.
//!
//! State: momentum thickness `theta`, shape factor `H = delta*/theta` and the maximum shear
//! stress coefficient `ctau`. Equations along the arc length `s`:
//!
//! - momentum:        `theta' = Cf/2 - (H + 2) theta U'`, with `U' = u_e'/u_e`
//! - kinetic energy:  `theta H*' = H* (2 C_D / H* - Cf/2) + H* (H - 1) theta U'`
//! - lag:             `(delta/ctau) ctau' = K (sqrt(ctau_eq) - sqrt(ctau))
//!                     + 2 delta ((Cf/2 - ((H-1)/(A H))^2) / (B delta*) - U')`
//!
//! In direct mode `u_e` is prescribed. Near separation `dH*/dH -> 0` and the direct problem
//! becomes singular, so the separated part is solved in inverse mode with prescribed `delta*`
//! and `u_e` as unknown.

use crate::study;

/// G-beta locus constants A, B (equilibrium flows) and lag constant K.
pub(crate) const GA: f64 = 6.70;
pub(crate) const GB: f64 = 0.75;
pub(crate) const GC: f64 = 18.0;
/// Gain of the constant B at high `Re_theta` in `TurbulentClosure::Measured`. The only fitted
/// constant of that closure (`examples/stall_fit.rs`, group `fit`).
pub(crate) const GB_GAIN: f64 = 0.35;
pub(crate) const K_LAG: f64 = 5.6;

/// Shape-factor limits.
const H_MIN: f64 = 1.05;

/// Largest shape factor of the inverse march (strongly separated flow).
const H_INVERSE_MAX: f64 = 6.0;

/// Largest shape factor of the direct march: beyond the H*(H) minimum the direct problem is
/// ill-posed (separated flow is handled by the inverse march).
const H_DIRECT_MAX: f64 = 4.0;

/// Turbulent boundary-layer state.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TurbState {
    pub theta: f64,
    pub h: f64,
    pub ctau: f64,
    /// Constant B of the G-beta locus in the closure of this state
    /// (`TurbulentClosure::g_b`).
    pub g_b: LocusB,
}

/// Kinetic-energy shape factor `H*(H, Re_theta)`.
pub(crate) fn hstar(h: f64, re_theta: f64) -> f64 {
    let rt = re_theta.max(200.0);
    let h0 = if rt > 400.0 { 3.0 + 400.0 / rt } else { 4.0 };
    if h < h0 {
        let hr = (h0 - h) / (h0 - 1.0);
        (0.5 - 4.0 / rt) * hr * hr * 1.5 / (h + 0.5) + 1.5 + 4.0 / rt
    } else {
        let grt = rt.ln();
        let hdif = h - h0;
        let rtmp = h - h0 + 4.0 / grt;
        hdif * hdif * (0.007 * grt / (rtmp * rtmp) + 0.015 / h) + 1.5 + 4.0 / rt
    }
}

fn hstar_slope(h: f64, re_theta: f64) -> f64 {
    const EPS: f64 = 1e-4;
    (hstar(h + EPS, re_theta) - hstar(h - EPS, re_theta)) / (2.0 * EPS)
}

/// Turbulent skin friction `Cf(H, Re_theta)` (based on the local edge velocity); negative in
/// separated flow.
pub(crate) fn cf(h: f64, re_theta: f64) -> f64 {
    let grt = re_theta.max(200.0).ln();
    let arg = (-1.33 * h).max(-20.0);
    0.3 * arg.exp() * (grt / std::f64::consts::LN_10).powf(-1.74 - 0.31 * h)
        + 0.00011 * ((4.0 - h / 0.875).tanh() - 1.0)
}

/// Closure quantities at one state.
pub(crate) struct Closure {
    pub hs: f64,
    pub hs_h: f64,
    pub cf: f64,
    /// Dissipation coefficient `2 C_D / H*`.
    pub di: f64,
    /// Square root of the equilibrium shear stress coefficient.
    pub cq: f64,
    /// Boundary-layer thickness.
    pub delta: f64,
    pub us: f64,
    /// Constant B of the G-beta locus at this state.
    pub g_b: f64,
}

/// Constant B of the G-beta locus, `b (1 + gain w(Re_theta))` with the relative strength `w` of
/// the wake component (`wake_strength`); `gain = 0` for the published constant.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LocusB {
    pub b: f64,
    pub gain: f64,
}

impl LocusB {
    fn at(self, re_theta: f64) -> f64 {
        if self.gain == 0.0 {
            return self.b;
        }
        self.b * (1.0 + self.gain * wake_strength(re_theta))
    }
}

/// Strength of the wake component of the turbulent velocity profile (Coles' parameter Pi)
/// relative to its value at high Reynolds numbers: 0 up to `Re_theta = 425`, 0.64 at 2000,
/// 0.94 at 6000. Form of Cebeci & Smith with the constants of Hasan, Larsson, Pirozzoli &
/// Pecnik (arXiv 2307.02199, eq. 5), fitted there to DNS at zero pressure gradient.
pub(crate) fn wake_strength(re_theta: f64) -> f64 {
    let z = (re_theta / 425.0 - 1.0).max(0.0);
    1.0 - (-0.243 * z.sqrt() - 0.15 * z).exp()
}

pub(crate) fn closure(st: &TurbState, re: f64, ue: f64) -> Closure {
    let k = study::current();
    let h = st.h;
    let rt = (re * ue * st.theta).max(200.0);
    let hs = hstar(h, rt);
    let hs_h = hstar_slope(h, rt);
    let cf = cf(h, rt);
    let g_b = st.g_b.at(rt);
    // Normalized wall slip velocity
    let us = (0.5 * hs * (1.0 - (h - 1.0) / (g_b * h))).clamp(0.0, 0.98);
    let di = (cf * us + 2.0 * st.ctau * (0.995 - us) + 0.30 * (0.995 - us).powi(2) / rt) / hs;
    let hkc = (h - 1.0 - k.g_c / rt).max(0.01);
    let ctcon = 0.5 / (k.g_a * k.g_a * g_b);
    let cq = (ctcon * hs * (h - 1.0) * hkc * hkc / ((1.0 - us).max(0.01) * h * h * h)).sqrt();
    let dstar = h * st.theta;
    let delta = ((3.15 + 1.72 / (h - 1.0).max(0.05)) * st.theta + dstar).min(12.0 * st.theta);
    Closure {
        hs,
        hs_h,
        cf,
        di,
        cq,
        delta,
        us,
        g_b,
    }
}

/// Shear-stress coefficient at transition (fraction of the equilibrium value).
pub(crate) fn ctau_at_transition(theta: f64, h: f64, re: f64, ue: f64, g_b: LocusB) -> f64 {
    let st = TurbState {
        theta,
        h,
        ctau: 0.0,
        g_b,
    };
    let c = closure(&st, re, ue);
    let ctr = 1.8 * (-3.3 / (h - 1.0).max(0.05)).exp();
    // sqrt(ctau) starts at ctr * sqrt(ctau_eq)
    (ctr * ctr * c.cq * c.cq).max(1e-7)
}

pub(crate) fn lag_rate(st: &TurbState, c: &Closure, dlnue: f64) -> f64 {
    let par = study::current();
    let k = par.k_lag * 1.333 / (1.0 + c.us);
    let eq = ((st.h - 1.0) / (par.g_a * st.h)).powi(2);
    let dstar = st.h * st.theta;
    st.ctau / c.delta * k * (c.cq - st.ctau.sqrt())
        + 2.0 * st.ctau * ((0.5 * c.cf - eq) / (c.g_b * dstar) - dlnue)
}

/// Largest sub-step for the explicit integration: changes per sub-step are limited to
/// 0.05 in H, 10 % in theta, 30 % in ctau and 10 % in u_e (the equations are stiff right after
/// transition, where H relaxes quickly).
fn substep(
    remaining: f64,
    dh: f64,
    dtheta: f64,
    theta: f64,
    dctau: f64,
    ctau: f64,
    dlnue: f64,
) -> f64 {
    let mut dt = remaining;
    dt = dt.min(0.05 / dh.abs().max(1e-12));
    dt = dt.min(0.1 * theta / dtheta.abs().max(1e-12));
    dt = dt.min(0.3 * (ctau + 1e-5) / dctau.abs().max(1e-12));
    dt = dt.min(0.1 / dlnue.abs().max(1e-12));
    dt.max(remaining * 1e-3)
}

/// Direct-mode step of length `ds` with prescribed `u_e` and `U' = u_e'/u_e`.
pub(crate) fn step_direct(st: &mut TurbState, re: f64, ue: f64, dlnue: f64, ds: f64) {
    let mut remaining = ds;
    while remaining > 1e-12 {
        let c = closure(st, re, ue);
        let dtheta = 0.5 * c.cf - (st.h + 2.0) * st.theta * dlnue;
        // dH*/dH vanishes at the H*(H) minimum (separation); keep it bounded away from zero
        // so the direct march stays regular (the separated part is solved in inverse mode).
        let hs_h = c.hs_h.min(-0.02);
        let rhs = c.hs * (c.di - 0.5 * c.cf) + c.hs * (st.h - 1.0) * st.theta * dlnue;
        let dh = rhs / (st.theta * hs_h);
        let dctau = lag_rate(st, &c, dlnue);
        let dt = substep(remaining, dh, dtheta, st.theta, dctau, st.ctau, 0.0);
        st.theta = (st.theta + dtheta * dt).max(1e-6);
        st.h = (st.h + dh * dt).clamp(H_MIN, H_DIRECT_MAX);
        st.ctau = (st.ctau + dctau * dt).clamp(1e-7, 0.25);
        remaining -= dt;
    }
}

/// Inverse-mode step of length `ds` with prescribed `delta*' = d_slope`; updates `u_e`.
pub(crate) fn step_inverse(st: &mut TurbState, ue: &mut f64, re: f64, d_slope: f64, ds: f64) {
    let mut remaining = ds;
    while remaining > 1e-12 {
        let c = closure(st, re, *ue);
        let (h, th) = (st.h, st.theta);
        // Unknowns U' and H' (theta' = (delta*' - theta H') / H):
        //   (H + 2) theta U' - (theta / H) H' = Cf/2 - delta*'/H
        //   -H* (H - 1) theta U' + theta H*_H H' = H* (2CD/H* - Cf/2)
        let a11 = (h + 2.0) * th;
        let a12 = -th / h;
        let a21 = -c.hs * (h - 1.0) * th;
        let a22 = th * c.hs_h;
        let b1 = 0.5 * c.cf - d_slope / h;
        let b2 = c.hs * (c.di - 0.5 * c.cf);
        let det = a11 * a22 - a12 * a21;
        let mut dlnue = (b1 * a22 - a12 * b2) / det;
        let mut dh = (a11 * b2 - a21 * b1) / det;
        let mut dtheta = (d_slope - th * dh) / h;
        if h >= H_INVERSE_MAX - 1e-9 && dh > 0.0 {
            // Shape factor held at its limit: the energy equation with H' = 0 gives U', the
            // momentum equation theta'; delta* then follows from the boundary layer itself
            // (clamping H alone would break momentum conservation).
            dh = 0.0;
            dlnue = -(c.di - 0.5 * c.cf) / ((h - 1.0) * th);
            dtheta = 0.5 * c.cf - (h + 2.0) * th * dlnue;
        }
        let dctau = lag_rate(st, &c, dlnue);
        let dt = substep(remaining, dh, dtheta, th, dctau, st.ctau, dlnue);
        *ue = (*ue * (dlnue * dt).exp()).max(0.05);
        st.theta = (th + dtheta * dt).max(1e-6);
        st.h = (h + dh * dt).clamp(H_MIN, H_INVERSE_MAX);
        st.ctau = (st.ctau + dctau * dt).clamp(1e-7, 0.25);
        remaining -= dt;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PUBLISHED: LocusB = LocusB { b: GB, gain: 0.0 };

    #[test]
    fn wake_strength_from_zero_to_one() {
        assert_eq!(wake_strength(200.0), 0.0);
        assert_eq!(wake_strength(425.0), 0.0);
        assert!((wake_strength(2000.0) - 0.64).abs() < 0.01);
        assert!((wake_strength(6000.0) - 0.94).abs() < 0.01);
        assert!(wake_strength(1e5) > 0.999);
    }

    #[test]
    fn flat_plate_turbulent_growth() {
        // Zero pressure gradient, Re = 1e6: H should settle near 1.4 and Cf near the
        // flat-plate value 0.0592 Re_x^-0.2 ~ 0.0037 at x = 0.5.
        let re = 1e6;
        let mut st = TurbState {
            theta: 2e-4,
            h: 1.6,
            ctau: 0.0,
            g_b: PUBLISHED,
        };
        st.ctau = ctau_at_transition(st.theta, st.h, re, 1.0, PUBLISHED);
        let ds = 1e-3;
        for _ in 0..450 {
            step_direct(&mut st, re, 1.0, 0.0, ds);
        }
        let c = cf(st.h, re * st.theta);
        assert!((1.3..1.5).contains(&st.h), "H = {}", st.h);
        assert!((0.003..0.0045).contains(&c), "Cf = {c}");
    }

    #[test]
    fn inverse_reproduces_direct() {
        // Feed the delta* growth of a direct march into the inverse march: u_e must stay ~1.
        let re = 1e6;
        let st0 = TurbState {
            theta: 1e-3,
            h: 1.45,
            ctau: 0.01,
            g_b: PUBLISHED,
        };
        let (mut a, mut b) = (st0, st0);
        let mut ue = 1.0;
        let ds = 1e-3;
        for _ in 0..200 {
            let d0 = a.h * a.theta;
            step_direct(&mut a, re, 1.0, 0.0, ds);
            let slope = (a.h * a.theta - d0) / ds;
            step_inverse(&mut b, &mut ue, re, slope, ds);
        }
        assert!((ue - 1.0).abs() < 0.02, "ue = {ue}");
        assert!((a.h - b.h).abs() < 0.05, "H {} vs {}", a.h, b.h);
    }
}
