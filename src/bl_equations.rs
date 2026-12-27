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

use crate::boundary_layer::TurbulentClosure;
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
        (self.m / (self.ue.max(1e-6) * self.theta.max(1e-12))).max(H_FLOOR)
    }
}

/// Parameters shared by all intervals.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Params {
    pub re: f64,
    pub n_crit: f64,
    /// Largest shape factor used for the shear stress at transition.
    pub h_tr_max: f64,
    /// Amplitude of the additional amplification in separated laminar flow.
    pub af_sep: f64,
    /// Factor on the shear stress at transition.
    pub ctau_tr_factor: f64,
    /// Share of the upwind weighting of the energy-equation source in turbulent intervals
    /// (`energy_weight`): 0 in the actual scheme, up to 1 in a stage of the cascade.
    pub energy_upwind: f64,
    /// Constant B of the G-beta locus (`TurbulentClosure::g_b`).
    pub g_b: turbulent::LocusB,
}

impl Params {
    pub(crate) fn new(re: f64, n_crit: f64) -> Self {
        Self {
            re,
            n_crit,
            h_tr_max: H_TR_MAX,
            af_sep: AF_SEP,
            ctau_tr_factor: crate::study::current().ctau_tr_factor,
            energy_upwind: crate::study::current().energy_upwind,
            g_b: TurbulentClosure::Published.g_b(),
        }
    }
}

/// Additional amplification in separated laminar flow, `AF_SEP exp(-AF_SEP_DECAY / (H - 1))`
/// in the factor `(m + 1)/2 l(H)` of the envelope method. Calibrated with XFOIL 6.99
/// (black box) transition locations in leading-edge and flap-hinge separation bubbles
/// (`tools/xtr_scan.py`); without it transition in bubbles comes too late.
pub(crate) const AF_SEP: f64 = 0.1;
const AF_SEP_DECAY: f64 = 15.0;

/// Break points of the laminar `H*(H)` and `Cf(H)` fits.
const LAM_HS_BREAK: f64 = 3.97162;
const LAM_CF_BREAK: f64 = 5.49715;

/// Fixed-point iterations for the transition point within an interval.
const TRANSITION_ITERATIONS: usize = 8;

/// Largest shape factor used for the shear stress at transition.
pub(crate) const H_TR_MAX: f64 = 10.0;

/// Factor on the shear stress at transition of the Drela-Giles correlation
/// (`turbulent::ctau_at_transition`). Calibrated with XFOIL 6.99 (black box) behind
/// separation bubbles (`tools/implied_ctau.py`, `tools/xtr_scan.py`): with the full value the
/// turbulent boundary layer behind a bubble keeps too much shear stress and settles on a
/// state with too small a shape factor and too high a friction far downstream.
pub(crate) const CTAU_TR_FACTOR: f64 = 0.5;

/// Weight of the end node in the lag-equation source of a turbulent interval: centred for
/// smooth shape factors, upwind (towards the end node) where the shape factor changes
/// strongly over the interval. With the centred rule the large equilibrium shear stress of
/// the upstream node (e.g. a high shape factor right after transition) drives `C_tau` far
/// above the downstream equilibrium, and the boundary layer overshoots to too small a
/// shape factor.
fn lag_upwind(ha: f64, hb: f64) -> f64 {
    let d2 = ((hb / ha).ln() / LAG_UPWIND_SCALE).powi(2).min(50.0);
    0.5 + 0.5 * d2 / (1.0 + d2)
}

/// Weight of the end node in the energy-equation source of a turbulent interval (surface,
/// transition or wake).
///
/// Behind transition in a short bubble the shape factor relaxes to its equilibrium within a
/// length `l` of some ten momentum thicknesses, while the interval is up to some hundred
/// long. For the model equation `H' = (H_eq - H) / l` and `z = ds / l` the trapezoidal rule
/// gives `(H_b - H_eq) / (H_a - H_eq) = (1 - z/2) / (1 + z/2)`, negative for `z > 2`: the
/// end node overshoots the equilibrium, in the extreme by as much as the start node lay
/// above it, down to shape factors below the lower limit, where the iteration fails. With
/// weight `w` on the end node the ratio is `(1 - (1-w) z) / (1 + w z)`, which tends to
/// `1 - 1/w`, i.e. to zero for `w = 1`. Both weights approximate the same differential
/// equation; the upwind one has the larger error where both work. It uses the function and
/// the scale of the lag equation (`lag_upwind`), so it adds no constant.
fn energy_weight(ha: f64, hb: f64, p: &Params) -> f64 {
    if p.energy_upwind == 0.0 {
        return 0.5;
    }
    0.5 + p.energy_upwind * (lag_upwind(ha, hb) - 0.5)
}

/// Change of `ln H` over an interval at which the lag source is weighted 3/4 : 1/4 towards
/// the end node.
const LAG_UPWIND_SCALE: f64 = 0.3;

/// Shear-stress coefficient at transition for the shape factor `h` (already limited).
pub(crate) fn transition_ctau(theta: f64, h: f64, ue: f64, p: &Params) -> f64 {
    p.ctau_tr_factor * turbulent::ctau_at_transition(theta, h, p.re, ue, p.g_b)
}

/// Smallest shape factor used for the shear stress at transition.
pub(crate) const H_TR_MIN: f64 = 2.1;

/// Lower limit of the shape factor (far wake: H -> 1).
const H_FLOOR: f64 = 1.0005;

/// Shape factor of the stagnation-point (Hiemenz) boundary layer.
const H_STAGNATION: f64 = 2.216;

/// Laminar closure `(H*, Cf, 2CD/H*)` for shape factor `h` and `Re_theta`.
///
/// The dissipation is that of Drela & Giles (1987). `H*(H)` and `Cf(H)` are least-squares
/// fits to boundary-layer output of XFOIL 6.99, used as a black box
/// (`tools/xfoil_closure_fit.py`, `tools/closure_fit.py`; separated branches with
/// laminar-bubble data, `tools/closure_fit_separated.py`): Drela & Giles' functions follow
/// the Falkner-Skan profiles closely, XFOIL's give a lower `Cf` and a higher `H*` in
/// adverse pressure gradients, hence smaller shape factors and later transition.
pub(crate) fn laminar_closure(h: f64, rt: f64) -> (f64, f64, f64) {
    let rt = rt.max(1.0);
    let hs = if h < LAM_HS_BREAK {
        let x = LAM_HS_BREAK - h;
        1.52809 + (0.04913 * x * x + 0.01114 * x * x * x) / h
    } else {
        let x = h - LAM_HS_BREAK;
        1.52809 + 0.01546 * x * x * x / ((x + 1.1114) * h)
    };
    let cf_half = if h < LAM_CF_BREAK {
        0.03645 * (LAM_CF_BREAK - h).powi(3) / (h + 1.0) - 0.03493
    } else {
        -0.03493 + 0.00751 * (1.0 - 1.0 / ((h - LAM_CF_BREAK) / 1.0468 + 1.0)).powi(2)
    };
    let cf = 2.0 * cf_half / rt;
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
pub(crate) fn amplification_rate(h: f64, theta: f64, rt: f64, af_sep: f64) -> f64 {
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
    let af = -0.05 + 2.7 * hmi - 5.5 * hmi * hmi
        + 3.0 * hmi * hmi * hmi
        + af_sep * (-AF_SEP_DECAY * hmi).exp();
    (onset * dn_drt * af / theta.max(1e-9)).max(0.0)
}

/// Source terms of one node: `(H*, Cf/(2 theta), (2CD/H* - Cf/2)/theta)`.
fn laminar_terms(nd: &Node, p: &Params) -> (f64, f64, f64) {
    let h = nd.h();
    let rt = p.re * nd.ue * nd.theta;
    let (hs, cf, di) = laminar_closure(h, rt);
    (hs, 0.5 * cf / nd.theta, (di - 0.5 * cf) / nd.theta)
}

/// Turbulent skin friction not below the laminar one of the same state: at small
/// `Re_theta` (low Reynolds numbers, right behind transition and in reattaching bubbles) the
/// viscous sublayer dominates. Matches XFOIL 6.99's turbulent `Cf` to 1e-6 over
/// `H = 1.2...20` (`tools/xfoil_closure_fit.py --turbulent`); the turbulent correlation
/// alone was up to 2e-4 lower there.
pub(crate) fn turbulent_cf_floor(cf_turb: f64, nd: &Node, p: &Params) -> f64 {
    cf_turb.max(laminar_closure(nd.h(), p.re * nd.ue * nd.theta).1)
}

/// Turbulent (or wake) closure of one node with `C_tau = s1`.
fn turbulent_closure(nd: &Node, p: &Params, wake: bool) -> turbulent::Closure {
    let st = TurbState {
        theta: nd.theta,
        h: nd.h(),
        ctau: nd.s1.max(1e-8),
        g_b: p.g_b,
    };
    let mut c = turbulent::closure(&st, p.re, nd.ue);
    // The wall term of the dissipation with the same friction
    let cf = turbulent_cf_floor(c.cf, nd, p);
    c.di += (cf - c.cf) * c.us / c.hs;
    c.cf = cf;
    if wake {
        // No wall friction; two free shear layers
        c.di = 2.0 * (c.di - c.cf * c.us / c.hs);
        c.cf = 0.0;
    }
    c
}

/// Arc lengths of the end nodes of an interval and of forced transition, measured from the
/// stagnation point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Span {
    pub sa: f64,
    pub sb: f64,
    /// Forced transition (infinite: free transition only).
    pub s_forced: f64,
}

impl Span {
    pub fn new(sa: f64, sb: f64) -> Self {
        Self {
            sa,
            sb,
            s_forced: f64::INFINITY,
        }
    }

    pub fn with_forced(self, s_forced: f64) -> Self {
        Self { s_forced, ..self }
    }

    /// All arc lengths moved by `d` (shift of the stagnation point).
    pub fn shifted(self, d: f64) -> Self {
        Self {
            sa: self.sa + d,
            sb: self.sb + d,
            s_forced: self.s_forced + d,
        }
    }

    pub fn ds(&self) -> f64 {
        self.sb - self.sa
    }

    /// Integral of a source term `f(s)` over the interval, trapezoidal in `ln s`:
    /// `ln(sb/sa) (sa f_a + sb f_b) / 2`. Exact for the `1/s` behaviour near the stagnation
    /// point, where the plain trapezoidal rule in `s` fails on the first, long intervals.
    pub fn integrate(&self, fa: f64, fb: f64) -> f64 {
        self.integrate_weighted(fa, fb, 0.5)
    }

    /// As `integrate`, with weight `w` on the end node `b` (`1 - w` on `a`).
    pub fn integrate_weighted(&self, fa: f64, fb: f64, w: f64) -> f64 {
        (self.sb / self.sa).ln() * ((1.0 - w) * self.sa * fa + w * self.sb * fb)
    }
}

/// Residuals of the interval `a -> b`. In a transition interval the laminar and turbulent
/// source terms are weighted with the laminar fraction from `transition_fraction`.
pub(crate) fn residuals(a: &Node, b: &Node, sp: Span, regime: Regime, p: &Params) -> [f64; 3] {
    let lnu = (b.ue.max(1e-6) / a.ue.max(1e-6)).ln();
    let (ha, hb) = (a.h(), b.h());
    let hm = 0.5 * (ha + hb);
    let mom_lhs = (b.theta / a.theta).ln() + (hm + 2.0) * lnu;
    let dlnue = lnu / sp.ds();
    match regime {
        Regime::Laminar => {
            let (hsa, fa, ga) = laminar_terms(a, p);
            let (hsb, fb, gb) = laminar_terms(b, p);
            let rate_a = amplification_rate(ha, a.theta, p.re * a.ue * a.theta, p.af_sep);
            let rate_b = amplification_rate(hb, b.theta, p.re * b.ue * b.theta, p.af_sep);
            [
                b.s1 - a.s1 - sp.integrate(rate_a, rate_b),
                mom_lhs - sp.integrate(fa, fb),
                (hsb / hsa).ln() - (hm - 1.0) * lnu - sp.integrate(ga, gb),
            ]
        }
        Regime::Turbulent | Regime::Wake => {
            let wake = regime == Regime::Wake;
            let (ca, cb) = (turbulent_closure(a, p, wake), turbulent_closure(b, p, wake));
            let sta = TurbState {
                theta: a.theta,
                h: ha,
                ctau: a.s1.max(1e-8),
                g_b: p.g_b,
            };
            let stb = TurbState {
                theta: b.theta,
                h: hb,
                ctau: b.s1.max(1e-8),
                g_b: p.g_b,
            };
            let ra = turbulent::lag_rate(&sta, &ca, dlnue) / sta.ctau;
            let rb = turbulent::lag_rate(&stb, &cb, dlnue) / stb.ctau;
            [
                (stb.ctau / sta.ctau).ln() - sp.integrate_weighted(ra, rb, lag_upwind(ha, hb)),
                mom_lhs - sp.integrate(0.5 * ca.cf / a.theta, 0.5 * cb.cf / b.theta),
                (cb.hs / ca.hs).ln()
                    - (hm - 1.0) * lnu
                    - sp.integrate_weighted(
                        (ca.di - 0.5 * ca.cf) / a.theta,
                        (cb.di - 0.5 * cb.cf) / b.theta,
                        energy_weight(ha, hb, p),
                    ),
            ]
        }
        Regime::Transition => {
            let ft = transition_fraction(a, b, sp, p, true);
            // Laminar part (closure of both end states)
            let (hsa_l, fa_l, ga_l) = laminar_terms(a, p);
            let (hsb_l, fb_l, gb_l) = laminar_terms(b, p);
            // Turbulent part; node a gets the shear stress at transition
            let ctr = transition_ctau(a.theta, ha.clamp(1.4, p.h_tr_max), a.ue, p);
            let a_t = Node { s1: ctr, ..*a };
            let (ca, cb) = (
                turbulent_closure(&a_t, p, false),
                turbulent_closure(b, p, false),
            );
            let stb = TurbState {
                theta: b.theta,
                h: hb,
                ctau: b.s1.max(1e-8),
                g_b: p.g_b,
            };
            let rb = turbulent::lag_rate(&stb, &cb, dlnue) / stb.ctau;
            // Shear stress lag from the transition point (state interpolated between the
            // nodes, initial C_tau from the transition correlation) to node b: continuous
            // with the turbulent interval for ft -> 0 and gives C_tau,b at transition for
            // ft -> 1
            let (theta_t, m_t, ue_t) = (
                a.theta + ft * (b.theta - a.theta),
                a.m + ft * (b.m - a.m),
                a.ue + ft * (b.ue - a.ue),
            );
            let h_t = (m_t / (ue_t.max(1e-6) * theta_t)).max(H_FLOOR);
            let ctr_t = transition_ctau(theta_t, h_t.clamp(H_TR_MIN, p.h_tr_max), ue_t, p);
            let n_t = Node {
                s1: ctr_t,
                theta: theta_t,
                m: m_t,
                ue: ue_t,
            };
            let st_t = TurbState {
                theta: theta_t,
                h: h_t,
                ctau: ctr_t,
                g_b: p.g_b,
            };
            let rt = turbulent::lag_rate(&st_t, &turbulent_closure(&n_t, p, false), dlnue) / ctr_t;
            let lag = Span::new(sp.sa + ft * sp.ds(), sp.sb).integrate_weighted(
                rt,
                rb,
                lag_upwind(h_t, hb),
            );
            let f_lam = sp.integrate(fa_l, fb_l);
            let f_turb = sp.integrate(0.5 * ca.cf / a.theta, 0.5 * cb.cf / b.theta);
            let en_lam = (hsb_l / hsa_l).ln() - (hm - 1.0) * lnu - sp.integrate(ga_l, gb_l);
            let en_turb = (cb.hs / ca.hs).ln()
                - (hm - 1.0) * lnu
                - sp.integrate_weighted(
                    (ca.di - 0.5 * ca.cf) / a.theta,
                    (cb.di - 0.5 * cb.cf) / b.theta,
                    energy_weight(ha, hb, p),
                );
            [
                (stb.ctau / ctr_t).ln() - lag,
                mom_lhs - (ft * f_lam + (1.0 - ft) * f_turb),
                ft * en_lam + (1.0 - ft) * en_turb,
            ]
        }
    }
}

/// Derivatives of the time terms of the unsteady integral equations at the end node `b` of an
/// interval with respect to `(s1, theta, m, ue)` of that node, for the local time step
/// `ds / u_e` (divide by the Courant number for a larger one). Integrating the unsteady
/// boundary-layer equations over `y` adds
/// `d(u_e delta*)/dt / u_e^2` to the momentum equation and
/// `(d[u_e^2 (delta* + theta)]/dt - 2 u_e delta* du_e/dt) / u_e^3` to the equation of the
/// kinetic energy; the shape equation is the difference of the two divided by `theta*` and
/// `theta`. The amplification and the logarithm of `C_tau` are convected with `u_e`.
pub(crate) fn time_jacobian(b: &Node, regime: Regime, p: &Params) -> [[f64; 4]; 3] {
    let ue = b.ue.max(1e-6);
    let theta = b.theta.max(1e-12);
    let (hs, d_s1) = match regime {
        Regime::Laminar => (laminar_terms(b, p).0, 1.0),
        _ => (
            turbulent_closure(b, p, regime == Regime::Wake).hs,
            1.0 / b.s1.max(1e-8),
        ),
    };
    let mom = [0.0, 0.0, 1.0 / (ue * theta), 0.0];
    let f = 1.0 / (ue * ue * hs * theta);
    let energy = [0.0, f * ue * ue, f * ue, f * (2.0 * ue * theta - b.m)];
    [
        [d_s1, 0.0, 0.0, 0.0],
        mom,
        std::array::from_fn(|i| energy[i] - mom[i]),
    ]
}

/// Laminar fraction of an interval in which transition occurs: free transition where the
/// predicted amplification reaches `n_crit`, forced transition at `sp.s_forced`, whichever
/// comes first.
pub(crate) fn transition_fraction(
    a: &Node,
    b: &Node,
    sp: Span,
    p: &Params,
    b_turbulent: bool,
) -> f64 {
    let s_forced = sp.s_forced - sp.sa;
    let rate = |nd: &Node| amplification_rate(nd.h(), nd.theta, p.re * nd.ue * nd.theta, p.af_sep);
    let rate_a = rate(a);
    let need = p.n_crit - a.s1;
    // Amplification up to the transition point, with the state there interpolated between
    // the end nodes (as in XFOIL): close to node `a` the rate does not depend on whether
    // node `b` is laminar or already turbulent, which keeps the transition point continuous
    // when it moves from one interval to the next
    // The shape factor there is not taken below that of node `a`: interpolated towards a
    // turbulent node `b`, it would hardly amplify disturbances, and a transition near `b`
    // would confirm itself as well as one near `a` (two solutions, iterations alternate).
    // With a laminar node `b` (regime decisions) the plain interpolation is used: for
    // ft = 1 the integral then equals the amplification of the laminar interval equation,
    // so that both decisions (transition in this interval or further downstream) agree
    let dn = |ft: f64| {
        let theta = a.theta + ft * (b.theta - a.theta);
        let ue = a.ue + ft * (b.ue - a.ue);
        let m_lin = a.m + ft * (b.m - a.m);
        let m = if b_turbulent {
            m_lin.max(a.h() * ue * theta)
        } else {
            m_lin
        };
        let t = Node {
            s1: a.s1,
            theta,
            m,
            ue,
        };
        Span::new(sp.sa, sp.sa + ft * sp.ds()).integrate(rate_a, rate(&t))
    };
    let free = if need <= 0.0 {
        0.0
    } else {
        let d1 = sp.ds() * rate_a;
        let mut ft: f64 = if d1 > 1e-12 {
            (need / d1).min(1.0)
        } else {
            1.0
        };
        for _ in 0..TRANSITION_ITERATIONS {
            let d = dn(ft);
            if d <= 0.0 {
                ft = 1.0;
                break;
            }
            ft = (ft * need / d).min(1.0);
        }
        ft
    };
    free.min(s_forced / sp.ds()).clamp(0.0, 1.0)
}

/// Residuals and their derivatives with respect to
/// `(a.s1, a.theta, a.m, a.ue, b.s1, b.theta, b.m, b.ue)` and to a common shift of all arc
/// lengths of the span (last column; movement of the stagnation point), by finite
/// differences.
pub(crate) fn jacobian(
    a: &Node,
    b: &Node,
    sp: Span,
    regime: Regime,
    p: &Params,
) -> ([f64; 3], [[f64; 9]; 3]) {
    let r0 = residuals(a, b, sp, regime, p);
    let mut jac = [[0.0; 9]; 3];
    let h = 1e-6 * sp.sa.abs().max(1e-8);
    let r1 = residuals(a, b, sp.shifted(h), regime, p);
    for i in 0..3 {
        jac[i][8] = (r1[i] - r0[i]) / h;
    }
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
        let r1 = residuals(&a1, &b1, sp, regime, p);
        for i in 0..3 {
            jac[i][k] = (r1[i] - r0[i]) / h;
        }
    }
    (r0, jac)
}

/// Residuals of the first node next to the stagnation point: the interval equations in
/// self-similar form for `u_e = k s` (`theta`, `H*` constant, `d ln u_e = d ln s`), and
/// `n = 0`. With `Re_theta Cf` and `Re_theta 2CD/H*` functions of `H` alone, `s Cf / theta`
/// only depends on `Re k theta^2`, so the equations stay regular however close the node is
/// to the stagnation point (`u_e -> 0`).
fn similarity_equations(b: &Node, k: f64, p: &Params) -> [f64; 3] {
    let h = b.h();
    // Closure at Re_theta = 1: (H*, Re_theta Cf, Re_theta 2CD/H*)
    let (_, cf1, d1) = laminar_closure(h, 1.0);
    let q = 1.0 / (p.re * k * b.theta * b.theta);
    [
        b.s1,
        (h + 2.0) - 0.5 * cf1 * q,
        -(h - 1.0) - (d1 - 0.5 * cf1) * q,
    ]
}

/// Initial node at the first station (arc length `s` from the stagnation point): solution of
/// the similarity equations, starting from Hiemenz flow.
pub(crate) fn stagnation_node(s: f64, ue: f64, re: f64) -> Node {
    let ue = ue.max(1e-6);
    similarity_node(ue / s.max(1e-12), ue, re)
}

/// Solution of the similarity equations for the velocity gradient `k` at the stagnation
/// point, at a node with edge velocity `ue`.
pub(crate) fn similarity_node(k: f64, ue: f64, re: f64) -> Node {
    let (h, c) = similarity_constants();
    let theta = c / (re * k).sqrt();
    Node {
        s1: 0.0,
        theta,
        m: h * ue * theta,
        ue,
    }
}

/// Shape factor `H_s` and `c = theta sqrt(Re k)` of the similarity solution.
fn similarity_constants() -> (f64, f64) {
    static CONST: std::sync::OnceLock<(f64, f64)> = std::sync::OnceLock::new();
    *CONST.get_or_init(|| {
        let nd = solve_similarity(1.0, 1.0, 1.0);
        (nd.h(), nd.theta)
    })
}

/// Residuals of the first node next to the stagnation point for the Newton system: `n = 0`
/// and the similarity solution `theta = c / sqrt(Re k)`, `m = H_s u_e theta`. Written this
/// way they are linear in `m` and `u_e`, which keeps the linearization valid when the node is
/// very close to the stagnation point (`u_e -> 0`, where `H = m / (u_e theta)` is singular).
pub(crate) fn similarity_residuals(b: &Node, k: f64, p: &Params) -> [f64; 3] {
    let (h, c) = similarity_constants();
    let theta = c / (p.re * k).sqrt();
    [b.s1, b.theta / theta - 1.0, b.m / theta - h * b.ue]
}

fn solve_similarity(k: f64, ue: f64, re: f64) -> Node {
    let p = Params::new(re, 9.0);
    let theta = (0.075 / (re * k)).sqrt();
    // Newton on (ln theta, H)
    let (mut lt, mut h) = (theta.ln(), H_STAGNATION);
    let node = |lt: f64, h: f64| Node {
        s1: 0.0,
        theta: lt.exp(),
        m: ue * h * lt.exp(),
        ue,
    };
    for _ in 0..30 {
        let r = similarity_equations(&node(lt, h), k, &p);
        let eps = 1e-7;
        let r1 = similarity_equations(&node(lt + eps, h), k, &p);
        let r2 = similarity_equations(&node(lt, h + eps), k, &p);
        let (a11, a12) = ((r1[1] - r[1]) / eps, (r2[1] - r[1]) / eps);
        let (a21, a22) = ((r1[2] - r[2]) / eps, (r2[2] - r[2]) / eps);
        let det = a11 * a22 - a12 * a21;
        if det.abs() < 1e-300 {
            break;
        }
        let dlt = (-r[1] * a22 + r[2] * a12) / det;
        let dh = (-r[2] * a11 + r[1] * a21) / det;
        lt += dlt.clamp(-0.5, 0.5);
        h = (h + dh.clamp(-0.3, 0.3)).clamp(1.5, 3.5);
        if dlt.abs() < 1e-12 && dh.abs() < 1e-12 {
            break;
        }
    }
    node(lt, h)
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
    sp: Span,
    regime: Regime,
    p: &Params,
) -> Option<Node> {
    let mut b = guess;
    for _ in 0..40 {
        let (r, j) = jacobian(a, &b, sp, regime, p);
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

/// Solve the interval equations for node `b` with the edge velocity responding to its mass
/// defect, `u_e = u0 + g m` (`law = (u0, g)`), by Newton's method, starting from `guess`.
pub(crate) fn solve_interval_coupled(
    a: &Node,
    guess: Node,
    sp: Span,
    regime: Regime,
    law: (f64, f64),
    p: &Params,
) -> Option<Node> {
    let (u0, g) = law;
    let mut b = guess;
    b.ue = u0 + g * b.m;
    for _ in 0..40 {
        if b.ue <= 0.0 {
            return None;
        }
        let (r, j) = jacobian(a, &b, sp, regime, p);
        let m = [0, 1, 2].map(|i| [j[i][4], j[i][5], j[i][6] + g * j[i][7]]);
        let dx = solve3(m, [-r[0], -r[1], -r[2]])?;
        let mut lim: f64 = 1.0;
        lim = lim.min(0.5 * b.theta / dx[1].abs().max(1e-300));
        lim = lim.min(0.5 * b.m / dx[2].abs().max(1e-300));
        lim = lim.min(0.5 * b.ue / (g * dx[2]).abs().max(1e-300));
        if regime != Regime::Laminar {
            lim = lim.min(0.5 * b.s1 / dx[0].abs().max(1e-300));
        }
        b.s1 += lim * dx[0];
        b.theta += lim * dx[1];
        b.m += lim * dx[2];
        b.ue = u0 + g * b.m;
        let rel = (dx[1] / b.theta).abs().max((dx[2] / b.m).abs());
        if rel < 1e-8 {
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
    sp: Span,
    regime: Regime,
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
        let r = residuals(a, &build(x), sp, regime, p);
        let mut jac = [[0.0; 3]; 3];
        for k in 0..3 {
            let mut x1 = x;
            let h = 1e-6 * x1[k].abs().max(1e-8);
            x1[k] += h;
            let r1 = residuals(a, &build(x1), sp, regime, p);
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
pub(crate) fn solve_interval_any(
    a: &Node,
    guess: Node,
    sp: Span,
    regime: Regime,
    p: &Params,
) -> Option<Node> {
    let h_max = if regime == Regime::Laminar {
        H_DIRECT_LAMINAR
    } else {
        H_DIRECT_TURBULENT
    };
    if let Some(b) = solve_interval(a, guess, sp, regime, p)
        && b.h() <= h_max
    {
        return Some(b);
    }
    let ha = a.h();
    let h_target = if regime == Regime::Laminar {
        ha.max(h_max) + 0.03 * sp.ds() / a.theta
    } else {
        (ha - 0.15 * sp.ds() / a.theta).max(h_max)
    };
    solve_interval_inverse(a, guess, sp, regime, h_target, p)
}

/// Direct march (edge velocity prescribed) along stations `(s, u_e)` measured from the
/// stagnation point; returns the nodes and the regime of each node (index 0: laminar start).
/// In separated regions the march switches to inverse mode, so the edge velocity of the
/// returned nodes may differ from the prescribed one there. An interval whose local Newton
/// iteration fails keeps the upstream state (the march only provides a starting solution).
pub(crate) fn march_direct(
    stations: &[(f64, f64)],
    p: &Params,
    s_forced: f64,
) -> (Vec<Node>, Vec<Regime>) {
    let (s0, ue0) = stations[0];
    let mut nodes = vec![stagnation_node(s0, ue0, p.re)];
    let mut regimes = vec![Regime::Laminar];
    let mut turbulent = false;
    // Thwaites integral Re theta^2 ue^6 / 0.45 = int ue^5 ds, for laminar starting values
    let mut thwaites = p.re * nodes[0].theta.powi(2) * ue0.powi(6) / 0.45;
    for k in 1..stations.len() {
        let a = nodes[k - 1];
        let (s, ue) = stations[k];
        let ds = s - stations[k - 1].0;
        let sp = Span::new(stations[k - 1].0, s).with_forced(s_forced);
        thwaites += 0.5 * ds * (a.ue.max(1e-6).powi(5) + ue.max(1e-6).powi(5));
        let guess = if turbulent {
            Node { ue, ..a }
        } else {
            let theta = (0.45 * thwaites / (p.re * ue.max(1e-3).powi(6))).sqrt();
            Node {
                s1: a.s1,
                theta,
                m: ue * a.h().clamp(2.0, 3.5) * theta,
                ue,
            }
        };
        let (regime, guess) = if turbulent {
            (Regime::Turbulent, guess)
        } else {
            // Try laminar first, then check for transition within the interval
            let lam = solve_interval_any(&a, guess, sp, Regime::Laminar, p).unwrap_or(guess);
            let ft = transition_fraction(&a, &lam, sp, p, false);
            if ft >= 1.0 && lam.s1 < p.n_crit && s < s_forced {
                nodes.push(lam);
                regimes.push(Regime::Laminar);
                continue;
            }
            let ctr = transition_ctau(lam.theta, lam.h().clamp(1.4, p.h_tr_max), ue, p);
            (Regime::Transition, Node { s1: ctr, ..lam })
        };
        let b = solve_interval_any(&a, guess, sp, regime, p).unwrap_or(guess);
        turbulent = true;
        nodes.push(b);
        regimes.push(regime);
    }
    (nodes, regimes)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Laminar march with the edge velocity of an XFOIL boundary-layer dump (upper
    /// surface), started from the dump state at `RUSTFOIL_DUMP_X0`; prints H of XFOIL and
    /// of these equations up to `RUSTFOIL_DUMP_X1`. Diagnostic, run with
    /// `RUSTFOIL_DUMP=file RUSTFOIL_DUMP_RE=1e6 cargo test --release -- --ignored dump`.
    #[test]
    #[ignore]
    fn laminar_march_on_xfoil_dump() {
        let var = |k: &str, d: f64| {
            std::env::var(k)
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(d)
        };
        let path = std::env::var("RUSTFOIL_DUMP").expect("RUSTFOIL_DUMP");
        let (re, x0, x1) = (
            var("RUSTFOIL_DUMP_RE", 1e6),
            var("RUSTFOIL_DUMP_X0", 0.001),
            var("RUSTFOIL_DUMP_X1", 0.02),
        );
        let rows: Vec<Vec<f64>> = std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                l.split_whitespace()
                    .filter_map(|t| t.parse().ok())
                    .collect()
            })
            .filter(|v: &Vec<f64>| v.len() >= 8)
            .collect();
        // Upper surface from the leading edge: dump rows in reverse order up to the
        // smallest x
        let le = (0..rows.len())
            .take_while(|&i| i == 0 || rows[i][1] <= rows[i - 1][1] + 1e-12)
            .last()
            .unwrap();
        let up: Vec<&Vec<f64>> = rows[..=le].iter().rev().collect();
        let k0 = up.iter().position(|r| r[1] >= x0).unwrap();
        let node = |r: &Vec<f64>| Node {
            s1: 0.0,
            theta: r[5],
            m: r[3].abs() * r[4],
            ue: r[3].abs(),
        };
        let p = Params::new(re, 1e9);
        if let Ok(ct) = std::env::var("RUSTFOIL_DUMP_CTAU") {
            // Turbulent march with XFOIL's edge velocity from the dump state and the given
            // shear stress coefficient
            let mut a = Node {
                s1: ct.parse().unwrap(),
                ..node(up[k0])
            };
            let mut s = 1.0;
            println!("     x    H xfoil  H march  theta xfoil  theta march  ctau");
            for k in k0 + 1..up.len() {
                if up[k][1] > x1 {
                    break;
                }
                let ds = (up[k][0] - up[k - 1][0]).abs();
                let ue = up[k][3].abs();
                let guess = Node {
                    m: a.h() * ue * a.theta,
                    ue,
                    ..a
                };
                let Some(b) =
                    solve_interval(&a, guess, Span::new(s, s + ds), Regime::Turbulent, &p)
                else {
                    println!("{:.4}: no solution", up[k][1]);
                    break;
                };
                println!(
                    "{:.4}  {:7.3}  {:7.3}  {:.3e}  {:.3e}  {:.3e}",
                    up[k][1],
                    up[k][7],
                    b.h(),
                    up[k][5],
                    b.theta,
                    b.s1
                );
                a = b;
                s += ds;
            }
            return;
        }
        // Residuals (momentum, shape) of these equations with the XFOIL states at both
        // ends, compared with the change of ln theta and ln H* over the interval
        let mut s = 0.0;
        println!("     x    H xfoil  R momentum  R shape   dln(theta)  dln(H*)");
        for k in k0 + 1..up.len() {
            if up[k][1] > x1 {
                break;
            }
            let ds = (up[k][0] - up[k - 1][0]).abs();
            let (a, b) = (node(up[k - 1]), node(up[k]));
            let r = residuals(&a, &b, Span::new(s, s + ds), Regime::Laminar, &p);
            println!(
                "{:.4}  {:7.3}  {:+.3e}  {:+.3e}  {:+.3e}  {:+.3e}",
                up[k][1],
                up[k][7],
                r[1],
                r[2],
                (b.theta / a.theta).ln(),
                (up[k][8] / up[k - 1][8]).ln()
            );
            s += ds;
        }
    }

    fn flat_plate(n: usize, s_end: f64) -> Vec<(f64, f64)> {
        // Geometric spacing from s = 1e-4
        let r = (s_end / 1e-4_f64).powf(1.0 / (n as f64 - 1.0));
        (0..n).map(|k| (1e-4 * r.powi(k as i32), 1.0)).collect()
    }

    #[test]
    fn blasius_flat_plate() {
        let p = Params::new(1e6, 1e9);
        let (nodes, _) = march_direct(&flat_plate(120, 1.0), &p, f64::INFINITY);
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
        let p = Params::new(1e6, 9.0);
        let stations = flat_plate(150, 1.0);
        // Forced transition at s = 0.05
        let (nodes, regimes) = march_direct(&stations, &p, 0.05);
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
            g_b: p.g_b,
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
        // e^9 envelope criterion: Re_x of about 3e6 for the Blasius profile (H = 2.59); the
        // XFOIL-calibrated laminar closure settles at H = 2.57 and transition at 4.2e6
        let p = Params::new(1e7, 9.0);
        let stations = flat_plate(200, 1.0);
        let (_, regimes) = march_direct(&stations, &p, f64::INFINITY);
        let k_tr = regimes
            .iter()
            .position(|&r| r == Regime::Transition)
            .unwrap();
        let re_x = 1e7 * stations[k_tr].0;
        assert!(
            (2.4e6..4.6e6).contains(&re_x),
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
        let p = Params::new(1e6, 9.0);
        let upper: Vec<usize> = (0..=inv.stag_index)
            .rev()
            .filter(|&i| inv.stag_s - s.airfoil.s[i] > 1e-6)
            .collect();
        let stations: Vec<(f64, f64)> = upper
            .iter()
            .map(|&i| (inv.stag_s - s.airfoil.s[i], -inv.gamma[i]))
            .collect();
        let (nodes, regimes) = march_direct(&stations, &p, f64::INFINITY);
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

    /// The time terms against the change of the defects of momentum `u_e delta*` and energy
    /// `u_e^2 (delta* + theta)` themselves.
    #[test]
    fn time_terms_are_those_of_the_unsteady_equations() {
        let p = Params::new(1e6, 9.0);
        for (regime, h, s1) in [(Regime::Laminar, 2.6, 3.0), (Regime::Turbulent, 1.8, 0.005)] {
            let a = Node {
                s1,
                theta: 1e-3,
                m: 1.2 * h * 1e-3,
                ue: 1.2,
            };
            let hs = match regime {
                Regime::Laminar => laminar_terms(&a, &p).0,
                _ => turbulent_closure(&a, &p, false).hs,
            };
            let d = [1e-4 * s1, 1e-7, 3e-7, 2e-4];
            let b = Node {
                s1: a.s1 + d[0],
                theta: a.theta + d[1],
                m: a.m + d[2],
                ue: a.ue + d[3],
            };
            let energy = |n: &Node| n.ue * n.m + n.ue * n.ue * n.theta;
            let momentum = (b.m - a.m) / (a.ue * a.theta);
            let shape = (energy(&b) - energy(&a) - 2.0 * a.m * (b.ue - a.ue))
                / (a.ue * a.ue * hs * a.theta)
                - momentum;
            let j = time_jacobian(&a, regime, &p);
            let t = j.map(|row| row.iter().zip(&d).map(|(x, y)| x * y).sum::<f64>());
            assert!((t[1] / momentum - 1.0).abs() < 1e-9);
            assert!((t[2] - shape).abs() < 1e-6, "{} {shape}", t[2]);
        }
    }

    #[test]
    fn jacobian_matches_residual_change() {
        let p = Params::new(1e6, 9.0);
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
        let (r0, j) = jacobian(&a, &b, Span::new(0.3, 0.32), Regime::Turbulent, &p);
        let b2 = Node {
            theta: b.theta * 1.001,
            ..b
        };
        let r1 = residuals(&a, &b2, Span::new(0.3, 0.32), Regime::Turbulent, &p);
        for i in 0..3 {
            let pred = r0[i] + j[i][5] * b.theta * 0.001;
            assert!((pred - r1[i]).abs() < 1e-4 * (1.0 + r1[i].abs()));
        }
    }
}
