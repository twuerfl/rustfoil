// SPDX-License-Identifier: MIT OR Apache-2.0

//! Viscous (and inviscid) multi-element solution against the digitized wind-tunnel data of
//! NLR 7301 with flap, GA(W)-1 with Fowler flap and 30P30N:
//! `cargo run --release --example multi_measured [config 0-2 | all] [panels]
//! [free] [adapted] [closed]`
//! (default all 240; `free`: free transition also for the tripped GA(W)-1;
//! `adapted`: panels placed by local criteria; `closed`: also with the coves closed).
//! Lift, moment and drag per measured angle, then pressures per element and surface.
//! The moment reference point is documented for GA(W)-1 only.

mod common;

use common::{CONFIGS, Config, FREE, cp_at, statistics, taps};
use rayon::prelude::*;

/// Largest number of iterations per point (a point that needs more counts as not converged).
const EFFORT: usize = 3000;

fn report(c: &Config, panels: usize, options: &[String]) -> String {
    let has = |name: &str| options.iter().any(|o| o == name);
    let free = has("free");
    let closed = has("closed").then_some(0.5);
    let solver = if has("adapted") || closed.is_some() {
        c.solver_adapted(panels, closed)
    } else {
        c.solver(panels)
    };
    let conditions = |re: f64| {
        let mut cond = c.conditions(re);
        cond.max_total_iterations = Some(EFFORT);
        if free {
            (cond.xtr_upper, cond.xtr_lower) = (FREE, FREE);
        }
        cond
    };
    let polar = c.polar();
    let alphas: Vec<f64> = polar.iter().map(|p| p.0).collect();
    let results = solver
        .sweep_viscous(&alphas, &conditions(c.re_polar))
        .unwrap();
    let mut s = format!(
        "\n{}, {panels} panels per chord ({} nodes), Re {:.2e}, M {}\n",
        c.name,
        solver.n_nodes(),
        c.re_polar,
        c.mach
    );
    s += " alpha CL_meas CL_visc   diff CL_inv | CM_meas CM_visc | CD_meas CD_visc | result\n";
    let opt = |v: Option<f64>, d: usize| v.map_or("      -".into(), |v| format!("{v:7.d$}"));
    for (m, r) in polar.iter().zip(&results) {
        s += &format!(
            "{:6.1} {:7.3} {:7.3} {:6.3} {:6.3} | {} {:7.3} | {} {:7.4} | {} [{}]\n",
            m.0,
            m.1,
            r.cl,
            r.cl - m.1,
            solver.solve_alpha(m.0, c.mach).cl,
            opt(m.3, 3),
            r.cm,
            opt(m.2, 4),
            r.cd,
            r.info,
            r.info.total_iterations
        );
    }
    for &(alpha, file) in c.cp {
        let taps = taps(c, file);
        // Continued from zero incidence like the polar
        let steps = (alpha / 2.0_f64).ceil().max(1.0) as usize;
        let path: Vec<f64> = (0..=steps)
            .map(|k| alpha * k as f64 / steps as f64)
            .collect();
        let path = if alpha == 0.0 { vec![0.0] } else { path };
        let last = solver.sweep_viscous(&path, &conditions(c.re_cp)).unwrap();
        let v = last.last().unwrap();
        let inv = solver.solve_alpha(alpha, c.mach);
        s += &format!(
            "pressures at {alpha} deg, Re {:.2e}: CL {:.3}, {}\n   (computed - measured, viscous | inviscid: mean, median |.|, RMS)\n",
            c.re_cp, v.cl, v.info
        );
        for (k, name) in c.elements.iter().enumerate() {
            for (upper, side) in [(true, "upper"), (false, "lower")] {
                let t: Vec<_> = taps
                    .iter()
                    .filter(|t| t.element == k && t.upper == upper)
                    .collect();
                if t.is_empty() {
                    continue;
                }
                let e = &v.elements[k];
                let i = &inv.elements[k];
                let dv: Vec<f64> = t
                    .iter()
                    .map(|t| cp_at(t, &e.x, &e.y, &e.cp) - t.cp)
                    .collect();
                let di: Vec<f64> = t
                    .iter()
                    .map(|t| cp_at(t, &i.x, &i.y, &i.cp) - t.cp)
                    .collect();
                let (n, mv, dv, rv) = statistics(&dv);
                let (_, mi, di, ri) = statistics(&di);
                // Without a solution the pressures are those of the last iterate
                let viscous = if v.converged {
                    format!("{mv:6.3} {dv:6.3} {rv:6.3}")
                } else {
                    format!("{:>20}", "-")
                };
                s += &format!(
                    "   {name} {side}: {n:3} taps {viscous} | {mi:6.3} {di:6.3} {ri:6.3}\n"
                );
            }
        }
        for (e, name) in v.elements.iter().zip(c.elements) {
            s += &format!(
                "   {name}: CL {:.3}, transition x {:.3} / {:.3}, separation {:.3} / {:.3}\n",
                e.cl, e.xtr_top, e.xtr_bot, e.xsep_top, e.xsep_bot
            );
        }
    }
    s
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let config: Option<usize> = args.first().and_then(|a| a.parse().ok());
    let panels = args.get(1).map_or(240, |a| a.parse().unwrap());
    let options = args.get(2..).unwrap_or_default();
    let out: Vec<String> = CONFIGS
        .par_iter()
        .enumerate()
        .filter(|(k, _)| config.is_none_or(|c| c == *k))
        .map(|(_, c)| report(c, panels, options))
        .collect();
    for s in out {
        print!("{s}");
    }
}
