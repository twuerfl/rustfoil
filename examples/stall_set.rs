// SPDX-License-Identifier: MIT OR Apache-2.0

//! Maximum lift at Re 6e6 against measurements, with the mode and the stage of the cascade
//! behind every point near the maximum:
//! `cargo run --release --example stall_set [max-lift | published] [panels ...]` (default 160 240);
//! `max-lift`, `published`: with the closure `TurbulentClosure::MaxLiftHighRe`, `Published`.
//!
//! NACA 0012: Ladson, NASA TM 4074, tripped at 5 % chord (`tests/data/measured/`), computed
//! with the same transition. The other maxima are single numbers for smooth sections with
//! free transition, read from the charts of NACA Report 824.

use rayon::prelude::*;
use rustfoil::{
    MaxLiftSearch, OperatingConditions, PanelSolver, Polar, TurbulentClosure, builtin_airfoil,
    find_max_lift,
};

/// Section, forced transition (1: free), Mach number, measured maximum lift and incidence.
const CASES: [(&str, f64, f64, Option<f64>, &str); 7] = [
    (
        "0012",
        0.05,
        0.15,
        Some(1.61),
        "TM 4074, tripped, at 17.1 deg",
    ),
    ("0012", 1.0, 0.15, None, "free transition, for comparison"),
    (
        "0012",
        0.05,
        0.0,
        Some(1.61),
        "as the first, without the Mach correction",
    ),
    (
        "0009",
        1.0,
        0.0,
        Some(1.32),
        "Report 824, read from a chart",
    ),
    (
        "2412",
        1.0,
        0.0,
        Some(1.67),
        "Report 824, read from a chart",
    ),
    (
        "4412",
        1.0,
        0.0,
        Some(1.64),
        "Report 824, read from a chart",
    ),
    (
        "4415",
        1.0,
        0.0,
        Some(1.57),
        "Report 824, read from a chart",
    ),
];

/// Measured lift curve of NACA 0012 (Ladson, 80-grit trip).
const LADSON: [(f64, f64); 11] = [
    (4.04, 0.4316),
    (6.09, 0.6546),
    (8.30, 0.8873),
    (10.12, 1.0707),
    (13.08, 1.3455),
    (14.22, 1.4365),
    (15.26, 1.5129),
    (16.30, 1.5739),
    (17.13, 1.6116),
    (18.02, 0.9967),
    (19.08, 1.1358),
];

fn main() {
    let (option, panels): (Vec<String>, Vec<String>) = std::env::args()
        .skip(1)
        .partition(|a| a == "max-lift" || a == "published");
    let turbulent_closure = match option.first().map(String::as_str) {
        None => TurbulentClosure::default(),
        Some("published") => TurbulentClosure::Published,
        Some(_) => TurbulentClosure::MaxLiftHighRe,
    };
    let mut panels: Vec<usize> = panels.iter().map(|a| a.parse().unwrap()).collect();
    if panels.is_empty() {
        panels = vec![160, 240];
    }
    let jobs: Vec<_> = CASES
        .iter()
        .flat_map(|c| panels.iter().map(move |&n| (*c, n)))
        .collect();
    let out: Vec<(String, String)> = jobs
        .par_iter()
        .map(|&((naca, xtr, mach, measured, source), n)| {
            let foil = builtin_airfoil(naca, n).unwrap();
            let cond = OperatingConditions {
                reynolds: 6e6,
                mach,
                xtr_upper: xtr,
                xtr_lower: xtr,
                turbulent_closure,
                ..Default::default()
            };
            let solver = PanelSolver::new(foil.clone()).unwrap();
            let max = find_max_lift(&solver, &cond, &MaxLiftSearch::default()).unwrap();
            let best = max.best.as_ref().unwrap();
            let sweep = Polar::sweep_alpha(&foil, &cond, 0.0, 22.0, 1.0).unwrap();
            let sweep_iterations: usize = sweep
                .rows
                .iter()
                .filter(|r| r.alpha <= 20.0)
                .map(|r| r.info.total_iterations)
                .sum();
            let summary = format!(
                "{naca} {n:4} {xtr:5.2} {:7.3} {:6.2} {:9} {:>7} {:?}, {}, {} against {} iterations for 0-20 deg | {source}",
                best.cl,
                best.alpha_deg,
                measured.map_or("-".into(), |m| format!("{m:.2}")),
                measured.map_or("-".into(), |m| format!("{:+.1} %", 100.0 * (best.cl / m - 1.0))),
                max.status,
                best.info,
                max.total_iterations,
                sweep_iterations,
            );
            let mut detail = format!("\nNACA {naca}, {n} panels, transition {xtr}\n");
            detail += " alpha     CL CL_inv       CD  xtr_top xsep_top  iter  result\n";
            let inviscid = |a: f64| solver.solve_alpha(a, mach).cl;
            for r in sweep.rows.iter().filter(|r| r.alpha > best.alpha_deg - 4.6) {
                detail += &format!(
                    "{:6.2} {:6.3} {:6.3} {:8.5} {:8.4} {:8.3} {:5}  {}\n",
                    r.alpha,
                    r.cl,
                    inviscid(r.alpha),
                    r.cd,
                    r.top_xtr,
                    r.top_xsep,
                    r.info.total_iterations,
                    r.info
                );
            }
            if naca == "0012" && xtr < 1.0 {
                detail += "measured angles: alpha, CL computed, CL measured, ratio\n";
                for (a, cl) in LADSON {
                    let k = sweep.rows.partition_point(|r| r.alpha < a);
                    let (p, q) = (&sweep.rows[k - 1], &sweep.rows[k]);
                    let c = p.cl + (a - p.alpha) / (q.alpha - p.alpha) * (q.cl - p.cl);
                    detail += &format!("{a:6.2} {c:6.3} {cl:6.3} {:6.3}\n", c / cl);
                }
            }
            (summary, detail)
        })
        .collect();
    println!("NACA panels xtr  CLmax  alpha  measured deviation");
    for (s, _) in &out {
        println!("{s}");
    }
    for (_, d) in &out {
        println!("{d}");
    }
}
