// SPDX-License-Identifier: MIT OR Apache-2.0

//! Turbulent closure against measured lift curves through the stall and against the low-speed
//! data sets:
//! `cargo run --release --features study --example stall_fit fit|withheld|low [variant ...]`.
//! `fit` and `withheld`: groups of `tests/data/stall/`; the gain of
//! `TurbulentClosure::Measured` was chosen from `fit` alone. `low`: `tests/data/measured/`,
//! maximum lift only where points beyond it were measured. Variants: `measured`, `published`, `max-lift`, or a number, the
//! gain of `Measured`; default the first two. `tools/stall_summary.py` condenses the output.

#[path = "common/measured.rs"]
mod measured;

use measured::{cases, cases_in, conditions, geometry, rms, runs};
use rayon::prelude::*;
use rustfoil::study::{self, Parameters};
use rustfoil::{MaxLiftSearch, MaxLiftStatus, PanelSolver, TurbulentClosure, find_max_lift};

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len().max(1) as f64
}

fn main() {
    let mut args = std::env::args().skip(1);
    let group = args.next().expect("fit, withheld or low");
    let mut variants: Vec<String> = args.collect();
    if variants.is_empty() {
        variants = vec!["published".into(), "measured".into()];
    }
    let data = if group == "low" {
        cases()
    } else {
        cases_in(&format!("tests/data/stall/{group}"))
    };
    println!(
        "variant;case,re [1e6],clmax [%],alpha of clmax [deg],maximum certain,iterations,\
         dcl mean,dcl rms,points,dcd mean [%],dcd rms [%],points"
    );
    for variant in &variants {
        let mut p = Parameters::ACTUAL;
        let closure = match variant.as_str() {
            "measured" => TurbulentClosure::Measured,
            "published" => TurbulentClosure::Published,
            "max-lift" => TurbulentClosure::MaxLiftHighRe,
            gain => {
                p.g_b_gain = gain.parse().expect("variant");
                TurbulentClosure::Measured
            }
        };
        study::set(p);
        let start = std::time::Instant::now();
        let out: Vec<String> =
            data.par_iter()
                .map(|case| {
                    let solver = PanelSolver::new(geometry(case)).unwrap();
                    runs(case, closure)
                        .par_iter()
                        .map(|r| {
                            let found = r.max.filter(|_| group != "low" || r.beyond_max).map(
                                |(cl, alpha)| {
                                    let c = conditions(case, r.re, closure);
                                    let f = find_max_lift(&solver, &c, &MaxLiftSearch::default())
                                        .unwrap();
                                    f.best.map_or(",,,".to_string(), |b| {
                                        let certain = f.status == MaxLiftStatus::Found
                                            && !b.info.is_fallback();
                                        format!(
                                            "{:.2},{:.2},{},{}",
                                            100.0 * (b.cl / cl - 1.0),
                                            b.alpha_deg - alpha,
                                            certain as u8,
                                            f.total_iterations
                                        )
                                    })
                                },
                            );
                            format!(
                                "{variant};{},{:.2},{},{:.4},{:.4},{},{:.2},{:.2},{}\n",
                                case.name,
                                r.re / 1e6,
                                found.unwrap_or(",,,".into()),
                                mean(&r.dcl),
                                rms(&r.dcl),
                                r.dcl.len(),
                                100.0 * mean(&r.dcd),
                                100.0 * rms(&r.dcd),
                                r.dcd.len()
                            )
                        })
                        .collect::<String>()
                })
                .collect();
        print!("{}", out.concat());
        eprintln!("{variant}: {:.0} s", start.elapsed().as_secs_f64());
    }
}
