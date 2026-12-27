// SPDX-License-Identifier: MIT OR Apache-2.0

//! Sensitivity of the maximum lift at Re 6e6 (160 panels) to the constants of the turbulent
//! shear-stress lag equation and of the shear stress at transition, each changed by +-20 %,
//! and of the attached flow at 4 deg (lift, drag) for comparison:
//! `cargo run --release --features study --example lag_sensitivity [change in %]`.
//! A measurement of slopes, not a calibration: no constant is changed in the method.

use rayon::prelude::*;
use rustfoil::study::{self, Parameters};
use rustfoil::{
    MaxLiftSearch, MaxLiftStatus, OperatingConditions, PanelSolver, builtin_airfoil, find_max_lift,
};

/// Section and forced transition.
const CASES: [(&str, f64); 5] = [
    ("0012", 0.05),
    ("0009", 1.0),
    ("2412", 1.0),
    ("4412", 1.0),
    ("4415", 1.0),
];

/// Maximum lift with incidence and separation point, lift and drag at 4 deg per section.
fn run() -> Vec<String> {
    CASES
        .par_iter()
        .map(|&(naca, xtr)| {
            let solver = PanelSolver::new(builtin_airfoil(naca, 160).unwrap()).unwrap();
            let cond = OperatingConditions {
                reynolds: 6e6,
                turbulent_closure: rustfoil::TurbulentClosure::Published,
                xtr_upper: xtr,
                xtr_lower: xtr,
                ..Default::default()
            };
            let m = find_max_lift(&solver, &cond, &MaxLiftSearch::default()).unwrap();
            let p = solver.solve_viscous(4.0, &cond).unwrap();
            let mark = |ok: bool| if ok { ' ' } else { '*' };
            m.best.map_or("      no solution        ".into(), |b| {
                format!(
                    "{:.3}@{:5.2}{} {:.4} {:.5}{}",
                    b.cl,
                    b.alpha_deg,
                    mark(m.status == MaxLiftStatus::Found && !b.info.is_fallback()),
                    p.cl,
                    p.cd,
                    mark(!p.info.is_fallback())
                )
            })
        })
        .collect()
}

fn main() {
    let change: f64 = std::env::args().nth(1).map_or(20.0, |a| a.parse().unwrap()) / 100.0;
    let p = Parameters::ACTUAL;
    type Vary = fn(Parameters, f64) -> Parameters;
    let constants: [(&str, Vary); 5] = [
        ("lag rate K", |p, f| Parameters {
            k_lag: p.k_lag * f,
            ..p
        }),
        ("G-beta A", |p, f| Parameters {
            g_a: p.g_a * f,
            ..p
        }),
        ("G-beta B", |p, f| Parameters {
            g_b: p.g_b * f,
            ..p
        }),
        ("G-beta C", |p, f| Parameters {
            g_c: p.g_c * f,
            ..p
        }),
        ("transition shear", |p, f| Parameters {
            ctau_tr_factor: p.ctau_tr_factor * f,
            ..p
        }),
    ];
    println!(
        "CLmax@alpha, CL and CD at 4 deg; * not a maximum between Newton solutions or a fallback"
    );
    print!("{:24}", "");
    for (naca, _) in CASES {
        print!(" | {naca:29}");
    }
    println!();
    let line = |name: String| println!("{name:24} | {}", run().join(" | "));
    line("actual".into());
    for (name, vary) in constants {
        for f in [1.0 - change, 1.0 + change] {
            study::set(vary(p, f));
            line(format!("{name} x{f:.2}"));
        }
    }
    study::set(p);
}
