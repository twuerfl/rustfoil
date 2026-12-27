// SPDX-License-Identifier: MIT OR Apache-2.0

//! Minimum lift at Re 6e6 with the published and the default closure against measured minima
//! (about 1 min): `cargo run --release --example min_lift`. Negative stall took no part in
//! the fit of `TurbulentClosure::Measured`.

use rayon::prelude::*;
use rustfoil::{
    Airfoil, MaxLiftSearch, OperatingConditions, PanelSolver, TurbulentClosure, builtin_airfoil,
    find_max_lift,
};

/// Section and measured minimum at Re 6e6, read by eye from the charts (about 0.02):
/// Report 824 page 134, TN 1945 figures 12 and 13, TP-1865 figure 24(b).
const CASES: [(&str, f64); 4] = [
    ("1410", -1.20),
    ("4412", -0.79),
    ("4415", -0.87),
    ("nlf1-0215f", -0.49),
];

fn main() {
    let lines: Vec<String> = CASES
        .par_iter()
        .map(|&(name, measured)| {
            let foil = if name.starts_with("nlf") {
                Airfoil::from_dat_file(format!("tests/data/airfoils/{name}.dat"))
                    .and_then(|f| f.repanel(160))
            } else {
                builtin_airfoil(name, 160)
            };
            let solver = PanelSolver::new(foil.unwrap()).unwrap();
            let mut line = format!("{name:>10}  measured {measured:.2}");
            for turbulent_closure in [TurbulentClosure::Published, TurbulentClosure::Measured] {
                let cond = OperatingConditions {
                    reynolds: 6e6,
                    turbulent_closure,
                    ..Default::default()
                };
                let found = find_max_lift(&solver, &cond, &MaxLiftSearch::minimum()).unwrap();
                let best = found.best.unwrap();
                line += &format!(
                    " | {turbulent_closure:?} {:.2} at {:.2} deg, {:?}",
                    best.cl, best.alpha_deg, found.status
                );
            }
            line
        })
        .collect();
    println!("{}", lines.join("\n"));
}
