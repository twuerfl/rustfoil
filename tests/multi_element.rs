// SPDX-License-Identifier: MIT OR Apache-2.0

//! Inviscid multi-element panel method against the exact two-element solutions of Williams
//! (ARC R&M 3717, 1973), see `tests/data/multi/README.md`.

use rustfoil::{MultiAirfoil, MultiPanelSolver};
use std::fs;

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/multi");

/// (configuration, alpha, exact CL main, flap, total); Tables 2 and 3 of the report
const CASES: [(&str, f64, f64, f64, f64); 4] = [
    ("a", 0.0, 2.9065, 0.8302, 3.7386),
    ("b", 0.0, 1.6915, 0.3366, 2.0290),
    ("a", 10.0, 4.3758, 0.7622, 5.1404),
    ("b", 10.0, 3.1617, 0.3814, 3.5448),
];

fn geometry(case: &str) -> MultiAirfoil {
    let mut g = MultiAirfoil::from_file(format!("{DIR}/williams_{case}.dat")).unwrap();
    g.ref_chord = 1.0;
    g
}

/// Exact `(element, x, y, Cp)`, trailing-edge stagnation points excluded.
fn exact_cp(case: &str) -> Vec<(usize, f64, f64, f64)> {
    let mut out = Vec::new();
    let mut element = 0;
    let mut first = true;
    for line in fs::read_to_string(format!("{DIR}/williams_{case}_cp.txt"))
        .unwrap()
        .lines()
    {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|t| t.parse().unwrap())
            .collect();
        if v[0] == 999.0 {
            element += 1;
            first = true;
            continue;
        }
        if !first {
            out.push((element, v[0], v[1], v[2]));
        }
        first = false;
    }
    out
}

#[test]
fn williams_lift_per_element() {
    for (case, alpha, cl_main, cl_flap, cl_total) in CASES {
        let sol = MultiPanelSolver::new(geometry(case).repanel(480).unwrap())
            .unwrap()
            .solve_alpha(alpha, 0.0);
        let (main, flap) = (sol.elements[0].cl, sol.elements[1].cl);
        println!(
            "config {case}, alpha {alpha}: CL {:.4} ({cl_total}), main {main:.4} ({cl_main}), flap {flap:.4} ({cl_flap}), Kutta-Joukowski {:.4}",
            sol.cl, sol.cl_circulation
        );
        assert!(
            (sol.cl / cl_total - 1.0).abs() < 0.003,
            "config {case} total"
        );
        assert!((main / cl_main - 1.0).abs() < 0.003, "config {case} main");
        assert!((flap / cl_flap - 1.0).abs() < 0.01, "config {case} flap");
        assert!((sol.cl_circulation / cl_total - 1.0).abs() < 0.005);
    }
}

#[test]
fn williams_pressure_distribution() {
    for case in ["a", "b"] {
        // Panels on the tabulated points, so Cp is compared at the exact locations
        let sol = MultiPanelSolver::new(geometry(case))
            .unwrap()
            .solve_alpha(0.0, 0.0);
        let mut errors: Vec<f64> = exact_cp(case)
            .iter()
            .map(|&(k, x, y, cp)| {
                let e = &sol.elements[k];
                let i = (0..e.x.len())
                    .min_by(|&a, &b| {
                        let da = (e.x[a] - x).hypot(e.y[a] - y);
                        let db = (e.x[b] - x).hypot(e.y[b] - y);
                        da.total_cmp(&db)
                    })
                    .unwrap();
                (e.cp[i] - cp).abs()
            })
            .collect();
        errors.sort_by(f64::total_cmp);
        let median = errors[errors.len() / 2];
        let p90 = errors[errors.len() * 9 / 10];
        println!("config {case}: |dCp| median {median:.4}, 90 % {p90:.4}");
        assert!(median < 0.01, "config {case}: median |dCp| {median}");
        // The tabulated points are coarse at the leading edges (panel-resolution limited)
        assert!(p90 < 0.1, "config {case}: 90 % |dCp| {p90}");
    }
}
