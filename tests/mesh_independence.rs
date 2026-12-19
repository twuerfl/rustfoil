// SPDX-License-Identifier: MIT OR Apache-2.0

//! Airfoils read from coarse coordinate files (UIUC database, `tools/fetch_airfoils.py`)
//! must give nearly the same lift with 160 and 240 panels, and friction must not raise the
//! lift above the inviscid value at positive incidence.

use rayon::prelude::*;
use rustfoil::airfoil::Airfoil;
use rustfoil::{OperatingConditions, PanelSolver};

#[test]
fn coordinate_files_are_mesh_independent() {
    let cases = [("gaw1", 2.5e6), ("gu25-5-11-8", 2.5e6), ("nlf1-0215f", 8e6)];
    let alphas = [-4.0, 0.0, 4.0, 8.0];
    let jobs: Vec<(&str, f64, f64)> = cases
        .iter()
        .flat_map(|&(f, re)| alphas.iter().map(move |&a| (f, re, a)))
        .collect();
    let failures: Vec<String> = jobs
        .par_iter()
        .filter_map(|&(file, re, alpha)| {
            let raw = Airfoil::from_dat_file(format!("tests/data/airfoils/{file}.dat")).unwrap();
            let cond = OperatingConditions {
                reynolds: re,
                max_iterations: 100,
                ..Default::default()
            };
            let mut cl = Vec::new();
            let mut cl_inv = 0.0;
            for np in [160, 240] {
                let s = PanelSolver::new(raw.repanel(np).unwrap()).unwrap();
                if np == 160 {
                    cl_inv = s.solve_alpha(alpha, 0.0).cl;
                }
                cl.push(s.solve_viscous(alpha, &cond).unwrap().cl);
            }
            let diff = (cl[0] - cl[1]).abs();
            let tol = (0.03 * cl[1].abs()).max(0.015);
            if diff > tol {
                return Some(format!(
                    "{file} alpha {alpha}: Cl 160 {:.4} vs 240 {:.4}",
                    cl[0], cl[1]
                ));
            }
            if alpha >= 0.0 && cl[0].max(cl[1]) > cl_inv + 0.005 {
                return Some(format!(
                    "{file} alpha {alpha}: viscous Cl {:.4}/{:.4} above inviscid {cl_inv:.4}",
                    cl[0], cl[1]
                ));
            }
            None
        })
        .collect();
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
