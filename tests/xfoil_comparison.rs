// SPDX-License-Identifier: MIT OR Apache-2.0

//! Comparison of clean-airfoil polars with XFOIL reference polars (Re = 1e6, M = 0,
//! Ncrit = 9) published on airfoiltools.com, stored in `tests/data/`
//! (download again with `python3 tools/fetch_xfoil_reference.py`).
//!
//! Tolerances: attached range |alpha| <= 8 deg: |dCl| <= 0.08, |dCm| <= 0.02, Cd within 30 %;
//! onset of trailing-edge separation 10 .. 12 deg: |dCl| <= 0.15; all of these must converge.
//! Stall range 14 .. 16 deg: |dCl| <= 0.25 (convergence not required; the result is then the
//! mean over the final coupling iterations).

use rustfoil::{OperatingConditions, PanelSolver, builtin_airfoil};

struct RefRow {
    alpha: f64,
    cl: f64,
    cd: f64,
    cm: f64,
}

fn reference(code: &str) -> Vec<RefRow> {
    let path = format!(
        "{}/tests/data/xfoil_{code}_re1000000.csv",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    text.lines()
        .skip_while(|l| !l.starts_with("Alpha,"))
        .skip(1)
        .filter_map(|l| {
            let v: Vec<f64> = l.split(',').filter_map(|x| x.parse().ok()).collect();
            (v.len() >= 5).then(|| RefRow {
                alpha: v[0],
                cl: v[1],
                cd: v[2],
                cm: v[4],
            })
        })
        .collect()
}

#[test]
fn compare_clean_polars_with_xfoil() {
    let cond = OperatingConditions {
        // The reference is XFOIL output
        turbulent_closure: rustfoil::TurbulentClosure::Published,
        reynolds: 1e6,
        ..Default::default()
    };
    let mut failures = Vec::new();

    for code in ["0012", "2412", "4412", "23012"] {
        let refs = reference(code);
        let solver = PanelSolver::new(builtin_airfoil(code, 160).unwrap()).unwrap();
        println!("NACA {code}: alpha | Cl ref / rustfoil | Cd ref / rustfoil | Cm ref / rustfoil");
        for k in 0..=12 {
            let alpha = -8.0 + 2.0 * k as f64;
            let Some(r) = refs.iter().find(|r| (r.alpha - alpha).abs() < 1e-6) else {
                continue;
            };
            let p = solver.solve_viscous(alpha, &cond).unwrap();
            println!(
                "  {alpha:5.1} | {:6.3} {:6.3} | {:.5} {:.5} | {:+.3} {:+.3}{}",
                r.cl,
                p.cl,
                r.cd,
                p.cd,
                r.cm,
                p.cm,
                if p.converged { "" } else { "  (not converged)" }
            );
            let mut fail = |msg: String| failures.push(format!("NACA {code} alpha {alpha}: {msg}"));
            if !p.converged && alpha <= 12.0 {
                fail("not converged".into());
            }
            if alpha.abs() <= 8.0 {
                if (p.cl - r.cl).abs() > 0.08 {
                    fail(format!("Cl {:.3} vs {:.3}", p.cl, r.cl));
                }
                if (p.cm - r.cm).abs() > 0.02 {
                    fail(format!("Cm {:.3} vs {:.3}", p.cm, r.cm));
                }
                if (p.cd / r.cd - 1.0).abs() > 0.30 {
                    fail(format!("Cd {:.5} vs {:.5}", p.cd, r.cd));
                }
            } else if (p.cl - r.cl).abs() > if alpha <= 12.0 { 0.15 } else { 0.25 } {
                fail(format!("Cl {:.3} vs {:.3}", p.cl, r.cl));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "deviations from XFOIL:\n{}",
        failures.join("\n")
    );
}
