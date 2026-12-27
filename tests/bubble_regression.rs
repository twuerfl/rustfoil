// SPDX-License-Identifier: MIT OR Apache-2.0

//! Laminar separation bubbles (leading edge, flap hinge, trailing edge) against XFOIL 6.99:
//! transition locations, drag and lift of the Newton coupling. Reference values in
//! `tests/data/xfoil_bubbles.csv` (`python3 tools/xtr_scan.py --export ...`); the geometry
//! is built as by `rustfoil geometry <args> --panels 240` and read back with 160 panels, as
//! in `tools/xtr_scan.py`.

use rayon::prelude::*;
use rustfoil::{Airfoil, FlapSpec, OperatingConditions, PanelSolver, builtin_airfoil};

/// Points where XFOIL's own solution depends on its history (lower-surface transition of
/// GU25-5(11)8 jumps between distant stations): not compared.
const AMBIGUOUS: [(&str, f64); 2] = [("gu25", 0.0), ("gu25", 2.0)];

struct Ref {
    case: String,
    re: f64,
    alpha: f64,
    cl: f64,
    cd: f64,
    xtr: [f64; 2],
}

fn references() -> Vec<Ref> {
    std::fs::read_to_string("tests/data/xfoil_bubbles.csv")
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("case"))
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let v = |i: usize| f[i].parse::<f64>().unwrap();
            Ref {
                case: f[0].to_string(),
                re: v(1),
                alpha: v(2),
                cl: v(3),
                cd: v(4),
                xtr: [v(5), v(6)],
            }
        })
        .collect()
}

fn geometry(case: &str) -> Airfoil {
    let fine = if case == "gu25" {
        Airfoil::from_dat_file("tests/data/airfoils/gu25-5-11-8.dat")
            .unwrap()
            .repanel(240)
            .unwrap()
    } else {
        let mut parts = case.split(' ');
        let base = builtin_airfoil(parts.next().unwrap(), 240).unwrap();
        match parts.next() {
            Some(flap) => {
                let deg: f64 = flap.trim_start_matches('f').parse().unwrap();
                let spec = FlapSpec {
                    hinge_x: 0.75,
                    hinge_y_frac: 0.5,
                    deflection_deg: deg,
                    seal_arc_ext: 0.03,
                };
                base.with_flap(spec, 240).unwrap()
            }
            None => base,
        }
    };
    // Through the coordinate file format, as the CLI does
    Airfoil::from_dat_str(&fine.to_dat_string(), case)
        .unwrap()
        .repanel(160)
        .unwrap()
}

#[test]
fn bubbles_match_xfoil() {
    let refs = references();
    assert_eq!(refs.len(), 26);
    let results: Vec<(&Ref, [f64; 4])> = refs
        .par_iter()
        .map(|r| {
            let solver = PanelSolver::new(geometry(&r.case)).unwrap();
            let cond = OperatingConditions {
                // The reference is XFOIL output
                turbulent_closure: rustfoil::TurbulentClosure::Published,
                reynolds: r.re,
                ..Default::default()
            };
            let res = solver.solve_viscous(r.alpha, &cond).unwrap();
            (r, [res.cl, res.cd, res.xtr_top, res.xtr_bot])
        })
        .collect();

    let (mut sx, mut scd, mut scl, mut n) = (0.0, 0.0, 0.0, 0.0);
    let mut failures = Vec::new();
    for (r, [cl, cd, xt, xb]) in &results {
        let dxt = [xt - r.xtr[0], xb - r.xtr[1]];
        let dcd = cd / r.cd - 1.0;
        let dcl = cl - r.cl;
        println!(
            "{:9} {:5.1}: dxtr {:+.4} {:+.4}, dCd {:+5.1} %, dCl {:+.3}",
            r.case,
            r.alpha,
            dxt[0],
            dxt[1],
            100.0 * dcd,
            dcl
        );
        if AMBIGUOUS.contains(&(r.case.as_str(), r.alpha)) {
            continue;
        }
        sx += dxt[0] * dxt[0] + dxt[1] * dxt[1];
        scd += dcd * dcd;
        scl += dcl * dcl;
        n += 1.0;
        // Per point: transition within 0.03 c, drag within 12 %, lift within 0.05
        if dxt.iter().any(|d| d.abs() > 0.03) || dcd.abs() > 0.12 || dcl.abs() > 0.05 {
            failures.push(format!(
                "{} alpha {}: dxtr {:+.4}/{:+.4}, dCd {:+.1} %, dCl {:+.3}",
                r.case,
                r.alpha,
                dxt[0],
                dxt[1],
                100.0 * dcd,
                dcl
            ));
        }
    }
    let (rx, rcd, rcl) = ((sx / (2.0 * n)).sqrt(), (scd / n).sqrt(), (scl / n).sqrt());
    println!("RMS dxtr {rx:.4}, dCd {:.1} %, dCl {rcl:.3}", 100.0 * rcd);
    // Calibrated state: RMS dxtr 0.0055, dCd 3.7 %, dCl 0.013
    if rx > 0.008 || rcd > 0.045 || rcl > 0.018 {
        failures.push(format!(
            "RMS dxtr {rx:.4}, dCd {:.1} %, dCl {rcl:.3}",
            100.0 * rcd
        ));
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
