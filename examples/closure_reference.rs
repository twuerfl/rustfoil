// SPDX-License-Identifier: MIT OR Apache-2.0

//! Constants A and B of the G-beta locus against both references, measurements and XFOIL
//! output: maximum lift of five sections at Re 6e6, NACA 0012 of TM 4074, the 22 measured
//! data sets in the attached range, and the four XFOIL polars at Re 1e6.
//! `cargo run --release --features study --example closure_reference [A,B ...]` with factors
//! on A and B of the published closure (default: the table of `docs/validation.md`, about 15 min). The factor of
//! `TurbulentClosure::MaxLiftHighRe` was chosen from this output, with the two fit sections only.

#[path = "common/measured.rs"]
mod measured;

use measured::{cases, deviations, rms};
use rayon::prelude::*;
use rustfoil::study::{self, Parameters};
use rustfoil::{
    MaxLiftSearch, MaxLiftStatus, OperatingConditions, PanelSolver, Polar, TurbulentClosure,
    builtin_airfoil, find_max_lift,
};

/// Section, forced transition, measured maximum lift (sources: `stall_set.rs`), in the order
/// fit sections, sections held back, NACA 0009 (its stall may start at the leading edge).
const CL_MAX: [(&str, f64, f64); 5] = [
    ("0012", 0.05, 1.61),
    ("4412", 1.0, 1.64),
    ("2412", 1.0, 1.67),
    ("4415", 1.0, 1.57),
    ("0009", 1.0, 1.32),
];

fn maximum_lift() -> String {
    let out: Vec<String> = CL_MAX
        .par_iter()
        .map(|&(naca, xtr, measured)| {
            let solver = PanelSolver::new(builtin_airfoil(naca, 160).unwrap()).unwrap();
            let cond = OperatingConditions {
                reynolds: 6e6,
                turbulent_closure: TurbulentClosure::Published,
                xtr_upper: xtr,
                xtr_lower: xtr,
                ..Default::default()
            };
            let m = find_max_lift(&solver, &cond, &MaxLiftSearch::default()).unwrap();
            let Some(b) = m.best else {
                return format!("{naca} -");
            };
            let sure = m.status == MaxLiftStatus::Found && !b.info.is_fallback();
            format!(
                "{naca} {:.3}@{:.2} {:+.1} %{}",
                b.cl,
                b.alpha_deg,
                100.0 * (b.cl / measured - 1.0),
                if sure { "" } else { "*" }
            )
        })
        .collect();
    out.join(" | ")
}

/// RMS deviation of lift and relative drag from the XFOIL polars, |alpha| <= 8 deg, and of
/// lift at 10 to 16 deg.
fn xfoil() -> String {
    let cond = OperatingConditions {
        reynolds: 1e6,
        turbulent_closure: TurbulentClosure::Published,
        ..Default::default()
    };
    let d: Vec<[Vec<f64>; 3]> = ["0012", "2412", "4412", "23012"]
        .par_iter()
        .map(|code| {
            let text =
                std::fs::read_to_string(format!("tests/data/xfoil_{code}_re1000000.csv")).unwrap();
            let refs: Vec<Vec<f64>> = text
                .lines()
                .skip_while(|l| !l.starts_with("Alpha,"))
                .skip(1)
                .map(|l| l.split(',').filter_map(|x| x.parse().ok()).collect())
                .filter(|v: &Vec<f64>| v.len() >= 5)
                .collect();
            let foil = builtin_airfoil(code, 160).unwrap();
            let polar = Polar::sweep_alpha(&foil, &cond, -8.0, 16.0, 1.0).unwrap();
            let mut d = [vec![], vec![], vec![]];
            for p in polar.rows.iter().filter(|p| p.cl.is_finite()) {
                let Some(r) = refs.iter().find(|r| (r[0] - p.alpha).abs() < 1e-6) else {
                    continue;
                };
                if p.alpha <= 8.0 {
                    d[0].push(p.cl - r[1]);
                    d[1].push(p.cd / r[2] - 1.0);
                } else if p.alpha >= 10.0 {
                    d[2].push(p.cl - r[1]);
                }
            }
            d
        })
        .collect();
    let all = |k: usize| rms(&d.iter().flat_map(|d| d[k].clone()).collect::<Vec<_>>());
    format!(
        "dCL {:.4}, dCD {:.1} %; 10-16 deg dCL {:.4}",
        all(0),
        100.0 * all(1),
        all(2)
    )
}

/// RMS deviations from the measured data sets in the attached range, in groups.
fn measurements() -> String {
    let cases = cases();
    let d: Vec<_> = cases
        .par_iter()
        .map(|c| (c.name.as_str(), deviations(c, TurbulentClosure::Published)))
        .collect();
    let group = |name: &str, member: &dyn Fn(&str) -> bool| {
        let pick = |drag: bool| {
            let v: Vec<f64> = d
                .iter()
                .filter(|(n, _)| member(n))
                .flat_map(|(_, (l, c))| if drag { c.clone() } else { l.clone() })
                .collect();
            let mean = v.iter().sum::<f64>() / v.len() as f64;
            (rms(&v), mean)
        };
        let ((l, lm), (c, cm)) = (pick(false), pick(true));
        format!(
            "{name} dCL {l:.4} (mean {lm:+.4}), dCD {:.1} % (mean {:+.1} %)",
            100.0 * c,
            100.0 * cm
        )
    };
    [
        group("0012 Re 6e6 tripped", &|n| n == "naca0012_ladson"),
        group("0012 Re 6e6 free", &|n| n == "naca0012_abbott"),
        group("E387 LTPT", &|n| n == "e387_ltpt"),
        group("UIUC", &|n| n.ends_with("_uiuc")),
    ]
    .join("\n    ")
}

fn main() {
    let mut variants: Vec<(f64, f64)> = std::env::args()
        .skip(1)
        .map(|a| {
            let (a, b) = a.split_once(',').expect("A,B");
            (a.parse().unwrap(), b.parse().unwrap())
        })
        .collect();
    if variants.is_empty() {
        variants = vec![(1.0, 1.0), (1.0, 1.2), (1.0, 1.3), (1.0, 1.4), (1.1, 1.0)];
    }
    println!("* no maximum between two falls of the lift, or a modified solution");
    for (fa, fb) in variants {
        study::set(Parameters {
            g_a: Parameters::ACTUAL.g_a * fa,
            g_b: Parameters::ACTUAL.g_b * fb,
            ..Parameters::ACTUAL
        });
        println!("\nA x {fa}, B x {fb}");
        println!("    CLmax {}", maximum_lift());
        println!("    {}", measurements());
        println!("    XFOIL {}", xfoil());
    }
}
