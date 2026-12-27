// SPDX-License-Identifier: MIT OR Apache-2.0

//! Convergence benchmark of flapped sections:
//! `cargo run --release --example flap_benchmark [full | changes | mesh | high | quick] [case | all] [file.csv | -]
//! [edges | adapted | lip=0.002 | edges,lip=0.002]`
//! `full`: designed contours, 5 to 40 deg, Re 1e6 to 9e6, 240 and 320 panels; `changes`:
//! contour changes of 0.0001 chords at two Reynolds numbers, 240 panels; `mesh`: 10 and
//! 20 deg, one Reynolds number, 160 to 400 panels; `high`: 30 and 40 deg, one Reynolds number,
//! 240 and 320 panels; `quick`: a few points.
//! Last argument: `edges` panels clustered at the edges (default), `adapted` the same number by
//! local criteria; `lip=` least thickness of the shroud end, with the adapted paneling unless
//! `edges` is given too; `effort=` iterations per point; `turn=`, `longest=`, `te=`, `corner=`,
//! `gap=`, `growth=` single criteria.
//! Prints the share of converged points and the stages; the points themselves go to the file.

#[path = "common/flaps.rs"]
mod flaps;

use flaps::{CASES, FlapCase};
use rayon::prelude::*;
use rustfoil::{
    MultiPanelSolver, MultiViscousResult, OperatingConditions, PanelCriteria, PointStatus,
};
use std::collections::BTreeMap;

/// Largest number of iterations per point (a point that needs more counts as not converged).
const EFFORT: usize = 3000;
const ALPHAS: [f64; 4] = [-4.0, 0.0, 4.0, 8.0];

struct Run {
    case: &'static FlapCase,
    deflection: f64,
    reynolds: f64,
    panels: usize,
    seed: u64,
}

fn runs(which: &str) -> Vec<Run> {
    let (deflections, res, panels, seeds): (&[f64], &[f64], &[usize], &[u64]) = match which {
        "full" => (
            &[5.0, 10.0, 20.0, 30.0, 40.0],
            &[1e6, 2.5e6, 4.5e6, 9e6],
            &[240, 320],
            &[0],
        ),
        "changes" => (&[10.0, 20.0, 30.0], &[2.5e6, 4.5e6], &[240], &[0, 1, 2, 3]),
        "mesh" => (&[10.0, 20.0], &[2.5e6], &[160, 240, 320, 400], &[0]),
        "quick" => (&[10.0, 20.0], &[2.5e6], &[240], &[0]),
        "high" => (&[30.0, 40.0], &[2.5e6], &[240, 320], &[0]),
        _ => panic!("full, changes, mesh, high or quick"),
    };
    let mut out = Vec::new();
    for case in &CASES {
        for &deflection in deflections {
            for &reynolds in res {
                for &panels in panels {
                    for &seed in seeds {
                        out.push(Run {
                            case,
                            deflection,
                            reynolds,
                            panels,
                            seed,
                        });
                    }
                }
            }
        }
    }
    out
}

/// Criteria of the paneling, single ones replaced by `name=value`.
fn criteria(how: &str) -> PanelCriteria {
    let mut c = PanelCriteria::default();
    for (name, value) in how.split(',').filter_map(|t| t.split_once('=')) {
        let value: f64 = value.parse().unwrap();
        match name {
            "turn" => c.turn_deg = value,
            "longest" => c.longest = value,
            "te" => c.trailing_edge = value,
            "corner" => c.corner = value,
            "gap" => c.gap_share = value,
            "growth" => c.growth = value,
            "lip" | "effort" => {}
            _ => panic!("criterion {name}"),
        }
    }
    c
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let which = args.first().map_or("quick", |s| s.as_str());
    let mut list = runs(which);
    if let Some(name) = args.get(1).filter(|s| *s != "all") {
        list.retain(|r| r.case.name == name);
    }
    let how = args.get(3).map_or("edges", String::as_str);
    let lip: Option<f64> = how
        .split(',')
        .find_map(|t| t.strip_prefix("lip="))
        .map(|t| t.parse().unwrap());
    let edges = how.split(',').any(|t| t == "edges");
    let effort = how
        .split(',')
        .find_map(|t| t.strip_prefix("effort="))
        .map_or(EFFORT, |t| t.parse().unwrap());
    let criteria = criteria(how);
    let start = std::time::Instant::now();
    let results: Vec<(Run, Vec<MultiViscousResult>)> = list
        .into_par_iter()
        .with_max_len(1)
        .map(|r| {
            let cond = OperatingConditions {
                reynolds: r.reynolds,
                max_total_iterations: Some(effort),
                ..Default::default()
            };
            let solver = if edges {
                let geo = r.case.geometry_with_lip(r.deflection, r.seed, lip);
                MultiPanelSolver::new(geo.repanel_for_coupling(r.panels).unwrap()).unwrap()
            } else {
                r.case
                    .solver_adapted(r.deflection, r.seed, r.panels, lip, &criteria)
            };
            let sweep = solver.sweep_viscous(&ALPHAS, &cond).unwrap();
            (r, sweep)
        })
        .collect();
    let mut csv = String::from(
        "case,deflection,reynolds,panels,seed,alpha,cl,cd,cl_flap,result,iterations\n",
    );
    // Case and deflection: converged with the equations asked for, with the modified closure,
    // points in all, iterations
    let mut table: BTreeMap<(usize, i64), [usize; 4]> = BTreeMap::new();
    let mut stages: BTreeMap<String, usize> = BTreeMap::new();
    for (r, sweep) in &results {
        let k = CASES.iter().position(|c| c.name == r.case.name).unwrap();
        for p in sweep {
            let t = table.entry((k, r.deflection as i64)).or_default();
            match p.info.status {
                PointStatus::Converged => t[0] += 1,
                PointStatus::ModifiedClosure => t[1] += 1,
                _ => {}
            }
            t[2] += 1;
            t[3] += p.info.total_iterations;
            let result = p.info.to_string();
            csv += &format!(
                "{},{},{:e},{},{},{},{:.5},{:.6},{:.5},{result},{}\n",
                r.case.name,
                r.deflection,
                r.reynolds,
                r.panels,
                r.seed,
                p.alpha_deg,
                p.cl,
                p.cd,
                p.elements[1].cl,
                p.info.total_iterations
            );
            *stages.entry(result).or_default() += 1;
        }
    }
    if let Some(file) = args.get(2).filter(|f| *f != "-") {
        std::fs::write(file, csv).unwrap();
    }
    println!("{which}: converged + modified closure / points [iterations per point]");
    let mut all = [0; 4];
    for (k, case) in CASES.iter().enumerate() {
        let mut line = format!("{:14}", case.name);
        let mut sum = [0; 4];
        for (&(_, d), t) in table.range((k, 0)..(k + 1, 0)) {
            line += &format!(
                " | {d:2} deg {:3}+{}/{} [{}]",
                t[0],
                t[1],
                t[2],
                t[3] / t[2]
            );
            for i in 0..4 {
                sum[i] += t[i];
                all[i] += t[i];
            }
        }
        if sum[2] > 0 {
            println!("{line} | all {}+{}/{}", sum[0], sum[1], sum[2]);
        }
    }
    println!(
        "all {}+{}/{} = {:.1} %, {} iterations, {:.0} s",
        all[0],
        all[1],
        all[2],
        100.0 * (all[0] + all[1]) as f64 / all[2] as f64,
        all[3],
        start.elapsed().as_secs_f64()
    );
    for (s, n) in stages {
        println!("  {n:5} {s}");
    }
}
