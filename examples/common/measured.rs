// SPDX-License-Identifier: MIT OR Apache-2.0

//! Deviations from the single-element wind-tunnel measurements in `tests/data/measured/`,
//! shared by `tests/measured_regression.rs` and `examples/closure_reference.rs`.

use rayon::prelude::*;
use rustfoil::{Airfoil, FlapSpec, OperatingConditions, Polar, TurbulentClosure, builtin_airfoil};
use std::collections::HashMap;

/// Step of the computed polars [deg].
const STEP: f64 = 1.0;

#[derive(Clone, Copy)]
struct Row {
    re: f64,
    alpha: Option<f64>,
    cl: Option<f64>,
    cd: Option<f64>,
}

pub struct Case {
    pub name: String,
    meta: HashMap<String, String>,
    rows: Vec<Row>,
}

fn read_case(path: &std::path::Path) -> Case {
    let mut meta = HashMap::new();
    let mut rows = Vec::new();
    for line in std::fs::read_to_string(path).unwrap().lines() {
        if let Some(h) = line.strip_prefix('#') {
            let (k, v) = h.split_once(':').unwrap();
            meta.insert(k.trim().to_string(), v.trim().to_string());
        } else if !line.starts_with("re,") && !line.trim().is_empty() {
            let f: Vec<Option<f64>> = line
                .split(',')
                .map(|t| (!t.is_empty()).then(|| t.parse().unwrap()))
                .collect();
            rows.push(Row {
                re: f[0].unwrap(),
                alpha: f[1],
                cl: f[2],
                cd: f[3],
            });
        }
    }
    let name = path.file_stem().unwrap().to_string_lossy().into_owned();
    Case { name, meta, rows }
}

/// Geometry as `rustfoil geometry ... --panels 240`, read back with 160 panels.
pub fn geometry(case: &Case) -> Airfoil {
    let meta = &case.meta;
    let geo: Vec<&str> = meta["geometry"].split_whitespace().collect();
    let mut foil = if geo[0] == "naca" {
        builtin_airfoil(geo[1], 240).unwrap()
    } else {
        Airfoil::from_dat_file(geo[0])
            .unwrap()
            .repanel(240)
            .unwrap()
    };
    let flap = meta.get("flap").map_or("none", String::as_str);
    if flap != "none" {
        let v: Vec<f64> = flap
            .split_whitespace()
            .map(|t| t.parse().unwrap())
            .collect();
        let spec = FlapSpec {
            hinge_x: v[1],
            hinge_y_frac: v[2],
            deflection_deg: v[0],
            seal_arc_ext: 0.03,
        };
        foil = foil.with_flap(spec, 240).unwrap();
    }
    Airfoil::from_dat_str(&foil.to_dat_string(), "measured")
        .unwrap()
        .repanel(160)
        .unwrap()
}

/// Rows within the attached range of their run: from 2 deg above the incidence of the
/// lowest to 2 deg below that of the highest measured lift; drag-polar rows (no incidence)
/// are all kept.
fn attached(rows: &[Row]) -> Vec<Row> {
    let mut res: Vec<f64> = rows.iter().map(|r| r.re).collect();
    res.sort_by(f64::total_cmp);
    res.dedup();
    let mut out = Vec::new();
    for re in res {
        let run: Vec<Row> = rows.iter().copied().filter(|r| r.re == re).collect();
        let with_a: Vec<(f64, f64)> = run.iter().filter_map(|r| Some((r.alpha?, r.cl?))).collect();
        if !with_a.is_empty() {
            let hi = with_a.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap().0 - 2.0;
            let lo = with_a.iter().min_by(|a, b| a.1.total_cmp(&b.1)).unwrap().0 + 2.0;
            out.extend(
                run.iter()
                    .filter(|r| r.alpha.is_some_and(|a| lo <= a && a <= hi) && r.cl.is_some()),
            );
        }
        out.extend(run.iter().filter(|r| r.alpha.is_none()));
    }
    out
}

fn interp(xs: &[f64], ys: &[f64], x: f64) -> Option<f64> {
    (1..xs.len()).find_map(|i| {
        (xs[i - 1] <= x && x <= xs[i]).then(|| {
            let f = if xs[i] > xs[i - 1] {
                (x - xs[i - 1]) / (xs[i] - xs[i - 1])
            } else {
                0.0
            };
            ys[i - 1] + f * (ys[i] - ys[i - 1])
        })
    })
}

/// Lift at the measured incidence and drag at the measured lift (branch below Cl_max).
fn predict(polar: &[(f64, f64, f64)], r: &Row) -> (Option<f64>, Option<f64>) {
    if polar.len() < 2 {
        return (None, None);
    }
    let a: Vec<f64> = polar.iter().map(|p| p.0).collect();
    let cl: Vec<f64> = polar.iter().map(|p| p.1).collect();
    let cl_at = r
        .alpha
        .filter(|&x| a[0] - 0.01 <= x && x <= a[a.len() - 1] + 0.01)
        .and_then(|x| interp(&a, &cl, x.clamp(a[0], a[a.len() - 1])));
    let imax = (0..polar.len())
        .max_by(|&i, &j| cl[i].total_cmp(&cl[j]))
        .unwrap();
    let imin = (0..=imax).min_by(|&i, &j| cl[i].total_cmp(&cl[j])).unwrap();
    let br = &polar[imin..=imax];
    let cd_at = r.cl.and_then(|c| {
        let x: Vec<f64> = br.iter().map(|p| p.1).collect();
        let y: Vec<f64> = br.iter().map(|p| p.2).collect();
        interp(&x, &y, c)
    });
    (cl_at, cd_at)
}

/// Conditions of a data set at the Reynolds number `re`.
pub fn conditions(
    case: &Case,
    re: f64,
    turbulent_closure: TurbulentClosure,
) -> OperatingConditions {
    let get = |k: &str, d: &str| {
        case.meta
            .get(k)
            .map_or(d, String::as_str)
            .split_whitespace()
            .map(|t| t.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let xtr = get("xtr", "1 1");
    OperatingConditions {
        reynolds: re,
        mach: get("mach", "0")[0],
        n_crit: get("ncrit", "9")[0],
        xtr_upper: xtr[0],
        xtr_lower: xtr[1],
        turbulent_closure,
        ..Default::default()
    }
}

/// Deviations of one data set at one Reynolds number.
#[allow(dead_code)]
pub struct Run {
    pub re: f64,
    /// Largest measured lift and its incidence.
    pub max: Option<(f64, f64)>,
    /// Points were measured at least 1 deg beyond the maximum.
    pub beyond_max: bool,
    pub dcl: Vec<f64>,
    /// Relative.
    pub dcd: Vec<f64>,
}

/// Deviations of one data set in the attached range, by Reynolds number.
pub fn runs(case: &Case, closure: TurbulentClosure) -> Vec<Run> {
    let foil = geometry(case);
    let rows = attached(&case.rows);
    let mut res: Vec<f64> = rows.iter().map(|r| r.re).collect();
    res.sort_by(f64::total_cmp);
    res.dedup();
    res.par_iter()
        .map(|&re| {
            let run: Vec<&Row> = rows.iter().filter(|r| r.re == re).collect();
            let al: Vec<f64> = run.iter().filter_map(|r| r.alpha).collect();
            let lo = al.iter().copied().fold(-2.0_f64, f64::min);
            let hi = al.iter().copied().fold(8.0_f64, f64::max);
            let cond = conditions(case, re, closure);
            let a0 = (lo / STEP).floor() * STEP - STEP;
            let a1 = (hi / STEP).ceil() * STEP + STEP;
            let polar: Vec<(f64, f64, f64)> = Polar::sweep_alpha(&foil, &cond, a0, a1, STEP)
                .unwrap()
                .rows
                .iter()
                .map(|p| (p.alpha, p.cl, p.cd))
                .collect();
            let (mut dcl, mut dcd) = (Vec::new(), Vec::new());
            for r in run {
                let (cl, cd) = predict(&polar, r);
                if let (Some(c), Some(m), Some(_)) = (cl, r.cl, r.alpha) {
                    dcl.push(c - m);
                }
                if let (Some(c), Some(m)) = (cd, r.cd) {
                    dcd.push(c / m - 1.0);
                }
            }
            let max = case
                .rows
                .iter()
                .filter(|r| r.re == re)
                .filter_map(|r| Some((r.cl?, r.alpha?)))
                .max_by(|a, b| a.0.total_cmp(&b.0));
            let beyond_max = max.is_some_and(|(_, a)| {
                case.rows
                    .iter()
                    .any(|r| r.re == re && r.cl.is_some() && r.alpha.is_some_and(|x| x >= a + 1.0))
            });
            Run {
                re,
                max,
                beyond_max,
                dcl,
                dcd,
            }
        })
        .collect()
}

/// Deviations (lift, relative drag) of one data set, all Reynolds numbers together.
#[allow(dead_code)]
pub fn deviations(case: &Case, closure: TurbulentClosure) -> (Vec<f64>, Vec<f64>) {
    let runs = runs(case, closure);
    (
        runs.iter().flat_map(|r| r.dcl.clone()).collect(),
        runs.iter().flat_map(|r| r.dcd.clone()).collect(),
    )
}

pub fn rms(v: &[f64]) -> f64 {
    (v.iter().map(|x| x * x).sum::<f64>() / v.len().max(1) as f64).sqrt()
}

/// All data sets of `tests/data/measured/`, sorted by file name.
pub fn cases() -> Vec<Case> {
    cases_in("tests/data/measured")
}

/// All data sets of a directory, sorted by file name.
pub fn cases_in(dir: &str) -> Vec<Case> {
    let mut paths: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "csv"))
        .collect();
    paths.sort();
    paths.iter().map(|p| read_case(p)).collect()
}
