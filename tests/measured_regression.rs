// SPDX-License-Identifier: MIT OR Apache-2.0

//! Wind-tunnel measurements (`tests/data/measured/`, see `tools/fetch_measurements.py`):
//! lift at the measured incidence and drag at the measured lift, RMS per data set in the
//! attached range, as in `tools/compare_measured.py` (here with 1 deg polar steps).
//!
//! The limits hold the calibrated state; the deviations themselves are mostly shared with
//! XFOIL (tunnel incidence offsets, trip and flap-hinge details, see `docs/validation.md`).

use rayon::prelude::*;
use rustfoil::{Airfoil, FlapSpec, OperatingConditions, Polar, builtin_airfoil};
use std::collections::HashMap;

const STEP: f64 = 1.0;

/// RMS limits per data set (lift, relative drag): calibrated state (comment; XFOIL 6.99 on
/// the same geometry in brackets, from `tools/compare_measured.py`) plus 0.015 / 2 %.
const LIMITS: [(&str, f64, f64); 22] = [
    ("e387_ltpt", 0.058, 0.100),          // 0.043  8.0 % (0.041 11.8 %)
    ("e387_uiuc", 0.076, 0.138),          // 0.061 11.8 % (0.060 13.9 %)
    ("fx63137_uiuc", 0.135, 0.154),       // 0.120 13.4 % (0.128 19.5 %)
    ("mh32_uiuc", 0.077, 0.111),          // 0.062  9.1 % (0.060  8.4 %)
    ("naca0012_abbott", 0.043, 0.127),    // 0.028 10.7 % (0.034 11.6 %)
    ("naca0012_ladson", 0.085, 0.085),    // 0.070  6.5 % (0.069  5.5 %)
    ("naca2414_uiuc", 0.144, 0.103),      // 0.129  8.3 % (0.134  8.3 %)
    ("naca2415_uiuc", 0.102, 0.149),      // 0.087 12.9 % (0.084 13.6 %)
    ("naca64a010_uiuc", 0.053, 0.168),    // 0.038 14.8 % (0.064 19.4 %)
    ("rg15_uiuc", 0.091, 0.142),          // 0.076 12.2 % (0.078 11.6 %)
    ("s7012_flap0_uiuc", 0.100, 0.139),   // 0.085 11.9 % (0.080 10.4 %)
    ("s7012_flap10_uiuc", 0.237, 0.183),  // 0.222 16.3 % (0.201 16.3 %)
    ("s7012_flap5_uiuc", 0.136, 0.167),   // 0.121 14.7 % (0.111 14.1 %)
    ("sd6060_uiuc", 0.074, 0.112),        // 0.059  9.2 % (0.084  9.9 %)
    ("sd7003_uiuc", 0.058, 0.125),        // 0.043 10.5 % (0.044 11.9 %)
    ("sd7037_flap0_uiuc", 0.113, 0.181),  // 0.098 16.1 % (0.092 15.8 %)
    ("sd7037_flap10_uiuc", 0.212, 0.271), // 0.197 25.1 % (0.155 23.7 %)
    ("sd7037_flap5_uiuc", 0.114, 0.255),  // 0.099 23.5 % (0.076 23.1 %)
    ("sd7062_trip_uiuc", 0.070, 0.178),   // 0.055 15.8 % (0.022 14.2 %)
    ("sd7062_uiuc", 0.045, 0.121),        // 0.030 10.1 % (0.037 11.9 %)
    ("sg6043_trip_uiuc", 0.089, 0.275),   // 0.074 25.5 % (0.051 21.5 %)
    ("sg6043_uiuc", 0.059, 0.122),        // 0.044 10.2 % (0.039 13.8 %)
];

#[derive(Clone, Copy)]
struct Row {
    re: f64,
    alpha: Option<f64>,
    cl: Option<f64>,
    cd: Option<f64>,
}

struct Case {
    name: String,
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
fn geometry(meta: &HashMap<String, String>) -> Airfoil {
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

/// Deviations (lift, relative drag) of one data set.
fn deviations(case: &Case) -> (Vec<f64>, Vec<f64>) {
    let foil = geometry(&case.meta);
    let get = |k: &str, d: &str| {
        case.meta
            .get(k)
            .map_or(d, String::as_str)
            .split_whitespace()
            .map(|t| t.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let xtr = get("xtr", "1 1");
    let rows = attached(&case.rows);
    let mut res: Vec<f64> = rows.iter().map(|r| r.re).collect();
    res.sort_by(f64::total_cmp);
    res.dedup();
    let runs: Vec<(Vec<f64>, Vec<f64>)> = res
        .par_iter()
        .map(|&re| {
            let run: Vec<&Row> = rows.iter().filter(|r| r.re == re).collect();
            let al: Vec<f64> = run.iter().filter_map(|r| r.alpha).collect();
            let lo = al.iter().copied().fold(-2.0_f64, f64::min);
            let hi = al.iter().copied().fold(8.0_f64, f64::max);
            let cond = OperatingConditions {
                reynolds: re,
                mach: get("mach", "0")[0],
                n_crit: get("ncrit", "9")[0],
                xtr_upper: xtr[0],
                xtr_lower: xtr[1],
                ..Default::default()
            };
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
            (dcl, dcd)
        })
        .collect();
    runs.into_iter()
        .fold((Vec::new(), Vec::new()), |(mut a, mut b), (x, y)| {
            a.extend(x);
            b.extend(y);
            (a, b)
        })
}

fn rms(v: &[f64]) -> f64 {
    (v.iter().map(|x| x * x).sum::<f64>() / v.len().max(1) as f64).sqrt()
}

#[test]
fn measurements() {
    let mut paths: Vec<_> = std::fs::read_dir("tests/data/measured")
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "csv"))
        .collect();
    paths.sort();
    assert_eq!(paths.len(), LIMITS.len());
    let results: Vec<(String, f64, f64)> = paths
        .par_iter()
        .map(|p| {
            let case = read_case(p);
            let (dcl, dcd) = deviations(&case);
            (case.name, rms(&dcl), rms(&dcd))
        })
        .collect();
    let mut failures = Vec::new();
    for (name, rcl, rcd) in &results {
        println!("{name:20} dCl {rcl:.3}  dCd {:4.1} %", 100.0 * rcd);
        let (_, lcl, lcd) = LIMITS
            .iter()
            .find(|l| l.0 == name)
            .unwrap_or_else(|| panic!("no limit for {name}"));
        if rcl > lcl || rcd > lcd {
            failures.push(format!(
                "{name}: dCl {rcl:.3} (limit {lcl}), dCd {:.1} % (limit {:.1} %)",
                100.0 * rcd,
                100.0 * lcd
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
