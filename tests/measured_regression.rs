// SPDX-License-Identifier: MIT OR Apache-2.0

//! Wind-tunnel measurements (`tests/data/measured/`, see `tools/fetch_measurements.py`):
//! lift at the measured incidence and drag at the measured lift, RMS per data set in the
//! attached range, as in `tools/compare_measured.py` (here with 1 deg polar steps).
//!
//! The limits hold the state with the default closure (`TurbulentClosure::Measured`); the deviations themselves are mostly shared with
//! XFOIL (tunnel incidence offsets, trip and flap-hinge details, see `docs/validation.md`).

use rayon::prelude::*;

#[path = "../examples/common/measured.rs"]
mod measured;
use measured::{cases, deviations, rms};

/// RMS limits per data set (lift, relative drag): calibrated state (comment; XFOIL 6.99 on
/// the same geometry in brackets, from `tools/compare_measured.py`) plus 0.015 / 2 %.
const LIMITS: [(&str, f64, f64); 22] = [
    ("e387_ltpt", 0.052, 0.120),          // 0.037 10.0 % (0.041 11.8 %)
    ("e387_uiuc", 0.072, 0.140),          // 0.057 12.0 % (0.060 13.9 %)
    ("fx63137_uiuc", 0.118, 0.141),       // 0.103 12.1 % (0.128 19.5 %)
    ("mh32_uiuc", 0.072, 0.105),          // 0.057  8.5 % (0.060  8.4 %)
    ("naca0012_abbott", 0.041, 0.137),    // 0.026 11.7 % (0.034 11.6 %)
    ("naca0012_ladson", 0.060, 0.080),    // 0.045  6.0 % (0.069  5.5 %)
    ("naca2414_uiuc", 0.139, 0.104),      // 0.124  8.4 % (0.134  8.3 %)
    ("naca2415_uiuc", 0.098, 0.146),      // 0.083 12.6 % (0.084 13.6 %)
    ("naca64a010_uiuc", 0.052, 0.172),    // 0.037 15.2 % (0.064 19.4 %)
    ("rg15_uiuc", 0.089, 0.139),          // 0.074 11.9 % (0.078 11.6 %)
    ("s7012_flap0_uiuc", 0.096, 0.130),   // 0.081 11.0 % (0.080 10.4 %)
    ("s7012_flap10_uiuc", 0.226, 0.175),  // 0.211 15.5 % (0.201 16.3 %)
    ("s7012_flap5_uiuc", 0.133, 0.162),   // 0.118 14.2 % (0.111 14.1 %)
    ("sd6060_uiuc", 0.072, 0.107),        // 0.057  8.7 % (0.084  9.9 %)
    ("sd7003_uiuc", 0.057, 0.128),        // 0.042 10.8 % (0.044 11.9 %)
    ("sd7037_flap0_uiuc", 0.110, 0.177),  // 0.095 15.7 % (0.092 15.8 %)
    ("sd7037_flap10_uiuc", 0.190, 0.257), // 0.175 23.7 % (0.155 23.7 %)
    ("sd7037_flap5_uiuc", 0.107, 0.247),  // 0.092 22.7 % (0.076 23.1 %)
    ("sd7062_trip_uiuc", 0.034, 0.185),   // 0.019 16.5 % (0.022 14.2 %)
    ("sd7062_uiuc", 0.045, 0.122),        // 0.030 10.2 % (0.037 11.9 %)
    ("sg6043_trip_uiuc", 0.063, 0.221),   // 0.048 20.1 % (0.051 21.5 %)
    ("sg6043_uiuc", 0.060, 0.162),        // 0.045 14.2 % (0.039 13.8 %)
];

#[test]
fn measurements() {
    let cases = cases();
    assert_eq!(cases.len(), LIMITS.len());
    let results: Vec<(String, f64, f64)> = cases
        .par_iter()
        .map(|case| {
            let (dcl, dcd) = deviations(case, rustfoil::TurbulentClosure::default());
            (case.name.clone(), rms(&dcl), rms(&dcd))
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
