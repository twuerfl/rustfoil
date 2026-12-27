// SPDX-License-Identifier: MIT OR Apache-2.0

//! Wind-tunnel measurements (`tests/data/measured/`, see `tools/fetch_measurements.py`):
//! lift at the measured incidence and drag at the measured lift, RMS per data set in the
//! attached range, as in `tools/compare_measured.py` (here with 1 deg polar steps).
//!
//! The limits hold the calibrated state; the deviations themselves are mostly shared with
//! XFOIL (tunnel incidence offsets, trip and flap-hinge details, see `docs/validation.md`).

use rayon::prelude::*;

#[path = "../examples/common/measured.rs"]
mod measured;
use measured::{cases, deviations, rms};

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

#[test]
fn measurements() {
    let cases = cases();
    assert_eq!(cases.len(), LIMITS.len());
    let results: Vec<(String, f64, f64)> = cases
        .par_iter()
        .map(|case| {
            let (dcl, dcd) = deviations(case);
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
