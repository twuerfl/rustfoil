// SPDX-License-Identifier: MIT OR Apache-2.0

//! Multi-element solution against digitized wind-tunnel data and the documented deviations
//! (`docs/validation.md`; full tables: `examples/multi_measured.rs`,
//! `examples/wake_study.rs`).

#[allow(dead_code)] // the example uses more of it
#[path = "../examples/common/mod.rs"]
mod common;

use common::{CONFIGS, cp_at, statistics, taps};
use rustfoil::{MultiAirfoil, MultiPanelSolver, OperatingConditions, Point2D, builtin_airfoil};

/// Accuracy of the digitized lift (+-0.03) and pressures (+-0.05), see the README of the data.
const READING_CL: f64 = 0.03;
const READING_CP: f64 = 0.05;

/// NLR 7301 with a 20 deg flap below the stall. The computed lift is 0.10 to 0.19 above the
/// measured one.
#[test]
fn nlr7301_flap_against_measurements() {
    let c = &CONFIGS[0];
    let solver = c.solver(240);
    let polar: Vec<_> = c.polar().into_iter().filter(|p| p.0 < 12.5).collect();
    let alphas: Vec<f64> = polar.iter().map(|p| p.0).collect();
    let cond = c.conditions(c.re_polar);
    let results = solver.sweep_viscous(&alphas, &cond).unwrap();
    let converged = results.iter().filter(|r| r.converged).count();
    assert!(
        converged + 1 >= results.len(),
        "{converged} of {}",
        results.len()
    );
    for (m, r) in polar.iter().zip(&results).filter(|(_, r)| r.converged) {
        let d = r.cl - m.1;
        println!(
            "alpha {:5.1}: CL {:.3} measured {:.3} ({d:+.3})",
            m.0, r.cl, m.1
        );
        assert!(
            (0.0..0.20 + READING_CL).contains(&d),
            "alpha {}: lift {} against {}",
            m.0,
            r.cl,
            m.1
        );
        assert!(r.cl < solver.solve_alpha(m.0, c.mach).cl);
        // Quarter chord as reference point (assumed for the data)
        let cm = m.3.unwrap();
        assert!((r.cm - cm).abs() < 0.04, "alpha {}: CM {}", m.0, r.cm);
    }
    let (alpha, file) = c.cp[0];
    let r = results.iter().find(|r| r.alpha_deg == alpha).unwrap();
    assert!(r.converged);
    let taps = taps(c, file);
    // Documented medians of |dCp|: main 0.07 / 0.08, flap 0.02 / 0.03
    for (element, upper, median) in [
        (0, true, 0.07),
        (0, false, 0.08),
        (1, true, 0.02),
        (1, false, 0.03),
    ] {
        let e = &r.elements[element];
        let d: Vec<f64> = taps
            .iter()
            .filter(|t| t.element == element && t.upper == upper)
            .map(|t| cp_at(t, &e.x, &e.y, &e.cp) - t.cp)
            .collect();
        let (n, _, med, _) = statistics(&d);
        assert!(n >= 8);
        assert!(
            med < median + READING_CP,
            "element {element} upper {upper}: {med}"
        );
    }
}

/// The coordinate file of GA(W)-1 with 20 deg flap fits the measured lift: friction takes 5 to
/// 25 % of the inviscid lift. The file includes the blunt base of the flap in the closed contour;
/// with the base taken as surface the inviscid lift was 1.38, below the measured 1.80.
#[test]
fn gaw1_flap_geometry_fits_its_data() {
    let c = &CONFIGS[1];
    let mut geo = MultiAirfoil::from_file(format!("{}/{}", common::DIR, c.geometry)).unwrap();
    geo.ref_chord = 1.0;
    let solver = MultiPanelSolver::new(geo.repanel(480).unwrap()).unwrap();
    for (alpha, expected) in [(0.0, 2.13), (10.0, 3.49)] {
        let measured = c.polar().iter().find(|p| p.0 == alpha).unwrap().1;
        let inviscid = solver.solve_alpha(alpha, 0.0).cl;
        println!("alpha {alpha}: inviscid {inviscid:.3}, measured {measured:.3}");
        assert!((inviscid - expected).abs() < 0.03, "{inviscid}");
        assert!((0.75..0.95).contains(&(measured / inviscid)));
    }
}

/// Lift above the inviscid value (NACA 2412 with a slotted 0.3c flap at 10 deg,
/// alpha = -4 deg): the same with 160 and 320 panels, so no error of the discretization.
#[test]
fn lift_above_inviscid_is_independent_of_the_paneling() {
    let excess = |panels: usize| {
        let (s, c) = 10.0_f64.to_radians().sin_cos();
        let main = builtin_airfoil("2412", 200).unwrap().points;
        let flap = builtin_airfoil("0012", 120)
            .unwrap()
            .points
            .iter()
            .map(|p| {
                let (x, y) = (0.3 * p.x, 0.3 * p.y);
                Point2D::new(0.95 + c * x + s * y, -0.04 - s * x + c * y)
            })
            .collect();
        let geo = MultiAirfoil::from_contours("slotted", vec![main, flap]).unwrap();
        let solver = MultiPanelSolver::new(geo.repanel_for_coupling(panels).unwrap()).unwrap();
        let cond = OperatingConditions {
            reynolds: 1e6,
            ..Default::default()
        };
        let r = &solver.sweep_viscous(&[-4.0], &cond).unwrap()[0];
        assert!(r.converged);
        r.cl - solver.solve_alpha(-4.0, 0.0).cl
    };
    let (a, b) = (excess(160), excess(320));
    assert!((a - b).abs() < 0.003, "{a} {b}");
    assert!((a - 0.025).abs() < 0.005, "{a}");
}
