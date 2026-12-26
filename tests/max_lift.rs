// SPDX-License-Identifier: MIT OR Apache-2.0

//! Search for the maximum lift, and the documented deviations near the stall
//! (`docs/validation.md`; full tables: `examples/stall_set.rs`, `examples/nlf_inverted.rs`).

use rayon::prelude::*;
use rustfoil::{
    Airfoil, MaxLiftSearch, MaxLiftStatus, OperatingConditions, PanelSolver, Point2D, Polar,
    builtin_airfoil, find_max_lift, find_max_lift_cancellable,
};
use std::sync::atomic::AtomicBool;

fn solver(naca: &str) -> PanelSolver {
    PanelSolver::new(builtin_airfoil(naca, 160).unwrap()).unwrap()
}

fn cond(reynolds: f64) -> OperatingConditions {
    OperatingConditions {
        reynolds,
        ..Default::default()
    }
}

/// The search gives the maximum of a sweep in 0.25 deg steps with less effort than a sweep
/// to 20 deg in 1 deg steps.
#[test]
fn search_matches_a_fine_sweep_with_less_effort() {
    [("4412", 6e6), ("4412", 1e6), ("23012", 1e6)]
        .par_iter()
        .for_each(|&(naca, re)| {
            let foil = builtin_airfoil(naca, 160).unwrap();
            let c = cond(re);
            let found = find_max_lift(&solver(naca), &c, &MaxLiftSearch::default()).unwrap();
            let best = found.best.unwrap();
            assert_eq!(found.status, MaxLiftStatus::Found, "{naca}");
            assert!(!best.info.is_fallback(), "{naca}: {}", best.info);
            let fine = Polar::sweep_alpha(&foil, &c, 0.0, 20.0, 0.25).unwrap();
            let cl = fine.rows.iter().map(|r| r.cl).fold(f64::MIN, f64::max);
            assert!(
                (best.cl - cl).abs() < 0.005,
                "{naca}: {} against {cl}",
                best.cl
            );
            let coarse = Polar::sweep_alpha(&foil, &c, 0.0, 20.0, 1.0).unwrap();
            let effort: usize = coarse.rows.iter().map(|r| r.info.total_iterations).sum();
            assert!(
                found.total_iterations < effort,
                "{naca}: {} iterations against {effort}",
                found.total_iterations
            );
        });
}

/// The status tells a maximum from the end of the range, and the minimum of a symmetric
/// section is its negative maximum.
#[test]
fn search_reports_how_it_ended() {
    let s = solver("0012");
    let c = cond(1e6);
    let range = |alpha_start: f64, alpha_limit: f64| MaxLiftSearch {
        alpha_start,
        alpha_limit,
        ..Default::default()
    };
    let up = find_max_lift(&s, &c, &range(0.0, 22.0)).unwrap();
    let down = find_max_lift(&s, &c, &MaxLiftSearch::minimum()).unwrap();
    assert_eq!(up.status, MaxLiftStatus::Found);
    assert_eq!(down.status, MaxLiftStatus::Found);
    let (cl_up, cl_down) = (up.best.unwrap().cl, down.best.unwrap().cl);
    assert!((cl_up + cl_down).abs() < 0.02, "{cl_up} {cl_down}");

    let short = find_max_lift(&s, &c, &range(0.0, 6.0)).unwrap();
    assert_eq!(short.status, MaxLiftStatus::RangeEnd);
    assert_eq!(short.best.unwrap().alpha_deg, 6.0);

    let stop = AtomicBool::new(true);
    let none = find_max_lift_cancellable(&s, &c, &range(0.0, 22.0), &stop).unwrap();
    assert_eq!(none.status, MaxLiftStatus::Cancelled);
    assert!(none.best.is_none());

    let bad = MaxLiftSearch {
        step: 0.0,
        ..Default::default()
    };
    assert!(find_max_lift(&s, &c, &bad).is_err());
}

/// Maximum lift at Re 6e6: holds the documented state, which is 8 to 26 % above the
/// measurements (NACA 0012: TM 4074, 1.61; the others read from charts of Report 824). The
/// limits allow 0.03 and 1 deg either way: a correction of the bias has to change this table.
#[test]
fn documented_maximum_lift_at_re_6e6() {
    // Section, transition, documented maximum and incidence (160 panels, M = 0), measured
    [
        ("0012", 0.05, 1.743, 18.0, 1.61),
        ("0009", 1.0, 1.658, 16.5, 1.32),
        ("2412", 1.0, 1.836, 17.75, 1.66),
        ("4412", 1.0, 1.902, 17.75, 1.67),
        ("4415", 1.0, 1.871, 19.25, 1.57),
    ]
    .par_iter()
    .for_each(|&(naca, xtr, cl, alpha, measured)| {
        let c = OperatingConditions {
            xtr_upper: xtr,
            xtr_lower: xtr,
            ..cond(6e6)
        };
        let found = find_max_lift(&solver(naca), &c, &MaxLiftSearch::default()).unwrap();
        let best = found.best.unwrap();
        println!(
            "NACA {naca}: {:.3} at {:.2} deg, {:+.1} % against the measurement",
            best.cl,
            best.alpha_deg,
            100.0 * (best.cl / measured - 1.0)
        );
        assert_eq!(found.status, MaxLiftStatus::Found, "{naca}");
        assert!(!best.info.is_fallback(), "{naca}: {}", best.info);
        assert!((best.cl - cl).abs() < 0.03, "{naca}: {}", best.cl);
        assert!(
            (best.alpha_deg - alpha).abs() <= 1.0,
            "{naca}: {}",
            best.alpha_deg
        );
    });
}

/// NLF(1)-0215F at Re 8e6: upright and inverted agree, and where the lift curve of the
/// actual equations ends early at negative lift, the flow is still attached (the end is a
/// failure of the iteration, not a stall).
#[test]
fn inverted_laminar_section() {
    let upright = Airfoil::from_dat_file("tests/data/airfoils/nlf1-0215f.dat")
        .unwrap()
        .repanel(160)
        .unwrap();
    let mirror = upright
        .points
        .iter()
        .rev()
        .map(|p| Point2D::new(p.x, -p.y))
        .collect();
    let inverted = Airfoil::from_points("inverted", mirror).unwrap();
    let c = OperatingConditions {
        forbid_fallback: true,
        ..cond(8e6)
    };
    let a = Polar::sweep_alpha(&upright, &c, 4.0, -2.0, 2.0).unwrap();
    let b = Polar::sweep_alpha(&inverted, &c, -4.0, 2.0, 2.0).unwrap();
    for (p, q) in a.rows.iter().zip(&b.rows) {
        assert!(
            (p.cl + q.cl).abs() < 0.005,
            "{}: {} {}",
            p.alpha,
            p.cl,
            q.cl
        );
    }
    let s = PanelSolver::new(upright).unwrap();
    let end = find_max_lift(&s, &c, &MaxLiftSearch::minimum()).unwrap();
    let last = end.best.unwrap();
    if end.status == MaxLiftStatus::NoSolutionBeyond {
        assert!(last.xsep_top.min(last.xsep_bot) > 0.99);
    } else {
        // Convergence improved: then the minimum has to be a real one
        assert!(last.cl < -0.7, "minimum {}", last.cl);
    }
}

/// A loss of lift only at a point with the modified closure is no minimum: with 320 panels
/// at Re 4.5e6 the point at -14 deg has lost lift, while the actual equations go on to
/// -0.907 at -15 deg. The search has to go on past that point.
#[test]
fn modified_closure_does_not_fake_an_extremum() {
    let foil = Airfoil::from_dat_file("tests/data/airfoils/nlf1-0215f.dat")
        .unwrap()
        .repanel(320)
        .unwrap();
    let search = MaxLiftSearch {
        alpha_start: -12.0,
        alpha_limit: -15.0,
        fine_step: 1.0,
        ..MaxLiftSearch::minimum()
    };
    let s = PanelSolver::new(foil).unwrap();
    let m = find_max_lift(&s, &cond(4.5e6), &search).unwrap();
    let best = m.best.unwrap();
    println!("{} at {}, {}", best.cl, best.alpha_deg, best.info);
    assert_eq!(m.status, MaxLiftStatus::RangeEnd);
    assert_eq!(best.alpha_deg, -15.0);
    assert!(!best.info.is_fallback());
    assert!((best.cl + 0.907).abs() < 0.03, "{}", best.cl);
}
