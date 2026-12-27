// SPDX-License-Identifier: MIT OR Apache-2.0

//! Quick subset of the convergence benchmark of flapped sections (`examples/flap_benchmark.rs`,
//! results in docs/validation.md).

#[path = "../examples/common/flaps.rs"]
mod flaps;

use flaps::{CASES, FlapCase};
use rustfoil::{CascadeStage, MultiViscousResult, NewtonAttempt, OperatingConditions, PointStatus};

fn case(name: &str) -> &'static FlapCase {
    CASES.iter().find(|c| c.name == name).unwrap()
}

fn conditions(reynolds: f64) -> OperatingConditions {
    OperatingConditions {
        reynolds,
        max_total_iterations: Some(3000),
        ..Default::default()
    }
}

/// Fowler flap of 10 deg on a laminar section, Re 2.5e6: converges with the equations asked
/// for, as designed and with contour changes of 0.0001 chords, and the lift hardly changes.
/// From the local march alone no point of this case converges.
#[test]
fn fowler_flap_converges_and_ignores_small_contour_changes() {
    let alphas = [-4.0, 0.0, 4.0];
    let sweep = |seed: u64| -> Vec<MultiViscousResult> {
        case("NLF-F25")
            .solver(10.0, seed, 240)
            .sweep_viscous(&alphas, &conditions(2.5e6))
            .unwrap()
    };
    let designed = sweep(0);
    for seed in [0, 1] {
        for (r, d) in sweep(seed).iter().zip(&designed) {
            assert_eq!(
                r.info.status,
                PointStatus::Converged,
                "seed {seed}, alpha {}: {}",
                r.alpha_deg,
                r.info
            );
            assert!(
                (r.cl - d.cl).abs() < 0.02,
                "seed {seed}, alpha {}: CL {} against {}",
                r.alpha_deg,
                r.cl,
                d.cl
            );
        }
    }
}

/// A point that converges by continuation from zero incidence, without the sweeps, keeps that
/// solution: the sweeps are tried later and reach another branch here (CL 2.220 instead of 2.196).
#[test]
fn sweeps_do_not_replace_the_solution_from_zero_incidence() {
    let solver = case("NLF+0012").solver(10.0, 0, 240);
    let cond = conditions(1e6);
    let point = solver.solve_viscous(8.0, &cond).unwrap();
    assert_eq!(point.info.stage, Some(CascadeStage::ZeroIncidence));
    let neighbour = &solver.sweep_viscous(&[0.0, 8.0], &cond).unwrap()[1];
    assert!(
        (point.cl - neighbour.cl).abs() < 1e-3,
        "{} against {}",
        point.cl,
        neighbour.cl
    );
    let branches = solver.viscous_branches(8.0, &cond).unwrap();
    assert!(
        branches.iter().any(|b| (b.cl - point.cl).abs() > 0.01),
        "no other branch: the case does not test anything"
    );
}

/// The search for solution branches returns converged, distinct solutions in the order of their
/// lift and always contains the one of `solve_viscous`, also if that needs a late
/// stage of the cascade.
#[test]
fn branches_contain_the_solution_of_the_point() {
    for (name, deflection, alpha, reynolds, attempt) in [
        ("2412+0012", 20.0, 0.0, 1e6, NewtonAttempt::Free),
        ("4415-F30", 20.0, -4.0, 2.5e6, NewtonAttempt::PseudoTime),
    ] {
        let solver = case(name).solver(deflection, 0, 240);
        let cond = conditions(reynolds);
        let point = solver.solve_viscous(alpha, &cond).unwrap();
        assert_eq!(point.info.status, PointStatus::Converged, "{name}");
        assert_eq!(point.info.attempt, Some(attempt), "{name}");
        let branches = solver.viscous_branches(alpha, &cond).unwrap();
        assert!(branches.iter().all(|b| b.converged && b.cl.is_finite()));
        assert!(branches.windows(2).all(|w| w[0].cl >= w[1].cl));
        assert!(branches.iter().any(|b| b.cl == point.cl), "{name}");
    }
}

/// Flap of 40 deg: Newton's method alone finds no solution, the pseudo-time steps do, with the
/// flap separated, and the lift does not depend on the number of panels.
#[test]
fn pseudo_time_solves_a_separated_flap() {
    let [a, b] = [240, 320].map(|panels| {
        let solver = case("NLF-F25").solver(40.0, 0, panels);
        solver.solve_viscous(-4.0, &conditions(2.5e6)).unwrap()
    });
    for r in [&a, &b] {
        assert_eq!(r.info.status, PointStatus::Converged, "{}", r.info);
        assert!(r.cd > 0.05 && r.cl < 1.6, "CL {} CD {}", r.cl, r.cd);
    }
    assert_eq!(a.info.attempt, Some(NewtonAttempt::PseudoTime));
    assert!((a.cl - b.cl).abs() < 0.02, "{} against {}", a.cl, b.cl);
}
