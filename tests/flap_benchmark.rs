// SPDX-License-Identifier: MIT OR Apache-2.0

//! Quick subset of the convergence benchmark of flapped sections (`examples/flap_benchmark.rs`,
//! results in docs/validation.md).

#[path = "../examples/common/flaps.rs"]
mod flaps;

use flaps::{CASES, FlapCase};
use rustfoil::{MultiViscousResult, OperatingConditions, PointStatus};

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

/// The search for solution branches returns converged, distinct solutions in the order of their
/// lift and contains the one of `solve_viscous`.
#[test]
fn branches_contain_the_solution_of_the_point() {
    let solver = case("2412+0012").solver(20.0, 0, 240);
    let cond = conditions(1e6);
    let point = solver.solve_viscous(0.0, &cond).unwrap();
    let branches = solver.viscous_branches(0.0, &cond).unwrap();
    assert!(branches.iter().all(|b| b.converged && b.cl.is_finite()));
    assert!(branches.windows(2).all(|w| w[0].cl >= w[1].cl));
    assert!(branches.iter().any(|b| (b.cl - point.cl).abs() < 0.005));
}
