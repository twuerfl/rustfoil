// SPDX-License-Identifier: MIT OR Apache-2.0

//! How a point was obtained: mode, stage and status of the results, option without
//! fallbacks, limits of the effort, cancellation, unreached target lift, range of the Mach
//! number.

use rustfoil::{
    Airfoil, CascadeStage, FlapSpec, FoilError, MachStatus, MultiAirfoil, MultiPanelSolver,
    OperatingConditions, PanelSolver, PointStatus, Polar, SolverMode, TurbulentClosure,
    builtin_airfoil,
};
use std::sync::atomic::{AtomicBool, Ordering};

/// NACA 0009 with a 0.20c flap at `deflection_deg`.
fn flapped(deflection_deg: f64) -> PanelSolver {
    let flap = FlapSpec {
        hinge_x: 0.8,
        hinge_y_frac: 0.5,
        deflection_deg,
        seal_arc_ext: 0.03,
    };
    let foil = builtin_airfoil("0009", 160).unwrap();
    PanelSolver::new(foil.with_flap(flap, 160).unwrap()).unwrap()
}

fn conditions(reynolds: f64) -> OperatingConditions {
    OperatingConditions {
        reynolds,
        ..Default::default()
    }
}

/// Two NACA 2412 behind each other.
fn tandem() -> MultiPanelSolver {
    let front = builtin_airfoil("2412", 100).unwrap().points;
    let rear = front
        .iter()
        .map(|p| rustfoil::Point2D::new(p.x + 1.5, p.y + 0.3))
        .collect();
    let geo = MultiAirfoil::from_contours("tandem", vec![front, rear]).unwrap();
    MultiPanelSolver::new(geo.repanel_for_coupling(100).unwrap()).unwrap()
}

#[test]
fn result_names_the_mode_that_produced_it() {
    let cond = conditions(2.76e6);
    let small = flapped(5.0).solve_viscous(0.0, &cond).unwrap();
    assert_eq!(small.info.mode_used, SolverMode::NewtonCoupled);
    assert_eq!(small.info.status, PointStatus::Converged);
    assert_eq!(small.info.stage, Some(CascadeStage::Start));
    assert!(small.info.last_step < 2e-6, "{:?}", small.info);
    assert!(!small.info.is_fallback());

    let solver = flapped(40.0);
    let large = solver.solve_viscous(0.0, &cond).unwrap();
    assert_eq!(large.info.mode_requested, SolverMode::NewtonCoupled);
    assert_eq!(large.info.mode_used, SolverMode::HybridCoupled);
    assert_eq!(large.info.stage, Some(CascadeStage::DisplacementBody));
    assert!(large.info.is_fallback() && large.converged && large.cl.is_finite());

    // The same point without fallbacks: no values, but a result
    let strict = OperatingConditions {
        forbid_fallback: true,
        ..cond
    };
    let none = solver.solve_viscous(0.0, &strict).unwrap();
    assert_eq!(none.info.status, PointStatus::NotConverged);
    assert_eq!(none.info.mode_used, SolverMode::NewtonCoupled);
    assert!(!none.converged && none.cl.is_nan() && none.cd.is_nan());
    assert!(none.info.last_step.is_finite());
}

#[test]
fn forbidding_fallbacks_does_not_change_converged_points() {
    let foil = builtin_airfoil("2412", 120).unwrap();
    let cond = conditions(1e6);
    let strict = OperatingConditions {
        forbid_fallback: true,
        max_total_iterations: Some(100_000),
        ..cond
    };
    let a = Polar::sweep_alpha(&foil, &cond, -2.0, 6.0, 4.0).unwrap();
    let b = Polar::sweep_alpha(&foil, &strict, -2.0, 6.0, 4.0).unwrap();
    assert_eq!(a.rows.len(), 3);
    for (x, y) in a.rows.iter().zip(&b.rows) {
        assert_eq!((x.cl, x.cd, x.cm, x.info), (y.cl, y.cd, y.cm, y.info));
    }
}

/// Newton iterations are limited by their own field; `max_iterations` acts on the
/// displacement-body solver only.
#[test]
fn newton_iteration_limit() {
    let solver = PanelSolver::new(builtin_airfoil("2412", 120).unwrap()).unwrap();
    let cond = OperatingConditions {
        max_newton_iterations: Some(2),
        ..conditions(1e6)
    };
    let r = solver.solve_viscous(0.0, &cond).unwrap();
    assert_eq!(r.info.mode_used, SolverMode::HybridCoupled);
}

#[test]
fn no_point_exceeds_the_effort_limit() {
    let solver = flapped(40.0);
    for limit in [0, 1, 20, 100] {
        let cond = OperatingConditions {
            max_total_iterations: Some(limit),
            ..conditions(2.76e6)
        };
        let r = solver.solve_viscous(0.0, &cond).unwrap();
        assert_eq!(r.info.status, PointStatus::EffortLimit, "limit {limit}");
        assert_eq!(r.info.total_iterations, limit);
        assert!(!r.converged);
        // The displacement-body result (36 iterations) is returned if it was completed
        assert_eq!(r.cl.is_finite(), limit > 0, "limit {limit}: {}", r.cl);
    }

    // The last step is that of the last attempt with an iteration
    let strict = OperatingConditions {
        max_total_iterations: Some(100),
        forbid_fallback: true,
        ..conditions(2.76e6)
    };
    let r = solver.solve_viscous(0.0, &strict).unwrap();
    assert_eq!(r.info.status, PointStatus::EffortLimit);
    assert!(r.cl.is_nan() && r.info.last_step.is_finite());

    // Sweeps keep every angle, whatever happens to it
    let foil = builtin_airfoil("0012", 120).unwrap();
    let cond = OperatingConditions {
        max_total_iterations: Some(40),
        ..conditions(1e6)
    };
    let polar = Polar::sweep_alpha(&foil, &cond, 0.0, 20.0, 4.0).unwrap();
    assert_eq!(polar.rows.len(), 6);
    assert!(polar.rows.iter().all(|r| r.info.total_iterations <= 40));
    assert!(polar.rows.iter().all(|r| r.info.last_step.is_finite()));
    let count = |s: PointStatus| polar.rows.iter().filter(|r| r.info.status == s).count();
    assert!(count(PointStatus::Converged) >= 1 && count(PointStatus::EffortLimit) >= 1);

    let cond = OperatingConditions {
        max_total_iterations: Some(3),
        ..conditions(1e6)
    };
    let multi = tandem().sweep_viscous(&[0.0, 2.0], &cond).unwrap();
    assert_eq!(multi.len(), 2);
    for r in &multi {
        assert_eq!(r.info.status, PointStatus::EffortLimit);
        assert_eq!(r.info.total_iterations, 3);
        assert!(r.cl.is_nan() && !r.converged);
    }
}

#[test]
fn cancelled_sweeps_return_every_angle() {
    let cancel = AtomicBool::new(true);
    let foil = builtin_airfoil("0012", 120).unwrap();
    let cancelled = |p: &Polar, n: usize| {
        assert_eq!(p.rows.len(), n);
        for r in &p.rows {
            assert_eq!(r.info.status, PointStatus::Cancelled);
            assert!(!r.converged && r.info.total_iterations == 0);
        }
    };
    let cond = conditions(1e6);
    let hybrid = OperatingConditions {
        mode: SolverMode::HybridCoupled,
        ..cond
    };
    for c in [cond, hybrid] {
        let p = Polar::sweep_alpha_cancellable(&foil, &c, 0.0, 8.0, 2.0, &cancel).unwrap();
        cancelled(&p, 5);
        let p = Polar::sweep_cl_cancellable(&foil, &c, 0.2, 0.6, 0.2, &cancel).unwrap();
        cancelled(&p, 3);
        // NaN values survive the way through JSON, which has none
        let json = serde_json::to_string(&p).unwrap();
        let back: Polar = serde_json::from_str(&json).unwrap();
        assert!(back.rows[0].cl.is_nan());
        assert_eq!(back.rows[0].info.status, PointStatus::Cancelled);
    }
    let multi = tandem()
        .sweep_viscous_cancellable(&[0.0, 2.0], &cond, &cancel)
        .unwrap();
    assert_eq!(multi.len(), 2);
    assert!(
        multi
            .iter()
            .all(|r| r.info.status == PointStatus::Cancelled)
    );
}

#[test]
fn unreached_target_lift_is_reported() {
    let solver = PanelSolver::new(builtin_airfoil("2412", 120).unwrap()).unwrap();
    let cond = OperatingConditions {
        mode: SolverMode::HybridCoupled,
        ..conditions(1e6)
    };
    let r = solver.solve_viscous_cl(0.5, &cond).unwrap();
    assert_eq!((r.target_cl, r.target_reached), (Some(0.5), Some(true)));
    let r = solver.solve_viscous_cl(4.0, &cond).unwrap();
    assert_eq!((r.target_cl, r.target_reached), (Some(4.0), Some(false)));
    assert_eq!(
        solver.solve_viscous(2.0, &cond).unwrap().target_reached,
        None
    );
    let polar = Polar::sweep_cl(solver_airfoil(), &cond, 0.5, 4.0, 3.5).unwrap();
    let reached: Vec<_> = polar.rows.iter().map(|r| r.target_reached).collect();
    assert_eq!(reached, [Some(true), Some(false)]);
}

fn solver_airfoil() -> &'static Airfoil {
    static FOIL: std::sync::OnceLock<Airfoil> = std::sync::OnceLock::new();
    FOIL.get_or_init(|| builtin_airfoil("2412", 120).unwrap())
}

/// Limit cycle of the displacement-body coupling, modified discretization and modified closure
/// of the Newton cascade: all count as converged in the old flag, the status tells them apart.
#[test]
fn accepted_with_reservations() {
    let foil = Airfoil::from_dat_file("tests/data/airfoils/nlf1-0215f.dat")
        .unwrap()
        .repanel(160)
        .unwrap();
    let solver = PanelSolver::new(foil).unwrap();
    let r = solver.solve_viscous(-4.0, &conditions(8e6)).unwrap();
    assert_eq!(
        r.info.status,
        PointStatus::ModifiedDiscretization,
        "{:?}",
        r.info
    );
    assert_eq!(r.info.stage, Some(CascadeStage::UpwindEnergy));
    assert!(r.converged && r.info.is_fallback());

    // Still without a solution with the upwind weighting
    let solver = PanelSolver::new(builtin_airfoil("0009", 120).unwrap()).unwrap();
    let r = solver.solve_viscous(-8.0, &conditions(6e6)).unwrap();
    assert_eq!(r.info.status, PointStatus::ModifiedClosure, "{:?}", r.info);
    assert_eq!(r.info.stage, Some(CascadeStage::WeakTransitionShear));
    assert!(r.converged && r.info.is_fallback());

    let solver = PanelSolver::new(builtin_airfoil("2412", 160).unwrap()).unwrap();
    let cond = OperatingConditions {
        mode: SolverMode::HybridCoupled,
        mach: 0.2,
        ..conditions(1e6)
    };
    let r = solver.solve_viscous(HYBRID_CYCLE_ALPHA, &cond).unwrap();
    assert_eq!(r.info.status, PointStatus::LimitCycle, "{:?}", r.info);
    assert!(r.converged);
}

/// NACA 2412 at Re 1e6, M 0.2: the displacement-body coupling cycles here.
const HYBRID_CYCLE_ALPHA: f64 = 14.0;

#[test]
fn mach_number_range_and_critical_pressure() {
    let foil = builtin_airfoil("0012", 120).unwrap();
    let solver = PanelSolver::new(foil.clone()).unwrap();
    let at = |mach: f64, mode: SolverMode| OperatingConditions {
        mach,
        mode,
        ..conditions(1e6)
    };
    for mode in [
        SolverMode::NewtonCoupled,
        SolverMode::HybridCoupled,
        SolverMode::Inviscid,
    ] {
        for mach in [0.9, -0.1, f64::NAN] {
            let c = at(mach, mode);
            for refused in [
                solver.solve_viscous(0.0, &c).err(),
                solver.solve_viscous_cl(0.3, &c).err(),
                Polar::sweep_alpha(&foil, &c, 0.0, 2.0, 1.0).err(),
                Polar::sweep_cl(&foil, &c, 0.1, 0.2, 0.1).err(),
            ] {
                assert!(matches!(refused, Some(FoilError::InvalidCondition(_))));
            }
        }
    }
    let multi = tandem();
    let c = at(0.9, SolverMode::NewtonCoupled);
    assert!(multi.solve_viscous(0.0, &c).is_err());
    assert!(multi.sweep_viscous(&[0.0], &c).is_err());
    // The inviscid functions cannot return an error; they report the held Mach number
    assert_eq!(
        solver.solve_alpha(0.0, 0.9).mach_check.status,
        MachStatus::Clamped
    );
    assert_eq!(
        multi.solve_alpha(0.0, 0.9).mach_check.status,
        MachStatus::Clamped
    );

    let low = solver.solve_alpha(0.0, 0.5).mach_check;
    assert_eq!(low.status, MachStatus::Subcritical);
    assert!((0.5..1.0).contains(&low.mach_local_max));
    let high = solver
        .solve_viscous(4.0, &at(0.6, SolverMode::NewtonCoupled))
        .unwrap()
        .mach_check;
    assert!(matches!(
        high.status,
        MachStatus::Supercritical | MachStatus::Clamped
    ));
    assert!(high.mach_local_max > 1.0 && high.cp_min < high.cp_critical.unwrap());
}

/// The flag also acts while a sweep is running, not only before its first iteration.
#[test]
fn sweep_is_cancelled_while_it_runs() {
    let flap = FlapSpec {
        hinge_x: 0.8,
        hinge_y_frac: 0.5,
        deflection_deg: 40.0,
        seal_arc_ext: 0.03,
    };
    let foil = builtin_airfoil("0009", 160).unwrap();
    let foil = foil.with_flap(flap, 160).unwrap();
    let cancel = AtomicBool::new(false);
    let polar = std::thread::scope(|scope| {
        let run = scope.spawn(|| {
            // Every angle takes the whole cascade, some hundred iterations
            Polar::sweep_alpha_cancellable(&foil, &conditions(2.76e6), -10.0, 10.0, 1.0, &cancel)
        });
        std::thread::sleep(std::time::Duration::from_millis(50));
        cancel.store(true, Ordering::Relaxed);
        run.join().unwrap().unwrap()
    });
    assert_eq!(polar.rows.len(), 21);
    let last = polar.rows.last().unwrap();
    assert_eq!(last.info.status, PointStatus::Cancelled);
}

#[test]
fn invalid_reynolds_numbers_are_refused() {
    let solver = PanelSolver::new(builtin_airfoil("0012", 120).unwrap()).unwrap();
    let multi = tandem();
    for reynolds in [f64::NAN, -1e6, 0.0, 100.0] {
        for mode in [SolverMode::NewtonCoupled, SolverMode::HybridCoupled] {
            let c = OperatingConditions {
                mode,
                ..conditions(reynolds)
            };
            assert!(solver.solve_viscous(0.0, &c).is_err(), "{reynolds}");
            assert!(multi.solve_viscous(0.0, &c).is_err(), "{reynolds}");
            assert!(multi.sweep_viscous(&[0.0], &c).is_err(), "{reynolds}");
        }
    }
}

/// The mode of the conditions has no effect on multi-element airfoils; another one there is
/// no fallback.
#[test]
fn multi_element_result_is_no_fallback() {
    let cond = OperatingConditions {
        mode: SolverMode::HybridCoupled,
        ..conditions(1e6)
    };
    let r = tandem().solve_viscous(2.0, &cond).unwrap();
    assert_eq!(r.info.status, PointStatus::Converged);
    assert_eq!(r.info.mode_used, SolverMode::NewtonCoupled);
    assert!(!r.info.is_fallback());
}

/// The hinge moment of a flapped point without a solution is not a number, not zero.
#[test]
fn text_formats_show_missing_hinge_moments() {
    let foil = flapped(5.0).airfoil;
    let cond = OperatingConditions {
        max_total_iterations: Some(0),
        ..conditions(1e6)
    };
    let polar = Polar::sweep_alpha(&foil, &cond, 0.0, 0.0, 1.0).unwrap();
    let csv = polar.to_csv();
    let row: Vec<&str> = csv.lines().nth(1).unwrap().split(',').collect();
    assert_eq!((row[1], row[11]), ("NaN", "NaN"));
}

/// Stored conditions of earlier versions name the published constants `Standard`; they keep
/// their meaning, not the new default.
#[test]
fn earlier_name_of_the_published_closure() {
    let read: TurbulentClosure = serde_json::from_str("\"Standard\"").unwrap();
    assert_eq!(read, TurbulentClosure::Published);
    assert_eq!(TurbulentClosure::default(), TurbulentClosure::Measured);
}
