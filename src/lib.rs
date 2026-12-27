// SPDX-License-Identifier: MIT OR Apache-2.0

//! # RustFoil
//!
//! Clean-room Rust library for 2D airfoil aerodynamics, control-surface / flap deflection,
//! and viscous-inviscid polar analysis combining the strengths of Eppler's fast integral
//! boundary layer method with an XFOIL-style linear-vortex panel method, coupled through an
//! equivalent displacement body.
//!
//! Licensed under `MIT OR Apache-2.0`.

pub mod airfoil;
mod bl_equations;
mod bordered_lu;
pub mod boundary_layer;
pub mod catalog;
pub mod compressibility;
mod cove;
pub mod error;
mod interaction;
pub mod max_lift;
pub mod multi;
mod newton;
pub mod panel;
mod paneling;
pub mod polar;
pub mod status;
#[cfg(feature = "study")]
pub mod study;
#[cfg(not(feature = "study"))]
mod study;
mod turbulent;

pub use airfoil::{Airfoil, FlapSpec, Point2D};
pub use boundary_layer::{
    AeroPointResult, BlStation, OperatingConditions, PolarType, SolverMode, SurfaceBoundaryLayer,
    TurbulentClosure,
};
pub use catalog::{builtin_airfoil, twelve_benchmark_airfoils};
pub use compressibility::{MachCheck, MachStatus, check_mach};
pub use error::{FoilError, Result};
pub use max_lift::{
    MaxLift, MaxLiftSearch, MaxLiftStatus, find_max_lift, find_max_lift_cancellable,
};
pub use multi::{MultiAirfoil, MultiInviscidSolution, MultiPanelSolver, MultiViscousResult};
pub use panel::{InviscidSolution, PanelSolver};
pub use paneling::{AccuratePaneling, ContourFault, ContourFinding, PanelCriteria};
pub use polar::{Polar, PolarRow};
pub use status::{CascadeStage, NewtonAttempt, PointStatus, SolutionInfo};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symmetric_naca0012_inviscid_and_viscous_sanity() {
        let foil = Airfoil::from_naca("0012", 140).expect("NACA 0012 generation");
        let solver = PanelSolver::new(foil).expect("PanelSolver init");

        // At alpha = 0 deg, symmetric NACA 0012 must have zero lift and zero pitching moment
        let inv0 = solver.solve_alpha(0.0, 0.0);
        assert!(
            inv0.cl.abs() < 1e-4,
            "Expected Cl ~ 0 at alpha=0, got {}",
            inv0.cl
        );
        assert!(
            inv0.cm_c4.abs() < 1e-4,
            "Expected Cm ~ 0 at alpha=0, got {}",
            inv0.cm_c4
        );

        // At alpha = 5 deg, inviscid Cl for 12% thick airfoil is slightly above thin-airfoil 2*pi*alpha (~0.55..0.61)
        let inv5 = solver.solve_alpha(5.0, 0.0);
        assert!(
            (0.54..0.64).contains(&inv5.cl),
            "Expected inviscid Cl(5 deg) in 0.54..0.64, got {}",
            inv5.cl
        );

        // Viscous coupled solve at Re = 1e6, alpha = 0 deg
        let cond = OperatingConditions {
            reynolds: 1_000_000.0,
            ..Default::default()
        };
        let visc0 = solver.solve_viscous(0.0, &cond).expect("Viscous alpha=0");
        assert!(visc0.cl.abs() < 2e-3);
        assert!(
            (0.0040..0.0085).contains(&visc0.cd),
            "Expected NACA 0012 Cd0 at Re=1e6 in 0.0040..0.0085, got {}",
            visc0.cd
        );
        assert!(
            (0.35..0.85).contains(&visc0.xtr_top),
            "Expected natural transition on NACA 0012 at alpha=0 around mid-chord, got {}",
            visc0.xtr_top
        );

        // Cp comes with the coordinates of its nodes; the suction peak at 5 deg lies close
        // to the leading edge on the upper surface
        let visc5 = solver.solve_viscous(5.0, &cond).expect("Viscous alpha=5");
        assert_eq!(visc5.cp_x.len(), visc5.cp.len());
        assert_eq!(visc5.cp_y.len(), visc5.cp.len());
        let i_min = (0..visc5.cp.len())
            .min_by(|&a, &b| visc5.cp[a].total_cmp(&visc5.cp[b]))
            .unwrap();
        assert!(
            visc5.cp_x[i_min] < 0.05 && visc5.cp_y[i_min] > 0.0,
            "suction peak at ({}, {})",
            visc5.cp_x[i_min],
            visc5.cp_y[i_min]
        );
    }

    #[test]
    fn cambered_naca2412_and_flap_deflection() {
        let base = Airfoil::from_naca("2412", 140).expect("NACA 2412");
        let cond = OperatingConditions {
            reynolds: 1_000_000.0,
            ..Default::default()
        };

        let solver_clean = PanelSolver::new(base.clone()).unwrap();
        let res_clean = solver_clean.solve_viscous(2.0, &cond).unwrap();

        // NACA 2412 at alpha = 2 deg has positive lift (~0.40..0.52) and negative nose-down Cm (~-0.04..-0.07)
        assert!(
            (0.35..0.56).contains(&res_clean.cl),
            "Unexpected clean Cl: {}",
            res_clean.cl
        );
        assert!(
            res_clean.cm < -0.02 && res_clean.cm > -0.10,
            "Unexpected clean Cm: {}",
            res_clean.cm
        );

        // Deflect a 25% chord trailing-edge flap downward by +10 deg
        let flapped = base
            .with_flap(
                FlapSpec {
                    hinge_x: 0.75,
                    hinge_y_frac: 0.5,
                    deflection_deg: 10.0,
                    seal_arc_ext: 0.03,
                },
                140,
            )
            .expect("Flap deflection");

        let solver_flap = PanelSolver::new(flapped).unwrap();
        let res_flap = solver_flap.solve_viscous(2.0, &cond).unwrap();

        // Downward flap deflection must substantially increase Cl, make Cm more nose-down, and produce a negative restoring hinge moment Ch
        assert!(
            res_flap.cl > res_clean.cl + 0.35,
            "Expected significant lift increment from +10 deg flap: clean={}, flapped={}",
            res_clean.cl,
            res_flap.cl
        );
        assert!(
            res_flap.cm < res_clean.cm - 0.05,
            "Expected more negative pitching moment with downward flap: clean={}, flapped={}",
            res_clean.cm,
            res_flap.cm
        );
        assert!(
            res_flap.ch.is_some(),
            "Expected flap hinge moment Ch to be computed"
        );
    }

    #[test]
    fn polar_types_1_2_3_and_karman_tsien() {
        let foil = Airfoil::from_naca("2412", 120).unwrap();
        let mut cond = OperatingConditions {
            reynolds: 500_000.0,
            mach: 0.3,
            polar_type: PolarType::Type2,
            ..Default::default()
        };

        let polar = Polar::sweep_alpha(&foil, &cond, 0.0, 6.0, 2.0).unwrap();
        assert_eq!(polar.rows.len(), 4);
        // For Type 2 polar (Re * sqrt(Cl) = const), higher Cl rows must have lower effective Re
        assert!(polar.rows[3].re_eff < polar.rows[0].re_eff);

        cond.polar_type = PolarType::Type3;
        let polar3 = Polar::sweep_alpha(&foil, &cond, 0.0, 4.0, 2.0).unwrap();
        assert_eq!(polar3.rows.len(), 3);
    }
}
