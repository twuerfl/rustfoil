// SPDX-License-Identifier: MIT OR Apache-2.0

//! Correlation & validation test suite across 12 well-known reference airfoils
//! (Abbott & von Doenhoff wind-tunnel data, Selig UIUC low-Re data, XFOIL/Eppler benchmarks).

use rustfoil::{
    FlapSpec, OperatingConditions, PanelSolver, Polar, SolverMode, builtin_airfoil,
    twelve_benchmark_airfoils,
};

struct ReferenceCorrelation {
    code: &'static str,
    re: f64,
    /// Expected zero-lift angle of attack range [deg] (Abbott & von Doenhoff / XFOIL)
    alpha_0l_range: (f64, f64),
    /// Expected viscous Cl at alpha = 0 deg
    cl0_range: (f64, f64),
    /// Expected minimum profile drag Cd0 at alpha = 0 deg
    cd0_range: (f64, f64),
    /// Expected quarter-chord pitching moment Cm_c/4 at alpha = 0 deg
    cm0_range: (f64, f64),
    /// Expected viscous Cl at alpha = 4 deg
    cl4_range: (f64, f64),
}

const TWELVE_BENCHMARKS: [ReferenceCorrelation; 12] = [
    // 1. NACA 0009 (thin symmetric tailplane section)
    ReferenceCorrelation {
        code: "0009",
        re: 1_000_000.0,
        alpha_0l_range: (-0.05, 0.05),
        cl0_range: (-0.005, 0.005),
        cd0_range: (0.0042, 0.0072),
        cm0_range: (-0.002, 0.002),
        cl4_range: (0.41, 0.49),
    },
    // 2. NACA 0012 (standard aerodynamic benchmark)
    ReferenceCorrelation {
        code: "0012",
        re: 1_000_000.0,
        alpha_0l_range: (-0.05, 0.05),
        cl0_range: (-0.005, 0.005),
        cd0_range: (0.0048, 0.0082),
        cm0_range: (-0.002, 0.002),
        cl4_range: (0.41, 0.50),
    },
    // 3. NACA 0015 (thick symmetric strut/wind-turbine section)
    ReferenceCorrelation {
        code: "0015",
        re: 1_000_000.0,
        alpha_0l_range: (-0.05, 0.05),
        cl0_range: (-0.005, 0.005),
        cd0_range: (0.0052, 0.0092),
        cm0_range: (-0.002, 0.002),
        cl4_range: (0.41, 0.51),
    },
    // 4. NACA 2412 (classic general aviation wing section, 2% camber at 0.4c)
    ReferenceCorrelation {
        code: "2412",
        re: 1_000_000.0,
        alpha_0l_range: (-2.45, -1.80),
        cl0_range: (0.19, 0.29),
        cd0_range: (0.0050, 0.0088),
        cm0_range: (-0.068, -0.038),
        cl4_range: (0.62, 0.76),
    },
    // 5. NACA 4412 (4% camber at 0.4c, 12% thickness)
    ReferenceCorrelation {
        code: "4412",
        re: 1_000_000.0,
        alpha_0l_range: (-4.60, -3.60),
        cl0_range: (0.38, 0.54),
        cd0_range: (0.0055, 0.0098),
        cm0_range: (-0.130, -0.075),
        cl4_range: (0.80, 1.03),
    },
    // 6. NACA 4415 (4% camber, 15% thickness)
    ReferenceCorrelation {
        code: "4415",
        re: 1_000_000.0,
        alpha_0l_range: (-4.65, -3.60),
        cl0_range: (0.38, 0.55),
        cd0_range: (0.0058, 0.0105),
        cm0_range: (-0.130, -0.075),
        cl4_range: (0.80, 1.05),
    },
    // 7. NACA 23012 (forward-cambered 5-digit section with low pitching moment)
    ReferenceCorrelation {
        code: "23012",
        re: 1_000_000.0,
        alpha_0l_range: (-1.65, -0.95),
        cl0_range: (0.10, 0.19),
        cd0_range: (0.0048, 0.0086),
        cm0_range: (-0.028, -0.005),
        cl4_range: (0.53, 0.67),
    },
    // 8. Eppler E387 (classic low-Re sailplane airfoil, Re = 300,000)
    ReferenceCorrelation {
        code: "E387",
        re: 300_000.0,
        alpha_0l_range: (-4.30, -3.10),
        cl0_range: (0.32, 0.50),
        cd0_range: (0.0065, 0.0135),
        cm0_range: (-0.115, -0.055),
        cl4_range: (0.74, 0.96),
    },
    // 9. Selig/Donovan SD7037 (thermal sailplane airfoil, Re = 300,000)
    ReferenceCorrelation {
        code: "SD7037",
        re: 300_000.0,
        alpha_0l_range: (-3.60, -2.50),
        cl0_range: (0.26, 0.44),
        cd0_range: (0.0065, 0.0135),
        cm0_range: (-0.095, -0.045),
        cl4_range: (0.68, 0.90),
    },
    // 10. Clark Y (classic 11.7% flat-bottom propeller/wing section, Re = 1,000,000)
    ReferenceCorrelation {
        code: "CLARKY",
        re: 1_000_000.0,
        alpha_0l_range: (-4.20, -3.10),
        cl0_range: (0.33, 0.49),
        cd0_range: (0.0052, 0.0095),
        cm0_range: (-0.110, -0.060),
        cl4_range: (0.75, 0.96),
    },
    // 11. Wortmann FX 63-137 (high-lift sailplane / MAV airfoil, Re = 500,000)
    ReferenceCorrelation {
        code: "FX63-137",
        re: 500_000.0,
        alpha_0l_range: (-7.20, -5.20),
        cl0_range: (0.55, 0.84),
        cd0_range: (0.0065, 0.0145),
        cm0_range: (-0.190, -0.100),
        cl4_range: (0.98, 1.32),
    },
    // 12. RAE 2822 (supercritical transonic benchmark airfoil, Re = 6,500,000, M = 0.2)
    ReferenceCorrelation {
        code: "RAE2822",
        re: 6_500_000.0,
        alpha_0l_range: (-2.40, -1.20),
        cl0_range: (0.12, 0.26),
        cd0_range: (0.0038, 0.0075),
        cm0_range: (-0.075, -0.025),
        cl4_range: (0.55, 0.74),
    },
];

#[test]
fn correlate_twelve_reference_airfoils() {
    let all_twelve = twelve_benchmark_airfoils(140).expect("12 benchmark airfoils");
    assert_eq!(all_twelve.len(), 12);

    for ref_case in &TWELVE_BENCHMARKS {
        let foil = builtin_airfoil(ref_case.code, 140)
            .unwrap_or_else(|e| panic!("Failed to build {}: {e}", ref_case.code));
        let solver = PanelSolver::new(foil.clone()).unwrap();

        let cond = OperatingConditions {
            reynolds: ref_case.re,
            mach: if ref_case.code == "RAE2822" {
                0.20
            } else {
                0.0
            },
            n_crit: 9.0,
            mode: SolverMode::HybridCoupled,
            ..Default::default()
        };

        let a_0l = solver.alpha_for_target_cl(0.0, cond.mach);
        assert!(
            a_0l >= ref_case.alpha_0l_range.0 && a_0l <= ref_case.alpha_0l_range.1,
            "[{}] Zero-lift alpha {:.2} deg outside reference range {:?}",
            foil.name,
            a_0l,
            ref_case.alpha_0l_range
        );

        let res0 = solver.solve_viscous(0.0, &cond).unwrap();
        assert!(
            res0.cl >= ref_case.cl0_range.0 && res0.cl <= ref_case.cl0_range.1,
            "[{}] Cl(0 deg) = {:.4} outside reference range {:?}",
            foil.name,
            res0.cl,
            ref_case.cl0_range
        );
        assert!(
            res0.cd >= ref_case.cd0_range.0 && res0.cd <= ref_case.cd0_range.1,
            "[{}] Cd(0 deg) = {:.5} outside reference range {:?}",
            foil.name,
            res0.cd,
            ref_case.cd0_range
        );
        assert!(
            res0.cm >= ref_case.cm0_range.0 && res0.cm <= ref_case.cm0_range.1,
            "[{}] Cm(0 deg) = {:.4} outside reference range {:?}",
            foil.name,
            res0.cm,
            ref_case.cm0_range
        );

        let res4 = solver.solve_viscous(4.0, &cond).unwrap();
        assert!(
            res4.cl >= ref_case.cl4_range.0 && res4.cl <= ref_case.cl4_range.1,
            "[{}] Cl(4 deg) = {:.4} outside reference range {:?}",
            foil.name,
            res4.cl,
            ref_case.cl4_range
        );

        // Verify physical transition movement: at alpha = 4 deg vs alpha = 0 deg,
        // upper surface suction peak moves forward, so Top_Xtr(4 deg) <= Top_Xtr(0 deg)
        assert!(
            res4.xtr_top <= res0.xtr_top + 0.02,
            "[{}] Expected upper transition to move forward with alpha: Xtr(0)={:.3}, Xtr(4)={:.3}",
            foil.name,
            res0.xtr_top,
            res4.xtr_top
        );
    }
}

#[test]
fn correlate_reynolds_and_flap_effects() {
    let foil = builtin_airfoil("SD7037", 140).unwrap();
    let solver = PanelSolver::new(foil.clone()).unwrap();

    // Drag must decrease as Reynolds number increases from 150k to 1.5M
    let cond_low = OperatingConditions {
        reynolds: 150_000.0,
        ..Default::default()
    };
    let cond_high = OperatingConditions {
        reynolds: 1_500_000.0,
        ..Default::default()
    };

    let r_low = solver.solve_viscous(2.0, &cond_low).unwrap();
    let r_high = solver.solve_viscous(2.0, &cond_high).unwrap();
    assert!(
        r_low.cd > r_high.cd * 1.25,
        "Expected significantly higher Cd at Re=150k ({:.5}) than Re=1.5M ({:.5})",
        r_low.cd,
        r_high.cd
    );

    // Control surface (elevator/aileron/flap) sweep on NACA 0012 at alpha = 0 deg:
    // Deflecting -10, -5, 0, +5, +10 deg must produce monotonic Cl, Cm, and Ch
    let sym = builtin_airfoil("0012", 140).unwrap();
    let mut prev_cl = f64::NEG_INFINITY;
    let mut prev_cm = f64::INFINITY;
    let mut prev_ch = f64::INFINITY;

    for &delta in &[-10.0, -5.0, 0.0, 5.0, 10.0] {
        let flapped = sym
            .with_flap(
                FlapSpec {
                    hinge_x: 0.75,
                    hinge_y_frac: 0.5,
                    deflection_deg: delta,
                    seal_arc_ext: 0.03,
                },
                140,
            )
            .unwrap();
        let s = PanelSolver::new(flapped).unwrap();
        let res = s.solve_viscous(0.0, &cond_high).unwrap();
        let ch = res.ch.expect("Hinge moment present");

        assert!(
            res.cl > prev_cl + 0.15,
            "Cl not monotonic with flap delta={delta}"
        );
        assert!(
            res.cm < prev_cm - 0.02,
            "Cm not monotonic with flap delta={delta}"
        );
        assert!(ch < prev_ch, "Ch not monotonic with flap delta={delta}");

        prev_cl = res.cl;
        prev_cm = res.cm;
        prev_ch = ch;
    }

    // Verify polar export formats
    let polar = Polar::sweep_alpha(&foil, &cond_high, -2.0, 4.0, 2.0).unwrap();
    let xfoil_txt = polar.to_xfoil_table();
    let csv_txt = polar.to_csv();
    assert!(xfoil_txt.contains("Selig SD7037"));
    assert_eq!(csv_txt.lines().count(), 5); // header + 4 rows
}
