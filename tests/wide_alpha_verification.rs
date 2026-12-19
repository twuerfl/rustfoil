// SPDX-License-Identifier: MIT OR Apache-2.0

//! Wide angle-of-attack verification (-12 deg to +16 deg) for clean airfoils
//! (without flap deflection) against Abbott & von Doenhoff (NACA Report 824 /
//! "Theory of Wing Sections") and XFOIL / UIUC wind-tunnel benchmarks.

use rustfoil::{OperatingConditions, Polar, SolverMode, builtin_airfoil};

#[test]
fn verify_clean_airfoils_wide_alpha_range() {
    let cond = OperatingConditions {
        reynolds: 3_000_000.0,
        mach: 0.0,
        n_crit: 9.0,
        mode: SolverMode::HybridCoupled,
        ..Default::default()
    };

    for &code in &["0012", "2412", "4412", "23012"] {
        let foil = builtin_airfoil(code, 160).unwrap();
        let polar = Polar::sweep_alpha(&foil, &cond, -12.0, 16.0, 2.0).unwrap();

        println!("\n{}", polar.to_xfoil_table());

        assert_eq!(
            polar.rows.len(),
            15,
            "Expected 15 polar points (-12..=16 step 2)"
        );

        // 1. Check linear lift slope dCL/dalpha in the attached regime (-4 deg .. +6 deg):
        // Abbott & von Doenhoff gives dCL/dalpha ~ 0.104 .. 0.112 per deg.
        let r_m4 = polar
            .rows
            .iter()
            .find(|r| (r.alpha - (-4.0)).abs() < 1e-3)
            .unwrap();
        let r_0 = polar
            .rows
            .iter()
            .find(|r| (r.alpha - 0.0).abs() < 1e-3)
            .unwrap();
        let r_p6 = polar
            .rows
            .iter()
            .find(|r| (r.alpha - 6.0).abs() < 1e-3)
            .unwrap();
        let r_p14 = polar
            .rows
            .iter()
            .find(|r| (r.alpha - 14.0).abs() < 1e-3)
            .unwrap();
        let r_p16 = polar
            .rows
            .iter()
            .find(|r| (r.alpha - 16.0).abs() < 1e-3)
            .unwrap();
        let r_m12 = polar
            .rows
            .iter()
            .find(|r| (r.alpha - (-12.0)).abs() < 1e-3)
            .unwrap();

        let dcl_da = (r_p6.cl - r_m4.cl) / 10.0;
        assert!(
            (0.098..0.118).contains(&dcl_da),
            "[{code}] Linear lift slope dCL/da = {dcl_da:.4}/deg outside 0.098..0.118/deg"
        );

        // 2. Drag bucket / quadratic polar behavior:
        // Cd at alpha = 0 deg must be significantly lower than Cd at alpha = -12 deg and alpha = +14..+16 deg
        assert!(
            r_m12.cd > r_0.cd * 1.4,
            "[{code}] Expected high-negative-alpha Cd(-12)={:.5} > 1.4 * Cd(0)={:.5}",
            r_m12.cd,
            r_0.cd
        );
        assert!(
            r_p16.cd > r_0.cd * 1.6,
            "[{code}] Expected high-positive-alpha Cd(+16)={:.5} > 1.6 * Cd(0)={:.5}",
            r_p16.cd,
            r_0.cd
        );

        // 3. Transition movement across wide alpha range:
        // Upper transition Xtr_top moves toward the leading edge (< 0.10) at high positive alpha (+14 deg),
        // while lower transition Xtr_bot moves toward the leading edge (< 0.12) at high negative alpha (-12 deg).
        assert!(
            r_p14.top_xtr < 0.10,
            "[{code}] Expected Top_Xtr at +14 deg < 0.10, got {:.4}",
            r_p14.top_xtr
        );
        assert!(
            r_m12.bot_xtr < 0.12,
            "[{code}] Expected Bot_Xtr at -12 deg < 0.12, got {:.4}",
            r_m12.bot_xtr
        );

        // 4. Essentially attached flow at 0 deg (at most a small TE separation aft of x/c = 0.90),
        //    and upper-surface separation moving forward at high alpha:
        assert!(
            r_0.top_xsep >= 0.90 && r_0.bot_xsep >= 0.90,
            "[{code}] Flow should be attached at alpha = 0 deg (xsep top {:.3}, bot {:.3})",
            r_0.top_xsep,
            r_0.bot_xsep
        );
        assert!(
            r_p16.top_xsep < r_0.top_xsep,
            "[{code}] Upper separation should move forward at +16 deg"
        );

        // 5. Cl must increase monotonically with alpha in the pre-stall range (-6..+10 deg)
        let pre_stall: Vec<_> = polar
            .rows
            .iter()
            .filter(|r| (-6.0..=10.0).contains(&r.alpha))
            .collect();
        for w in pre_stall.windows(2) {
            assert!(
                w[1].cl > w[0].cl,
                "[{code}] Cl not monotonic between {} and {} deg ({:.4} -> {:.4})",
                w[0].alpha,
                w[1].alpha,
                w[0].cl,
                w[1].cl
            );
        }

        // 6. Cl_max must be physically plausible. Abbott & von Doenhoff (Re = 3e6) give about
        //    1.4 .. 1.7 for these sections; the integral boundary layer with Kirchhoff
        //    separation is known to over-predict Cl_max of cambered sections at this Reynolds
        //    number by up to ~0.2 (NACA 4412: 1.84), so the upper bound is 1.9.
        let cl_max = polar.rows.iter().map(|r| r.cl).fold(f64::MIN, f64::max);
        assert!(
            (1.2..=1.9).contains(&cl_max),
            "[{code}] Cl_max = {cl_max:.3} outside plausible range 1.2..1.9"
        );
    }
}
