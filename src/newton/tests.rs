// SPDX-License-Identifier: MIT OR Apache-2.0

use super::*;
use crate::boundary_layer::{OperatingConditions, SolverMode};
use crate::catalog::builtin_airfoil;

fn hybrid_conditions() -> OperatingConditions {
    OperatingConditions {
        mode: SolverMode::HybridCoupled,
        ..Default::default()
    }
}

/// Edge velocity from the mass defect of an XFOIL boundary-layer dump through the
/// interaction matrices, compared with XFOIL's edge velocity. Diagnostic, run with
/// `RUSTFOIL_GEOM=foil.dat RUSTFOIL_DUMP=file RUSTFOIL_ALPHA=6 cargo test --release --
/// --ignored interaction_on_xfoil`.
#[test]
#[ignore]
fn interaction_on_xfoil_dump() {
    let geom = std::env::var("RUSTFOIL_GEOM").expect("RUSTFOIL_GEOM");
    let dump = std::env::var("RUSTFOIL_DUMP").expect("RUSTFOIL_DUMP");
    let alpha: f64 = std::env::var("RUSTFOIL_ALPHA").map_or(0.0, |v| v.parse().unwrap());
    let af = crate::airfoil::Airfoil::from_dat_file(geom)
        .unwrap()
        .repanel_for_coupling(160)
        .unwrap();
    let s = PanelSolver::new(af).unwrap();
    let hyb = s.solve_viscous(alpha, &hybrid_conditions()).unwrap();
    let mut sys = System::start(
        &CachedSolver::new(&s),
        alpha,
        Params::new(1e6, 9.0),
        [1.0, 1.0],
        Start::Hybrid([&hyb.upper_bl, &hyb.lower_bl]),
    );
    let rows: Vec<Vec<f64>> = std::fs::read_to_string(dump)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            l.split_whitespace()
                .filter_map(|t| t.parse().ok())
                .collect()
        })
        .filter(|v: &Vec<f64>| v.len() >= 8)
        .collect();
    // Airfoil rows (upper TE -> lower TE), then the wake (arc length restarts at the
    // trailing edge)
    let n_foil = (1..rows.len())
        .find(|&i| rows[i][0] <= rows[i - 1][0] + 1e-9)
        .unwrap_or(rows.len());
    let (foil, wake) = rows.split_at(n_foil);
    let interp = |pts: &[(f64, f64)], t: f64| -> f64 {
        let k = pts.partition_point(|p| p.0 < t).clamp(1, pts.len() - 1);
        let (a, b) = (pts[k - 1], pts[k]);
        a.1 + (b.1 - a.1) * ((t - a.0) / (b.0 - a.0).max(1e-14)).clamp(0.0, 1.0)
    };
    // Contour: arc length normalized with the total length
    let s_max = foil.last().unwrap()[0];
    let m_foil: Vec<(f64, f64)> = foil
        .iter()
        .map(|r| (r[0] / s_max, r[3].abs() * r[4]))
        .collect();
    let ue_foil: Vec<(f64, f64)> = foil.iter().map(|r| (r[0] / s_max, r[3].abs())).collect();
    let arc = &s.airfoil.s;
    let arc_max = *arc.last().unwrap();
    for i in 0..sys.n {
        sys.x[3 * i + 2] = sys.sgn(i) * interp(&m_foil, arc[i] / arc_max);
    }
    // Wake: distance from the trailing edge
    let te = (foil[0][1], foil[0][2]);
    let m_wake: Vec<(f64, f64)> = wake
        .iter()
        .map(|r| ((r[1] - te.0).hypot(r[2] - te.1), r[3].abs() * r[4]))
        .collect();
    for k in 1..sys.nw {
        let b = sys.base(NodeRef::Wake(k));
        sys.x[b + 2] = interp(&m_wake, sys.inter.wake.s[k]);
    }
    if std::env::var("RUSTFOIL_ZERO_M").is_ok() {
        let nm = sys.n_m();
        for c in 0..nm {
            let j = sys.m_col(c);
            sys.x[j] = 0.0;
        }
    }
    for k in [0, 1, 2, sys.nw / 2, sys.nw - 1] {
        println!(
            "wake {k}: s {:.4} m {:.3e}",
            sys.inter.wake.s[k],
            sys.node(NodeRef::Wake(k)).m
        );
    }
    for i in [0, 1, sys.n / 4, sys.n / 2, sys.n - 2, sys.n - 1] {
        println!("node {i}: m {:.3e}", sys.node(NodeRef::Contour(i)).m);
    }
    sys.update_velocity();
    if std::env::var("RUSTFOIL_FROM_DUMP").is_ok() {
        // Newton from the XFOIL state (theta and mass defect; amplification, shear
        // stress and regimes of the displacement-body start)
        let th_foil: Vec<(f64, f64)> = foil.iter().map(|r| (r[0] / s_max, r[5])).collect();
        let th_wake: Vec<(f64, f64)> = wake
            .iter()
            .map(|r| ((r[1] - te.0).hypot(r[2] - te.1), r[5]))
            .collect();
        for i in 0..sys.n {
            sys.x[3 * i + 1] = interp(&th_foil, arc[i] / arc_max);
        }
        sys.x[3 * sys.n + 1] = interp(&th_wake, 0.0);
        for k in 1..sys.nw {
            let b = sys.base(NodeRef::Wake(k));
            sys.x[b + 1] = interp(&th_wake, sys.inter.wake.s[k]);
        }
        let state = NewtonState {
            alpha,
            x: sys.x.clone(),
            regime: sys.regime.clone(),
            stag_index: sys.stag_index,
        };
        let sol = solve(
            &CachedSolver::new(&s),
            alpha,
            Params::new(1e6, 9.0),
            [1.0, 1.0],
            Start::Previous(&state),
            false,
            &Effort::new(&hybrid_conditions(), None),
        );
        println!(
            "converged {} in {} it, s_tr {:?}",
            sol.converged, sol.iterations, sol.s_tr
        );
        let up: Vec<(f64, f64)> = foil.iter().map(|r| (r[0] / s_max, r[7])).collect();
        println!("    x/c   H xfoil  H newton");
        for i in (0..=sol.stag_index).rev() {
            let p = s.airfoil.points[i];
            if p.x < 0.05 {
                println!(
                    "{:8.4}  {:7.3}  {:7.3}",
                    p.x,
                    interp(&up, arc[i] / arc_max),
                    sol.nodes[i].h()
                );
            }
        }
        return;
    }
    println!("    x/c   side  ue xfoil  ue here  ue inviscid");
    for i in 0..sys.n {
        let p = s.airfoil.points[i];
        if p.x < 0.03 || i % 6 == 0 {
            println!(
                "{:8.4}  {}  {:8.4}  {:8.4}  {:8.4}",
                p.x,
                if i <= sys.stag_index { "up" } else { "lo" },
                interp(&ue_foil, arc[i] / arc_max),
                sys.gamma[i].abs(),
                sys.inter.gamma_inv[i].abs()
            );
        }
    }
}

/// The assembled Jacobian (local derivatives, interaction matrices, stagnation-point
/// movement, transition fraction) matches finite differences of the global residual.
#[test]
fn global_jacobian_matches_finite_differences() {
    let af = builtin_airfoil("2412", 100)
        .unwrap()
        .repanel_for_coupling(100)
        .unwrap();
    let s = PanelSolver::new(af).unwrap();
    let alpha = 3.0;
    let hyb = s.solve_viscous(alpha, &hybrid_conditions()).unwrap();
    let p = Params::new(1e6, 9.0);
    let mut sys = System::start(
        &CachedSolver::new(&s),
        alpha,
        p,
        [1.0, 1.0],
        Start::Hybrid([&hyb.upper_bl, &hyb.lower_bl]),
    );
    sys.update_velocity();
    sys.update_stagnation_s();
    let (r0, jac) = sys.assemble();
    let dim = r0.len();
    let mut worst: (f64, usize, usize) = (0.0, 0, 0);
    for j in 0..dim {
        let x0 = sys.x[j];
        let h = 1e-6 * x0.abs() + 1e-10;
        sys.x[j] = x0 + h;
        sys.update_velocity();
        sys.update_stagnation_s();
        let (r1, _) = sys.assemble();
        sys.x[j] = x0;
        sys.update_velocity();
        sys.update_stagnation_s();
        for i in 0..dim {
            let fd = (r1[i] - r0[i]) / h;
            let err = (fd - jac[(i, j)]).abs() / (1.0 + fd.abs().max(jac[(i, j)].abs()));
            if err > worst.0 {
                worst = (err, i, j);
            }
        }
    }
    let (e, i, j) = worst;
    assert!(e < 1e-3, "relative error {e:.3e} at row {i}, column {j}");
}

#[test]
fn naca0012_converges_near_xfoil() {
    let af = builtin_airfoil("0012", 160)
        .unwrap()
        .repanel_for_coupling(160)
        .unwrap();
    let s = PanelSolver::new(af).unwrap();
    for (alpha, cl_ref, cd_ref) in [(0.0, 0.0, 0.00540), (4.0, 0.428, 0.00728)] {
        let cond = hybrid_conditions();
        let hyb = s.solve_viscous(alpha, &cond).unwrap();
        let sol = solve(
            &CachedSolver::new(&s),
            alpha,
            Params::new(1e6, 9.0),
            [1.0, 1.0],
            Start::Hybrid([&hyb.upper_bl, &hyb.lower_bl]),
            false,
            &Effort::new(&hybrid_conditions(), None),
        );
        let res = s.build_solution(alpha, 0.0, sol.gamma.clone());
        let w = sol.wake.last().unwrap();
        let cd = 2.0 * w.theta * w.ue.powf(0.5 * (w.h() + 5.0));
        println!(
            "alpha {alpha}: conv {} it {} cl {:.4} cd {cd:.5} s_tr {:?}",
            sol.converged, sol.iterations, res.cl, sol.s_tr
        );
        assert!(sol.converged);
        assert!((res.cl - cl_ref).abs() < 0.03, "Cl {}", res.cl);
        assert!((cd / cd_ref - 1.0).abs() < 0.12, "Cd {cd}");
    }
}
