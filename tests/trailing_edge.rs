// SPDX-License-Identifier: MIT OR Apache-2.0

//! Sharp trailing edges are opened internally to a small gap; the result must match an
//! airfoil whose trailing edge is already opened smoothly by about that amount (no artefacts
//! from the opening such as a pressure spike at the trailing edge).

use rustfoil::airfoil::{Airfoil, Point2D};
use rustfoil::{OperatingConditions, PanelSolver};

/// Open the trailing edge of a closed airfoil smoothly to `gap` (blend over the aft 20 %).
fn open_smooth(af: &Airfoil, gap: f64) -> Airfoil {
    let le = af.le_index;
    let pts = af
        .points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let t = ((p.x - 0.8) / 0.2).clamp(0.0, 1.0);
            let f = t * t * (3.0 - 2.0 * t);
            let side = if i < le {
                1.0
            } else if i > le {
                -1.0
            } else {
                0.0
            };
            Point2D::new(p.x, p.y + 0.5 * gap * f * side)
        })
        .collect();
    Airfoil::from_points_unchecked("open", pts).unwrap()
}

#[test]
fn sharp_trailing_edge_matches_slightly_open_one() {
    let cond = OperatingConditions {
        reynolds: 1e6,
        ..Default::default()
    };
    for digits in ["0012", "4412"] {
        let closed = Airfoil::naca4(digits, 160, true).unwrap();
        let open = open_smooth(&closed, 1e-3);
        let (s_closed, s_open) = (
            PanelSolver::new(closed).unwrap(),
            PanelSolver::new(open).unwrap(),
        );
        for alpha in [0.0, 4.0, 10.0] {
            let rc = s_closed.solve_viscous(alpha, &cond).unwrap();
            let ro = s_open.solve_viscous(alpha, &cond).unwrap();
            assert!(
                (rc.cl - ro.cl).abs() < 0.01,
                "NACA {digits} alpha {alpha}: Cl sharp {:.4} vs open {:.4} (transition sharp \
                 {:.4}/{:.4}, open {:.4}/{:.4})",
                rc.cl,
                ro.cl,
                rc.xtr_top,
                rc.xtr_bot,
                ro.xtr_top,
                ro.xtr_bot
            );
            assert!(
                (rc.cd / ro.cd - 1.0).abs() < 0.06,
                "NACA {digits} alpha {alpha}: Cd sharp {:.5} vs open {:.5}",
                rc.cd,
                ro.cd
            );
            assert!(
                (rc.cm - ro.cm).abs() < 0.005,
                "NACA {digits} alpha {alpha}: Cm sharp {:.4} vs open {:.4}",
                rc.cm,
                ro.cm
            );
        }
        // Symmetric section: no lift at zero incidence
        if digits == "0012" {
            assert!(s_closed.solve_viscous(0.0, &cond).unwrap().cl.abs() < 1e-3);
        }
    }
}
