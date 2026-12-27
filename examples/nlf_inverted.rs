// SPDX-License-Identifier: MIT OR Apache-2.0

//! NLF(1)-0215F from +8 to -14 deg, upright and inverted (contour mirrored, incidence and
//! lift with opposite sign): producing mode, stage and separation point per angle, and where
//! a search for the minimum lift ends. `cargo run --release --example nlf_inverted [Re ...]`
//! (default 4.5e6 8e6).

use rayon::prelude::*;
use rustfoil::{
    Airfoil, MaxLiftSearch, OperatingConditions, PanelSolver, Point2D, Polar, find_max_lift,
};

const PANELS: [usize; 3] = [160, 240, 320];

/// Contour mirrored at the x axis, again from the upper to the lower trailing edge.
fn mirrored(foil: &Airfoil) -> Airfoil {
    let pts = foil
        .points
        .iter()
        .rev()
        .map(|p| Point2D::new(p.x, -p.y))
        .collect();
    Airfoil::from_points(format!("{} inverted", foil.name), pts).unwrap()
}

fn main() {
    let mut res: Vec<f64> = std::env::args()
        .skip(1)
        .map(|a| a.parse().unwrap())
        .collect();
    if res.is_empty() {
        res = vec![4.5e6, 8e6];
    }
    let raw = Airfoil::from_dat_file("tests/data/airfoils/nlf1-0215f.dat").unwrap();
    let jobs: Vec<(f64, usize)> = res
        .iter()
        .flat_map(|&re| PANELS.iter().map(move |&n| (re, n)))
        .collect();
    let out: Vec<String> = jobs
        .par_iter()
        .map(|&(re, n)| {
            let cond = OperatingConditions {
                turbulent_closure: rustfoil::TurbulentClosure::Published,
                reynolds: re,
                ..Default::default()
            };
            let upright = raw.repanel(n).unwrap();
            let inverted = mirrored(&upright);
            let up = Polar::sweep_alpha(&upright, &cond, 8.0, -14.0, 1.0).unwrap();
            let inv = Polar::sweep_alpha(&inverted, &cond, -8.0, 14.0, 1.0).unwrap();
            let mut s = format!(
                "\nRe {re:.2e}, {n} panels (lower surface = suction side at negative lift)\n"
            );
            s += " alpha  CL_up   CL_inv   diff    xtr_l  xsep_l xsep_inv  upright | inverted\n";
            for (a, b) in up.rows.iter().zip(&inv.rows) {
                s += &format!(
                    "{:6.1} {:7.4} {:7.4} {:8.5} {:6.3} {:6.3} {:6.3}  {} [{}] | {} [{}]\n",
                    a.alpha,
                    a.cl,
                    -b.cl,
                    a.cl + b.cl,
                    a.bot_xtr,
                    a.bot_xsep,
                    b.top_xsep,
                    a.info,
                    a.info.total_iterations,
                    b.info,
                    b.info.total_iterations
                );
            }
            let down = MaxLiftSearch::minimum();
            let upwards = MaxLiftSearch {
                alpha_start: 0.0,
                alpha_limit: 20.0,
                ..Default::default()
            };
            let strict = OperatingConditions {
                forbid_fallback: true,
                ..cond
            };
            for (name, foil, search, cond) in [
                ("upright", &upright, down, &cond),
                ("inverted", &inverted, upwards, &cond),
                ("upright, actual equations only", &upright, down, &strict),
            ] {
                let solver = PanelSolver::new(foil.clone()).unwrap();
                let m = find_max_lift(&solver, cond, &search).unwrap();
                if let Some(b) = m.best {
                    s += &format!(
                        "search {name}: CL {:.4} at {:.2} deg, {:?}, {}, {} iterations\n",
                        b.cl, b.alpha_deg, m.status, b.info, m.total_iterations
                    );
                }
            }
            s
        })
        .collect();
    for s in out {
        print!("{s}");
    }
}
