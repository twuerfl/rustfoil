// SPDX-License-Identifier: MIT OR Apache-2.0

//! Lift of a slotted flap above the inviscid value at small flap angles (NACA 2412 with a
//! 0.3c NACA 0012 flap, nose at (0.95, -0.04), Re 1e6): influence of panel number, wake
//! length and wake nodes, and the displacement thicknesses at the trailing edges.
//! `cargo run --release --features study --example wake_study`

use rayon::prelude::*;
use rustfoil::study::{self, Parameters};
use rustfoil::{
    MultiAirfoil, MultiPanelSolver, OperatingConditions, PanelSolver, Point2D, builtin_airfoil,
};

fn solver(flap_deg: f64, panels: usize) -> MultiPanelSolver {
    let (s, c) = flap_deg.to_radians().sin_cos();
    let main = builtin_airfoil("2412", 200).unwrap().points;
    let flap = builtin_airfoil("0012", 120)
        .unwrap()
        .points
        .iter()
        .map(|p| {
            let (x, y) = (0.3 * p.x, 0.3 * p.y);
            Point2D::new(0.95 + c * x + s * y, -0.04 - s * x + c * y)
        })
        .collect();
    let geo = MultiAirfoil::from_contours("slotted", vec![main, flap]).unwrap();
    MultiPanelSolver::new(geo.repanel_for_coupling(panels).unwrap()).unwrap()
}

fn cond() -> OperatingConditions {
    OperatingConditions {
        reynolds: 1e6,
        ..Default::default()
    }
}

/// Viscous minus inviscid lift per angle (`*`: solution with the modified closure).
fn excess(flap_deg: f64, panels: usize, alphas: &[f64]) -> String {
    let s = solver(flap_deg, panels);
    s.sweep_viscous(alphas, &cond())
        .unwrap()
        .iter()
        .map(|r| {
            let mark = if r.info.is_fallback() { '*' } else { ' ' };
            let diff = r.cl - s.solve_alpha(r.alpha_deg, 0.0).cl;
            format!(" {diff:8.4}{mark}")
        })
        .collect()
}

fn main() {
    let alphas = [-4.0, -2.0, 0.0, 4.0];
    let actual = Parameters::ACTUAL;
    println!("CL viscous - CL inviscid at alpha {alphas:?}, *: modified closure");
    let table = |name: &str, flap: f64, panels: usize, p: Parameters| {
        study::set(p);
        println!("flap {flap:4.1} {name:32}{}", excess(flap, panels, &alphas));
    };
    for flap in [5.0, 10.0] {
        for n in [160, 240, 320, 480] {
            table(&format!("{n} panels"), flap, n, actual);
        }
        for (wake_length, wake_node_factor) in
            [(0.5, 1.0), (1.0, 2.0), (2.0, 1.0), (2.0, 2.0), (4.0, 2.0)]
        {
            let p = Parameters {
                wake_length,
                wake_node_factor,
                ..actual
            };
            let name = format!("240, wake {wake_length} c, nodes x{wake_node_factor}");
            table(&name, flap, 240, p);
        }
    }
    study::set(actual);

    println!(
        "\nper element, 240 panels: CL viscous - inviscid, delta* upper - lower at the trailing edge"
    );
    let lines: Vec<String> = [0.0, 5.0, 10.0]
        .par_iter()
        .map(|&flap| {
            let s = solver(flap, 240);
            s.sweep_viscous(&[-6.0, -4.0, -2.0, 0.0, 2.0, 4.0], &cond())
                .unwrap()
                .iter()
                .map(|r| {
                    let inv = s.solve_alpha(r.alpha_deg, 0.0);
                    let mut l = format!(
                        "flap {flap:4.1} alpha {:4.1} total {:7.3} {:7.4}",
                        r.alpha_deg,
                        inv.cl,
                        r.cl - inv.cl
                    );
                    for (e, i) in r.elements.iter().zip(&inv.elements) {
                        let d = |b: &rustfoil::SurfaceBoundaryLayer| {
                            b.stations.last().map_or(f64::NAN, |s| s.delta_star)
                        };
                        l += &format!(
                            " | {:7.3} {:7.4} {:8.5}",
                            i.cl,
                            e.cl - i.cl,
                            d(&e.upper_bl) - d(&e.lower_bl)
                        );
                    }
                    l + "\n"
                })
                .collect::<String>()
        })
        .collect();
    print!("{}", lines.concat());

    println!(
        "\nsingle NACA 2412, 240 panels: alpha, CL inviscid, viscous - inviscid, delta* upper - lower"
    );
    let single = PanelSolver::new(builtin_airfoil("2412", 240).unwrap()).unwrap();
    for a in [-6.0, -4.0, -2.0, 0.0, 2.0, 4.0] {
        let r = single.solve_viscous(a, &cond()).unwrap();
        let d = |b: &rustfoil::SurfaceBoundaryLayer| b.stations.last().unwrap().delta_star;
        println!(
            "{a:5.1} {:7.3} {:7.4} {:8.5}",
            r.cl_inviscid,
            r.cl - r.cl_inviscid,
            d(&r.upper_bl) - d(&r.lower_bl)
        );
    }
}
