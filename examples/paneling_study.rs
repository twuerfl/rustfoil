// SPDX-License-Identifier: MIT OR Apache-2.0

//! Inviscid lift, moment and pressures of the multi-element cases over the panel count, for the
//! paneling clustered at the edges and the one by local criteria:
//! `cargo run --release --example paneling_study [corner radius]`
//! The pressures are compared at the points of the coordinate file with those of the finest
//! paneling by local criteria.

use rustfoil::{MultiAirfoil, MultiInviscidSolution, MultiPanelSolver, PanelCriteria, Point2D};

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/multi");
const CASES: [(&str, f64); 7] = [
    ("williams_a.dat", 0.0),
    ("williams_b.dat", 0.0),
    ("measured/nlr7301_flap_gap2.6.dat", 6.0),
    ("measured/gaw1_29flap_d20.dat", 0.0),
    ("measured/30p30n.dat", 0.0),
    ("measured/30p30n.dat", 8.0),
    ("flaps/nlf_fowler25.dat", 0.0),
];
const FINEST: usize = 1400;

/// Pressure at the contour point next to `p` on element `k`, interpolated along the panel.
fn cp_at(s: &MultiInviscidSolution, k: usize, p: Point2D) -> f64 {
    let e = &s.elements[k];
    let mut best = (f64::INFINITY, 0.0);
    for i in 0..e.x.len() - 1 {
        let (ex, ey) = (e.x[i + 1] - e.x[i], e.y[i + 1] - e.y[i]);
        let f = ((p.x - e.x[i]) * ex + (p.y - e.y[i]) * ey) / (ex * ex + ey * ey);
        let f = f.clamp(0.0, 1.0);
        let d = (p.x - e.x[i] - f * ex).hypot(p.y - e.y[i] - f * ey);
        if d < best.0 {
            best = (d, e.cp[i] + f * (e.cp[i + 1] - e.cp[i]));
        }
    }
    best.1
}

fn main() {
    let radius: Option<f64> = std::env::args().nth(1).map(|a| a.parse().unwrap());
    let criteria = PanelCriteria::default();
    for (file, alpha) in CASES {
        let mut geo = MultiAirfoil::from_file(format!("{DIR}/{file}")).unwrap();
        if file.starts_with("flaps") {
            // Faired main element, recessed one, flap: the recessed one alone
            geo.elements = vec![geo.elements.remove(1)];
        }
        geo.ref_chord = 1.0;
        geo.moment_ref = Point2D::new(0.25, 0.0);
        println!("\n{file}, {alpha} deg");
        for f in geo.check_contours() {
            println!("  {f}");
        }
        if let Some(r) = radius {
            geo = geo.with_rounded_corners(r).unwrap();
        }
        let solve = |g: MultiAirfoil| {
            let solver = MultiPanelSolver::new(g).unwrap();
            (solver.solve_alpha(alpha, 0.0), solver.n_nodes())
        };
        let finest = solve(geo.repanel_adapted(FINEST, &criteria).unwrap()).0;
        for n in [120, 160, 240, 320, 480, 640, 960] {
            let old = geo.repanel_for_coupling(n).unwrap();
            let total: usize = old.elements.iter().map(|e| e.points.len() - 1).sum();
            let new = geo.repanel_adapted(total, &criteria).unwrap();
            let mut line = format!("  {n:4} ({total:4} panels)");
            for g in [old, new] {
                let s = solve(g).0;
                let mut d: Vec<f64> = geo
                    .elements
                    .iter()
                    .enumerate()
                    .flat_map(|(k, e)| e.points.iter().map(move |&p| (k, p)))
                    .map(|(k, p)| (cp_at(&s, k, p) - cp_at(&finest, k, p)).abs())
                    .collect();
                d.sort_by(f64::total_cmp);
                line += &format!(
                    " | CL {:.4} CM {:.4} dCp median {:.4} 95% {:.3}",
                    s.cl,
                    s.cm,
                    d[d.len() / 2],
                    d[d.len() * 95 / 100]
                );
            }
            println!("{line}");
        }
        println!(
            "  finest ({FINEST}): CL {:.4} CM {:.4}",
            finest.cl, finest.cm
        );
    }
}
