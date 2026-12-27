// SPDX-License-Identifier: MIT OR Apache-2.0

//! Paneling of multi-element sections by local criteria, and the checks and repairs of their
//! contours (`docs/validation.md`; tables: `examples/paneling_study.rs`).

use rustfoil::{ContourFault, MultiAirfoil, MultiPanelSolver, PanelCriteria, Point2D};

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/multi");

fn load(file: &str) -> MultiAirfoil {
    let mut g = MultiAirfoil::from_file(format!("{DIR}/{file}")).unwrap();
    g.ref_chord = 1.0;
    g.moment_ref = Point2D::new(0.25, 0.0);
    g
}

fn adapted(g: &MultiAirfoil, panels: usize) -> MultiAirfoil {
    g.repanel_adapted(panels, &PanelCriteria::default())
        .unwrap()
}

/// Lift and moment at zero incidence.
fn forces(g: MultiAirfoil) -> (f64, f64) {
    let s = MultiPanelSolver::new(g).unwrap().solve_alpha(0.0, 0.0);
    (s.cl, s.cm)
}

/// Exact lift of Williams: 0.3 % with 220 panels for both elements together.
#[test]
fn williams_with_few_panels() {
    for (case, exact) in [("a", 3.7386), ("b", 2.0290)] {
        let cl = forces(adapted(&load(&format!("williams_{case}.dat")), 220)).0;
        assert!((cl / exact - 1.0).abs() < 0.003, "{case}: {cl}");
    }
}

/// 30P30N with its slat and flap coves: lift and moment change little and in one direction from
/// 300 to 1000 panels.
#[test]
fn lift_with_coves_is_independent_of_the_paneling() {
    let g = load("measured/30p30n.dat");
    let r: Vec<(f64, f64)> = [312, 624, 1000]
        .iter()
        .map(|&n| forces(adapted(&g, n)))
        .collect();
    println!("{r:?}");
    assert!((r[0].0 / r[2].0 - 1.0).abs() < 0.005);
    assert!((r[0].1 / r[2].1 - 1.0).abs() < 0.005);
    assert!((r[1].0 - r[2].0).abs() < (r[0].0 - r[2].0).abs());
}

#[test]
fn accuracy_decides_the_panel_count() {
    let g = load("williams_b.dat");
    let c = PanelCriteria::default();
    let coarse = g.repanel_to_accuracy(0.003, &[0.0, 8.0], 1000, &c).unwrap();
    let fine = g.repanel_to_accuracy(0.001, &[0.0, 8.0], 1000, &c).unwrap();
    assert!(coarse.reached && fine.reached);
    assert!(coarse.panels < fine.panels);
    let short = g.repanel_to_accuracy(1e-9, &[0.0], 200, &c).unwrap();
    assert!(!short.reached && short.panels <= 200);
}

/// Requested count, corners kept as nodes, neighbouring lengths alike, same result every time.
#[test]
fn paneling_follows_its_criteria() {
    let g = load("measured/30p30n.dat");
    let p = adapted(&g, 400);
    let panels: usize = p.elements.iter().map(|e| e.points.len() - 1).sum();
    assert_eq!(panels, 400);
    for corner in [
        Point2D::new(0.69993, -0.01722),
        Point2D::new(0.69993, 0.03204),
    ] {
        let near = |e: &rustfoil::Airfoil| {
            e.points
                .iter()
                .map(|q| q.dist(corner))
                .fold(f64::INFINITY, f64::min)
        };
        let d = near(&g.elements[1]);
        assert!((near(&p.elements[1]) - d).abs() < 1e-4);
    }
    for e in &p.elements {
        for w in e.points.windows(3) {
            let ratio = w[0].dist(w[1]) / w[1].dist(w[2]);
            assert!((0.6..1.7).contains(&ratio), "{ratio} at {:?}", w[1]);
        }
    }
    let again = adapted(&g, 400);
    for (a, b) in p.elements.iter().zip(&again.elements) {
        assert_eq!(a.points, b.points);
    }
}

/// The base of a flap that a file includes in the closed contour is no surface: without it the
/// trailing edge has two corners. Sharp contours stay closed.
#[test]
fn blunt_base_of_a_closed_contour_is_opened() {
    let gap = |g: &MultiAirfoil, k: usize| {
        let p = &g.elements[k].points;
        p[0].dist(p[p.len() - 1])
    };
    let g = load("measured/gaw1_29flap_d20.dat");
    assert!(gap(&g, 0) < 1e-9);
    assert!((gap(&g, 1) - 0.0073).abs() < 1e-4);
    let g = load("measured/30p30n.dat");
    assert!(gap(&g, 0) < 1e-9 && gap(&g, 1) < 1e-9);
    assert!((gap(&g, 2) - 0.0059).abs() < 1e-4);
    // The same with the contour starting at the lower corner or running the other way
    let open = g.elements[2].points.clone();
    let mut from_below = vec![open[open.len() - 1]];
    from_below.extend(&open);
    let mut backward = from_below.clone();
    backward.reverse();
    for contour in [from_below, backward] {
        let one = MultiAirfoil::from_contours("flap", vec![contour]).unwrap();
        assert_eq!(one.elements[0].points, open);
    }
    let g = load("williams_a.dat");
    assert!(gap(&g, 0) < 1e-9 && gap(&g, 1) < 1e-9);
}

/// The shroud ends of the constructed Fowler contours cross themselves; the repair removes that
/// and keeps the upper side.
#[test]
fn shroud_without_thickness_is_reported_and_repaired() {
    for file in ["nlf_fowler25", "nlf_fowler30", "naca4415_fowler30"] {
        let g = load(&format!("flaps/{file}.dat"));
        let alone = |e| MultiAirfoil::from_contours("main", vec![e]).unwrap();
        let crossed = |g: &MultiAirfoil| {
            g.check_contours()
                .iter()
                .any(|f| f.fault == ContourFault::SelfIntersection)
        };
        let main = &g.elements[1];
        assert!(crossed(&alone(main.points.clone())), "{file}");
        let thick = main.with_thick_trailing_edge(0.002).unwrap();
        assert!(!crossed(&alone(thick.points.clone())), "{file}");
        let n = thick.points.len();
        assert!((thick.points[0].dist(thick.points[n - 1]) - 0.002).abs() < 1e-9);
        assert_eq!(thick.points[..40], main.points[..40]);
    }
}

#[test]
fn rounded_corners_are_no_corners() {
    let g = load("measured/30p30n.dat");
    let corners = |g: &MultiAirfoil| {
        g.check_contours()
            .iter()
            .filter(|f| matches!(f.fault, ContourFault::Corner { .. }))
            .count()
    };
    assert_eq!(corners(&g), 3);
    let round = g.with_rounded_corners(0.003).unwrap();
    assert_eq!(corners(&round), 0);
    assert!(g.with_rounded_corners(0.0).is_err());
    let (a, b) = (forces(adapted(&g, 640)).0, forces(adapted(&round, 640)).0);
    assert!((a - b).abs() < 0.02, "{a} {b}");
}
