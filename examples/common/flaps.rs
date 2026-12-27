// SPDX-License-Identifier: MIT OR Apache-2.0

//! Flapped sections of the convergence benchmark (`examples/flap_benchmark.rs`,
//! `tests/flap_benchmark.rs`): geometry, placement of the flap, small contour changes.

use rustfoil::{Airfoil, MultiAirfoil, MultiPanelSolver, PanelCriteria, Point2D};

/// Largest contour change of the benchmark [chords].
pub const CONTOUR_CHANGE: f64 = 1e-4;

/// Number of sine terms of a contour change (shortest wave: 1/4 of the contour length).
const CHANGE_TERMS: usize = 8;

/// Where the elements of a case come from.
pub enum Shape {
    /// Clean section with a NACA 0012 flap of 0.3 chords, nose at (0.95, -0.04).
    SimpleFlap { main: &'static str },
    /// Fowler flap from `tests/data/multi/flaps/`; gap and overlap in chords.
    Fowler {
        file: &'static str,
        cove: Cove,
        gap: f64,
        overlap: f64,
    },
}

/// Cove of the main element.
pub enum Cove {
    /// Fairing of the geometry generator.
    Faired,
    /// As the retracted flap leaves it.
    Recessed,
    /// Recessed cove closed by `Airfoil::with_closed_cove` with this reattachment point.
    Closed(f64),
}

pub struct FlapCase {
    pub name: &'static str,
    pub shape: Shape,
}

const fn fowler(
    name: &'static str,
    file: &'static str,
    cove: Cove,
    gap: f64,
    overlap: f64,
) -> FlapCase {
    FlapCase {
        name,
        shape: Shape::Fowler {
            file,
            cove,
            gap,
            overlap,
        },
    }
}

pub const CASES: [FlapCase; 7] = [
    FlapCase {
        name: "2412+0012",
        shape: Shape::SimpleFlap { main: "2412" },
    },
    FlapCase {
        name: "NLF+0012",
        shape: Shape::SimpleFlap { main: "nlf1-0215f" },
    },
    fowler("NLF-F25", "nlf_fowler25", Cove::Faired, 0.025, 0.02),
    fowler("NLF-F30", "nlf_fowler30", Cove::Faired, 0.015, 0.0),
    fowler("4415-F30", "naca4415_fowler30", Cove::Faired, 0.02, 0.01),
    fowler("NLF-F25-cove", "nlf_fowler25", Cove::Recessed, 0.025, 0.02),
    fowler(
        "NLF-F25-closed",
        "nlf_fowler25",
        Cove::Closed(0.5),
        0.025,
        0.02,
    ),
];

impl FlapCase {
    /// Contours at the flap deflection `deflection` [deg]; `seed` 0: as designed, else with a
    /// smooth change of at most `CONTOUR_CHANGE` that depends on the seed only.
    pub fn geometry(&self, deflection: f64, seed: u64) -> MultiAirfoil {
        self.geometry_with_lip(deflection, seed, None)
    }

    /// As `geometry`, with the shroud of the Fowler cases at least `lip` thick. The gap is
    /// measured from the lower corner of its end.
    pub fn geometry_with_lip(&self, deflection: f64, seed: u64, lip: Option<f64>) -> MultiAirfoil {
        let mut contours = match self.shape {
            Shape::SimpleFlap { main } => {
                let naca = |code: &str| Airfoil::naca4(code, 160, true).unwrap().points;
                let main = if main.len() == 4 {
                    naca(main)
                } else {
                    Airfoil::from_dat_file(format!("tests/data/airfoils/{main}.dat"))
                        .unwrap()
                        .points
                };
                let (s, c) = deflection.to_radians().sin_cos();
                let flap = naca("0012")
                    .iter()
                    .map(|p| {
                        let (x, y) = (0.3 * p.x, 0.3 * p.y);
                        Point2D::new(0.95 + x * c + y * s, -0.04 - x * s + y * c)
                    })
                    .collect();
                vec![main, flap]
            }
            Shape::Fowler {
                file,
                ref cove,
                gap,
                overlap,
            } => {
                let geo =
                    MultiAirfoil::from_file(format!("tests/data/multi/flaps/{file}.dat")).unwrap();
                let mut main = match cove {
                    Cove::Faired => geo.elements[0].clone(),
                    Cove::Recessed => geo.elements[1].clone(),
                    &Cove::Closed(at) => geo.elements[1].with_closed_cove(at).unwrap().unwrap(),
                };
                if let Some(t) = lip {
                    main = main.with_thick_trailing_edge(t).unwrap();
                }
                let main = main.points;
                let end = main[main.len() - 1];
                let flap = place(&geo.elements[2].points, end, deflection, gap, overlap);
                vec![main, flap]
            }
        };
        if seed > 0 {
            for (k, c) in contours.iter_mut().enumerate() {
                change(c, seed * 100 + k as u64);
            }
        }
        let mut geo = MultiAirfoil::from_contours(self.name, contours).unwrap();
        geo.ref_chord = 1.0;
        geo.moment_ref = Point2D::new(0.25, 0.0);
        geo
    }

    /// Solver with `panels` per chord.
    #[allow(dead_code)] // not every user of this file needs it
    pub fn solver(&self, deflection: f64, seed: u64, panels: usize) -> MultiPanelSolver {
        let geo = self.geometry(deflection, seed);
        MultiPanelSolver::new(geo.repanel_for_coupling(panels).unwrap()).unwrap()
    }

    /// As `solver`, with the same number of panels placed by local criteria.
    #[allow(dead_code)] // not every user of this file needs it
    pub fn solver_adapted(
        &self,
        deflection: f64,
        seed: u64,
        panels: usize,
        lip: Option<f64>,
        criteria: &PanelCriteria,
    ) -> MultiPanelSolver {
        let designed = self.geometry(deflection, seed);
        let old = designed.repanel_for_coupling(panels).unwrap();
        let total = old.elements.iter().map(|e| e.points.len() - 1).sum();
        let geo = self.geometry_with_lip(deflection, seed, lip);
        MultiPanelSolver::new(geo.repanel_adapted(total, criteria).unwrap()).unwrap()
    }
}

/// Flap turned by `deflection` [deg], its foremost point `overlap` ahead of the trailing edge
/// `lip` of the main element, its shortest distance from `lip` equal to `gap`, below `lip`.
fn place(flap: &[Point2D], lip: Point2D, deflection: f64, gap: f64, overlap: f64) -> Vec<Point2D> {
    let (s, c) = deflection.to_radians().sin_cos();
    let mut pts: Vec<Point2D> = flap
        .iter()
        .map(|p| Point2D::new(p.x * c + p.y * s, -p.x * s + p.y * c))
        .collect();
    let front = pts.iter().map(|p| p.x).fold(f64::INFINITY, f64::min);
    for p in &mut pts {
        p.x += lip.x - overlap - front;
    }
    // Highest position in which no contour point within `gap` of the lip in x is closer than
    // `gap`: the contour is dense enough for the points to stand for it once refined
    let fine: Vec<Point2D> = pts
        .windows(2)
        .flat_map(|w| {
            (0..50).map(|i| {
                let f = i as f64 / 50.0;
                Point2D::new(
                    w[0].x + f * (w[1].x - w[0].x),
                    w[0].y + f * (w[1].y - w[0].y),
                )
            })
        })
        .collect();
    let dy = fine
        .iter()
        .filter(|p| (p.x - lip.x).abs() < gap)
        .map(|p| lip.y - (gap * gap - (p.x - lip.x).powi(2)).sqrt() - p.y)
        .fold(f64::INFINITY, f64::min);
    for p in &mut pts {
        p.y += dy;
    }
    pts
}

/// Shift the points along the normal by a sum of `CHANGE_TERMS` sines over the contour length
/// (zero at the trailing edge) with random coefficients, scaled to `CONTOUR_CHANGE`.
fn change(pts: &mut [Point2D], seed: u64) {
    // Linear congruential generator (constants of Knuth's MMIX): the same on every machine
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let mut random = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    };
    random();
    let coefficients: [f64; CHANGE_TERMS] = std::array::from_fn(|_| random());
    let n = pts.len();
    let mut s = vec![0.0; n];
    for i in 1..n {
        s[i] = s[i - 1] + pts[i].dist(pts[i - 1]);
    }
    let shape: Vec<f64> = s
        .iter()
        .map(|s_i| {
            let t = std::f64::consts::PI * s_i / s[n - 1];
            coefficients
                .iter()
                .enumerate()
                .map(|(k, a)| a * ((k + 1) as f64 * t).sin())
                .sum()
        })
        .collect();
    let largest = shape.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let old = pts.to_vec();
    for i in 1..n - 1 {
        let (a, b) = (old[i - 1], old[i + 1]);
        let l = a.dist(b).max(1e-12);
        let d = CONTOUR_CHANGE * shape[i] / largest;
        pts[i].x += d * (b.y - a.y) / l;
        pts[i].y -= d * (b.x - a.x) / l;
    }
}
