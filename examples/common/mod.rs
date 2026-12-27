// SPDX-License-Identifier: MIT OR Apache-2.0

//! Reading and evaluation of the multi-element wind-tunnel data
//! (`tests/data/multi/measured/`, see the README there), shared by the example
//! `multi_measured` and the test `tests/multi_measured.rs`.

use rustfoil::{MultiAirfoil, MultiPanelSolver, OperatingConditions, PanelCriteria, Point2D};

pub const DIR: &str = "tests/data/multi/measured";

/// One configuration with its measurements.
pub struct Config {
    pub name: &'static str,
    /// Coordinate file and names of its elements, in the order of the file.
    pub geometry: &'static str,
    pub elements: &'static [&'static str],
    pub polar: &'static str,
    /// Reynolds number of the polar and of the pressures (reference: retracted chord).
    pub re_polar: f64,
    pub re_cp: f64,
    pub mach: f64,
    /// Forced transition as global x (for all elements; 1.5: free).
    pub xtr: f64,
    /// Incidence [deg] and file of the measured pressures.
    pub cp: &'static [(f64, &'static str)],
}

pub const FREE: f64 = 1.5;

pub const CONFIGS: [Config; 3] = [
    Config {
        name: "NLR 7301, flap 20 deg, gap 2.6 %",
        geometry: "nlr7301_flap_gap2.6.dat",
        elements: &["main", "flap"],
        polar: "nlr7301_flap_gap2.6_polar.csv",
        re_polar: 2.51e6,
        re_cp: 2.51e6,
        mach: 0.185,
        xtr: FREE,
        cp: &[
            (6.0, "nlr7301_flap_gap2.6_cp_a6.0.csv"),
            (13.1, "nlr7301_flap_gap2.6_cp_a13.1.csv"),
        ],
    },
    Config {
        name: "GA(W)-1, Fowler flap 20 deg",
        geometry: "gaw1_29flap_d20.dat",
        elements: &["main", "flap"],
        polar: "gaw1_29flap_d20_polar.csv",
        re_polar: 2.2e6,
        re_cp: 2.2e6,
        mach: 0.14,
        // Trip at 5 % of the main element; on the flap this means transition at its nose
        xtr: 0.05,
        cp: &[
            (0.0, "gaw1_29flap_d20_cp_a0.csv"),
            (5.0, "gaw1_29flap_d20_cp_a5.csv"),
            (10.0, "gaw1_29flap_d20_cp_a10.csv"),
        ],
    },
    Config {
        name: "30P30N",
        geometry: "30p30n.dat",
        elements: &["slat", "main", "flap"],
        polar: "30p30n_polar.csv",
        re_polar: 9e6,
        re_cp: 5e6,
        mach: 0.2,
        xtr: FREE,
        cp: &[
            (8.12, "30p30n_cp_a8.12.csv"),
            (21.29, "30p30n_cp_a21.29.csv"),
        ],
    },
];

impl Config {
    /// Solver with `panels` per reference chord (retracted chord, 1 in the files); moment
    /// about its quarter chord.
    pub fn solver(&self, panels: usize) -> MultiPanelSolver {
        MultiPanelSolver::new(self.contours().repanel_for_coupling(panels).unwrap()).unwrap()
    }

    /// As `solver`, with the same number of panels placed by local criteria and optionally the
    /// coves closed with this reattachment point.
    #[allow(dead_code)] // not every user of this file needs it
    pub fn solver_adapted(&self, panels: usize, closed: Option<f64>) -> MultiPanelSolver {
        let mut geo = self.contours();
        let old = geo.repanel_for_coupling(panels).unwrap();
        let total = old.elements.iter().map(|e| e.points.len() - 1).sum();
        if let Some(reattachment) = closed {
            geo = geo.with_closed_coves(reattachment).unwrap();
        }
        let geo = geo
            .repanel_adapted(total, &PanelCriteria::default())
            .unwrap();
        MultiPanelSolver::new(geo).unwrap()
    }

    fn contours(&self) -> MultiAirfoil {
        let mut geo = MultiAirfoil::from_file(format!("{DIR}/{}", self.geometry)).unwrap();
        assert_eq!(geo.elements.len(), self.elements.len());
        geo.ref_chord = 1.0;
        geo.moment_ref = Point2D::new(0.25, 0.0);
        geo
    }

    pub fn conditions(&self, reynolds: f64) -> OperatingConditions {
        OperatingConditions {
            reynolds,
            mach: self.mach,
            xtr_upper: self.xtr,
            xtr_lower: self.xtr,
            ..Default::default()
        }
    }

    /// Measured polar `(alpha, CL, CD, CM)`.
    pub fn polar(&self) -> Vec<(f64, f64, Option<f64>, Option<f64>)> {
        rows(self.polar)
            .1
            .iter()
            .map(|r| {
                let v = |i: usize| r.get(i).and_then(|t| t.parse().ok());
                (v(0).unwrap(), v(1).unwrap(), v(2), v(3))
            })
            .collect()
    }
}

/// Header and fields of a data file without its comments.
fn rows(file: &str) -> (Vec<String>, Vec<Vec<String>>) {
    let text = std::fs::read_to_string(format!("{DIR}/{file}")).unwrap();
    let mut it = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split(',').map(|t| t.trim().to_string()).collect());
    (it.next().unwrap(), it.collect())
}

/// Measured pressure at a tap.
pub struct Tap {
    pub element: usize,
    pub upper: bool,
    pub x: f64,
    pub y: f64,
    pub cp: f64,
}

pub fn taps(config: &Config, file: &str) -> Vec<Tap> {
    let (head, rows) = rows(file);
    let col = |name: &str| head.iter().position(|h| h == name).unwrap();
    let (e, s, x, y, cp) = (col("element"), col("surf"), col("x"), col("y"), col("cp"));
    rows.iter()
        .map(|r| Tap {
            element: config.elements.iter().position(|n| *n == r[e]).unwrap(),
            upper: r[s].starts_with('u'),
            x: r[x].parse().unwrap(),
            y: r[y].parse().unwrap(),
            cp: r[cp].parse().unwrap(),
        })
        .collect()
}

/// Pressure of a computed distribution at a tap: value at the nearest point of the contour
/// on the tap's side of the leading edge (the node farthest from the trailing edge).
pub fn cp_at(tap: &Tap, x: &[f64], y: &[f64], cp: &[f64]) -> f64 {
    let d2 = |i: usize| (x[i] - x[0]).powi(2) + (y[i] - y[0]).powi(2);
    let le = (0..x.len())
        .max_by(|&a, &b| d2(a).total_cmp(&d2(b)))
        .unwrap();
    let side = if tap.upper { 0..le } else { le..x.len() - 1 };
    side.map(|i| {
        let (dx, dy) = (x[i + 1] - x[i], y[i + 1] - y[i]);
        let f = ((tap.x - x[i]) * dx + (tap.y - y[i]) * dy) / (dx * dx + dy * dy).max(1e-30);
        let f = f.clamp(0.0, 1.0);
        let r = (x[i] + f * dx - tap.x).hypot(y[i] + f * dy - tap.y);
        (r, cp[i] + f * (cp[i + 1] - cp[i]))
    })
    .min_by(|a, b| a.0.total_cmp(&b.0))
    .unwrap()
    .1
}

/// Number, mean, median of the magnitude and RMS of deviations.
pub fn statistics(d: &[f64]) -> (usize, f64, f64, f64) {
    let n = d.len().max(1) as f64;
    let mut abs: Vec<f64> = d.iter().map(|v| v.abs()).collect();
    abs.sort_by(f64::total_cmp);
    (
        d.len(),
        d.iter().sum::<f64>() / n,
        abs.get(abs.len() / 2).copied().unwrap_or(f64::NAN),
        (d.iter().map(|v| v * v).sum::<f64>() / n).sqrt(),
    )
}
