// SPDX-License-Identifier: MIT OR Apache-2.0

//! Inviscid linear-vortex streamfunction panel method for multi-element airfoils (main
//! element with slat and / or slotted flaps). Each element carries its own linear vortex
//! sheet, trailing-edge gap panel and Kutta condition; the streamfunction is constant on
//! each element surface, with one unknown constant `Psi_k` per element.

use crate::airfoil::{Airfoil, Point2D};
use crate::error::{FoilError, Result};
use crate::panel::{open_sharp_trailing_edge, source_panel_streamfunction, vortex_panel_influence};
use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::fs;
use std::path::Path;

/// Trailing-edge gaps below this size (in chord units) carry no gap panel.
const TE_SHARP_GAP: f64 = 1e-6;

/// Coordinate pair separating the elements in a multi-element coordinate file (MSES style).
const SEPARATOR: f64 = 999.0;

/// Multi-element airfoil: elements in any order, each a closed contour in Selig order
/// (upper trailing edge -> leading edge -> lower trailing edge, counter-clockwise).
#[derive(Debug, Clone)]
pub struct MultiAirfoil {
    pub name: String,
    pub elements: Vec<Airfoil>,
    /// Reference chord for the force and moment coefficients.
    pub ref_chord: f64,
    /// Moment reference point.
    pub moment_ref: Point2D,
}

impl MultiAirfoil {
    /// Build from raw element contours. Each contour is oriented counter-clockwise; the
    /// reference chord defaults to the overall x extent of all elements, the moment
    /// reference to a quarter of it behind the foremost point (at `y = 0`).
    pub fn from_contours(name: impl Into<String>, contours: Vec<Vec<Point2D>>) -> Result<Self> {
        let name = name.into();
        if contours.is_empty() {
            return Err(FoilError::Geometry(format!("'{name}' has no elements")));
        }
        let mut elements = Vec::with_capacity(contours.len());
        for (k, mut pts) in contours.into_iter().enumerate() {
            if pts.len() < 12 {
                return Err(FoilError::Geometry(format!(
                    "element {k} of '{name}' has too few points ({}, minimum 12)",
                    pts.len()
                )));
            }
            if signed_area(&pts) < 0.0 {
                pts.reverse();
            }
            pts.dedup_by(|a, b| a.dist(*b) <= 1e-12);
            elements.push(Airfoil::from_points_unchecked(
                format!("{name} element {k}"),
                pts,
            )?);
        }
        let (xmin, xmax) = elements
            .iter()
            .flat_map(|e| e.points.iter())
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.x), hi.max(p.x))
            });
        let ref_chord = (xmax - xmin).max(1e-9);
        Ok(Self {
            name,
            elements,
            ref_chord,
            moment_ref: Point2D::new(xmin + 0.25 * ref_chord, 0.0),
        })
    }

    /// Parse a coordinate file: optional name line, then the element contours, separated by
    /// a line `999 999` (MSES convention) or a blank line.
    pub fn from_coordinates_str(content: &str, default_name: &str) -> Result<Self> {
        let mut name = String::new();
        let mut contours: Vec<Vec<Point2D>> = vec![Vec::new()];
        for line in content.lines() {
            let trimmed = line.trim();
            if trimmed.starts_with('#') || trimmed.starts_with(';') {
                continue;
            }
            if trimmed.is_empty() {
                if !contours.last().is_some_and(|c| c.is_empty()) {
                    contours.push(Vec::new());
                }
                continue;
            }
            let tokens: Vec<&str> = trimmed.split_whitespace().collect();
            let pair = (tokens.len() >= 2)
                .then(|| {
                    Some((
                        tokens[0].parse::<f64>().ok()?,
                        tokens[1].parse::<f64>().ok()?,
                    ))
                })
                .flatten();
            match pair {
                Some((x, y)) if x == SEPARATOR && y == SEPARATOR => {
                    if !contours.last().is_some_and(|c| c.is_empty()) {
                        contours.push(Vec::new());
                    }
                }
                Some((x, y)) => contours.last_mut().unwrap().push(Point2D::new(x, y)),
                None => {
                    if name.is_empty() && contours.iter().all(|c| c.is_empty()) {
                        name = trimmed.to_string();
                    }
                }
            }
        }
        contours.retain(|c| !c.is_empty());
        if name.is_empty() {
            name = default_name.to_string();
        }
        Self::from_contours(name, contours)
    }

    pub fn from_file(path: impl AsRef<Path>) -> Result<Self> {
        let content = fs::read_to_string(path.as_ref())?;
        let stem = path
            .as_ref()
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("Multi-element airfoil");
        Self::from_coordinates_str(&content, stem)
    }

    /// Repanel every element with `n_panels` panels per unit of its own chord (at least 40
    /// per element), clustered at its leading and trailing edge like `Airfoil::repanel`.
    /// The leading edge is the contour point farthest from the trailing-edge midpoint, so
    /// deflected flaps and slats are paneled in their own chord frame.
    pub fn repanel(&self, n_panels: usize) -> Result<Self> {
        let mut elements = Vec::with_capacity(self.elements.len());
        for e in &self.elements {
            let (origin, angle, chord) = chord_frame(e);
            let to_local =
                |p: Point2D| rotate(Point2D::new(p.x - origin.x, p.y - origin.y), -angle);
            let local = Airfoil::from_points_unchecked(
                e.name.clone(),
                e.points.iter().map(|&p| to_local(p)).collect(),
            )?;
            let n = ((n_panels as f64 * chord / self.ref_chord).round() as usize).max(40);
            let local = local.repanel(n)?;
            let mut pts: Vec<Point2D> = local
                .points
                .iter()
                .map(|&p| {
                    let q = rotate(p, angle);
                    Point2D::new(q.x + origin.x, q.y + origin.y)
                })
                .collect();
            if signed_area(&pts) < 0.0 {
                pts.reverse();
            }
            elements.push(Airfoil::from_points_unchecked(e.name.clone(), pts)?);
        }
        Ok(Self {
            name: self.name.clone(),
            elements,
            ref_chord: self.ref_chord,
            moment_ref: self.moment_ref,
        })
    }
}

/// Twice the signed enclosed area (positive for counter-clockwise contours).
fn signed_area(pts: &[Point2D]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            a.x * b.y - b.x * a.y
        })
        .sum()
}

fn rotate(p: Point2D, angle: f64) -> Point2D {
    let (s, c) = angle.sin_cos();
    Point2D::new(c * p.x - s * p.y, s * p.x + c * p.y)
}

/// Leading edge (point farthest from the trailing-edge midpoint), chord angle (direction
/// leading edge -> trailing edge) and chord length of an element.
fn chord_frame(e: &Airfoil) -> (Point2D, f64, f64) {
    let n = e.points.len();
    let te = Point2D::new(
        0.5 * (e.points[0].x + e.points[n - 1].x),
        0.5 * (e.points[0].y + e.points[n - 1].y),
    );
    let le = e
        .points
        .iter()
        .copied()
        .max_by(|a, b| a.dist(te).total_cmp(&b.dist(te)))
        .unwrap_or(te);
    let angle = (te.y - le.y).atan2(te.x - le.x);
    (le, angle, le.dist(te))
}

/// Inviscid solution of one element.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ElementSolution {
    /// Surface speed `u_e / V_inf` at the nodes, positive in contour direction.
    pub gamma: Vec<f64>,
    /// Pressure coefficient at the nodes (Karman-Tsien corrected if `M > 0`).
    pub cp: Vec<f64>,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Lift and quarter-chord moment of this element, normalized with the reference chord.
    pub cl: f64,
    pub cm: f64,
    /// Circulation of the element (clockwise positive), from the vortex sheet.
    pub circulation: f64,
}

/// Inviscid solution of the whole configuration.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MultiInviscidSolution {
    pub alpha_deg: f64,
    pub mach: f64,
    pub elements: Vec<ElementSolution>,
    /// Total lift from the surface pressures.
    pub cl: f64,
    /// Total lift from Kutta-Joukowski, `2 Gamma / (V c_ref)` (consistency check).
    pub cl_circulation: f64,
    /// Total moment about `MultiAirfoil::moment_ref`, nose-up positive.
    pub cm: f64,
}

/// Factorized panel system of a multi-element airfoil.
pub struct MultiPanelSolver {
    pub geometry: MultiAirfoil,
    /// First global node index of each element (plus the total node count at the end).
    offsets: Vec<usize>,
    lu: PartialPivLu<f64>,
    gamma_0: Vec<f64>,
    gamma_90: Vec<f64>,
}

impl MultiPanelSolver {
    pub fn new(mut geometry: MultiAirfoil) -> Result<Self> {
        for e in &mut geometry.elements {
            open_sharp_trailing_edge(e);
        }
        let k_el = geometry.elements.len();
        let mut offsets = vec![0];
        for e in &geometry.elements {
            offsets.push(offsets.last().unwrap() + e.points.len());
        }
        let n_tot = offsets[k_el];
        let dim = n_tot + k_el;
        let mut a = Mat::<f64>::zeros(dim, dim);

        for (ke, e) in geometry.elements.iter().enumerate() {
            let n = e.points.len();
            let off = offsets[ke];
            let te = te_gap_factors(e).map(|(sds, scs, dir)| {
                (sds, scs, branch_cut_direction(&geometry.elements, ke, dir))
            });
            for (ki, ei) in geometry.elements.iter().enumerate() {
                let same = ki == ke;
                for (ii, &pi) in ei.points.iter().enumerate() {
                    let row = offsets[ki] + ii;
                    for j in 0..n - 1 {
                        let (g1, g2) = vortex_panel_influence(
                            pi,
                            e.points[j],
                            e.points[j + 1],
                            same && ii == j,
                            same && ii == j + 1,
                        );
                        a[(row, off + j)] += g1;
                        a[(row, off + j + 1)] += g2;
                    }
                    if let Some((sds, scs, dir)) = te {
                        let (p_lo, p_up) = (e.points[n - 1], e.points[0]);
                        let (g1, g2) = vortex_panel_influence(
                            pi,
                            p_lo,
                            p_up,
                            same && ii == n - 1,
                            same && ii == 0,
                        );
                        let psi_src =
                            -source_panel_streamfunction(pi, p_lo, p_up, dir) / (2.0 * PI);
                        let c = 0.5 * (sds * (g1 + g2) + scs * psi_src);
                        a[(row, off + n - 1)] += c;
                        a[(row, off)] -= c;
                    }
                }
            }
            for ii in 0..n {
                a[(off + ii, n_tot + ke)] = -1.0;
            }
            a[(n_tot + ke, off)] = 1.0;
            a[(n_tot + ke, off + n - 1)] = 1.0;
        }

        let lu = PartialPivLu::new(a.as_ref());
        let mut rhs = Mat::<f64>::zeros(dim, 2);
        for (ke, e) in geometry.elements.iter().enumerate() {
            for (ii, p) in e.points.iter().enumerate() {
                rhs[(offsets[ke] + ii, 0)] = p.y;
                rhs[(offsets[ke] + ii, 1)] = -p.x;
            }
        }
        let sol = lu.solve(&rhs);
        Ok(Self {
            geometry,
            gamma_0: (0..n_tot).map(|i| sol[(i, 0)]).collect(),
            gamma_90: (0..n_tot).map(|i| sol[(i, 1)]).collect(),
            offsets,
            lu,
        })
    }

    /// Total number of surface nodes.
    pub fn n_nodes(&self) -> usize {
        *self.offsets.last().unwrap()
    }

    pub fn solve_alpha(&self, alpha_deg: f64, mach: f64) -> MultiInviscidSolution {
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        let gamma: Vec<f64> = self
            .gamma_0
            .iter()
            .zip(&self.gamma_90)
            .map(|(g0, g90)| cos_a * g0 + sin_a * g90)
            .collect();
        self.build_solution(alpha_deg, mach, &gamma)
    }

    fn build_solution(&self, alpha_deg: f64, mach: f64, gamma: &[f64]) -> MultiInviscidSolution {
        let m = mach.clamp(0.0, 0.85);
        let beta = (1.0 - m * m).sqrt();
        let kt = 0.5 * m * m / (1.0 + beta);
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        let c_ref = self.geometry.ref_chord;
        let (x_ref, y_ref) = (self.geometry.moment_ref.x, self.geometry.moment_ref.y);

        let mut elements = Vec::with_capacity(self.geometry.elements.len());
        for (ke, e) in self.geometry.elements.iter().enumerate() {
            let g = &gamma[self.offsets[ke]..self.offsets[ke + 1]];
            let cp: Vec<f64> = g
                .iter()
                .map(|&v| {
                    let cpi = 1.0 - v * v;
                    if m > 1e-4 {
                        cpi / (beta + kt * cpi).max(0.15)
                    } else {
                        cpi
                    }
                })
                .collect();
            let (mut cx, mut cy, mut cm, mut circ) = (0.0, 0.0, 0.0, 0.0);
            for j in 0..e.points.len() - 1 {
                let (p1, p2) = (e.points[j], e.points[j + 1]);
                let (dx, dy) = (p2.x - p1.x, p2.y - p1.y);
                let (xm, ym) = (0.5 * (p1.x + p2.x), 0.5 * (p1.y + p2.y));
                let cpm = 0.5 * (cp[j] + cp[j + 1]);
                let (fx, fy) = (-cpm * dy, cpm * dx);
                cx += fx;
                cy += fy;
                cm -= (xm - x_ref) * fy - (ym - y_ref) * fx;
                circ -= 0.5 * (g[j] + g[j + 1]) * dx.hypot(dy);
            }
            elements.push(ElementSolution {
                gamma: g.to_vec(),
                cp,
                x: e.points.iter().map(|p| p.x).collect(),
                y: e.points.iter().map(|p| p.y).collect(),
                cl: (cy * cos_a - cx * sin_a) / c_ref,
                cm: cm / (c_ref * c_ref),
                circulation: circ,
            });
        }
        let cl = elements.iter().map(|e| e.cl).sum();
        let cm = elements.iter().map(|e| e.cm).sum();
        let cl_circulation = 2.0 * elements.iter().map(|e| e.circulation).sum::<f64>() / c_ref;
        MultiInviscidSolution {
            alpha_deg,
            mach,
            elements,
            cl,
            cl_circulation,
            cm,
        }
    }

    /// Solve with an additional right-hand side, e.g. for later viscous coupling.
    #[allow(dead_code)]
    pub(crate) fn solve_rhs(&self, rhs: &[f64]) -> Vec<f64> {
        let dim = self.n_nodes() + self.geometry.elements.len();
        let mut r = Mat::<f64>::zeros(dim, 1);
        for (i, &v) in rhs.iter().enumerate() {
            r[(i, 0)] = v;
        }
        let s = self.lu.solve(&r);
        (0..self.n_nodes()).map(|i| s[(i, 0)]).collect()
    }
}

/// Gap-panel factors of an element (as in `PanelSolver::new`): tangential and normal
/// component of the trailing-edge bisector relative to the gap, and the bisector direction.
/// `None` for a sharp trailing edge.
fn te_gap_factors(e: &Airfoil) -> Option<(f64, f64, (f64, f64))> {
    let n = e.points.len();
    let (p_up, p_lo) = (e.points[0], e.points[n - 1]);
    let gap = p_lo.dist(p_up);
    if gap <= TE_SHARP_GAP {
        return None;
    }
    let unit = |a: Point2D, b: Point2D| {
        let l = a.dist(b).max(1e-12);
        ((b.x - a.x) / l, (b.y - a.y) / l)
    };
    let t0 = unit(e.points[0], e.points[1]);
    let tn = unit(e.points[n - 2], e.points[n - 1]);
    let (bx, by) = (-t0.0 + tn.0, -t0.1 + tn.1);
    let bn = bx.hypot(by).max(1e-12);
    let (tbx, tby) = (bx / bn, by / bn);
    let (gx, gy) = ((p_up.x - p_lo.x) / gap, (p_up.y - p_lo.y) / gap);
    Some((gx * tbx + gy * tby, (gx * tby - gy * tbx).abs(), (tbx, tby)))
}

/// Direction of the branch cut of the trailing-edge gap source of element `k`. The source
/// streamfunction jumps by the source strength across the cut, so the cut must not cross
/// another element (whose surface streamfunction would no longer be constant): the
/// bisector `dir` if free, otherwise the nearest direction, in 5 deg steps, whose ray from
/// the trailing edge misses all elements.
fn branch_cut_direction(elements: &[Airfoil], k: usize, dir: (f64, f64)) -> (f64, f64) {
    let e = &elements[k];
    let n = e.points.len();
    let start = Point2D::new(
        0.5 * (e.points[0].x + e.points[n - 1].x),
        0.5 * (e.points[0].y + e.points[n - 1].y),
    );
    let reach = 1e3;
    let hits = |d: (f64, f64)| {
        let end = Point2D::new(start.x + reach * d.0, start.y + reach * d.1);
        elements.iter().enumerate().any(|(ki, ei)| {
            let m = ei.points.len();
            // Own panels adjacent to the trailing edge touch the ray's origin
            let range = if ki == k { 1..m - 2 } else { 0..m - 1 };
            range
                .into_iter()
                .any(|j| segments_intersect(start, end, ei.points[j], ei.points[j + 1]))
        })
    };
    for step in 0..=16 {
        for sign in [1.0, -1.0] {
            let d = rotate(
                Point2D::new(dir.0, dir.1),
                sign * (step as f64 * 5.0).to_radians(),
            );
            if !hits((d.x, d.y)) {
                return (d.x, d.y);
            }
            if step == 0 {
                break;
            }
        }
    }
    dir
}

fn segments_intersect(p1: Point2D, p2: Point2D, q1: Point2D, q2: Point2D) -> bool {
    let cross =
        |o: Point2D, a: Point2D, b: Point2D| (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
    let (d1, d2) = (cross(q1, q2, p1), cross(q1, q2, p2));
    let (d3, d4) = (cross(p1, p2, q1), cross(p1, p2, q2));
    d1 * d2 < 0.0 && d3 * d4 < 0.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::panel::PanelSolver;

    fn naca(code: &str, n: usize) -> Vec<Point2D> {
        Airfoil::from_naca(code, n).unwrap().points
    }

    fn transform(pts: &[Point2D], scale: f64, angle_deg: f64, dx: f64, dy: f64) -> Vec<Point2D> {
        pts.iter()
            .map(|&p| {
                let q = rotate(
                    Point2D::new(p.x * scale, p.y * scale),
                    -angle_deg.to_radians(),
                );
                Point2D::new(q.x + dx, q.y + dy)
            })
            .collect()
    }

    #[test]
    fn single_element_matches_panel_solver() {
        let foil = Airfoil::from_naca("2412", 160).unwrap();
        let single = PanelSolver::new(foil.clone())
            .unwrap()
            .solve_alpha(4.0, 0.0);
        let mut multi = MultiAirfoil::from_contours("2412", vec![foil.points.clone()]).unwrap();
        multi.ref_chord = 1.0;
        multi.moment_ref = Point2D::new(0.25, 0.0);
        let sol = MultiPanelSolver::new(multi).unwrap().solve_alpha(4.0, 0.0);
        assert!(
            (sol.cl - single.cl).abs() < 1e-10,
            "{} vs {}",
            sol.cl,
            single.cl
        );
        assert!((sol.cm - single.cm_c4).abs() < 1e-10);
        let dg = sol.elements[0]
            .gamma
            .iter()
            .zip(&single.gamma)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        assert!(dg < 1e-10, "max gamma difference {dg}");
    }

    #[test]
    fn distant_elements_decouple() {
        let a = naca("0012", 160);
        let b = transform(&a, 1.0, 0.0, 0.0, 200.0);
        let single = PanelSolver::new(Airfoil::from_naca("0012", 160).unwrap())
            .unwrap()
            .solve_alpha(5.0, 0.0);
        let mut multi = MultiAirfoil::from_contours("two", vec![a, b]).unwrap();
        multi.ref_chord = 1.0;
        let sol = MultiPanelSolver::new(multi).unwrap().solve_alpha(5.0, 0.0);
        for e in &sol.elements {
            assert!(
                (e.cl - single.cl).abs() < 0.01 * single.cl,
                "{} vs {}",
                e.cl,
                single.cl
            );
        }
    }

    #[test]
    fn slotted_flap_raises_lift_and_lift_is_consistent() {
        let main = naca("2412", 200);
        let flap = transform(&naca("0012", 120), 0.3, 25.0, 0.95, -0.04);
        let multi = MultiAirfoil::from_contours("main+flap", vec![main, flap]).unwrap();
        let solver = MultiPanelSolver::new(multi.repanel(240).unwrap()).unwrap();
        let sol = solver.solve_alpha(4.0, 0.0);
        assert!(sol.cl > 1.6, "Cl {}", sol.cl);
        // Pressure integration and Kutta-Joukowski agree on a closed configuration
        assert!(
            (sol.cl - sol.cl_circulation).abs() < 0.01 * sol.cl,
            "{} vs {}",
            sol.cl,
            sol.cl_circulation
        );
        // Main element sees the flap's circulation: more lift than alone at the same alpha
        let alone = PanelSolver::new(Airfoil::from_naca("2412", 200).unwrap())
            .unwrap()
            .solve_alpha(4.0, 0.0);
        assert!(sol.elements[0].cl > alone.cl / multi.ref_chord + 0.2);
    }
}
