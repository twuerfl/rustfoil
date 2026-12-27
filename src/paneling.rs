// SPDX-License-Identifier: MIT OR Apache-2.0

//! Paneling of multi-element sections by local criteria: turning of the contour per panel,
//! corners, distance to the neighbouring element, smooth growth of neighbouring panels. Also the
//! checks and repairs of contours that such a paneling needs.
//!
//! Every criterion gives an allowed length along the contour; the smallest one, limited in its
//! growth, is the length function `h(s)`. All panels are `f h(s)` long with one factor `f` for
//! the whole section, chosen for a panel count, so panelings of different counts are members of
//! one family and their results can be extrapolated.

use crate::airfoil::{Airfoil, ParametricSpline, Point2D};
use crate::error::{FoilError, Result};
use crate::multi::{MultiAirfoil, MultiPanelSolver, segments_intersect};
use serde::{Deserialize, Serialize};
use std::fmt;

/// Criteria of the panel length. Lengths are shares of the chord of the element.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PanelCriteria {
    /// Turning of the contour over one panel [deg].
    pub turn_deg: f64,
    /// Longest panel.
    pub longest: f64,
    /// Panels at the trailing edge. Much shorter ones than the boundary layer is thick make the
    /// viscous coupling unstable.
    pub trailing_edge: f64,
    /// Panels at a corner of the contour.
    pub corner: f64,
    /// Panel length as share of the distance to the neighbouring element.
    pub gap_share: f64,
    /// Largest change of the panel length per length of contour.
    pub growth: f64,
}

impl Default for PanelCriteria {
    fn default() -> Self {
        Self {
            turn_deg: 6.0,
            longest: 0.02,
            trailing_edge: 0.006,
            corner: 0.002,
            gap_share: 0.5,
            growth: 0.15,
        }
    }
}

/// A corner: the contour turns at one point by more than this [deg], ...
const CORNER_TURN: f64 = 40.0;
/// ... and by more than this many times the turning at either neighbour (a coarsely described
/// nose turns by similar angles at several points).
const CORNER_CONTRAST: f64 = 2.5;

/// Longest blunt base that is recognized in a closed contour [chords of the element].
const LONGEST_BASE: f64 = 0.05;

/// Samples of the length function per contour.
const SAMPLES: usize = 4000;

/// Fewest panels between two corners.
const MIN_PANELS: usize = 3;

/// Shortest panel that the distance to another element demands [chords of the element]. Contours
/// that touch or cross would otherwise ask for infinitely many panels.
const SHORTEST_BY_GAP: f64 = 1e-4;

/// Turning at one point, against both neighbours, from which it counts as a kink [deg].
const KINK_TURN: f64 = 1.0;

/// Fault of a contour found by `MultiAirfoil::check_contours`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum ContourFault {
    /// Two consecutive points closer than 1e-6 chords.
    DuplicatePoint,
    /// The contour crosses itself.
    SelfIntersection,
    /// Contours of two elements cross.
    ElementsIntersect { other: usize },
    /// Corner (not the trailing edge); turning angle [deg], positive for a convex one.
    Corner { turn_deg: f64 },
    /// Direction reverses at one point against both neighbours, as from rounded coordinates.
    Kink { turn_deg: f64 },
}

/// A contour fault and its place.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ContourFinding {
    pub element: usize,
    pub at: Point2D,
    pub fault: ContourFault,
}

impl fmt::Display for ContourFinding {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "element {}, ({:.4}, {:.4}): ",
            self.element, self.at.x, self.at.y
        )?;
        match self.fault {
            ContourFault::DuplicatePoint => write!(f, "duplicate point"),
            ContourFault::SelfIntersection => write!(f, "contour crosses itself"),
            ContourFault::ElementsIntersect { other } => write!(f, "crosses element {other}"),
            ContourFault::Corner { turn_deg } => write!(f, "corner, turns by {turn_deg:.0} deg"),
            ContourFault::Kink { turn_deg } => write!(f, "kink of {turn_deg:.1} deg"),
        }
    }
}

/// Turning angle of the contour at `b` [deg], positive to the left.
fn turn(a: Point2D, b: Point2D, c: Point2D) -> f64 {
    let (u, v) = ((b.x - a.x, b.y - a.y), (c.x - b.x, c.y - b.y));
    (u.0 * v.1 - u.1 * v.0)
        .atan2(u.0 * v.0 + u.1 * v.1)
        .to_degrees()
}

fn turns(pts: &[Point2D]) -> Vec<f64> {
    let mut out = vec![0.0; pts.len()];
    for i in 1..pts.len() - 1 {
        out[i] = turn(pts[i - 1], pts[i], pts[i + 1]);
    }
    out
}

/// Interior points at which the contour has a corner.
fn corners(pts: &[Point2D]) -> Vec<usize> {
    let t = turns(pts);
    (1..pts.len() - 1)
        .filter(|&i| {
            t[i].abs() > CORNER_TURN
                && t[i].abs() > CORNER_CONTRAST * t[i - 1].abs().max(t[i + 1].abs())
        })
        .collect()
}

/// Largest distance of a point from the trailing edge.
fn chord(pts: &[Point2D]) -> f64 {
    pts.iter().map(|p| p.dist(pts[0])).fold(0.0, f64::max)
}

/// A closed contour that includes a blunt base: without the base, i.e. from its upper to its
/// lower corner. Left closed, one base corner would be the trailing edge with the Kutta
/// condition and the flow would turn around the other one. Other contours stay as they are.
pub(crate) fn open_blunt_base(pts: &mut Vec<Point2D>) {
    let n = pts.len();
    if n < 14 || pts[0].dist(pts[n - 1]) > 1e-9 {
        return;
    }
    let longest = LONGEST_BASE * chord(pts);
    let closing = turn(pts[n - 2], pts[0], pts[1]).abs();
    let is_base = |other: f64, length: f64| {
        (30.0..=150.0).contains(&closing) && other > 45.0 && length < longest
    };
    let last = turn(pts[n - 3], pts[n - 2], pts[n - 1]);
    let first = turn(pts[0], pts[1], pts[2]);
    if last >= first && is_base(last, pts[n - 2].dist(pts[n - 1])) {
        pts.pop();
    } else if is_base(first, pts[0].dist(pts[1])) {
        pts.remove(0);
    }
}

/// Distance of `p` from the polyline `pts`.
fn distance(p: Point2D, pts: &[Point2D]) -> f64 {
    pts.windows(2)
        .map(|w| {
            let (ex, ey) = (w[1].x - w[0].x, w[1].y - w[0].y);
            let l2 = (ex * ex + ey * ey).max(1e-300);
            let f = (((p.x - w[0].x) * ex + (p.y - w[0].y) * ey) / l2).clamp(0.0, 1.0);
            (p.x - w[0].x - f * ex).hypot(p.y - w[0].y - f * ey)
        })
        .fold(f64::INFINITY, f64::min)
}

/// Smooth part of a contour between two corners (or ends) with the count of panels of length
/// `h` up to each sample.
struct Piece {
    spline: ParametricSpline,
    s: Vec<f64>,
    count: Vec<f64>,
}

impl Piece {
    fn total(&self) -> f64 {
        self.count[self.count.len() - 1]
    }

    /// `n` + 1 nodes with equal shares of the count.
    fn nodes(&self, n: usize) -> Vec<Point2D> {
        let mut k = 0;
        (0..=n)
            .map(|i| {
                let c = self.total() * i as f64 / n as f64;
                while k + 2 < self.count.len() && self.count[k + 1] < c {
                    k += 1;
                }
                let f = (c - self.count[k]) / (self.count[k + 1] - self.count[k]);
                self.spline
                    .eval(self.s[k] + f.clamp(0.0, 1.0) * (self.s[k + 1] - self.s[k]))
            })
            .collect()
    }
}

/// Pieces of the contour `e` with the length function of the criteria.
fn pieces(e: &Airfoil, others: &[&[Point2D]], criteria: &PanelCriteria) -> Vec<Piece> {
    let pts = &e.points;
    let chord = chord(pts);
    let mut ends = vec![0];
    ends.extend(corners(pts));
    ends.push(pts.len() - 1);
    let length = e.s[e.s.len() - 1];
    // Samples of all pieces in one row, so that the growth limit reaches across the corners
    let mut splines = Vec::new();
    let mut s = Vec::new();
    let mut h = Vec::new();
    let mut ranges = Vec::new();
    for w in ends.windows(2) {
        let spline = ParametricSpline::new(&pts[w[0]..=w[1]]);
        let m = ((SAMPLES as f64 * spline.s_max / length) as usize).max(50);
        let local: Vec<f64> = (0..=m)
            .map(|i| spline.s_max * i as f64 / m as f64)
            .collect();
        let p: Vec<Point2D> = local.iter().map(|&s| spline.eval(s)).collect();
        // Contour direction, continuous along the piece
        let t = turns(&p);
        let mut direction = vec![0.0; m + 1];
        for i in 1..=m {
            direction[i] = direction[i - 1] + t[i];
        }
        let step = spline.s_max / m as f64;
        let widest = (criteria.longest * chord / step).ceil() as usize;
        for (i, &at) in p.iter().enumerate() {
            // Shortest centred interval that turns by the allowed angle
            let (mut a, mut b) = (i, i);
            while b - a < widest && (direction[b] - direction[a]).abs() < criteria.turn_deg {
                if a == 0 && b == m {
                    break;
                }
                a = a.saturating_sub(1);
                b = (b + 1).min(m);
            }
            let turned = (direction[b] - direction[a]).abs();
            let by_turn = if turned >= criteria.turn_deg {
                (b - a) as f64 * step * criteria.turn_deg / turned
            } else {
                f64::INFINITY
            };
            let gap = others
                .iter()
                .map(|o| distance(at, o))
                .fold(f64::INFINITY, f64::min);
            h.push(
                by_turn
                    .min(criteria.longest * chord)
                    .min((criteria.gap_share * gap).max(SHORTEST_BY_GAP * chord)),
            );
        }
        let offset = e.s[w[0]];
        ranges.push((s.len(), s.len() + m));
        s.extend(local.iter().map(|x| offset + x));
        splines.push(spline);
    }
    let last = h.len() - 1;
    for &(a, b) in &ranges {
        for (i, end) in [(a, 0), (b, last)] {
            let at_end = if i == end {
                criteria.trailing_edge
            } else {
                criteria.corner
            };
            h[i] = h[i].min(at_end * chord);
        }
    }
    for i in 1..h.len() {
        h[i] = h[i].min(h[i - 1] + criteria.growth * (s[i] - s[i - 1]).max(0.0));
    }
    for i in (0..last).rev() {
        h[i] = h[i].min(h[i + 1] + criteria.growth * (s[i + 1] - s[i]).max(0.0));
    }
    splines
        .into_iter()
        .zip(ranges)
        .map(|(spline, (a, b))| {
            let local: Vec<f64> = s[a..=b].iter().map(|x| x - s[a]).collect();
            let mut count = vec![0.0; b - a + 1];
            for i in 1..count.len() {
                count[i] = count[i - 1]
                    + 0.5 * (local[i] - local[i - 1]) * (1.0 / h[a + i] + 1.0 / h[a + i - 1]);
            }
            Piece {
                spline,
                s: local,
                count,
            }
        })
        .collect()
}

/// Whole numbers in proportion to `shares` with the sum `total`, at least `MIN_PANELS` each
/// (largest remainders).
fn apportion(shares: &[f64], total: usize) -> Vec<usize> {
    let factor = total as f64 / shares.iter().sum::<f64>();
    let mut n: Vec<usize> = shares
        .iter()
        .map(|x| ((x * factor) as usize).max(MIN_PANELS))
        .collect();
    // The least number per piece can exceed the total: taken from the longest pieces
    while n.iter().sum::<usize>() > total {
        match n.iter_mut().max() {
            Some(most) if *most > MIN_PANELS => *most -= 1,
            _ => break,
        }
    }
    let mut order: Vec<usize> = (0..n.len()).collect();
    order.sort_by(|&a, &b| {
        let rest = |i: usize| shares[i] * factor - n[i] as f64;
        rest(b).total_cmp(&rest(a)).then(a.cmp(&b))
    });
    let missing = total.saturating_sub(n.iter().sum());
    for &i in order.iter().cycle().take(missing) {
        n[i] += 1;
    }
    n
}

/// Paneling reached by `MultiAirfoil::repanel_to_accuracy`.
#[derive(Debug, Clone)]
pub struct AccuratePaneling {
    pub geometry: MultiAirfoil,
    /// Panels of all elements.
    pub panels: usize,
    /// Largest change of the lift coefficient against 0.7 times as many panels; for an error of
    /// second order that is also the estimate of the remaining error.
    pub change: f64,
    /// Whether `change` is within the tolerance.
    pub reached: bool,
}

impl MultiAirfoil {
    /// Repanel all elements with `n_total` panels together by local criteria (see the module
    /// text). Corners stay nodes. The result depends on the contours, `n_total` and the
    /// criteria only.
    pub fn repanel_adapted(&self, n_total: usize, criteria: &PanelCriteria) -> Result<Self> {
        let positive = [
            criteria.turn_deg,
            criteria.longest,
            criteria.trailing_edge,
            criteria.corner,
            criteria.gap_share,
            criteria.growth,
        ];
        if !positive.iter().all(|c| c.is_finite() && *c > 0.0) {
            return Err(FoilError::Geometry(
                "criteria of the paneling must be positive".into(),
            ));
        }
        let all: Vec<Vec<Piece>> = self
            .elements
            .iter()
            .enumerate()
            .map(|(k, e)| {
                let others: Vec<&[Point2D]> = self
                    .elements
                    .iter()
                    .enumerate()
                    .filter(|(o, _)| *o != k)
                    .map(|(_, o)| o.points.as_slice())
                    .collect();
                pieces(e, &others, criteria)
            })
            .collect();
        let shares: Vec<f64> = all.iter().flatten().map(Piece::total).collect();
        if n_total < 40 * self.elements.len() {
            return Err(FoilError::Geometry(format!(
                "{n_total} panels for {} elements (at least 40 each)",
                self.elements.len()
            )));
        }
        let mut counts = apportion(&shares, n_total).into_iter();
        let mut out = self.clone();
        for (e, pieces) in out.elements.iter_mut().zip(&all) {
            let mut pts: Vec<Point2D> = Vec::new();
            for (piece, n) in pieces.iter().zip(&mut counts) {
                pts.pop();
                pts.extend(piece.nodes(n));
            }
            *e = Airfoil::from_points_unchecked(e.name.clone(), pts)?;
        }
        Ok(out)
    }

    /// Repanel by local criteria with as many panels as the inviscid lift of every element needs
    /// to change by at most `tolerance` at the incidences `alphas` [deg] when the count grows by
    /// the square root of two, from 40 panels per element up to `most` panels.
    pub fn repanel_to_accuracy(
        &self,
        tolerance: f64,
        alphas: &[f64],
        most: usize,
        criteria: &PanelCriteria,
    ) -> Result<AccuratePaneling> {
        let lift = |g: &Self| -> Result<Vec<f64>> {
            let solver = MultiPanelSolver::new(g.clone())?;
            Ok(alphas
                .iter()
                .flat_map(|&a| solver.solve_alpha(a, 0.0).elements)
                .map(|e| e.cl)
                .collect())
        };
        let first = 40 * self.elements.len();
        let mut geometry = self.repanel_adapted(first, criteria)?;
        let mut before = lift(&geometry)?;
        let (mut panels, mut change) = (first, f64::INFINITY);
        for step in 1.. {
            let n = (first as f64 * 2.0_f64.powf(0.5 * step as f64)).round() as usize;
            if n > most {
                break;
            }
            geometry = self.repanel_adapted(n, criteria)?;
            let now = lift(&geometry)?;
            change = now
                .iter()
                .zip(&before)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max);
            (panels, before) = (n, now);
            if change <= tolerance {
                break;
            }
        }
        Ok(AccuratePaneling {
            geometry,
            panels,
            change,
            reached: change <= tolerance,
        })
    }

    /// Faults of the contours that disturb the flow solution: duplicate points, crossings,
    /// corners and kinks. Nothing is changed.
    pub fn check_contours(&self) -> Vec<ContourFinding> {
        let mut out = Vec::new();
        for (element, e) in self.elements.iter().enumerate() {
            let pts = &e.points;
            let n = pts.len();
            let chord = chord(pts);
            let mut add = |at: Point2D, fault| out.push(ContourFinding { element, at, fault });
            for w in pts.windows(2) {
                if w[0].dist(w[1]) < 1e-6 * chord {
                    add(w[0], ContourFault::DuplicatePoint);
                }
            }
            for i in 0..n - 1 {
                for j in i + 2..n - 1 {
                    // First and last panel may meet at the trailing edge
                    if (i, j) != (0, n - 2)
                        && segments_intersect(pts[i], pts[i + 1], pts[j], pts[j + 1])
                    {
                        add(pts[i], ContourFault::SelfIntersection);
                    }
                }
            }
            for (other, o) in self.elements.iter().enumerate().skip(element + 1) {
                for w in pts.windows(2) {
                    if o.points
                        .windows(2)
                        .any(|v| segments_intersect(w[0], w[1], v[0], v[1]))
                    {
                        add(w[0], ContourFault::ElementsIntersect { other });
                    }
                }
            }
            let t = turns(pts);
            for i in corners(pts) {
                add(pts[i], ContourFault::Corner { turn_deg: t[i] });
            }
            for i in 2..n - 2 {
                let against = |k: usize| t[k] * t[i] < 0.0 && t[k].abs() > 0.3 * t[i].abs();
                if t[i].abs() > KINK_TURN && against(i - 1) && against(i + 1) {
                    add(pts[i], ContourFault::Kink { turn_deg: t[i] });
                }
            }
        }
        out
    }

    /// Replace every corner except the trailing edges by an arc of `radius` (in the units of the
    /// coordinates; shorter where the contour next to the corner is too short for it).
    pub fn with_rounded_corners(&self, radius: f64) -> Result<Self> {
        if !(radius.is_finite() && radius > 0.0) {
            return Err(FoilError::Geometry(format!("corner radius {radius}")));
        }
        let mut out = self.clone();
        for e in &mut out.elements {
            let pts = &e.points;
            let t = turns(pts);
            let at = corners(pts);
            let mut new = vec![pts[0]];
            let mut from = 0.0;
            for (k, &i) in at.iter().enumerate() {
                let before = if k == 0 { 0.0 } else { e.s[at[k - 1]] };
                let after = at.get(k + 1).map_or(e.s[pts.len() - 1], |&j| e.s[j]);
                let half = 0.5 * t[i].abs().to_radians();
                let reach = (radius * half.tan())
                    .min(0.4 * (e.s[i] - before))
                    .min(0.4 * (after - e.s[i]));
                let (sa, sb) = (e.s[i] - reach, e.s[i] + reach);
                let (a, b) = (on_polyline(e, sa), on_polyline(e, sb));
                new.extend(between(e, from, sa));
                // Rational quadratic curve: a circular arc between straight sides
                let m = (t[i].abs() / 8.0).ceil() as usize;
                for j in 0..=m {
                    let u = j as f64 / m as f64;
                    let (wa, wc, wb) = (
                        (1.0 - u) * (1.0 - u),
                        2.0 * u * (1.0 - u) * half.cos(),
                        u * u,
                    );
                    let w = wa + wc + wb;
                    new.push(Point2D::new(
                        (wa * a.x + wc * pts[i].x + wb * b.x) / w,
                        (wa * a.y + wc * pts[i].y + wb * b.y) / w,
                    ));
                }
                from = sb;
            }
            new.extend(between(e, from, e.s[pts.len() - 1]));
            new.push(pts[pts.len() - 1]);
            *e = Airfoil::from_points_unchecked(e.name.clone(), new)?;
        }
        Ok(out)
    }
}

impl Airfoil {
    /// Contour whose rear part is at least `thickness` thick: the lower side is moved away from
    /// the upper one where they are closer than twice that, with a smooth transition. For the
    /// shroud over a retracted flap, whose sides otherwise meet or cross ahead of its end. The
    /// trailing edge becomes blunt; the upper side does not change.
    pub fn with_thick_trailing_edge(&self, thickness: f64) -> Result<Self> {
        if !(thickness.is_finite() && thickness > 0.0) {
            return Err(FoilError::Geometry(format!(
                "trailing-edge thickness {thickness}"
            )));
        }
        let pts = &self.points;
        let te = pts[0];
        let le = (0..pts.len())
            .max_by(|&a, &b| pts[a].dist(te).total_cmp(&pts[b].dist(te)))
            .unwrap_or(0);
        let mut new = pts.clone();
        for i in (le + 1..pts.len()).rev() {
            let (d, foot, inward) = below(pts[i], &pts[..=le]);
            if d >= 2.0 * thickness {
                break;
            }
            let t = thickness + d.max(0.0).powi(2) / (4.0 * thickness);
            new[i] = Point2D::new(foot.x + t * inward.0, foot.y + t * inward.1);
        }
        let mut out = Airfoil::from_points_unchecked(self.name.clone(), new)?;
        out.flap = self.flap;
        Ok(out)
    }
}

/// Signed distance of `p` from the upper side `upper` (positive inside the section), the nearest
/// point there and the inward normal.
fn below(p: Point2D, upper: &[Point2D]) -> (f64, Point2D, (f64, f64)) {
    let mut best = (f64::INFINITY, p, (0.0, 0.0));
    for w in upper.windows(2) {
        let (ex, ey) = (w[1].x - w[0].x, w[1].y - w[0].y);
        let l = ex.hypot(ey).max(1e-300);
        let f = (((p.x - w[0].x) * ex + (p.y - w[0].y) * ey) / (l * l)).clamp(0.0, 1.0);
        let foot = Point2D::new(w[0].x + f * ex, w[0].y + f * ey);
        // Counter-clockwise contour: the section lies to the left
        let normal = (-ey / l, ex / l);
        let d = p.dist(foot);
        if d < best.0 {
            best = (d, foot, normal);
        }
    }
    let (d, foot, n) = best;
    let inside = (p.x - foot.x) * n.0 + (p.y - foot.y) * n.1 >= 0.0;
    (if inside { d } else { -d }, foot, n)
}

/// Point of the contour polygon at the arc length `s`.
fn on_polyline(e: &Airfoil, s: f64) -> Point2D {
    let k = e.s.partition_point(|&x| x <= s).clamp(1, e.s.len() - 1);
    let f = (s - e.s[k - 1]) / (e.s[k] - e.s[k - 1]);
    let (a, b) = (e.points[k - 1], e.points[k]);
    Point2D::new(a.x + f * (b.x - a.x), a.y + f * (b.y - a.y))
}

/// Contour points strictly between two arc lengths.
fn between(e: &Airfoil, a: f64, b: f64) -> impl Iterator<Item = Point2D> + '_ {
    e.points
        .iter()
        .zip(&e.s)
        .filter(move |&(_, &s)| s > a + 1e-9 && s < b - 1e-9)
        .map(|(&p, _)| p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn apportion_keeps_the_total_and_the_least_number() {
        for (shares, total) in [
            (vec![100.0, 0.1, 0.1, 0.1], 40),
            (vec![3.0, 5.0, 8.0], 41),
            (vec![1.0; 7], 40),
        ] {
            let n = apportion(&shares, total);
            assert_eq!(n.iter().sum::<usize>(), total, "{n:?}");
            assert!(n.iter().all(|&k| k >= MIN_PANELS));
        }
    }

    /// Contours that touch in a point do not ask for infinitely many panels there.
    #[test]
    fn touching_contours_get_finite_panels() {
        let wedge = |x: f64| -> Vec<Point2D> {
            (0..=60)
                .map(|i| {
                    let t = std::f64::consts::TAU * i as f64 / 60.0;
                    let c = 0.5 * (1.0 + t.cos());
                    Point2D::new(x + c, 0.1 * t.sin() * (1.0 - c).sqrt())
                })
                .collect()
        };
        let g = MultiAirfoil::from_contours("touching", vec![wedge(0.0), wedge(1.0)]).unwrap();
        let touch = g.elements[0].points[0];
        assert!(distance(touch, &g.elements[1].points) < 1e-12);
        let p = g.repanel_adapted(200, &PanelCriteria::default()).unwrap();
        for e in &p.elements {
            assert!(e.points.len() > 40);
            for w in e.points.windows(2) {
                assert!(w[0].dist(w[1]).is_finite() && w[0].dist(w[1]) > 0.0);
            }
        }
    }
}
