// SPDX-License-Identifier: MIT OR Apache-2.0

//! Closing the recessed cove of a main element or slat. Behind the sharp lip of a cove the air is
//! separated and nearly at rest; an integral boundary layer attached to the wall cannot follow
//! it. The fairing replaces the recess by an assumed dividing streamline from the lip to a point
//! on the wall where the flow reattaches, the "effective cove" of the multi-element program of
//! NASA CR-2833. Where the flow reattaches is an input, not a result.

use crate::airfoil::{Airfoil, Point2D};
use crate::error::{FoilError, Result};
use crate::multi::MultiAirfoil;

/// Angle [deg] between the wall and the line from lip to trailing edge from which a hollow of
/// the lower side counts as a cove. The hollow of a rear-loaded section stays far below it.
const COVE_ANGLE: f64 = 45.0;

/// Distance of the control point of the fairing from the reattachment point, along the wall
/// tangent [share of the distance lip to reattachment]. Same shape as the fairing of the flap
/// benchmark (`tests/data/multi/flaps`).
const TANGENT_SHARE: f64 = 0.3;

/// Length of the rounding of the lip on each side [share of the length of the cove].
const LIP_ROUNDING: f64 = 0.03;

/// Points on the fairing and on the rounding of the lip.
const FAIRING_POINTS: usize = 16;
const ROUNDING_POINTS: usize = 6;

impl Airfoil {
    /// Contour with the recessed cove of its lower side closed by a smooth fairing (see the
    /// module text): a parabola from the lip to the wall at the share `reattachment` (0 to 1)
    /// of the distance from the lip to the trailing edge, tangent to the wall there, with the
    /// lip rounded. `None` if the lower side has no cove. The contour must run from the upper
    /// trailing edge over the leading edge to the lower trailing edge.
    pub fn with_closed_cove(&self, reattachment: f64) -> Result<Option<Self>> {
        if !(reattachment > 0.0 && reattachment < 1.0) {
            return Err(FoilError::Geometry(format!(
                "reattachment of the cove flow at {reattachment} (allowed: between 0 and 1)"
            )));
        }
        let pts = &self.points;
        let Some(lip) = cove_lip(pts) else {
            return Ok(None);
        };
        let (l, te) = (pts[lip], pts[pts.len() - 1]);
        let length = l.dist(te);
        // Distance along the line from the lip to the trailing edge, as share of its length
        let along =
            |p: Point2D| ((p.x - l.x) * (te.x - l.x) + (p.y - l.y) * (te.y - l.y)) / length.powi(2);
        // Last crossing: on the wall behind the recess, not on its front
        let k = (lip + 1..pts.len() - 1)
            .rev()
            .find(|&k| along(pts[k]) < reattachment)
            .filter(|&k| k > lip + 1)
            .ok_or_else(|| {
                FoilError::Geometry("no wall of the cove at the reattachment point".into())
            })?;
        let (a, b) = (pts[k], pts[k + 1]);
        let touch = lerp(a, b, (reattachment - along(a)) / (along(b) - along(a)));
        let reach = TANGENT_SHARE * l.dist(touch) / a.dist(b);
        let control = Point2D::new(touch.x - reach * (b.x - a.x), touch.y - reach * (b.y - a.y));
        let fairing = |t: f64| parabola(l, control, touch, t);
        // The lip is the control point of its rounding
        let rounding = LIP_ROUNDING * length;
        let ahead = (0..lip)
            .rev()
            .find(|&i| pts[i].dist(l) > rounding)
            .unwrap_or(0);
        let (c, d) = (pts[ahead], pts[ahead + 1]);
        let start = if ahead + 1 == lip {
            lerp(l, c, rounding / l.dist(c))
        } else {
            lerp(c, d, 0.5)
        };
        let t_end = (0.5 * rounding / l.dist(control)).min(0.5);
        let end = fairing(t_end);

        let mut out = pts[..=ahead].to_vec();
        out.push(start);
        for i in 1..=ROUNDING_POINTS {
            let t = i as f64 / (ROUNDING_POINTS + 1) as f64;
            out.push(parabola(start, l, end, t));
        }
        for i in 0..=FAIRING_POINTS {
            let t = t_end + (1.0 - t_end) * i as f64 / FAIRING_POINTS as f64;
            out.push(fairing(t));
        }
        out.extend(pts[k + 1..].iter().filter(|p| p.dist(touch) > 1e-9));
        Ok(Some(Airfoil::from_points_unchecked(
            self.name.clone(),
            out,
        )?))
    }
}

impl MultiAirfoil {
    /// All elements with their recessed coves closed (`Airfoil::with_closed_cove`); elements
    /// without a cove stay as they are. Call it before repaneling.
    pub fn with_closed_coves(&self, reattachment: f64) -> Result<Self> {
        let mut out = self.clone();
        for e in &mut out.elements {
            if let Some(closed) = e.with_closed_cove(reattachment)? {
                *e = closed;
            }
        }
        Ok(out)
    }
}

/// Index of the cove lip: the first point behind the leading edge from which the wall leaves the
/// direction to the trailing edge by more than `COVE_ANGLE` into the element.
fn cove_lip(pts: &[Point2D]) -> Option<usize> {
    let n = pts.len();
    let te = pts[n - 1];
    let le = (0..n).max_by(|&a, &b| pts[a].dist(te).total_cmp(&pts[b].dist(te)))?;
    // Behind the nose, where the contour itself turns by large angles
    let chord = pts[le].dist(te);
    (le..n - 2).find(|&i| {
        let (p, q) = (pts[i], pts[i + 1]);
        let (dx, dy) = (te.x - p.x, te.y - p.y);
        let (ex, ey) = (q.x - p.x, q.y - p.y);
        // The contour runs counter-clockwise: the element lies to the left
        let angle = (dx * ey - dy * ex).atan2(dx * ex + dy * ey);
        p.dist(pts[le]) > 0.1 * chord && angle > COVE_ANGLE.to_radians()
    })
}

fn lerp(a: Point2D, b: Point2D, f: f64) -> Point2D {
    Point2D::new(a.x + f * (b.x - a.x), a.y + f * (b.y - a.y))
}

/// Quadratic Bezier curve from `a` to `b` with the control point `c`.
fn parabola(a: Point2D, c: Point2D, b: Point2D, t: f64) -> Point2D {
    lerp(lerp(a, c, t), lerp(c, b, t), t)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The closed cove of the benchmark flap follows the fairing made with the geometry
    /// generator (reattachment at the same place) and leaves the rest of the contour alone.
    #[test]
    fn closes_the_cove_like_the_generated_fairing() {
        for (file, reattachment) in [
            ("nlf_fowler25", 0.5),
            ("nlf_fowler30", 0.36),
            ("naca4415_fowler30", 0.45),
        ] {
            let geo =
                MultiAirfoil::from_file(format!("tests/data/multi/flaps/{file}.dat")).unwrap();
            let closed = geo.elements[1]
                .with_closed_cove(reattachment)
                .unwrap()
                .unwrap();
            let target = &geo.elements[0].points;
            let distance = |p: &Point2D| {
                target
                    .windows(2)
                    .map(|w| {
                        let (ex, ey) = (w[1].x - w[0].x, w[1].y - w[0].y);
                        let f = ((p.x - w[0].x) * ex + (p.y - w[0].y) * ey) / (ex * ex + ey * ey);
                        p.dist(lerp(w[0], w[1], f.clamp(0.0, 1.0)))
                    })
                    .fold(f64::INFINITY, f64::min)
            };
            let largest = closed.points.iter().map(distance).fold(0.0, f64::max);
            assert!(largest < 0.005, "{file}: {largest}");
            // No flap in a cove: nothing to close
            assert!(geo.elements[2].with_closed_cove(0.5).unwrap().is_none());
        }
    }

    #[test]
    fn sections_without_cove_stay_unchanged() {
        for name in ["gaw1", "nlf1-0215f", "gu25-5-11-8", "fx63137"] {
            let a = Airfoil::from_dat_file(format!("tests/data/airfoils/{name}.dat")).unwrap();
            assert!(a.with_closed_cove(0.5).unwrap().is_none(), "{name}");
            assert!(a.with_closed_cove(0.0).is_err());
        }
    }
}
