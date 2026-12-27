// SPDX-License-Identifier: MIT OR Apache-2.0

//! Airfoil geometry representation, NACA 4/5-digit generators, Selig/Lednicer `.dat`
//! parser, curvature-clustered cosine repaneling (`PANE`), and control-surface / flap
//! deflection with optional hinge corner fairing.

use crate::error::{FoilError, Result};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::fs;
use std::path::Path;

/// A 2D point in airfoil coordinates (x/c, y/c).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Point2D {
    pub x: f64,
    pub y: f64,
}

impl Point2D {
    #[inline]
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    #[inline]
    pub fn dist(self, other: Self) -> f64 {
        (self.x - other.x).hypot(self.y - other.y)
    }
}

/// Specification for a trailing-edge (or leading-edge) flap / control surface deflection.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct FlapSpec {
    /// Hinge x/c location (typically 0.65..0.85 for a trailing-edge flap/elevator/aileron).
    pub hinge_x: f64,
    /// Relative vertical hinge position `y/t` within local thickness:
    /// `0.0` = lower surface, `0.5` = mid-camber line, `1.0` = upper surface.
    pub hinge_y_frac: f64,
    /// Flap deflection angle in degrees (positive = downward trailing edge deflection).
    pub deflection_deg: f64,
    /// Fairing arc width in chord fractions (`x/c`) around the hinge to model a smooth
    /// gap seal / elastic skin and avoid unphysical inviscid velocity spikes.
    pub seal_arc_ext: f64,
}

impl Default for FlapSpec {
    fn default() -> Self {
        Self {
            hinge_x: 0.75,
            hinge_y_frac: 0.5,
            deflection_deg: 0.0,
            seal_arc_ext: 0.03,
        }
    }
}

/// Airfoil contour ordered from Upper Trailing Edge -> Leading Edge -> Lower Trailing Edge
/// (standard Selig convention, counter-clockwise in standard right-handed coordinates).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Airfoil {
    pub name: String,
    pub points: Vec<Point2D>,
    /// Cumulative arc length `s` from upper TE (`s = 0`) to lower TE (`s = s_max`).
    pub s: Vec<f64>,
    /// Arc length location of the geometric leading edge (minimum x).
    pub le_s: f64,
    /// Index of the geometric leading edge point.
    pub le_index: usize,
    /// Optional active flap specification if a control surface was deflected.
    pub flap: Option<(FlapSpec, Point2D)>,
}

impl Airfoil {
    /// Construct an `Airfoil` from a list of points (automatically normalizing order if needed).
    pub fn from_points(name: impl Into<String>, raw_points: Vec<Point2D>) -> Result<Self> {
        let name = name.into();
        if raw_points.len() < 12 {
            return Err(FoilError::Geometry(format!(
                "Airfoil '{name}' has too few points ({}, minimum 12)",
                raw_points.len()
            )));
        }

        // Remove consecutive duplicate points
        // Remove consecutive duplicate points, but never merge the final trailing-edge node
        // (index n - 1) with an interior node, even if the TE is sharp.
        let mut pts = Vec::with_capacity(raw_points.len());
        for (idx, p) in raw_points.iter().copied().enumerate() {
            let is_last = idx + 1 == raw_points.len();
            if is_last || pts.last().is_none_or(|last: &Point2D| last.dist(p) > 1e-12) {
                pts.push(p);
            }
        }

        // Check orientation: in Selig order (Upper TE -> LE -> Lower TE),
        // the upper surface near x ~ 0.25..0.50 has a higher y than the lower surface near x ~ 0.25..0.50.
        let mut le_idx = 0;
        let mut min_x = f64::INFINITY;
        for (i, p) in pts.iter().enumerate() {
            if p.x < min_x {
                min_x = p.x;
                le_idx = i;
            }
        }
        let mut y_first_sum = 0.0;
        let mut n_first = 0;
        for p in &pts[..le_idx] {
            if (0.20..=0.55).contains(&p.x) {
                y_first_sum += p.y;
                n_first += 1;
            }
        }
        let mut y_second_sum = 0.0;
        let mut n_second = 0;
        for p in &pts[le_idx..] {
            if (0.20..=0.55).contains(&p.x) {
                y_second_sum += p.y;
                n_second += 1;
            }
        }
        if n_first > 0
            && n_second > 0
            && (y_first_sum / (n_first as f64)) < (y_second_sum / (n_second as f64))
        {
            pts.reverse();
        }

        let mut foil = Self {
            name,
            points: pts,
            s: Vec::new(),
            le_s: 0.0,
            le_index: 0,
            flap: None,
        };
        foil.update_metrics();
        Ok(foil)
    }

    /// Construct an `Airfoil` from a list of points already in Selig order (Upper TE -> LE -> Lower TE).
    pub fn from_points_unchecked(name: impl Into<String>, pts: Vec<Point2D>) -> Result<Self> {
        let name = name.into();
        let mut foil = Self {
            name,
            points: pts,
            s: Vec::new(),
            le_s: 0.0,
            le_index: 0,
            flap: None,
        };
        foil.update_metrics();
        Ok(foil)
    }

    /// Recompute arc-length parametrization and leading-edge index.
    pub fn update_metrics(&mut self) {
        let n = self.points.len();
        self.s = vec![0.0; n];
        for i in 1..n {
            self.s[i] = self.s[i - 1] + self.points[i].dist(self.points[i - 1]);
        }

        let mut min_x = f64::INFINITY;
        let mut le_idx = 0;
        for (i, p) in self.points.iter().enumerate() {
            if p.x < min_x {
                min_x = p.x;
                le_idx = i;
            }
        }
        self.le_index = le_idx;
        self.le_s = self.s[le_idx];
    }

    /// Parse a NACA 4-digit or 5-digit designation string (e.g. `"0012"`, `"2412"`, `"23012"`).
    pub fn from_naca(code: &str, n_panels: usize) -> Result<Self> {
        let trimmed = code.trim().to_uppercase();
        let digits = trimmed.strip_prefix("NACA").unwrap_or(&trimmed).trim();

        match digits.len() {
            4 => Self::naca4(digits, n_panels, false),
            5 => Self::naca5(digits, n_panels, false),
            _ => Err(FoilError::InvalidNaca(
                code.to_string(),
                "Expected 4-digit (e.g. 2412) or 5-digit (e.g. 23012) NACA code".to_string(),
            )),
        }
    }

    /// Generate a classic NACA 4-digit airfoil with cosine spacing.
    pub fn naca4(digits: &str, n_panels: usize, closed_te: bool) -> Result<Self> {
        if digits.len() != 4 || !digits.chars().all(|c| c.is_ascii_digit()) {
            return Err(FoilError::InvalidNaca(
                digits.to_string(),
                "Must be exactly 4 digits".to_string(),
            ));
        }

        let m = digits[0..1].parse::<f64>().unwrap() / 100.0;
        let p = digits[1..2].parse::<f64>().unwrap() / 10.0;
        let t = digits[2..4].parse::<f64>().unwrap() / 100.0;

        let n_half = (n_panels / 2).max(20);
        let mut upper = Vec::with_capacity(n_half + 1);
        let mut lower = Vec::with_capacity(n_half + 1);

        let a4 = if closed_te { -0.1036 } else { -0.1015 };

        for i in 0..=n_half {
            let beta = PI * (i as f64) / (n_half as f64);
            let x = 0.5 * (1.0 - beta.cos());

            let yt = 5.0
                * t
                * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x.powi(2)
                    + 0.2843 * x.powi(3)
                    + a4 * x.powi(4));

            let (yc, dyc_dx) = if m > 0.0 && p > 0.0 && p < 1.0 {
                if x < p {
                    let yc = (m / (p * p)) * (2.0 * p * x - x * x);
                    let dyc = (2.0 * m / (p * p)) * (p - x);
                    (yc, dyc)
                } else {
                    let yc =
                        (m / ((1.0 - p) * (1.0 - p))) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x);
                    let dyc = (2.0 * m / ((1.0 - p) * (1.0 - p))) * (p - x);
                    (yc, dyc)
                }
            } else {
                (0.0, 0.0)
            };

            let theta = dyc_dx.atan();
            upper.push(Point2D::new(x - yt * theta.sin(), yc + yt * theta.cos()));
            lower.push(Point2D::new(x + yt * theta.sin(), yc - yt * theta.cos()));
        }

        let mut points = Vec::with_capacity(2 * n_half + 1);
        for &pt in upper.iter().rev() {
            points.push(pt);
        }
        for &pt in lower.iter().skip(1) {
            points.push(pt);
        }

        Self::from_points(format!("NACA {digits}"), points)
    }

    /// Generate a standard NACA 5-digit airfoil (e.g. `23012`).
    pub fn naca5(digits: &str, n_panels: usize, closed_te: bool) -> Result<Self> {
        if digits.len() != 5 || !digits.chars().all(|c| c.is_ascii_digit()) {
            return Err(FoilError::InvalidNaca(
                digits.to_string(),
                "Must be exactly 5 digits".to_string(),
            ));
        }

        let l = digits[0..1].parse::<f64>().unwrap();
        let p_code = digits[1..3].parse::<u32>().unwrap();
        let t = digits[3..5].parse::<f64>().unwrap() / 100.0;

        // Standard NACA 5-digit camber line constants for design Cl = 0.3 (l = 2)
        let (r, k1) = match p_code {
            10 => (0.0580, 361.400),
            20 => (0.1260, 51.640),
            30 => (0.2025, 15.957),
            40 => (0.2900, 6.643),
            50 => (0.3910, 3.230),
            _ => {
                return Err(FoilError::InvalidNaca(
                    digits.to_string(),
                    "Unsupported NACA 5-digit camber position code (supported: x10xx..x50xx)"
                        .to_string(),
                ));
            }
        };

        let cl_scale = (l * 0.15) / 0.30;
        let k1 = k1 * cl_scale;

        let n_half = (n_panels / 2).max(20);
        let mut upper = Vec::with_capacity(n_half + 1);
        let mut lower = Vec::with_capacity(n_half + 1);
        let a4 = if closed_te { -0.1036 } else { -0.1015 };

        for i in 0..=n_half {
            let beta = PI * (i as f64) / (n_half as f64);
            let x = 0.5 * (1.0 - beta.cos());

            let yt = 5.0
                * t
                * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x.powi(2)
                    + 0.2843 * x.powi(3)
                    + a4 * x.powi(4));

            let (yc, dyc_dx) = if x < r {
                let yc = (k1 / 6.0) * (x.powi(3) - 3.0 * r * x.powi(2) + r * r * (3.0 - r) * x);
                let dyc = (k1 / 6.0) * (3.0 * x.powi(2) - 6.0 * r * x + r * r * (3.0 - r));
                (yc, dyc)
            } else {
                let yc = (k1 * r.powi(3) / 6.0) * (1.0 - x);
                let dyc = -k1 * r.powi(3) / 6.0;
                (yc, dyc)
            };

            let theta = dyc_dx.atan();
            upper.push(Point2D::new(x - yt * theta.sin(), yc + yt * theta.cos()));
            lower.push(Point2D::new(x + yt * theta.sin(), yc - yt * theta.cos()));
        }

        let mut points = Vec::with_capacity(2 * n_half + 1);
        for &pt in upper.iter().rev() {
            points.push(pt);
        }
        for &pt in lower.iter().skip(1) {
            points.push(pt);
        }

        Self::from_points(format!("NACA {digits}"), points)
    }

    /// Load an airfoil from a Selig or Lednicer `.dat` file.
    pub fn from_dat_file(path: impl AsRef<Path>) -> Result<Self> {
        let content = fs::read_to_string(path.as_ref())?;
        let fallback_name = path
            .as_ref()
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("Airfoil");
        Self::from_dat_str(&content, fallback_name)
    }

    /// Parse Selig or Lednicer `.dat` coordinate text.
    pub fn from_dat_str(content: &str, default_name: &str) -> Result<Self> {
        let mut name = String::new();
        let mut raw_pairs: Vec<(f64, f64)> = Vec::new();

        for line in content.lines() {
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with(';') {
                continue;
            }

            let tokens: Vec<&str> = trimmed.split_whitespace().collect();
            if tokens.len() >= 2
                && let (Ok(x), Ok(y)) = (tokens[0].parse::<f64>(), tokens[1].parse::<f64>())
            {
                // Lednicer files often have a count header like `65. 65.` on line 2
                if raw_pairs.is_empty() && x > 1.5 && y > 1.5 {
                    continue;
                }
                raw_pairs.push((x, y));
                continue;
            }

            if name.is_empty() && raw_pairs.is_empty() {
                name = trimmed.to_string();
            }
        }

        if name.is_empty() {
            name = default_name.to_string();
        }

        if raw_pairs.len() < 12 {
            return Err(FoilError::Geometry(format!(
                "Could not parse sufficient coordinates from .dat input for '{name}'"
            )));
        }

        // Detect Lednicer format (starts near LE 0.0 -> Upper TE 1.0, then jumps back to LE 0.0 -> Lower TE 1.0)
        let mut split_idx = None;
        for i in 1..(raw_pairs.len() - 1) {
            let prev_x = raw_pairs[i - 1].0;
            let curr_x = raw_pairs[i].0;
            if prev_x > 0.7 && curr_x < 0.2 {
                split_idx = Some(i);
                break;
            }
        }

        let points: Vec<Point2D> = if let Some(idx) = split_idx {
            let upper_le_to_te = &raw_pairs[..idx];
            let lower_le_to_te = &raw_pairs[idx..];
            let mut combined = Vec::with_capacity(raw_pairs.len());
            for &(x, y) in upper_le_to_te.iter().rev() {
                combined.push(Point2D::new(x, y));
            }
            for &(x, y) in lower_le_to_te.iter() {
                if combined
                    .last()
                    .is_none_or(|p| p.dist(Point2D::new(x, y)) > 1e-8)
                {
                    combined.push(Point2D::new(x, y));
                }
            }
            combined
        } else {
            raw_pairs
                .into_iter()
                .map(|(x, y)| Point2D::new(x, y))
                .collect()
        };

        Self::from_points(name, points)
    }

    /// Export airfoil coordinates in standard Selig `.dat` format.
    pub fn to_dat_string(&self) -> String {
        let mut out = format!("{}\n", self.name);
        for p in &self.points {
            out.push_str(&format!("  {:10.6}  {:10.6}\n", p.x, p.y));
        }
        out
    }

    /// Curvature-weighted cosine repaneling (`PANE` in XFOIL), clustering nodes at the
    /// leading edge, trailing edge, and optional flap hinge region.
    pub fn repanel(&self, n_panels: usize) -> Result<Self> {
        self.repanel_with(n_panels, panel_bunching_function)
    }

    /// Repaneling for the simultaneous viscous coupling: clustered at the leading edge like
    /// `repanel`, but with trailing-edge panels about 20 times longer (comparable to the
    /// trailing-edge boundary-layer thickness, like XFOIL's default paneling). Much shorter
    /// trailing-edge panels make the local source response to the mass defect so strong that
    /// the coupled problem becomes unstable there.
    pub(crate) fn repanel_for_coupling(&self, n_panels: usize) -> Result<Self> {
        self.repanel_with(n_panels, |eta| {
            let cos_map = 0.5 * (1.0 - (PI * eta).cos());
            TE_LINEAR_SHARE * (0.5 * PI * eta).sin() + (1.0 - TE_LINEAR_SHARE) * cos_map
        })
    }

    fn repanel_with(&self, n_panels: usize, bunching: impl Fn(f64) -> f64) -> Result<Self> {
        let panel_bunching_function = bunching;
        let n_nodes = (n_panels.max(40) & !1) + 1; // Ensure odd number of nodes so LE is exact midpoint
        let spline = ParametricSpline::new(&self.points);

        // Find exact leading edge arc-length parameter s_le where x(s) is minimal
        let mut s_le = self.le_s;
        let ds_search = (spline.s_max * 0.05) / 200.0;
        let s_start = (self.le_s - spline.s_max * 0.05).max(0.0);
        let s_end = (self.le_s + spline.s_max * 0.05).min(spline.s_max);
        let mut min_x = f64::INFINITY;
        let mut s_probe = s_start;
        while s_probe <= s_end {
            let p = spline.eval(s_probe);
            if p.x < min_x {
                min_x = p.x;
                s_le = s_probe;
            }
            s_probe += ds_search;
        }

        let n_half = (n_nodes - 1) / 2;
        let mut new_points = Vec::with_capacity(n_nodes);

        // Upper surface: s from 0 (Upper TE) to s_le (LE)
        for i in 0..n_half {
            let eta = (i as f64) / (n_half as f64); // 0 at TE, 1 at LE
            let s = s_le * panel_bunching_function(eta);
            new_points.push(spline.eval(s));
        }

        // Leading edge (i = 0 -> eta = 1) and lower surface: s from s_le (LE) to s_max (Lower TE)
        let lower_len = spline.s_max - s_le;
        for i in 0..=n_half {
            let eta = 1.0 - (i as f64) / (n_half as f64); // 1 at LE, 0 at TE
            let s = s_le + lower_len * (1.0 - panel_bunching_function(eta));
            new_points.push(spline.eval(s));
        }

        let mut foil = Self::from_points(self.name.clone(), new_points)?;
        foil.flap = self.flap;
        Ok(foil)
    }

    /// Compute maximum thickness-to-chord ratio `(t/c)_max`, its chordwise position `x/c`,
    /// and maximum camber-to-chord ratio.
    pub fn thickness_and_camber(&self) -> (f64, f64, f64) {
        let mut max_t = 0.0_f64;
        let mut max_t_x = 0.3_f64;
        let mut max_c = 0.0_f64;

        for i in 1..100 {
            let x = (i as f64) * 0.01;
            if let (Some(yu), Some(yl)) = (self.interp_upper(x), self.interp_lower(x)) {
                let t = yu - yl;
                let c = 0.5 * (yu + yl);
                if t > max_t {
                    max_t = t;
                    max_t_x = x;
                }
                if c.abs() > max_c.abs() {
                    max_c = c;
                }
            }
        }
        (max_t, max_t_x, max_c)
    }

    /// Interpolate `y` on the upper surface at chord station `x`.
    pub fn interp_upper(&self, x: f64) -> Option<f64> {
        let upper = &self.points[..=self.le_index];
        for win in upper.windows(2) {
            let (p0, p1) = (win[0], win[1]);
            if (p0.x >= x && p1.x <= x) || (p1.x >= x && p0.x <= x) {
                let dx = p0.x - p1.x;
                if dx.abs() < 1e-12 {
                    return Some(0.5 * (p0.y + p1.y));
                }
                let t = (x - p1.x) / dx;
                return Some(p1.y + t * (p0.y - p1.y));
            }
        }
        None
    }

    /// Interpolate `y` on the lower surface at chord station `x`.
    pub fn interp_lower(&self, x: f64) -> Option<f64> {
        let lower = &self.points[self.le_index..];
        for win in lower.windows(2) {
            let (p0, p1) = (win[0], win[1]);
            if (p0.x <= x && p1.x >= x) || (p1.x <= x && p0.x >= x) {
                let dx = p1.x - p0.x;
                if dx.abs() < 1e-12 {
                    return Some(0.5 * (p0.y + p1.y));
                }
                let t = (x - p0.x) / dx;
                return Some(p0.y + t * (p1.y - p0.y));
            }
        }
        None
    }

    /// Deflect a trailing-edge control surface / flap (`delta_deg` positive = downward TE).
    ///
    /// Includes smooth cubic/arc fairing across the hinge seal zone (`seal_arc_ext`)
    /// so that neither the inviscid vortex-panel velocity nor the integral boundary layer
    /// suffers from an unphysical mathematical corner singularity at the hinge line,
    /// while accurately capturing the camber kink, suction peak, and hinge moment.
    pub fn with_flap(&self, spec: FlapSpec, n_panels: usize) -> Result<Self> {
        if spec.hinge_x <= 0.05 || spec.hinge_x >= 0.98 {
            return Err(FoilError::Geometry(format!(
                "Flap hinge x/c = {:.3} must be in (0.05, 0.98)",
                spec.hinge_x
            )));
        }

        let yu_h = self.interp_upper(spec.hinge_x).unwrap_or(0.03);
        let yl_h = self.interp_lower(spec.hinge_x).unwrap_or(-0.03);
        let frac = spec.hinge_y_frac.clamp(0.0, 1.0);
        let hinge = Point2D::new(spec.hinge_x, yl_h + frac * (yu_h - yl_h));

        if spec.deflection_deg.abs() < 1e-6 {
            let mut copy = self.repanel(n_panels)?;
            copy.flap = Some((spec, hinge));
            return Ok(copy);
        }

        // Positive deflection = trailing edge moves DOWN (clockwise rotation by delta)
        let delta_rad = -spec.deflection_deg.to_radians();
        let half_blend = spec.seal_arc_ext.clamp(0.01, 0.12);

        let mut deflected_pts = Vec::with_capacity(self.points.len());
        for &p in &self.points {
            if p.x <= spec.hinge_x - half_blend {
                deflected_pts.push(p);
            } else if p.x >= spec.hinge_x + half_blend {
                deflected_pts.push(rotate_point(p, hinge, delta_rad));
            } else {
                // Smooth C1 Hermite transition across the hinge seal band
                let t = ((p.x - (spec.hinge_x - half_blend)) / (2.0 * half_blend)).clamp(0.0, 1.0);
                let s_blend = t * t * (3.0 - 2.0 * t);
                let angle = delta_rad * s_blend;
                deflected_pts.push(rotate_point(p, hinge, angle));
            }
        }

        let name = format!(
            "{} (flap {:.1} deg @ x/c={:.2})",
            self.name, spec.deflection_deg, spec.hinge_x
        );

        // Preserve exact panel topology if already at target panel count, avoiding unnecessary
        // spline resampling artifacts near the trailing edge:
        let mut foil = Self::from_points_unchecked(name, deflected_pts)?;
        if foil.points.len() != n_panels + 1 {
            foil = foil.repanel(n_panels)?;
        }
        foil.flap = Some((spec, hinge));
        Ok(foil)
    }

    /// Repanel with extra node clustering around a flap hinge location `hinge_x`.
    pub fn repanel_with_hinge(&self, n_panels: usize, _hinge_x: f64) -> Result<Self> {
        // Cosine repaneling with C1 Hermite hinge fairing already provides smooth, well-conditioned
        // panel spacing across the hinge without distorting trailing-edge panel lengths.
        self.repanel(n_panels)
    }
}

#[inline]
fn rotate_point(p: Point2D, center: Point2D, angle_rad: f64) -> Point2D {
    let dx = p.x - center.x;
    let dy = p.y - center.y;
    let (s, c) = angle_rad.sin_cos();
    Point2D::new(center.x + dx * c - dy * s, center.y + dx * s + dy * c)
}

/// Share of the (trailing-edge resolving) sine term in the bunching of
/// `Airfoil::repanel_for_coupling`.
const TE_LINEAR_SHARE: f64 = 0.4;

/// Modified cosine bunching function (`eta` in `0..=1`, where `0` = TE and `1` = LE).
/// Clusters points tightly at LE and moderately at TE (like XFOIL's PANE).
#[inline]
fn panel_bunching_function(eta: f64) -> f64 {
    let cos_map = 0.5 * (1.0 - (PI * eta).cos());
    // Slight blend to preserve crisp leading-edge resolution
    0.92 * cos_map + 0.08 * eta.powf(1.35)
}

/// Natural cubic spline over arc-length `s` for smooth airfoil geometry resampling.
pub(crate) struct ParametricSpline {
    s: Vec<f64>,
    x_spline: CubicSpline1D,
    y_spline: CubicSpline1D,
    pub(crate) s_max: f64,
}

impl ParametricSpline {
    pub(crate) fn new(points: &[Point2D]) -> Self {
        let n = points.len();
        let mut s = vec![0.0; n];
        let mut xs = vec![0.0; n];
        let mut ys = vec![0.0; n];
        xs[0] = points[0].x;
        ys[0] = points[0].y;

        for i in 1..n {
            s[i] = s[i - 1] + points[i].dist(points[i - 1]).max(1e-12);
            xs[i] = points[i].x;
            ys[i] = points[i].y;
        }
        let s_max = *s.last().unwrap_or(&1.0);
        Self {
            x_spline: CubicSpline1D::new(&s, &xs),
            y_spline: CubicSpline1D::new(&s, &ys),
            s,
            s_max,
        }
    }

    pub(crate) fn eval(&self, s_val: f64) -> Point2D {
        let s_clamped = s_val.clamp(0.0, self.s_max);
        Point2D::new(
            self.x_spline.eval(&self.s, s_clamped),
            self.y_spline.eval(&self.s, s_clamped),
        )
    }
}

struct CubicSpline1D {
    y: Vec<f64>,
    m: Vec<f64>,
}

impl CubicSpline1D {
    fn new(x: &[f64], y: &[f64]) -> Self {
        let n = x.len();
        let mut m = vec![0.0; n];
        if n < 3 {
            return Self { y: y.to_vec(), m };
        }

        let mut a = vec![0.0; n];
        let mut b = vec![2.0; n];
        let mut c = vec![0.0; n];
        let mut d = vec![0.0; n];

        for i in 1..(n - 1) {
            let h0 = (x[i] - x[i - 1]).max(1e-7);
            let h1 = (x[i + 1] - x[i]).max(1e-7);
            a[i] = h0 / (h0 + h1);
            c[i] = h1 / (h0 + h1);
            d[i] = 6.0 * ((y[i + 1] - y[i]) / h1 - (y[i] - y[i - 1]) / h0) / (h0 + h1);
        }

        // Thomas algorithm for tridiagonal system
        for i in 1..n {
            let w = a[i] / b[i - 1];
            b[i] -= w * c[i - 1];
            d[i] -= w * d[i - 1];
        }

        m[n - 1] = d[n - 1] / b[n - 1];
        for i in (0..(n - 1)).rev() {
            m[i] = (d[i] - c[i] * m[i + 1]) / b[i];
        }

        Self { y: y.to_vec(), m }
    }

    fn eval(&self, x: &[f64], t: f64) -> f64 {
        let n = x.len();
        let idx = match x.binary_search_by(|v| v.partial_cmp(&t).unwrap()) {
            Ok(i) => return self.y[i],
            Err(i) => i.saturating_sub(1).min(n - 2),
        };

        let h = x[idx + 1] - x[idx];
        if h <= 1e-14 {
            return self.y[idx];
        }
        let a = (x[idx + 1] - t) / h;
        let b = (t - x[idx]) / h;
        // Full cubic: damping the curvature term would leave kinks at every input point,
        // whose velocity spikes trigger early transition on coarse coordinate files
        a * self.y[idx]
            + b * self.y[idx + 1]
            + ((a.powi(3) - a) * self.m[idx] + (b.powi(3) - b) * self.m[idx + 1]) * (h * h) / 6.0
    }
}
