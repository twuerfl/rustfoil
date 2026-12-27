// SPDX-License-Identifier: MIT OR Apache-2.0

//! Inviscid linear-vortex streamfunction panel method for multi-element airfoils (main
//! element with slat and / or slotted flaps). Each element carries its own linear vortex
//! sheet, trailing-edge gap panel and Kutta condition; the streamfunction is constant on
//! each element surface, with one unknown constant `Psi_k` per element.

use crate::airfoil::{Airfoil, Point2D};
use crate::boundary_layer::{OperatingConditions, SurfaceBoundaryLayer};
use crate::compressibility::{KarmanTsien, MachCheck};
use crate::error::{FoilError, Result};
use crate::interaction::{
    Interaction, Wake, const_source_velocity, linear_source_psi, linear_source_velocity,
    trace_streamline, vortex_velocity_coeffs,
};
use crate::panel::{open_sharp_trailing_edge, source_panel_streamfunction, vortex_panel_influence};
use crate::paneling::open_blunt_base;
use crate::status::{Effort, SolutionInfo, nan_if_null};
use faer::Mat;
use faer::linalg::solvers::{PartialPivLu, Solve};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::sync::atomic::AtomicBool;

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
            open_blunt_base(&mut pts);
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
        self.repanel_each(n_panels, |a, n| a.repanel(n))
    }

    /// As `repanel`, with the paneling for the viscous coupling (longer trailing-edge
    /// panels, see `Airfoil::repanel_for_coupling`).
    pub fn repanel_for_coupling(&self, n_panels: usize) -> Result<Self> {
        self.repanel_each(n_panels, |a, n| a.repanel_for_coupling(n))
    }

    fn repanel_each(
        &self,
        n_panels: usize,
        repanel: impl Fn(&Airfoil, usize) -> Result<Airfoil>,
    ) -> Result<Self> {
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
            let local = repanel(&local, n)?;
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
    /// Lowest pressure of all elements, critical pressure and largest local Mach number.
    #[serde(default)]
    pub mach_check: MachCheck,
}

/// Viscous result of one element.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ElementViscousResult {
    /// Lift, moment (about `MultiAirfoil::moment_ref`), drag (Squire-Young at the end of
    /// the element's wake) and friction drag, normalized with the reference chord.
    #[serde(deserialize_with = "nan_if_null")]
    pub cl: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cm: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cd: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cdf: f64,
    /// Transition and separation x coordinates of the upper and lower surface.
    pub xtr_top: f64,
    pub xtr_bot: f64,
    pub xsep_top: f64,
    pub xsep_bot: f64,
    pub cp: Vec<f64>,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub upper_bl: SurfaceBoundaryLayer,
    pub lower_bl: SurfaceBoundaryLayer,
}

/// Viscous result of a multi-element airfoil.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MultiViscousResult {
    pub alpha_deg: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cl: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cd: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cdf: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub cm: f64,
    /// Whether the Newton iteration converged: `info.status.is_converged()`, which includes
    /// the modified closure. If not, the coefficients are NaN, and pressures and boundary
    /// layers are those of the last iterate of the first attempt.
    pub converged: bool,
    pub iterations: usize,
    /// Stage of the cascade that produced the values, status, last step, effort.
    #[serde(default)]
    pub info: SolutionInfo,
    /// Lowest pressure of all elements, critical pressure and largest local Mach number.
    #[serde(default)]
    pub mach_check: MachCheck,
    pub elements: Vec<ElementViscousResult>,
}

/// Factorized panel system of a multi-element airfoil.
pub struct MultiPanelSolver {
    pub geometry: MultiAirfoil,
    /// First global node index of each element (plus the total node count at the end).
    offsets: Vec<usize>,
    lu: PartialPivLu<f64>,
    gamma_0: Vec<f64>,
    gamma_90: Vec<f64>,
    /// Trailing edge of each element.
    te: Vec<TrailingEdge>,
}

/// Trailing-edge data of an element: gap-panel factors (zero for a sharp edge, see
/// `te_gap_factors`) and the downstream bisector.
#[derive(Debug, Clone, Copy)]
struct TrailingEdge {
    sds: f64,
    scs: f64,
    bisector: (f64, f64),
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

        let te = geometry
            .elements
            .iter()
            .map(|e| {
                let bisector = te_bisector(e);
                match te_gap_factors(e) {
                    Some((sds, scs, _)) => TrailingEdge { sds, scs, bisector },
                    None => TrailingEdge {
                        sds: 0.0,
                        scs: 0.0,
                        bisector,
                    },
                }
            })
            .collect();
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
            te,
        })
    }

    /// Inviscid surface velocity at all nodes (global order).
    pub(crate) fn gamma_inv(&self, alpha_deg: f64) -> Vec<f64> {
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        self.gamma_0
            .iter()
            .zip(&self.gamma_90)
            .map(|(g0, g90)| cos_a * g0 + sin_a * g90)
            .collect()
    }

    /// Velocity at a field point for the surface vortex distribution `gamma` (global order,
    /// no viscous sources).
    pub(crate) fn field_velocity(&self, p: Point2D, alpha_deg: f64, gamma: &[f64]) -> (f64, f64) {
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        let (mut u, mut v) = (cos_a, sin_a);
        for (k, e) in self.geometry.elements.iter().enumerate() {
            let g = &gamma[self.offsets[k]..self.offsets[k + 1]];
            let n = g.len();
            for (j, (cu, cv)) in vortex_velocity_coeffs(&e.points, self.te[k].sds, p)
                .into_iter()
                .enumerate()
            {
                u += cu * g[j];
                v += cv * g[j];
            }
            let sigma_gap = 0.5 * self.te[k].scs * (g[n - 1] - g[0]);
            let (gu, gv) = const_source_velocity(p, e.points[n - 1], e.points[0]);
            u += sigma_gap * gu;
            v += sigma_gap * gv;
        }
        (u, v)
    }

    /// Interaction matrices of every element for `alpha_deg` (see `crate::interaction`),
    /// with `n_wake[k]` wake nodes behind element `k`. Global mass-defect columns: element
    /// by element its contour nodes, then its wake nodes from the second on. Each wake is a
    /// streamline of the inviscid flow about the whole configuration.
    pub(crate) fn interactions(&self, alpha_deg: f64, n_wake: &[usize]) -> Vec<Interaction> {
        let els = &self.geometry.elements;
        let k_el = els.len();
        let off = &self.offsets;
        let gamma_inv = self.gamma_inv(alpha_deg);
        let inv_2pi = 1.0 / (2.0 * PI);

        // Every wake ends one chord of the largest element behind the rearmost trailing edge:
        // the end of a wake acts as a sink and must not lie next to another element, and behind
        // a separated flap one flap chord is too short for the displacement to settle (the last
        // node then takes up the rest of the change and has no solution).
        let te_mid = |k: usize| {
            let pts = &els[k].points;
            let n = pts.len();
            Point2D::new(
                0.5 * (pts[0].x + pts[n - 1].x),
                0.5 * (pts[0].y + pts[n - 1].y),
            )
        };
        let x_te_max = (0..k_el).map(|k| te_mid(k).x).fold(f64::MIN, f64::max);
        let chord_max = els.iter().map(|e| chord_frame(e).2).fold(0.0, f64::max);
        let wakes: Vec<Wake> = (0..k_el)
            .map(|k| {
                let pts = &els[k].points;
                let n = pts.len();
                let start = te_mid(k);
                let length = x_te_max - start.x + crate::study::current().wake_length * chord_max;
                let ds0 = 0.5 * (pts[0].dist(pts[1]) + pts[n - 2].dist(pts[n - 1]));
                trace_streamline(start, self.te[k].bisector, ds0, n_wake[k], length, |p| {
                    self.field_velocity(p, alpha_deg, &gamma_inv)
                })
            })
            .collect();

        let mut m_off = Vec::with_capacity(k_el);
        let mut nmg = 0;
        for k in 0..k_el {
            m_off.push(nmg);
            nmg += els[k].points.len() + n_wake[k] - 1;
        }
        // Wake mass defect per wake node as combination of the global columns (node 0: the
        // difference of the contour-signed trailing-edge values)
        let wake_m = |k: usize, i: usize| -> Vec<(usize, f64)> {
            let n = els[k].points.len();
            if i == 0 {
                vec![(m_off[k] + n - 1, 1.0), (m_off[k], -1.0)]
            } else {
                vec![(m_off[k] + n + i - 1, 1.0)]
            }
        };
        // Nodal wake source strengths sigma = dm/ds (central differences)
        let wake_sigma: Vec<Vec<Vec<(usize, f64)>>> = (0..k_el)
            .map(|k| {
                let (w, nw) = (&wakes[k], n_wake[k]);
                (0..nw)
                    .map(|i| {
                        let (a, b) = if i == 0 {
                            (0, 1)
                        } else if i == nw - 1 {
                            (nw - 2, nw - 1)
                        } else {
                            (i - 1, i + 1)
                        };
                        let inv_ds = 1.0 / (w.s[b] - w.s[a]);
                        let mut c: Vec<(usize, f64)> = wake_m(k, b)
                            .into_iter()
                            .map(|(j, v)| (j, v * inv_ds))
                            .collect();
                        c.extend(wake_m(k, a).into_iter().map(|(j, v)| (j, -v * inv_ds)));
                        c
                    })
                    .collect()
            })
            .collect();

        // Branch cuts: contour sources along the outward normal, wake sources downstream,
        // turned where they would cross another element
        let contour_cut: Vec<Vec<(f64, f64)>> = (0..k_el)
            .map(|k| {
                let pts = &els[k].points;
                (0..pts.len() - 1)
                    .map(|j| {
                        let (p1, p2) = (pts[j], pts[j + 1]);
                        let len = p1.dist(p2).max(1e-14);
                        let normal = ((p2.y - p1.y) / len, -(p2.x - p1.x) / len);
                        free_direction(els, p1, p2, normal, |ki, jj| {
                            ki == k && jj + 1 >= j && jj <= j + 1
                        })
                    })
                    .collect()
            })
            .collect();
        let wake_cut: Vec<Vec<(f64, f64)>> = (0..k_el)
            .map(|k| {
                let w = &wakes[k];
                let n = els[k].points.len();
                (0..n_wake[k] - 1)
                    .map(|l| {
                        let (p1, p2) = (w.points[l], w.points[l + 1]);
                        free_direction(els, p1, p2, w.tangents[l], |ki, jj| {
                            l == 0 && ki == k && (jj == 0 || jj == n - 2)
                        })
                    })
                    .collect()
            })
            .collect();

        // --- Streamfunction right-hand sides per unit mass defect ---------------------------
        let n_tot = off[k_el];
        let mut rhs = Mat::<f64>::zeros(n_tot + k_el, nmg);
        for ki in 0..k_el {
            for (ii, &p) in els[ki].points.iter().enumerate() {
                let row = off[ki] + ii;
                for e in 0..k_el {
                    let pts = &els[e].points;
                    for j in 0..pts.len() - 1 {
                        let (p1, p2) = (pts[j], pts[j + 1]);
                        let len = p1.dist(p2).max(1e-14);
                        let c = source_panel_streamfunction(p, p1, p2, contour_cut[e][j]) / len
                            * inv_2pi;
                        rhs[(row, m_off[e] + j + 1)] += c;
                        rhs[(row, m_off[e] + j)] -= c;
                    }
                    let w = &wakes[e];
                    for l in 0..n_wake[e] - 1 {
                        let (c1, c2) =
                            linear_source_psi(p, w.points[l], w.points[l + 1], wake_cut[e][l]);
                        for &(idx, v) in &wake_sigma[e][l] {
                            rhs[(row, idx)] += c1 * v * inv_2pi;
                        }
                        for &(idx, v) in &wake_sigma[e][l + 1] {
                            rhs[(row, idx)] += c2 * v * inv_2pi;
                        }
                    }
                }
            }
        }
        let sol = self.lu.solve(&rhs);

        // Velocity component along `t` at the field point `p`: inviscid value and derivative
        // with respect to the global mass defects
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        let induced = |p: Point2D, t: (f64, f64)| -> (f64, Vec<f64>) {
            let mut u_inv = cos_a * t.0 + sin_a * t.1;
            let mut du = vec![0.0; nmg];
            for e in 0..k_el {
                let pts = &els[e].points;
                let ne = pts.len();
                // Vortex sheet and gap base source, through gamma
                let mut cg: Vec<f64> = vortex_velocity_coeffs(pts, self.te[e].sds, p)
                    .into_iter()
                    .map(|(u, v)| u * t.0 + v * t.1)
                    .collect();
                let (gu, gv) = const_source_velocity(p, pts[ne - 1], pts[0]);
                let gap = 0.5 * self.te[e].scs * (gu * t.0 + gv * t.1);
                cg[ne - 1] += gap;
                cg[0] -= gap;
                for j in 0..ne {
                    u_inv += cg[j] * gamma_inv[off[e] + j];
                    for (c, d) in du.iter_mut().enumerate() {
                        *d += cg[j] * sol[(off[e] + j, c)];
                    }
                }
                // Contour sources directly
                for j in 0..ne - 1 {
                    let (p1, p2) = (pts[j], pts[j + 1]);
                    let (u, v) = const_source_velocity(p, p1, p2);
                    let c = (u * t.0 + v * t.1) / p1.dist(p2);
                    du[m_off[e] + j + 1] += c;
                    du[m_off[e] + j] -= c;
                }
                // Wake sources
                let w = &wakes[e];
                for l in 0..n_wake[e] - 1 {
                    let ((u1, v1), (u2, v2)) =
                        linear_source_velocity(p, w.points[l], w.points[l + 1]);
                    let (c1, c2) = (u1 * t.0 + v1 * t.1, u2 * t.0 + v2 * t.1);
                    for &(idx, v) in &wake_sigma[e][l] {
                        du[idx] += c1 * v;
                    }
                    for &(idx, v) in &wake_sigma[e][l + 1] {
                        du[idx] += c2 * v;
                    }
                }
            }
            (u_inv, du)
        };

        // --- Per element: contour rows and wake edge velocities ----------------------------
        (0..k_el)
            .map(|k| {
                let n = els[k].points.len();
                let nw = n_wake[k];
                let dgamma = Mat::<f64>::from_fn(n, nmg, |i, c| sol[(off[k] + i, c)]);
                let g_k: Vec<f64> = gamma_inv[off[k]..off[k + 1]].to_vec();
                let mut uw_inv = vec![0.0; nw];
                let mut duw = Mat::<f64>::zeros(nw, nmg);
                uw_inv[0] = 0.5 * (g_k[n - 1] - g_k[0]);
                for c in 0..nmg {
                    duw[(0, c)] = 0.5 * (dgamma[(n - 1, c)] - dgamma[(0, c)]);
                }
                for i in 1..nw {
                    let (u, du) = induced(wakes[k].points[i], wakes[k].tangents[i]);
                    uw_inv[i] = u;
                    for (c, d) in du.into_iter().enumerate() {
                        duw[(i, c)] = d;
                    }
                }
                Interaction {
                    wake: wakes[k].clone(),
                    gamma_inv: g_k,
                    dgamma,
                    uw_inv,
                    duw,
                }
            })
            .collect()
    }

    /// Total number of surface nodes.
    pub fn n_nodes(&self) -> usize {
        *self.offsets.last().unwrap()
    }

    /// Inviscid solution at `alpha_deg`. A Mach number outside the valid range (`check_mach`)
    /// is held at its limit and reported in `MultiInviscidSolution::mach_check`.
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

    /// Viscous operating point (simultaneous Newton coupling of the boundary layers and
    /// wakes of all elements). The solver should be built on a geometry repaneled with
    /// `MultiAirfoil::repanel_for_coupling`. Free or forced transition (`xtr_*` as x
    /// coordinates, applied to every element), polar type 1 only; `cond.mode` has no effect.
    /// `TurbulentClosure::Measured` stands for the published constants here (see there).
    pub fn solve_viscous(
        &self,
        alpha_deg: f64,
        cond: &OperatingConditions,
    ) -> Result<MultiViscousResult> {
        self.solve_viscous_effort(alpha_deg, cond, None)
    }

    /// `solve_viscous` that stops soon after `cancel` is set by another thread (checked
    /// before every iteration), with the status `PointStatus::Cancelled`.
    pub fn solve_viscous_cancellable(
        &self,
        alpha_deg: f64,
        cond: &OperatingConditions,
        cancel: &AtomicBool,
    ) -> Result<MultiViscousResult> {
        self.solve_viscous_effort(alpha_deg, cond, Some(cancel))
    }

    fn solve_viscous_effort(
        &self,
        alpha_deg: f64,
        cond: &OperatingConditions,
        cancel: Option<&AtomicBool>,
    ) -> Result<MultiViscousResult> {
        cond.check_viscous()?;
        let cond = &cond.for_multi_element();
        let effort = Effort::new(cond, cancel);
        Ok(crate::newton::multi_point(self, alpha_deg, cond, None, &effort).0)
    }

    /// Angle-of-attack sweep; every point continues from the converged state of the
    /// previous one (starting with the angle closest to zero, then both directions). One
    /// result per angle; the results depend on the list of angles, unlike those of
    /// `solve_viscous`.
    pub fn sweep_viscous(
        &self,
        alphas: &[f64],
        cond: &OperatingConditions,
    ) -> Result<Vec<MultiViscousResult>> {
        self.sweep_viscous_effort(alphas, cond, None)
    }

    /// Different viscous solutions at one operating point, largest lift first; empty if none
    /// was found. Near the separation of a flap, the equations can have several solutions (flap
    /// attached or separated). `solve_viscous` returns the first one its cascade reaches,
    /// `sweep_viscous` the one that continues the neighbouring point; which one that is can
    /// depend on the paneling. This search takes five ways: `solve_viscous` itself, whose
    /// solution is always contained, two other starting solutions and the continuation from 4
    /// deg below and above. More than one entry shows that the point is ambiguous, a single
    /// entry does not prove the opposite. The effort limit of `cond` applies to each way.
    /// Solutions with the modified closure are left out.
    pub fn viscous_branches(
        &self,
        alpha_deg: f64,
        cond: &OperatingConditions,
    ) -> Result<Vec<MultiViscousResult>> {
        cond.check_viscous()?;
        let cond = &cond.for_multi_element();
        Ok(crate::newton::multi_branches(self, alpha_deg, cond))
    }

    /// `sweep_viscous` with a cancellation flag; the angles not reached are returned with
    /// the status `PointStatus::Cancelled`.
    pub fn sweep_viscous_cancellable(
        &self,
        alphas: &[f64],
        cond: &OperatingConditions,
        cancel: &AtomicBool,
    ) -> Result<Vec<MultiViscousResult>> {
        self.sweep_viscous_effort(alphas, cond, Some(cancel))
    }

    fn sweep_viscous_effort(
        &self,
        alphas: &[f64],
        cond: &OperatingConditions,
        cancel: Option<&AtomicBool>,
    ) -> Result<Vec<MultiViscousResult>> {
        cond.check_viscous()?;
        let cond = &cond.for_multi_element();
        let point = |alpha: f64, prev: Option<&_>| {
            crate::newton::multi_point(self, alpha, cond, prev, &Effort::new(cond, cancel))
        };
        let Some(i0) =
            (0..alphas.len()).min_by(|&a, &b| alphas[a].abs().total_cmp(&alphas[b].abs()))
        else {
            return Ok(Vec::new());
        };
        let mut out: Vec<Option<MultiViscousResult>> = vec![None; alphas.len()];
        let (r0, s0) = point(alphas[i0], None);
        out[i0] = Some(r0);
        for order in [
            (i0 + 1..alphas.len()).collect::<Vec<_>>(),
            (0..i0).rev().collect(),
        ] {
            let mut prev = s0.clone();
            for i in order {
                let (r, s) = point(alphas[i], prev.as_ref());
                if s.is_some() {
                    prev = s;
                }
                out[i] = Some(r);
            }
        }
        Ok(out.into_iter().flatten().collect())
    }

    pub(crate) fn build_solution(
        &self,
        alpha_deg: f64,
        mach: f64,
        gamma: &[f64],
    ) -> MultiInviscidSolution {
        let correction = KarmanTsien::new(mach);
        let cp_inc_min = gamma
            .iter()
            .map(|v| 1.0 - v * v)
            .fold(f64::INFINITY, f64::min);
        let (sin_a, cos_a) = alpha_deg.to_radians().sin_cos();
        let c_ref = self.geometry.ref_chord;
        let (x_ref, y_ref) = (self.geometry.moment_ref.x, self.geometry.moment_ref.y);

        let mut elements = Vec::with_capacity(self.geometry.elements.len());
        for (ke, e) in self.geometry.elements.iter().enumerate() {
            let g = &gamma[self.offsets[ke]..self.offsets[ke + 1]];
            let cp: Vec<f64> = g.iter().map(|&v| correction.cp(1.0 - v * v)).collect();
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
            mach_check: correction.check(cp_inc_min),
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
    // Own panels adjacent to the trailing edge touch the gap panel
    free_direction(elements, e.points[n - 1], e.points[0], dir, |ki, j| {
        ki == k && (j == 0 || j == n - 2)
    })
}

/// Direction nearest `dir` (in 5 deg steps, at most 80 deg off) such that the branch cut of
/// a source panel `p1 -> p2` along it (the half-strip swept by the rays from all points of
/// the panel) contains no part of any element, except panels `(element, panel)` for which
/// `skip` is true; `dir` if there is none.
fn free_direction(
    elements: &[Airfoil],
    p1: Point2D,
    p2: Point2D,
    dir: (f64, f64),
    skip: impl Fn(usize, usize) -> bool,
) -> (f64, f64) {
    let reach = 1e3;
    let hits = |d: (f64, f64)| {
        // Coordinates (t along the panel, u along the cut) of a point; inside the strip for
        // t in (0, 1), u > 0
        let (ex, ey) = (p2.x - p1.x, p2.y - p1.y);
        let det = ex * d.1 - ey * d.0;
        let inside = |q: Point2D| {
            if det.abs() < 1e-14 {
                return false;
            }
            let (rx, ry) = (q.x - p1.x, q.y - p1.y);
            let t = (rx * d.1 - ry * d.0) / det;
            let u = (ex * ry - ey * rx) / det;
            t > 1e-9 && t < 1.0 - 1e-9 && u > 1e-9
        };
        elements.iter().enumerate().any(|(ki, ei)| {
            let pts = &ei.points;
            (0..pts.len() - 1).any(|j| {
                if skip(ki, j) {
                    return false;
                }
                let (a, b) = (pts[j], pts[j + 1]);
                [p1, p2].iter().any(|&o| {
                    let end = Point2D::new(o.x + reach * d.0, o.y + reach * d.1);
                    segments_intersect(o, end, a, b)
                }) || inside(a)
                    || inside(b)
            })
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

/// Downstream bisector of the two trailing-edge panels of an element.
fn te_bisector(e: &Airfoil) -> (f64, f64) {
    let n = e.points.len();
    let unit = |a: Point2D, b: Point2D| {
        let l = a.dist(b).max(1e-12);
        ((b.x - a.x) / l, (b.y - a.y) / l)
    };
    let t0 = unit(e.points[0], e.points[1]);
    let tn = unit(e.points[n - 2], e.points[n - 1]);
    let (bx, by) = (-t0.0 + tn.0, -t0.1 + tn.1);
    let bn = bx.hypot(by).max(1e-12);
    (bx / bn, by / bn)
}

pub(crate) fn segments_intersect(p1: Point2D, p2: Point2D, q1: Point2D, q2: Point2D) -> bool {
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
    fn single_element_interaction_matches_panel_solver() {
        let foil = Airfoil::from_naca("2412", 120).unwrap();
        let single = PanelSolver::new(foil.clone()).unwrap().interaction(3.0, 24);
        let multi = MultiAirfoil::from_contours("2412", vec![foil.points.clone()]).unwrap();
        let inter = &MultiPanelSolver::new(multi)
            .unwrap()
            .interactions(3.0, &[24])[0];
        let max_diff = |a: &Mat<f64>, b: &Mat<f64>| {
            assert_eq!((a.nrows(), a.ncols()), (b.nrows(), b.ncols()));
            let mut d: f64 = 0.0;
            for i in 0..a.nrows() {
                for j in 0..a.ncols() {
                    d = d.max((a[(i, j)] - b[(i, j)]).abs());
                }
            }
            d
        };
        assert!(max_diff(&inter.dgamma, &single.dgamma) < 1e-9);
        assert!(max_diff(&inter.duw, &single.duw) < 1e-9);
        for (a, b) in inter.uw_inv.iter().zip(&single.uw_inv) {
            assert!((a - b).abs() < 1e-10);
        }
        for (a, b) in inter.wake.points.iter().zip(&single.wake.points) {
            assert!(a.dist(*b) < 1e-10);
        }
    }

    /// Contour velocity change from a small displacement thickness on both elements of a
    /// slotted flap, linear (interaction matrices) against the displaced contours.
    #[test]
    fn two_element_sources_match_displacement_body() {
        let main = naca("2412", 160);
        let flap = transform(&naca("0012", 100), 0.3, 20.0, 0.97, -0.05);
        let geo = MultiAirfoil::from_contours("main+flap", vec![main, flap]).unwrap();
        let solver = MultiPanelSolver::new(geo).unwrap();
        let alpha = 4.0;
        let nw = [30, 24];
        let inters = solver.interactions(alpha, &nw);
        let els = &solver.geometry.elements;
        // delta* vanishing at both ends of each element: sin(pi * s / s_total)
        let dstar: Vec<Vec<f64>> = els
            .iter()
            .map(|e| {
                let st = *e.s.last().unwrap();
                e.s.iter().map(|&s| 0.002 * (PI * s / st).sin()).collect()
            })
            .collect();
        // Mass defects in global columns (wakes carry the trailing-edge value)
        let nmg = inters[0].dgamma.ncols();
        let mut m = vec![0.0; nmg];
        let mut c0 = 0;
        for (k, e) in els.iter().enumerate() {
            let n = e.points.len();
            for i in 0..n {
                m[c0 + i] = inters[k].gamma_inv[i] * dstar[k][i];
            }
            let m_w0 = m[c0 + n - 1] - m[c0];
            for w in 1..nw[k] {
                m[c0 + n + w - 1] = m_w0;
            }
            c0 += n + nw[k] - 1;
        }
        // Displaced contours (vertex normals), velocity at the wall from the displaced surface
        let displaced: Vec<Vec<Point2D>> = els
            .iter()
            .enumerate()
            .map(|(k, e)| {
                let p = &e.points;
                let n = p.len();
                (0..n)
                    .map(|i| {
                        let (a, b) = (p[i.saturating_sub(1)], p[(i + 1).min(n - 1)]);
                        let l = a.dist(b).max(1e-12);
                        let nrm = ((b.y - a.y) / l, -(b.x - a.x) / l);
                        Point2D::new(p[i].x + dstar[k][i] * nrm.0, p[i].y + dstar[k][i] * nrm.1)
                    })
                    .collect()
            })
            .collect();
        let mut geo_d = MultiAirfoil::from_contours("displaced", displaced).unwrap();
        geo_d.ref_chord = solver.geometry.ref_chord;
        let sol_d = MultiPanelSolver::new(geo_d)
            .unwrap()
            .solve_alpha(alpha, 0.0);
        let (mut max_err, mut max_change) = (0.0_f64, 0.0_f64);
        for (k, e) in els.iter().enumerate() {
            let p = &e.points;
            let n = p.len();
            for i in n / 10..n - n / 10 {
                // Skip the leading-edge region (large curvature)
                if (i as f64 - e.le_index as f64).abs() < n as f64 / 10.0 {
                    continue;
                }
                let lin = inters[k].gamma_inv[i]
                    + (0..nmg)
                        .map(|c| inters[k].dgamma[(i, c)] * m[c])
                        .sum::<f64>();
                let (a, b, c) = (p[i - 1], p[i], p[i + 1]);
                let (t1, t2) = ((b.x - a.x, b.y - a.y), (c.x - b.x, c.y - b.y));
                let turn = (t1.0 * t2.1 - t1.1 * t2.0).atan2(t1.0 * t2.0 + t1.1 * t2.1);
                let kappa = turn / (0.5 * (a.dist(b) + b.dist(c)));
                let disp = sol_d.elements[k].gamma[i] * (1.0 + kappa * dstar[k][i]);
                max_err = max_err.max((lin - disp).abs());
                max_change = max_change.max((disp - inters[k].gamma_inv[i]).abs());
            }
        }
        assert!(max_change > 0.003, "change {max_change}");
        assert!(
            max_err < 0.05 * max_change,
            "error {max_err} vs change {max_change}"
        );
    }

    #[test]
    fn distant_elements_have_equal_interaction_blocks() {
        let a = naca("2412", 120);
        let b = transform(&a, 1.0, 0.0, 0.0, 30.0);
        let geo = MultiAirfoil::from_contours("far", vec![a, b]).unwrap();
        let solver = MultiPanelSolver::new(geo.repanel_for_coupling(120).unwrap()).unwrap();
        let n = solver.geometry.elements[0].points.len();
        let nw = 24;
        let inters = solver.interactions(4.0, &[nw, nw]);
        let own = n + nw - 1;
        let block_diff = |m0: &Mat<f64>, m1: &Mat<f64>| {
            let mut d: f64 = 0.0;
            let mut at = (0, 0);
            for i in 0..m0.nrows() {
                for j in 0..own {
                    let v = (m0[(i, j)] - m1[(i, own + j)]).abs();
                    if v > d {
                        d = v;
                        at = (i, j);
                    }
                }
            }
            (d, at)
        };
        let (dg, at_g) = block_diff(&inters[0].dgamma, &inters[1].dgamma);
        let (dw, at_w) = block_diff(&inters[0].duw, &inters[1].duw);
        assert!(dg < 0.02, "dgamma blocks differ by {dg} at {at_g:?}");
        assert!(dw < 0.02, "duw blocks differ by {dw} at {at_w:?}");
    }

    #[test]
    fn viscous_distant_elements_match_single_element() {
        let a = naca("2412", 200);
        let b = transform(&a, 1.0, 0.0, 0.0, 30.0);
        let mut geo = MultiAirfoil::from_contours("far", vec![a, b]).unwrap();
        geo.ref_chord = 1.0;
        let solver = MultiPanelSolver::new(geo.repanel_for_coupling(160).unwrap()).unwrap();
        let cond = OperatingConditions {
            reynolds: 1e6,
            // A single section must use the closure of the multi-element computation
            turbulent_closure: crate::TurbulentClosure::Published,
            ..Default::default()
        };
        let res = solver.solve_viscous(4.0, &cond).unwrap();
        assert!(res.converged);
        let single = PanelSolver::new(Airfoil::from_naca("2412", 160).unwrap())
            .unwrap()
            .solve_viscous(4.0, &cond)
            .unwrap();
        for e in &res.elements {
            assert!(
                (e.cl - single.cl).abs() < 0.01 * single.cl,
                "CL {} vs {}",
                e.cl,
                single.cl
            );
            assert!(
                (e.cd - single.cd).abs() < 0.05 * single.cd,
                "CD {} vs {}",
                e.cd,
                single.cd
            );
        }
    }

    #[test]
    fn viscous_tandem_converges_below_inviscid_lift() {
        let a = naca("2412", 200);
        let b = transform(&a, 1.0, 0.0, 1.5, 0.3);
        let mut geo = MultiAirfoil::from_contours("tandem", vec![a, b]).unwrap();
        geo.ref_chord = 1.0;
        let solver = MultiPanelSolver::new(geo.repanel_for_coupling(160).unwrap()).unwrap();
        let cond = OperatingConditions {
            reynolds: 1e6,
            ..Default::default()
        };
        let alphas = [0.0, 4.0, 8.0];
        let res = solver.sweep_viscous(&alphas, &cond).unwrap();
        for (r, &al) in res.iter().zip(&alphas) {
            assert!(r.converged, "alpha {al}");
            let inv = solver.solve_alpha(al, 0.0);
            assert!(
                r.cl < inv.cl && r.cl > 0.8 * inv.cl,
                "alpha {al}: {} vs {}",
                r.cl,
                inv.cl
            );
            assert!(r.cd > 0.008 && r.cd < 0.04, "alpha {al}: CD {}", r.cd);
        }
    }

    /// The tandem of `viscous_tandem_converges_below_inviscid_lift` converges for 160, 240 and
    /// 320 panels with a bounded number of iterations (of the last solve), and the lift
    /// agrees within 1 %. Before the trailing-edge fix of the starting march only 160 panels
    /// converged; continuation steps then left thin layers of the old stagnation point in the
    /// fast flow, and halving every transition move cut the convergence rate to one half.
    #[test]
    fn viscous_tandem_independent_of_paneling() {
        let a = naca("2412", 200);
        let b = transform(&a, 1.0, 0.0, 1.5, 0.3);
        let mut geo = MultiAirfoil::from_contours("tandem", vec![a, b]).unwrap();
        geo.ref_chord = 1.0;
        let cond = OperatingConditions {
            reynolds: 1e6,
            ..Default::default()
        };
        let alphas = [0.0, 2.0, 4.0, 6.0, 8.0];
        let sweeps: Vec<Vec<MultiViscousResult>> = [160, 240, 320]
            .into_iter()
            .map(|n| {
                let solver = MultiPanelSolver::new(geo.repanel_for_coupling(n).unwrap()).unwrap();
                solver.sweep_viscous(&alphas, &cond).unwrap()
            })
            .collect();
        for (k, &al) in alphas.iter().enumerate() {
            let cl0 = sweeps[0][k].cl;
            for (res, n) in sweeps.iter().zip([160, 240, 320]) {
                let r = &res[k];
                assert!(r.converged, "{n} panels, alpha {al}");
                assert!(
                    r.iterations <= 80,
                    "{n} panels, alpha {al}: {} it",
                    r.iterations
                );
                assert!(
                    (r.cl / cl0 - 1.0).abs() < 0.01,
                    "{n} panels, alpha {al}: CL {} vs {cl0}",
                    r.cl
                );
            }
        }
    }

    /// Slotted flap (NACA 2412 + NACA 0012 flap, 0.3c, 10 deg, leading edge below the
    /// main trailing edge): the starting march must not separate the layers over the last
    /// panel at the main-element trailing edge (it induced reversed flow there and the
    /// Newton iteration stalled).
    #[test]
    fn viscous_slotted_flap_converges_below_inviscid_lift() {
        let main = naca("2412", 200);
        let flap = transform(&naca("0012", 120), 0.3, 10.0, 0.95, -0.04);
        let geo = MultiAirfoil::from_contours("main+flap", vec![main, flap]).unwrap();
        let solver = MultiPanelSolver::new(geo.repanel_for_coupling(240).unwrap()).unwrap();
        let cond = OperatingConditions {
            reynolds: 1e6,
            ..Default::default()
        };
        let alphas = [0.0, 4.0, 8.0];
        let res = solver.sweep_viscous(&alphas, &cond).unwrap();
        for (r, &al) in res.iter().zip(&alphas) {
            assert!(r.converged, "alpha {al}");
            let inv = solver.solve_alpha(al, 0.0);
            assert!(
                r.cl < inv.cl && r.cl > 0.9 * inv.cl,
                "alpha {al}: {} vs {}",
                r.cl,
                inv.cl
            );
            assert!(r.cd > 0.005 && r.cd < 0.03, "alpha {al}: CD {}", r.cd);
            assert!(
                r.elements[1].cl > 0.05,
                "alpha {al}: flap Cl {}",
                r.elements[1].cl
            );
        }
        // Started cold (no continuation), as for a single operating point
        assert!(solver.solve_viscous(4.0, &cond).unwrap().converged);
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
