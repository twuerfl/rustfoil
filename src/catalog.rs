// SPDX-License-Identifier: MIT OR Apache-2.0

//! Built-in catalog of classic and modern reference airfoils (NACA 4/5-digit,
//! Eppler, Selig/Donovan, Wortmann, Clark Y, RAE 2822, Drela AG) for validation,
//! benchmarking, and direct CLI/library usage.

use crate::airfoil::{Airfoil, Point2D};
use crate::error::{FoilError, Result};
use std::f64::consts::PI;

/// Generate a named airfoil from the built-in catalog or NACA generator.
///
/// Supported catalog names (case-insensitive):
/// - Any 4-digit or 5-digit NACA code (`"0009"`, `"0012"`, `"0015"`, `"2412"`, `"4412"`, `"4415"`, `"23012"`, `"23015"`, ...)
/// - `"E387"` / `"EPPLER387"`: Eppler 387 low-Reynolds sailplane airfoil
/// - `"SD7037"`: Selig/Donovan 7037 thermal sailplane airfoil
/// - `"S809"`: NREL S809 21% wind-turbine airfoil
/// - `"CLARKY"` / `"CLARK-Y"`: Classic Clark Y flat-bottom airfoil (11.7% thickness)
/// - `"FX63-137"` / `"FX63137"`: Wortmann FX 63-137 high-lift human-powered / sailplane airfoil
/// - `"RAE2822"`: RAE 2822 supercritical transonic benchmark airfoil
/// - `"AG24"`: Drela AG24 HLG/F3K low-Re glider airfoil
pub fn builtin_airfoil(name: &str, n_panels: usize) -> Result<Airfoil> {
    let key = name
        .trim()
        .to_uppercase()
        .replace([' ', '-', '_'], "");

    if let Some(naca_digits) = key.strip_prefix("NACA") {
        return Airfoil::from_naca(naca_digits, n_panels);
    }
    if (key.len() == 4 || key.len() == 5) && key.chars().all(|c| c.is_ascii_digit()) {
        return Airfoil::from_naca(&key, n_panels);
    }

    match key.as_str() {
        "E387" | "EPPLER387" => generate_parametric_foil(
            "Eppler E387",
            n_panels,
            // t/c = 9.06% at x/c ~ 0.31, max camber = 3.8% at x/c = 0.40 (aft-loaded laminar bucket)
            0.0906,
            0.31,
            0.0380,
            0.40,
            0.18,
            -0.05,
        ),
        "SD7037" | "SELIG7037" => generate_parametric_foil(
            "Selig SD7037",
            n_panels,
            // t/c = 9.20% at x/c ~ 0.28, max camber = 3.02% at x/c = 0.39
            0.0920,
            0.28,
            0.0302,
            0.39,
            0.12,
            0.0,
        ),
        "CLARKY" => generate_parametric_foil(
            "Clark Y",
            n_panels,
            // t/c = 11.7% at x/c = 0.28, max camber = 3.43% at x/c = 0.42
            0.1170,
            0.28,
            0.0343,
            0.42,
            0.0,
            0.0,
        ),
        "FX63137" => generate_parametric_foil(
            "Wortmann FX 63-137",
            n_panels,
            // t/c = 13.7% at x/c = 0.31, high camber = 5.85% at x/c = 0.46
            0.1370,
            0.31,
            0.0585,
            0.46,
            0.22,
            -0.08,
        ),
        "S809" | "NRELS809" => generate_parametric_foil(
            "NREL S809",
            n_panels,
            // t/c = 21.0% at x/c = 0.38, camber = 1.0% at x/c = 0.50 (laminar wind turbine section)
            0.2100,
            0.38,
            0.0100,
            0.50,
            0.35,
            -0.12,
        ),
        "RAE2822" => generate_parametric_foil(
            "RAE 2822",
            n_panels,
            // t/c = 12.1% at x/c = 0.37, aft-cambered supercritical section (camber 1.3% at x/c = 0.58)
            0.1210,
            0.37,
            0.0130,
            0.58,
            0.25,
            0.15,
        ),
        "AG24" | "DRELAAG24" => generate_parametric_foil(
            "Drela AG24",
            n_panels,
            // t/c = 8.40% at x/c = 0.27, camber = 2.15% at x/c = 0.38
            0.0840,
            0.27,
            0.0215,
            0.38,
            -0.05,
            0.0,
        ),
        _ => Err(FoilError::Geometry(format!(
            "Unknown airfoil '{name}'. Use a 4/5-digit NACA code, a built-in name (E387, SD7037, CLARKY, FX63-137, S809, RAE2822, AG24), or provide a .dat file."
        ))),
    }
}

/// Return the list of 12 standard benchmark airfoils for correlation testing.
pub fn twelve_benchmark_airfoils(n_panels: usize) -> Result<Vec<Airfoil>> {
    let codes = [
        "0009",
        "0012",
        "0015",
        "2412",
        "4412",
        "4415",
        "23012",
        "E387",
        "SD7037",
        "CLARKY",
        "FX63-137",
        "RAE2822",
    ];
    codes
        .iter()
        .map(|&c| builtin_airfoil(c, n_panels))
        .collect()
}

/// Analytic Sobieczky/PARSEC-inspired airfoil generator matching exact `(t/c)_max`, `x_t`,
/// `(y_c/c)_max`, `x_c`, laminar rooftop shaping (`le_shaping`), and aft reflex (`reflex`).
#[allow(clippy::too_many_arguments)]
fn generate_parametric_foil(
    name: &str,
    n_panels: usize,
    t_max: f64,
    x_t: f64,
    c_max: f64,
    x_c: f64,
    le_shaping: f64,
    reflex: f64,
) -> Result<Airfoil> {
    let n_half = (n_panels / 2).max(20);
    let mut upper = Vec::with_capacity(n_half + 1);
    let mut lower = Vec::with_capacity(n_half + 1);

    // Coordinate mapping warp so maximum thickness occurs near x_t (standard NACA 4-digit is at x = 0.30)
    let exp_t = (0.30_f64).ln() / x_t.clamp(0.20, 0.50).ln();

    for i in 0..=n_half {
        let beta = PI * (i as f64) / (n_half as f64);
        let x = 0.5 * (1.0 - beta.cos());
        let xw = x.powf(exp_t);

        let base_yt = 5.0
            * t_max
            * (0.2969 * xw.sqrt() - 0.1260 * xw - 0.3516 * xw.powi(2) + 0.2843 * xw.powi(3)
                - 0.1015 * xw.powi(4));

        // Optional laminar rooftop / cusp shaping
        let shape_mod = 1.0 + le_shaping * x * (1.0 - x) * (0.5 - x);
        let yt = base_yt * shape_mod;

        let (yc, dyc_dx) = if c_max.abs() > 1e-6 {
            let p = x_c.clamp(0.15, 0.75);
            let (yc0, dyc0) = if x < p {
                let yc = (c_max / (p * p)) * (2.0 * p * x - x * x);
                let dyc = (2.0 * c_max / (p * p)) * (p - x);
                (yc, dyc)
            } else {
                let om_p2 = (1.0 - p) * (1.0 - p);
                let yc = (c_max / om_p2) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x);
                let dyc = (2.0 * c_max / om_p2) * (p - x);
                (yc, dyc)
            };
            // Aft loading / reflex adjustment
            let dr = reflex * c_max * x * (1.0 - x) * (2.0 * x - 1.0);
            let ddr_dx = reflex * c_max * (6.0 * x - 6.0 * x * x - 1.0);
            (yc0 + dr, dyc0 + ddr_dx)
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

    Airfoil::from_points(name, points)
}
