// SPDX-License-Identifier: MIT OR Apache-2.0

//! Constants of the method that the sensitivity studies vary (`examples/`). In a normal build
//! `current()` returns the constants themselves; only the cargo feature `study` lets a program
//! change them, for the whole process. Results computed with other values are not results of
//! RustFoil's method: the feature is for measuring sensitivities, not for calibration by users.

use crate::{bl_equations, interaction, turbulent};

/// Values of the constants under study (all dimensionless).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Parameters {
    /// Constant A of the G-beta locus (equilibrium shear stress and lag equation).
    pub g_a: f64,
    /// Constant B of the G-beta locus (slip velocity, equilibrium shear stress, lag equation).
    pub g_b: f64,
    /// Low-Reynolds-number constant C of the G-beta locus.
    pub g_c: f64,
    /// Rate constant K of the shear-stress lag equation.
    pub k_lag: f64,
    /// Factor on the shear stress at transition.
    pub ctau_tr_factor: f64,
    /// Length of the wake in chords.
    pub wake_length: f64,
    /// Factor on the number of wake nodes.
    pub wake_node_factor: f64,
    /// Share of the upwind weighting of the energy equation in all points (0: only in its
    /// stage of the cascade).
    pub energy_upwind: f64,
    /// Gain of the constant B with the strength of the wake component in
    /// `TurbulentClosure::Measured`.
    pub g_b_gain: f64,
}

impl Parameters {
    /// The constants of the method, documented where they are defined.
    pub const ACTUAL: Self = Self {
        g_a: turbulent::GA,
        g_b: turbulent::GB,
        g_c: turbulent::GC,
        k_lag: turbulent::K_LAG,
        ctau_tr_factor: bl_equations::CTAU_TR_FACTOR,
        wake_length: interaction::WAKE_LENGTH,
        wake_node_factor: 1.0,
        energy_upwind: 0.0,
        g_b_gain: turbulent::GB_GAIN,
    };
}

/// Values in use.
#[cfg(not(feature = "study"))]
#[inline(always)]
pub(crate) const fn current() -> Parameters {
    Parameters::ACTUAL
}

#[cfg(feature = "study")]
pub(crate) use variable::current;
#[cfg(feature = "study")]
pub use variable::set;

#[cfg(feature = "study")]
mod variable {
    use super::Parameters;
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

    const fn bits(v: f64) -> AtomicU64 {
        AtomicU64::new(v.to_bits())
    }

    static VALUES: [AtomicU64; 9] = {
        let p = Parameters::ACTUAL;
        [
            bits(p.g_a),
            bits(p.g_b),
            bits(p.g_c),
            bits(p.k_lag),
            bits(p.ctau_tr_factor),
            bits(p.wake_length),
            bits(p.wake_node_factor),
            bits(p.energy_upwind),
            bits(p.g_b_gain),
        ]
    };

    /// Change the constants for the whole process; not while solutions are being computed.
    pub fn set(p: Parameters) {
        let new = [
            p.g_a,
            p.g_b,
            p.g_c,
            p.k_lag,
            p.ctau_tr_factor,
            p.wake_length,
            p.wake_node_factor,
            p.energy_upwind,
            p.g_b_gain,
        ];
        for (v, n) in VALUES.iter().zip(new) {
            v.store(n.to_bits(), Relaxed);
        }
    }

    #[inline]
    pub(crate) fn current() -> Parameters {
        let v = |i: usize| f64::from_bits(VALUES[i].load(Relaxed));
        Parameters {
            g_a: v(0),
            g_b: v(1),
            g_c: v(2),
            k_lag: v(3),
            ctau_tr_factor: v(4),
            wake_length: v(5),
            wake_node_factor: v(6),
            energy_upwind: v(7),
            g_b_gain: v(8),
        }
    }
}
