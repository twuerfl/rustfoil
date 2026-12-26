// SPDX-License-Identifier: MIT OR Apache-2.0

//! Karman-Tsien correction of the surface pressures and its limits of validity.
//!
//! Only the pressures are corrected (after the solution); boundary layer, transition, wake
//! and drag are incompressible at every Mach number.

use crate::error::{FoilError, Result};
use crate::status::nan_if_null;
use serde::{Deserialize, Serialize};

/// Largest Mach number of the free stream that is accepted. The Karman-Tsien rule holds for
/// subsonic flow without shocks only; airfoils of usual thickness exceed the critical Mach
/// number well below this value (see `MachStatus::Supercritical`).
pub const MACH_MAX: f64 = 0.85;

/// Below this Mach number the pressures are not corrected (the change is of order `M^2`).
const MACH_MIN: f64 = 1e-4;

/// Smallest denominator of the Karman-Tsien rule. At high suction the denominator tends to
/// zero and the corrected pressure to minus infinity; below this value it is held.
const DENOMINATOR_MIN: f64 = 0.15;

/// Ratio of the specific heats of air.
const GAMMA: f64 = 1.4;

/// Validity of the pressures at the Mach number of the free stream.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum MachStatus {
    /// The flow is subsonic everywhere on the surface.
    Subcritical,
    /// The lowest pressure is below the critical one: locally supersonic flow, which the
    /// method does not describe (shocks, wave drag).
    Supercritical,
    /// A limit of the correction acts: the Mach number (above `MACH_MAX`; for type 2 polars
    /// the effective one at low lift) or the denominator of the Karman-Tsien rule was held.
    /// The pressures near the suction peak, or all of them, are not reliable.
    Clamped,
    /// No pressures, or not recorded (results of a version without this field).
    #[default]
    Unknown,
}

impl std::fmt::Display for MachStatus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.pad(match self {
            Self::Subcritical => "subcritical",
            Self::Supercritical => "supercritical",
            Self::Clamped => "clamped",
            Self::Unknown => "unknown",
        })
    }
}

/// Lowest surface pressure compared with the critical one.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MachCheck {
    /// Lowest pressure coefficient at the surface nodes.
    #[serde(deserialize_with = "nan_if_null")]
    pub cp_min: f64,
    /// Pressure coefficient at which the local Mach number is one; `None` in
    /// incompressible flow.
    pub cp_critical: Option<f64>,
    /// Largest local Mach number at the surface nodes, from `cp_min` for isentropic flow
    /// (0 in incompressible flow, infinite if `cp_min` lies below vacuum; JSON knows no
    /// infinity, it is read back as NaN).
    #[serde(deserialize_with = "nan_if_null")]
    pub mach_local_max: f64,
    pub status: MachStatus,
}

impl Default for MachCheck {
    fn default() -> Self {
        Self {
            cp_min: f64::NAN,
            cp_critical: None,
            mach_local_max: f64::NAN,
            status: MachStatus::Unknown,
        }
    }
}

impl MachCheck {
    /// Mark the Mach number itself as held at its limit.
    pub(crate) fn with_clamped_mach(mut self, clamped: bool) -> Self {
        if clamped {
            self.status = MachStatus::Clamped;
        }
        self
    }
}

/// Error if `mach` is outside the range `0..=MACH_MAX` of the method.
pub fn check_mach(mach: f64) -> Result<()> {
    if (0.0..=MACH_MAX).contains(&mach) {
        return Ok(());
    }
    Err(FoilError::InvalidCondition(format!(
        "Mach number must be between 0 and {MACH_MAX} (got {mach}): the Karman-Tsien \
         correction holds for subsonic flow only"
    )))
}

/// Karman-Tsien rule at a Mach number held within `0..=MACH_MAX`.
pub(crate) struct KarmanTsien {
    mach: f64,
    clamped: bool,
    beta: f64,
    factor: f64,
}

impl KarmanTsien {
    pub fn new(mach: f64) -> Self {
        let m = mach.clamp(0.0, MACH_MAX);
        let beta = (1.0 - m * m).sqrt();
        Self {
            mach: m,
            clamped: check_mach(mach).is_err(),
            beta,
            factor: 0.5 * m * m / (1.0 + beta),
        }
    }

    /// Pressure coefficient for the incompressible value `cp_inc`.
    pub fn cp(&self, cp_inc: f64) -> f64 {
        if self.mach > MACH_MIN {
            cp_inc / (self.beta + self.factor * cp_inc).max(DENOMINATOR_MIN)
        } else {
            cp_inc
        }
    }

    /// Check of the surface pressures with the lowest value `cp_inc_min` of the
    /// incompressible ones (the rule is monotonic in it).
    pub fn check(&self, cp_inc_min: f64) -> MachCheck {
        let cp_min = self.cp(cp_inc_min);
        let compressible = self.mach > MACH_MIN;
        let cp_critical = compressible.then(|| critical_cp(self.mach));
        let held = compressible && self.beta + self.factor * cp_inc_min < DENOMINATOR_MIN;
        MachCheck {
            cp_min,
            cp_critical,
            mach_local_max: if compressible {
                local_mach(self.mach, cp_min)
            } else {
                0.0
            },
            status: if self.clamped || held {
                MachStatus::Clamped
            } else if cp_critical.is_some_and(|c| cp_min < c) {
                MachStatus::Supercritical
            } else {
                MachStatus::Subcritical
            },
        }
    }
}

/// Ratio of stagnation to static temperature at `mach`, from the energy equation of a
/// perfect gas.
fn temperature_ratio(mach: f64) -> f64 {
    1.0 + 0.5 * (GAMMA - 1.0) * mach * mach
}

/// Critical pressure coefficient at the free-stream Mach number `mach > 0`. With
/// `Cp = (p / p_inf - 1) / (GAMMA mach^2 / 2)` and `p ~ T^(GAMMA / (GAMMA - 1))` at constant
/// entropy, `p / p_inf` is the power of the ratio of the temperature ratios at `mach` and
/// at Mach one.
fn critical_cp(mach: f64) -> f64 {
    let p = (temperature_ratio(mach) / temperature_ratio(1.0)).powf(GAMMA / (GAMMA - 1.0));
    (p - 1.0) / (0.5 * GAMMA * mach * mach)
}

/// Local Mach number where the pressure coefficient is `cp` (inverse of the relation in
/// `critical_cp`); infinite at and below vacuum.
fn local_mach(mach: f64, cp: f64) -> f64 {
    let p = 1.0 + 0.5 * GAMMA * mach * mach * cp;
    if p <= 0.0 {
        return f64::INFINITY;
    }
    let t = temperature_ratio(mach) * p.powf(-(GAMMA - 1.0) / GAMMA);
    (2.0 * (t - 1.0).max(0.0) / (GAMMA - 1.0)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn critical_pressure_is_the_one_at_mach_one() {
        for m in [0.1, 0.3, 0.5, 0.7, 0.85] {
            assert!((local_mach(m, critical_cp(m)) - 1.0).abs() < 1e-12);
            // Undisturbed pressure: local Mach number of the free stream
            assert!((local_mach(m, 0.0) - m).abs() < 1e-12);
        }
        // At Mach one the free stream itself is critical
        assert!(critical_cp(1.0).abs() < 1e-12);
    }

    #[test]
    fn status_follows_the_lowest_pressure() {
        let status = |m: f64, cp: f64| KarmanTsien::new(m).check(cp).status;
        assert_eq!(status(0.0, -20.0), MachStatus::Subcritical);
        assert_eq!(status(0.5, -0.5), MachStatus::Subcritical);
        assert_eq!(status(0.5, -3.0), MachStatus::Supercritical);
        assert_eq!(status(0.5, -11.0), MachStatus::Clamped);
        assert_eq!(status(0.9, 0.0), MachStatus::Clamped);
        assert_eq!(KarmanTsien::new(0.0).check(-1.0).cp_critical, None);
    }

    #[test]
    fn mach_range() {
        assert!(check_mach(0.0).is_ok() && check_mach(MACH_MAX).is_ok());
        for m in [-0.1, 0.9, f64::NAN] {
            assert!(check_mach(m).is_err(), "{m}");
        }
    }
}
