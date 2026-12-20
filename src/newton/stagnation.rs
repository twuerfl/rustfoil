// SPDX-License-Identifier: MIT OR Apache-2.0

//! Front stagnation point: its panel and position, the stagnation zone (first nodes
//! following the similarity solution) and the sensitivity of the arc lengths to it.

use super::*;

/// Smallest distance of the stagnation point from a node, as a fraction of the panel.
const STAG_FRAC_MIN: f64 = 1e-6;

/// Nodes closer to the stagnation point than this fraction of the stagnation panel only
/// follow the similarity solution (see `System::first_interval`).
const STAG_ZONE: f64 = 0.2;
const STAG_ZONE_HYSTERESIS: f64 = 0.05;

impl System<'_> {
    /// Locate the stagnation point from the current contour velocity. Returns true if the
    /// node layout changed.
    pub(super) fn locate_stagnation(&mut self) -> bool {
        let n = self.n;
        let le = self.solver.airfoil.le_index;
        let lo = le.saturating_sub(n / 4).max(1);
        let hi = (le + n / 4).min(n - 3);
        // Keep the current panel while it encloses the sign change
        let cur = self.stag_index;
        if self.gamma[cur] <= 0.0 && self.gamma[cur + 1] >= 0.0 {
            self.update_stagnation_s();
            return false;
        }
        // Sign change closest to the previous stagnation point
        let mut best: Option<usize> = None;
        for i in lo..=hi {
            if self.gamma[i] < 0.0 && self.gamma[i + 1] >= 0.0 {
                let better = best.is_none_or(|b: usize| {
                    i.abs_diff(self.stag_index) < b.abs_diff(self.stag_index)
                });
                if better {
                    best = Some(i);
                }
            }
        }
        let i = best.unwrap_or(self.stag_index);
        let changed = i != self.stag_index;
        // Nodes changing surface keep their (laminar) state; the contour-oriented mass
        // defect changes sign
        for k in i.min(self.stag_index) + 1..=i.max(self.stag_index) {
            self.x[3 * k] = 0.0;
            self.x[3 * k + 2] = -self.x[3 * k + 2];
            self.regime[k] = Regime::Laminar;
        }
        self.stag_index = i;
        self.update_stagnation_s();
        changed
    }

    /// Stagnation-point arc length between the nodes `stag_index` and `stag_index + 1`
    /// (linear interpolation of the contour velocity).
    pub(super) fn update_stagnation_s(&mut self) {
        let s = &self.solver.airfoil.s;
        let i = self.stag_index;
        let frac = self.stagnation_fraction().0;
        self.stag_s = s[i] + frac * (s[i + 1] - s[i]);
        // Distances of the first nodes in panel lengths; switching the first interval is
        // not smooth, a hysteresis band keeps Newton from cycling across the threshold
        let fresh = self.stag_zone_index != i;
        for (zone, d) in self.stag_zone.iter_mut().zip([frac, 1.0 - frac]) {
            *zone = if fresh {
                d < STAG_ZONE
            } else if *zone {
                d < STAG_ZONE + STAG_ZONE_HYSTERESIS
            } else {
                d < STAG_ZONE - STAG_ZONE_HYSTERESIS
            };
        }
        self.stag_zone_index = i;
    }

    /// Position of the stagnation point within its panel, `|g0| / (|g0| + |g1|)` (linear
    /// interpolation; continuous within the hysteresis band of a slightly wrong sign), and
    /// its derivatives with respect to the two nodal velocities.
    fn stagnation_fraction(&self) -> (f64, f64, f64) {
        let i = self.stag_index;
        let (g0, g1) = (self.gamma[i], self.gamma[i + 1]);
        let (a0, a1) = (g0.abs(), g1.abs());
        let sum = a0 + a1;
        if sum < 1e-12 {
            return (0.5, 0.0, 0.0);
        }
        let frac = a0 / sum;
        if !(STAG_FRAC_MIN..=1.0 - STAG_FRAC_MIN).contains(&frac) {
            return (frac.clamp(STAG_FRAC_MIN, 1.0 - STAG_FRAC_MIN), 0.0, 0.0);
        }
        let d0 = g0.signum() * a1 / (sum * sum);
        let d1 = -g1.signum() * a0 / (sum * sum);
        (frac, d0, d1)
    }

    /// Re-initialise the first node of each surface (after a stagnation-point shift).
    pub(super) fn reset_first_nodes(&mut self) {
        let k = self.stagnation_gradient();
        for (side, (idx, xi)) in self.sides().into_iter().enumerate() {
            let mut nodes = vec![(idx[0], k)];
            if self.first_interval(side) == 2 {
                let ue = self.node(NodeRef::Contour(idx[1])).ue;
                nodes.push((idx[1], (ue / xi[1]).max(1e-6)));
            }
            for (i, k) in nodes {
                let ue = self.node(NodeRef::Contour(i)).ue;
                let st = ble::similarity_node(k, ue, self.p.re);
                self.set_node(NodeRef::Contour(i), 0.0, st.theta);
                self.x[3 * i + 2] = self.sgn(i) * st.m;
            }
        }
    }

    /// Velocity gradient `du_e/ds` at the stagnation point from the two enclosing nodes.
    fn stagnation_gradient(&self) -> f64 {
        let i = self.stag_index;
        let s = &self.solver.airfoil.s;
        ((self.gamma[i + 1] - self.gamma[i]) / (s[i + 1] - s[i])).max(1e-6)
    }

    /// First boundary-layer interval of surface `side`: 2 if the first node lies within
    /// `STAG_ZONE` panel lengths of the stagnation point (the interval to it would be
    /// singular), else 1.
    pub(super) fn first_interval(&self, side: usize) -> usize {
        if self.stag_zone[side] { 2 } else { 1 }
    }

    /// Derivative of the stagnation-point arc length with respect to every mass-defect
    /// column (through the velocities of the two nodes enclosing the stagnation point).
    pub(super) fn stagnation_sensitivity(&self) -> Vec<f64> {
        let i = self.stag_index;
        let nm = self.n_m();
        let h = self.solver.airfoil.s[i + 1] - self.solver.airfoil.s[i];
        let (_, f0, f1) = self.stagnation_fraction();
        let (d0, d1) = (h * f0, h * f1);
        (0..nm)
            .map(|c| d0 * self.inter.dgamma[(i, c)] + d1 * self.inter.dgamma[(i + 1, c)])
            .collect()
    }
}
