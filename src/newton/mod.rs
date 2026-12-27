// SPDX-License-Identifier: MIT OR Apache-2.0

//! Simultaneous (Newton) viscous-inviscid coupling.
//!
//! Unknowns per boundary-layer node: `n` or `C_tau`, `theta` and the contour-signed mass
//! defect `M` (`M = -m` on the upper surface, `M = m` on the lower surface, `m = u_e delta*`
//! in the wake). The edge velocity follows from the interaction matrices of
//! `crate::interaction`, `gamma = gamma_inv + D M`, so the boundary-layer equations of
//! `crate::bl_equations` and the potential flow are solved together. Equations per node:
//!
//! - first node of each surface: stagnation-point similarity solution,
//! - every further surface or wake node: the three interval residuals from its upstream
//!   neighbour,
//! - first wake node: `theta` and `C_tau` from the two trailing-edge states (its mass defect
//!   is the sum of the trailing-edge values).
//!
//! The front stagnation point, the regime of each interval (laminar, transition, turbulent)
//! and the laminar fraction of the transition interval are updated between Newton steps.
//! The starting solution is a local march with the inviscid edge velocity.
//!
//! Modules: `start` (starting solutions), `stagnation` (stagnation point and the nodes next
//! to it), `transition` (regimes), `assembly` (residuals and Jacobian), `iteration` (Newton
//! loop with step control), `cache` (interaction matrices per incidence), `cascade`
//! (fallbacks, homotopy, continuation, sweeps), `result` (coefficients).

#![allow(clippy::needless_range_loop)] // index form is clearer for the coupled system

mod assembly;
mod cache;
mod cascade;
mod iteration;
mod multi;
mod quasi;
mod result;
mod stagnation;
mod start;
#[cfg(test)]
mod tests;
mod transition;

use cache::CachedSolver;
pub(crate) use cascade::{coupling_solver, point, solve_viscous, sweep_alpha};
use iteration::solve;
pub(crate) use multi::{multi_branches, multi_point};

use crate::airfoil::Airfoil;
use crate::bl_equations::{self as ble, Node, Params, Regime, Span};
use crate::boundary_layer::SurfaceBoundaryLayer;
use crate::interaction::Interaction;
use crate::panel::PanelSolver;
use crate::status::{Effort, NewtonAttempt};
use std::rc::Rc;

/// Lower limit of the shape factor of a valid surface state.
const H_MIN_SURFACE: f64 = 1.05;

/// Node of the coupled system.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NodeRef {
    Contour(usize),
    Wake(usize),
}

/// Converged (or last) state of the coupled solution.
#[derive(Debug, Clone)]
pub(crate) struct NewtonSolution {
    /// Viscous contour velocity (signed, contour direction).
    pub gamma: Vec<f64>,
    /// Boundary-layer state at every contour node.
    pub nodes: Vec<Node>,
    /// Turbulent flag of every contour node.
    pub turbulent: Vec<bool>,
    /// Wake nodes (node 0 at the trailing edge).
    pub wake: Vec<Node>,
    /// Last upper-surface node index (upper surface: `0..=stag_index`).
    pub stag_index: usize,
    /// Arc length of the front stagnation point.
    pub stag_s: f64,
    /// Arc length of transition from the stagnation point (upper, lower; infinite if laminar).
    pub s_tr: [f64; 2],
    pub converged: bool,
    pub iterations: usize,
    /// Largest relative update of `theta` and `delta*` in the last step.
    pub last_step: f64,
    /// How the solution was reached.
    pub attempt: NewtonAttempt,
    /// Final iterate, as starting state for a neighbouring operating point.
    pub state: NewtonState,
}

/// Unknowns, regimes and stagnation panel of a Newton iterate at incidence `alpha`.
#[derive(Debug, Clone)]
pub(crate) struct NewtonState {
    alpha: f64,
    x: Vec<f64>,
    regime: Vec<Regime>,
    stag_index: usize,
}

/// Starting solution of the Newton iteration.
#[derive(Clone, Copy)]
pub(crate) enum Start<'b> {
    /// Displacement-body boundary layer (upper, lower surface).
    Hybrid([&'b SurfaceBoundaryLayer; 2]),
    /// Converged state of a neighbouring operating point.
    Previous(&'b NewtonState),
    /// Local march with the inviscid edge velocity.
    March,
}

/// Converged boundary layers of an element with the arc lengths of their nodes, as
/// interpolation source of a starting solution (see `start::System::initial_stretched`).
#[derive(Clone, Copy)]
pub(crate) struct BlProfile<'b> {
    /// Contour arc lengths of the nodes.
    pub s: &'b [f64],
    /// Wake arc lengths of the wake nodes.
    pub wake_s: &'b [f64],
    pub sol: &'b NewtonSolution,
}

/// Coupled boundary-layer system of one element (the whole airfoil for a single element).
/// The unknowns `x` are the element's own; with several elements, the edge velocities also
/// depend on the mass defects of the others (`m_ext`), the interaction matrices then have
/// the global mass-defect columns (the element's own starting at `m_off`) and the element's
/// equations sit at row and column offset `x_off` of the global system.
struct System<'a> {
    airfoil: &'a Airfoil,
    inter: Rc<Interaction>,
    x_off: usize,
    m_off: usize,
    /// Mass defects in all global columns (the element's own entries are unused).
    m_ext: Vec<f64>,
    p: Params,
    n: usize,
    nw: usize,
    /// Forced transition arc length per side, measured from the stagnation point.
    xtr: [f64; 2],
    s_forced: [f64; 2],
    stag_index: usize,
    stag_s: f64,
    /// Whether the first node of each surface lies in the stagnation zone (see
    /// `first_interval`), and the stagnation panel this was determined for.
    stag_zone: [bool; 2],
    stag_zone_index: usize,
    /// Regime of the interval ending at each contour node (first nodes: laminar).
    regime: Vec<Regime>,
    x: Vec<f64>,
    gamma: Vec<f64>,
    uw: Vec<f64>,
    /// Reciprocal Courant number of the time terms in the Jacobian (0: Newton's method).
    inv_courant: f64,
    /// Smallest admissible shape factor in the wake.
    h_min_wake: f64,
}

impl<'a> System<'a> {
    fn dim(&self) -> usize {
        3 * self.n + 2 + 3 * (self.nw - 1)
    }

    /// Number of the element's own mass-defect columns.
    fn n_m(&self) -> usize {
        self.n + self.nw - 1
    }

    /// Number of global mass-defect columns.
    fn n_mg(&self) -> usize {
        self.inter.dgamma.ncols()
    }

    /// Changes of all global mass-defect columns for a Newton update `dx` of the element's
    /// own unknowns (the other elements' entries zero).
    fn dm_global(&self, dx: &[f64]) -> Vec<f64> {
        let mut d = vec![0.0; self.n_mg()];
        for c in 0..self.n_m() {
            d[self.m_off + c] = dx[self.m_col(c)];
        }
        d
    }

    /// Marks the mass-defect columns of the Jacobian (dense through the edge velocities).
    fn dense_columns(&self) -> Vec<bool> {
        let mut dense = vec![false; self.dim()];
        for c in 0..self.n_m() {
            dense[self.m_col(c)] = true;
        }
        dense
    }

    fn base(&self, r: NodeRef) -> usize {
        match r {
            NodeRef::Contour(i) => 3 * i,
            NodeRef::Wake(0) => 3 * self.n,
            NodeRef::Wake(k) => 3 * self.n + 2 + 3 * (k - 1),
        }
    }

    /// Position of mass-defect column `c` of the interaction matrices in `x`.
    fn m_col(&self, c: usize) -> usize {
        if c < self.n {
            3 * c + 2
        } else {
            self.base(NodeRef::Wake(c - self.n + 1)) + 2
        }
    }

    /// Interval ending at wake node `k`; wake arc lengths continue the surface arc length
    /// from the stagnation point (mean of both surfaces at the trailing edge).
    fn wake_span(&self, k: usize) -> Span {
        let s_te = 0.5 * self.airfoil.s[self.n - 1];
        let ws = &self.inter.wake.s;
        Span::new(s_te + ws[k - 1], s_te + ws[k])
    }

    fn upper(&self, i: usize) -> bool {
        i <= self.stag_index
    }

    /// Sign relating the contour velocity / mass defect to the boundary-layer values.
    fn sgn(&self, i: usize) -> f64 {
        if self.upper(i) { -1.0 } else { 1.0 }
    }

    /// Mass defect `m` of a node as a combination of entries of `x`.
    fn m_terms(&self, r: NodeRef) -> Vec<(usize, f64)> {
        match r {
            NodeRef::Contour(i) => vec![(3 * i + 2, self.sgn(i))],
            NodeRef::Wake(0) => vec![(3 * (self.n - 1) + 2, 1.0), (2, -1.0)],
            NodeRef::Wake(_) => vec![(self.base(r) + 2, 1.0)],
        }
    }

    /// Derivative of the edge velocity of a node with respect to global mass-defect column `c`.
    fn due_dm(&self, r: NodeRef, c: usize) -> f64 {
        match r {
            NodeRef::Contour(i) => self.sgn(i) * self.inter.dgamma[(i, c)],
            NodeRef::Wake(k) => self.inter.duw[(k, c)],
        }
    }

    /// Mass defects in all global columns.
    fn mvec(&self) -> Vec<f64> {
        let mut m = self.m_ext.clone();
        for c in 0..self.n_m() {
            m[self.m_off + c] = self.x[self.m_col(c)];
        }
        m
    }

    fn update_velocity(&mut self) {
        let m = self.mvec();
        let nm = m.len();
        self.gamma = (0..self.n)
            .map(|i| {
                self.inter.gamma_inv[i]
                    + (0..nm)
                        .map(|c| self.inter.dgamma[(i, c)] * m[c])
                        .sum::<f64>()
            })
            .collect();
        self.uw = (0..self.nw)
            .map(|k| {
                self.inter.uw_inv[k] + (0..nm).map(|c| self.inter.duw[(k, c)] * m[c]).sum::<f64>()
            })
            .collect();
    }

    fn node(&self, r: NodeRef) -> Node {
        let b = self.base(r);
        let m: f64 = self.m_terms(r).iter().map(|&(j, w)| w * self.x[j]).sum();
        let ue = match r {
            NodeRef::Contour(i) => self.sgn(i) * self.gamma[i],
            NodeRef::Wake(k) => self.uw[k],
        };
        Node {
            s1: self.x[b],
            theta: self.x[b + 1],
            m,
            ue,
        }
    }

    fn set_node(&mut self, r: NodeRef, s1: f64, theta: f64) {
        let b = self.base(r);
        self.x[b] = s1;
        self.x[b + 1] = theta;
    }

    /// Contour indices of both surfaces in marching order and their arc lengths from the
    /// stagnation point.
    fn sides(&self) -> [(Vec<usize>, Vec<f64>); 2] {
        let s = &self.airfoil.s;
        let up: Vec<usize> = (0..=self.stag_index).rev().collect();
        let lo: Vec<usize> = (self.stag_index + 1..self.n).collect();
        let xi = |idx: &[usize]| idx.iter().map(|&i| (s[i] - self.stag_s).abs()).collect();
        let (xu, xl) = (xi(&up), xi(&lo));
        [(up, xu), (lo, xl)]
    }

    /// Nodes following the similarity solution (`m` proportional to the possibly vanishing
    /// `u_e`, so relative changes of `delta*` mean nothing there).
    fn similarity_nodes(&self) -> Vec<NodeRef> {
        self.sides()
            .iter()
            .enumerate()
            .flat_map(|(side, (idx, _))| {
                idx[..self.first_interval(side)]
                    .iter()
                    .map(|&i| NodeRef::Contour(i))
            })
            .collect()
    }

    /// Index (station counted from the stagnation point) of the first turbulent node on
    /// each surface; the number of stations if the surface is laminar.
    fn transition_stations(&self) -> [usize; 2] {
        let sides = self.sides();
        let first = |idx: &Vec<usize>| {
            idx.iter()
                .position(|&i| self.is_turbulent(i))
                .unwrap_or(idx.len())
        };
        [first(&sides[0].0), first(&sides[1].0)]
    }

    fn is_turbulent(&self, i: usize) -> bool {
        matches!(self.regime[i], Regime::Transition | Regime::Turbulent)
    }

    /// `C_tau` a trailing-edge node contributes to the wake (laminar: value at transition).
    fn te_ctau(&self, i: usize) -> f64 {
        let nd = self.node(NodeRef::Contour(i));
        if self.is_turbulent(i) {
            nd.s1
        } else {
            ble::transition_ctau(nd.theta, nd.h().clamp(1.4, self.p.h_tr_max), nd.ue, &self.p)
        }
    }

    /// Interval on surface `side` (0 upper, 1 lower) between arc lengths `sa` and `sb`.
    fn span(&self, side: usize, sa: f64, sb: f64) -> Span {
        Span::new(sa, sb).with_forced(self.s_forced[side])
    }
}
