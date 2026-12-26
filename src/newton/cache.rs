// SPDX-License-Identifier: MIT OR Apache-2.0

//! Interaction matrices kept per angle of attack while the attempts of a cascade run. They
//! depend on geometry and incidence only (not on Reynolds number, homotopy parameters or
//! starting solution), and most attempts at a point use the same incidence.

use super::start::wake_nodes;
use crate::interaction::Interaction;
use crate::multi::MultiPanelSolver;
use crate::panel::PanelSolver;
use std::cell::RefCell;
use std::rc::Rc;

/// Largest number of angles kept (the least recently used one is dropped): the continuation
/// in incidence halves its steps and so returns to a few angles; more would only cost
/// memory (up to some megabytes per angle for several elements).
const MAX_ANGLES: usize = 6;

/// Values per angle of attack, most recently used last.
struct AngleCache<T>(RefCell<Vec<(f64, T)>>);

impl<T: Clone> AngleCache<T> {
    fn new() -> Self {
        Self(RefCell::new(Vec::new()))
    }

    /// Value at exactly `alpha`, from `build` if not kept.
    fn get(&self, alpha: f64, build: impl FnOnce() -> T) -> T {
        let mut kept = self.0.borrow_mut();
        let entry = match kept.iter().position(|(a, _)| *a == alpha) {
            Some(k) => kept.remove(k),
            None => {
                if kept.len() == MAX_ANGLES {
                    kept.remove(0);
                }
                (alpha, build())
            }
        };
        let value = entry.1.clone();
        kept.push(entry);
        value
    }
}

/// Panel solver of a single element with its interaction matrices.
pub(super) struct CachedSolver<'a> {
    pub solver: &'a PanelSolver,
    cache: AngleCache<Rc<Interaction>>,
}

impl<'a> CachedSolver<'a> {
    pub fn new(solver: &'a PanelSolver) -> Self {
        Self {
            solver,
            cache: AngleCache::new(),
        }
    }

    pub fn interaction(&self, alpha_deg: f64) -> Rc<Interaction> {
        self.cache.get(alpha_deg, || {
            let n_wake = wake_nodes(self.solver.n_nodes);
            Rc::new(self.solver.interaction(alpha_deg, n_wake))
        })
    }
}

/// Panel solver of a multi-element airfoil with the interaction matrices of its elements.
pub(super) struct CachedMultiSolver<'a> {
    pub solver: &'a MultiPanelSolver,
    cache: AngleCache<Vec<Rc<Interaction>>>,
}

impl<'a> CachedMultiSolver<'a> {
    pub fn new(solver: &'a MultiPanelSolver) -> Self {
        Self {
            solver,
            cache: AngleCache::new(),
        }
    }

    pub fn interactions(&self, alpha_deg: f64) -> Vec<Rc<Interaction>> {
        self.cache.get(alpha_deg, || {
            let els = &self.solver.geometry.elements;
            let n_wake: Vec<usize> = els.iter().map(|e| wake_nodes(e.points.len())).collect();
            let inters = self.solver.interactions(alpha_deg, &n_wake);
            inters.into_iter().map(Rc::new).collect()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_the_angles_used_last() {
        let cache = AngleCache::new();
        let built = RefCell::new(0);
        let get = |a: f64| {
            cache.get(a, || {
                *built.borrow_mut() += 1;
                2.0 * a
            })
        };
        for a in [4.0, 2.0, 4.0, 3.0, 4.0] {
            assert_eq!(get(a), 2.0 * a);
        }
        assert_eq!(*built.borrow(), 3);
        for k in 0..MAX_ANGLES {
            get(10.0 + k as f64);
        }
        assert_eq!(cache.0.borrow().len(), MAX_ANGLES);
        get(4.0);
        assert_eq!(*built.borrow(), 3 + MAX_ANGLES + 1);
    }
}
