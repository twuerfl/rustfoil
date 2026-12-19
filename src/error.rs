// SPDX-License-Identifier: MIT OR Apache-2.0

//! Error types for RustFoil.

use thiserror::Error;

pub type Result<T> = std::result::Result<T, FoilError>;

#[derive(Debug, Error)]
pub enum FoilError {
    #[error("Geometry error: {0}")]
    Geometry(String),

    #[error("Invalid NACA specification '{0}': {1}")]
    InvalidNaca(String, String),

    #[error("Linear solver error: {0}")]
    LinearSolver(String),

    #[error("Aerodynamic solver did not converge: {0}")]
    Convergence(String),

    #[error("Invalid operating condition: {0}")]
    InvalidCondition(String),

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
}
