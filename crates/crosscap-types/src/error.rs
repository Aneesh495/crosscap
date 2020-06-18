//! Structured error taxonomy for Crosscap geometry, topology, FEM, and verification.

use thiserror::Error;

/// Canonical result type for Crosscap operations.
pub type Result<T> = std::result::Result<T, CrosscapError>;

/// Errors arising from invalid geometry, topological defects, numerical instability,
/// or failed semantic verification.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum CrosscapError {
    /// Physical or coordinate parameter outside valid mathematical bounds.
    #[error("invalid parameter '{name}': {reason}")]
    InvalidParameter { name: String, reason: String },

    /// Singular embedding parametrization or detected self-intersection.
    #[error("degenerate embedding ({profile}): {reason}")]
    DegenerateEmbedding { profile: String, reason: String },

    /// Topological defect in cell complex, boundary cycles, or seam pairing.
    #[error("topological defect: {0}")]
    TopologicalDefect(String),

    /// Numerical solver failed to converge, encountered non-finite output,
    /// or violated condition-number tolerance.
    #[error("numerical failure in {stage}: {reason}")]
    NumericalFailure { stage: String, reason: String },

    /// Resource ceiling (mesh cell count, memory, iteration budget, or queue) exceeded.
    #[error("resource budget exceeded for {resource}: requested {requested}, limit {limit}")]
    BudgetExceeded {
        resource: String,
        requested: usize,
        limit: usize,
    },

    /// Verification mismatch or semantic rejection.
    #[error("verification rejected ({gate}): {reason}")]
    VerificationRejected { gate: String, reason: String },

    /// Serialization or filesystem I/O error.
    #[error("io/serialization error: {0}")]
    Io(String),
}

impl From<std::io::Error> for CrosscapError {
    fn from(err: std::io::Error) -> Self {
        CrosscapError::Io(err.to_string())
    }
}

impl From<serde_json::Error> for CrosscapError {
    fn from(err: serde_json::Error) -> Self {
        CrosscapError::Io(err.to_string())
    }
}
