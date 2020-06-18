//! Core typed units, mathematical conventions, precision primitives,
//! and provenance contracts for the Crosscap laboratory.

pub mod error;
pub mod units;

pub use error::{CrosscapError, Result};
pub use units::{
    AspectRatio, BoundaryCondition, CutoffScale, Length, MassRegulator,
    PrecisionProfile, SeamOrientation, SurfaceKind, TwistSector, Width,
};
