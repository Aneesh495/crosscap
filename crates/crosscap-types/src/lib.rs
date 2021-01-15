//! Core typed units, mathematical conventions, precision primitives,
//! and provenance contracts for the Crosscap laboratory.

pub mod bigfloat;
pub mod chebyshev_poly;
pub mod complex_dd;
pub mod complex_qd;
pub mod continued_fraction;
pub mod contracts;
pub mod dd_real;
pub mod error;
pub mod fast_fourier;
pub mod interval;
pub mod lattice_sum_qd;
pub mod manifest;
pub mod multi_index;
pub mod polynomial;
pub mod qd_real;
pub mod rational;
pub mod rational_matrix;
pub mod rational_poly;
pub mod series;
pub mod tensor2d;
pub mod units;

pub use bigfloat::BigFloat;
pub use complex_dd::{evaluate_jacobi_thetas_dd, JacobiThetaTriple};
pub use complex_qd::{evaluate_jacobi_thetas_pure_imag_qd, pi_qd_212, sin_cos_qd, QdComplex};
pub use contracts::{DeterministicRng, ResourceLimits, ToleranceProfile};
pub use dd_real::{quick_two_sum, two_prod, two_sum, DdComplex, DdReal, NeumaierSum};
pub use error::{CrosscapError, Result};
pub use interval::{next_down_f64, next_up_f64, Interval64, IntervalComplex};
pub use manifest::{
    canonical_json_sha256, sha256_hex, AcceptanceBundle, ConventionsManifest, EnvironmentRecord,
    GateRecord, GateStatus, SourceInputsManifest,
};
pub use polynomial::{composite_gl_integrate_dd, eval_legendre_dd, gauss_legendre_rule_dd, Poly64};
pub use qd_real::QdReal;
pub use rational::{exact_strip_frequency_coeff, BigRational};
pub use rational_matrix::RationalMatrix;
pub use series::{richardson_extrapolate, wynn_epsilon_accelerate, PowerSeries};
pub use tensor2d::{Christoffel2, Jacobian2, RiemannianMetric2};
pub use units::{
    AspectRatio, BoundaryCondition, CutoffScale, Length, MassRegulator, PrecisionProfile,
    SeamOrientation, SurfaceKind, TwistSector, Width,
};
