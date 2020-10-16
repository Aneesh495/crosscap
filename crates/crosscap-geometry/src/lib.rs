//! Intrinsic quotient domains, orientation double covers, 3D embeddings,
//! pullback differential geometry, and tangent/normal frame transport.

pub mod atlas;
pub mod billiards;
pub mod conformal;
pub mod deformation;
pub mod embedding;
pub mod extrinsic_flows;
pub mod geodesics;
pub mod quotient;
pub mod sadowsky;
pub mod transport;

pub use atlas::{build_two_chart_atlas, AtlasChart, AtlasTransition, OrientationAtlas};
pub use billiards::{trace_flat_billiard, BilliardHitKind, BilliardSegment, BilliardTraceReport};
pub use conformal::{analyze_conformal_and_linking, ConformalDistortionReport};
pub use deformation::{sweep_radius_deformation, DeformationSample, DeformationSweepReport};
pub use embedding::{
    EmbeddingDiagnostics, EmbeddingProfile, MetricTensor2, SurfacePoint3,
};
pub use extrinsic_flows::{verify_gauss_bonnet_and_willmore, GaussBonnetAndWillmoreReport};
pub use geodesics::{
    enumerate_flat_periodic_orbits, integrate_riemannian_geodesic, GeodesicTrajectory,
    PeriodicOrbitRecord,
};
pub use quotient::{
    BoundaryLoopDesc, CoverLift, DomainPoint, QuotientDomain,
};
pub use sadowsky::{evaluate_ruled_rectifying_strip, DevelopableDiagnostics, DevelopablePoint};
pub use transport::{
    FrameSample, FrameTransportResult, ParallelTransportEngine,
};
