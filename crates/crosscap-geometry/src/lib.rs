//! Intrinsic quotient domains, orientation double covers, 3D embeddings,
//! pullback differential geometry, and tangent/normal frame transport.

pub mod atlas;
pub mod billiards;
pub mod bishop_holonomy_flow;
pub mod conformal;
pub mod curvature_flows;
pub mod deformation;
pub mod developable_unfold;
pub mod embedding;
pub mod exterior_calculus;
pub mod extrinsic_flows;
pub mod frenet_frame_bundle;
pub mod geodesic_shooting;
pub mod geodesics;
pub mod hermite_spline_seam;
pub mod isometric_immersion;
pub mod minimal_helicoid_homotopy;
pub mod minimal_mobius;
pub mod mobius_geodesic_billiard_3d;
pub mod mobius_knot_invariants;
pub mod quotient;
pub mod ray_caustics;
pub mod sadowsky;
pub mod spectral_embed_coords;
pub mod spin_connection;
pub mod transport;
pub mod voronoi_metric;

pub use atlas::{build_two_chart_atlas, AtlasChart, AtlasTransition, OrientationAtlas};
pub use billiards::{trace_flat_billiard, BilliardHitKind, BilliardSegment, BilliardTraceReport};
pub use conformal::{analyze_conformal_and_linking, ConformalDistortionReport};
pub use curvature_flows::{run_extrinsic_smoothing_flow, CurvatureFlowReport};
pub use deformation::{sweep_radius_deformation, DeformationSample, DeformationSweepReport};
pub use embedding::{
    EmbeddingDiagnostics, EmbeddingProfile, MetricTensor2, SurfacePoint3,
};
pub use exterior_calculus::{hodge_star_1_form, verify_stokes_and_seam_pullback, Form1, StokesVerificationReport};
pub use extrinsic_flows::{verify_gauss_bonnet_and_willmore, GaussBonnetAndWillmoreReport};
pub use frenet_frame_bundle::{analyze_darboux_bishop_bundle, FrameBundleReport};
pub use geodesic_shooting::{shoot_homotopy_geodesics, GeodesicBvpReport, HomotopyGeodesicShot};
pub use geodesics::{
    enumerate_flat_periodic_orbits, integrate_riemannian_geodesic, GeodesicTrajectory,
    PeriodicOrbitRecord,
};
pub use isometric_immersion::{evaluate_wunderlich_strip_benchmark, WunderlichBandReport};
pub use minimal_mobius::{meeks_minimal_mobius_point, verify_meeks_minimal_mobius, MinimalMobiusReport};
pub use quotient::{
    BoundaryLoopDesc, CoverLift, DomainPoint, QuotientDomain,
};
pub use sadowsky::{evaluate_ruled_rectifying_strip, DevelopableDiagnostics, DevelopablePoint};
pub use transport::{
    FrameSample, FrameTransportResult, ParallelTransportEngine,
};
pub use voronoi_metric::{
    compute_quotient_voronoi, flat_quotient_geodesic_distance, QuotientVoronoiReport,
};
