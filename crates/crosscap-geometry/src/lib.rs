//! Intrinsic quotient domains, orientation double covers, 3D embeddings,
//! pullback differential geometry, and tangent/normal frame transport.

pub mod embedding;
pub mod quotient;
pub mod transport;

pub use embedding::{
    EmbeddingDiagnostics, EmbeddingProfile, MetricTensor2, SurfacePoint3,
};
pub use quotient::{
    BoundaryLoopDesc, CoverLift, DomainPoint, QuotientDomain,
};
pub use transport::{
    FrameSample, FrameTransportResult, ParallelTransportEngine,
};
