//! Discrete algebraic topology for quotient surfaces and orientation double covers:
//! half-edge cell complexes, boundary cycle extraction, chain complexes,
//! orientability obstruction certificates, Z2 homology, and integral Smith Normal Form homology.

pub mod barycentric_dual;
pub mod builders;
pub mod chains;
pub mod cohomology;
pub mod halfedge;
pub mod homology;
pub mod mayer_vietoris;
pub mod simplicial_cover;
pub mod subdivision;
pub mod twisted_homology;

pub use barycentric_dual::{build_barycentric_dual, DualCellComplex};

pub use builders::{
    build_degenerate_edge_mesh, build_disconnected_mesh, build_quotient_mesh,
    build_untwisted_seam_faulty_mobius, DoubleCoverMap, MeshSpec,
};
pub use chains::{
    assemble_chain_complex, extract_boundary_cycles, BoundaryCycle, ChainComplexReport,
    SparseBoundaryMatrix,
};
pub use cohomology::{compute_stiefel_whitney_w1, StiefelWhitneyReport};
pub use halfedge::{EdgeRecord, FaceRecord, HalfEdgeComplex, HalfEdgeRecord, VertexRecord};
pub use homology::{
    certify_orientability, compute_homology, HomologyReport, OrientabilityCertificate,
};
pub use mayer_vietoris::{analyze_mayer_vietoris, MayerVietorisDecomposition};
pub use simplicial_cover::{
    compute_discrete_morse_summary, lift_longitudinal_loop_to_cover, DiscreteMorseSummary,
    PathLiftResult,
};
pub use subdivision::{extract_dual_graph, subdivide_1_to_4, DualGraphSummary};
pub use twisted_homology::{compute_twisted_homology, TwistedHomologyReport};
