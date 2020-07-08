//! Discrete algebraic topology for quotient surfaces and orientation double covers:
//! half-edge cell complexes, boundary cycle extraction, chain complexes,
//! orientability obstruction certificates, Z2 homology, and integral Smith Normal Form homology.

pub mod builders;
pub mod chains;
pub mod halfedge;
pub mod homology;

pub use builders::{
    build_degenerate_edge_mesh, build_disconnected_mesh, build_quotient_mesh,
    build_untwisted_seam_faulty_mobius, DoubleCoverMap, MeshSpec,
};
pub use chains::{
    assemble_chain_complex, extract_boundary_cycles, BoundaryCycle, ChainComplexReport,
    SparseBoundaryMatrix,
};
pub use halfedge::{EdgeRecord, FaceRecord, HalfEdgeComplex, HalfEdgeRecord, VertexRecord};
pub use homology::{
    certify_orientability, compute_homology, HomologyReport, OrientabilityCertificate,
};
