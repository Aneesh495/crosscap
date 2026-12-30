//! Discrete algebraic topology for quotient surfaces and orientation double covers:
//! half-edge cell complexes, boundary cycle extraction, chain complexes,
//! orientability obstruction certificates, Z2 homology, and integral Smith Normal Form homology.

pub mod alexander_duality;
pub mod barycentric_dual;
pub mod braid_twist_group;
pub mod boundary_labels;
pub mod builders;
pub mod cech_nerve;
pub mod chains;
pub mod cohomology;
pub mod cohomology_ring;
pub mod covering_tower;
pub mod discrete_exterior_complex;
pub mod finite_filtration;
pub mod halfedge;
pub mod homology;
pub mod lefschetz_fixed_point;
pub mod mayer_vietoris;
pub mod morse_smale_strip;
pub mod persistent_homology;
pub mod lower_star_betti;
pub mod pin_structures;
pub mod reidemeister_chain;
pub mod simplicial_cover;
pub mod simplicial_sheaf;
pub mod spectral_sequence_cover;
pub mod spin_pin_bordism;
pub mod subdivision;
pub mod twisted_homology;

pub use alexander_duality::{analyze_mod2_intersection_form, IntersectionPairingReport};
pub use barycentric_dual::{build_barycentric_dual, DualCellComplex};
pub use cech_nerve::{build_cech_good_cover_nerve, SimplicialNerve};
pub use covering_tower::{analyze_covering_tower, CoveringTowerLevel, CoveringTowerReport};
pub use persistent_homology::{
    compute_lower_star_persistence, PersistenceBarcodeReport, PersistencePair,
};
pub use lower_star_betti::{compute_lower_star_betti_curve, BettiLevel, LowerStarBettiCurve};
pub use pin_structures::{analyze_pin_structures, PinStructureSummary};
pub use simplicial_sheaf::{analyze_rank2_cellular_sheaf, CellularSheafReport, Mat2};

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
pub use lefschetz_fixed_point::{verify_simplicial_lefschetz_hopf_trace, LefschetzTraceReport};
pub use mayer_vietoris::{analyze_mayer_vietoris, MayerVietorisDecomposition};
pub use simplicial_cover::{
    compute_discrete_morse_summary, lift_longitudinal_loop_to_cover, DiscreteMorseSummary,
    PathLiftResult,
};
pub use subdivision::{extract_dual_graph, subdivide_1_to_4, DualGraphSummary};
pub use twisted_homology::{compute_twisted_homology, TwistedHomologyReport};
