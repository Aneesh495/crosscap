//! Original sparse/dense linear algebra, matched P1 FEM and finite-difference
//! operators, quotient seam projection matrices, and generalized eigensolvers.

pub mod assembly;
pub mod double_cover_proj;
pub mod solver;
pub mod sparse;

pub use assembly::{
    assemble_fd_quotient, assemble_naive_untwisted_faulty, assemble_p1_quotient,
    AssembledOperator, FemAssemblyConfig,
};
pub use double_cover_proj::{compare_quotient_vs_double_cover, CoverComparisonReport};
pub use solver::{
    operator_spectral_residual_check, run_refinement_study, DegeneracyCluster, EigenSolveResult,
    GeneralizedEigenSolver, RefinementLevelResult, RefinementStudyResult,
};
pub use sparse::{CooMatrix, CsrMatrix, SymMatrix};
