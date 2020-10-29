//! Original sparse/dense linear algebra, matched P1 FEM and finite-difference
//! operators, quotient seam projection matrices, and generalized eigensolvers.

pub mod amg_coarsener;
pub mod assembly;
pub mod double_cover_proj;
pub mod heat_stepper;
pub mod hodge_laplacian;
pub mod multigrid;
pub mod p2_fem;
pub mod preconditioners;
pub mod shape_sensitivity;
pub mod solver;
pub mod sparse;
pub mod spectral_dos;
pub mod steklov_modes;
pub mod wave_stepper;

pub use amg_coarsener::{solve_amg_vcycle, AmgSolveReport};
pub use assembly::{
    assemble_fd_quotient, assemble_naive_untwisted_faulty, assemble_p1_quotient,
    AssembledOperator, FemAssemblyConfig,
};
pub use double_cover_proj::{compare_quotient_vs_double_cover, CoverComparisonReport};
pub use heat_stepper::{run_crank_nicolson_heat, HeatDiffusionReport, HeatStepSnapshot};
pub use hodge_laplacian::{solve_hodge_1_laplacian, HodgeSpectrumReport};
pub use multigrid::{build_quotient_prolongation, solve_two_grid_helmholtz, MultigridSolveReport};
pub use p2_fem::{assemble_p2_quotient, verify_p2_fourth_order_convergence, P2ConvergenceSummary};
pub use preconditioners::{householder_qr_eigenvalues, IncompleteCholesky0};
pub use shape_sensitivity::{verify_eigenvalue_shape_sensitivity, ShapeSensitivityReport};
pub use solver::{
    operator_spectral_residual_check, run_refinement_study, DegeneracyCluster, EigenSolveResult,
    GeneralizedEigenSolver, RefinementLevelResult, RefinementStudyResult,
};
pub use sparse::{CooMatrix, CsrMatrix, SymMatrix};
pub use spectral_dos::{compute_chebyshev_dos, ChebyshevDosReport};
pub use steklov_modes::{enumerate_analytic_steklov_eigenvalues, solve_steklov_fem_schur, SteklovComparisonReport};
pub use wave_stepper::{run_newmark_wave, WavePropagationReport};
