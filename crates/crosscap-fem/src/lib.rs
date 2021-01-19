//! Original sparse/dense linear algebra, matched P1 FEM and finite-difference
//! operators, quotient seam projection matrices, and generalized eigensolvers.

pub mod adaptive_refinement;
pub mod amg_coarsener;
pub mod assembly;
pub mod biharmonic_plate;
pub mod curved_shell_stiffness;
pub mod double_cover_proj;
pub mod dtn_calderon;
pub mod eigen_deflation;
pub mod eigen_sensitivity;
pub mod elastic_membrane;
pub mod heat_stepper;
pub mod helmholtz_absorber;
pub mod helmholtz_greens;
pub mod hodge_laplacian;
pub mod maxwell_cavity_2d;
pub mod multigrid;
pub mod nedelec_edge;
pub mod p2_fem;
pub mod p3_cubic_fem;
pub mod preconditioners;
pub mod raviart_thomas;
pub mod shape_sensitivity;

#[cfg(test)]
mod topology_link {
    pub use crosscap_topology::{build_quotient_mesh, MeshSpec};
}

pub(crate) mod topology_export {
    pub use crosscap_topology::compute_homology;
    #[cfg(test)]
    pub use crosscap_topology::{build_quotient_mesh, MeshSpec};
}
pub mod solver;
pub mod sparse;
pub mod spectral_collocation;
pub mod spectral_dos;
pub mod spectral_projector;
pub mod steklov_modes;
pub mod stokes_darcy_strip;
pub mod wave_stepper;

pub use adaptive_refinement::{evaluate_eigenmode_residual_indicator, AdaptiveIndicatorReport};
pub use amg_coarsener::{solve_amg_vcycle, AmgSolveReport};
pub use assembly::{
    assemble_fd_quotient, assemble_naive_untwisted_faulty, assemble_p1_quotient,
    AssembledOperator, FemAssemblyConfig,
};
pub use double_cover_proj::{compare_quotient_vs_double_cover, CoverComparisonReport};
pub use dtn_calderon::{construct_calderon_dtn_operator, CalderonDtnReport};
pub use elastic_membrane::{compare_flat_vs_curved_mobius_mechanics, PullbackCurvatureShiftReport};
pub use heat_stepper::{run_crank_nicolson_heat, HeatDiffusionReport, HeatStepSnapshot};
pub use helmholtz_greens::{verify_helmholtz_reciprocity, HelmholtzGreenReport};
pub use hodge_laplacian::{solve_hodge_1_laplacian, HodgeSpectrumReport};
pub use multigrid::{build_quotient_prolongation, solve_two_grid_helmholtz, MultigridSolveReport};
pub use nedelec_edge::{solve_nedelec_whitney_cavity, NedelecEdgeReport};
pub use p2_fem::{assemble_p2_quotient, verify_p2_fourth_order_convergence, P2ConvergenceSummary};
pub use preconditioners::{householder_qr_eigenvalues, IncompleteCholesky0};
pub use raviart_thomas::{solve_mixed_rt0_quotient, MixedRt0Report};
pub use shape_sensitivity::{verify_eigenvalue_shape_sensitivity, ShapeSensitivityReport};
pub use solver::{
    operator_spectral_residual_check, run_refinement_study, DegeneracyCluster, EigenSolveResult,
    GeneralizedEigenSolver, RefinementLevelResult, RefinementStudyResult,
};
pub use sparse::{CooMatrix, CsrMatrix, SymMatrix};
pub use spectral_dos::{compute_chebyshev_dos, ChebyshevDosReport};
pub use spectral_projector::{extract_interior_spectrum_subspace, InteriorClusterReport};
pub use steklov_modes::{enumerate_analytic_steklov_eigenvalues, solve_steklov_fem_schur, SteklovComparisonReport};
pub use wave_stepper::{run_newmark_wave, WavePropagationReport};
