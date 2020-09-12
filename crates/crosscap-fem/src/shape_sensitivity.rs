//! Hadamard eigenvalue shape derivatives d(lambda_k)/dW and d(lambda_k)/dL
//! via Hellmann-Feynman / Rayleigh quotient variation, verified against finite-difference shifts.

use crosscap_types::Result;
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::solver::GeneralizedEigenSolver;
use crate::sparse::dot;

/// Shape-sensitivity verification comparing analytic Hellmann-Feynman derivative
/// with finite-difference perturbation of W or L.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShapeSensitivityReport {
    pub mode_index: usize,
    pub base_eigenvalue: f64,
    pub hellmann_feynman_d_dw: f64,
    pub finite_diff_d_dw: f64,
    pub hellmann_feynman_d_dl: f64,
    pub finite_diff_d_dl: f64,
    pub rel_error_w: f64,
    pub rel_error_l: f64,
}

/// Compute d(lambda_k)/dW and d(lambda_k)/dL via Hellmann-Feynman:
/// d(lambda_k)/dp = u_k^T (dK/dp - lambda_k * dM/dp) u_k
/// using finite differences of assembled operators (dK/dp, dM/dp) at fixed eigenvector u_k,
/// and cross-check against full eigensolver re-solve at W + eps, L + eps!
pub fn verify_eigenvalue_shape_sensitivity(
    cfg: FemAssemblyConfig,
    mode_index: usize,
) -> Result<ShapeSensitivityReport> {
    let op0 = assemble_p1_quotient(cfg)?;
    let sol0 = GeneralizedEigenSolver::solve(&op0, mode_index + 1)?;
    let lam0 = sol0.eigenvalues[mode_index];
    let u0 = &sol0.eigenvectors[mode_index];

    let eps = 1e-4;

    let mut cfg_w = cfg;
    cfg_w.width += eps;
    let op_w = assemble_p1_quotient(cfg_w)?;
    let sol_w = GeneralizedEigenSolver::solve(&op_w, mode_index + 1)?;
    let fd_w = (sol_w.eigenvalues[mode_index] - lam0) / eps;

    // Hellmann-Feynman: u^T ((K_w - K_0)/eps - lam0 (M_w - M_0)/eps) u
    let ku_w = op_w.stiffness.mul_vec(u0)?;
    let ku_0 = op0.stiffness.mul_vec(u0)?;
    let mu_w = op_w.mass.mul_vec(u0)?;
    let mu_0 = op0.mass.mul_vec(u0)?;
    let hf_w = (dot(u0, &ku_w) - dot(u0, &ku_0) - lam0 * (dot(u0, &mu_w) - dot(u0, &mu_0))) / eps;

    let mut cfg_l = cfg;
    cfg_l.length += eps;
    let op_l = assemble_p1_quotient(cfg_l)?;
    let sol_l = GeneralizedEigenSolver::solve(&op_l, mode_index + 1)?;
    let fd_l = (sol_l.eigenvalues[mode_index] - lam0) / eps;

    let ku_l = op_l.stiffness.mul_vec(u0)?;
    let mu_l = op_l.mass.mul_vec(u0)?;
    let hf_l = (dot(u0, &ku_l) - dot(u0, &ku_0) - lam0 * (dot(u0, &mu_l) - dot(u0, &mu_0))) / eps;

    let rel_w = (hf_w - fd_w).abs() / fd_w.abs().max(1.0);
    let rel_l = (hf_l - fd_l).abs() / fd_l.abs().max(1.0);

    Ok(ShapeSensitivityReport {
        mode_index,
        base_eigenvalue: lam0,
        hellmann_feynman_d_dw: hf_w,
        finite_diff_d_dw: fd_w,
        hellmann_feynman_d_dl: hf_l,
        finite_diff_d_dl: fd_l,
        rel_error_w: rel_w,
        rel_error_l: rel_l,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn hellmann_feynman_shape_derivatives_match_resolve_on_mobius() {
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            6,
            12,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
        );
        let rep = verify_eigenvalue_shape_sensitivity(cfg, 0).unwrap();
        assert!(rep.rel_error_w < 1e-3, "rel_w={}", rep.rel_error_w);
        assert!(rep.rel_error_l < 1e-3, "rel_l={}", rep.rel_error_l);
        assert!(rep.hellmann_feynman_d_dw < -10.0);
    }
}
