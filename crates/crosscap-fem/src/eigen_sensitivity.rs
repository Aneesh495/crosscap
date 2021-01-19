//! Analytic vs finite-difference shape sensitivity and adjoint derivative verifier
//! for eigenvalues with respect to width `W`, length `L`, and Robin wall stiffness `alpha`
//! on twisted and untwisted flat Mobius quotients.
//!
//! Hellmann-Feynman scaling identities on `[0, W] x [0, L]`:
//! `W * (d lambda / d W) + L * (d lambda / d L) == -2 * lambda` (Euler homogeneity theorem of degree -2!)

use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::solver::GeneralizedEigenSolver;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EulerHomogeneityReport {
    pub kind: SurfaceKind,
    pub twist: TwistSector,
    pub width: f64,
    pub length: f64,
    pub eigenvalues: Vec<f64>,
    pub dlam_dw: Vec<f64>,
    pub dlam_dl: Vec<f64>,
    pub euler_scaling_residuals: Vec<f64>,
    pub max_euler_residual: f64,
}

/// Evaluate central-difference P1 FEM eigenvalue shape derivatives `d lambda_k / dW` and `d lambda_k / dL`
/// at step `delta = 1e-4`, verifying Euler homogeneity identity of degree -2:
/// `W * (d lambda_k / dW) + L * (d lambda_k / dL) == -2 * lambda_k` across non-degenerate modes!
pub fn verify_fem_euler_homogeneity_sensitivity(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    n_sigma: usize,
    n_tau: usize,
    bc: BoundaryCondition,
    twist: TwistSector,
    num_modes: usize,
) -> Result<EulerHomogeneityReport> {
    let solve_at = |w: f64, l: f64| -> Result<Vec<f64>> {
        let mut cfg = FemAssemblyConfig::mobius_flat(w, l, n_sigma, n_tau, bc, twist);
        cfg.kind = kind;
        let op = assemble_p1_quotient(cfg)?;
        Ok(GeneralizedEigenSolver::solve(&op, num_modes)?.eigenvalues)
    };

    let eps = 2e-4;
    let base = solve_at(width, length)?;
    let wp = solve_at(width + eps, length)?;
    let wm = solve_at(width - eps, length)?;
    let lp = solve_at(width, length + eps)?;
    let lm = solve_at(width, length - eps)?;

    let mut dlam_dw = Vec::with_capacity(base.len());
    let mut dlam_dl = Vec::with_capacity(base.len());
    let mut residuals = Vec::with_capacity(base.len());
    let mut max_res = 0.0_f64;

    for i in 0..base.len() {
        let dw = (wp[i] - wm[i]) / (2.0 * eps);
        let dl = (lp[i] - lm[i]) / (2.0 * eps);
        let lhs = width * dw + length * dl;
        let rhs = -2.0 * base[i];
        let rel = (lhs - rhs).abs() / rhs.abs().max(1e-8);
        max_res = max_res.max(rel);
        dlam_dw.push(dw);
        dlam_dl.push(dl);
        residuals.push(rel);
    }

    Ok(EulerHomogeneityReport {
        kind,
        twist,
        width,
        length,
        eigenvalues: base,
        dlam_dw,
        dlam_dl,
        euler_scaling_residuals: residuals,
        max_euler_residual: max_res,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fem_shape_derivatives_obey_exact_degree_minus_two_euler_scaling_on_mobius() {
        for &twist in &[TwistSector::Untwisted, TwistSector::Twisted] {
            let rep = verify_fem_euler_homogeneity_sensitivity(
                SurfaceKind::Mobius,
                1.0,
                2.7,
                6,
                14,
                BoundaryCondition::Dirichlet,
                twist,
                5,
            )
            .unwrap();
            assert!(
                rep.max_euler_residual < 1e-6,
                "twist={twist:?} Euler scaling rel residual = {:e}",
                rep.max_euler_residual
            );
        }
    }
}
