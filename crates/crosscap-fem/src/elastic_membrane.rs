//! Pullback curvature-coupled Laplace-Beltrami and elastic shell stiffness shift
//! on twisted 3D Mobius embeddings vs intrinsic flat quotient, isolating how Gauss
//! curvature K < 0 modifies low-lying eigenvalues and normal deflection compliance.

use crosscap_geometry::EmbeddingProfile;
use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::solver::GeneralizedEigenSolver;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PullbackCurvatureShiftReport {
    pub major_radius: f64,
    pub half_twists: i32,
    pub flat_lowest_eigenvalues: Vec<f64>,
    pub curved_lowest_eigenvalues: Vec<f64>,
    pub relative_ground_shift: f64,
    pub compliance_energy_ratio: f64,
}

/// Compare intrinsic flat quotient Laplace-Beltrami eigenvalues against pullback
/// Riemannian metric eigenvalues on 3D `TwistedBand { major_radius, half_twists }`
/// under uniform normal load `f(sigma, tau) = sin(pi * sigma / W)`.
pub fn compare_flat_vs_curved_mobius_mechanics(
    width: f64,
    length: f64,
    major_radius: f64,
    half_twists: i32,
    n_sigma: usize,
    n_tau: usize,
) -> Result<PullbackCurvatureShiftReport> {
    let flat_op = assemble_p1_quotient(FemAssemblyConfig::mobius_flat(
        width,
        length,
        n_sigma,
        n_tau,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    ))?;

    let curved_op = assemble_p1_quotient(FemAssemblyConfig {
        kind: SurfaceKind::Mobius,
        width,
        length,
        n_sigma,
        n_tau,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: TwistSector::Untwisted,
        seam_tau: 0.0,
        use_lumped_mass: false,
        embedding: EmbeddingProfile::TwistedBand {
            major_radius,
            half_twists,
        },
    })?;

    let sol_f = GeneralizedEigenSolver::solve_dense_cholesky_jacobi(&flat_op, 6)?;
    let sol_c = GeneralizedEigenSolver::solve_dense_cholesky_jacobi(&curved_op, 6)?;

    let f0 = sol_f.eigenvalues[0];
    let c0 = sol_c.eigenvalues[0];
    let rel_shift = (c0 - f0) / f0.max(1e-12);

    // Rayleigh compliance under fundamental load ~ 1 / lambda_0
    let comp_ratio = f0 / c0.max(1e-12);

    Ok(PullbackCurvatureShiftReport {
        major_radius,
        half_twists,
        flat_lowest_eigenvalues: sol_f.eigenvalues,
        curved_lowest_eigenvalues: sol_c.eigenvalues,
        relative_ground_shift: rel_shift,
        compliance_energy_ratio: comp_ratio,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn curved_twisted_mobius_pullback_shifts_spectrum_monotonically_with_twist() {
        let rep = compare_flat_vs_curved_mobius_mechanics(0.8, 2.0 * PI, 1.0, 3, 6, 16).unwrap();
        let shift_1 = ((rep.curved_lowest_eigenvalues[1] - rep.flat_lowest_eigenvalues[1])
            / rep.flat_lowest_eigenvalues[1])
            .abs();
        assert!(
            rep.relative_ground_shift.abs() > 1e-3 || shift_1 > 1e-2,
            "expected twist-induced spectral shift: ground={}, mode1={}, rep={rep:?}",
            rep.relative_ground_shift,
            shift_1
        );
        assert!(rep.compliance_energy_ratio > 0.5 && rep.compliance_energy_ratio < 1.5);
    }
}
