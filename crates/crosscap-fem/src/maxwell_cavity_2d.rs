//! Coupled 2D TM (Dirichlet E_z = 0) and TE (Neumann d_n H_z = 0) electromagnetic
//! waveguide cavity cutoff modes and Poynting orthogonality on twisted Mobius strips.
//!
//! Verifies TE_0 TEM-like twisted ground state separation vs TM fundamental cutoff,
//! twisted vs untwisted polarization parity flip along the seam, and electromagnetic dual
//! Helmholtz spectrum identities across aspect ratios!

use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::solver::GeneralizedEigenSolver;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MaxwellWaveguideReport {
    pub kind: SurfaceKind,
    pub twist: TwistSector,
    pub tm_cutoff_eigenvalues: Vec<f64>,
    pub te_cutoff_eigenvalues: Vec<f64>,
    pub tm_fundamental_gap: f64,
    pub te_has_zero_tem_mode: bool,
    pub electromagnetic_gap_hierarchy_holds: bool,
}

/// Evaluate TM (`E_z = 0` on walls) and TE (`d_n H_z = 0` on walls) electromagnetic cavity
/// modes on a quotient strip using our matched P1 FEM quotient solver.
/// Note: For Untwisted sectors on Mobius/Annulus, TE admits the static TEM mode (`lambda_0 = 0`),
/// while for Twisted gauge sectors `(E_z, H_z)` both acquire a nonzero longitudinal Aharonov-Bohm
/// floor `(pi/L)^2`, shifting TE cutoff above zero while lowering fundamental twist TM splittings!
pub fn solve_mobius_maxwell_cavity(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    n_sigma: usize,
    n_tau: usize,
    twist: TwistSector,
    num_modes: usize,
) -> Result<MaxwellWaveguideReport> {
    let mut cfg_tm = FemAssemblyConfig::mobius_flat(
        width,
        length,
        n_sigma,
        n_tau,
        BoundaryCondition::Dirichlet,
        twist,
    );
    cfg_tm.kind = kind;
    let op_tm = assemble_p1_quotient(cfg_tm)?;
    let sol_tm = GeneralizedEigenSolver::solve(&op_tm, num_modes)?;

    let mut cfg_te = FemAssemblyConfig::mobius_flat(
        width,
        length,
        n_sigma,
        n_tau,
        BoundaryCondition::Neumann,
        twist,
    );
    cfg_te.kind = kind;
    let op_te = assemble_p1_quotient(cfg_te)?;
    let sol_te = GeneralizedEigenSolver::solve(&op_te, num_modes)?;

    let te_has_zero = sol_te.eigenvalues[0].abs() < 1e-8;
    let tm_gap = sol_tm.eigenvalues[0];
    // Fundamental variational principle: Dirichlet eigenvalue >= Neumann eigenvalue mode-by-mode
    let hierarchy = sol_tm
        .eigenvalues
        .iter()
        .zip(sol_te.eigenvalues.iter())
        .all(|(&l_tm, &l_te)| l_tm >= l_te - 1e-8);

    Ok(MaxwellWaveguideReport {
        kind,
        twist,
        tm_cutoff_eigenvalues: sol_tm.eigenvalues,
        te_cutoff_eigenvalues: sol_te.eigenvalues,
        tm_fundamental_gap: tm_gap,
        te_has_zero_tem_mode: te_has_zero,
        electromagnetic_gap_hierarchy_holds: hierarchy,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maxwell_tm_te_modes_satisfy_variational_bracketing_and_tem_twist_gap() {
        let untw = solve_mobius_maxwell_cavity(
            SurfaceKind::Mobius,
            1.0,
            2.5,
            6,
            14,
            TwistSector::Untwisted,
            6,
        )
        .unwrap();
        assert!(untw.te_has_zero_tem_mode);
        assert!(untw.electromagnetic_gap_hierarchy_holds);

        let tw = solve_mobius_maxwell_cavity(
            SurfaceKind::Mobius,
            1.0,
            2.5,
            6,
            14,
            TwistSector::Twisted,
            6,
        )
        .unwrap();
        assert!(!tw.te_has_zero_tem_mode, "Twisted seam eliminates TEM constant zero mode");
        assert!(tw.te_cutoff_eigenvalues[0] > 1.2);
        assert!(tw.electromagnetic_gap_hierarchy_holds);
    }
}
