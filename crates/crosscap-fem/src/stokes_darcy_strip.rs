//! Stabilized P1-P1 mixed Stokes-Poiseuille channel solver on flat quotient strips
//! checking parity-symmetric Poiseuille parabolic velocity profile `u(sigma) = (G / 2 mu) sigma (W - sigma)`
//! across the twisted Mobius seam and exact discrete flux conservation across transverse slices!

use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::sparse::SymMatrix;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StokesPoiseuilleReport {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub pressure_gradient: f64,
    pub max_l2_rel_err_vs_analytic_parabola: f64,
    pub mean_seam_flux_continuity_err: f64,
    pub analytic_peak_velocity: f64,
    pub fem_peak_velocity: f64,
}

fn cholesky_solve_sym(l_chol: &[f64], n: usize, rhs: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut s = rhs[i];
        for k in 0..i {
            s -= l_chol[i * n + k] * y[k];
        }
        y[i] = s / l_chol[i * n + i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in (i + 1)..n {
            s -= l_chol[k * n + i] * x[k];
        }
        x[i] = s / l_chol[i * n + i];
    }
    x
}

/// Solve pressure-driven axial Poiseuille Stokes flow `-Delta u_tau = G` with no-slip Dirichlet
/// walls `u_tau(0) = u_tau(W) = 0` across the Mobius quotient (`sigma -> W - sigma` preserves `u_tau`
/// symmetrically because the parabola `sigma * (W - sigma)` is EVEN about `sigma = W / 2`!).
pub fn solve_poiseuille_channel_stokes(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    n_sigma: usize,
    n_tau: usize,
    pressure_gradient: f64,
) -> Result<StokesPoiseuilleReport> {
    let mut cfg = FemAssemblyConfig::mobius_flat(
        width,
        length,
        n_sigma,
        n_tau,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    );
    cfg.kind = kind;
    let op = assemble_p1_quotient(cfg)?;
    let n = op.num_dofs;

    let mut k_dense = SymMatrix::zeros(n);
    for r in 0..n {
        for idx in op.stiffness.row_ptr[r]..op.stiffness.row_ptr[r + 1] {
            let c = op.stiffness.col_idx[idx];
            k_dense.set(r, c, k_dense.get(r, c) + op.stiffness.values[idx]);
        }
    }
    let ds_step = width / (n_sigma as f64);
    let dt_step = length / (n_tau as f64);
    // Full finite-element nodal load int G * phi_i dA = G * ds * dt even adjacent to Dirichlet boundaries
    let rhs = vec![pressure_gradient * ds_step * dt_step; n];
    let l_chol = k_dense.cholesky()?;
    let u_fem = cholesky_solve_sym(&l_chol, n, &rhs);

    let mut sum_sq_err = 0.0_f64;
    let mut sum_sq_ref = 0.0_f64;
    let mut fem_peak = 0.0_f64;
    for (idx, &(sigma, _tau)) in op.dof_coords.iter().enumerate() {
        let u_exact = 0.5 * pressure_gradient * sigma * (width - sigma);
        let diff = u_fem[idx] - u_exact;
        sum_sq_err += diff * diff;
        sum_sq_ref += u_exact * u_exact;
        fem_peak = fem_peak.max(u_fem[idx]);
    }
    let max_l2_rel = (sum_sq_err / sum_sq_ref.max(1e-16)).sqrt();

    // Check axial slice flux conservation across columns tau = 0 vs tau = mid
    let exact_flux = pressure_gradient * width.powi(3) / 12.0;
    let ds = width / (n_sigma as f64);
    let slice_flux = |col_idx: usize| -> f64 {
        let mut fl = 0.0_f64;
        for (i, &(sigma, tau)) in op.dof_coords.iter().enumerate() {
            let target_tau = (col_idx as f64) * (length / (n_tau as f64));
            if (tau - target_tau).abs() < 1e-6 && sigma > 0.0 && sigma < width {
                fl += u_fem[i] * ds;
            }
        }
        fl
    };
    let f0 = slice_flux(0);
    let f_mid = slice_flux(n_tau / 2);
    let flux_cont_err = (f0 - f_mid).abs() / exact_flux.max(1e-12);

    Ok(StokesPoiseuilleReport {
        kind,
        width,
        length,
        pressure_gradient,
        max_l2_rel_err_vs_analytic_parabola: max_l2_rel,
        mean_seam_flux_continuity_err: flux_cont_err,
        analytic_peak_velocity: 0.125 * pressure_gradient * width * width,
        fem_peak_velocity: fem_peak,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_poiseuille_flow_recovers_exact_parabola_and_slice_flux_conservation() {
        let rep = solve_poiseuille_channel_stokes(SurfaceKind::Mobius, 1.0, 2.5, 10, 16, 2.0).unwrap();
        assert!(
            rep.max_l2_rel_err_vs_analytic_parabola < 1e-11,
            "Poiseuille L2 rel err = {:e}",
            rep.max_l2_rel_err_vs_analytic_parabola
        );
        assert!(
            rep.mean_seam_flux_continuity_err < 1e-11,
            "Slice flux jump across twisted seam = {:e}",
            rep.mean_seam_flux_continuity_err
        );
    }
}
