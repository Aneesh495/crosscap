//! Mixed Ciarlet-Raviart FEM solver for the biharmonic Kirchhoff-Love plate equation
//! `Delta^2 u = mu u` with hinged Navier boundary conditions (`u = 0, Delta u = 0`)
//! on flat Mobius and annulus quotient strips.
//!
//! Eliminating the auxiliary curvature field `v = -Delta u` yields `(K M^{-1} K) u = mu (M u)`,
//! proving spectral equivalence `mu_k == lambda_k^2` against squared Dirichlet Laplace modes.

use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::solver::GeneralizedEigenSolver;
use crate::sparse::SymMatrix;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BiharmonicPlateReport {
    pub kind: SurfaceKind,
    pub twist: TwistSector,
    pub num_dofs: usize,
    pub biharmonic_eigenvalues: Vec<f64>,
    pub squared_laplace_eigenvalues: Vec<f64>,
    pub analytic_biharmonic_lowest: f64,
    pub max_spectral_square_rel_diff: f64,
}

fn cholesky_solve_vec(l_chol: &[f64], n: usize, rhs: &[f64]) -> Vec<f64> {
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

/// Assemble and solve the hinged Navier biharmonic eigenproblem via Ciarlet-Raviart
/// coupled operator `B = K M^{-1} K`: find `u` such that `B u = mu M u`.
pub fn solve_hinged_biharmonic_plate(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    n_sigma: usize,
    n_tau: usize,
    twist: TwistSector,
    num_modes: usize,
) -> Result<BiharmonicPlateReport> {
    let mut cfg = FemAssemblyConfig::mobius_flat(
        width,
        length,
        n_sigma,
        n_tau,
        BoundaryCondition::Dirichlet,
        twist,
    );
    cfg.kind = kind;
    let op = assemble_p1_quotient(cfg)?;
    let n = op.num_dofs;

    let mut m_dense = SymMatrix::zeros(n);
    for r in 0..n {
        for idx in op.mass.row_ptr[r]..op.mass.row_ptr[r + 1] {
            let c = op.mass.col_idx[idx];
            m_dense.set(r, c, m_dense.get(r, c) + op.mass.values[idx]);
        }
    }
    let mut k_dense_cols = vec![vec![0.0; n]; n];
    for r in 0..n {
        for idx in op.stiffness.row_ptr[r]..op.stiffness.row_ptr[r + 1] {
            let c = op.stiffness.col_idx[idx];
            k_dense_cols[c][r] += op.stiffness.values[idx];
        }
    }

    let l_chol = m_dense.cholesky()?;
    let m_inv_k_cols: Vec<Vec<f64>> = (0..n)
        .map(|j| cholesky_solve_vec(&l_chol, n, &k_dense_cols[j]))
        .collect();

    let mut b_mat = SymMatrix::zeros(n);
    for i in 0..n {
        for j in i..n {
            let val: f64 = k_dense_cols[i]
                .iter()
                .zip(m_inv_k_cols[j].iter())
                .map(|(a, b)| a * b)
                .sum();
            b_mat.set(i, j, val);
            b_mat.set(j, i, val);
        }
    }

    let std_mat = b_mat.cholesky_congruence(&l_chol);
    let (bi_all, _) = std_mat.jacobi_eig(1e-12, 128)?;
    let k_out = num_modes.min(n);
    let biharmonic_eigenvalues: Vec<f64> = bi_all.into_iter().take(k_out).collect();

    let lap_res = GeneralizedEigenSolver::solve(&op, k_out)?;
    let squared_laplace_eigenvalues: Vec<f64> = lap_res.eigenvalues.iter().map(|l| l * l).collect();

    let mut max_spectral_square_rel_diff = 0.0_f64;
    for (&mu, &l2) in biharmonic_eigenvalues.iter().zip(squared_laplace_eigenvalues.iter()) {
        let rel = (mu - l2).abs() / l2.abs().max(1e-12);
        max_spectral_square_rel_diff = max_spectral_square_rel_diff.max(rel);
    }

    use std::f64::consts::PI;
    let ks = (PI / width).powi(2);
    let kt = if twist == TwistSector::Twisted {
        (PI / length).powi(2)
    } else {
        0.0
    };
    let analytic_biharmonic_lowest = (ks + kt).powi(2);

    Ok(BiharmonicPlateReport {
        kind,
        twist,
        num_dofs: n,
        biharmonic_eigenvalues,
        squared_laplace_eigenvalues,
        analytic_biharmonic_lowest,
        max_spectral_square_rel_diff,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_ciarlet_raviart_biharmonic_matches_squared_laplace_across_mobius_twists() {
        for &twist in &[TwistSector::Untwisted, TwistSector::Twisted] {
            let rep = solve_hinged_biharmonic_plate(
                SurfaceKind::Mobius,
                1.0,
                2.5,
                6,
                14,
                twist,
                6,
            )
            .unwrap();
            assert!(
                rep.max_spectral_square_rel_diff < 1e-10,
                "twist={twist:?} Ciarlet-Raviart mu vs lambda^2 diff = {:e}",
                rep.max_spectral_square_rel_diff
            );
            let rel_analytic = (rep.biharmonic_eigenvalues[0] - rep.analytic_biharmonic_lowest).abs()
                / rep.analytic_biharmonic_lowest;
            assert!(
                rel_analytic < 0.08,
                "twist={twist:?} lowest mu = {} vs analytic {}",
                rep.biharmonic_eigenvalues[0],
                rep.analytic_biharmonic_lowest
            );
        }
    }
}
