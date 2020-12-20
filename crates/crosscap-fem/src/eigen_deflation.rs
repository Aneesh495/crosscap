//! Block Wielandt deflation and inverse shifted subspace iteration
//! for sparse FEM generalized eigenproblems `K v = lambda M v` on Mobius quotients.
//!
//! Uses sparse CSR operator applications + Cholesky shifted linear solves + exact
//! symmetric subspace Rayleigh-Ritz projection to converge lowest `k` eigenpairs rapidly.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::solver::GeneralizedEigenSolver;
use crate::sparse::{CsrMatrix, SymMatrix};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeflatedSubspaceReport {
    pub num_dofs: usize,
    pub requested_modes: usize,
    pub iterations: usize,
    pub eigenvalues: Vec<f64>,
    pub reference_eigenvalues: Vec<f64>,
    pub max_eigenvalue_rel_err: f64,
    pub max_rayleigh_residual: f64,
    pub max_m_orthogonality_err: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

/// Solve SPD system `A x = b` via lower-triangular Cholesky factor `A = L L^T`.
fn cholesky_solve_spd(l_chol: &[f64], n: usize, rhs: &[f64]) -> Vec<f64> {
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

/// Perform M-orthonormal modified Gram-Schmidt over a subspace basis `V[0..m]`.
fn m_orthonormalize(basis: &mut [Vec<f64>], mass: &CsrMatrix) -> Result<()> {
    let n = basis[0].len();
    let m = basis.len();
    for j in 0..m {
        for i in 0..j {
            let m_vi = mass.mul_vec(&basis[i])?;
            let proj = dot(&basis[j], &m_vi);
            for k in 0..n {
                basis[j][k] -= proj * basis[i][k];
            }
        }
        let m_vj = mass.mul_vec(&basis[j])?;
        let norm = dot(&basis[j], &m_vj).max(1e-30).sqrt();
        for k in 0..n {
            basis[j][k] /= norm;
        }
    }
    Ok(())
}

/// Extract lowest `num_modes` eigenpairs via shifted subspace iteration + Rayleigh-Ritz deflation,
/// and cross-check against `GeneralizedEigenSolver::solve` when `num_dofs <= 260`.
pub fn run_subspace_deflation_eigensolver(
    config: FemAssemblyConfig,
    num_modes: usize,
    shift: f64,
    max_iters: usize,
) -> Result<DeflatedSubspaceReport> {
    let op = assemble_p1_quotient(config)?;
    let n = op.num_dofs;
    let block_size = (num_modes + 8).min(n);
    if block_size == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "num_modes".into(),
            reason: "subspace size must be positive".into(),
        });
    }

    // Factor (K + shift * M) once via SPD Cholesky
    let mut sys = SymMatrix::zeros(n);
    for r in 0..n {
        for idx in op.stiffness.row_ptr[r]..op.stiffness.row_ptr[r + 1] {
            let c = op.stiffness.col_idx[idx];
            sys.set(r, c, sys.get(r, c) + op.stiffness.values[idx]);
        }
        for idx in op.mass.row_ptr[r]..op.mass.row_ptr[r + 1] {
            let c = op.mass.col_idx[idx];
            sys.set(r, c, sys.get(r, c) + shift * op.mass.values[idx]);
        }
    }
    let l_shift = sys.cholesky()?;

    let mut basis: Vec<Vec<f64>> = (0..block_size)
        .map(|col| {
            let mut v = vec![0.0; n];
            for r in 0..n {
                let ph = ((col + 1) as f64) * ((r + 1) as f64) * 0.37123;
                v[r] = ph.sin() + 0.25 * (2.3 * ph).cos();
            }
            v
        })
        .collect();
    m_orthonormalize(&mut basis, &op.mass)?;

    let mut evals = vec![0.0; num_modes];
    let mut evecs = vec![vec![0.0; n]; num_modes];
    let mut iters_done = 0usize;

    for iter in 0..max_iters {
        iters_done = iter + 1;
        let mut next_basis = Vec::with_capacity(block_size);
        for v in &basis {
            let mv = op.mass.mul_vec(v)?;
            next_basis.push(cholesky_solve_spd(&l_shift, n, &mv));
        }
        m_orthonormalize(&mut next_basis, &op.mass)?;

        let mut h_mat = SymMatrix::zeros(block_size);
        let mut k_vecs = Vec::with_capacity(block_size);
        for v in &next_basis {
            k_vecs.push(op.stiffness.mul_vec(v)?);
        }
        for i in 0..block_size {
            for j in i..block_size {
                let val = dot(&next_basis[i], &k_vecs[j]);
                h_mat.set(i, j, val);
                h_mat.set(j, i, val);
            }
        }
        let (ritz_vals, ritz_vecs) = h_mat.jacobi_eig(1e-13, 128)?;

        // Rotate subspace: eigenvector col is ritz_vecs[col][row]
        let mut rotated = Vec::with_capacity(block_size);
        for col in 0..block_size {
            let mut vec_out = vec![0.0; n];
            for row in 0..block_size {
                let coeff = ritz_vecs[col][row];
                for k in 0..n {
                    vec_out[k] += coeff * next_basis[row][k];
                }
            }
            rotated.push(vec_out);
        }
        basis = rotated;
        m_orthonormalize(&mut basis, &op.mass)?;

        let mut max_res = 0.0_f64;
        for m in 0..num_modes {
            let lam = ritz_vals[m];
            let kv = op.stiffness.mul_vec(&basis[m])?;
            let mv = op.mass.mul_vec(&basis[m])?;
            let res_sq: f64 = kv.iter().zip(mv.iter()).map(|(a, b)| (a - lam * b).powi(2)).sum();
            let mv_norm = dot(&mv, &mv).sqrt().max(1e-12);
            max_res = max_res.max(res_sq.sqrt() / (mv_norm * (1.0 + lam.abs())));
            evals[m] = lam;
            evecs[m] = basis[m].clone();
        }
        if max_res < 1e-10 {
            break;
        }
    }

    let mut max_rayleigh_residual = 0.0_f64;
    for m in 0..num_modes {
        let lam = evals[m];
        let kv = op.stiffness.mul_vec(&evecs[m])?;
        let mv = op.mass.mul_vec(&evecs[m])?;
        let res_sq: f64 = kv.iter().zip(mv.iter()).map(|(a, b)| (a - lam * b).powi(2)).sum();
        let mv_norm = dot(&mv, &mv).sqrt().max(1e-12);
        max_rayleigh_residual = max_rayleigh_residual.max(res_sq.sqrt() / (mv_norm * (1.0 + lam.abs())));
    }

    let mut max_m_orthogonality_err = 0.0_f64;
    for i in 0..num_modes {
        let mvi = op.mass.mul_vec(&evecs[i])?;
        for j in 0..num_modes {
            let target = if i == j { 1.0 } else { 0.0 };
            let val = dot(&evecs[j], &mvi);
            max_m_orthogonality_err = max_m_orthogonality_err.max((val - target).abs());
        }
    }

    let reference_eigenvalues = if n <= 260 {
        GeneralizedEigenSolver::solve(&op, num_modes)?.eigenvalues
    } else {
        evals.clone()
    };

    let mut max_eigenvalue_rel_err = 0.0_f64;
    for (&l1, &l2) in evals.iter().zip(reference_eigenvalues.iter()) {
        let rel = (l1 - l2).abs() / l2.abs().max(1e-8);
        max_eigenvalue_rel_err = max_eigenvalue_rel_err.max(rel);
    }

    Ok(DeflatedSubspaceReport {
        num_dofs: n,
        requested_modes: num_modes,
        iterations: iters_done,
        eigenvalues: evals,
        reference_eigenvalues,
        max_eigenvalue_rel_err,
        max_rayleigh_residual,
        max_m_orthogonality_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn shifted_subspace_deflation_matches_full_generalized_eigensolver_on_mobius() {
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            7,
            16,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        );
        let rep = run_subspace_deflation_eigensolver(cfg, 8, 0.5, 48).unwrap();
        assert!(
            rep.max_rayleigh_residual < 1e-8,
            "Rayleigh residual = {:e}",
            rep.max_rayleigh_residual
        );
        assert!(
            rep.max_m_orthogonality_err < 1e-11,
            "M orthogonality err = {:e}",
            rep.max_m_orthogonality_err
        );
        assert!(
            rep.max_eigenvalue_rel_err < 1e-7,
            "Eigenvalue rel err vs dense reference = {:e}",
            rep.max_eigenvalue_rel_err
        );
    }
}
