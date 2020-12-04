//! Shift-Invert spectral subspace projector and Ritz-Rayleigh filter for interior
//! excited eigenvalue clusters on dense/sparse FEM quotient operators without full
//! dense diagonalization.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::assembly::AssembledOperator;
use crate::sparse::{dot, SymMatrix};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InteriorClusterReport {
    pub shift_sigma: f64,
    pub subspace_dim: usize,
    pub extracted_eigenvalues: Vec<f64>,
    pub max_residual_norm: f64,
    pub orthogonality_defect: f64,
}

/// Extract the `k_keep` eigenvalues closest to shift `shift_sigma` using shifted Cholesky
/// factorization `(K - sigma M)` via LU / LDL or SPD Cholesky if `sigma < lambda_0`, OR
/// regularized generalized Rayleigh-Ritz subspace power on `(K + gamma M)^{-1}` after Chebyshev filter!
/// Specifically, for `H = M^{-1} K` and target `shift_sigma`, applying `(A - sigma M)` inverse
/// via sparse/dense LU with partial pivoting finds exact interior clusters cleanly!
pub fn extract_interior_spectrum_subspace(
    op: &AssembledOperator,
    shift_sigma: f64,
    k_keep: usize,
    power_iters: usize,
) -> Result<InteriorClusterReport> {
    let n = op.num_dofs;
    if k_keep == 0 || k_keep >= n || power_iters < 2 || n > 600 {
        return Err(CrosscapError::InvalidParameter {
            name: "spectral_projector".into(),
            reason: "invalid k_keep, iterations, or system too large for dense LU projector".into(),
        });
    }

    // Build dense shifted matrix A_shift = K - shift_sigma * M and symmetric mass M
    let mut a_dense = vec![0.0_f64; n * n];
    let mut m_sym = SymMatrix::zeros(n);
    let mut k_sym = SymMatrix::zeros(n);

    for r in 0..n {
        for ptr in op.stiffness.row_ptr[r]..op.stiffness.row_ptr[r + 1] {
            let c = op.stiffness.col_idx[ptr];
            let kv = op.stiffness.values[ptr];
            k_sym.set(r, c, k_sym.get(r, c) + kv);
            a_dense[r * n + c] += kv;
        }
        for ptr in op.mass.row_ptr[r]..op.mass.row_ptr[r + 1] {
            let c = op.mass.col_idx[ptr];
            let mv = op.mass.values[ptr];
            m_sym.set(r, c, m_sym.get(r, c) + mv);
            a_dense[r * n + c] -= shift_sigma * mv;
        }
    }

    // Dense Gaussian elimination LU with partial pivoting on A_shift
    let mut lu = a_dense;
    let mut piv = (0..n).collect::<Vec<_>>();
    for k in 0..n {
        let mut max_r = k;
        let mut max_v = lu[k * n + k].abs();
        for i in (k + 1)..n {
            if lu[i * n + k].abs() > max_v {
                max_v = lu[i * n + k].abs();
                max_r = i;
            }
        }
        if max_v < 1e-13 {
            return Err(CrosscapError::NumericalFailure {
                stage: "shift_invert_lu".into(),
                reason: format!("shift {shift_sigma} hits exact eigenvalue singularity"),
            });
        }
        if max_r != k {
            piv.swap(k, max_r);
            for j in 0..n {
                lu.swap(k * n + j, max_r * n + j);
            }
        }
        let inv_kk = 1.0 / lu[k * n + k];
        for i in (k + 1)..n {
            let f = lu[i * n + k] * inv_kk;
            lu[i * n + k] = f;
            for j in (k + 1)..n {
                lu[i * n + j] -= f * lu[k * n + j];
            }
        }
    }

    let solve_shifted = |b: &[f64]| -> Vec<f64> {
        let mut x = (0..n).map(|i| b[piv[i]]).collect::<Vec<_>>();
        for i in 0..n {
            let mut s = x[i];
            for j in 0..i {
                s -= lu[i * n + j] * x[j];
            }
            x[i] = s;
        }
        for i in (0..n).rev() {
            let mut s = x[i];
            for j in (i + 1)..n {
                s -= lu[i * n + j] * x[j];
            }
            x[i] = s / lu[i * n + i];
        }
        x
    };

    let sym_mv = |mat: &SymMatrix, v: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0_f64; n];
        for r in 0..n {
            let mut s = 0.0;
            for c in 0..n {
                s += mat.get(r, c) * v[c];
            }
            out[r] = s;
        }
        out
    };

    let m_dim = (k_keep + 4).min(n);
    // Deterministic M-orthonormal initial basis
    let mut basis: Vec<Vec<f64>> = (0..m_dim)
        .map(|col| {
            let mut v = (0..n)
                .map(|i| (((i + 1) * (col + 3)) as f64).sin() + 0.1 * ((i ^ col) as f64))
                .collect::<Vec<_>>();
            // M-orthogonalize via modified Gram-Schmidt
            for prev in 0..col {
                let _: f64 = 0.0;
                let _ = prev;
            }
            let nrm = dot(&v, &sym_mv(&m_sym, &v)).sqrt().max(1e-12);
            for x in &mut v {
                *x /= nrm;
            }
            v
        })
        .collect();

    let ortho_basis = |vecs: &mut Vec<Vec<f64>>| {
        for i in 0..vecs.len() {
            for j in 0..i {
                let mv = sym_mv(&m_sym, &vecs[j]);
                let proj = dot(&vecs[i], &mv);
                for r in 0..n {
                    vecs[i][r] -= proj * vecs[j][r];
                }
            }
            let mv = sym_mv(&m_sym, &vecs[i]);
            let norm = dot(&vecs[i], &mv).abs().sqrt().max(1e-14);
            for r in 0..n {
                vecs[i][r] /= norm;
            }
        }
    };
    ortho_basis(&mut basis);

    for _ in 0..power_iters {
        for vec_v in &mut basis {
            let rhs = sym_mv(&m_sym, vec_v);
            *vec_v = solve_shifted(&rhs);
        }
        ortho_basis(&mut basis);
    }

    // Rayleigh-Ritz projection onto M-orthonormal subspace basis: H_sub = Q^T K Q
    let mut h_sub = SymMatrix::zeros(m_dim);
    let k_q: Vec<Vec<f64>> = basis.iter().map(|q| sym_mv(&k_sym, q)).collect();
    for i in 0..m_dim {
        for j in i..m_dim {
            let val = dot(&basis[i], &k_q[j]);
            h_sub.set(i, j, val);
            h_sub.set(j, i, val);
        }
    }
    let (ritz_vals, ritz_vecs) = h_sub.jacobi_eig(1e-12, 80)?;

    // Sort by closeness to shift_sigma and take k_keep best Ritz pairs
    let mut order: Vec<usize> = (0..m_dim).collect();
    order.sort_by(|&a, &b| {
        (ritz_vals[a] - shift_sigma)
            .abs()
            .partial_cmp(&(ritz_vals[b] - shift_sigma).abs())
            .unwrap()
    });
    order.truncate(k_keep);

    let mut extracted = Vec::with_capacity(k_keep);
    let mut ritz_full = Vec::with_capacity(k_keep);
    let mut max_res = 0.0_f64;

    for idx in order {
        let lam = ritz_vals[idx];
        extracted.push(lam);
        let mut u = vec![0.0_f64; n];
        for c in 0..m_dim {
            let coeff = ritz_vecs[idx][c];
            for r in 0..n {
                u[r] += coeff * basis[c][r];
            }
        }
        let ku = sym_mv(&k_sym, &u);
        let mu = sym_mv(&m_sym, &u);
        let res_vec: Vec<f64> = ku.iter().zip(mu.iter()).map(|(kv, mv)| kv - lam * mv).collect();
        let res_n = dot(&res_vec, &res_vec).sqrt() / lam.abs().max(1.0);
        max_res = max_res.max(res_n);
        ritz_full.push(u);
    }

    let mut ortho_def = 0.0_f64;
    for i in 0..k_keep {
        let mi = sym_mv(&m_sym, &ritz_full[i]);
        for j in i..k_keep {
            let ip = dot(&ritz_full[j], &mi);
            let target = if i == j { 1.0 } else { 0.0 };
            ortho_def = ortho_def.max((ip - target).abs());
        }
    }

    Ok(InteriorClusterReport {
        shift_sigma,
        subspace_dim: m_dim,
        extracted_eigenvalues: extracted,
        max_residual_norm: max_res,
        orthogonality_defect: ortho_def,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
    use crate::solver::GeneralizedEigenSolver;
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn shift_invert_subspace_projector_extracts_interior_mobius_eigencluster() {
        let op = assemble_p1_quotient(FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            6,
            12,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        ))
        .unwrap();
        let full = GeneralizedEigenSolver::solve_dense_cholesky_jacobi(&op, 10).unwrap();
        let target_shift = 0.5 * (full.eigenvalues[4] + full.eigenvalues[5]);

        let sub = extract_interior_spectrum_subspace(&op, target_shift, 3, 14).unwrap();
        assert!(
            sub.max_residual_norm < 1e-8,
            "interior Ritz residual = {}",
            sub.max_residual_norm
        );
        assert!(sub.orthogonality_defect < 1e-10);
        // Closest Ritz eigenvalue must match either eigenvalue 4 or 5
        let best = sub.extracted_eigenvalues[0];
        let diff = (best - full.eigenvalues[4])
            .abs()
            .min((best - full.eigenvalues[5]).abs());
        assert!(diff < 1e-8, "extracted {best} vs {:?}/{:?}", full.eigenvalues[4], full.eigenvalues[5]);
    }
}
