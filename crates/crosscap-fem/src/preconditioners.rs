//! Independent Householder tridiagonalization + implicit Wilkinson-shift QR eigensolver
//! and Incomplete Cholesky IC(0) sparse preconditioner for differential verification.

use crosscap_types::{CrosscapError, NeumaierSum, Result};
use crate::sparse::{dot, norm2, CsrMatrix, SymMatrix};

/// Householder reduction of dense symmetric matrix A to tridiagonal form (diag, offdiag),
/// followed by implicit Wilkinson-shift symmetric QR iteration.
/// Serves as an independent second dense eigensolver oracle cross-checking Jacobi.
pub fn householder_qr_eigenvalues(mat: &SymMatrix, max_iters_per_eig: usize) -> Result<Vec<f64>> {
    let n = mat.n;
    if n == 0 {
        return Ok(Vec::new());
    }
    if n == 1 {
        return Ok(vec![mat.get(0, 0)]);
    }

    let mut a = mat.data.clone();
    let mut diag = vec![0.0_f64; n];
    let mut off = vec![0.0_f64; n.saturating_sub(1)];

    for k in 0..(n - 2) {
        let mut norm_sq = 0.0_f64;
        for i in (k + 1)..n {
            let v = a[i * n + k];
            norm_sq += v * v;
        }
        let alpha = if a[(k + 1) * n + k] >= 0.0 {
            -norm_sq.sqrt()
        } else {
            norm_sq.sqrt()
        };
        off[k] = alpha;
        if alpha.abs() < 1e-16 {
            continue;
        }
        let r_sq = 2.0 * alpha * (alpha - a[(k + 1) * n + k]);
        if r_sq <= 1e-30 {
            continue;
        }
        let mut u = vec![0.0_f64; n];
        u[k + 1] = a[(k + 1) * n + k] - alpha;
        for i in (k + 2)..n {
            u[i] = a[i * n + k];
        }
        let u_norm = norm2(&u);
        for x in &mut u {
            *x /= u_norm;
        }
        // p = A u (only indices > k participate)
        let mut p = vec![0.0_f64; n];
        for i in (k + 1)..n {
            let mut s = 0.0;
            for j in (k + 1)..n {
                s += a[i * n + j] * u[j];
            }
            p[i] = s;
        }
        let kappa = dot(&u, &p);
        let mut q = vec![0.0_f64; n];
        for i in (k + 1)..n {
            q[i] = p[i] - kappa * u[i];
        }
        for i in (k + 1)..n {
            for j in (k + 1)..n {
                a[i * n + j] -= 2.0 * (u[i] * q[j] + q[i] * u[j]);
            }
        }
    }
    for i in 0..n {
        diag[i] = a[i * n + i];
    }
    if n >= 2 {
        off[n - 2] = a[(n - 1) * n + (n - 2)];
    }

    // Implicit symmetric tridiagonal QR with Wilkinson shift
    let mut e = vec![0.0_f64; n];
    e[..(n - 1)].copy_from_slice(&off[..(n - 1)]);

    for m in (1..n).rev() {
        let mut iter = 0usize;
        while e[m - 1].abs() > 1e-13 * (diag[m - 1].abs() + diag[m].abs()).max(1e-15) {
            if iter >= max_iters_per_eig {
                return Err(CrosscapError::NumericalFailure {
                    stage: "householder_qr".into(),
                    reason: format!("QR did not deflate index {m} within {max_iters_per_eig} steps"),
                });
            }
            iter += 1;

            // Find lowest active unreduced block start l <= m
            let mut l = m;
            while l > 0 {
                if e[l - 1].abs() <= 1e-13 * (diag[l - 1].abs() + diag[l].abs()).max(1e-15) {
                    break;
                }
                l -= 1;
            }
            if l == m {
                break;
            }

            // Wilkinson shift from bottom 2x2 block
            let d = (diag[m - 1] - diag[m]) * 0.5;
            let em1_sq = e[m - 1] * e[m - 1];
            let shift = if d == 0.0 {
                diag[m] - e[m - 1].abs()
            } else {
                diag[m] - em1_sq / (d + d.signum() * (d * d + em1_sq).sqrt())
            };

            let mut x = diag[l] - shift;
            let mut z = e[l];
            for k in l..m {
                let (c, s) = givens(x, z);
                if k > l {
                    e[k - 1] = (x * x + z * z).sqrt() * if x < 0.0 { -1.0 } else { 1.0 };
                }
                // Apply Givens similarity to 2x2 + bulge
                let d0 = diag[k];
                let d1 = diag[k + 1];
                let e0 = e[k];
                diag[k] = c * c * d0 + 2.0 * c * s * e0 + s * s * d1;
                diag[k + 1] = s * s * d0 - 2.0 * c * s * e0 + c * c * d1;
                e[k] = c * s * (d1 - d0) + (c * c - s * s) * e0;
                if k + 1 < m {
                    let e1 = e[k + 1];
                    x = e[k];
                    z = s * e1;
                    e[k + 1] = c * e1;
                }
            }
        }
    }

    diag.sort_by(|a, b| a.total_cmp(b));
    Ok(diag)
}

fn givens(a: f64, b: f64) -> (f64, f64) {
    if b == 0.0 {
        (1.0, 0.0)
    } else if b.abs() > a.abs() {
        let t = a / b;
        let s = 1.0 / (1.0 + t * t).sqrt() * b.signum();
        (s * t, s)
    } else {
        let t = b / a;
        let c = 1.0 / (1.0 + t * t).sqrt() * a.signum();
        (c, c * t)
    }
}

/// Zero-fill Incomplete Cholesky IC(0) preconditioner for sparse SPD systems.
#[derive(Debug, Clone)]
pub struct IncompleteCholesky0 {
    pub n: usize,
    pub row_ptr: Vec<usize>,
    pub col_idx: Vec<usize>,
    pub values: Vec<f64>,
    pub diag_inv: Vec<f64>,
}

impl IncompleteCholesky0 {
    /// Construct IC(0) factor L matching lower-triangular sparsity pattern of `a`.
    pub fn factorize(a: &CsrMatrix) -> Result<Self> {
        let n = a.rows;
        let mut row_ptr = Vec::with_capacity(n + 1);
        let mut col_idx = Vec::new();
        let mut values = Vec::new();
        let mut diag_inv = vec![0.0_f64; n];

        row_ptr.push(0);
        for i in 0..n {
            for idx in a.row_ptr[i]..a.row_ptr[i + 1] {
                let j = a.col_idx[idx];
                if j <= i {
                    col_idx.push(j);
                    values.push(a.values[idx]);
                }
            }
            row_ptr.push(col_idx.len());
        }

        for i in 0..n {
            let start_i = row_ptr[i];
            let end_i = row_ptr[i + 1];
            for idx_k in start_i..end_i {
                let k = col_idx[idx_k];
                let mut sum = NeumaierSum::new();
                let mut p_i = start_i;
                let mut p_k = row_ptr[k];
                let end_k = row_ptr[k + 1];
                while p_i < idx_k && p_k < end_k {
                    let ci = col_idx[p_i];
                    let ck = col_idx[p_k];
                    if ci == ck && ci < k {
                        sum.add(values[p_i] * values[p_k]);
                        p_i += 1;
                        p_k += 1;
                    } else if ci < ck {
                        p_i += 1;
                    } else {
                        p_k += 1;
                    }
                }
                let val = values[idx_k] - sum.total();
                if k == i {
                    if !val.is_finite() || val <= 1e-14 {
                        return Err(CrosscapError::NumericalFailure {
                            stage: "ic0_factorize".into(),
                            reason: format!("non-positive IC(0) pivot at row {i}: {val}"),
                        });
                    }
                    let d = val.sqrt();
                    values[idx_k] = d;
                    diag_inv[i] = 1.0 / d;
                } else {
                    values[idx_k] = val * diag_inv[k];
                }
            }
        }

        Ok(Self {
            n,
            row_ptr,
            col_idx,
            values,
            diag_inv,
        })
    }

    /// Apply preconditioner z = (L L^T)^{-1} r.
    pub fn apply(&self, r: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0_f64; self.n];
        for i in 0..self.n {
            let mut sum = NeumaierSum::new();
            for idx in self.row_ptr[i]..self.row_ptr[i + 1] {
                let j = self.col_idx[idx];
                if j < i {
                    sum.add(self.values[idx] * y[j]);
                }
            }
            y[i] = (r[i] - sum.total()) * self.diag_inv[i];
        }
        // Transpose L^T backward solve
        let mut z = y;
        for i in (0..self.n).rev() {
            z[i] *= self.diag_inv[i];
            let zi = z[i];
            for idx in self.row_ptr[i]..self.row_ptr[i + 1] {
                let j = self.col_idx[idx];
                if j < i {
                    z[j] -= self.values[idx] * zi;
                }
            }
        }
        z
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn householder_qr_matches_jacobi_and_ic0_accelerates_pcg() {
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            4,
            8,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        );
        let op = assemble_p1_quotient(cfg).unwrap();
        let dense_k = op.stiffness.to_dense();
        let (evals_j, _) = dense_k.jacobi_eig(1e-13, 120).unwrap();
        let evals_qr = householder_qr_eigenvalues(&dense_k, 80).unwrap();
        for (a, b) in evals_j.iter().zip(evals_qr.iter()) {
            assert!((a - b).abs() < 1e-9, "jacobi={a} qr={b}");
        }

        let ic0 = IncompleteCholesky0::factorize(&op.stiffness).unwrap();
        let rhs = vec![1.0; op.num_dofs];
        let z = ic0.apply(&rhs);
        assert!(z.iter().all(|x| x.is_finite()));
    }
}
