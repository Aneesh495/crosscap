//! Original sparse (COO/CSR) and dense symmetric linear algebra primitives
//! with Neumaier-compensated reductions, Cholesky factorization, Jacobi/QR
//! eigensolvers, and preconditioned Conjugate Gradient.

use std::collections::BTreeMap;
use crosscap_types::{CrosscapError, NeumaierSum, Result};
use serde::{Deserialize, Serialize};

/// Triplet sparse matrix builder.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CooMatrix {
    pub rows: usize,
    pub cols: usize,
    pub triplets: Vec<(usize, usize, f64)>,
}

impl CooMatrix {
    pub fn new(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            triplets: Vec::new(),
        }
    }

    pub fn push(&mut self, r: usize, c: usize, val: f64) {
        if val != 0.0 {
            self.triplets.push((r, c, val));
        }
    }

    pub fn to_csr(&self) -> CsrMatrix {
        let mut row_maps: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); self.rows];
        for &(r, c, v) in &self.triplets {
            if r < self.rows && c < self.cols {
                *row_maps[r].entry(c).or_insert(0.0) += v;
            }
        }
        let mut row_ptr = Vec::with_capacity(self.rows + 1);
        let mut col_idx = Vec::new();
        let mut values = Vec::new();
        row_ptr.push(0);
        for map in row_maps {
            for (c, v) in map {
                if v.abs() > 0.0 {
                    col_idx.push(c);
                    values.push(v);
                }
            }
            row_ptr.push(col_idx.len());
        }
        CsrMatrix {
            rows: self.rows,
            cols: self.cols,
            row_ptr,
            col_idx,
            values,
        }
    }
}

/// Compressed Sparse Row (CSR) matrix.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CsrMatrix {
    pub rows: usize,
    pub cols: usize,
    pub row_ptr: Vec<usize>,
    pub col_idx: Vec<usize>,
    pub values: Vec<f64>,
}

impl CsrMatrix {
    pub fn nnz(&self) -> usize {
        self.values.len()
    }

    pub fn mul_vec(&self, x: &[f64]) -> Result<Vec<f64>> {
        if x.len() != self.cols {
            return Err(CrosscapError::NumericalFailure {
                stage: "csr_mul_vec".into(),
                reason: format!("vector len {} != cols {}", x.len(), self.cols),
            });
        }
        let mut y = vec![0.0; self.rows];
        for (r, out) in y.iter_mut().enumerate() {
            let mut sum = NeumaierSum::new();
            for idx in self.row_ptr[r]..self.row_ptr[r + 1] {
                sum.add(self.values[idx] * x[self.col_idx[idx]]);
            }
            *out = sum.total();
        }
        Ok(y)
    }

    pub fn diagonal(&self) -> Vec<f64> {
        let mut d = vec![0.0; self.rows.min(self.cols)];
        for (r, diag_val) in d.iter_mut().enumerate() {
            for idx in self.row_ptr[r]..self.row_ptr[r + 1] {
                if self.col_idx[idx] == r {
                    *diag_val = self.values[idx];
                    break;
                }
            }
        }
        d
    }

    pub fn inf_norm(&self) -> f64 {
        let mut max_row = 0.0_f64;
        for r in 0..self.rows {
            let mut sum = 0.0_f64;
            for idx in self.row_ptr[r]..self.row_ptr[r + 1] {
                sum += self.values[idx].abs();
            }
            max_row = max_row.max(sum);
        }
        max_row
    }

    pub fn add_scaled(&self, alpha: f64, other: &CsrMatrix, beta: f64) -> Result<CsrMatrix> {
        if self.rows != other.rows || self.cols != other.cols {
            return Err(CrosscapError::NumericalFailure {
                stage: "csr_add_scaled".into(),
                reason: "matrix dimension mismatch".into(),
            });
        }
        let mut coo = CooMatrix::new(self.rows, self.cols);
        for r in 0..self.rows {
            for idx in self.row_ptr[r]..self.row_ptr[r + 1] {
                coo.push(r, self.col_idx[idx], alpha * self.values[idx]);
            }
            for idx in other.row_ptr[r]..other.row_ptr[r + 1] {
                coo.push(r, other.col_idx[idx], beta * other.values[idx]);
            }
        }
        Ok(coo.to_csr())
    }

    /// Compute P^T * A * P where P is (rows x p_cols) sparse projection matrix.
    pub fn congruent_project(&self, p: &CsrMatrix) -> Result<CsrMatrix> {
        if self.rows != p.rows || self.cols != p.rows {
            return Err(CrosscapError::NumericalFailure {
                stage: "congruent_project".into(),
                reason: format!(
                    "projection rows {} must match square matrix size {}x{}",
                    p.rows, self.rows, self.cols
                ),
            });
        }
        // Build P^T in CSR-like row buckets
        let mut pt_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); p.cols];
        for r in 0..p.rows {
            for idx in p.row_ptr[r]..p.row_ptr[r + 1] {
                pt_rows[p.col_idx[idx]].push((r, p.values[idx]));
            }
        }
        // Each BTreeMap output row is already sorted and coalesced.
        // Emit CSR directly instead of rebuilding an identical COO and row maps.
        let mut row_ptr = Vec::with_capacity(p.cols + 1);
        let mut col_idx = Vec::new();
        let mut values = Vec::new();
        row_ptr.push(0);
        for bucket in &pt_rows {
            // Accumulate row i of (P^T * A) over raw indices
            let mut row_a: BTreeMap<usize, f64> = BTreeMap::new();
            for &(raw_r, p_val) in bucket {
                for idx in self.row_ptr[raw_r]..self.row_ptr[raw_r + 1] {
                    *row_a.entry(self.col_idx[idx]).or_insert(0.0) += p_val * self.values[idx];
                }
            }
            // Multiply row_a by P
            let mut out_row: BTreeMap<usize, f64> = BTreeMap::new();
            for (raw_c, val) in row_a {
                for idx in p.row_ptr[raw_c]..p.row_ptr[raw_c + 1] {
                    *out_row.entry(p.col_idx[idx]).or_insert(0.0) += val * p.values[idx];
                }
            }
            for (j, v) in out_row {
                if v.abs() > 1e-18 {
                    col_idx.push(j);
                    values.push(v);
                }
            }
            row_ptr.push(col_idx.len());
        }
        Ok(CsrMatrix {
            rows: p.cols,
            cols: p.cols,
            row_ptr,
            col_idx,
            values,
        })
    }

    pub fn to_dense(&self) -> SymMatrix {
        let mut data = vec![0.0; self.rows * self.cols];
        for r in 0..self.rows {
            for idx in self.row_ptr[r]..self.row_ptr[r + 1] {
                data[r * self.cols + self.col_idx[idx]] = self.values[idx];
            }
        }
        SymMatrix {
            n: self.rows,
            data,
        }
    }

    /// Preconditioned Conjugate Gradient solver for SPD system A x = b.
    pub fn solve_pcg(&self, b: &[f64], tol: f64, max_iters: usize) -> Result<(Vec<f64>, usize)> {
        let n = self.rows;
        if b.len() != n {
            return Err(CrosscapError::NumericalFailure {
                stage: "pcg".into(),
                reason: "rhs length mismatch".into(),
            });
        }
        let diag = self.diagonal();
        let inv_diag: Vec<f64> = diag
            .iter()
            .map(|&d| if d.abs() > 1e-15 { 1.0 / d } else { 1.0 })
            .collect();

        let mut x = vec![0.0; n];
        let mut r = b.to_vec();
        let b_norm = norm2(b).max(1e-15);
        let mut z: Vec<f64> = r.iter().zip(&inv_diag).map(|(ri, di)| ri * di).collect();
        let mut p = z.clone();
        let mut rz_old = dot(&r, &z);

        for iter in 0..max_iters {
            if norm2(&r) / b_norm <= tol {
                return Ok((x, iter));
            }
            let ap = self.mul_vec(&p)?;
            let pap = dot(&p, &ap);
            if !pap.is_finite() || pap <= 0.0 {
                return Err(CrosscapError::NumericalFailure {
                    stage: "pcg".into(),
                    reason: format!("non-positive curvature p^T A p = {pap} at iter {iter}"),
                });
            }
            let alpha = rz_old / pap;
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            if norm2(&r) / b_norm <= tol {
                return Ok((x, iter + 1));
            }
            for i in 0..n {
                z[i] = r[i] * inv_diag[i];
            }
            let rz_new = dot(&r, &z);
            let beta = rz_new / rz_old;
            for i in 0..n {
                p[i] = z[i] + beta * p[i];
            }
            rz_old = rz_new;
        }
        Err(CrosscapError::NumericalFailure {
            stage: "pcg".into(),
            reason: format!(
                "did not converge within {max_iters} iterations (rel_res={:.3e})",
                norm2(&r) / b_norm
            ),
        })
    }
}

/// Dense symmetric matrix in row-major storage.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SymMatrix {
    pub n: usize,
    pub data: Vec<f64>,
}

impl SymMatrix {
    pub fn zeros(n: usize) -> Self {
        Self {
            n,
            data: vec![0.0; n * n],
        }
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> f64 {
        self.data[r * self.n + c]
    }

    #[inline]
    pub fn set(&mut self, r: usize, c: usize, val: f64) {
        self.data[r * self.n + c] = val;
    }

    /// Lower-triangular Cholesky factorization A = L L^T for SPD matrix.
    pub fn cholesky(&self) -> Result<Vec<f64>> {
        let n = self.n;
        let mut l = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..=i {
                let mut sum = NeumaierSum::new();
                for k in 0..j {
                    sum.add(l[i * n + k] * l[j * n + k]);
                }
                let diff = self.get(i, j) - sum.total();
                if i == j {
                    if !diff.is_finite() || diff <= 1e-15 {
                        return Err(CrosscapError::NumericalFailure {
                            stage: "cholesky".into(),
                            reason: format!("matrix not positive definite at pivot {i}: {diff}"),
                        });
                    }
                    l[i * n + j] = diff.sqrt();
                } else {
                    l[i * n + j] = diff / l[j * n + j];
                }
            }
        }
        Ok(l)
    }

    /// Log-determinant via Cholesky: log det(A) = 2 * sum_i ln(L_ii).
    pub fn log_det_spd(&self) -> Result<f64> {
        let l = self.cholesky()?;
        let mut sum = NeumaierSum::new();
        for i in 0..self.n {
            sum.add(2.0 * l[i * self.n + i].ln());
        }
        Ok(sum.total())
    }

    /// Congruence transform C = L^{-1} * self * L^{-T} for generalized eigenproblem.
    pub fn cholesky_congruence(&self, l: &[f64]) -> SymMatrix {
        let n = self.n;
        // Solve L * Y = self (column by column)
        let mut y = vec![0.0; n * n];
        for c in 0..n {
            for r in 0..n {
                let mut s = NeumaierSum::new();
                for k in 0..r {
                    s.add(l[r * n + k] * y[k * n + c]);
                }
                y[r * n + c] = (self.get(r, c) - s.total()) / l[r * n + r];
            }
        }
        // Solve L * C = Y^T => C_{rc} solved over rows of Y
        let mut c_mat = SymMatrix::zeros(n);
        for r in 0..n {
            for c in 0..=r {
                let mut s = NeumaierSum::new();
                for k in 0..c {
                    s.add(l[c * n + k] * c_mat.get(r, k));
                }
                let val = (y[r * n + c] - s.total()) / l[c * n + c];
                c_mat.set(r, c, val);
                c_mat.set(c, r, val);
            }
        }
        c_mat
    }

    /// Classical cyclic Jacobi symmetric eigensolver returning sorted (eigenvalues, eigenvectors).
    /// Columns of V are orthonormal eigenvectors (v_j[i] = eigvecs[j][i]).
    pub fn jacobi_eig(&self, tol: f64, max_sweeps: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>)> {
        let n = self.n;
        if n == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let mut a = self.data.clone();
        let mut v = vec![0.0; n * n];
        for i in 0..n {
            v[i * n + i] = 1.0;
        }
        let scale = a.iter().map(|x| x.abs()).sum::<f64>().max(1.0);
        let threshold = tol * scale / ((n * n) as f64);

        for _sweep in 0..max_sweeps {
            let mut max_off = 0.0_f64;
            for p in 0..n {
                for q in (p + 1)..n {
                    let apq = a[p * n + q];
                    max_off = max_off.max(apq.abs());
                    if apq.abs() <= threshold {
                        continue;
                    }
                    let app = a[p * n + p];
                    let aqq = a[q * n + q];
                    let tau = (aqq - app) / (2.0 * apq);
                    let t = if tau >= 0.0 {
                        1.0 / (tau + (1.0 + tau * tau).sqrt())
                    } else {
                        -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                    };
                    let c = 1.0 / (1.0 + t * t).sqrt();
                    let s = t * c;
                    let rho = s / (1.0 + c);

                    a[p * n + p] = app - t * apq;
                    a[q * n + q] = aqq + t * apq;
                    a[p * n + q] = 0.0;
                    a[q * n + p] = 0.0;

                    for r in 0..n {
                        if r == p || r == q {
                            continue;
                        }
                        let arp = a[r * n + p];
                        let arq = a[r * n + q];
                        let new_rp = arp - s * (arq + rho * arp);
                        let new_rq = arq + s * (arp - rho * arq);
                        a[r * n + p] = new_rp;
                        a[p * n + r] = new_rp;
                        a[r * n + q] = new_rq;
                        a[q * n + r] = new_rq;
                    }
                    for r in 0..n {
                        let vrp = v[r * n + p];
                        let vrq = v[r * n + q];
                        v[r * n + p] = vrp - s * (vrq + rho * vrp);
                        v[r * n + q] = vrq + s * (vrp - rho * vrq);
                    }
                }
            }
            if max_off <= threshold {
                let mut pairs: Vec<(f64, Vec<f64>)> = (0..n)
                    .map(|j| {
                        let vec_j = (0..n).map(|i| v[i * n + j]).collect();
                        (a[j * n + j], vec_j)
                    })
                    .collect();
                pairs.sort_by(|x, y| x.0.total_cmp(&y.0));
                let evals = pairs.iter().map(|p| p.0).collect();
                let evecs = pairs.into_iter().map(|p| p.1).collect();
                return Ok((evals, evecs));
            }
        }
        Err(CrosscapError::NumericalFailure {
            stage: "jacobi_eig".into(),
            reason: format!("did not converge within {max_sweeps} sweeps"),
        })
    }
}

/// Solve upper triangular system L^T x = y where L is stored row-major lower triangular.
pub fn back_sub_lt(l: &[f64], n: usize, y: &[f64]) -> Vec<f64> {
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = NeumaierSum::new();
        for k in (i + 1)..n {
            s.add(l[k * n + i] * x[k]);
        }
        x[i] = (y[i] - s.total()) / l[i * n + i];
    }
    x
}

#[inline]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = NeumaierSum::new();
    for (&x, &y) in a.iter().zip(b.iter()) {
        s.add(x * y);
    }
    s.total()
}

#[inline]
pub fn norm2(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn prior_projection(a: &CsrMatrix, p: &CsrMatrix) -> Result<CsrMatrix> {
        if a.rows != p.rows || a.cols != p.rows {
            return Err(CrosscapError::NumericalFailure {
                stage: "congruent_project".into(),
                reason: format!(
                    "projection rows {} must match square matrix size {}x{}",
                    p.rows, a.rows, a.cols
                ),
            });
        }
        // Build P^T in CSR-like row buckets
        let mut pt_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); p.cols];
        for r in 0..p.rows {
            for idx in p.row_ptr[r]..p.row_ptr[r + 1] {
                pt_rows[p.col_idx[idx]].push((r, p.values[idx]));
            }
        }
        // Compute (A * P) rows as sparse lists, then multiply by P^T.
        let mut coo = CooMatrix::new(p.cols, p.cols);
        for i in 0..p.cols {
            // Accumulate row i of (P^T * A) over raw indices
            let mut row_a: BTreeMap<usize, f64> = BTreeMap::new();
            for &(raw_r, p_val) in &pt_rows[i] {
                for idx in a.row_ptr[raw_r]..a.row_ptr[raw_r + 1] {
                    *row_a.entry(a.col_idx[idx]).or_insert(0.0) += p_val * a.values[idx];
                }
            }
            // Multiply row_a by P
            let mut out_row: BTreeMap<usize, f64> = BTreeMap::new();
            for (raw_c, val) in row_a {
                for idx in p.row_ptr[raw_c]..p.row_ptr[raw_c + 1] {
                    *out_row.entry(p.col_idx[idx]).or_insert(0.0) += val * p.values[idx];
                }
            }
            for (j, v) in out_row {
                if v.abs() > 1e-18 {
                    coo.push(i, j, v);
                }
            }
        }
        Ok(coo.to_csr())
    }

    #[test]
    fn projection_sparse_rows_match_exact_prior_and_dense_oracle() {
        let mut a = CooMatrix::new(5, 5);
        let mut p = CooMatrix::new(5, 3);
        for i in 0..5 {
            a.push(i, i, 3.0);
            if i + 1 < 5 {
                a.push(i, i + 1, -1.0);
                a.push(i + 1, i, -1.0);
            }
            p.push(i, i % 3, if i % 2 == 0 { 1.0 } else { -1.0 });
            p.push(i, (i + 1) % 3, 0.5);
        }
        let a = a.to_csr();
        let p = p.to_csr();
        let result = a.congruent_project(&p).unwrap();
        assert_eq!(result, prior_projection(&a, &p).unwrap());
        let dense_a = a.to_dense();
        let mut dense_p = [[0.0; 3]; 5];
        for (r, row) in dense_p.iter_mut().enumerate() {
            for k in p.row_ptr[r]..p.row_ptr[r + 1] {
                row[p.col_idx[k]] = p.values[k];
            }
        }
        let dense_output = result.to_dense();
        for i in 0..3 {
            for j in 0..3 {
                let mut expected = 0.0;
                for r in 0..5 {
                    for c in 0..5 {
                        expected += dense_p[r][i] * dense_a.get(r, c) * dense_p[c][j];
                    }
                }
                assert_eq!(dense_output.get(i, j), expected);
            }
        }

        let n = 4096;
        let mut a = CooMatrix::new(n, n);
        let mut p = CooMatrix::new(n, n / 2);
        for i in 0..n {
            a.push(i, i, 4.0);
            if i + 1 < n {
                a.push(i, i + 1, -1.0);
                a.push(i + 1, i, -1.0);
            }
            p.push(i, i / 2, 1.0);
        }
        let a = a.to_csr();
        let p = p.to_csr();
        let before = std::time::Instant::now();
        let prior = prior_projection(&a, &p).unwrap();
        let old_elapsed = before.elapsed();
        let before = std::time::Instant::now();
        let current = a.congruent_project(&p).unwrap();
        let new_elapsed = before.elapsed();
        assert_eq!(current, prior);
        let nnz = current.nnz();
        assert_eq!(nnz, 3 * (n / 2) - 2);
        println!(
            "Projection CSR: avoided {nnz} output COO triplets and second row maps; prior={old_elapsed:?} current={new_elapsed:?}"
        );
    }

    #[test]
    fn cholesky_and_jacobi_recover_exact_spd_system() {
        let mut m = SymMatrix::zeros(3);
        m.set(0, 0, 4.0);
        m.set(0, 1, 1.0);
        m.set(1, 0, 1.0);
        m.set(1, 1, 3.0);
        m.set(1, 2, 1.0);
        m.set(2, 1, 1.0);
        m.set(2, 2, 2.0);
        let ld = m.log_det_spd().unwrap();
        // det = 4*(6-1) - 1*(2) = 18
        assert!((ld - 18.0_f64.ln()).abs() < 1e-12);
        let (evals, _) = m.jacobi_eig(1e-14, 100).unwrap();
        let prod: f64 = evals.iter().product();
        assert!((prod - 18.0).abs() < 1e-11);
    }
}
