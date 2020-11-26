//! Exact arbitrary-precision `BigRational` dense matrix engine: RREF,
//! exact determinant, exact nullspace kernel basis, and Faddeev-LeVerrier
//! characteristic polynomial free of floating-point rounding drift.

use crosscap_types_inner::{BigRational, CrosscapError, Result};

mod crosscap_types_inner {
    pub use crate::error::{CrosscapError, Result};
    pub use crate::rational::BigRational;
}

/// Exact rational `rows x cols` dense matrix over Q.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RationalMatrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<BigRational>,
}

impl RationalMatrix {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![BigRational::zero(); rows * cols],
        }
    }

    pub fn from_i64(rows: usize, cols: usize, vals: &[i64]) -> Result<Self> {
        if vals.len() != rows * cols {
            return Err(CrosscapError::InvalidParameter {
                name: "rational_matrix".into(),
                reason: "element count does not match rows * cols".into(),
            });
        }
        Ok(Self {
            rows,
            cols,
            data: vals.iter().map(|&v| BigRational::from_i64(v)).collect(),
        })
    }

    pub fn identity(n: usize) -> Self {
        let mut m = Self::zeros(n, n);
        for i in 0..n {
            m.set(i, i, BigRational::one());
        }
        m
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> &BigRational {
        &self.data[r * self.cols + c]
    }

    #[inline]
    pub fn set(&mut self, r: usize, c: usize, val: BigRational) {
        self.data[r * self.cols + c] = val;
    }

    pub fn mul(&self, rhs: &Self) -> Result<Self> {
        if self.cols != rhs.rows {
            return Err(CrosscapError::InvalidParameter {
                name: "matrix_mul".into(),
                reason: "dimension mismatch".into(),
            });
        }
        let mut out = Self::zeros(self.rows, rhs.cols);
        for i in 0..self.rows {
            for k in 0..self.cols {
                let aik = self.get(i, k).clone();
                if aik.is_zero() {
                    continue;
                }
                for j in 0..rhs.cols {
                    let prod = aik.clone() * rhs.get(k, j).clone();
                    let next = out.get(i, j).clone() + prod;
                    out.set(i, j, next);
                }
            }
        }
        Ok(out)
    }

    pub fn trace(&self) -> Result<BigRational> {
        if self.rows != self.cols {
            return Err(CrosscapError::InvalidParameter {
                name: "trace".into(),
                reason: "matrix must be square".into(),
            });
        }
        let mut acc = BigRational::zero();
        for i in 0..self.rows {
            acc = acc + self.get(i, i).clone();
        }
        Ok(acc)
    }

    /// Compute exact Reduced Row Echelon Form (RREF), returning `(rref, pivot_cols)`.
    pub fn rref(&self) -> (Self, Vec<usize>) {
        let mut a = self.clone();
        let mut pivots = Vec::new();
        let mut r = 0usize;

        for c in 0..a.cols {
            if r >= a.rows {
                break;
            }
            let mut piv = None;
            for i in r..a.rows {
                if !a.get(i, c).is_zero() {
                    piv = Some(i);
                    break;
                }
            }
            let Some(p_row) = piv else {
                continue;
            };
            if p_row != r {
                for j in 0..a.cols {
                    let tmp = a.get(r, j).clone();
                    let v = a.get(p_row, j).clone();
                    a.set(r, j, v);
                    a.set(p_row, j, tmp);
                }
            }
            let pv = a.get(r, c).clone();
            for j in c..a.cols {
                let scaled = a.get(r, j).clone() / pv.clone();
                a.set(r, j, scaled);
            }
            for i in 0..a.rows {
                if i == r {
                    continue;
                }
                let factor = a.get(i, c).clone();
                if factor.is_zero() {
                    continue;
                }
                for j in c..a.cols {
                    let upd = a.get(i, j).clone() - factor.clone() * a.get(r, j).clone();
                    a.set(i, j, upd);
                }
            }
            pivots.push(c);
            r += 1;
        }
        (a, pivots)
    }

    /// Extract exact rational basis vectors for right nullspace `ker(self)`.
    pub fn nullspace_basis(&self) -> Vec<Vec<BigRational>> {
        let (rref, pivots) = self.rref();
        let mut is_piv = vec![false; self.cols];
        for &p in &pivots {
            is_piv[p] = true;
        }
        let mut basis = Vec::new();
        for free_col in 0..self.cols {
            if is_piv[free_col] {
                continue;
            }
            let mut vec_x = vec![BigRational::zero(); self.cols];
            vec_x[free_col] = BigRational::one();
            for (r_idx, &piv_col) in pivots.iter().enumerate() {
                vec_x[piv_col] = -rref.get(r_idx, free_col).clone();
            }
            basis.push(vec_x);
        }
        basis
    }

    /// Compute exact determinant via Gaussian elimination over Q.
    pub fn determinant(&self) -> Result<BigRational> {
        if self.rows != self.cols {
            return Err(CrosscapError::InvalidParameter {
                name: "determinant".into(),
                reason: "matrix must be square".into(),
            });
        }
        let n = self.rows;
        let mut a = self.clone();
        let mut det = BigRational::one();

        for c in 0..n {
            let mut piv = None;
            for i in c..n {
                if !a.get(i, c).is_zero() {
                    piv = Some(i);
                    break;
                }
            }
            let Some(p_row) = piv else {
                return Ok(BigRational::zero());
            };
            if p_row != c {
                det = -det;
                for j in c..n {
                    let tmp = a.get(c, j).clone();
                    let v = a.get(p_row, j).clone();
                    a.set(c, j, v);
                    a.set(p_row, j, tmp);
                }
            }
            let pv = a.get(c, c).clone();
            det = det * pv.clone();
            for i in (c + 1)..n {
                let factor = a.get(i, c).clone() / pv.clone();
                if factor.is_zero() {
                    continue;
                }
                for j in c..n {
                    let upd = a.get(i, j).clone() - factor.clone() * a.get(c, j).clone();
                    a.set(i, j, upd);
                }
            }
        }
        Ok(det)
    }

    /// Compute exact matrix inverse over Q.
    pub fn inverse(&self) -> Result<Self> {
        if self.rows != self.cols {
            return Err(CrosscapError::InvalidParameter {
                name: "inverse".into(),
                reason: "matrix must be square".into(),
            });
        }
        let n = self.rows;
        let mut aug = Self::zeros(n, 2 * n);
        for i in 0..n {
            for j in 0..n {
                aug.set(i, j, self.get(i, j).clone());
            }
            aug.set(i, n + i, BigRational::one());
        }
        let (rref, pivots) = aug.rref();
        if pivots.len() < n || pivots[n - 1] >= n {
            return Err(CrosscapError::DegenerateEmbedding {
                profile: "RationalMatrix::inverse".into(),
                reason: "matrix is singular over Q".into(),
            });
        }
        let mut inv = Self::zeros(n, n);
        for i in 0..n {
            for j in 0..n {
                inv.set(i, j, rref.get(i, n + j).clone());
            }
        }
        Ok(inv)
    }

    /// Compute exact Faddeev-LeVerrier characteristic polynomial coefficients
    /// `det(lambda I - A) = sum_{k=0..n} c[k] lambda^k` over Q (`c[n] = 1`).
    pub fn characteristic_polynomial(&self) -> Result<Vec<BigRational>> {
        if self.rows != self.cols {
            return Err(CrosscapError::InvalidParameter {
                name: "char_poly".into(),
                reason: "matrix must be square".into(),
            });
        }
        let n = self.rows;
        let mut coeffs = vec![BigRational::zero(); n + 1];
        coeffs[n] = BigRational::one();
        let id = Self::identity(n);
        let mut m = Self::zeros(n, n);

        for k in 1..=n {
            // M_k = A M_{k-1} + c_{n-k+1} I
            let next_m = if k == 1 {
                id.clone()
            } else {
                let am = self.mul(&m)?;
                let c_prev = coeffs[n - k + 1].clone();
                let mut sum = Self::zeros(n, n);
                for i in 0..n {
                    for j in 0..n {
                        let add_id = if i == j { c_prev.clone() } else { BigRational::zero() };
                        sum.set(i, j, am.get(i, j).clone() + add_id);
                    }
                }
                sum
            };
            let tr = self.mul(&next_m)?.trace()?;
            coeffs[n - k] = -(tr / BigRational::from_i64(k as i64));
            m = next_m;
        }
        Ok(coeffs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_rational_matrix_rref_det_inverse_and_faddeev_leverrier_agree() {
        // Hilbert 3x3 exact matrix over Q
        let mut h = RationalMatrix::zeros(3, 3);
        for i in 0..3 {
            for j in 0..3 {
                h.set(
                    i,
                    j,
                    BigRational::from_i64(1) / BigRational::from_i64((i + j + 1) as i64),
                );
            }
        }
        let det = h.determinant().unwrap();
        assert_eq!(det, BigRational::from_i64(1) / BigRational::from_i64(2160));
        let inv = h.inverse().unwrap();
        let prod = h.mul(&inv).unwrap();
        assert_eq!(prod, RationalMatrix::identity(3));

        let poly = h.characteristic_polynomial().unwrap();
        // Constant term c[0] = (-1)^n * det(H) = -det(H)
        assert_eq!(poly[0], -det);

        // Rank-2 singular Mobius incidence matrix check: nullity == 1
        let m = RationalMatrix::from_i64(3, 3, &[1, -1, 0, 0, 1, -1, -1, 0, 1]).unwrap();
        let basis = m.nullspace_basis();
        assert_eq!(basis.len(), 1);
        assert_eq!(basis[0], vec![BigRational::one(); 3]);
    }
}
