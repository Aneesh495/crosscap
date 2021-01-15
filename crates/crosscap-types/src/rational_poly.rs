//! Exact univariate polynomial ring `Q[x]` over arbitrary-precision `BigRational`:
//! polynomial addition/multiplication, Euclidean division with remainder, polynomial GCD,
//! formal derivative, and exact Sturm real-root isolation in arbitrary rational intervals `(a, b]`.

use crate::error::{CrosscapError, Result};
use crate::rational::BigRational;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RationalPoly {
    /// Coefficients in ascending degree `[c_0, c_1, ..., c_d]`, canonicalized so trailing zeros are stripped.
    pub coeffs: Vec<BigRational>,
}

impl RationalPoly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn from_coeffs(mut coeffs: Vec<BigRational>) -> Self {
        while matches!(coeffs.last(), Some(c) if c.is_zero()) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn from_i64_coeffs(vals: &[i64]) -> Self {
        let coeffs: Vec<BigRational> = vals.iter().map(|&v| BigRational::from_i64(v)).collect();
        Self::from_coeffs(coeffs)
    }

    pub fn degree(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn eval(&self, x: &BigRational) -> BigRational {
        let mut acc = BigRational::zero();
        for c in self.coeffs.iter().rev() {
            acc = acc * x.clone() + c.clone();
        }
        acc
    }

    pub fn derivative(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (k, c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(c.clone() * BigRational::from_i64(k as i64));
        }
        Self::from_coeffs(out)
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).cloned().unwrap_or_else(BigRational::zero);
            let b = rhs.coeffs.get(i).cloned().unwrap_or_else(BigRational::zero);
            out.push(a + b);
        }
        Self::from_coeffs(out)
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).cloned().unwrap_or_else(BigRational::zero);
            let b = rhs.coeffs.get(i).cloned().unwrap_or_else(BigRational::zero);
            out.push(a - b);
        }
        Self::from_coeffs(out)
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![BigRational::zero(); self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, a) in self.coeffs.iter().enumerate() {
            for (j, b) in rhs.coeffs.iter().enumerate() {
                out[i + j] = out[i + j].clone() + a.clone() * b.clone();
            }
        }
        Self::from_coeffs(out)
    }

    pub fn neg(&self) -> Self {
        Self::from_coeffs(self.coeffs.iter().map(|c| -c.clone()).collect())
    }

    /// Exact Euclidean polynomial division returning `(quotient, remainder)`.
    pub fn div_rem(&self, divisor: &Self) -> Result<(Self, Self)> {
        if divisor.is_zero() {
            return Err(CrosscapError::InvalidParameter {
                name: "divisor".into(),
                reason: "division by zero polynomial".into(),
            });
        }
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.coeffs.len() - 1;
        let lead = divisor.coeffs[d_deg].clone();
        if rem.len() <= d_deg {
            return Ok((Self::zero(), Self::from_coeffs(rem)));
        }
        let mut quot = vec![BigRational::zero(); rem.len() - d_deg];
        while rem.len() > d_deg {
            let cur_deg = rem.len() - 1;
            let shift = cur_deg - d_deg;
            let factor = rem[cur_deg].clone() / lead.clone();
            quot[shift] = factor.clone();
            for j in 0..=d_deg {
                rem[j + shift] = rem[j + shift].clone() - factor.clone() * divisor.coeffs[j].clone();
            }
            while matches!(rem.last(), Some(c) if c.is_zero()) {
                rem.pop();
            }
        }
        Ok((Self::from_coeffs(quot), Self::from_coeffs(rem)))
    }

    /// Monic exact Euclidean GCD over `Q[x]`.
    pub fn gcd(&self, other: &Self) -> Result<Self> {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b)?;
            a = b;
            b = r;
        }
        if a.is_zero() {
            return Ok(a);
        }
        let lead = a.coeffs.last().unwrap().clone();
        let norm: Vec<BigRational> = a.coeffs.into_iter().map(|c| c / lead.clone()).collect();
        Ok(Self::from_coeffs(norm))
    }

    /// Exact Sturm chain real-root count inside half-open rational interval `(a, b]`.
    /// Requires `self` to be squarefree (or divides out `gcd(p, p')` first automatically!).
    pub fn count_real_roots(&self, a: &BigRational, b: &BigRational) -> Result<usize> {
        if a >= b {
            return Ok(0);
        }
        let dp = self.derivative();
        let g = self.gcd(&dp)?;
        let (sqf, _) = self.div_rem(&g)?;
        if sqf.degree().unwrap_or(0) == 0 {
            return Ok(0);
        }

        let mut chain = vec![sqf.clone(), sqf.derivative()];
        while chain.last().unwrap().degree().unwrap_or(0) > 0 {
            let n = chain.len();
            let (_, r) = chain[n - 2].div_rem(&chain[n - 1])?;
            if r.is_zero() {
                break;
            }
            chain.push(r.neg());
        }

        let variations = |x: &BigRational| -> usize {
            let mut prev_sign = 0i8;
            let mut count = 0usize;
            for poly in &chain {
                let v = poly.eval(x);
                if v.is_zero() {
                    continue;
                }
                let s = if v > BigRational::zero() { 1i8 } else { -1i8 };
                if prev_sign != 0 && s != prev_sign {
                    count += 1;
                }
                prev_sign = s;
            }
            count
        };
        let va = variations(a);
        let vb = variations(b);
        Ok(va.saturating_sub(vb))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rational_poly_gcd_and_sturm_exact_root_counting_work() {
        // Wilkinson-like exact product (x - 1)(x - 2)(x - 3)^2 = x^4 - 9x^3 + 29x^2 - 39x + 18
        let p = RationalPoly::from_i64_coeffs(&[-1, 1])
            .mul(&RationalPoly::from_i64_coeffs(&[-2, 1]))
            .mul(&RationalPoly::from_i64_coeffs(&[-3, 1]))
            .mul(&RationalPoly::from_i64_coeffs(&[-3, 1]));
        let dp = p.derivative();
        let g = p.gcd(&dp).unwrap();
        // Repeated root (x - 3) is recovered exactly as monic factor!
        assert_eq!(g, RationalPoly::from_i64_coeffs(&[-3, 1]));

        // Sturm distinct root count on (0, 4]: 3 roots (1, 2, 3); on (1, 2]: 1 root (2)!
        let r_all = p
            .count_real_roots(&BigRational::from_i64(0), &BigRational::from_i64(4))
            .unwrap();
        assert_eq!(r_all, 3);
        let r_mid = p
            .count_real_roots(&BigRational::from_i64(1), &BigRational::from_i64(2))
            .unwrap();
        assert_eq!(r_mid, 1);
    }
}
