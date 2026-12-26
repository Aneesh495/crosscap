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

    /// Exact dyadic subdivision enclosure on the abstract unit interval.
    /// Depth 0 is the Bernstein hull; each midpoint split only tightens it.
    /// Explicit finite budgets avoid expanding unbounded coefficient vectors.
    pub fn unit_range_refined(&self, depth: usize) -> Result<(BigRational, BigRational)> {
        if depth > 6 || self.coeffs.len() > 33 {
            return Err(CrosscapError::InvalidParameter {
                name: "unit range budget".into(),
                reason: "degree must be at most 32 and subdivision depth at most 6".into(),
            });
        }
        if self.is_zero() {
            return Ok((BigRational::zero(), BigRational::zero()));
        }
        let n = self.coeffs.len() - 1;
        let mut bs = Vec::with_capacity(n + 1);
        for k in 0..=n {
            let mut w = BigRational::one();
            let mut b = BigRational::zero();
            for (i, c) in self.coeffs.iter().take(k + 1).enumerate() {
                b = b + c.clone() * w.clone();
                if i < k {
                    w = w * BigRational::from_ratio((k-i) as i64, (n-i) as i64)?;
                }
            }
            bs.push(b);
        }
        let mut leaves = vec![bs];
        let two = BigRational::from_i64(2);
        for _ in 0..depth {
            let mut next = Vec::with_capacity(leaves.len() * 2);
            for mut row in leaves {
                let mut left = vec![row[0].clone()];
                let mut right = vec![row.last().unwrap().clone()];
                while row.len() > 1 {
                    row = row.windows(2).map(|w|
                        (w[0].clone() + w[1].clone()) / two.clone()).collect();
                    left.push(row[0].clone());
                    right.push(row.last().unwrap().clone());
                }
                right.reverse();
                next.extend([left, right]);
            }
            leaves = next;
        }
        let lo = leaves.iter().flatten().min().unwrap().clone();
        let hi = leaves.iter().flatten().max().unwrap().clone();
        Ok((lo, hi))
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
    fn dyadic_range_refinement_is_nested_and_exact_at_quadratic_extremum() {
        let p = RationalPoly::from_i64_coeffs(&[0, 1, -1]);
        let zero = BigRational::zero();
        assert_eq!(p.unit_range_refined(0).unwrap(), (zero.clone(), BigRational::from_ratio(1, 2).unwrap()));
        assert_eq!(p.unit_range_refined(1).unwrap(), (zero.clone(), BigRational::from_ratio(1, 4).unwrap()));
        assert_eq!(RationalPoly::zero().unit_range_refined(2).unwrap(), (zero.clone(), zero));
        assert!(p.unit_range_refined(7).is_err());
        for a in -2..=2 {
            for b in -2..=2 {
                for c in -2..=2 {
                    let q = RationalPoly::from_i64_coeffs(&[a,b,c]);
                    let mut parent = q.unit_range_refined(0).unwrap();
                    for depth in 1..=3 {
                        let (lo,hi) = q.unit_range_refined(depth).unwrap();
                        assert!(parent.0 <= lo && hi <= parent.1);
                        for i in 0..=8 {
                            let x = BigRational::from_ratio(i,8).unwrap();
                            let y = q.eval(&x);
                            assert!(lo <= y && y <= hi);
                        }
                        parent = (lo,hi);
                    }
                }
            }
        }
    }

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
