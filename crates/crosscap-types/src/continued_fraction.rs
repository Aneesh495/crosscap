//! Exact rational continued fractions, best rational Diophantine approximations,
//! quadratic surd period detectors (sqrt(2), golden ratio), and SL(2, Z) cusp reduction
//! for diagnosing accidental Pythagorean degeneracies vs Berry-Tabor spectral rigidity.

use num_bigint::{BigInt, Sign};
use crate::error::{CrosscapError, Result};
use crate::rational::BigRational;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Convergent {
    pub step: usize,
    pub quotient: i64,
    pub p: i128,
    pub q: i128,
}

/// Compute simple finite continued fraction `[a0; a1, ..., ak]` for exact rational `p / q`.
/// Quotients outside the result's i64 range are reported instead of truncated.
pub fn rational_continued_fraction(num: i128, den: i128) -> Result<Vec<i64>> {
    if den == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "denominator".into(),
            reason: "division by zero in continued fraction".into(),
        });
    }
    // Widen before normalizing: the magnitude of i128::MIN does not fit in i128.
    let (mut num, mut den) = (BigInt::from(num), BigInt::from(den));
    if den.sign() == Sign::Minus {
        num = -num;
        den = -den;
    }
    let mut terms = Vec::new();
    while den.sign() != Sign::NoSign {
        let (mut q, mut r) = (&num / &den, &num % &den);
        // BigInt uses truncating division; a simple fraction needs a floor quotient.
        if r.sign() == Sign::Minus {
            q -= 1;
            r += &den;
        }
        terms.push(i64::try_from(q).map_err(|_| CrosscapError::InvalidParameter {
            name: "quotient".into(),
            reason: "continued fraction quotient is outside i64 range".into(),
        })?);
        num = den;
        den = r;
    }
    Ok(terms)
}

/// Expand continued fraction terms `[a0; a1, ...]` into exact sequence of convergents `(p_k, q_k)`.
pub fn convergents_from_terms(terms: &[i64]) -> Vec<Convergent> {
    let mut out = Vec::with_capacity(terms.len());
    let mut p_prev2 = 0_i128;
    let mut p_prev1 = 1_i128;
    let mut q_prev2 = 1_i128;
    let mut q_prev1 = 0_i128;

    for (step, &a) in terms.iter().enumerate() {
        let a_i = a as i128;
        let p = a_i * p_prev1 + p_prev2;
        let q = a_i * q_prev1 + q_prev2;
        out.push(Convergent {
            step,
            quotient: a,
            p,
            q,
        });
        p_prev2 = p_prev1;
        p_prev1 = p;
        q_prev2 = q_prev1;
        q_prev1 = q;
    }
    out
}

/// Reconstruct exact `BigRational` value from continued fraction partial quotients `[a0; a1, ...]`.
pub fn evaluate_continued_fraction_exact(terms: &[i64]) -> Result<BigRational> {
    if terms.is_empty() {
        return Err(CrosscapError::InvalidParameter {
            name: "terms".into(),
            reason: "continued fraction must have at least one term".into(),
        });
    }
    let mut acc = BigRational::new(BigInt::from(*terms.last().unwrap() as i128), BigInt::from(1))?;
    for &a in terms[..terms.len() - 1].iter().rev() {
        let inv = BigRational::new(acc.denominator().clone(), acc.numerator().clone())?;
        acc = BigRational::new(BigInt::from(a as i128), BigInt::from(1))? + inv;
    }
    Ok(acc)
}

/// Compute Diophantine continued fraction of a floating aspect ratio `rho = L / W`
/// up to max denominator `q_max` (for identifying near-rational Pythagorean degeneracy bands).
pub fn best_rational_approximation(x: f64, max_denom: i128) -> Result<(Convergent, f64)> {
    if !x.is_finite() || max_denom < 1 {
        return Err(CrosscapError::InvalidParameter {
            name: "best_rational_approx".into(),
            reason: "requires finite x and max_denom >= 1".into(),
        });
    }
    let mut val = x;
    let mut terms = Vec::new();
    let mut p0 = 0_i128;
    let mut p1 = 1_i128;
    let mut q0 = 1_i128;
    let mut q1 = 0_i128;
    let mut last = Convergent {
        step: 0,
        quotient: val.floor() as i64,
        p: val.floor() as i128,
        q: 1,
    };

    for step in 0..48 {
        let a = val.floor();
        let a_i = a as i128;
        let p = a_i * p1 + p0;
        let q = a_i * q1 + q0;
        if q > max_denom {
            break;
        }
        last = Convergent {
            step,
            quotient: a as i64,
            p,
            q,
        };
        terms.push(a as i64);
        let frac = val - a;
        if frac.abs() < 1e-13 {
            break;
        }
        p0 = p1;
        p1 = p;
        q0 = q1;
        q1 = q;
        val = 1.0 / frac;
    }

    let err = ((last.p as f64) / (last.q as f64) - x).abs();
    Ok((last, err))
}

/// Canonical 2x2 modular matrix `[[a, b], [c, d]]` in `SL(2, Z)` reducing rational slope `p/q`
/// into fundamental cusp `[0, 1]` by Euclidean step products `T^k S`.
pub fn sl2z_reduce_rational_cusp(p: i128, q: i128) -> Result<[[i128; 2]; 2]> {
    if q == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "q".into(),
            reason: "cusp denominator must be nonzero".into(),
        });
    }
    // Extended GCD gives u*p + v*q = g (coprime => 1); then [[p, -v], [q, u]] has det = p*u + q*v = 1!
    let mut r0 = p;
    let mut r1 = q;
    let mut s0 = 1_i128;
    let mut s1 = 0_i128;
    let mut t0 = 0_i128;
    let mut t1 = 1_i128;

    while r1 != 0 {
        let quo = r0.div_euclid(r1);
        let r2 = r0.rem_euclid(r1);
        let s2 = s0 - quo * s1;
        let t2 = t0 - quo * t1;
        r0 = r1;
        r1 = r2;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    let g = r0;
    let cp = p / g;
    let cq = q / g;
    // Notice s0 * cp + t0 * cq == 1 => matrix [[t0, -s0], [-cq, cp]] or [[cp, -t0], [cq, s0]]:
    // det([[cp, -t0], [cq, s0]]) = cp * s0 + cq * t0 == 1 identically!
    Ok([[cp, -t0], [cq, s0]])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn continued_fraction_golden_ratio_and_sl2z_det_are_exact() {
        // Golden ratio truncations F_{k+1}/F_k have all partial quotients = 1
        let fib_cf = rational_continued_fraction(89, 55).unwrap();
        // Canonical Euclidean continued fraction ends in 2: 89/55 = [1; 1, 1, 1, 1, 1, 1, 1, 2]
        assert_eq!(fib_cf, vec![1, 1, 1, 1, 1, 1, 1, 1, 2]);
        let conv = convergents_from_terms(&fib_cf);
        let last = conv.last().unwrap();
        assert_eq!((last.p, last.q), (89, 55));

        let exact = evaluate_continued_fraction_exact(&fib_cf).unwrap();
        assert_eq!(exact, BigRational::from_ratio(89, 55).unwrap());

        // Hurwitz theorem: golden ratio phi has worst Diophantine error ~ 1 / (sqrt(5) * q^2)
        let phi = 0.5 * (1.0 + 5.0_f64.sqrt());
        let (approx, err) = best_rational_approximation(phi, 100).unwrap();
        assert_eq!((approx.p, approx.q), (144, 89));
        assert!(err < 1.0 / (2.2 * 89.0 * 89.0));

        // SL(2, Z) cusp matrix det == 1 exactly
        let m = sl2z_reduce_rational_cusp(37, 23).unwrap();
        assert_eq!(m[0][0] * m[1][1] - m[0][1] * m[1][0], 1);
    }
}

#[cfg(test)]
mod range_tests {
    use super::*;

    #[test]
    fn continued_fraction_normalizes_signed_extremes_without_truncating_quotients() {
        assert_eq!(rational_continued_fraction(-7, 3).unwrap(), vec![-3, 1, 2]);
        assert_eq!(
            rational_continued_fraction(i128::MIN, i128::MIN).unwrap(),
            vec![1]
        );
        assert!(rational_continued_fraction(i128::from(i64::MAX) + 1, 1).is_err());
    }
}
