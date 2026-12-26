//! Exact arbitrary-precision rational arithmetic over BigInt for symbolic
//! mode-frequency degeneracy checks, Euler/Betti invariants, and rational aspect ratios.

use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};
use num_bigint::{BigInt, Sign};
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use crate::error::{CrosscapError, Result};

/// Reduced exact rational number p / q with q > 0.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct BigRational {
    num: BigInt,
    den: BigInt,
}

impl Serialize for BigRational {
    fn serialize<S: Serializer>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error> {
        serializer.serialize_str(&self.to_string())
    }
}

impl<'de> Deserialize<'de> for BigRational {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> std::result::Result<Self, D::Error> {
        let s = String::deserialize(deserializer)?;
        if let Some((a, b)) = s.split_once('/') {
            let num = a.parse::<BigInt>().map_err(serde::de::Error::custom)?;
            let den = b.parse::<BigInt>().map_err(serde::de::Error::custom)?;
            Self::new(num, den).map_err(serde::de::Error::custom)
        } else {
            let num = s.parse::<BigInt>().map_err(serde::de::Error::custom)?;
            Ok(Self::normalize(num, BigInt::from(1)))
        }
    }
}

impl BigRational {
    pub fn zero() -> Self {
        Self {
            num: BigInt::from(0),
            den: BigInt::from(1),
        }
    }

    pub fn one() -> Self {
        Self {
            num: BigInt::from(1),
            den: BigInt::from(1),
        }
    }

    pub fn from_i64(n: i64) -> Self {
        Self {
            num: BigInt::from(n),
            den: BigInt::from(1),
        }
    }

    pub fn new(num: BigInt, den: BigInt) -> Result<Self> {
        if den.sign() == Sign::NoSign {
            return Err(CrosscapError::InvalidParameter {
                name: "denominator".into(),
                reason: "rational denominator cannot be zero".into(),
            });
        }
        Ok(Self::normalize(num, den))
    }

    pub fn from_ratio(num: i64, den: i64) -> Result<Self> {
        Self::new(BigInt::from(num), BigInt::from(den))
    }

    fn normalize(mut num: BigInt, mut den: BigInt) -> Self {
        if den.sign() == Sign::Minus {
            num = -num;
            den = -den;
        }
        if num.sign() == Sign::NoSign {
            return Self::zero();
        }
        let g = gcd_bigint(abs_bigint(&num), den.clone());
        Self {
            num: num / &g,
            den: den / &g,
        }
    }

    pub fn numerator(&self) -> &BigInt {
        &self.num
    }

    pub fn denominator(&self) -> &BigInt {
        &self.den
    }

    pub fn is_zero(&self) -> bool {
        self.num.sign() == Sign::NoSign
    }

    pub fn abs(&self) -> Self {
        if self.num.sign() == Sign::Minus {
            -self.clone()
        } else {
            self.clone()
        }
    }

    /// Convert the exact ratio to binary64, rounding nearest with ties to even.
    /// The numerator and denominator are never converted separately to floats.
    pub fn to_f64(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let sign = if self.num.sign() == Sign::Minus { 1u64 << 63 } else { 0 };
        let n = abs_bigint(&self.num);
        let d = &self.den;
        let diff = i128::from(n.bits()) - i128::from(d.bits());
        if diff > 1024 {
            return f64::from_bits(sign | (0x7ffu64 << 52));
        }
        if diff < -1075 {
            return f64::from_bits(sign);
        }
        let mut exponent = diff as i32;
        // A bit-length difference is at most one above floor(log2(n/d)).
        let below = if exponent >= 0 {
            n.cmp(&(d << exponent as usize)).is_lt()
        } else {
            (&n << (-exponent) as usize).cmp(d).is_lt()
        };
        if below {
            exponent -= 1;
        }
        if exponent > 1023 {
            return f64::from_bits(sign | (0x7ffu64 << 52));
        }
        if exponent < -1075 {
            return f64::from_bits(sign);
        }
        // Round at the exact binary quantum: e-52 for normal numbers,
        // -1074 for subnormals. Integer quotient/remainder resolves ties.
        let subnormal = exponent < -1022;
        let shift = if subnormal { 1074 } else { 52 - exponent };
        let (scaled_n, scaled_d) = if shift >= 0 {
            (&n << shift as usize, d.clone())
        } else {
            (n, d << (-shift) as usize)
        };
        let q = &scaled_n / &scaled_d;
        let remainder = scaled_n % &scaled_d;
        let (_, digits) = q.to_u64_digits();
        let mut significand = digits.first().copied().unwrap_or(0);
        let twice_remainder = remainder << 1usize;
        if twice_remainder > scaled_d || (twice_remainder == scaled_d && significand & 1 == 1) {
            significand += 1;
        }
        if subnormal {
            // Carry into the smallest normal is encoded by bit 52 itself.
            return f64::from_bits(sign | significand);
        }
        if significand == (1u64 << 53) {
            significand >>= 1;
            exponent += 1;
        }
        if exponent > 1023 {
            return f64::from_bits(sign | (0x7ffu64 << 52));
        }
        let exponent_bits = ((exponent + 1023) as u64) << 52;
        f64::from_bits(sign | exponent_bits | (significand - (1u64 << 52)))
    }
}

fn abs_bigint(x: &BigInt) -> BigInt {
    if x.sign() == Sign::Minus {
        -x.clone()
    } else {
        x.clone()
    }
}

fn gcd_bigint(mut a: BigInt, mut b: BigInt) -> BigInt {
    while b.sign() != Sign::NoSign {
        let r = &a % &b;
        a = b;
        b = r;
    }
    if a.sign() == Sign::NoSign {
        BigInt::from(1)
    } else {
        a
    }
}

impl Ord for BigRational {
    fn cmp(&self, other: &Self) -> Ordering {
        (&self.num * &other.den).cmp(&(&other.num * &self.den))
    }
}

impl PartialOrd for BigRational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Neg for BigRational {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            num: -self.num,
            den: self.den,
        }
    }
}

impl Add for BigRational {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::normalize(
            &self.num * &rhs.den + &rhs.num * &self.den,
            &self.den * &rhs.den,
        )
    }
}

impl Sub for BigRational {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::normalize(
            &self.num * &rhs.den - &rhs.num * &self.den,
            &self.den * &rhs.den,
        )
    }
}

impl Mul for BigRational {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::normalize(&self.num * &rhs.num, &self.den * &rhs.den)
    }
}

impl Div for BigRational {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        assert!(!rhs.is_zero(), "division by zero BigRational");
        Self::normalize(&self.num * &rhs.den, &self.den * &rhs.num)
    }
}

impl fmt::Display for BigRational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.den == BigInt::from(1) {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

/// Exact symbolic dimensionless eigenvalue coefficient (n^2 / W^2 + r^2 / L^2)
/// in units of pi^2 for rational width/length pairs, detecting true accidental
/// degeneracies (Pythagorean lattice collisions) free of floating-point rounding.
pub fn exact_strip_frequency_coeff(
    n: u64,
    r: u64,
    width: &BigRational,
    length: &BigRational,
) -> BigRational {
    let w2 = width.clone() * width.clone();
    let l2 = length.clone() * length.clone();
    let n2 = BigRational::from_i64((n * n) as i64);
    let r2 = BigRational::from_i64((r * r) as i64);
    (n2 / w2) + (r2 / l2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_rational_detects_pythagorean_accidental_degeneracy_on_square_mobius() {
        let w = BigRational::one();
        let l = BigRational::one();
        // (n=1, r=7) vs (n=5, r=5): 1 + 49 = 50 == 25 + 25!
        let f1 = exact_strip_frequency_coeff(1, 7, &w, &l);
        let f2 = exact_strip_frequency_coeff(5, 5, &w, &l);
        assert_eq!(f1, f2);
        assert_eq!(f1, BigRational::from_i64(50));
    }

    #[test]
    fn rational_conversion_rounds_balanced_huge_and_subnormal_values() {
        let huge = BigInt::from(1) << 2000usize;
        let a = BigRational::new(&huge * 3 + 1, &huge * 2).unwrap();
        assert_eq!(a.to_f64(), 1.5);
        assert_eq!((-a).to_f64(), -1.5);
        let half_subnormal = BigInt::from(1) << 1075usize;
        let below = BigRational::new(BigInt::from(1), half_subnormal.clone()).unwrap();
        assert_eq!(below.to_f64().to_bits(), 0);
        assert_eq!((-below).to_f64().to_bits(), 1u64 << 63);
        let tie = BigRational::new(BigInt::from(3), half_subnormal).unwrap();
        assert_eq!(tie.to_f64().to_bits(), 2);
        let one_midpoint = (BigInt::from(1) << 53usize) + 1;
        let one_denominator = BigInt::from(1) << 53usize;
        assert_eq!(BigRational::new(one_midpoint, one_denominator).unwrap().to_f64(), 1.0);
        let overflow_midpoint = (BigInt::from(1) << 1024usize) - (BigInt::from(1) << 970usize);
        assert_eq!(BigRational::new(&overflow_midpoint - 1, BigInt::from(1)).unwrap().to_f64(), f64::MAX);
        assert_eq!(BigRational::new(overflow_midpoint, BigInt::from(1)).unwrap().to_f64(), f64::INFINITY);
    }
}
