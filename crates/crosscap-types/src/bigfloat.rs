//! Arbitrary-precision binary floating-point engine (`BigFloat`) for high-order
//! pure-Rust differential verification (e.g. 60-to-120 decimal digits) alongside
//! 106-bit `DdReal`, 212-bit `QdReal`, and the external Python `mpmath` oracle.

use std::cmp::Ordering;
use std::ops::{Add, Div, Mul, Neg, Sub};

const LIMB_BITS: u32 = 30;
const LIMB_BASE: u64 = 1u64 << LIMB_BITS;

/// Arbitrary-precision binary floating-point number:
/// value = sign * (sum_{i=0..k-1} limbs[i] * 2^{30*i}) * 2^{exp}
/// Normalized so that either all limbs are zero (`sign = 0`, `exp = 0`),
/// or `limbs.last().unwrap() > 0` with fixed limb count `prec_limbs`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BigFloat {
    pub sign: i8,
    pub limbs: Vec<u32>,
    pub exp: i64,
    pub prec_limbs: usize,
}

impl BigFloat {
    /// Create zero at target limb precision (`prec_bits` rounded up to multiples of 30).
    pub fn zero(prec_bits: usize) -> Self {
        let prec_limbs = (prec_bits.max(60) + 29) / 30;
        Self {
            sign: 0,
            limbs: Vec::new(),
            exp: 0,
            prec_limbs,
        }
    }

    pub fn from_i64(val: i64, prec_bits: usize) -> Self {
        let prec_limbs = (prec_bits.max(60) + 29) / 30;
        if val == 0 {
            return Self::zero(prec_bits);
        }
        let sign = if val < 0 { -1 } else { 1 };
        let mut mag = val.unsigned_abs();
        let mut limbs = Vec::new();
        while mag > 0 {
            limbs.push((mag % LIMB_BASE) as u32);
            mag /= LIMB_BASE;
        }
        Self::normalize(sign, limbs, 0, prec_limbs)
    }

    pub fn from_f64(val: f64, prec_bits: usize) -> Self {
        let prec_limbs = (prec_bits.max(60) + 29) / 30;
        if val == 0.0 || !val.is_finite() {
            return Self::zero(prec_bits);
        }
        let sign = if val < 0.0 { -1 } else { 1 };
        let bits = val.abs().to_bits();
        let exp_raw = ((bits >> 52) & 0x7ff) as i64;
        let frac = bits & ((1u64 << 52) - 1);
        let (mant, bin_exp) = if exp_raw == 0 {
            (frac, 1 - 1023 - 52)
        } else {
            (frac | (1u64 << 52), exp_raw - 1023 - 52)
        };
        // Represent mant * 2^bin_exp in base 2^30 cleanly using div_euclid
        let shift_limbs = bin_exp.div_euclid(LIMB_BITS as i64);
        let rem_shift = bin_exp.rem_euclid(LIMB_BITS as i64) as u32;
        let shifted = (mant as u128) << rem_shift;
        let mut limbs = Vec::new();
        let mut cur = shifted;
        while cur > 0 {
            limbs.push((cur % (LIMB_BASE as u128)) as u32);
            cur /= LIMB_BASE as u128;
        }
        Self::normalize(sign, limbs, shift_limbs * (LIMB_BITS as i64), prec_limbs)
    }

    fn normalize(sign: i8, mut limbs: Vec<u32>, mut exp: i64, prec_limbs: usize) -> Self {
        if sign == 0 {
            return Self {
                sign: 0,
                limbs: Vec::new(),
                exp: 0,
                prec_limbs,
            };
        }
        // Carry propagation
        let mut carry: u64 = 0;
        for l in &mut limbs {
            let v = (*l as u64) + carry;
            *l = (v % LIMB_BASE) as u32;
            carry = v / LIMB_BASE;
        }
        while carry > 0 {
            limbs.push((carry % LIMB_BASE) as u32);
            carry /= LIMB_BASE;
        }
        while limbs.last() == Some(&0) {
            limbs.pop();
        }
        if limbs.is_empty() {
            return Self {
                sign: 0,
                limbs: Vec::new(),
                exp: 0,
                prec_limbs,
            };
        }
        // Truncate from bottom if exceeding prec_limbs + 1 guard limb
        let keep = prec_limbs + 1;
        if limbs.len() > keep {
            let drop = limbs.len() - keep;
            limbs.drain(0..drop);
            exp += (drop as i64) * (LIMB_BITS as i64);
        }
        Self {
            sign,
            limbs,
            exp,
            prec_limbs,
        }
    }

    pub fn is_zero(&self) -> bool {
        self.sign == 0 || self.limbs.is_empty()
    }

    pub fn with_prec(&self, prec_bits: usize) -> Self {
        let prec_limbs = (prec_bits.max(60) + 29) / 30;
        Self::normalize(self.sign, self.limbs.clone(), self.exp, prec_limbs)
    }

    pub fn abs(&self) -> Self {
        let mut out = self.clone();
        if out.sign < 0 {
            out.sign = 1;
        }
        out
    }

    pub fn top_bit_exp(&self) -> i64 {
        if self.is_zero() {
            return i64::MIN / 4;
        }
        let top = *self.limbs.last().unwrap();
        let top_bits = 32 - top.leading_zeros() as i64;
        self.exp + ((self.limbs.len() as i64 - 1) * (LIMB_BITS as i64)) + top_bits - 1
    }

    pub fn to_f64(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let n = self.limbs.len();
        let take = n.min(3);
        let mut val = 0.0f64;
        for i in (n - take)..n {
            let shift = (self.exp + (i as i64) * (LIMB_BITS as i64)) as i32;
            val += (self.limbs[i] as f64) * (2.0f64).powi(shift);
        }
        if self.sign < 0 {
            -val
        } else {
            val
        }
    }

    fn cmp_abs(&self, other: &Self) -> Ordering {
        if self.is_zero() && other.is_zero() {
            return Ordering::Equal;
        }
        if self.is_zero() {
            return Ordering::Less;
        }
        if other.is_zero() {
            return Ordering::Greater;
        }
        match self.top_bit_exp().cmp(&other.top_bit_exp()) {
            Ordering::Equal => {}
            o => return o,
        }
        let min_limb_idx = self.exp.div_euclid(LIMB_BITS as i64).min(other.exp.div_euclid(LIMB_BITS as i64));
        let self_off = self.exp.div_euclid(LIMB_BITS as i64) - min_limb_idx;
        let other_off = other.exp.div_euclid(LIMB_BITS as i64) - min_limb_idx;
        let max_len = (self.limbs.len() as i64 + self_off).max(other.limbs.len() as i64 + other_off);
        for k in (0..max_len).rev() {
            let a = if k >= self_off && (k - self_off) < self.limbs.len() as i64 {
                self.limbs[(k - self_off) as usize]
            } else {
                0
            };
            let b = if k >= other_off && (k - other_off) < other.limbs.len() as i64 {
                other.limbs[(k - other_off) as usize]
            } else {
                0
            };
            match a.cmp(&b) {
                Ordering::Equal => {}
                o => return o,
            }
        }
        Ordering::Equal
    }

    pub fn add_ref(&self, rhs: &Self) -> Self {
        let prec = self.prec_limbs.max(rhs.prec_limbs);
        let prec_bits = prec * 30;
        if self.is_zero() {
            return rhs.with_prec(prec_bits);
        }
        if rhs.is_zero() {
            return self.with_prec(prec_bits);
        }
        if self.sign == rhs.sign {
            add_same_sign(self, rhs, prec)
        } else {
            match self.cmp_abs(rhs) {
                Ordering::Equal => Self::zero(prec_bits),
                Ordering::Greater => sub_abs_ordered(self, rhs, self.sign, prec),
                Ordering::Less => sub_abs_ordered(rhs, self, rhs.sign, prec),
            }
        }
    }

    pub fn mul_ref(&self, rhs: &Self) -> Self {
        let prec = self.prec_limbs.max(rhs.prec_limbs);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(prec * 30);
        }
        let mut prod = vec![0u64; self.limbs.len() + rhs.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &b) in rhs.limbs.iter().enumerate() {
                let acc = prod[i + j] + (a as u64) * (b as u64) + carry;
                prod[i + j] = acc % LIMB_BASE;
                carry = acc / LIMB_BASE;
            }
            prod[i + rhs.limbs.len()] += carry;
        }
        let limbs: Vec<u32> = prod.into_iter().map(|v| v as u32).collect();
        Self::normalize(self.sign * rhs.sign, limbs, self.exp + rhs.exp, prec)
    }

    /// Reciprocal via Newton-Raphson `x_{k+1} = x_k * (2 - a * x_k)`.
    pub fn recip(&self) -> Self {
        assert!(!self.is_zero(), "BigFloat division by zero");
        let work_bits = (self.prec_limbs + 2) * 30;
        let two = Self::from_i64(2, work_bits);
        let approx_top = Self::from_f64(1.0 / self.abs().to_f64(), work_bits);
        let a = self.abs().with_prec(work_bits);
        let mut x = approx_top;
        // 5 iterations gives > 53 * 32 > 1600 bits quadratically
        for _ in 0..6 {
            let ax = a.mul_ref(&x);
            let diff = two.add_ref(&ax.neg());
            x = x.mul_ref(&diff);
        }
        x.sign = self.sign;
        x.with_prec(self.prec_limbs * 30)
    }

    pub fn div_ref(&self, rhs: &Self) -> Self {
        self.mul_ref(&rhs.recip()).with_prec(self.prec_limbs.max(rhs.prec_limbs) * 30)
    }

    /// Square root via Newton-Raphson `y_{k+1} = 0.5 * (y_k + a / y_k)`.
    pub fn sqrt(&self) -> Self {
        assert!(self.sign >= 0, "BigFloat sqrt of negative number");
        if self.is_zero() {
            return self.clone();
        }
        let work_bits = (self.prec_limbs + 2) * 30;
        let half = Self::from_f64(0.5, work_bits);
        let a = self.with_prec(work_bits);
        let mut y = Self::from_f64(self.to_f64().sqrt(), work_bits);
        for _ in 0..6 {
            let q = a.div_ref(&y);
            y = half.mul_ref(&y.add_ref(&q));
        }
        y.with_prec(self.prec_limbs * 30)
    }

    /// Exponential via scaling `x = m * ln(2) + r` (`|r| <= 0.05` using squaring) + Taylor series.
    pub fn exp(&self) -> Self {
        let work_bits = (self.prec_limbs + 2) * 30;
        if self.is_zero() {
            return Self::from_i64(1, self.prec_limbs * 30);
        }
        // Argument halving: r = x / 2^k until |r| < 2^-8 so Taylor converges rapidly
        let k = ((self.top_bit_exp() + 8).max(0)) as usize;
        let scale = Self::from_f64((2.0f64).powi(-(k as i32)), work_bits);
        let r = self.with_prec(work_bits).mul_ref(&scale);
        let one = Self::from_i64(1, work_bits);
        let mut sum = one.clone();
        let mut term = one;
        let max_terms = (work_bits / 6).max(32);
        for n in 1..=max_terms {
            term = term.mul_ref(&r).div_ref(&Self::from_i64(n as i64, work_bits));
            sum = sum.add_ref(&term);
            if term.top_bit_exp() < -(work_bits as i64) {
                break;
            }
        }
        for _ in 0..k {
            sum = sum.mul_ref(&sum);
        }
        sum.with_prec(self.prec_limbs * 30)
    }

    /// High-precision pi via Machin's formula: `pi/4 = 4*atan(1/5) - atan(1/239)`.
    pub fn pi(prec_bits: usize) -> Self {
        let work_bits = prec_bits + 60;
        let atan_inv = |m: i64| -> Self {
            let inv_m = Self::from_i64(1, work_bits).div_ref(&Self::from_i64(m, work_bits));
            let inv_m2 = inv_m.mul_ref(&inv_m);
            let mut sum = Self::zero(work_bits);
            let mut pow = inv_m;
            for k in 0..((work_bits / 4) + 10) {
                let denom = Self::from_i64((2 * k + 1) as i64, work_bits);
                let term = pow.div_ref(&denom);
                if term.top_bit_exp() < -(work_bits as i64) {
                    break;
                }
                if k % 2 == 0 {
                    sum = sum.add_ref(&term);
                } else {
                    sum = sum.add_ref(&term.neg());
                }
                pow = pow.mul_ref(&inv_m2);
            }
            sum
        };
        let four = Self::from_i64(4, work_bits);
        let p = four
            .mul_ref(&atan_inv(5))
            .add_ref(&atan_inv(239).neg())
            .mul_ref(&four);
        p.with_prec(prec_bits)
    }
}

fn align_shift(a: &BigFloat, b: &BigFloat) -> (i64, usize, usize) {
    let min_l = (a.exp.div_euclid(LIMB_BITS as i64)).min(b.exp.div_euclid(LIMB_BITS as i64));
    let off_a = (a.exp.div_euclid(LIMB_BITS as i64) - min_l) as usize;
    let off_b = (b.exp.div_euclid(LIMB_BITS as i64) - min_l) as usize;
    (min_l * (LIMB_BITS as i64), off_a, off_b)
}

fn add_same_sign(a: &BigFloat, b: &BigFloat, prec: usize) -> BigFloat {
    let (base_exp, off_a, off_b) = align_shift(a, b);
    let len = (a.limbs.len() + off_a).max(b.limbs.len() + off_b) + 1;
    let mut out = vec![0u32; len];
    let mut carry = 0u64;
    for i in 0..len {
        let va = if i >= off_a && (i - off_a) < a.limbs.len() {
            a.limbs[i - off_a] as u64
        } else {
            0
        };
        let vb = if i >= off_b && (i - off_b) < b.limbs.len() {
            b.limbs[i - off_b] as u64
        } else {
            0
        };
        let s = va + vb + carry;
        out[i] = (s % LIMB_BASE) as u32;
        carry = s / LIMB_BASE;
    }
    BigFloat::normalize(a.sign, out, base_exp, prec)
}

fn sub_abs_ordered(larger: &BigFloat, smaller: &BigFloat, sign: i8, prec: usize) -> BigFloat {
    let (base_exp, off_l, off_s) = align_shift(larger, smaller);
    let len = (larger.limbs.len() + off_l).max(smaller.limbs.len() + off_s);
    let mut out = vec![0u32; len];
    let mut borrow: i64 = 0;
    for i in 0..len {
        let vl = if i >= off_l && (i - off_l) < larger.limbs.len() {
            larger.limbs[i - off_l] as i64
        } else {
            0
        };
        let vs = if i >= off_s && (i - off_s) < smaller.limbs.len() {
            smaller.limbs[i - off_s] as i64
        } else {
            0
        };
        let mut d = vl - vs - borrow;
        if d < 0 {
            d += LIMB_BASE as i64;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out[i] = d as u32;
    }
    BigFloat::normalize(sign, out, base_exp, prec)
}

impl Neg for BigFloat {
    type Output = Self;
    fn neg(self) -> Self {
        let mut out = self;
        out.sign = -out.sign;
        out
    }
}

impl Add for BigFloat {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        self.add_ref(&rhs)
    }
}

impl Sub for BigFloat {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self.add_ref(&rhs.neg())
    }
}

impl Mul for BigFloat {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        self.mul_ref(&rhs)
    }
}

impl Div for BigFloat {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        self.div_ref(&rhs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bigfloat_computes_high_precision_pi_sqrt2_and_exp() {
        let pi = BigFloat::pi(180);
        let pi_err = (pi.to_f64() - std::f64::consts::PI).abs();
        assert!(pi_err < 1e-15, "pi f64 err = {}", pi_err);

        // Check Machin sin/cos or sqrt(2)^2 == 2 to < 2^-150
        let two = BigFloat::from_i64(2, 180);
        let s2 = two.sqrt();
        let diff = (s2.mul_ref(&s2)).sub(two);
        assert!(diff.is_zero() || diff.top_bit_exp() < -145, "top exp = {}", diff.top_bit_exp());

        let one = BigFloat::from_i64(1, 180);
        let e1 = one.exp();
        assert!((e1.to_f64() - std::f64::consts::E).abs() < 1e-15);
    }
}
