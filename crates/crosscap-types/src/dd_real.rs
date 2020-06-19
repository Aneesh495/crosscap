//! Native double-double (~106-bit significand, ~31 decimal digits) arithmetic
//! and compensated summation primitives for precision-sensitivity studies.

use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};
use serde::{Deserialize, Serialize};

/// Veltkamp splitting constant 2^27 + 1 for IEEE-754 binary64.
const SPLIT: f64 = 134_217_729.0;

/// Error-free addition: returns (s, e) with s = fl(a + b) and a + b = s + e exactly.
#[inline]
pub fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    let e = (a - (s - v)) + (b - v);
    (s, e)
}

/// Fast error-free addition assuming |a| >= |b|.
#[inline]
pub fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let e = b - (s - a);
    (s, e)
}

/// Veltkamp splitting of an f64 into high and low 26-bit halves.
#[inline]
fn split_f64(a: f64) -> (f64, f64) {
    let c = SPLIT * a;
    let a_big = c - a;
    let hi = c - a_big;
    let lo = a - hi;
    (hi, lo)
}

/// Error-free multiplication without relying on hardware FMA variance.
#[inline]
pub fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (a_hi, a_lo) = split_f64(a);
    let (b_hi, b_lo) = split_f64(b);
    let err = ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo;
    (p, err)
}

/// Neumaier compensated accumulator for binary64 reductions.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct NeumaierSum {
    sum: f64,
    comp: f64,
}

impl NeumaierSum {
    pub fn new() -> Self {
        Self { sum: 0.0, comp: 0.0 }
    }

    #[inline]
    pub fn add(&mut self, x: f64) {
        let t = self.sum + x;
        if self.sum.abs() >= x.abs() {
            self.comp += (self.sum - t) + x;
        } else {
            self.comp += (x - t) + self.sum;
        }
        self.sum = t;
    }

    #[inline]
    pub fn total(self) -> f64 {
        self.sum + self.comp
    }
}

/// Double-double real number representing `hi + lo` with |lo| <= 0.5 ulp(hi).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DdReal {
    pub hi: f64,
    pub lo: f64,
}

impl DdReal {
    pub const ZERO: Self = Self { hi: 0.0, lo: 0.0 };
    pub const ONE: Self = Self { hi: 1.0, lo: 0.0 };
    pub const TWO: Self = Self { hi: 2.0, lo: 0.0 };
    pub const HALF: Self = Self { hi: 0.5, lo: 0.0 };

    /// High-precision pi (~31 digits).
    pub const PI: Self = Self {
        hi: 3.141592653589793,
        lo: 1.2246467991473532e-16,
    };

    /// High-precision 2*pi.
    pub const TAU: Self = Self {
        hi: 6.283185307179586,
        lo: 2.4492935982947064e-16,
    };

    /// High-precision ln(2).
    pub const LN_2: Self = Self {
        hi: 0.6931471805599453,
        lo: 2.3190468138462996e-17,
    };

    /// High-precision Euler-Mascheroni constant gamma.
    pub const EULER_GAMMA: Self = Self {
        hi: 0.5772156649015329,
        lo: -4.942915152430649e-17,
    };

    #[inline]
    pub fn from_f64(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }

    #[inline]
    pub fn from_parts(hi: f64, lo: f64) -> Self {
        let (s, e) = quick_two_sum(hi, lo);
        Self { hi: s, lo: e }
    }

    #[inline]
    pub fn to_f64(self) -> f64 {
        self.hi + self.lo
    }

    #[inline]
    pub fn is_finite(self) -> bool {
        self.hi.is_finite() && self.lo.is_finite()
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.hi == 0.0 && self.lo == 0.0
    }

    #[inline]
    pub fn abs(self) -> Self {
        if self.hi < 0.0 {
            -self
        } else {
            self
        }
    }

    /// Floor operation in double-double precision.
    pub fn floor(self) -> Self {
        let f_hi = self.hi.floor();
        if f_hi == self.hi {
            let f_lo = self.lo.floor();
            Self::from_parts(f_hi, f_lo)
        } else {
            Self::from_f64(f_hi)
        }
    }

    /// Round to nearest integer.
    pub fn round(self) -> Self {
        (self + Self::HALF).floor()
    }

    /// Square root via Newton-Raphson refinement from IEEE-754 estimate.
    pub fn sqrt(self) -> Self {
        if self.hi < 0.0 {
            return Self::from_f64(f64::NAN);
        }
        if self.is_zero() {
            return Self::ZERO;
        }
        let x0 = Self::from_f64(self.hi.sqrt());
        let x1 = Self::HALF * (x0 + self / x0);
        Self::HALF * (x1 + self / x1)
    }

    /// Integer power by binary exponentiation.
    pub fn powi(self, mut n: i32) -> Self {
        if n == 0 {
            return Self::ONE;
        }
        let neg = n < 0;
        let mut exp = n.unsigned_abs();
        let mut base = self;
        let mut acc = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                acc *= base;
            }
            exp >>= 1;
            if exp > 0 {
                base *= base;
            }
        }
        let _ = &mut n;
        if neg {
            Self::ONE / acc
        } else {
            acc
        }
    }

    /// Exponential function via argument reduction x = k * ln(2) + r and Taylor series.
    pub fn exp(self) -> Self {
        if !self.is_finite() {
            return Self::from_f64(self.hi.exp());
        }
        if self.hi > 709.0 {
            return Self::from_f64(f64::INFINITY);
        }
        if self.hi < -745.0 {
            return Self::ZERO;
        }
        if self.is_zero() {
            return Self::ONE;
        }
        let k_real = (self / Self::LN_2).round();
        let k = k_real.to_f64() as i32;
        let r = self - k_real * Self::LN_2;

        // Further halve r four times to shrink |r| <= ln(2)/32 < 0.022
        let scale = 16.0;
        let r_small = r / Self::from_f64(scale);
        let mut sum = Self::ONE;
        let mut term = Self::ONE;
        for i in 1..28 {
            term = term * r_small / Self::from_f64(i as f64);
            sum += term;
            if term.abs().hi < 1e-35 {
                break;
            }
        }
        // Square 4 times to undo division by 16
        for _ in 0..4 {
            sum *= sum;
        }
        // Scale by 2^k cleanly via f64 ldexp factor (exact for powers of 2)
        let pow2 = (2.0_f64).powi(k);
        Self {
            hi: sum.hi * pow2,
            lo: sum.lo * pow2,
        }
    }

    /// Natural logarithm via Halley/Newton iteration on exp(y) = x.
    pub fn ln(self) -> Self {
        if self.hi <= 0.0 || !self.is_finite() {
            return Self::from_f64(self.hi.ln());
        }
        if (self - Self::ONE).is_zero() {
            return Self::ZERO;
        }
        let mut y = Self::from_f64(self.hi.ln());
        for _ in 0..4 {
            let ey = y.exp();
            y += (self - ey) / ey;
        }
        y
    }

    /// Real power self^p = exp(p * ln(self)) for self > 0.
    pub fn powf(self, p: Self) -> Self {
        if self.is_zero() && p.hi > 0.0 {
            return Self::ZERO;
        }
        (p * self.ln()).exp()
    }

    /// Hyperbolic sine and cosine computed simultaneously.
    pub fn sinh_cosh(self) -> (Self, Self) {
        if self.abs().hi < 0.25 {
            // Direct Taylor series avoids catastrophic cancellation near 0.
            let x2 = self * self;
            let mut s_term = self;
            let mut s_sum = self;
            let mut c_term = Self::ONE;
            let mut c_sum = Self::ONE;
            for k in 1..24 {
                let d1 = Self::from_f64((2 * k) as f64);
                let d2 = Self::from_f64((2 * k + 1) as f64);
                c_term = c_term * x2 / (Self::from_f64((2 * k - 1) as f64) * d1);
                c_sum += c_term;
                s_term = s_term * x2 / (d1 * d2);
                s_sum += s_term;
                if s_term.abs().hi < 1e-35 && c_term.abs().hi < 1e-35 {
                    break;
                }
            }
            (s_sum, c_sum)
        } else {
            let ep = self.exp();
            let em = Self::ONE / ep;
            (Self::HALF * (ep - em), Self::HALF * (ep + em))
        }
    }

    pub fn sinh(self) -> Self {
        self.sinh_cosh().0
    }

    pub fn cosh(self) -> Self {
        self.sinh_cosh().1
    }

    /// Sine and cosine via range reduction modulo pi/2 and Taylor series.
    pub fn sin_cos(self) -> (Self, Self) {
        if !self.is_finite() {
            let nan = Self::from_f64(f64::NAN);
            return (nan, nan);
        }
        let half_pi = Self::PI * Self::HALF;
        let q_real = (self / half_pi).round();
        let q = (q_real.to_f64() as i64).rem_euclid(4);
        let r = self - q_real * half_pi;

        let r2 = r * r;
        let mut s_term = r;
        let mut s_sum = r;
        let mut c_term = Self::ONE;
        let mut c_sum = Self::ONE;
        for k in 1..22 {
            let d_even = Self::from_f64((2 * k) as f64);
            let d_odd_prev = Self::from_f64((2 * k - 1) as f64);
            let d_odd = Self::from_f64((2 * k + 1) as f64);
            c_term = -c_term * r2 / (d_odd_prev * d_even);
            c_sum += c_term;
            s_term = -s_term * r2 / (d_even * d_odd);
            s_sum += s_term;
            if s_term.abs().hi < 1e-35 && c_term.abs().hi < 1e-35 {
                break;
            }
        }
        match q {
            0 => (s_sum, c_sum),
            1 => (c_sum, -s_sum),
            2 => (-s_sum, -c_sum),
            _ => (-c_sum, s_sum),
        }
    }

    pub fn sin(self) -> Self {
        self.sin_cos().0
    }

    pub fn cos(self) -> Self {
        self.sin_cos().1
    }

    /// Error function erf(x) in double-double precision via power series (small x)
    /// or continued fraction for erfc(x) (large x).
    pub fn erfc(self) -> Self {
        if self.hi < 0.0 {
            return Self::TWO - (-self).erfc();
        }
        if self.hi == 0.0 {
            return Self::ONE;
        }
        if self.hi < 2.2 {
            // erf(x) = (2/sqrt(pi)) * sum_{n>=0} (-1)^n x^(2n+1) / (n! (2n+1))
            let two_over_sqrt_pi = Self::TWO / Self::PI.sqrt();
            let x2 = self * self;
            let mut term = self;
            let mut sum = self;
            for n in 1..80 {
                term = -term * x2 / Self::from_f64(n as f64);
                let add = term / Self::from_f64((2 * n + 1) as f64);
                sum += add;
                if add.abs().hi < 1e-35 {
                    break;
                }
            }
            Self::ONE - two_over_sqrt_pi * sum
        } else {
            // Asymptotic / Lentz continued fraction for erfc(x):
            // erfc(x) = (e^(-x^2)/(x*sqrt(pi))) * 1/(1 + a1/(1 + a2/...)) with a_m = m/(2x^2)
            let inv_2x2 = Self::HALF / (self * self);
            let mut b = Self::ONE;
            let mut c = Self::from_f64(1e30);
            let mut d = Self::ONE;
            let mut h = Self::ONE;
            for m in 1..120 {
                let a = Self::from_f64(m as f64) * inv_2x2;
                d = b + a * d;
                if d.abs().hi < 1e-30 {
                    d = Self::from_f64(1e-30);
                }
                c = b + a / c;
                if c.abs().hi < 1e-30 {
                    c = Self::from_f64(1e-30);
                }
                d = Self::ONE / d;
                let delta = c * d;
                h *= delta;
                if (delta - Self::ONE).abs().hi < 1e-34 {
                    break;
                }
                b = Self::ONE;
            }
            let pref = (-(self * self)).exp() / (self * Self::PI.sqrt());
            pref / h
        }
    }
}

impl Default for DdReal {
    fn default() -> Self {
        Self::ZERO
    }
}

impl PartialOrd for DdReal {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        match self.hi.partial_cmp(&other.hi) {
            Some(Ordering::Equal) => self.lo.partial_cmp(&other.lo),
            ord => ord,
        }
    }
}

impl Neg for DdReal {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self { hi: -self.hi, lo: -self.lo }
    }
}

impl Add for DdReal {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        let (s1, s2) = two_sum(self.hi, rhs.hi);
        let (t1, t2) = two_sum(self.lo, rhs.lo);
        let (c, e) = quick_two_sum(s1, s2 + t1);
        let (z_hi, z_lo) = quick_two_sum(c, e + t2);
        Self { hi: z_hi, lo: z_lo }
    }
}

impl AddAssign for DdReal {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl Sub for DdReal {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl SubAssign for DdReal {
    #[inline]
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl Mul for DdReal {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: Self) -> Self {
        let (p1, p2) = two_prod(self.hi, rhs.hi);
        let p2 = p2 + self.hi * rhs.lo + self.lo * rhs.hi;
        let (hi, lo) = quick_two_sum(p1, p2);
        Self { hi, lo }
    }
}

impl MulAssign for DdReal {
    #[inline]
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl Div for DdReal {
    type Output = Self;
    #[inline]
    fn div(self, rhs: Self) -> Self {
        let q1 = self.hi / rhs.hi;
        let r = self - Self::from_f64(q1) * rhs;
        let q2 = r.hi / rhs.hi;
        let r2 = r - Self::from_f64(q2) * rhs;
        let q3 = r2.hi / rhs.hi;
        let (s, e) = quick_two_sum(q1, q2);
        Self::from_parts(s, e) + Self::from_f64(q3)
    }
}

impl DivAssign for DdReal {
    #[inline]
    fn div_assign(&mut self, rhs: Self) {
        *self = *self / rhs;
    }
}

impl fmt::Display for DdReal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:.17e} + ({:.6e})", self.hi, self.lo)
    }
}

/// Complex number in double-double precision.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DdComplex {
    pub re: DdReal,
    pub im: DdReal,
}

impl DdComplex {
    pub const ZERO: Self = Self {
        re: DdReal::ZERO,
        im: DdReal::ZERO,
    };
    pub const ONE: Self = Self {
        re: DdReal::ONE,
        im: DdReal::ZERO,
    };

    pub fn new(re: DdReal, im: DdReal) -> Self {
        Self { re, im }
    }

    pub fn norm_sq(self) -> DdReal {
        self.re * self.re + self.im * self.im
    }

    pub fn abs(self) -> DdReal {
        self.norm_sq().sqrt()
    }

    pub fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    pub fn exp(self) -> Self {
        let r = self.re.exp();
        let (s, c) = self.im.sin_cos();
        Self {
            re: r * c,
            im: r * s,
        }
    }
}

impl Add for DdComplex {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self {
            re: self.re + rhs.re,
            im: self.im + rhs.im,
        }
    }
}

impl Sub for DdComplex {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self {
            re: self.re - rhs.re,
            im: self.im - rhs.im,
        }
    }
}

impl Mul for DdComplex {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self {
            re: self.re * rhs.re - self.im * rhs.im,
            im: self.re * rhs.im + self.im * rhs.re,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn double_double_recovers_30_digit_identities() {
        let two = DdReal::TWO;
        let s = two.sqrt();
        let err = (s * s - two).abs();
        assert!(err.hi < 1e-31, "sqrt(2)^2 error too large: {err}");

        let (sin_pi, cos_pi) = DdReal::PI.sin_cos();
        assert!(sin_pi.abs().hi < 1e-30, "sin(pi) error: {sin_pi}");
        assert!((cos_pi + DdReal::ONE).abs().hi < 1e-30, "cos(pi)+1 error: {cos_pi}");

        let e1 = DdReal::ONE.exp();
        let ln_e = e1.ln();
        assert!((ln_e - DdReal::ONE).abs().hi < 1e-30, "ln(exp(1))-1 error: {ln_e}");
    }

    #[test]
    fn neumaier_sum_handles_catastrophic_cancellation() {
        let mut acc = NeumaierSum::new();
        acc.add(1.0);
        for _ in 0..10000 {
            acc.add(1e-16);
        }
        acc.add(-1.0);
        let got = acc.total();
        assert!((got - 1e-12).abs() < 1e-15, "got {got}");
    }

    #[test]
    fn erfc_at_zero_and_two_matches_reference() {
        assert!((DdReal::ZERO.erfc() - DdReal::ONE).abs().hi < 1e-31);
        // erfc(2) ~ 0.004677734981047265837930743632747
        let got = DdReal::TWO.erfc().to_f64();
        assert!((got - 0.004677734981047266).abs() < 1e-15, "got {got}");
    }
}
