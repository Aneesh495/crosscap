//! Native 4-limb quad-double (~212-bit significand, ~63 decimal digits) arithmetic
//! using Dekker-Knuth error-free transformations for extreme-aspect modular verification.

use std::fmt;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub};
use serde::{Deserialize, Serialize};
use crate::dd_real::{quick_two_sum, two_prod, two_sum, DdReal};

/// 4-limb non-overlapping IEEE-754 binary64 expansion x = x[0] + x[1] + x[2] + x[3].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct QdReal {
    pub limbs: [f64; 4],
}

impl QdReal {
    pub const ZERO: Self = Self { limbs: [0.0; 4] };
    pub const ONE: Self = Self { limbs: [1.0, 0.0, 0.0, 0.0] };
    pub const TWO: Self = Self { limbs: [2.0, 0.0, 0.0, 0.0] };
    pub const HALF: Self = Self { limbs: [0.5, 0.0, 0.0, 0.0] };

    /// 63-digit pi represented as 4 non-overlapping binary64 limbs.
    pub const PI: Self = Self {
        limbs: [
            3.141592653589793,
            1.2246467991473532e-16,
            -2.9947698097183397e-33,
            1.1124542208633655e-49,
        ],
    };

    /// 63-digit ln(2).
    pub const LN_2: Self = Self {
        limbs: [
            0.6931471805599453,
            2.3190468138462996e-17,
            5.707708438416212e-34,
            -3.5824322106018114e-50,
        ],
    };

    #[inline]
    pub fn from_f64(x: f64) -> Self {
        Self { limbs: [x, 0.0, 0.0, 0.0] }
    }

    #[inline]
    pub fn from_dd(d: DdReal) -> Self {
        Self { limbs: [d.hi, d.lo, 0.0, 0.0] }
    }

    #[inline]
    pub fn to_f64(self) -> f64 {
        self.limbs[0] + self.limbs[1]
    }

    #[inline]
    pub fn to_dd(self) -> DdReal {
        DdReal::from_parts(self.limbs[0], self.limbs[1])
    }

    #[inline]
    pub fn abs(self) -> Self {
        if self.limbs[0] < 0.0 {
            -self
        } else {
            self
        }
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.limbs[0] == 0.0 && self.limbs[1] == 0.0 && self.limbs[2] == 0.0 && self.limbs[3] == 0.0
    }

    #[inline]
    pub fn is_finite(self) -> bool {
        self.limbs.iter().all(|x| x.is_finite())
    }

    /// Priest / Hida-Li-Bailey fast 4-limb renormalization.
    pub fn renorm(mut c0: f64, mut c1: f64, mut c2: f64, mut c3: f64, mut c4: f64) -> Self {
        let (s0, t4) = quick_two_sum(c3, c4);
        c3 = s0;
        let (s1, t3) = quick_two_sum(c2, c3);
        c2 = s1;
        let (s2, t2) = quick_two_sum(c1, c2);
        c1 = s2;
        let (s3, t1) = quick_two_sum(c0, c1);
        c0 = s3;

        let mut b = [0.0_f64; 4];
        let mut s = c0;
        let mut k = 0usize;
        for &val in &[t1, t2, t3, t4] {
            let (ns, e) = quick_two_sum(s, val);
            if e != 0.0 {
                if k < 4 {
                    b[k] = ns;
                    k += 1;
                }
                s = e;
            } else {
                s = ns;
            }
        }
        if k < 4 {
            b[k] = s;
        }
        Self { limbs: b }
    }

    /// 3-pass Newton square root to ~212-bit precision.
    pub fn sqrt(self) -> Self {
        if self.limbs[0] <= 0.0 {
            return if self.is_zero() { Self::ZERO } else { Self::from_f64(f64::NAN) };
        }
        let mut x = Self::from_f64(self.limbs[0].sqrt());
        for _ in 0..4 {
            x = Self::HALF * (x + self / x);
        }
        x
    }

    /// Floor in quad-double precision.
    pub fn floor(self) -> Self {
        let f0 = self.limbs[0].floor();
        if f0 == self.limbs[0] {
            let f1 = self.limbs[1].floor();
            Self::renorm(f0, f1, 0.0, 0.0, 0.0)
        } else {
            Self::from_f64(f0)
        }
    }

    pub fn round(self) -> Self {
        (self + Self::HALF).floor()
    }

    /// Exponential function in quad-double precision via argument reduction mod ln(2)/16.
    pub fn exp(self) -> Self {
        if self.limbs[0] > 709.0 {
            return Self::from_f64(f64::INFINITY);
        }
        if self.limbs[0] < -745.0 {
            return Self::ZERO;
        }
        if self.is_zero() {
            return Self::ONE;
        }
        let k_real = (self / Self::LN_2).round();
        let k = k_real.to_f64() as i32;
        let r = self - k_real * Self::LN_2;
        let r_small = r / Self::from_f64(32.0);

        let mut sum = Self::ONE;
        let mut term = Self::ONE;
        for i in 1..48 {
            term = term * r_small / Self::from_f64(i as f64);
            sum += term;
            if term.abs().limbs[0] < 1e-66 {
                break;
            }
        }
        for _ in 0..5 {
            sum *= sum;
        }
        let scale = (2.0_f64).powi(k);
        Self {
            limbs: [
                sum.limbs[0] * scale,
                sum.limbs[1] * scale,
                sum.limbs[2] * scale,
                sum.limbs[3] * scale,
            ],
        }
    }

    /// Natural logarithm via 4 Newton refinements on exp(y) = self.
    pub fn ln(self) -> Self {
        if self.limbs[0] <= 0.0 {
            return Self::from_f64(f64::NAN);
        }
        let mut y = Self::from_f64(self.limbs[0].ln());
        for _ in 0..5 {
            let ey = y.exp();
            y += (self - ey) / ey;
        }
        y
    }
}

#[inline]
fn three_sum(a: f64, b: f64, c: f64) -> (f64, f64, f64) {
    let (t1, t2) = two_sum(a, b);
    let (r0, t3) = two_sum(t1, c);
    let (r1, r2) = two_sum(t2, t3);
    (r0, r1, r2)
}

#[inline]
fn three_sum2(a: f64, b: f64, c: f64) -> (f64, f64) {
    let (t1, t2) = two_sum(a, b);
    let (r0, t3) = two_sum(t1, c);
    (r0, t2 + t3)
}

impl Neg for QdReal {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            limbs: [
                -self.limbs[0],
                -self.limbs[1],
                -self.limbs[2],
                -self.limbs[3],
            ],
        }
    }
}

impl Add for QdReal {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        let a = self.limbs;
        let b = rhs.limbs;
        let (s0, t0) = two_sum(a[0], b[0]);
        let (s1, t1) = two_sum(a[1], b[1]);
        let (s2, t2) = two_sum(a[2], b[2]);
        let (s3, t3) = two_sum(a[3], b[3]);

        let (s1, t0) = two_sum(s1, t0);
        let (s2, t0, t1) = three_sum(s2, t0, t1);
        let (s3, t0, _) = three_sum(s3, t0, t2);
        let t0 = t0 + t1 + t3;
        Self::renorm(s0, s1, s2, s3, t0)
    }
}

impl AddAssign for QdReal {
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl Sub for QdReal {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl Mul for QdReal {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        let a = self.limbs;
        let b = rhs.limbs;
        let (p0, q0) = two_prod(a[0], b[0]);
        let (p1, q1) = two_prod(a[0], b[1]);
        let (p2, q2) = two_prod(a[1], b[0]);
        let (p3, q3) = two_prod(a[0], b[2]);
        let (p4, q4) = two_prod(a[1], b[1]);
        let (p5, q5) = two_prod(a[2], b[0]);

        let (s1, t1, t2) = three_sum(q0, p1, p2);
        let (p3, p4, p5) = three_sum(p3, p4, p5);
        let (s2, u1, u2) = three_sum(t1, q1, q2);
        let (s2, u3) = two_sum(s2, p3);
        let s3 = u1 + u2 + u3 + t2 + p4 + p5 + q3 + q4 + q5 + a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0];
        let (s2, w2) = two_sum(s2, s3);
        let (s3, _) = two_sum(w2, 0.0);
        let _ = three_sum2;
        Self::renorm(p0, s1, s2, s3, 0.0)
    }
}

impl MulAssign for QdReal {
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl Div for QdReal {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        let q0 = self.limbs[0] / rhs.limbs[0];
        let mut r = self - Self::from_f64(q0) * rhs;
        let q1 = r.limbs[0] / rhs.limbs[0];
        r = r - Self::from_f64(q1) * rhs;
        let q2 = r.limbs[0] / rhs.limbs[0];
        r = r - Self::from_f64(q2) * rhs;
        let q3 = r.limbs[0] / rhs.limbs[0];
        r = r - Self::from_f64(q3) * rhs;
        let q4 = r.limbs[0] / rhs.limbs[0];
        Self::renorm(q0, q1, q2, q3, q4)
    }
}

impl fmt::Display for QdReal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Qd({:.16e}, {:.3e})", self.limbs[0], self.limbs[1])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quad_double_recovers_50_digit_sqrt_and_exp_ln_identities() {
        let s2 = QdReal::TWO.sqrt();
        let err = (s2 * s2 - QdReal::TWO).abs();
        assert!(err.limbs[0] < 1e-60, "sqrt(2)^2 err={}", err);

        let e1 = QdReal::ONE.exp();
        let back = e1.ln();
        let ln_err = (back - QdReal::ONE).abs();
        assert!(ln_err.limbs[0] < 1e-55, "ln(exp(1))-1 err={}", ln_err);
    }
}
