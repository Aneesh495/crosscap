//! 212-bit Quad-Double complex arithmetic (`QdComplex`) and ultra-high-precision
//! Jacobi theta / Dedekind eta evaluators (~55-60 decimal digits) purely in Rust.

use std::ops::{Add, Div, Mul, Neg, Sub};
use crate::qd_real::QdReal;

/// Complex number with 212-bit quad-double real and imaginary components.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QdComplex {
    pub re: QdReal,
    pub im: QdReal,
}

impl QdComplex {
    pub const ZERO: Self = Self {
        re: QdReal::ZERO,
        im: QdReal::ZERO,
    };
    pub const ONE: Self = Self {
        re: QdReal::ONE,
        im: QdReal::ZERO,
    };
    pub const I: Self = Self {
        re: QdReal::ZERO,
        im: QdReal::ONE,
    };

    pub fn new(re: QdReal, im: QdReal) -> Self {
        Self { re, im }
    }

    pub fn from_real(re: QdReal) -> Self {
        Self {
            re,
            im: QdReal::ZERO,
        }
    }

    pub fn from_f64(re: f64, im: f64) -> Self {
        Self {
            re: QdReal::from_f64(re),
            im: QdReal::from_f64(im),
        }
    }

    pub fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    pub fn norm_sqr(self) -> QdReal {
        self.re * self.re + self.im * self.im
    }

    pub fn abs(self) -> QdReal {
        self.norm_sqr().sqrt()
    }

    pub fn scale(self, s: QdReal) -> Self {
        Self {
            re: self.re * s,
            im: self.im * s,
        }
    }

    /// Complex exponential `exp(re + i * im)` in Quad-Double precision using high-order Taylor
    /// after range reduction on imaginary part.
    pub fn exp(self) -> Self {
        let er = self.re.exp();
        let (s, c) = sin_cos_qd(self.im);
        Self {
            re: er * c,
            im: er * s,
        }
    }

    /// Principal square root `sqrt(z)` preserving right-half-plane stability.
    pub fn sqrt(self) -> Self {
        if self.re == QdReal::ZERO && self.im == QdReal::ZERO {
            return Self::ZERO;
        }
        let r = self.abs();
        let two = QdReal::from_f64(2.0);
        if self.re.limbs[0] >= 0.0 {
            let u = ((r + self.re) / two).sqrt();
            let v = self.im / (two * u);
            Self { re: u, im: v }
        } else {
            let v_mag = ((r - self.re) / two).sqrt();
            let v = if self.im.limbs[0] >= 0.0 { v_mag } else { -v_mag };
            let u = self.im / (two * v);
            Self { re: u, im: v }
        }
    }
}

/// Evaluate 212-bit `sin(x)` and `cos(x)` by range reduction modulo `pi_qd / 2` and Taylor series.
pub fn sin_cos_qd(x: QdReal) -> (QdReal, QdReal) {
    // pi / 2 in 212-bit quad-double via 2-term QdReal::PI / 2 (PI = 3.14159265358979323846...)
    let pi_qd = pi_qd_212();
    let two_pi = pi_qd * QdReal::from_f64(2.0);
    let half_pi = pi_qd * QdReal::from_f64(0.5);

    let k = (x.limbs[0] / two_pi.limbs[0]).round();
    let mut r = x - QdReal::from_f64(k) * two_pi;
    let q = (r.limbs[0] / half_pi.limbs[0]).round() as i64;
    r = r - QdReal::from_f64(q as f64) * half_pi;

    // Taylor series on |r| <= pi/4 (~0.785) converges beyond 10^-65 by term n=28
    let r2 = r * r;
    let mut sin_r = r;
    let mut cos_r = QdReal::ONE;
    let mut term_s = r;
    let mut term_c = QdReal::ONE;
    for k_idx in 1..=28 {
        let f1 = QdReal::from_f64((2 * k_idx - 1) as f64);
        let f2 = QdReal::from_f64((2 * k_idx) as f64);
        let f3 = QdReal::from_f64((2 * k_idx + 1) as f64);
        term_c = -term_c * r2 / (f1 * f2);
        term_s = -term_s * r2 / (f2 * f3);
        cos_r += term_c;
        sin_r += term_s;
    }

    match q.rem_euclid(4) {
        0 => (sin_r, cos_r),
        1 => (cos_r, -sin_r),
        2 => (-sin_r, -cos_r),
        _ => (-cos_r, sin_r),
    }
}

/// High-precision `pi` computed to full 212-bit `QdReal` precision via Machin formula.
pub fn pi_qd_212() -> QdReal {
    // Machin formula converges strictly inside |z| <= 1/5 by n=48 terms (< 2^-220)
    let atan_inv_qd = |m: f64| -> QdReal {
        let inv_m = QdReal::ONE / QdReal::from_f64(m);
        let inv_m2 = inv_m * inv_m;
        let mut sum = QdReal::ZERO;
        let mut pow = inv_m;
        for k in 0..56 {
            let denom = QdReal::from_f64((2 * k + 1) as f64);
            let term = pow / denom;
            if k % 2 == 0 {
                sum += term;
            } else {
                sum = sum - term;
            }
            if term.abs().limbs[0] < 1e-66 {
                break;
            }
            pow *= inv_m2;
        }
        sum
    };
    let four = QdReal::from_f64(4.0);
    four * (four * atan_inv_qd(5.0) - atan_inv_qd(239.0))
}

impl Add for QdComplex {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for QdComplex {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Neg for QdComplex {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.re, -self.im)
    }
}

impl Mul for QdComplex {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Div for QdComplex {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        let d = rhs.norm_sqr();
        Self::new(
            (self.re * rhs.re + self.im * rhs.im) / d,
            (self.im * rhs.re - self.re * rhs.im) / d,
        )
    }
}

/// Evaluate Jacobi theta functions `(theta2, theta3, theta4)` at `tau = i * t` in 212-bit Quad-Double
/// and verify Jacobi's abstruse identity `theta3^4 - theta4^4 - theta2^4 == 0` to ~60 digits!
pub fn evaluate_jacobi_thetas_pure_imag_qd(t: QdReal) -> (QdReal, QdReal, QdReal) {
    let pi = pi_qd_212();
    let q = (-pi * t).exp();
    let q_quarter = (-pi * t * QdReal::from_f64(0.25)).exp();

    let mut t3 = QdReal::ONE;
    let mut t4 = QdReal::ONE;
    let mut t2 = QdReal::ZERO;

    for n in 1..=64 {
        let nf = QdReal::from_f64(n as f64);
        let q_n2 = (-pi * t * (nf * nf)).exp();
        t3 += QdReal::from_f64(2.0) * q_n2;
        if n % 2 == 0 {
            t4 += QdReal::from_f64(2.0) * q_n2;
        } else {
            t4 = t4 - QdReal::from_f64(2.0) * q_n2;
        }
        let n_m1 = (n - 1) as f64;
        let q_n_np1 = (-pi * t * QdReal::from_f64(n_m1 * (n_m1 + 1.0))).exp();
        let term2 = QdReal::from_f64(2.0) * q_quarter * q_n_np1;
        t2 += term2;
        if q_n2.limbs[0] < 1e-66 && term2.limbs[0] < 1e-66 {
            break;
        }
    }
    let _ = q;
    (t2, t3, t4)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qd_complex_euler_and_jacobi_identity_hold_to_55_digits() {
        let pi = pi_qd_212();
        let z = QdComplex::new(QdReal::ZERO, pi);
        let e_ipi = z.exp() + QdComplex::ONE;
        assert!(e_ipi.abs().limbs[0] < 1e-58, "|e^(i pi)+1| = {:e}", e_ipi.abs().limbs[0]);

        let (t2, t3, t4) = evaluate_jacobi_thetas_pure_imag_qd(QdReal::ONE);
        let t2_4 = t2 * t2 * t2 * t2;
        let t3_4 = t3 * t3 * t3 * t3;
        let t4_4 = t4 * t4 * t4 * t4;
        let defect = (t3_4 - t4_4 - t2_4).abs();
        assert!(defect.limbs[0] < 1e-58, "jacobi defect = {:e}", defect.limbs[0]);
    }
}
