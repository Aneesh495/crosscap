//! Extended double-double complex arithmetic and Jacobi theta_1..theta_4
//! evaluators in 106-bit precision for orbifold and modular checks.

use serde::{Deserialize, Serialize};
use crate::dd_real::{DdComplex, DdReal};
use crate::error::{CrosscapError, Result};

/// Complex arithmetic extensions on `DdComplex`.
impl DdComplex {
    pub const I: Self = Self {
        re: DdReal::ZERO,
        im: DdReal::ONE,
    };

    pub fn from_f64(re: f64, im: f64) -> Self {
        Self {
            re: DdReal::from_f64(re),
            im: DdReal::from_f64(im),
        }
    }

    pub fn scale(self, s: DdReal) -> Self {
        Self {
            re: self.re * s,
            im: self.im * s,
        }
    }

    pub fn div(self, rhs: Self) -> Result<Self> {
        let denom = rhs.norm_sq();
        if denom.hi <= 1e-60 {
            return Err(CrosscapError::NumericalFailure {
                stage: "dd_complex_div".into(),
                reason: "division by near-zero DdComplex".into(),
            });
        }
        let num = self * rhs.conj();
        Ok(Self {
            re: num.re / denom,
            im: num.im / denom,
        })
    }

    /// Principal complex square root in 106-bit precision.
    pub fn sqrt(self) -> Self {
        let r = self.abs();
        if r.is_zero() {
            return Self::ZERO;
        }
        if self.re.hi >= 0.0 {
            let u = (DdReal::HALF * (r + self.re)).sqrt();
            let v = self.im / (DdReal::TWO * u);
            Self { re: u, im: v }
        } else {
            let v_abs = (DdReal::HALF * (r - self.re)).sqrt();
            let v = if self.im.hi < 0.0 { -v_abs } else { v_abs };
            let u = self.im / (DdReal::TWO * v);
            Self { re: u, im: v }
        }
    }

    /// Complex cosine cos(z) = (e^{iz} + e^{-iz}) / 2.
    pub fn cos(self) -> Self {
        let iz = Self {
            re: -self.im,
            im: self.re,
        };
        let e1 = iz.exp();
        let e2 = (-iz).exp();
        (e1 + e2).scale(DdReal::HALF)
    }

    /// Complex sine sin(z) = (e^{iz} - e^{-iz}) / (2i).
    pub fn sin(self) -> Self {
        let iz = Self {
            re: -self.im,
            im: self.re,
        };
        let diff = iz.exp() - (-iz).exp();
        Self {
            re: diff.im * DdReal::HALF,
            im: -diff.re * DdReal::HALF,
        }
    }
}

impl std::ops::Neg for DdComplex {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            re: -self.re,
            im: -self.im,
        }
    }
}

/// Complete set of real Jacobi theta constants theta_2, theta_3, theta_4(0 | i * t)
/// in 106-bit DdReal precision, satisfying the Jacobi abstruse identity:
/// theta_3^4 = theta_2^4 + theta_4^4!
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct JacobiThetaTriple {
    pub theta2_hi: f64,
    pub theta3_hi: f64,
    pub theta4_hi: f64,
    pub jacobi_abstruse_residual: f64,
}

/// Evaluate theta_2, theta_3, theta_4 at nome q = exp(-pi * t) (tau = i * t) in DdReal.
pub fn evaluate_jacobi_thetas_dd(t: DdReal) -> Result<(DdReal, DdReal, DdReal, JacobiThetaTriple)> {
    if !t.is_finite() || t.hi <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t".into(),
            reason: "modular parameter t must be positive".into(),
        });
    }
    // Use S-duality when t < 0.75:
    // theta_3(i*t) = t^{-1/2} theta_3(i/t), theta_2(i*t) = t^{-1/2} theta_4(i/t), theta_4(i*t) = t^{-1/2} theta_2(i/t)
    if t.hi < 0.75 {
        let inv_t = DdReal::ONE / t;
        let (t2d, t3d, t4d, _) = evaluate_jacobi_thetas_dd(inv_t)?;
        let scale = inv_t.sqrt();
        let t2 = scale * t4d;
        let t3 = scale * t3d;
        let t4 = scale * t2d;
        let res = (t3.powi(4) - t2.powi(4) - t4.powi(4)).abs().to_f64();
        return Ok((
            t2,
            t3,
            t4,
            JacobiThetaTriple {
                theta2_hi: t2.hi,
                theta3_hi: t3.hi,
                theta4_hi: t4.hi,
                jacobi_abstruse_residual: res,
            },
        ));
    }

    let pi_t = DdReal::PI * t;
    let mut t2 = DdReal::ZERO;
    let mut t3 = DdReal::ONE;
    let mut t4 = DdReal::ONE;

    for n in 0..128 {
        let half_n = DdReal::from_f64(n as f64) + DdReal::HALF;
        let term2 = (-pi_t * half_n * half_n).exp();
        if term2.hi < 1e-34 {
            break;
        }
        t2 += DdReal::TWO * term2;
    }

    for n in 1..128 {
        let nf = DdReal::from_f64(n as f64);
        let term = (-pi_t * nf * nf).exp();
        if term.hi < 1e-34 {
            break;
        }
        t3 += DdReal::TWO * term;
        if n % 2 == 1 {
            t4 -= DdReal::TWO * term;
        } else {
            t4 += DdReal::TWO * term;
        }
    }

    let res = (t3.powi(4) - t2.powi(4) - t4.powi(4)).abs().to_f64();
    Ok((
        t2,
        t3,
        t4,
        JacobiThetaTriple {
            theta2_hi: t2.hi,
            theta3_hi: t3.hi,
            theta4_hi: t4.hi,
            jacobi_abstruse_residual: res,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jacobi_abstruse_identity_holds_to_30_digits_in_dd106() {
        for t in [0.15, 0.7, 1.0, 2.3] {
            let (_, _, _, triple) = evaluate_jacobi_thetas_dd(DdReal::from_f64(t)).unwrap();
            assert!(
                triple.jacobi_abstruse_residual < 1e-29,
                "t={t} residual={}",
                triple.jacobi_abstruse_residual
            );
        }
    }

    #[test]
    fn dd_complex_sqrt_and_trig_satisfy_identities() {
        let z = DdComplex::from_f64(1.3, -0.7);
        let sq = z.sqrt();
        assert!((sq * sq - z).abs().hi < 1e-30);
        let pyth = z.sin() * z.sin() + z.cos() * z.cos();
        assert!((pyth - DdComplex::ONE).abs().hi < 1e-29);
    }
}
