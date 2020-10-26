//! 2D Riemannian metric, Christoffel connection, Jacobian, and symmetric tensor algebra
//! used uniformly across pullback FEM assembly, geodesic integration, and conformal distortion.

use serde::{Deserialize, Serialize};
use crate::error::{CrosscapError, Result};

/// 2x2 Jacobian matrix `[dx^i / du^j]` for chart maps and pullbacks.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Jacobian2 {
    pub m00: f64,
    pub m01: f64,
    pub m10: f64,
    pub m11: f64,
}

impl Jacobian2 {
    pub fn identity() -> Self {
        Self {
            m00: 1.0,
            m01: 0.0,
            m10: 0.0,
            m11: 1.0,
        }
    }

    pub fn det(&self) -> f64 {
        self.m00 * self.m11 - self.m01 * self.m10
    }

    pub fn transpose(&self) -> Self {
        Self {
            m00: self.m00,
            m01: self.m10,
            m10: self.m01,
            m11: self.m11,
        }
    }

    pub fn inverse(&self) -> Result<Self> {
        let d = self.det();
        if d.abs() < 1e-14 {
            return Err(CrosscapError::DegenerateEmbedding {
                profile: "Jacobian2::inverse".into(),
                reason: format!("determinant {d} near zero"),
            });
        }
        Ok(Self {
            m00: self.m11 / d,
            m01: -self.m01 / d,
            m10: -self.m10 / d,
            m11: self.m00 / d,
        })
    }

    pub fn apply(&self, v: [f64; 2]) -> [f64; 2] {
        [
            self.m00 * v[0] + self.m01 * v[1],
            self.m10 * v[0] + self.m11 * v[1],
        ]
    }
}

/// Symmetric 2x2 positive-definite covariant metric tensor `ds^2 = g00 du^2 + 2 g01 du dv + g11 dv^2`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RiemannianMetric2 {
    pub g00: f64,
    pub g01: f64,
    pub g11: f64,
}

impl RiemannianMetric2 {
    pub fn euclidean() -> Self {
        Self {
            g00: 1.0,
            g01: 0.0,
            g11: 1.0,
        }
    }

    pub fn from_3d_tangents(du: [f64; 3], dv: [f64; 3]) -> Self {
        Self {
            g00: du[0] * du[0] + du[1] * du[1] + du[2] * du[2],
            g01: du[0] * dv[0] + du[1] * dv[1] + du[2] * dv[2],
            g11: dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2],
        }
    }

    pub fn det(&self) -> f64 {
        self.g00 * self.g11 - self.g01 * self.g01
    }

    pub fn sqrt_det(&self) -> f64 {
        self.det().max(0.0).sqrt()
    }

    pub fn trace(&self) -> f64 {
        self.g00 + self.g11
    }

    pub fn is_positive_definite(&self) -> bool {
        self.g00 > 0.0 && self.det() > 0.0
    }

    /// Contravariant inverse metric `g^{ij}`.
    pub fn inverse(&self) -> Result<Self> {
        let d = self.det();
        if !d.is_finite() || d <= 1e-15 {
            return Err(CrosscapError::DegenerateEmbedding {
                profile: "RiemannianMetric2".into(),
                reason: format!("singular metric det={d}"),
            });
        }
        Ok(Self {
            g00: self.g11 / d,
            g01: -self.g01 / d,
            g11: self.g00 / d,
        })
    }

    /// Principal eigenvalues `(lambda_max, lambda_min)` and spectral condition number.
    pub fn eigenvalues(&self) -> (f64, f64) {
        let half_tr = 0.5 * self.trace();
        let disc = (0.25 * (self.g00 - self.g11).powi(2) + self.g01 * self.g01).sqrt();
        (half_tr + disc, half_tr - disc)
    }

    pub fn condition_number(&self) -> f64 {
        let (lmax, lmin) = self.eigenvalues();
        if lmin <= 1e-15 {
            f64::INFINITY
        } else {
            lmax / lmin
        }
    }

    /// Beltrami conformal distortion modulus `|mu| = |g00 - g11 + 2i g01| / (g00 + g11 + 2 sqrt(det g))`.
    pub fn beltrami_modulus(&self) -> f64 {
        let num = ((self.g00 - self.g11).powi(2) + 4.0 * self.g01 * self.g01).sqrt();
        let den = (self.g00 + self.g11 + 2.0 * self.sqrt_det()).max(1e-15);
        num / den
    }

    /// Pull back covariant metric by Jacobian `J`: `(J^T g J)`.
    pub fn pullback(&self, j: Jacobian2) -> Self {
        let c0 = [self.g00 * j.m00 + self.g01 * j.m10, self.g01 * j.m00 + self.g11 * j.m10];
        let c1 = [self.g00 * j.m01 + self.g01 * j.m11, self.g01 * j.m01 + self.g11 * j.m11];
        Self {
            g00: j.m00 * c0[0] + j.m10 * c0[1],
            g01: j.m00 * c1[0] + j.m10 * c1[1],
            g11: j.m01 * c1[0] + j.m11 * c1[1],
        }
    }

    pub fn inner_product(&self, u: [f64; 2], v: [f64; 2]) -> f64 {
        self.g00 * u[0] * v[0] + self.g01 * (u[0] * v[1] + u[1] * v[0]) + self.g11 * u[1] * v[1]
    }
}

/// Christoffel symbols of the second kind `Gamma^k_{ij}` (symmetric in bottom indices `i, j`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Christoffel2 {
    /// Gamma^0_{00}, Gamma^0_{01}, Gamma^0_{11}
    pub g0: [f64; 3],
    /// Gamma^1_{00}, Gamma^1_{01}, Gamma^1_{11}
    pub g1: [f64; 3],
}

impl Christoffel2 {
    /// Compute Levi-Civita connection symbols from metric `g` and partial derivatives `dg_du`, `dg_dv`.
    pub fn from_metric_derivs(
        g: RiemannianMetric2,
        dg_du: RiemannianMetric2,
        dg_dv: RiemannianMetric2,
    ) -> Result<Self> {
        let inv = g.inverse()?;
        // First index k in {0, 1}: Gamma^k_{ij} = 1/2 g^{km} (d_i g_{jm} + d_j g_{im} - d_m g_{ij})
        let dg = [dg_du, dg_dv];
        let get_dg = |deriv: usize, row: usize, col: usize| -> f64 {
            match (row, col) {
                (0, 0) => dg[deriv].g00,
                (1, 1) => dg[deriv].g11,
                _ => dg[deriv].g01,
            }
        };
        let get_inv = |r: usize, c: usize| -> f64 {
            match (r, c) {
                (0, 0) => inv.g00,
                (1, 1) => inv.g11,
                _ => inv.g01,
            }
        };
        let eval_gamma = |k: usize, i: usize, j: usize| -> f64 {
            let mut sum = 0.0_f64;
            for m in 0..2 {
                let bracket = get_dg(i, j, m) + get_dg(j, i, m) - get_dg(m, i, j);
                sum += get_inv(k, m) * bracket;
            }
            0.5 * sum
        };
        Ok(Self {
            g0: [eval_gamma(0, 0, 0), eval_gamma(0, 0, 1), eval_gamma(0, 1, 1)],
            g1: [eval_gamma(1, 0, 0), eval_gamma(1, 0, 1), eval_gamma(1, 1, 1)],
        })
    }

    /// Evaluate geodesic acceleration `-Gamma^k_{ij} v^i v^j`.
    pub fn geodesic_accel(&self, v: [f64; 2]) -> [f64; 2] {
        let a0 = -(self.g0[0] * v[0] * v[0] + 2.0 * self.g0[1] * v[0] * v[1] + self.g0[2] * v[1] * v[1]);
        let a1 = -(self.g1[0] * v[0] * v[0] + 2.0 * self.g1[1] * v[0] * v[1] + self.g1[2] * v[1] * v[1]);
        [a0, a1]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pullback_by_reflection_preserves_determinant_and_beltrami_modulus() {
        let g = RiemannianMetric2 {
            g00: 1.4,
            g01: 0.2,
            g11: 0.9,
        };
        // Mobius seam twist reflection: (d_sigma' = -1, d_tau' = 1)
        let j = Jacobian2 {
            m00: -1.0,
            m01: 0.0,
            m10: 0.0,
            m11: 1.0,
        };
        let gp = g.pullback(j);
        assert!((gp.det() - g.det()).abs() < 1e-14);
        assert!((gp.beltrami_modulus() - g.beltrami_modulus()).abs() < 1e-14);

        // Conformal polar coordinates metric ds^2 = dr^2 + r^2 dtheta^2 at r=2
        let r = 2.0;
        let gp_polar = RiemannianMetric2 {
            g00: 1.0,
            g01: 0.0,
            g11: r * r,
        };
        let dg_dr = RiemannianMetric2 {
            g00: 0.0,
            g01: 0.0,
            g11: 2.0 * r,
        };
        let dg_dt = RiemannianMetric2 {
            g00: 0.0,
            g01: 0.0,
            g11: 0.0,
        };
        let gam = Christoffel2::from_metric_derivs(gp_polar, dg_dr, dg_dt).unwrap();
        // Gamma^r_{theta,theta} = -r = -2, Gamma^theta_{r,theta} = 1/r = 0.5
        assert!((gam.g0[2] + r).abs() < 1e-13);
        assert!((gam.g1[1] - 1.0 / r).abs() < 1e-13);
    }
}
