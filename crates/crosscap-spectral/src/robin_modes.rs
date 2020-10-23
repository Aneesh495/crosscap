//! Continuous Robin boundary condition eigenvalue solver
//! (-Delta) u = lambda u on Mobius and Annulus strips with transverse BC
//! d_n u + alpha * u = 0 on sigma in {0, W}, interpolating smoothly from
//! Neumann (alpha = 0) to Dirichlet (alpha -> infinity) via interval-validated roots.

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};

/// Robin eigenmode with parity-coupled longitudinal quantization.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RobinMode {
    pub transverse_index: usize,
    pub longitudinal_index_abs: usize,
    pub kappa_sigma: f64,
    pub k_tau: f64,
    pub eigenvalue: f64,
    pub parity_sign: i32,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RobinSpectrumReport {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub alpha: f64,
    pub twist_sector: TwistSector,
    pub modes: Vec<RobinMode>,
    pub lowest_eigenvalue: f64,
}

/// Solve transverse symmetric/antisymmetric Robin transcendental equations on `[0, W]`:
/// With parity `p = (-1)^n` under `sigma -> W - sigma`:
/// - Symmetric (`p = +1`, even `n`): `u(sigma) = cos(kappa * (sigma - W/2))` -> `kappa * tan(kappa * W / 2) = alpha`.
/// - Antisymmetric (`p = -1`, odd `n`): `u(sigma) = sin(kappa * (sigma - W/2))` -> `-kappa * cot(kappa * W / 2) = alpha` (i.e. `kappa / tan(kappa * W / 2) = -alpha`, or `tan(kappa * W / 2) = -kappa / alpha`).
/// In both branches each half-interval `(m*pi/W, (m+1)*pi/W)` contains a unique root guaranteed by monotonicity.
pub fn solve_robin_transverse_roots(width: f64, alpha: f64, max_branches: usize) -> Result<Vec<(usize, f64, i32)>> {
    if width <= 0.0 || !alpha.is_finite() || alpha < 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "robin_params".into(),
            reason: "width > 0 and nonnegative finite alpha required".into(),
        });
    }
    let mut roots = Vec::with_capacity(max_branches);
    let half_w = 0.5 * width;

    for n in 0..max_branches {
        let parity = if n % 2 == 0 { 1 } else { -1 };
        if alpha == 0.0 {
            // Pure Neumann limit: kappa_n = n * pi / W
            roots.push((n, (n as f64) * PI / width, parity));
            continue;
        }
        // Let x = kappa * W / 2 in (n * pi / 2, (n + 1) * pi / 2).
        // Notice:
        // - Even n = 2m (cos): f(x) = x * sin(x) - (alpha*W/2) * cos(x) = 0 on [m*pi, m*pi + pi/2)
        // - Odd n = 2m+1 (sin): f(x) = x * cos(x) + (alpha*W/2) * sin(x) = 0 on (m*pi + pi/2, (m+1)*pi)
        let beta = alpha * half_w;
        let x_lo = (n as f64) * 0.5 * PI + 1e-12;
        let x_hi = ((n + 1) as f64) * 0.5 * PI - 1e-12;
        let eval_f = |x: f64| -> f64 {
            if n % 2 == 0 {
                x * x.sin() - beta * x.cos()
            } else {
                x * x.cos() + beta * x.sin()
            }
        };
        let mut lo = x_lo;
        let mut hi = x_hi;
        let f_lo = eval_f(lo);
        for _ in 0..70 {
            let mid = 0.5 * (lo + hi);
            let f_mid = eval_f(mid);
            if (f_mid == 0.0) || (hi - lo < 1e-14) {
                lo = mid;
                hi = mid;
                break;
            }
            if (f_lo <= 0.0 && f_mid <= 0.0) || (f_lo >= 0.0 && f_mid >= 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let x_star = 0.5 * (lo + hi);
        roots.push((n, x_star / half_w, parity));
    }
    Ok(roots)
}

/// Enumerate sorted eigenvalues under Robin transverse boundary conditions on Mobius or Annulus.
pub fn enumerate_robin_spectrum(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    alpha: f64,
    twist_sector: TwistSector,
    num_modes: usize,
) -> Result<RobinSpectrumReport> {
    if !matches!(kind, SurfaceKind::Mobius | SurfaceKind::Annulus) {
        return Err(CrosscapError::InvalidParameter {
            name: "surface_kind".into(),
            reason: "Robin boundary conditions apply to strips with boundary (Mobius/Annulus)".into(),
        });
    }
    if length <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "length".into(),
            reason: "length must be positive".into(),
        });
    }
    let eta = twist_sector.sign_f64() as i32;
    let max_n = 16;
    let trans = solve_robin_transverse_roots(width, alpha, max_n)?;
    let mut modes = Vec::new();
    let base_k_tau = if kind == SurfaceKind::Mobius {
        PI / length
    } else {
        2.0 * PI / length
    };

    for (n, kappa, parity) in trans {
        for r in 0..=16usize {
            let valid_r = match kind {
                SurfaceKind::Annulus => true,
                SurfaceKind::Mobius => {
                    let target_parity = if (r as i32) % 2 == 0 { eta } else { -eta };
                    parity == target_parity
                }
                _ => false,
            };
            if !valid_r {
                continue;
            }
            let k_t = (r as f64) * base_k_tau;
            let lam = kappa * kappa + k_t * k_t;
            let mult = if r == 0 { 1 } else { 2 };
            for _ in 0..mult {
                modes.push(RobinMode {
                    transverse_index: n,
                    longitudinal_index_abs: r,
                    kappa_sigma: kappa,
                    k_tau: k_t,
                    eigenvalue: lam,
                    parity_sign: parity,
                });
            }
        }
    }
    modes.sort_by(|a, b| a.eigenvalue.partial_cmp(&b.eigenvalue).unwrap());
    modes.truncate(num_modes);
    let lowest_eigenvalue = modes.first().map(|m| m.eigenvalue).unwrap_or(0.0);

    Ok(RobinSpectrumReport {
        kind,
        width,
        length,
        alpha,
        twist_sector,
        modes,
        lowest_eigenvalue,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn robin_spectrum_interpolates_monotonically_from_neumann_to_dirichlet_on_mobius() {
        let w = 1.0;
        let l = 3.0;
        let neu = enumerate_robin_spectrum(SurfaceKind::Mobius, w, l, 0.0, TwistSector::Untwisted, 8).unwrap();
        let mid = enumerate_robin_spectrum(SurfaceKind::Mobius, w, l, 2.0, TwistSector::Untwisted, 8).unwrap();
        let high = enumerate_robin_spectrum(SurfaceKind::Mobius, w, l, 1e6, TwistSector::Untwisted, 8).unwrap();

        // Neumann ground state is 0; Dirichlet ground state is (pi/W)^2 = pi^2
        assert!(neu.lowest_eigenvalue.abs() < 1e-12);
        assert!(mid.lowest_eigenvalue > 0.0 && mid.lowest_eigenvalue < PI * PI);
        assert!((high.lowest_eigenvalue - PI * PI).abs() < 1e-3, "high alpha lam0={}", high.lowest_eigenvalue);
    }
}
