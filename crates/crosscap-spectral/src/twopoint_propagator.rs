//! Euclidean massive Klein-Gordon two-point propagator `(-Delta + m^2)^{-1}` on Mobius
//! vs Annulus flat quotients evaluated by spectral eigenfunction expansion and cross-checked
//! for twisted-seam equivariance `G((sigma, tau), y) == eta * G((W - sigma, tau + L), y)`.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TwoPointPropagatorReport {
    pub kind: SurfaceKind,
    pub mass: f64,
    pub sigma_x: f64,
    pub tau_x: f64,
    pub sigma_y: f64,
    pub tau_y: f64,
    pub value_xy: f64,
    pub value_seam_flipped_x: f64,
    pub seam_equivariance_error: f64,
}

fn eigenfunction_val(
    kind: SurfaceKind,
    bc: BoundaryCondition,
    width: f64,
    length: f64,
    n: usize,
    r: i32,
    sigma: f64,
    tau: f64,
) -> (f64, f64) {
    let k_s = (n as f64) * PI / width;
    let phi_s = match bc {
        BoundaryCondition::Dirichlet => (2.0 / width).sqrt() * (k_s * sigma).sin(),
        BoundaryCondition::Neumann => {
            if n == 0 {
                (1.0 / width).sqrt()
            } else {
                (2.0 / width).sqrt() * (k_s * sigma).cos()
            }
        }
        BoundaryCondition::Periodic => {
            if n == 0 {
                (1.0 / width).sqrt()
            } else {
                (2.0 / width).sqrt() * (2.0 * k_s * sigma).cos()
            }
        }
    };
    let k_t = match kind {
        SurfaceKind::Mobius | SurfaceKind::DoubleCover => (r as f64) * PI / length,
        SurfaceKind::Annulus | SurfaceKind::KleinBottle => (r as f64) * 2.0 * PI / length,
    };
    // Complex phase exp(i k_t tau) / sqrt(L) (real & imag parts so sum over +-r cancels imaginary automatically)
    let norm_t = if kind == SurfaceKind::DoubleCover {
        (2.0 * length).sqrt()
    } else {
        length.sqrt()
    };
    (phi_s * (k_t * tau).cos() / norm_t, phi_s * (k_t * tau).sin() / norm_t)
}

/// Evaluate spectral Green's function `G(x, y; m)` on a strip by summing regularized mode series
/// with mild heat smoothing `exp(-reg * lambda)` for point separation `|x - y| > 0`, and check
/// exact twisted-seam equivariance across `(sigma, tau) -> (W - sigma, tau + L)`.
pub fn evaluate_spectral_propagator_equivariance(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    mass: f64,
    x: [f64; 2],
    y: [f64; 2],
) -> Result<TwoPointPropagatorReport> {
    if width <= 0.0 || length <= 0.0 || mass <= 0.0 || bc == BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "propagator".into(),
            reason: "requires Dirichlet/Neumann strip with positive dimensions and mass > 0".into(),
        });
    }
    let eta = twist.sign_f64();
    let max_n = 32usize;
    let max_r = 32i32;
    let m2 = mass * mass;
    let reg = 1e-4;

    let eval_at = |sx: f64, tx: f64| -> f64 {
        let mut sum = 0.0_f64;
        let n_start = if bc == BoundaryCondition::Dirichlet { 1 } else { 0 };
        for n in n_start..=max_n {
            let parity = if bc == BoundaryCondition::Dirichlet {
                if (n - 1) % 2 == 0 { 1.0 } else { -1.0 }
            } else if n % 2 == 0 {
                1.0
            } else {
                -1.0
            };
            let k_s = (n as f64) * PI / width;
            for r in -max_r..=max_r {
                if kind == SurfaceKind::Mobius {
                    let tau_p = if r.rem_euclid(2) == 0 { 1.0 } else { -1.0 };
                    if (parity * tau_p - eta).abs() > 0.5 {
                        continue;
                    }
                }
                let k_t = if kind == SurfaceKind::Mobius {
                    (r as f64) * PI / length
                } else {
                    (r as f64) * 2.0 * PI / length
                };
                let lam = k_s * k_s + k_t * k_t;
                let (ux_r, ux_i) = eigenfunction_val(kind, bc, width, length, n, r, sx, tx);
                let (uy_r, uy_i) = eigenfunction_val(kind, bc, width, length, n, r, y[0], y[1]);
                // Re( psi(x) * conj(psi(y)) ) = ux_r * uy_r + ux_i * uy_i
                let term = (ux_r * uy_r + ux_i * uy_i) * (-reg * lam).exp() / (lam + m2);
                sum += term;
            }
        }
        sum
    };

    let g_xy = eval_at(x[0], x[1]);
    let g_flip = eval_at(width - x[0], x[1] + length);
    let expected_flip = if kind == SurfaceKind::Mobius { eta * g_xy } else { g_xy };

    Ok(TwoPointPropagatorReport {
        kind,
        mass,
        sigma_x: x[0],
        tau_x: x[1],
        sigma_y: y[0],
        tau_y: y[1],
        value_xy: g_xy,
        value_seam_flipped_x: g_flip,
        seam_equivariance_error: (g_flip - expected_flip).abs(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spectral_propagator_obeys_exact_twisted_seam_equivariance_for_both_sectors() {
        let rep_u = evaluate_spectral_propagator_equivariance(
            SurfaceKind::Mobius,
            1.0,
            2.5,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
            1.2,
            [0.35, 0.8],
            [0.65, 1.7],
        )
        .unwrap();
        assert!(rep_u.value_xy > 0.0);
        assert!(rep_u.seam_equivariance_error < 1e-12);

        let rep_t = evaluate_spectral_propagator_equivariance(
            SurfaceKind::Mobius,
            1.0,
            2.5,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
            1.2,
            [0.35, 0.8],
            [0.65, 1.7],
        )
        .unwrap();
        assert!((rep_t.value_seam_flipped_x + rep_t.value_xy).abs() < 1e-12);
    }
}
