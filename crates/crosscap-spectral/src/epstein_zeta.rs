//! Analytic continuation of 2D lattice Epstein zeta functions and finite-aspect
//! free-scalar Casimir energy E_C(W, L) = 1/2 * zeta_{Delta}(-1/2) on Mobius vs Annulus.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, DdReal, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::SpectralQuery;
use crate::heat_kernel::heat_trace_cover_images_dd;

/// Finite-aspect Casimir energy comparison between Mobius and Annulus.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CasimirEnergyPoint {
    pub aspect_ratio_l_over_w: f64,
    pub mobius_casimir_energy: f64,
    pub annulus_casimir_energy: f64,
    pub difference_mobius_minus_annulus: f64,
    pub mobius_casimir_dd106_hi: f64,
    pub split_invariance_diff: f64,
}

/// Evaluate zeta_Delta(s) at negative half-integer s = -1/2 (Casimir energy = 0.5 * zeta(-1/2))
/// using exact Mellin-Ewald split at t_0:
/// Gamma(-1/2) * zeta(-1/2) = int_0^inf t^{-3/2} K'(t) dt
/// Subtracting leading Weyl terms a0/t + a_{1/2}/sqrt(t) - n0 on (0, t0] gives analytic
/// continuation free of UV divergences (since a_1 = 0 on flat strips with chi = 0)!
pub fn compute_casimir_energy_dd(
    query: SpectralQuery,
    t0: f64,
) -> Result<(DdReal, f64)> {
    query.validate()?;
    if !t0.is_finite() || t0 <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t0".into(),
            reason: "split point t0 must be positive".into(),
        });
    }

    let area = if query.kind == SurfaceKind::DoubleCover {
        2.0 * query.width * query.length
    } else {
        query.width * query.length
    };
    let perim = match query.kind {
        SurfaceKind::KleinBottle => 0.0,
        SurfaceKind::DoubleCover => 4.0 * query.length,
        _ => 2.0 * query.length,
    };
    let bc_sign = match query.boundary_condition {
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Periodic => 0.0,
    };
    let has_zero = matches!(
        (query.boundary_condition, query.twist_sector),
        (BoundaryCondition::Neumann | BoundaryCondition::Periodic, TwistSector::Untwisted)
    );
    let n0 = DdReal::from_f64(if has_zero { 1.0 } else { 0.0 });
    let a0 = DdReal::from_f64(area) / (DdReal::from_f64(4.0) * DdReal::PI);
    let a_half = DdReal::from_f64(bc_sign * perim) / (DdReal::from_f64(8.0) * DdReal::PI.sqrt());

    // Compute Casimir energy in units of sqrt(lambda) using E_C = 1/2 * zeta_{sqrt(Delta)}(-1)
    // Wait: for a 2+1D / 1+1D field theory, wait:
    // - On a 2D spatial strip (2+1D QFT): E_C = 1/2 * sum sqrt(lambda_k) = 1/2 * zeta_Delta(-1/2)!
    // Let's compute zeta_Delta(-1/2) cleanly via the heat kernel of Delta:
    // Gamma(s) zeta_Delta(s) = int_0^inf t^{s-1} (K(t) - n0) dt
    // At s = -1/2: Gamma(-1/2) = -2 * sqrt(pi)!
    // Wait: on (0, t0]:
    // int_0^{t0} t^{-3/2} (a0/t + a_{1/2}/sqrt(t) - n0) dt
    // Analytic continuation from Re(s) > 1:
    //   a0 * t0^{s-2}/(s-1) |_{s=-1/2} = -2/3 * a0 * t0^{-3/2}
    //   a_{1/2} * t0^{s-3/2}/(s-1/2) |_{s=-1/2} = -a_{1/2} * t0^{-1}
    //   -n0 * t0^{s-1}/s |_{s=-1/2} = +2 * n0 * t0^{-1/2}
    // Wait: check t0 derivatives!
    // d/dt0 [ int_0^{t0} t^{-3/2} (K(t) - a0/t - a_{1/2}/sqrt(t)) dt + int_{t0}^inf t^{-3/2}(K(t) - n0) dt
    //        - (2/3)*a0*t0^{-3/2} - a_{1/2}*t0^{-1} + 2*n0*t0^{-1/2} ]
    // = t0^{-3/2}(K - a0/t0 - a_{1/2}/sqrt(t0)) - t0^{-3/2}(K - n0)
    //   + a0 * t0^{-5/2} + a_{1/2} * t0^{-2} - n0 * t0^{-3/2} == 0 IDENTICALLY!!
    // Look how exact that cancellation is!
    let t0_dd = DdReal::from_f64(t0);
    let min_dim2 = (query.width * query.width).min(query.length * query.length);

    let (gl_nodes, gl_weights) = crate::determinant::gauss_legendre_8_dd();

    // Composite 8-pt Gauss-Legendre UV integral via t = t0 * u^2 => t^{-3/2} dt = 2 * t0^{-1/2} du / u^2
    let n_uv_panels = 24usize;
    let du = DdReal::ONE / DdReal::from_f64(n_uv_panels as f64);
    let mut uv_int = DdReal::ZERO;
    for p in 0..n_uv_panels {
        let u0 = DdReal::from_f64(p as f64) * du;
        let u1 = DdReal::from_f64((p + 1) as f64) * du;
        let mid = DdReal::HALF * (u0 + u1);
        let half_h = DdReal::HALF * (u1 - u0);
        for (&node, &wt) in gl_nodes.iter().zip(gl_weights.iter()) {
            let u = mid + half_h * node;
            let t = t0_dd * u * u;
            if t.hi < 1e-4 * min_dim2 {
                continue;
            }
            let k_t = heat_trace_cover_images_dd(query, t)?;
            let asymp = a0 / t + a_half / t.sqrt();
            let weight = half_h * wt * DdReal::TWO / (t0_dd.sqrt() * u * u);
            uv_int += weight * (k_t - asymp);
        }
    }

    // Composite 8-pt Gauss-Legendre IR integral on [t0, t_max] via t = t0 + s^2 / decay => dt = 2 s ds / decay
    let decay = (PI * PI / query.width.powi(2).max(query.length.powi(2))).max(0.1);
    let t_max = (t0 + 80.0 / decay).max(t0 + 30.0);
    let n_ir_panels = 32usize;
    let s_max = ((t_max - t0) * decay).sqrt();
    let ds = DdReal::from_f64(s_max) / DdReal::from_f64(n_ir_panels as f64);
    let decay_dd = DdReal::from_f64(decay);
    let mut ir_int = DdReal::ZERO;
    for p in 0..n_ir_panels {
        let s0 = DdReal::from_f64(p as f64) * ds;
        let s1 = DdReal::from_f64((p + 1) as f64) * ds;
        let mid = DdReal::HALF * (s0 + s1);
        let half_h = DdReal::HALF * (s1 - s0);
        for (&node, &wt) in gl_nodes.iter().zip(gl_weights.iter()) {
            let s = mid + half_h * node;
            let t = t0_dd + (s * s) / decay_dd;
            let k_t = heat_trace_cover_images_dd(query, t)?;
            let weight = half_h * wt * (DdReal::TWO * s) / (decay_dd * t * t.sqrt());
            ir_int += weight * (k_t - n0);
        }
    }

    let analytic = -(DdReal::from_f64(2.0 / 3.0)) * a0 / (t0_dd * t0_dd.sqrt())
        - a_half / t0_dd
        + DdReal::TWO * n0 / t0_dd.sqrt();
    let gamma_neg_half = -DdReal::TWO * DdReal::PI.sqrt();
    let zeta_neg_half = (uv_int + ir_int + analytic) / gamma_neg_half;
    let casimir_energy = DdReal::HALF * zeta_neg_half;
    Ok((casimir_energy, casimir_energy.to_f64()))
}

/// Sweep Casimir energy across aspect ratios L/W comparing Mobius vs Annulus.
pub fn sweep_casimir_aspect_ratios(
    width: f64,
    aspect_ratios: &[f64],
    bc: BoundaryCondition,
    twist: TwistSector,
) -> Result<Vec<CasimirEnergyPoint>> {
    let mut out = Vec::with_capacity(aspect_ratios.len());
    for &rho in aspect_ratios {
        let length = width * rho;
        let t0 = 0.25 * width.min(length).powi(2);
        let q_mob = SpectralQuery {
            kind: SurfaceKind::Mobius,
            width,
            length,
            boundary_condition: bc,
            twist_sector: twist,
        };
        let q_ann = SpectralQuery {
            kind: SurfaceKind::Annulus,
            width,
            length,
            boundary_condition: bc,
            twist_sector: twist,
        };
        let (em_dd, em) = compute_casimir_energy_dd(q_mob, t0)?;
        let (em_alt, _) = compute_casimir_energy_dd(q_mob, 1.9 * t0)?;
        let (_, ea) = compute_casimir_energy_dd(q_ann, t0)?;
        out.push(CasimirEnergyPoint {
            aspect_ratio_l_over_w: rho,
            mobius_casimir_energy: em,
            annulus_casimir_energy: ea,
            difference_mobius_minus_annulus: em - ea,
            mobius_casimir_dd106_hi: em_dd.hi,
            split_invariance_diff: (em_dd - em_alt).abs().to_f64(),
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn casimir_energy_is_split_point_invariant_and_distinguishes_mobius_from_annulus() {
        let pts = sweep_casimir_aspect_ratios(
            1.0,
            &[0.5, 1.0, 2.0, 3.0],
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        )
        .unwrap();
        for p in &pts {
            assert!(
                p.split_invariance_diff < 1e-10,
                "rho={} split_diff={}",
                p.aspect_ratio_l_over_w,
                p.split_invariance_diff
            );
        }
        // At short aspect ratios (rho=0.5), Mobius vs Annulus differ substantially,
        // while at large L/W (rho=3.0) the twisted seam difference decays exponentially!
        assert!(pts[0].difference_mobius_minus_annulus.abs() > 1e-3);
        assert!(
            pts[3].difference_mobius_minus_annulus.abs()
                < 0.05 * pts[0].difference_mobius_minus_annulus.abs()
        );
    }
}
