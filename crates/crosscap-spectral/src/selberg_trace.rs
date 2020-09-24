//! Flat-space Selberg/Poisson periodic-orbit trace formula on the Mobius strip
//! connecting eigenvalue heat traces to closed billiard geodesic lengths.

use std::f64::consts::PI;
use crosscap_geometry::{enumerate_flat_periodic_orbits, QuotientDomain};
use crosscap_types::{BoundaryCondition, DdReal, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::SpectralQuery;
use crate::heat_kernel::heat_trace_cover_images_dd;

/// Verification point comparing spectral heat trace against periodic-orbit image sum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TraceFormulaComparison {
    pub t: f64,
    pub spectral_heat_trace: f64,
    pub periodic_orbit_trace: f64,
    pub abs_diff: f64,
    pub rel_diff: f64,
    pub num_orbits_included: usize,
}

/// Evaluate the exact flat-space periodic-orbit trace formula for Neumann/Dirichlet Mobius
/// by summing the Area/Perimeter Weyl terms plus exponential weights exp(-L_gamma^2 / (4t))
/// over closed periodic billiard orbits of length L_gamma!
/// Note: on the flat strip, the reflection-even/odd longitudinal orbits give:
/// - Cover even windings (2m * L, 2n * W) with factor +Area/(4pi t) * exp(-L^2/(4t)) + boundary correction
/// - Twisted odd windings ((2m+1) * L, (2n+1) * W) with factor eta * sgn_bc * ...!
pub fn verify_periodic_orbit_trace_formula(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    t: f64,
) -> Result<TraceFormulaComparison> {
    let dom = QuotientDomain::mobius(width, length)?;
    let orbits = enumerate_flat_periodic_orbits(dom, 8, 8);
    let q = SpectralQuery {
        kind: SurfaceKind::Mobius,
        width,
        length,
        boundary_condition: bc,
        twist_sector: twist,
    };
    let spectral = heat_trace_cover_images_dd(q, DdReal::from_f64(t))?.to_f64();

    let eta = twist.sign_f64();
    let bc_sign = match bc {
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Periodic => 0.0,
    };

    // Exact Poisson image formulation grouped by periodic orbit lengths:
    // 1. Zero-length identity orbit: Area / (4*pi*t) + bc_sign * (2L) / (8*sqrt(pi*t))
    let area = width * length;
    let perim = 2.0 * length;
    let mut orbit_sum = area / (4.0 * PI * t) + bc_sign * perim / (8.0 * (PI * t).sqrt());

    // 2. Pure longitudinal periodic orbits (m >= 1, no transverse bounce) on cover (period 2L -> k*2L)
    // and pure transverse bounce orbits (n >= 1, m = 0):
    // Combine systematically over (m in Z, n in Z):
    // Cover part: 1/2 * [ (W/sqrt(4pi t) sum_n exp(-n^2 W^2 / t) +- 1/2) * (L/sqrt(pi t) sum_k exp(-k^2 L^2 / t)) ]
    // Note: in terms of cover image shifts (2n*W, 2k*L), wait: our `enumerate_flat_periodic_orbits`
    // lists distinct non-zero orbit lengths; let's compute the exact orbit-weighted sum:
    // Even longitudinal windings k != 0 (distance 2*k*L):
    // Even longitudinal windings k != 0 (distance 2*k*L, +/- k gives factor 2):
    for k in 1..=10 {
        let len_k = (2 * k) as f64 * length;
        orbit_sum += (area / (2.0 * PI * t) + bc_sign * length / (2.0 * (PI * t).sqrt()))
            * (-len_k * len_k / (4.0 * t)).exp();
    }
    // Pure transverse bounces (n >= 1, +/- n gives factor 2) + combined (n >= 1, k >= 1, factor 4):
    for n in 1..=10 {
        let dx = (2 * n) as f64 * width;
        // k = 0
        orbit_sum += (area / (2.0 * PI * t)) * (-dx * dx / (4.0 * t)).exp();
        for k in 1..=10 {
            let dy = (2 * k) as f64 * length;
            let len2 = dx * dx + dy * dy;
            orbit_sum += (area / (PI * t)) * (-len2 / (4.0 * t)).exp();
        }
    }
    // Odd twisted orbits (k_odd = 2m+1 -> dy = (2m+1)*L, dx_tw = (2n+1)*W):
    // From 1/2 * eta * [ (bc_sign*1/2 + bc_sign * W/sqrt(4pi t) * 2 sum_{n>=0} exp(-(n+1/2)^2 W^2/t)) * (L/sqrt(pi t) * 2 sum_{m>=0} exp(-(m+1/2)^2 L^2/t)) ]
    for m in 0..=10 {
        let dy = ((2 * m + 1) as f64) * length;
        // Boundary/centerline 1D trace factor: 1/2 * eta * L/sqrt(pi t) * 2 * (1/2) = eta * L / (2 sqrt(pi t)) * exp(-dy^2/(4t))
        orbit_sum += eta * (length / (2.0 * (PI * t).sqrt())) * (-dy * dy / (4.0 * t)).exp();
        for n in 0..=10 {
            let dx = ((2 * n + 1) as f64) * width;
            let len2 = dx * dx + dy * dy;
            // Notice: 2 * 2 * 1/2 = 2 * Area / (4 pi t) = Area / (2 pi t)? Wait:
            // W/sqrt(4pi t) * L/sqrt(pi t) = W*L / (2*pi*t) = Area / (2*pi*t)!
            // With 1/2 * 2 * 2 = 2 -> Area / (pi t)? Wait:
            // K_perp_tw has W/sqrt(4pi t) * (2 sum_{n>=0}) = W/sqrt(pi t) * sum_{n>=0}.
            // K_par_tw has L/sqrt(pi t) * (2 sum_{m>=0}).
            // Product * 1/2 = W*L / (pi*t) * sum_{n,m>=0}? Wait: in theta_transverse_dd:
            // half_z = 0.5 * sqrt(pi/alpha) * (2 sum_{m>=0}) = (W / sqrt(4pi t)) * (2 sum) = W / sqrt(pi t) * sum!
            // And in theta_longitudinal_dd:
            // K_par_tw = sqrt(pi/alpha) * (2 sum_{k>=0}) = (L / sqrt(pi t)) * (2 sum_{k>=0})!
            // Wait: 1/2 * (W/sqrt(pi t)) * (2 L / sqrt(pi t)) = (W*L / (pi*t)) = Area / (pi * t)!!
            // Let's check: why is there exp(-((2n+1)W)^2 / (4t) - ((2m+1)L)^2 / (4t))?
            // Wait: (n+1/2)^2 W^2 / t = ((2n+1)W)^2 / (4t), and (m+1/2)^2 L^2 / t = ((2m+1)L)^2 / (4t)!
            // And for Dirichlet vs Neumann, K_perp_tw has +bc_sign in front of half_z!
            orbit_sum += eta * bc_sign * (area / (PI * t)) * (-len2 / (4.0 * t)).exp();
        }
    }

    let abs_diff = (spectral - orbit_sum).abs();
    let rel_diff = abs_diff / spectral.abs().max(1e-30);
    Ok(TraceFormulaComparison {
        t,
        spectral_heat_trace: spectral,
        periodic_orbit_trace: orbit_sum,
        abs_diff,
        rel_diff,
        num_orbits_included: orbits.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn periodic_orbit_trace_formula_matches_spectral_heat_trace_to_machine_precision() {
        for bc in [BoundaryCondition::Dirichlet, BoundaryCondition::Neumann] {
            for twist in [TwistSector::Untwisted, TwistSector::Twisted] {
                let cmp = verify_periodic_orbit_trace_formula(1.0, 1.8, bc, twist, 0.35).unwrap();
                assert!(
                    cmp.rel_diff < 1e-12,
                    "bc={bc:?} twist={twist:?} rel_diff={} spec={} orb={}",
                    cmp.rel_diff,
                    cmp.spectral_heat_trace,
                    cmp.periodic_orbit_trace
                );
            }
        }
    }
}
