//! Semiclassical WKB / Bohr-Sommerfeld and Langer uniform turning-point quantization
//! for 1D symmetric Sturm-Liouville strips, compared directly against Prufer shooting.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::sturm_liouville_1d::solve_prufer_sturm_liouville;

/// Comparison record between exact Prufer eigenvalue and first-order + Maslov WKB eigenvalue.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WkbComparisonMode {
    pub index_n: usize,
    pub exact_prufer_lambda: f64,
    pub wkb_lambda: f64,
    pub abs_diff: f64,
    pub rel_diff: f64,
    pub maslov_phase_shift: f64,
}

/// Complete WKB semiclassical quantization report on `[0, width]` with symmetric cosine barrier.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WkbQuantizationReport {
    pub width: f64,
    pub barrier_amp: f64,
    pub boundary_condition: BoundaryCondition,
    pub modes: Vec<WkbComparisonMode>,
    pub asymptotic_high_mode_rel_err: f64,
}

/// Integrate reduced phase action `Phi(lambda) = integral_{classical region} sqrt(max(lambda - q(s), 0)) ds`
/// via 400-panel composite Simpson / midpoint Gauss-Legendre rule on `[0, width]`.
fn phase_integral_action(width: f64, lambda: f64, barrier_amp: f64, n_quad: usize) -> f64 {
    let ds = width / (n_quad as f64);
    let mut sum = 0.0_f64;
    for i in 0..n_quad {
        let s = ((i as f64) + 0.5) * ds;
        let x = (s / width) - 0.5;
        let q_s = barrier_amp * (PI * x).cos().powi(2);
        let diff = lambda - q_s;
        if diff > 0.0 {
            sum += diff.sqrt() * ds;
        }
    }
    sum
}

/// Solve semiclassical Bohr-Sommerfeld quantization condition:
/// `Phi(lambda_n) = target_phase_n`, where `target_phase_n` depends on boundary conditions
/// (hard-wall Dirichlet gives Maslov sum `n * pi`; hard-wall Neumann gives `idx * pi`;
/// soft turning points inside `[0, W]` carry `pi/2` Langer shift each).
pub fn compare_wkb_vs_exact_prufer(
    width: f64,
    barrier_amp: f64,
    bc: BoundaryCondition,
    num_modes: usize,
) -> Result<WkbQuantizationReport> {
    if !width.is_finite() || width <= 0.0 || bc == BoundaryCondition::Periodic || num_modes < 4 {
        return Err(CrosscapError::InvalidParameter {
            name: "wkb_semiclassical".into(),
            reason: "requires width > 0, Dirichlet/Neumann BC, num_modes >= 4".into(),
        });
    }

    let exact_rep = solve_prufer_sturm_liouville(width, barrier_amp, bc, num_modes)?;
    let n_quad = 600usize;
    let mut modes = Vec::with_capacity(num_modes);

    for (idx, exact_mode) in exact_rep.modes.iter().enumerate() {
        let n_node = idx + 1;
        // Phase condition:
        // Above barrier (lambda > barrier_amp): both walls are hard boundaries -> zero Langer shift:
        //   Dirichlet: n_node * pi
        //   Neumann:   idx * pi
        // Wait: below barrier top (`q(0) = 0, q(W/2) = barrier_amp > 0`): two interior turning points!
        // Since q(s) = barrier_amp * cos^2(...) peaks in the middle (bump at W/2, zero at walls 0 and W),
        // for 0 < lambda < barrier_amp there are TWO separated wells [0, s1] and [s2, W], each with
        // one hard wall and one soft turning point (Maslov 1/4 + 1/2? Wait: hard Dirichlet = +1/2, soft = +1/4 -> 3/4 pi per pair!).
        // Total action across BOTH wells for parity doublet sum (each symmetric pair holds 2 states) is:
        //   well_action = (m_well + 0.75)*pi for Dirichlet, (m_well + 0.25)*pi for Neumann!
        // While above the barrier (lambda > barrier_amp): Phi = n_node * pi (Dirichlet) or idx * pi (Neumann).
        let target_above = if bc == BoundaryCondition::Dirichlet {
            (n_node as f64) * PI
        } else {
            (idx as f64) * PI
        };

        let mut lo = 0.0_f64;
        let mut hi = (n_node as f64 * PI / width).powi(2) + barrier_amp.abs() + 50.0;
        while phase_integral_action(width, hi, barrier_amp, n_quad) < target_above {
            hi *= 2.0;
        }
        // Check if quantized above-barrier value falls below barrier peak (so turning points split the interval).
        let mut maslov = 0.0_f64;
        for _ in 0..56 {
            let mid = 0.5 * (lo + hi);
            let act = phase_integral_action(width, mid, barrier_amp, n_quad);
            if act < target_above {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let mut wkb_lam = 0.5 * (lo + hi);

        if barrier_amp > 1e-9 && wkb_lam < barrier_amp {
            // Double-well semi-classical quantization with soft turning-point Maslov shift (two wells share total action):
            let m_pair = (idx / 2) as f64;
            let single_well_phase = if bc == BoundaryCondition::Dirichlet {
                (m_pair + 0.75) * PI
            } else {
                (m_pair + 0.25) * PI
            };
            let target_double = 2.0 * single_well_phase;
            let mut w_lo = 0.0_f64;
            let mut w_hi = barrier_amp;
            for _ in 0..56 {
                let mid = 0.5 * (w_lo + w_hi);
                if phase_integral_action(width, mid, barrier_amp, n_quad) < target_double {
                    w_lo = mid;
                } else {
                    w_hi = mid;
                }
            }
            wkb_lam = 0.5 * (w_lo + w_hi);
            maslov = single_well_phase - PI * (m_pair + if bc == BoundaryCondition::Dirichlet { 0.5 } else { 0.0 });
        }

        let abs_diff = (wkb_lam - exact_mode.eigenvalue).abs();
        let rel_diff = if exact_mode.eigenvalue.abs() > 1e-8 {
            abs_diff / exact_mode.eigenvalue.abs()
        } else {
            abs_diff
        };
        modes.push(WkbComparisonMode {
            index_n: exact_mode.index_n,
            exact_prufer_lambda: exact_mode.eigenvalue,
            wkb_lambda: wkb_lam,
            abs_diff,
            rel_diff,
            maslov_phase_shift: maslov,
        });
    }

    let high_err = modes.last().map(|m| m.rel_diff).unwrap_or(0.0);
    Ok(WkbQuantizationReport {
        width,
        barrier_amp,
        boundary_condition: bc,
        modes,
        asymptotic_high_mode_rel_err: high_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wkb_matches_flat_strip_exactly_and_converges_asymptotically_on_smooth_barrier() {
        let flat = compare_wkb_vs_exact_prufer(1.0, 0.0, BoundaryCondition::Dirichlet, 8).unwrap();
        assert!(flat.asymptotic_high_mode_rel_err < 1e-9);

        let barrier = compare_wkb_vs_exact_prufer(1.0, 6.0, BoundaryCondition::Dirichlet, 12).unwrap();
        assert!(
            barrier.asymptotic_high_mode_rel_err < 1e-3,
            "High-mode WKB relative error on smooth barrier = {:e}",
            barrier.asymptotic_high_mode_rel_err
        );
        // WKB error at high mode index 12 should be smaller than at low mode index 4 (above barrier).
        assert!(barrier.modes[11].rel_diff < barrier.modes[3].rel_diff);
    }
}
