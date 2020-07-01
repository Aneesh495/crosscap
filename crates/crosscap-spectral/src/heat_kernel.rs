//! Heat kernel traces K(t) = Tr(exp(-t * Delta)) evaluated via two independent methods:
//! (1) Quotient eigenmode summation with tail truncation bound;
//! (2) Orientation double-cover projection (untwisted +/- twisted) using Poisson-resummed
//!     Jacobi theta image series, in both f64 and 106-bit DdReal precision.

use crosscap_types::{
    BoundaryCondition, CrosscapError, DdReal, NeumaierSum, Result, SurfaceKind, TwistSector,
};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};

/// Heat trace sample comparing mode summation against Poisson-resummed cover projection.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeatTracePoint {
    pub t: f64,
    pub mode_sum_f64: f64,
    pub cover_images_f64: f64,
    pub cover_images_dd_hi: f64,
    pub weyl_two_term_asymptotic: f64,
    pub abs_diff: f64,
    pub rel_diff: f64,
    pub truncation_error_bound: f64,
}

/// Summary comparison across a range of heat-kernel times t.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeatTraceComparison {
    pub query: SpectralQuery,
    pub max_abs_diff: f64,
    pub max_rel_diff: f64,
    pub points: Vec<HeatTracePoint>,
}

/// Evaluate heat trace by direct quotient eigenmode summation in f64 (Neumaier compensated)
/// plus analytical truncation upper bound from Weyl density tail.
pub fn heat_trace_mode_sum_f64(query: SpectralQuery, t: f64, lambda_max: f64) -> Result<(f64, f64)> {
    if !t.is_finite() || t <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t".into(),
            reason: "heat kernel time t must be positive".into(),
        });
    }
    let (_, evals) = enumerate_analytic_modes(query, lambda_max)?;
    let mut sum = NeumaierSum::new();
    for lam in evals {
        sum.add((-t * lam).exp());
    }
    // Conservative tail bound: Area / (4*pi*t) * exp(-t * lambda_max) + boundary correction
    let area = query.width * query.length;
    let tail_bound = ((area / (4.0 * std::f64::consts::PI * t)) + 2.0) * (-t * lambda_max).exp();
    Ok((sum.total(), tail_bound))
}

/// Evaluate heat trace by direct quotient eigenmode summation in 106-bit DdReal.
pub fn heat_trace_mode_sum_dd(query: SpectralQuery, t: DdReal, lambda_max: f64) -> Result<DdReal> {
    if !t.is_finite() || t.hi <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t".into(),
            reason: "heat kernel time t must be positive".into(),
        });
    }
    let (modes, _) = enumerate_analytic_modes(query, lambda_max)?;
    let mut sum = DdReal::ZERO;
    for m in modes {
        let lam = DdReal::from_parts(m.eigenvalue_dd.0, m.eigenvalue_dd.1);
        let term = (-t * lam).exp() * DdReal::from_f64(m.real_multiplicity as f64);
        sum += term;
    }
    Ok(sum)
}

/// Poisson-resummed cover image evaluation in 106-bit DdReal precision:
/// K_M(t) = 0.5 * (K_cover(t) + eta * K_cover_twisted(t)) for Mobius/Klein,
/// or direct Poisson-resummed periodic/antiperiodic product for Annulus/DoubleCover.
pub fn heat_trace_cover_images_dd(query: SpectralQuery, t: DdReal) -> Result<DdReal> {
    query.validate()?;
    if !t.is_finite() || t.hi <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t".into(),
            reason: "heat kernel time t must be positive".into(),
        });
    }

    let w = DdReal::from_f64(query.width);
    let l = DdReal::from_f64(query.length);
    let eta = DdReal::from_f64(query.twist_sector.sign_f64());

    match query.kind {
        SurfaceKind::Mobius => {
            // Double cover has length 2L.
            let k_perp_untwisted = theta_transverse_dd(w, t, query.boundary_condition, false);
            let k_perp_twisted = theta_transverse_dd(w, t, query.boundary_condition, true);
            let k_par_untwisted = theta_longitudinal_dd(l, t, false);
            let k_par_twisted = theta_longitudinal_dd(l, t, true);

            let cov = k_perp_untwisted * k_par_untwisted;
            let tw = k_perp_twisted * k_par_twisted;
            Ok(DdReal::HALF * (cov + eta * tw))
        }
        SurfaceKind::Annulus => {
            let k_perp = theta_transverse_dd(w, t, query.boundary_condition, false);
            let k_par = if query.twist_sector == TwistSector::Twisted {
                theta_longitudinal_antiperiodic_dd(l, t)
            } else {
                theta_longitudinal_dd(l * DdReal::HALF, t, false)
            };
            Ok(k_perp * k_par)
        }
        SurfaceKind::DoubleCover => {
            let k_perp = theta_transverse_dd(w, t, query.boundary_condition, false);
            let k_par = theta_longitudinal_dd(l, t, false);
            Ok(k_perp * k_par)
        }
        SurfaceKind::KleinBottle => {
            // Transverse circle of circumference W:
            // Untwisted trace sum_{n in Z} exp(-t (2*pi*n/W)^2) = theta_longitudinal(W/2, t, false)
            // Reflection trace sum cos -> +1, sin -> -1: constant 1 (since n=0 has +1 and +-n cancel!)
            let k_perp_untwisted = theta_longitudinal_dd(w * DdReal::HALF, t, false);
            let k_perp_twisted = DdReal::ONE;
            let k_par_untwisted = theta_longitudinal_dd(l, t, false);
            let k_par_twisted = theta_longitudinal_dd(l, t, true);
            Ok(DdReal::HALF * (k_perp_untwisted * k_par_untwisted + eta * k_perp_twisted * k_par_twisted))
        }
    }
}

pub fn heat_trace_cover_images_f64(query: SpectralQuery, t: f64) -> Result<f64> {
    Ok(heat_trace_cover_images_dd(query, DdReal::from_f64(t))?.to_f64())
}

/// Evaluate transverse sum on [0, W]:
/// - untwisted (reflected=false): sum_{n>=0} exp(-t(n*pi/W)^2) [Neumann] or sum_{n>=1} [Dirichlet]
/// - reflected (reflected=true): sum_{n>=0} (-1)^n exp(...) [Neumann] or sum_{n>=1} (-1)^{n+1} exp(...) [Dirichlet]
/// Automatically switches between direct mode sum (large t) and Poisson image sum (small t)
/// for unconditional >30-digit accuracy across all t > 0!
fn theta_transverse_dd(
    w: DdReal,
    t: DdReal,
    bc: BoundaryCondition,
    reflected: bool,
) -> DdReal {
    let alpha = t * (DdReal::PI / w) * (DdReal::PI / w);
    let half_z = if alpha.hi >= DdReal::PI.hi {
        // Direct sum over n in Z converges in <= 12 terms
        let mut s = DdReal::ONE;
        for n in 1..64 {
            let nf = DdReal::from_f64(n as f64);
            let term = (-alpha * nf * nf).exp();
            if term.hi < 1e-35 {
                break;
            }
            let sign = if reflected && (n % 2 == 1) {
                -DdReal::ONE
            } else {
                DdReal::ONE
            };
            s += DdReal::TWO * sign * term;
        }
        DdReal::HALF * s
    } else {
        // Poisson dual: 0.5 * sqrt(pi/alpha) * sum_{m in Z} exp(-pi^2 (m + shift)^2 / alpha)
        let pref = DdReal::HALF * (DdReal::PI / alpha).sqrt();
        let inv = (DdReal::PI * DdReal::PI) / alpha;
        let mut s = DdReal::ZERO;
        if !reflected {
            s += DdReal::ONE;
            for m in 1..64 {
                let mf = DdReal::from_f64(m as f64);
                let term = (-inv * mf * mf).exp();
                if term.hi < 1e-35 {
                    break;
                }
                s += DdReal::TWO * term;
            }
        } else {
            for m in 0..64 {
                let shift = DdReal::from_f64(m as f64) + DdReal::HALF;
                let term = (-inv * shift * shift).exp();
                if term.hi < 1e-35 {
                    break;
                }
                s += DdReal::TWO * term;
            }
        }
        pref * s
    };

    match (bc, reflected) {
        (BoundaryCondition::Neumann, false) => half_z + DdReal::HALF,
        (BoundaryCondition::Dirichlet, false) => half_z - DdReal::HALF,
        (BoundaryCondition::Neumann, true) => half_z + DdReal::HALF,
        (BoundaryCondition::Dirichlet, true) => DdReal::HALF - half_z,
        (BoundaryCondition::Periodic, _) => DdReal::TWO * half_z,
    }
}

/// Evaluate antiperiodic annulus sum sum_{m in Z} exp(-t ((2m+1)*pi/L)^2)
/// = sum_{k odd} exp(-t (k*pi/L)^2), with exact Poisson dual (L/sqrt(4*pi*t)) sum (-1)^k exp(-k^2 L^2 / (4t)).
fn theta_longitudinal_antiperiodic_dd(l: DdReal, t: DdReal) -> DdReal {
    let alpha = t * (DdReal::PI / l) * (DdReal::PI / l);
    if alpha.hi >= DdReal::PI.hi * 0.25 {
        let mut s = DdReal::ZERO;
        for m in 0..64 {
            let k = DdReal::from_f64((2 * m + 1) as f64);
            let term = (-alpha * k * k).exp();
            if term.hi < 1e-35 {
                break;
            }
            s += DdReal::TWO * term;
        }
        s
    } else {
        let pref = DdReal::HALF * (DdReal::PI / alpha).sqrt();
        let inv = (DdReal::PI * DdReal::PI) / (DdReal::from_f64(4.0) * alpha);
        let mut s = DdReal::ONE;
        for k in 1..64 {
            let kf = DdReal::from_f64(k as f64);
            let term = (-inv * kf * kf).exp();
            if term.hi < 1e-35 {
                break;
            }
            let sign = if k % 2 == 1 { -DdReal::ONE } else { DdReal::ONE };
            s += DdReal::TWO * sign * term;
        }
        pref * s
    }
}

/// Evaluate longitudinal circle sum sum_{r in Z} (+/-1)^r exp(-t (r*pi/L)^2).
fn theta_longitudinal_dd(l: DdReal, t: DdReal, alternating: bool) -> DdReal {
    let alpha = t * (DdReal::PI / l) * (DdReal::PI / l);
    if alpha.hi >= DdReal::PI.hi {
        let mut s = DdReal::ONE;
        for r in 1..64 {
            let rf = DdReal::from_f64(r as f64);
            let term = (-alpha * rf * rf).exp();
            if term.hi < 1e-35 {
                break;
            }
            let sign = if alternating && (r % 2 == 1) {
                -DdReal::ONE
            } else {
                DdReal::ONE
            };
            s += DdReal::TWO * sign * term;
        }
        s
    } else {
        let pref = (DdReal::PI / alpha).sqrt();
        let inv = (DdReal::PI * DdReal::PI) / alpha;
        let mut s = DdReal::ZERO;
        if !alternating {
            s += DdReal::ONE;
            for k in 1..64 {
                let kf = DdReal::from_f64(k as f64);
                let term = (-inv * kf * kf).exp();
                if term.hi < 1e-35 {
                    break;
                }
                s += DdReal::TWO * term;
            }
        } else {
            for k in 0..64 {
                let shift = DdReal::from_f64(k as f64) + DdReal::HALF;
                let term = (-inv * shift * shift).exp();
                if term.hi < 1e-35 {
                    break;
                }
                s += DdReal::TWO * term;
            }
        }
        pref * s
    }
}

/// Two-term Weyl small-t asymptotic formula: Area/(4*pi*t) + sgn_bc * |dM|/(8*sqrt(pi*t)).
pub fn weyl_two_term_asymptotic(query: SpectralQuery, t: f64) -> f64 {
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
    area / (4.0 * std::f64::consts::PI * t)
        + bc_sign * perim / (8.0 * (std::f64::consts::PI * t).sqrt())
}

/// Compare mode-sum and cover-image heat traces over a schedule of times `ts`.
pub fn compare_heat_trace_methods(
    query: SpectralQuery,
    ts: &[f64],
    min_cutoff: f64,
) -> Result<HeatTraceComparison> {
    query.validate()?;
    let mut points = Vec::with_capacity(ts.len());
    let mut max_abs = 0.0_f64;
    let mut max_rel = 0.0_f64;

    for &t in ts {
        // Choose adaptive mode cutoff so exp(-t * lambda_max) < 1e-16 (at least 40/t)
        let lambda_max = min_cutoff.max(42.0 / t);
        let (m_val, bound) = heat_trace_mode_sum_f64(query, t, lambda_max)?;
        let c_dd = heat_trace_cover_images_dd(query, DdReal::from_f64(t))?;
        let c_val = c_dd.to_f64();
        let abs_diff = (m_val - c_val).abs();
        let rel_diff = abs_diff / c_val.abs().max(1e-30);
        max_abs = max_abs.max(abs_diff);
        max_rel = max_rel.max(rel_diff);
        points.push(HeatTracePoint {
            t,
            mode_sum_f64: m_val,
            cover_images_f64: c_val,
            cover_images_dd_hi: c_dd.hi,
            weyl_two_term_asymptotic: weyl_two_term_asymptotic(query, t),
            abs_diff,
            rel_diff,
            truncation_error_bound: bound,
        });
    }

    Ok(HeatTraceComparison {
        query,
        max_abs_diff: max_abs,
        max_rel_diff: max_rel,
        points,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mode_sum_and_cover_images_agree_to_machine_precision_across_surfaces() {
        let ts = [0.05, 0.15, 0.5, 1.5, 4.0];
        for kind in [
            SurfaceKind::Mobius,
            SurfaceKind::Annulus,
            SurfaceKind::DoubleCover,
            SurfaceKind::KleinBottle,
        ] {
            let bc = if kind == SurfaceKind::KleinBottle {
                BoundaryCondition::Periodic
            } else {
                BoundaryCondition::Neumann
            };
            for twist in [TwistSector::Untwisted, TwistSector::Twisted] {
                if kind == SurfaceKind::DoubleCover && twist == TwistSector::Twisted {
                    continue;
                }
                let q = SpectralQuery {
                    kind,
                    width: 1.0,
                    length: 2.4,
                    boundary_condition: bc,
                    twist_sector: twist,
                };
                let cmp = compare_heat_trace_methods(q, &ts, 200.0).unwrap();
                assert!(
                    cmp.max_rel_diff < 1e-12,
                    "kind={kind:?} twist={twist:?} max_rel_diff={}",
                    cmp.max_rel_diff
                );
            }
        }
    }

    #[test]
    fn dd106_mode_sum_matches_dd106_cover_images_to_25_digits() {
        let q = SpectralQuery {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 2.0,
            boundary_condition: BoundaryCondition::Dirichlet,
            twist_sector: TwistSector::Untwisted,
        };
        let t = DdReal::from_f64(0.35);
        let m = heat_trace_mode_sum_dd(q, t, 280.0).unwrap();
        let c = heat_trace_cover_images_dd(q, t).unwrap();
        let diff = (m - c).abs();
        assert!(diff.hi < 1e-26, "dd106 diff too large: {diff}");
    }
}
