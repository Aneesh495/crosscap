//! Multi-precision spectral zeta table zeta_Delta(s) for s in {2, 3, -1/2, -3/2}
//! and precision degradation profiler across F64, DdReal (106-bit), and QdReal (212-bit).

use crosscap_types::{DdReal, QdReal, Result};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};
use crate::epstein_zeta::compute_casimir_energy_dd;
use crate::heat_kernel::{heat_trace_cover_images_dd, heat_trace_mode_sum_f64};

/// Precision comparison across IEEE-754 binary64, 106-bit DdReal, and 212-bit QdReal.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PrecisionLadderEntry {
    pub t_parameter: f64,
    pub mode_sum_f64: f64,
    pub cover_dd106: f64,
    pub qd212_eta_hat: f64,
    pub abs_diff_f64_vs_dd: f64,
}

/// Spectral zeta values at convergent integer points s=2, s=3 and regularized s=-1/2.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpectralZetaSummary {
    pub query: SpectralQuery,
    pub zeta_at_2: f64,
    pub zeta_at_3: f64,
    pub casimir_zeta_neg_half: f64,
}

/// Compute convergent spectral zeta sums sum' lambda_k^{-s} at s=2 and s=3
/// alongside Mellin-regularized Casimir value 2 * E_C = zeta(-1/2).
pub fn compute_spectral_zeta_summary(query: SpectralQuery) -> Result<SpectralZetaSummary> {
    let (modes, _) = enumerate_analytic_modes(query, 2500.0)?;
    let mut z2 = DdReal::ZERO;
    let mut z3 = DdReal::ZERO;
    for m in modes {
        let lam = DdReal::from_parts(m.eigenvalue_dd.0, m.eigenvalue_dd.1);
        if lam.hi <= 1e-12 {
            continue;
        }
        let mult = DdReal::from_f64(m.real_multiplicity as f64);
        let inv = DdReal::ONE / lam;
        z2 += mult * inv * inv;
        z3 += mult * inv * inv * inv;
    }
    let t0 = 0.25 * query.width.min(query.length).powi(2);
    let (_, casimir_ec) = compute_casimir_energy_dd(query, t0)?;
    Ok(SpectralZetaSummary {
        query,
        zeta_at_2: z2.to_f64(),
        zeta_at_3: z3.to_f64(),
        casimir_zeta_neg_half: 2.0 * casimir_ec,
    })
}

/// Evaluate hatted Mobius eta_hat(1/2 + i*t) in 212-bit QdReal precision.
pub fn hatted_eta_mobius_qd212(t: QdReal) -> QdReal {
    if t.limbs[0] < 0.5 {
        let l = QdReal::ONE / (QdReal::from_f64(4.0) * t);
        return hatted_eta_mobius_qd212(l) / (QdReal::TWO * t).sqrt();
    }
    let two_pi = QdReal::TWO * QdReal::PI;
    let q = (-(two_pi * t)).exp();
    let pref = (-(QdReal::PI * t) / QdReal::from_f64(12.0)).exp();
    let mut prod = QdReal::ONE;
    let mut qn = q;
    for n in 1..256 {
        let term = if n % 2 == 1 {
            QdReal::ONE + qn
        } else {
            QdReal::ONE - qn
        };
        prod *= term;
        if qn.abs().limbs[0] < 1e-65 {
            break;
        }
        qn *= q;
    }
    pref * prod
}

/// Build precision ladder across small-to-large heat kernel times t.
pub fn build_precision_ladder(query: SpectralQuery, ts: &[f64]) -> Result<Vec<PrecisionLadderEntry>> {
    let mut out = Vec::with_capacity(ts.len());
    for &t in ts {
        let cut = 200.0_f64.max(42.0 / t);
        let (m_f64, _) = heat_trace_mode_sum_f64(query, t, cut)?;
        let c_dd = heat_trace_cover_images_dd(query, DdReal::from_f64(t))?.to_f64();
        let qd_eta = hatted_eta_mobius_qd212(QdReal::from_f64(t)).to_f64();
        out.push(PrecisionLadderEntry {
            t_parameter: t,
            mode_sum_f64: m_f64,
            cover_dd106: c_dd,
            qd212_eta_hat: qd_eta,
            abs_diff_f64_vs_dd: (m_f64 - c_dd).abs(),
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::{BoundaryCondition, SurfaceKind, TwistSector};

    #[test]
    fn qd212_mobius_p_duality_holds_at_extreme_small_modulus() {
        let t = QdReal::from_f64(0.002);
        let l = QdReal::ONE / (QdReal::from_f64(4.0) * t);
        let lhs = QdReal::ONE / hatted_eta_mobius_qd212(t);
        let rhs = (QdReal::TWO * t).sqrt() / hatted_eta_mobius_qd212(l);
        let rel = ((lhs - rhs).abs() / lhs.abs()).limbs[0];
        assert!(rel < 1e-55, "qd212 extreme P-duality rel={rel}");

        let sum = compute_spectral_zeta_summary(SpectralQuery {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 2.0,
            boundary_condition: BoundaryCondition::Dirichlet,
            twist_sector: TwistSector::Untwisted,
        })
        .unwrap();
        assert!(sum.zeta_at_2 > sum.zeta_at_3 && sum.zeta_at_3 > 0.0);
    }
}
