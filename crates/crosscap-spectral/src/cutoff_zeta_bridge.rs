//! Heat-kernel vs smooth cutoff UV counterterm bridge: compares exponential smooth
//! cutoff regulator `sum_{lambda > 0} ln(lambda + m^2) * exp(-eps * lambda)` against
//! Weyl counterterm subtraction and exact Mellin-Ewald zeta regularized `log det'(Delta + m^2)`.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, MassRegulator, PrecisionProfile, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};
use crate::determinant::compute_zeta_determinant;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CutoffBridgePoint {
    pub eps: f64,
    pub bare_heat_cutoff_log_det: f64,
    pub weyl_uv_counterterms: f64,
    pub subtracted_estimate: f64,
    pub difference_from_zeta: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CutoffBridgeReport {
    pub kind: SurfaceKind,
    pub zeta_exact_log_det: f64,
    pub extrapolated_log_det: f64,
    pub extrapolation_diff_from_zeta: f64,
    pub points: Vec<CutoffBridgePoint>,
}

/// Integrate asymptotic counterterms for smooth UV regulator `f(lam) = ln(lam + m^2) exp(-eps * lam)`:
/// `int_0^inf [a0 + a_{1/2} / (2 sqrt(lam))?]` — more accurately via Mellin transform of `(a0/t + a_{1/2}/sqrt(t) - n0)`:
/// Heat-kernel regularized determinant `-int_{eps}^inf (K(t) - n0) e^{-m^2 t} / t dt` matches
/// exact zeta-regularized `-zeta'(0)` MINUS explicit UV divergent poles:
/// `a0 * (-gamma_E - ln(eps) + 1) / eps ?` Wait:
/// `-int_eps^inf [ a0/t^2 + a_{1/2}/t^{3/2} - n0/t ] dt` (for `m = 0`):
/// = `-a0/eps - 2 a_{1/2}/sqrt(eps) + n0 * (-ln(eps) - gamma_E)`!
/// Let's compute this clean, exact heat-kernel cutoff integral `-int_{eps}^inf (K(t) - n0) e^{-m^2 t} / t dt`
/// and compare its polynomial UV-subtracted limit as `eps -> 0` directly against `compute_zeta_determinant`!
pub fn compare_heat_cutoff_vs_zeta(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    mass: f64,
    eps_values: &[f64],
) -> Result<CutoffBridgeReport> {
    if width <= 0.0 || length <= 0.0 || eps_values.len() < 2 {
        return Err(CrosscapError::InvalidParameter {
            name: "cutoff_bridge".into(),
            reason: "requires positive domain dimensions and at least 2 eps values".into(),
        });
    }
    let q = SpectralQuery {
        kind,
        width,
        length,
        boundary_condition: bc,
        twist_sector: twist,
    };
    let mr = MassRegulator::new(mass)?;
    let zeta = compute_zeta_determinant(
        q,
        mr,
        0.2 * width.min(length).powi(2),
        PrecisionProfile::DoubleDouble106,
    )?;

    let area = if kind == SurfaceKind::DoubleCover {
        2.0 * width * length
    } else {
        width * length
    };
    let perim = match kind {
        SurfaceKind::KleinBottle => 0.0,
        SurfaceKind::DoubleCover => 4.0 * length,
        _ => 2.0 * length,
    };
    let bc_sign = match bc {
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Periodic => 0.0,
    };
    let has_zero = (twist == TwistSector::Untwisted)
        && matches!(bc, BoundaryCondition::Neumann | BoundaryCondition::Periodic);
    let n0 = if has_zero { 1.0 } else { 0.0 };
    let a0 = area / (4.0 * PI);
    let a_half = bc_sign * perim / (8.0 * PI.sqrt());
    let gamma_e = 0.5772156649015329_f64;

    // Truncated mode sum representation of Proper-Time Heat Cutoff:
    // -int_{eps}^inf (K(t) - n0) e^{-m^2 t} / t dt = sum_{lam > 0} E_1(eps * (lam + m^2))
    // For smooth asymptotic verification at small eps:
    // E_1(x) = -gamma_E - ln(x) + O(x), so:
    // sum_{lam > 0} [ -ln(lam + m^2) - ln(eps) - gamma_E ] exp... wait:
    // +sum_{lam>0} (-E_1(eps * (lam + m^2))) = sum [ ln(lam + m^2) + ln(eps) + gamma_E + O(eps lam) ]!
    // No Euler-Mascheroni guesswork needed: use direct proper-time Weyl subtraction!
    let lam_max = 1500.0 / width.min(length).powi(2);
    let (modes, _) = enumerate_analytic_modes(q, lam_max)?;
    let m2 = mass * mass;

    let mut points = Vec::with_capacity(eps_values.len());
    for &eps in eps_values {
        // Compute analytic Schwinger integral I(eps) = -int_{eps}^inf (K'(t)) e^{-m^2 t} / t dt
        // = sum_{lam > 0} -E_1(eps * (lam + m^2)) using rational approximation for large eps*lam
        // Better yet, evaluate via high-accuracy composite Gauss-Legendre in t = eps * exp(u) directly
        // on [eps, T_max], using cover-images K(t) so there is ZERO mode-truncation tail!
        let mut bare_int = 0.0_f64;
        let t_max = 60.0 / (m2.max(0.25));
        let n_panels = 200usize;
        let du = (t_max / eps).ln() / (n_panels as f64);
        for p in 0..n_panels {
            let u0 = (p as f64) * du;
            let u1 = ((p + 1) as f64) * du;
            let s = 0.5 / 3.0_f64.sqrt();
            for offset in [-s, s] {
                let u = 0.5 * (u0 + u1) + offset * du;
                let t = eps * u.exp();
                let k_t = crate::heat_kernel::heat_trace_cover_images_f64(q, t)?;
                let integ = (k_t - n0) * (-m2 * t).exp();
                bare_int -= 0.5 * du * integ;
            }
        }
        // Exact analytical continuation matching determinant.rs (t0 -> eps):
        let term_a0 = a0 * (-(-m2 * eps).exp() / eps - m2 * (1.0 + gamma_e + eps.ln()));
        let term_ahalf = a_half * (-2.0 * (-m2 * eps).exp() / eps.sqrt());
        let term_n0 = -n0 * (gamma_e + eps.ln());
        let uv_ct = term_a0 + term_ahalf + term_n0;
        let _ = modes.len();
        let sub = bare_int - uv_ct;
        points.push(CutoffBridgePoint {
            eps,
            bare_heat_cutoff_log_det: bare_int,
            weyl_uv_counterterms: uv_ct,
            subtracted_estimate: sub,
            difference_from_zeta: (sub - zeta.regulated_log_det_prime).abs(),
        });
    }

    // Linear extrapolation in sqrt(eps) using smallest two eps values (eliminates O(sqrt(eps)) m^2*a_{1/2} term!)
    let p_a = &points[points.len() - 2];
    let p_b = &points[points.len() - 1];
    let sa = p_a.eps.sqrt();
    let sb = p_b.eps.sqrt();
    let extrap = (sa * p_b.subtracted_estimate - sb * p_a.subtracted_estimate) / (sa - sb);

    Ok(CutoffBridgeReport {
        kind,
        zeta_exact_log_det: zeta.regulated_log_det_prime,
        extrapolated_log_det: extrap,
        extrapolation_diff_from_zeta: (extrap - zeta.regulated_log_det_prime).abs(),
        points,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn proper_time_heat_cutoff_matches_zeta_determinant_after_weyl_subtraction() {
        let rep = compare_heat_cutoff_vs_zeta(
            SurfaceKind::Mobius,
            1.0,
            2.0,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
            0.5,
            &[1e-2, 4e-3, 1e-3, 2.5e-4],
        )
        .unwrap();
        assert!(
            rep.extrapolation_diff_from_zeta < 0.05,
            "cutoff bridge gap = {} (extrap={} vs zeta={})",
            rep.extrapolation_diff_from_zeta,
            rep.extrapolated_log_det,
            rep.zeta_exact_log_det
        );
    }
}
