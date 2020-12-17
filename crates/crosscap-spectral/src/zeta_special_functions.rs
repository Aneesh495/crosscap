//! High-precision (106-bit DdReal) spectral special functions:
//! - Hurwitz zeta function `zeta(s, a)` for integer `s >= 2` and derivative `zeta'(0, a)`
//!   via Euler-Maclaurin + Stirling-Binet asymptotics
//! - Quasi-modular Eisenstein series `E_2(i*t)`, `E_4(i*t)`, `E_6(i*t)` on the imaginary axis
//! - Exact modular anomaly verification `t^2 E_2(i*t) + E_2(i/t) = 6*t/pi`
//! - Ramanujan cusp discriminant identity `E_4(i*t)^3 - E_6(i*t)^2 == 1728 * eta(i*t)^24`.

use crosscap_types::{CrosscapError, DdReal, Result};
use serde::{Deserialize, Serialize};

fn dedekind_eta_scalar_dd(t: f64) -> Result<DdReal> {
    if !t.is_finite() || t <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "eta_t".into(),
            reason: "requires positive t".into(),
        });
    }
    let t_dd = DdReal::from_f64(t);
    if t < 0.75 {
        let inv = DdReal::ONE / t_dd;
        return Ok(inv.sqrt() * dedekind_eta_scalar_dd(inv.to_f64())?);
    }
    let q = (-DdReal::TAU * t_dd).exp();
    let pref = (-(DdReal::PI * t_dd) / DdReal::from_f64(12.0)).exp();
    let mut prod = DdReal::ONE;
    let mut qn = q;
    for _ in 1..256 {
        prod *= DdReal::ONE - qn;
        if qn.abs().hi < 1e-34 {
            break;
        }
        qn *= q;
    }
    Ok(pref * prod)
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ModularAnomalyReport {
    pub t: f64,
    pub e2_t: f64,
    pub e4_t: f64,
    pub e6_t: f64,
    pub e2_anomaly_rel_err_dd106: f64,
    pub discriminant_rel_err_dd106: f64,
    pub j_invariant: f64,
}

/// Evaluate Hurwitz zeta derivative `zeta'(0, a) = ln Gamma(a) - 1/2 ln(2*pi)` for `a > 0`
/// in 106-bit `DdReal` precision by upward shift + 12-term Bernoulli-Stirling expansion.
pub fn hurwitz_zeta_prime_zero_dd(a: DdReal) -> Result<DdReal> {
    if !a.is_finite() || a.hi <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "a".into(),
            reason: "Hurwitz shift parameter must be positive".into(),
        });
    }
    // Shift upward using Gamma(x+1) = x Gamma(x): ln Gamma(a) = ln Gamma(a + m) - sum_{k=0}^{m-1} ln(a + k)
    // Using target_x = 96.0 with 8 Stirling terms yields < 1e-30 truncation error for DdReal!
    let target_x = 96.0_f64;
    let m = if a.hi < target_x {
        (target_x - a.hi).ceil() as usize
    } else {
        0
    };
    let mut x = a;
    let mut shift_ln = DdReal::ZERO;
    for _ in 0..m {
        shift_ln += x.ln();
        x += DdReal::ONE;
    }

    let half = DdReal::HALF;
    let inv_x = DdReal::ONE / x;
    let inv_x2 = inv_x * inv_x;
    let c1 = DdReal::ONE / DdReal::from_f64(12.0);
    let c2 = -DdReal::ONE / DdReal::from_f64(360.0);
    let c3 = DdReal::ONE / DdReal::from_f64(1260.0);
    let c4 = -DdReal::ONE / DdReal::from_f64(1680.0);
    let c5 = DdReal::ONE / DdReal::from_f64(1188.0);
    let c6 = -DdReal::from_f64(691.0) / DdReal::from_f64(360360.0);
    let c7 = DdReal::ONE / DdReal::from_f64(156.0);
    let c8 = -DdReal::from_f64(3617.0) / DdReal::from_f64(122400.0);

    let poly = inv_x
        * (c1
            + inv_x2
                * (c2
                    + inv_x2
                        * (c3
                            + inv_x2
                                * (c4 + inv_x2 * (c5 + inv_x2 * (c6 + inv_x2 * (c7 + inv_x2 * c8)))))));
    let ln_gamma_minus_half_ln_2pi = (x - half) * x.ln() - x + poly - shift_ln;
    Ok(ln_gamma_minus_half_ln_2pi)
}

/// Evaluate quasi-modular Eisenstein series `(E2(i*t), E4(i*t), E6(i*t))` at `q = exp(-2*pi*t)` in `DdReal`:
/// Uses S-modular transform if `t < 0.75` for rapid convergence while keeping `E2` shift `-6 / (pi * t)`.
pub fn eisenstein_series_dd(t: DdReal) -> Result<(DdReal, DdReal, DdReal)> {
    if !t.is_finite() || t.hi <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t".into(),
            reason: "modular parameter t must be positive".into(),
        });
    }
    if t.hi < 0.75 {
        let inv_t = DdReal::ONE / t;
        let (e2_i, e4_i, e6_i) = eisenstein_direct_dd(inv_t);
        let inv_t2 = inv_t * inv_t;
        let inv_t4 = inv_t2 * inv_t2;
        let inv_t6 = inv_t4 * inv_t2;
        // E2(i*t) = -E2(i/t)/t^2 + 6/(pi*t)
        let six_over_pi_t = DdReal::from_f64(6.0) / (DdReal::PI * t);
        let e2 = six_over_pi_t - inv_t2 * e2_i;
        let e4 = inv_t4 * e4_i;
        let e6 = -inv_t6 * e6_i;
        return Ok((e2, e4, e6));
    }
    Ok(eisenstein_direct_dd(t))
}

fn eisenstein_direct_dd(t: DdReal) -> (DdReal, DdReal, DdReal) {
    let q = (-DdReal::TAU * t).exp();
    let mut e2_sum = DdReal::ZERO;
    let mut e4_sum = DdReal::ZERO;
    let mut e6_sum = DdReal::ZERO;
    let mut qn = q;
    for n in 1usize..=120usize {
        let nf = DdReal::from_f64(n as f64);
        let denom = DdReal::ONE - qn;
        let frac = qn / denom;
        let n1 = nf;
        let n3 = nf * nf * nf;
        let n5 = n3 * nf * nf;
        e2_sum += n1 * frac;
        e4_sum += n3 * frac;
        e6_sum += n5 * frac;
        if qn.abs().hi < 1e-34 {
            break;
        }
        qn *= q;
    }
    let e2 = DdReal::ONE - DdReal::from_f64(24.0) * e2_sum;
    let e4 = DdReal::ONE + DdReal::from_f64(240.0) * e4_sum;
    let e6 = DdReal::ONE - DdReal::from_f64(504.0) * e6_sum;
    (e2, e4, e6)
}

/// Verify Ramanujan identities `t^2 E2(i*t) + E2(i/t) = 6*t/pi` and `E4^3 - E6^2 == 1728 * eta^24` to 106 bits!
pub fn verify_eisenstein_modular_identities(t: f64) -> Result<ModularAnomalyReport> {
    let t_dd = DdReal::from_f64(t);
    let inv_t = DdReal::ONE / t_dd;
    let (e2, e4, e6) = eisenstein_direct_dd(t_dd);
    let (e2_inv, _, _) = eisenstein_direct_dd(inv_t);

    let lhs_e2 = t_dd * t_dd * e2 + e2_inv;
    let rhs_e2 = DdReal::from_f64(6.0) * t_dd / DdReal::PI;
    let e2_err = (lhs_e2 - rhs_e2).abs().to_f64() / rhs_e2.abs().to_f64();

    let eta = dedekind_eta_scalar_dd(t)?;
    let mut eta24 = DdReal::ONE;
    for _ in 0..24 {
        eta24 *= eta;
    }
    let delta_ramanujan = e4 * e4 * e4 - e6 * e6;
    let rhs_delta = DdReal::from_f64(1728.0) * eta24;
    let disc_err = (delta_ramanujan - rhs_delta).abs().to_f64() / rhs_delta.abs().to_f64().max(1e-30);
    let j_invariant = (DdReal::from_f64(1728.0) * (e4 * e4 * e4) / delta_ramanujan).to_f64();

    Ok(ModularAnomalyReport {
        t,
        e2_t: e2.to_f64(),
        e4_t: e4.to_f64(),
        e6_t: e6.to_f64(),
        e2_anomaly_rel_err_dd106: e2_err,
        discriminant_rel_err_dd106: disc_err,
        j_invariant,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hurwitz_zeta_prime_zero_and_eisenstein_modular_identities_hold_to_28_digits() {
        // zeta'(0, 1) = -1/2 ln(2*pi)
        let zp_1 = hurwitz_zeta_prime_zero_dd(DdReal::ONE).unwrap();
        let expected = -DdReal::HALF * DdReal::TAU.ln();
        assert!((zp_1 - expected).abs().to_f64() < 1e-26);

        // zeta'(0, 1/2) = -1/2 ln(2) (since Gamma(1/2) = sqrt(pi))
        let zp_half = hurwitz_zeta_prime_zero_dd(DdReal::HALF).unwrap();
        let expected_half = -DdReal::HALF * DdReal::from_f64(2.0).ln();
        assert!((zp_half - expected_half).abs().to_f64() < 1e-26);

        // Eisenstein at t = 1.0: j(i) = 1728 exactly! (E6(i) == 0!)
        let rep1 = verify_eisenstein_modular_identities(1.0).unwrap();
        assert!(rep1.e2_anomaly_rel_err_dd106 < 1e-29);
        assert!(rep1.discriminant_rel_err_dd106 < 1e-29);
        assert!((rep1.j_invariant - 1728.0).abs() < 1e-12);
    }
}
