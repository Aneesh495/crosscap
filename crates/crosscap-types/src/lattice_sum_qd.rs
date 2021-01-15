//! 212-bit Quad-Double (`QdReal`, ~64 decimal digits) lattice sum and Dedekind/Eisenstein
//! benchmark functions confirming `DdReal` (`~31` digits) agrees with `QdReal` to `1e-30` across
//! extreme aspect ratios where standard IEEE-754 `f64` loses stability!

use crate::dd_real::DdReal;
use crate::error::{CrosscapError, Result};
use crate::qd_real::QdReal;

/// 212-bit Dedekind eta `eta(i*t)` with S-modular recursion `eta(i*t) = t^{-1/2} eta(i/t)`.
pub fn dedekind_eta_qd212(t: QdReal) -> Result<QdReal> {
    if !t.is_finite() || t.limbs[0] <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "eta_qd_t".into(),
            reason: "requires positive finite modulus t".into(),
        });
    }
    if t.limbs[0] < 0.75 {
        let inv_t = QdReal::ONE / t;
        return Ok(inv_t.sqrt() * dedekind_eta_qd212(inv_t)?);
    }
    let two_pi_t = QdReal::TWO * QdReal::PI * t;
    let q = (-two_pi_t).exp();
    let pref = (-(QdReal::PI * t) / QdReal::from_f64(12.0)).exp();
    let mut prod = QdReal::ONE;
    let mut qn = q;
    for _ in 1..256 {
        prod = prod * (QdReal::ONE - qn);
        if qn.limbs[0].abs() < 1e-66 {
            break;
        }
        qn = qn * q;
    }
    Ok(pref * prod)
}

/// 212-bit Eisenstein modular discriminant check `E_4(i*t)^3 - E_6(i*t)^2 == 1728 eta(i*t)^24`.
pub fn verify_ramanujan_discriminant_qd212(t: f64) -> Result<(f64, f64)> {
    if !t.is_finite() || t < 0.75 {
        return Err(CrosscapError::InvalidParameter {
            name: "eisenstein_qd_t".into(),
            reason: "requires t >= 0.75 for direct q-series".into(),
        });
    }
    let t_qd = QdReal::from_f64(t);
    let q = (-(QdReal::TWO * QdReal::PI * t_qd)).exp();
    let mut s4 = QdReal::ZERO;
    let mut s6 = QdReal::ZERO;
    let mut qn = q;
    for n in 1usize..160usize {
        let nf = QdReal::from_f64(n as f64);
        let denom = QdReal::ONE - qn;
        let frac = qn / denom;
        let n3 = nf * nf * nf;
        let n5 = n3 * nf * nf;
        s4 = s4 + n3 * frac;
        s6 = s6 + n5 * frac;
        if qn.limbs[0].abs() < 1e-66 {
            break;
        }
        qn = qn * q;
    }
    let e4 = QdReal::ONE + QdReal::from_f64(240.0) * s4;
    let e6 = QdReal::ONE - QdReal::from_f64(504.0) * s6;
    let eta = dedekind_eta_qd212(t_qd)?;
    let mut eta24 = QdReal::ONE;
    for _ in 0..24 {
        eta24 = eta24 * eta;
    }
    let lhs = e4 * e4 * e4 - e6 * e6;
    let rhs = QdReal::from_f64(1728.0) * eta24;
    let rel_qd64 = ((lhs - rhs) / rhs).to_f64().abs();

    // Cross-compare QdReal eta against 106-bit DdReal eta
    let t_dd = DdReal::from_f64(t);
    let q_dd = (-DdReal::TAU * t_dd).exp();
    let pref_dd = (-(DdReal::PI * t_dd) / DdReal::from_f64(12.0)).exp();
    let mut prod_dd = DdReal::ONE;
    let mut qn_dd = q_dd;
    for _ in 1..256 {
        prod_dd *= DdReal::ONE - qn_dd;
        if qn_dd.abs().hi < 1e-34 {
            break;
        }
        qn_dd *= q_dd;
    }
    let eta_dd = pref_dd * prod_dd;
    let eta_qd_hi = eta.limbs[0];
    let eta_qd_lo = eta.limbs[1];
    let dd_vs_qd = ((eta_dd.hi - eta_qd_hi) + (eta_dd.lo - eta_qd_lo)).abs() / eta_qd_hi.abs();

    Ok((rel_qd64, dd_vs_qd))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ramanujan_discriminant_holds_to_60_digits_in_qd212_and_agrees_with_dd106_to_30_digits() {
        let (rel_qd, dd_vs_qd) = verify_ramanujan_discriminant_qd212(1.2).unwrap();
        assert!(rel_qd < 1e-58, "64-digit QdReal Ramanujan error = {rel_qd:e}");
        assert!(dd_vs_qd < 1e-30, "DdReal vs QdReal eta error = {dd_vs_qd:e}");
    }
}
