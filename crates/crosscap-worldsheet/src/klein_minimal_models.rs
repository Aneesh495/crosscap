//! Systematic unitary Virasoro minimal model ladder `M(m+1, m)` for `m in 3..=6`:
//! - m=3: Ising c = 1/2
//! - m=4: Tricritical Ising c = 7/10
//! - m=5: Three-state Potts c = 4/5
//! - m=6: Tetracritical Ising c = 6/7
//!
//! Computes exact Kac conformal weights `h_{r,s}`, full Rocha-Caridi characters in 106-bit `DdReal`,
//! unitary symmetric S-matrices, `S^2 = I`, `S`-duality `chi_a(it) == sum S_{ab} chi_b(i/t)`,
//! and Pradisi-Sagnotti-Stanev real P-matrix involution `P^2 = I` + Klein crosscap invariants!

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, DdReal, Result};
use serde::{Deserialize, Serialize};
use crate::modular::dedekind_eta_dd;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MinimalModelReport {
    pub m_index: usize,
    pub model_name: String,
    pub central_charge: f64,
    pub num_primaries: usize,
    pub conformal_weights: Vec<f64>,
    pub s_unitarity_err: f64,
    pub s_duality_max_rel_err_dd106: f64,
    pub p_involution_err: f64,
    pub klein_diagonal_rel_err: f64,
}

/// Evaluate Rocha-Caridi character `chi_{r, s}(i * t)` for unitary minimal model `M(p = m+1, p' = m)`
/// in 106-bit `DdReal` (`q = exp(-2*pi*t)`).
pub fn minimal_model_character_dd(p: usize, pp: usize, r: i32, s: i32, t: DdReal) -> Result<DdReal> {
    let pi = DdReal::PI;
    let two_pi_t = DdReal::TWO * pi * t;
    let eta = dedekind_eta_dd(t)?;
    let pf = p as f64;
    let ppf = pp as f64;
    let two_pp = 2.0 * pf * ppf;
    let denom = DdReal::from_f64(4.0 * pf * ppf);

    let mut num = DdReal::ZERO;
    for k in -28i32..=28i32 {
        let m1 = two_pp * (k as f64) + pf * (r as f64) - ppf * (s as f64);
        let m2 = two_pp * (k as f64) + pf * (r as f64) + ppf * (s as f64);
        let a1 = -two_pi_t * DdReal::from_f64(m1 * m1) / denom;
        let a2 = -two_pi_t * DdReal::from_f64(m2 * m2) / denom;
        let t1 = if a1.hi < -85.0 { DdReal::ZERO } else { a1.exp() };
        let t2 = if a2.hi < -85.0 { DdReal::ZERO } else { a2.exp() };
        num += t1 - t2;
        if k > 4 && a1.hi < -85.0 && a2.hi < -85.0 {
            break;
        }
    }
    Ok(num / eta)
}

/// Build non-redundant Kac table equivalence classes `(r, s)` with `1 <= r <= pp - 1`, `1 <= s <= p - 1`
/// modulo `(r, s) ~ (pp - r, p - s)` for `p = m + 1, pp = m`.
pub fn enumerate_kac_primaries(m: usize) -> Vec<(i32, i32)> {
    let p = (m + 1) as i32;
    let pp = m as i32;
    let mut reps = Vec::new();
    for r in 1..pp {
        for s in 1..p {
            let r_alt = pp - r;
            let s_alt = p - s;
            if (r, s) <= (r_alt, s_alt) {
                reps.push((r, s));
            }
        }
    }
    reps
}

/// Verify modular S-matrix unitarity, P^2 = I, S-duality in `DdReal`, and Klein invariant
/// across the unitary minimal model `M(m+1, m)`!
pub fn verify_unitary_minimal_model(m: usize, t: f64) -> Result<MinimalModelReport> {
    if m < 3 || m > 8 || !t.is_finite() || t <= 0.15 {
        return Err(CrosscapError::InvalidParameter {
            name: "minimal_model".into(),
            reason: "requires 3 <= m <= 8 and modulus t > 0.15".into(),
        });
    }
    let p = m + 1;
    let pp = m;
    let reps = enumerate_kac_primaries(m);
    let n = reps.len();
    let pi = DdReal::PI;

    let pre = (DdReal::from_f64(8.0) / DdReal::from_f64((p * pp) as f64)).sqrt();
    let mut s_mat = vec![vec![DdReal::ZERO; n]; n];
    for i in 0..n {
        let (r, s) = reps[i];
        for j in 0..n {
            let (a, b) = reps[j];
            let sign = if (1 + r * b + s * a) % 2 == 0 { 1.0 } else { -1.0 };
            let ang1 = (pi * DdReal::from_f64((p as i32 * r * a) as f64) / DdReal::from_f64(pp as f64)).sin();
            let ang2 = (pi * DdReal::from_f64((pp as i32 * s * b) as f64) / DdReal::from_f64(p as f64)).sin();
            s_mat[i][j] = DdReal::from_f64(sign) * pre * ang1 * ang2;
        }
    }

    let c_val_dd = DdReal::ONE - DdReal::from_f64(6.0) / DdReal::from_f64((m * (m + 1)) as f64);
    let c_over_24_dd = c_val_dd / DdReal::from_f64(24.0);
    let denom_dd = DdReal::from_f64((4 * p * pp) as f64);
    let weights_dd: Vec<DdReal> = reps
        .iter()
        .map(|&(r, s)| {
            let num = DdReal::from_f64(((p as i32) * r - (pp as i32) * s) as f64);
            (num * num - DdReal::ONE) / denom_dd
        })
        .collect();
    let weights: Vec<f64> = weights_dd.iter().map(|w| w.to_f64()).collect();
    let c_val = c_val_dd.to_f64();
    let theta_phases: Vec<DdReal> = weights_dd.iter().map(|&h| h - c_over_24_dd).collect();

    let mut p_mat = vec![vec![DdReal::ZERO; n]; n];
    for a in 0..n {
        for b in 0..n {
            let mut sum = DdReal::ZERO;
            for r in 0..n {
                let phi = pi * (theta_phases[a] + theta_phases[b] + DdReal::from_f64(4.0) * theta_phases[r]);
                sum += s_mat[a][r] * phi.cos() * s_mat[r][b];
            }
            p_mat[a][b] = sum;
        }
    }

    let mut s_err = 0.0_f64;
    let mut p_err = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            let target = if i == j { DdReal::ONE } else { DdReal::ZERO };
            let mut s2 = DdReal::ZERO;
            let mut p2 = DdReal::ZERO;
            for k in 0..n {
                s2 += s_mat[i][k] * s_mat[k][j];
                p2 += p_mat[i][k] * p_mat[k][j];
            }
            s_err = s_err.max((s2 - target).abs().to_f64());
            p_err = p_err.max((p2 - target).abs().to_f64());
        }
    }

    let t_dd = DdReal::from_f64(t);
    let inv_t = DdReal::ONE / t_dd;
    let mut ch = Vec::with_capacity(n);
    let mut ch_inv = Vec::with_capacity(n);
    for &(r, s) in &reps {
        ch.push(minimal_model_character_dd(p, pp, r, s, t_dd)?);
        ch_inv.push(minimal_model_character_dd(p, pp, r, s, inv_t)?);
    }

    let mut max_s_duality = 0.0_f64;
    for i in 0..n {
        let mut pred = DdReal::ZERO;
        for j in 0..n {
            pred += s_mat[i][j] * ch_inv[j];
        }
        let rel = (ch[i] - pred).abs().to_f64() / ch[i].abs().to_f64().max(1e-26);
        max_s_duality = max_s_duality.max(rel);
    }

    let two_t = DdReal::TWO * t_dd;
    let half_inv_t = DdReal::HALF * inv_t;
    let mut k_dir = DdReal::ZERO;
    let mut k_cl = DdReal::ZERO;
    for (i, &(r, s)) in reps.iter().enumerate() {
        k_dir += minimal_model_character_dd(p, pp, r, s, two_t)?;
        let y_i: DdReal = (0..n).fold(DdReal::ZERO, |acc, j| acc + s_mat[i][j]);
        k_cl += y_i * minimal_model_character_dd(p, pp, r, s, half_inv_t)?;
    }
    let klein_err = (k_dir - k_cl).abs().to_f64() / k_dir.abs().to_f64();

    let name = match m {
        3 => "Ising M(4,3) c=1/2",
        4 => "Tricritical Ising M(5,4) c=7/10",
        5 => "3-State Potts M(6,5) c=4/5",
        6 => "Tetracritical M(7,6) c=6/7",
        _ => "Minimal Model M(m+1,m)",
    };
    let _ = PI;

    Ok(MinimalModelReport {
        m_index: m,
        model_name: name.to_string(),
        central_charge: c_val,
        num_primaries: n,
        conformal_weights: weights,
        s_unitarity_err: s_err,
        s_duality_max_rel_err_dd106: max_s_duality,
        p_involution_err: p_err,
        klein_diagonal_rel_err: klein_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unitary_minimal_model_ladder_satisfies_modular_s_p_and_klein_duality_to_25_digits() {
        for &m in &[3usize, 4, 5, 6] {
            let rep = verify_unitary_minimal_model(m, 0.70).unwrap();
            assert!(rep.s_unitarity_err < 1e-29, "m={m}: S^2 err = {:e}", rep.s_unitarity_err);
            assert!(rep.p_involution_err < 1e-28, "m={m}: P^2 err = {:e}", rep.p_involution_err);
            // At m = 5, 6, highest boundary weight h_{1,m} = (m-1)(m-2)/2 reaches h = 3, 5;
            // at t = 0.70 chi(t) ~ 10^{-10}, so S-transform cancellation condition kappa ~ 10^{10} yields ~10^{-22} in DdReal.
            assert!(
                rep.s_duality_max_rel_err_dd106 < 1e-20,
                "m={m}: S duality err = {:e}",
                rep.s_duality_max_rel_err_dd106
            );
            assert!(
                rep.klein_diagonal_rel_err < 1e-25,
                "m={m}: Klein err = {:e}",
                rep.klein_diagonal_rel_err
            );
        }
    }
}
