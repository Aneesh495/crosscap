//! Explicit oscillator Fock-space representation of boundary state |B> and crosscap
//! state |C> for the free scalar, verifying level-by-level that the closed-channel
//! overlap <B | q_cl^{(L0 + L0_tilde - c/12)} | C> reproduces 1 / eta_hat(1/2 + i*l)!

use std::collections::BTreeMap;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::modular::hatted_eta_mobius_direct_f64;

/// Level-by-level Fock-space expansion coefficient comparison against closed-channel eta_hat.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrosscapOverlapReport {
    pub max_level: usize,
    pub l_closed: f64,
    pub fock_overlap_value: f64,
    pub closed_eta_value: f64,
    pub rel_diff: f64,
    /// Exact integer coefficients c_k in prod_{n>=1} (1 - (-1)^n q^n)^{-1} = sum_k c_k q^k.
    pub level_coefficients: Vec<i64>,
}

/// Compute exact partition-like integer coefficients of
/// <B | x^{(L0_osc + L0_tilde_osc)} | C> = prod_{n=1}^{max_level} 1 / (1 - (-1)^n x^n)
/// directly by enumerating symmetric paired Fock occupations alpha_{-n}^{k_n} alpha_tilde_{-n}^{k_n} |0>,
/// where <B|C> gives (-1)^{n * k_n} for each mode n with occupation k_n!
/// Note: in closed-string modulus q_cl = exp(-2*pi*l), since each paired oscillator contributes
/// level n * k_n on both left and right (total conformal weight delta = 2 * n * k_n, evaluated at
/// exp(-pi * l * 2 * n * k_n) = exp(-2*pi*l)^{n*k_n} = x^{n*k_n}), the factor per pair is (-1)^n x^n!
pub fn compute_fock_crosscap_coefficients(max_level: usize) -> Vec<i64> {
    let mut coeffs = vec![0i64; max_level + 1];
    coeffs[0] = 1;
    for n in 1..=max_level {
        let sign: i64 = if n % 2 == 1 { -1 } else { 1 };
        // Multiply power series by 1 / (1 - sign * x^n) = sum_{k>=0} sign^k x^{n*k}
        for lvl in n..=max_level {
            coeffs[lvl] += sign * coeffs[lvl - n];
        }
    }
    coeffs
}

/// Enumerate explicit Fock occupation tuples up to `max_level` as an independent sanity oracle
/// against the DP recurrence above (verifying <B| and |C> inner product signs (-1)^{sum n*k_n}).
pub fn enumerate_fock_states_exact(max_level: usize) -> BTreeMap<usize, i64> {
    let mut map: BTreeMap<usize, i64> = BTreeMap::new();
    fn dfs(
        n: usize,
        rem: usize,
        cur_level: usize,
        cur_sign: i64,
        max_lvl: usize,
        out: &mut BTreeMap<usize, i64>,
    ) {
        if rem == 0 || n > rem {
            *out.entry(cur_level).or_insert(0) += cur_sign;
            return;
        }
        let max_k = rem / n;
        for k in 0..=max_k {
            // Overlap <B|n^k> <n^k|C>: |B> has (+1)^k (or (-1)^k for Dirichlet) and |C> has ((-1)^n)^k
            // Notice: for NN boundary state |B_N> and crosscap |C_N>, each pair contributes (-1)^n!
            // With q_hat = -q_cl, the sign of (1 - (-1)^n q^n)^{-1} = sum (-1)^{n k} q^{n k}!
            let mode_sign = if (n % 2 == 1) && (k % 2 == 1) { -1 } else { 1 };
            dfs(
                n + 1,
                rem - k * n,
                cur_level + k * n,
                cur_sign * mode_sign,
                max_lvl,
                out,
            );
        }
    }
    dfs(1, max_level, 0, 1, max_level, &mut map);
    map
}

/// Evaluate closed-channel Fock overlap at `l_closed` and compare with 1 / eta_hat(1/2 + i*l_closed).
pub fn verify_fock_crosscap_overlap(l_closed: f64, max_level: usize) -> Result<CrosscapOverlapReport> {
    if !l_closed.is_finite() || l_closed <= 0.1 {
        return Err(CrosscapError::InvalidParameter {
            name: "l_closed".into(),
            reason: "requires l_closed > 0.1 for truncated Fock series convergence".into(),
        });
    }
    let coeffs = compute_fock_crosscap_coefficients(max_level);
    let x = (-2.0 * std::f64::consts::PI * l_closed).exp();
    let vac = (std::f64::consts::PI * l_closed / 12.0).exp();
    let mut poly = 0.0_f64;
    let mut xk = 1.0_f64;
    for &c in &coeffs {
        poly += (c as f64) * xk;
        xk *= x;
    }
    let fock_val = vac * poly;
    let eta_val = 1.0 / hatted_eta_mobius_direct_f64(l_closed);
    let rel_diff = (fock_val - eta_val).abs() / eta_val.abs();

    Ok(CrosscapOverlapReport {
        max_level,
        l_closed,
        fock_overlap_value: fock_val,
        closed_eta_value: eta_val,
        rel_diff,
        level_coefficients: coeffs,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fock_space_boundary_crosscap_overlap_matches_eta_hat_and_exact_enumeration() {
        let dp = compute_fock_crosscap_coefficients(12);
        let enum_map = enumerate_fock_states_exact(12);
        for (lvl, &c) in dp.iter().enumerate() {
            assert_eq!(c, *enum_map.get(&lvl).unwrap_or(&0), "mismatch at level {lvl}");
        }
        let rep = verify_fock_crosscap_overlap(1.2, 24).unwrap();
        assert!(rep.rel_diff < 1e-14, "fock overlap rel_diff={}", rep.rel_diff);
    }
}
