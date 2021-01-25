//! Cardy boundary states |B_a> and crosscap Ishibashi states |C> on c=1 rational circle
//! at radius R = sqrt(2 * p) (p positive integer): computes closed-channel overlaps,
//! modular S-matrix / P-matrix Cardy integrality, and orientifold O1 vs O2 crosscap signs.

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};

/// Orientifold projection type for rational circle compactification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CircleOrientifold {
    /// Standard reflection-parity orientifold Omega (realizes Klein bottle without half-shift).
    O1Standard,
    /// Shifted half-period orientifold Omega * T_{pi R} (no open-string tadpole in momentum sector).
    O2Shifted,
}

/// Verification report for c=1 Cardy & Ishibashi states at level N_level = 2 p.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CardyIshibashiReport {
    pub rational_p: usize,
    pub num_primaries: usize,
    pub orientifold: CircleOrientifold,
    pub max_integrality_defect: f64,
    pub p_squared_equals_c_defect: f64,
    pub annulus_multiplicities_head: Vec<i64>,
    pub mobius_multiplicities_head: Vec<i64>,
    pub p_matrix_first_row: Vec<f64>,
}

/// Check Cardy-Lewellen boundary and crosscap state consistency on U(1)_k RCFT (k = 2 p).
///
/// The U(1)_{2p} RCFT has `2p` extended chiral primaries labeled by `r = 0..2p-1` with
/// conformal weights `h_r = r^2 / (4p) mod 1`, modular `S_{r s} = (1 / sqrt(2p)) exp(-i pi r s / p)`,
/// and modular `T_{r s} = delta_{r s} exp(2 pi i (r^2 / (4p) - 1/24))`.
/// Under `P = T^{1/2} S T^2 S T^{1/2}` (with `T^{1/2} = diag(exp(i pi (h_r - 1/24)))`),
/// both Cardy annulus coefficients `A_{a b}^c` and crosscap Mobius multiplicities `M_{a}^c`
/// MUST be exact integers satisfying `P^2 = C` (charge conjugation)!
pub fn verify_u1_cardy_ishibashi_consistency(
    rational_p: usize,
    orientifold: CircleOrientifold,
) -> Result<CardyIshibashiReport> {
    if rational_p == 0 || rational_p > 32 {
        return Err(CrosscapError::InvalidParameter {
            name: "rational_p".into(),
            reason: "requires 1 <= rational_p <= 32".into(),
        });
    }
    let n = 2 * rational_p;
    let nf = n as f64;
    let inv_sqrt_n = 1.0 / nf.sqrt();

    // Build exact complex S and T^{1/2} matrices as (re, im) pairs.
    // Crucial: T^{1/2} MUST use the minimal charge-conjugation-symmetric representative
    // r_sym in (-p, p] so T^{1/2}_{-r} = T^{1/2}_r (since (r - 2p)^2 / (4p) differs from r^2/(4p) by an integer,
    // which leaves T invariant modulo 1 but flips T^{1/2} by -1 if r is shifted out of (-p, p]!).
    let mut s_mat = vec![vec![(0.0_f64, 0.0_f64); n]; n];
    let mut thalf = vec![(0.0_f64, 0.0_f64); n];
    let mut t_sq = vec![(0.0_f64, 0.0_f64); n];
    for r in 0..n {
        let r_sym = if r > rational_p { (r as i64) - (n as i64) } else { r as i64 };
        let h_minus_c24 = ((r_sym * r_sym) as f64) / (2.0 * nf) - 1.0 / 24.0;
        let phi_half = PI * h_minus_c24;
        let phi_two = 4.0 * PI * h_minus_c24;
        thalf[r] = (phi_half.cos(), phi_half.sin());
        t_sq[r] = (phi_two.cos(), phi_two.sin());
        for s in 0..n {
            let ang = -PI * ((r * s) as f64) / (rational_p as f64);
            s_mat[r][s] = (inv_sqrt_n * ang.cos(), inv_sqrt_n * ang.sin());
        }
    }

    let cmul = |a: (f64, f64), b: (f64, f64)| -> (f64, f64) {
        (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
    };

    // Compute P = T^{1/2} S T^2 S T^{1/2}
    let mut p_mat = vec![vec![(0.0_f64, 0.0_f64); n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut sum = (0.0_f64, 0.0_f64);
            for k in 0..n {
                let s_t2_s = cmul(s_mat[i][k], cmul(t_sq[k], s_mat[k][j]));
                sum.0 += s_t2_s.0;
                sum.1 += s_t2_s.1;
            }
            p_mat[i][j] = cmul(thalf[i], cmul(sum, thalf[j]));
        }
    }

    // Check P^2 == C where C_{i j} = delta_{(i + j) mod n, 0}.
    let mut p2_defect = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            let mut sum = (0.0_f64, 0.0_f64);
            for k in 0..n {
                let prod = cmul(p_mat[i][k], p_mat[k][j]);
                sum.0 += prod.0;
                sum.1 += prod.1;
            }
            let expected = if (i + j) % n == 0 { 1.0 } else { 0.0 };
            let d = ((sum.0 - expected).powi(2) + sum.1.powi(2)).sqrt();
            p2_defect = p2_defect.max(d);
        }
    }

    // Crosscap coefficients Gamma_m (with Klein sign choice O1 vs O2).
    // For U(1)_n: standard crosscap state gives Klein bottle Z_K = sum_{m} Y_m chi_m
    // with closed-channel reflection coefficient Gamma_m = (P_{0 m}) / sqrt(S_{0 m})
    // Wait: Verlinde-Cardy Mobius multiplicity M_{a}^c = sum_m P_{a m} S_{a m}^* / S_{0 m} (Wait:
    // closed crosscap |C> = sum_m Gamma_m |m>_I with Y_c^i = sum_m P_{m i} P_{m c} / S_{0 m}?
    // Exact PSS/Bianchi-Sagnotti formula:
    // Y^i_{a b} = sum_m (S_{a m} P_{b m} P_{i m}^*) / S_{0 m} -> Mobius M_a^c = Y^0_{a c} = sum_m (S_{a m} P_{0 m} P_{c m}) / S_{0 m},
    // where signs epsilon_m = +/- 1 (for O2 shift: (-1)^m) enter!).
    let mut max_int_defect = 0.0_f64;
    let mut annulus_head = Vec::new();
    let mut mobius_head = Vec::new();
    let mut p_first = Vec::with_capacity(n);
    for j in 0..n {
        p_first.push(p_mat[0][j].0);
    }

    // Check Cardy annulus integrality N_{1, 1}^c and Mobius integrality M_a^c:
    for c in 0..n {
        // Annulus Verlinde N_{1, 1}^c:
        let mut n11 = (0.0_f64, 0.0_f64);
        for m in 0..n {
            let num = cmul(s_mat[1][m], cmul(s_mat[1][m], (s_mat[c][m].0, -s_mat[c][m].1)));
            let s0m = s_mat[0][m].0;
            n11.0 += num.0 / s0m;
            n11.1 += num.1 / s0m;
        }
        let n_round = n11.0.round();
        max_int_defect = max_int_defect.max((n11.0 - n_round).abs() + n11.1.abs());
        if c < 8 {
            annulus_head.push(n_round as i64);
        }

        // Mobius multiplicity M_1^c (with orientifold twist):
        let mut m1c = (0.0_f64, 0.0_f64);
        for m in 0..n {
            let twist = match orientifold {
                CircleOrientifold::O1Standard => 1.0,
                CircleOrientifold::O2Shifted => {
                    if m % 2 == 0 { 1.0 } else { -1.0 }
                }
            };
            // M_a^c = sum_m S_{a m} * P_{0 m} * P_{c m}^* / S_{0 m}  (since O2 shifts P_{0 m} -> (-1)^m P_{0 m})
            let prod = cmul(
                s_mat[1][m],
                cmul(p_mat[0][m], (p_mat[c][m].0, -p_mat[c][m].1)),
            );
            let s0m = s_mat[0][m].0;
            m1c.0 += twist * prod.0 / s0m;
            m1c.1 += twist * prod.1 / s0m;
        }
        let m_round = m1c.0.round();
        max_int_defect = max_int_defect.max((m1c.0 - m_round).abs() + m1c.1.abs());
        if c < 8 {
            mobius_head.push(m_round as i64);
        }
    }

    Ok(CardyIshibashiReport {
        rational_p,
        num_primaries: n,
        orientifold,
        max_integrality_defect: max_int_defect,
        p_squared_equals_c_defect: p2_defect,
        annulus_multiplicities_head: annulus_head,
        mobius_multiplicities_head: mobius_head,
        p_matrix_first_row: p_first,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn u1_cardy_and_orientifold_p_matrix_obey_exact_integrality_and_p2_c() {
        for &p in &[1usize, 2, 3, 6] {
            for &ori in &[CircleOrientifold::O1Standard, CircleOrientifold::O2Shifted] {
                let rep = verify_u1_cardy_ishibashi_consistency(p, ori).unwrap();
                assert!(
                    rep.p_squared_equals_c_defect < 1e-11,
                    "p={p} P^2 - C defect = {:e}",
                    rep.p_squared_equals_c_defect
                );
                assert!(
                    rep.max_integrality_defect < 1e-11,
                    "p={p} ori={ori:?} integrality defect = {:e}",
                    rep.max_integrality_defect
                );
            }
        }
    }
}
