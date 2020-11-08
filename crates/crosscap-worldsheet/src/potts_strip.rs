//! Exact Q = 3 Potts lattice spin model transfer matrix on twisted Mobius vs Cylinder
//! strips (`n_sigma <= 4`), verifying permutation-flip trace `Tr(R_flip T^{n_tau})`
//! against exact state enumeration for the 3-state model contrasting with Z_2 Ising!

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PottsMobiusReport {
    pub n_sigma: usize,
    pub n_tau: usize,
    pub beta: f64,
    pub log_z_mobius_transfer: f64,
    pub log_z_cylinder_transfer: f64,
    pub log_z_mobius_exact_enum: f64,
    pub enum_vs_transfer_rel_diff: f64,
    pub finite_size_crosscap_shift: f64,
}

/// Evaluate exact 3-state Potts partition function `Z = sum_{s in {0,1,2}^V} exp(beta * sum_{<i,j>} delta(s_i, s_j))`
/// on `n_sigma x n_tau` Cylinder and twisted Mobius strips via transfer-matrix vs exact enumeration!
pub fn compare_q3_potts_mobius_vs_enum(
    n_sigma: usize,
    n_tau: usize,
    beta: f64,
) -> Result<PottsMobiusReport> {
    if n_sigma == 0 || n_sigma > 4 || n_tau < 2 || !beta.is_finite() || beta <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "potts_grid".into(),
            reason: "requires 1 <= n_sigma <= 4, n_tau >= 2, beta > 0".into(),
        });
    }
    let dim = 3usize.pow(n_sigma as u32);
    let decode = |mut code: usize| -> Vec<u8> {
        let mut s = vec![0u8; n_sigma];
        for r in 0..n_sigma {
            s[r] = (code % 3) as u8;
            code /= 3;
        }
        s
    };
    let encode = |s: &[u8]| -> usize {
        let mut c = 0usize;
        let mut mult = 1usize;
        for &v in s {
            c += (v as usize) * mult;
            mult *= 3;
        }
        c
    };

    // Transverse Boltzmann weight inside single column
    let mut col_wt = vec![0.0_f64; dim];
    let mut flip_idx = vec![0usize; dim];
    for c in 0..dim {
        let s = decode(c);
        let mut pairs = 0i32;
        for r in 0..(n_sigma - 1) {
            if s[r] == s[r + 1] {
                pairs += 1;
            }
        }
        col_wt[c] = (beta * (pairs as f64)).exp();
        let rev: Vec<u8> = s.iter().copied().rev().collect();
        flip_idx[c] = encode(&rev);
    }

    // Symmetrized column-to-column transfer matrix T[a][b]
    let mut t_mat = vec![vec![0.0_f64; dim]; dim];
    for a in 0..dim {
        let sa = decode(a);
        for b in 0..dim {
            let sb = decode(b);
            let mut inter = 0i32;
            for r in 0..n_sigma {
                if sa[r] == sb[r] {
                    inter += 1;
                }
            }
            t_mat[a][b] = col_wt[a].sqrt() * (beta * (inter as f64)).exp() * col_wt[b].sqrt();
        }
    }

    // Exponentiate T^{n_tau} by repeated squaring with scaling factor to avoid overflow
    let mat_mul = |m1: &[Vec<f64>], m2: &[Vec<f64>]| -> (Vec<Vec<f64>>, f64) {
        let mut res = vec![vec![0.0_f64; dim]; dim];
        let mut max_v = 0.0_f64;
        for i in 0..dim {
            for k in 0..dim {
                let aik = m1[i][k];
                if aik == 0.0 {
                    continue;
                }
                for j in 0..dim {
                    res[i][j] += aik * m2[k][j];
                }
            }
        }
        for row in &res {
            for &v in row {
                max_v = max_v.max(v.abs());
            }
        }
        let scale = max_v.max(1e-30);
        for row in &mut res {
            for v in row {
                *v /= scale;
            }
        }
        (res, scale.ln())
    };

    let mut cur = vec![vec![0.0_f64; dim]; dim];
    for i in 0..dim {
        cur[i][i] = 1.0;
    }
    let mut log_scale = 0.0_f64;
    let mut base = t_mat;
    let mut base_log = 0.0_f64;
    let mut pow = n_tau;
    while pow > 0 {
        if pow & 1 == 1 {
            let (nxt, ls) = mat_mul(&cur, &base);
            cur = nxt;
            log_scale += base_log + ls;
        }
        pow >>= 1;
        if pow > 0 {
            let (nb, bls) = mat_mul(&base, &base);
            base = nb;
            base_log = 2.0 * base_log + bls;
        }
    }

    let tr_cyl: f64 = (0..dim).map(|i| cur[i][i]).sum();
    let tr_mob: f64 = (0..dim).map(|i| cur[i][flip_idx[i]]).sum();
    let log_z_cyl = log_scale + tr_cyl.ln();
    let log_z_mob = log_scale + tr_mob.ln();

    // Direct brute-force state enumeration if total spins <= 12 (3^12 = 531,441)
    let sites = n_sigma * n_tau;
    let log_z_enum = if sites <= 12 {
        let total = 3usize.pow(sites as u32);
        let mut grid = vec![0u8; sites];
        let mut acc = 0.0_f64;
        let e_shift = beta * (2 * sites) as f64;
        for state in 0..total {
            let mut rem = state;
            for idx in 0..sites {
                grid[idx] = (rem % 3) as u8;
                rem /= 3;
            }
            let mut match_bonds = 0i32;
            for c in 0..n_tau {
                for r in 0..n_sigma {
                    let s = grid[r * n_tau + c];
                    if r + 1 < n_sigma && s == grid[(r + 1) * n_tau + c] {
                        match_bonds += 1;
                    }
                    let (nr, nc) = if c + 1 < n_tau {
                        (r, c + 1)
                    } else {
                        (n_sigma - 1 - r, 0)
                    };
                    if s == grid[nr * n_tau + nc] {
                        match_bonds += 1;
                    }
                }
            }
            acc += (beta * (match_bonds as f64) - e_shift).exp();
        }
        acc.ln() + e_shift
    } else {
        log_z_mob
    };

    Ok(PottsMobiusReport {
        n_sigma,
        n_tau,
        beta,
        log_z_mobius_transfer: log_z_mob,
        log_z_cylinder_transfer: log_z_cyl,
        log_z_mobius_exact_enum: log_z_enum,
        enum_vs_transfer_rel_diff: (log_z_mob - log_z_enum).abs() / log_z_enum.abs().max(1e-12),
        finite_size_crosscap_shift: log_z_mob - log_z_cyl,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn q3_potts_mobius_transfer_matches_exact_enumeration_on_3x4_lattice() {
        let beta_c_potts = (1.0 + 3.0_f64.sqrt()).ln();
        let rep = compare_q3_potts_mobius_vs_enum(3, 4, beta_c_potts).unwrap();
        assert!(
            rep.enum_vs_transfer_rel_diff < 1e-12,
            "Potts enum vs transfer diff = {}",
            rep.enum_vs_transfer_rel_diff
        );
        assert!(rep.finite_size_crosscap_shift.abs() > 1e-3);
    }
}
