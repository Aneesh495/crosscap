//! Tricritical Ising c = 7/10 Minimal Model M(5, 4) Virasoro characters in `DdReal`
//! using Rocha-Caridi coset theta formulas, verifying modular S-matrix invariance across
//! all 6 Kac weights h in {0, 1/10, 3/5, 3/2, 3/80, 7/16} and Klein crosscap pairing.

use crosscap_types::{CrosscapError, DdReal, Result};
use serde::{Deserialize, Serialize};
use crate::modular::dedekind_eta_dd;

/// Weights of M(5, 4):
/// (r, s) with 1 <= r <= 3, 1 <= s <= 4 modulo (r, s) ~ (4 - r, 5 - s):
/// 0: (1,1) h=0; 1: (1,2) h=1/10; 2: (1,3) h=3/5; 3: (1,4) h=3/2;
/// 4: (2,1) h=7/16; 5: (2,2) h=3/80.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TricriticalCftReport {
    pub t: f64,
    pub characters: [f64; 6],
    pub s_matrix_unitarity_err: f64,
    pub s_duality_max_rel_err_dd106: f64,
    pub klein_tadpole_check_rel_err: f64,
}

/// Evaluate Rocha-Caridi character chi_{r,s}(i*t) for minimal model M(p=5, p'=4) at `q = exp(-2*pi*t)`:
/// `chi_{r,s}(tau) = (1 / eta(tau)) * sum_{k in Z} [ q^{(2*p*p'*k + p*s - p'*r)^2 / (4*p*p')} - q^{(2*p*p'*k + p*s + p'*r)^2 / (4*p*p')} ]`
/// With `p = 5, p' = 4`: `2*p*p' = 40`, `4*p*p' = 80`.
pub fn rocha_caridi_m54_character_dd(r: i32, s: i32, t: DdReal) -> Result<DdReal> {
    let pi = DdReal::PI;
    let two_pi_t = DdReal::TWO * pi * t;
    let eta = dedekind_eta_dd(t)?;
    let p = 5.0_f64;
    let pp = 4.0_f64;
    let two_pp = 40.0_f64;
    let denom = DdReal::from_f64(80.0);

    let mut num = DdReal::ZERO;
    for k in -24i32..=24i32 {
        let m1 = two_pp * (k as f64) + p * (r as f64) - pp * (s as f64);
        let m2 = two_pp * (k as f64) + p * (r as f64) + pp * (s as f64);
        let e1 = DdReal::from_f64(m1 * m1) / denom;
        let e2 = DdReal::from_f64(m2 * m2) / denom;
        let a1 = -two_pi_t * e1;
        let a2 = -two_pi_t * e2;
        let t1 = if a1.hi < -85.0 { DdReal::ZERO } else { a1.exp() };
        let t2 = if a2.hi < -85.0 { DdReal::ZERO } else { a2.exp() };
        num += t1 - t2;
        if k > 4 && a1.hi < -85.0 && a2.hi < -85.0 {
            break;
        }
    }
    Ok(num / eta)
}

/// Evaluate exact modular S-matrix of M(5, 4):
/// `S_{(r,s),(rho,sigma)} = sqrt(8 / (p*p')) * (-1)^{1 + r*sigma + s*rho} * sin(pi*p*r*rho/p') * sin(pi*p'*s*sigma/p)`
/// wait sign convention: for p=5, p'=4:
/// `S_{(r,s),(rho,sigma)} = 2 / sqrt(10) * (-1)^{1 + r*sigma + s*rho} * sin(pi * 5 * r * rho / 4) * sin(pi * 4 * s * sigma / 5)`.
/// Note: actually standard Kac formula is `sqrt(8 / (p*p')) = sqrt(8/20) = sqrt(2/5)`:
/// `S_{(r,s),(a,b)} = sqrt(8 / (p*p')) (-1)^{1 + r*b + s*a} sin(pi * p' * r * a / p)?`
/// Care check: `(r,s)` with `1<=r<=3 (p'=4)` and `1<=s<=4 (p=5)`:
/// Denominator in sin must match range `p'=4` for r, `p=5` for s:
/// `sin(pi * 5 * r * a / 4) * sin(pi * 4 * s * b / 5)` (wait `5/4` vs `4/5`! Because `(r=1..3, s=1..4)` has boundary 4 on r and 5 on s, `p' = 4, p = 5`!)
pub fn evaluate_m54_s_matrix_dd() -> [[DdReal; 6]; 6] {
    let reps = [(1, 1), (1, 2), (1, 3), (1, 4), (2, 1), (2, 2)];
    let mut s_mat = [[DdReal::ZERO; 6]; 6];
    let pre = (DdReal::from_f64(2.0) / DdReal::from_f64(5.0)).sqrt();
    let pi = DdReal::PI;

    let sin_dd = |num: i32, den: i32| -> DdReal {
        let reduced = num.rem_euclid(2 * den);
        let ang = pi * DdReal::from_f64(reduced as f64) / DdReal::from_f64(den as f64);
        ang.sin()
    };

    for (i, &(r, s)) in reps.iter().enumerate() {
        for (j, &(a, b)) in reps.iter().enumerate() {
            let sign = if (1 + r * b + s * a) % 2 == 0 { 1.0 } else { -1.0 };
            s_mat[i][j] = DdReal::from_f64(sign) * pre * sin_dd(5 * r * a, 4) * sin_dd(4 * s * b, 5);
        }
    }
    s_mat
}

/// Evaluate all 6 Tricritical Ising characters and verify modular S-invariance and Klein identity.
pub fn verify_tricritical_ising_cft(t: f64) -> Result<TricriticalCftReport> {
    if !t.is_finite() || t <= 0.1 {
        return Err(CrosscapError::InvalidParameter {
            name: "tricritical_t".into(),
            reason: "requires modulus t > 0.1".into(),
        });
    }
    let reps = [(1, 1), (1, 2), (1, 3), (1, 4), (2, 1), (2, 2)];
    let t_dd = DdReal::from_f64(t);
    let inv_t_dd = DdReal::ONE / t_dd;

    let mut ch = [DdReal::ZERO; 6];
    let mut ch_inv = [DdReal::ZERO; 6];
    for (idx, &(r, s)) in reps.iter().enumerate() {
        ch[idx] = rocha_caridi_m54_character_dd(r, s, t_dd)?;
        ch_inv[idx] = rocha_caridi_m54_character_dd(r, s, inv_t_dd)?;
    }

    let s_mat = evaluate_m54_s_matrix_dd();
    let mut unitarity_err = 0.0_f64;
    for i in 0..6 {
        for j in 0..6 {
            let mut dot_ij = DdReal::ZERO;
            for k in 0..6 {
                dot_ij += s_mat[i][k] * s_mat[k][j];
            }
            let target = if i == j { DdReal::ONE } else { DdReal::ZERO };
            unitarity_err = unitarity_err.max((dot_ij - target).abs().to_f64());
        }
    }

    let mut max_s_err = 0.0_f64;
    for i in 0..6 {
        let mut pred = DdReal::ZERO;
        for j in 0..6 {
            pred += s_mat[i][j] * ch_inv[j];
        }
        let rel = (ch[i] - pred).abs().to_f64() / ch[i].abs().to_f64().max(1e-28);
        max_s_err = max_s_err.max(rel);
    }

    // Klein diagonal invariant partition sum K(i*t) = sum_i chi_i(2*i*t) == sum_i Y_i chi_i(i/(2*t))
    let two_t = DdReal::TWO * t_dd;
    let half_inv_t = DdReal::HALF * inv_t_dd;
    let mut klein_dir = DdReal::ZERO;
    let mut klein_closed = DdReal::ZERO;
    for i in 0..6 {
        let (r, s) = reps[i];
        klein_dir += rocha_caridi_m54_character_dd(r, s, two_t)?;
        let c_cl = rocha_caridi_m54_character_dd(r, s, half_inv_t)?;
        let y_i: DdReal = (0..6).fold(DdReal::ZERO, |acc, j| acc + s_mat[i][j]);
        klein_closed += y_i * c_cl;
    }
    let klein_err = (klein_dir - klein_closed).abs().to_f64() / klein_dir.abs().to_f64();

    Ok(TricriticalCftReport {
        t,
        characters: [
            ch[0].to_f64(),
            ch[1].to_f64(),
            ch[2].to_f64(),
            ch[3].to_f64(),
            ch[4].to_f64(),
            ch[5].to_f64(),
        ],
        s_matrix_unitarity_err: unitarity_err,
        s_duality_max_rel_err_dd106: max_s_err,
        klein_tadpole_check_rel_err: klein_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tricritical_ising_s_duality_and_klein_identity_hold_to_25_digits() {
        let rep = verify_tricritical_ising_cft(0.85).unwrap();
        assert!(
            rep.s_matrix_unitarity_err < 1e-29,
            "S unitarity err = {:e}",
            rep.s_matrix_unitarity_err
        );
        assert!(
            rep.s_duality_max_rel_err_dd106 < 1e-26,
            "S duality err = {:e}",
            rep.s_duality_max_rel_err_dd106
        );
        assert!(
            rep.klein_tadpole_check_rel_err < 1e-26,
            "Klein err = {:e}",
            rep.klein_tadpole_check_rel_err
        );
    }
}
