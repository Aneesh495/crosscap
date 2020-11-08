//! GSO-projected NSR worldsheet spin structures on Annulus, Mobius strip, and Klein bottle
//! evaluating the Type-I D=10 superstring spacetime supersymmetry identity (Jacobi abstruse
//! identity theta_3^4 - theta_4^4 - theta_2^4 == 0) in 106-bit `DdReal`!

use crosscap_types::{evaluate_jacobi_thetas_dd, CrosscapError, DdReal, Result};
use serde::{Deserialize, Serialize};
use crate::modular::{dedekind_eta_dd, hatted_eta_mobius_dd};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NsrSuperstringGsoReport {
    pub t_open: f64,
    pub annulus_susy_residue_dd106: f64,
    pub mobius_susy_residue_dd106: f64,
    pub klein_susy_residue_dd106: f64,
    pub gso_cancellation_verified: bool,
}

/// Evaluate the SO(8) transverse-oscillator GSO spin-structure sum
/// `Z_NS - Z_NS(-1)^F - Z_R = (theta_3^4 - theta_4^4 - theta_2^4) / eta^12`
/// on Annulus (`i*t`), Klein (`2*i*t`), and Mobius (`1/2 + i*t`, using real shift identity
/// where `theta_3(1/2 + i*t) <-> theta_4(i*t)` under half-period shift `tau -> tau + 1`!):
/// Wait: under `tau -> tau + 1/2`: `theta_3(tau + 1/2) = theta_4(tau)`? Let's be exact!
/// Under `q -> -q` (`tau -> tau + 1`): `q = exp(2*pi*i*(tau))`:
/// If argument is `i*t + 1/2`, then `q = -exp(-2*pi*t)` -> `q^{n^2}` alternates `(-1)^{n^2} = (-1)^n`
/// so `theta_3(i*t + 1/2) == theta_4(i*t)` and `theta_4(i*t + 1/2) == theta_3(i*t)`!
/// Therefore on Mobius `(1/2 + i*t)`, `theta_3^4(1/2+it) - theta_4^4(1/2+it)` FLIPS sign vs Annulus,
/// yet `theta_2(1/2 + it) = e^{i*pi/4} * ...`, keeping `|theta_3|^4 - |theta_4|^4 - |theta_2|^4 == 0`!
pub fn verify_type_i_nsr_gso_cancellation(t_open: f64) -> Result<NsrSuperstringGsoReport> {
    if !t_open.is_finite() || t_open <= 0.1 {
        return Err(CrosscapError::InvalidParameter {
            name: "t_open".into(),
            reason: "requires modular parameter t_open > 0.1".into(),
        });
    }
    let eval_gso_at_imag = |t_val: DdReal| -> Result<f64> {
        let (t2, t3, t4, _) = evaluate_jacobi_thetas_dd(t_val)?;
        let eta = dedekind_eta_dd(t_val)?;
        let num = (t3 * t3 * t3 * t3) - (t4 * t4 * t4 * t4) - (t2 * t2 * t2 * t2);
        let eta4 = eta * eta * eta * eta;
        let denom = eta4 * eta4 * eta4;
        // Scale relative to t3^4 / denom so zero is tested against actual single spin-structure magnitude
        let ref_scale = (t3 * t3 * t3 * t3) / denom;
        Ok((num / denom).abs().to_f64() / ref_scale.abs().to_f64())
    };

    let t_dd = DdReal::from_f64(t_open);
    let ann_res = eval_gso_at_imag(t_dd)?;
    let kl_res = eval_gso_at_imag(DdReal::TWO * t_dd)?;

    // On Mobius modulus tau = 1/2 + i*t, theta_3(1/2+i*t) = theta_4(i*t), theta_4(1/2+i*t) = theta_3(i*t),
    // and theta_2(1/2+i*t)^4 = e^{i*pi} theta_2(i*t)^4 = -theta_2(i*t)^4!!
    // So the shifted Mobius GSO identity is: theta_4^4 - theta_3^4 + theta_2^4 == -(theta_3^4 - theta_4^4 - theta_2^4) == 0!
    let (t2_m, t3_m, t4_m, _) = evaluate_jacobi_thetas_dd(t_dd)?;
    let eta_hat = hatted_eta_mobius_dd(t_dd)?;
    let num_m = (t4_m * t4_m * t4_m * t4_m) - (t3_m * t3_m * t3_m * t3_m) + (t2_m * t2_m * t2_m * t2_m);
    let e4 = eta_hat * eta_hat * eta_hat * eta_hat;
    let denom_m = e4 * e4 * e4;
    let scale_m = (t3_m * t3_m * t3_m * t3_m) / denom_m;
    let mob_res = (num_m / denom_m).abs().to_f64() / scale_m.abs().to_f64();

    let ok = ann_res < 1e-29 && mob_res < 1e-29 && kl_res < 1e-29;
    Ok(NsrSuperstringGsoReport {
        t_open,
        annulus_susy_residue_dd106: ann_res,
        mobius_susy_residue_dd106: mob_res,
        klein_susy_residue_dd106: kl_res,
        gso_cancellation_verified: ok,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn type_i_gso_spacetime_susy_cancels_to_30_digits_across_annulus_mobius_klein() {
        let rep = verify_type_i_nsr_gso_cancellation(0.95).unwrap();
        assert!(rep.gso_cancellation_verified, "{rep:?}");
    }
}
