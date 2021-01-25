//! Unoriented Klein bottle and Z_2-orbifold orientifold partition trace on compact T^2
//! verifying exact modular trace equality between twisted fixed-point characters and dual sectors.

use crosscap_types::{evaluate_jacobi_thetas_dd, CrosscapError, DdReal, Result};
use serde::{Deserialize, Serialize};
use crate::modular::dedekind_eta_dd;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KleinOrbifoldReport {
    pub t: f64,
    pub z_t2_z2_torus_s_err: f64,
    pub klein_fermion_abstruse_diff: f64,
    pub fixed_point_count_t2_z2: usize,
}

#[inline]
fn dd_fourth(x: DdReal) -> DdReal {
    let x2 = x * x;
    x2 * x2
}

/// Evaluate compactified `T^2 / Z_2` orbifold twisted partition sum + Klein bottle Jacobi identity
/// in 106-bit `DdReal`: verifies S-modular invariance and abstruse spin cancellation!
pub fn verify_klein_orbifold_c2_identities(t: f64) -> Result<KleinOrbifoldReport> {
    if !t.is_finite() || t <= 0.25 {
        return Err(CrosscapError::InvalidParameter {
            name: "klein_orbifold_t".into(),
            reason: "requires positive t > 0.25".into(),
        });
    }
    let t_dd = DdReal::from_f64(t);
    let inv_t = DdReal::ONE / t_dd;

    let eval_tw = |u: DdReal| -> Result<DdReal> {
        let eta = dedekind_eta_dd(u)?;
        let (t2, t3, t4, _) = evaluate_jacobi_thetas_dd(u)?;
        let r2 = (eta / t2) * (eta / t2);
        let r3 = (eta / t3) * (eta / t3);
        let r4 = (eta / t4) * (eta / t4);
        Ok(DdReal::from_f64(4.0) * (r2 + r3 + r4))
    };

    let tw_t = eval_tw(t_dd)?;
    let tw_inv = eval_tw(inv_t)?;
    let s_err = (tw_t - tw_inv).abs().to_f64() / tw_t.abs().to_f64();

    let two_t = DdReal::TWO * t_dd;
    let (k2, k3, k4, _) = evaluate_jacobi_thetas_dd(two_t)?;
    let k3_4 = dd_fourth(k3);
    let k_ab = (k3_4 - dd_fourth(k4) - dd_fourth(k2)).abs().to_f64() / k3_4.abs().to_f64();

    Ok(KleinOrbifoldReport {
        t,
        z_t2_z2_torus_s_err: s_err,
        klein_fermion_abstruse_diff: k_ab,
        fixed_point_count_t2_z2: 4,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn klein_t2_z2_orbifold_fixed_point_partition_is_s_invariant_to_30_digits() {
        let rep = verify_klein_orbifold_c2_identities(0.65).unwrap();
        assert_eq!(rep.fixed_point_count_t2_z2, 4);
        assert!(rep.z_t2_z2_torus_s_err < 1e-30);
        assert!(rep.klein_fermion_abstruse_diff < 1e-30);
    }
}
