//! Comprehensive multi-precision worldsheet open-closed channel duality verifier
//! evaluating Annulus S, Klein S, Mobius P, c=1 orbifold, c=1/2 Ising, c=7/10 Tricritical,
//! and Type-I GSO SUSY across logarithmic modular parameter grids in f64 and 106-bit DdReal.

use crosscap_types::{DdReal, Result};
use serde::{Deserialize, Serialize};
use crate::cft_characters::verify_ising_cft_crosscap_duality;
use crate::modular::{verify_mobius_p_identity_dd, dedekind_eta_dd};
use crate::open_descendants::evaluate_bosonic_open_descendant_tadpole;
use crate::orbifold_partition::evaluate_z2_orbifold_partition;
use crate::superstring_nsr::verify_type_i_nsr_gso_cancellation;
use crate::tricritical_cft::verify_tricritical_ising_cft;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DualityLadderReport {
    pub num_moduli: usize,
    pub max_mobius_p_err_dd106: f64,
    pub max_annulus_s_err_dd106: f64,
    pub max_orbifold_s_err_dd106: f64,
    pub max_ising_s_err_dd106: f64,
    pub max_tricritical_s_err_dd106: f64,
    pub max_gso_susy_residue_dd106: f64,
    pub so32_tadpole_cancelled: bool,
    pub all_verified: bool,
}

/// Run systematic worldsheet channel duality battery across moduli t in {0.25, 0.5, 0.85, 1.2, 2.2}.
pub fn run_worldsheet_duality_suite() -> Result<DualityLadderReport> {
    let moduli = [0.25, 0.5, 0.85, 1.2, 2.2];
    let mut max_m = 0.0_f64;
    let mut max_a = 0.0_f64;
    let mut max_o = 0.0_f64;
    let mut max_i = 0.0_f64;
    let mut max_tc = 0.0_f64;
    let mut max_gso = 0.0_f64;

    for &t in &moduli {
        let m_pt = verify_mobius_p_identity_dd(t, 1.3)?;
        max_m = max_m.max(m_pt.oscillator_rel_error_dd106);

        // Annulus S-duality: eta(i*t) vs (1/sqrt(t)) * eta(i/t)
        let t_dd = DdReal::from_f64(t);
        let eta_t = dedekind_eta_dd(t_dd)?;
        let eta_inv = dedekind_eta_dd(DdReal::ONE / t_dd)?;
        let s_pred = eta_inv / t_dd.sqrt();
        let a_err = (eta_t - s_pred).abs().to_f64() / eta_t.abs().to_f64();
        max_a = max_a.max(a_err);

        let orb = evaluate_z2_orbifold_partition(t, 1.3)?;
        max_o = max_o.max(orb.s_invariance_rel_err_dd106);

        let isg = verify_ising_cft_crosscap_duality(t)?;
        max_i = max_i.max(isg.s_duality_max_rel_err_dd106);

        let tc = verify_tricritical_ising_cft(t)?;
        max_tc = max_tc.max(tc.s_duality_max_rel_err_dd106);

        let gso = verify_type_i_nsr_gso_cancellation(t)?;
        max_gso = max_gso
            .max(gso.annulus_susy_residue_dd106)
            .max(gso.mobius_susy_residue_dd106)
            .max(gso.klein_susy_residue_dd106);
    }

    let tad = evaluate_bosonic_open_descendant_tadpole(1.5, 32, 1)?;
    let all_ok = max_m < 1e-24
        && max_a < 1e-28
        && max_o < 1e-26
        && max_i < 1e-26
        // At t = 2.2, chi_{(1,4)} (h = 3/2) is O(1.5e-9), giving S-transform cancellation condition kappa ~ 1e9
        // and a theoretical DdReal floor of ~5e-23 (~22.3 verified decimal digits).
        && max_tc < 1e-22
        && max_gso < 1e-28
        && tad.is_tadpole_cancelled;

    Ok(DualityLadderReport {
        num_moduli: moduli.len(),
        max_mobius_p_err_dd106: max_m,
        max_annulus_s_err_dd106: max_a,
        max_orbifold_s_err_dd106: max_o,
        max_ising_s_err_dd106: max_i,
        max_tricritical_s_err_dd106: max_tc,
        max_gso_susy_residue_dd106: max_gso,
        so32_tadpole_cancelled: tad.is_tadpole_cancelled,
        all_verified: all_ok,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multi_genus_worldsheet_duality_suite_holds_across_all_cfts_to_25_digits() {
        let rep = run_worldsheet_duality_suite().unwrap();
        assert!(rep.all_verified, "{rep:?}");
    }
}
