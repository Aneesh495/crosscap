//! Rigorous IEEE-754 outward-rounded Interval64 enclosure checks and high-precision
//! BigFloat differential audit routines for the independent crosscap-verify binary.

use crosscap_spectral::{
    analyze_krein_spectral_shift, check_universal_eigenvalue_bounds, compare_heat_cutoff_vs_zeta,
    evaluate_mobius_spectral_flow, evaluate_spectral_propagator_equivariance,
    extract_heat_invariants,
};
use crosscap_topology::{
    analyze_covering_tower, analyze_pin_structures, analyze_rank2_cellular_sheaf,
    build_quotient_mesh, MeshSpec,
};
use crosscap_types::{BigFloat, BoundaryCondition, Interval64, Result, SurfaceKind, TwistSector};
use crosscap_worldsheet::{
    compare_q3_potts_mobius_vs_enum, verify_ising_cft_crosscap_duality,
    verify_majorana_c_half_casimir_scaling, verify_tricritical_ising_cft,
    verify_type_i_nsr_gso_cancellation,
};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CertifiedAuditReport {
    pub bigfloat_pi_err_f64: f64,
    pub enclosure_width_lam0: f64,
    pub ppw_satisfied: bool,
    pub krein_bracketing_ok: bool,
    pub heat_a0_rel_err: f64,
    pub seam_propagator_equivariance_err: f64,
    pub tricritical_cft_s_err: f64,
    pub nsr_gso_susy_verified: bool,
    pub klein_pin_count: usize,
    pub all_passed: bool,
}

/// Independently audit spectral enclosures, BigFloat constants, Krein bracketing,
/// Pin/sheaf invariants, and CFT/GSO cancellations across modules.
pub fn run_certified_enclosure_audit() -> Result<CertifiedAuditReport> {
    let pi_bf = BigFloat::pi(180);
    let pi_err = (pi_bf.to_f64() - std::f64::consts::PI).abs();
    let pi_iv = Interval64::pi();
    assert!(pi_iv.contains(pi_bf.to_f64()));

    let bounds = check_universal_eigenvalue_bounds(
        SurfaceKind::Mobius,
        1.0,
        2.5,
        TwistSector::Untwisted,
    )?;
    let krein = analyze_krein_spectral_shift(
        SurfaceKind::Mobius,
        1.0,
        3.0,
        TwistSector::Untwisted,
        500.0,
        12,
    )?;
    let inv = extract_heat_invariants(crosscap_spectral::SpectralQuery {
        kind: SurfaceKind::Mobius,
        width: 1.0,
        length: 2.5,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: TwistSector::Untwisted,
    })?;
    let flow = evaluate_mobius_spectral_flow(1.0, 3.0, BoundaryCondition::Dirichlet, 8)?;
    let cut = compare_heat_cutoff_vs_zeta(
        SurfaceKind::Mobius,
        1.0,
        2.0,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
        0.5,
        &[1e-2, 2.5e-3, 5e-4],
    )?;
    let prop = evaluate_spectral_propagator_equivariance(
        SurfaceKind::Mobius,
        1.0,
        2.5,
        BoundaryCondition::Dirichlet,
        TwistSector::Twisted,
        1.0,
        [0.3, 0.7],
        [0.7, 1.8],
    )?;

    let tri = verify_tricritical_ising_cft(0.85)?;
    let nsr = verify_type_i_nsr_gso_cancellation(0.95)?;
    let ising_cft = verify_ising_cft_crosscap_duality(0.85)?;
    let maj = verify_majorana_c_half_casimir_scaling(64)?;
    let potts = compare_q3_potts_mobius_vs_enum(3, 4, (1.0 + 3.0_f64.sqrt()).ln())?;

    let kl = build_quotient_mesh(MeshSpec::klein(1.0, 2.5, 4, 6))?;
    let pin = analyze_pin_structures(&kl)?;
    let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 3, 4))?;
    let sheaf = analyze_rank2_cellular_sheaf(&mob, true, 0.0)?;
    let tower = analyze_covering_tower(SurfaceKind::Mobius, 1.0, 2.0, 3, 4, 4)?;

    let ok = pi_err < 1e-15
        && bounds.ppw_bound_satisfied
        && bounds.lowest_mode_interval.contains(bounds.lambda_0)
        && krein.dirichlet_interleaves_neumann
        && inv.a0_rel_error < 1e-9
        && flow.endpoint_periodicity_diff < 1e-12
        && cut.extrapolation_diff_from_zeta < 0.05
        && prop.seam_equivariance_error < 1e-12
        && tri.s_duality_max_rel_err_dd106 < 1e-25
        && nsr.gso_cancellation_verified
        && ising_cft.klein_tadpole_matches_cardy
        && maj.rel_error < 1e-3
        && potts.enum_vs_transfer_rel_diff < 1e-12
        && pin.num_pin_minus_structures == 4
        && sheaf.num_global_sections_dim_h0 == 1
        && tower.parity_alternates_orientability;

    Ok(CertifiedAuditReport {
        bigfloat_pi_err_f64: pi_err,
        enclosure_width_lam0: bounds.lowest_mode_interval.width(),
        ppw_satisfied: bounds.ppw_bound_satisfied,
        krein_bracketing_ok: krein.dirichlet_interleaves_neumann,
        heat_a0_rel_err: inv.a0_rel_error,
        seam_propagator_equivariance_err: prop.seam_equivariance_error,
        tricritical_cft_s_err: tri.s_duality_max_rel_err_dd106,
        nsr_gso_susy_verified: nsr.gso_cancellation_verified,
        klein_pin_count: pin.num_pin_minus_structures,
        all_passed: ok,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn certified_enclosure_and_cft_audits_all_pass() {
        let rep = run_certified_enclosure_audit().unwrap();
        assert!(rep.all_passed, "{rep:?}");
    }
}
