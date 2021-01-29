//! Cross-crate mathematical invariant consistency matrix for `crosscap-verify`,
//! checking exact agreement across FEM/spectral/topology/geometry sub-engines.

use crosscap_fem::{
    compare_flat_vs_curved_mobius_mechanics, construct_calderon_dtn_operator,
    solve_mixed_rt0_quotient, solve_nedelec_whitney_cavity, solve_steklov_fem_schur,
};
use crosscap_geometry::{
    evaluate_wunderlich_strip_benchmark, shoot_homotopy_geodesics, trace_flat_billiard,
    verify_meeks_minimal_mobius, EmbeddingProfile, QuotientDomain,
};
use crosscap_spectral::{compare_bessel_images_vs_schwinger, SpectralQuery};
use crosscap_topology::{
    analyze_mod2_intersection_form, build_cech_good_cover_nerve, build_quotient_mesh,
    compute_lower_star_persistence, verify_simplicial_lefschetz_hopf_trace, MeshSpec,
};
use crosscap_types::{BoundaryCondition, RationalMatrix, Result, SurfaceKind, TwistSector};
use crosscap_worldsheet::run_worldsheet_duality_suite;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossValidationMatrixReport {
    pub rational_hilbert_det_ok: bool,
    pub billiard_two_loop_closure_ok: bool,
    pub minimal_mobius_h_zero_ok: bool,
    pub topology_leray_lefschetz_ok: bool,
    pub calderon_steklov_nedelec_ok: bool,
    pub bessel_schwinger_ok: bool,
    pub worldsheet_suite_ok: bool,
    pub all_passed: bool,
}

/// Cross-validate all extended mathematical, topological, FEM, spectral, and worldsheet modules.
pub fn run_cross_validation_matrix() -> Result<CrossValidationMatrixReport> {
    let mut h = RationalMatrix::zeros(3, 3);
    for i in 0..3 {
        for j in 0..3 {
            h.set(
                i,
                j,
                crosscap_types::BigRational::from_i64(1)
                    / crosscap_types::BigRational::from_i64((i + j + 1) as i64),
            );
        }
    }
    let det_ok =
        h.determinant()? == crosscap_types::BigRational::from_i64(1) / crosscap_types::BigRational::from_i64(2160);

    let dom = QuotientDomain::mobius(1.0, 3.0)?;
    let bill = trace_flat_billiard(SurfaceKind::Mobius, 1.0, 3.0, 0.25, 0.1, 0.0, 1.0, 6.0, 16)?;
    let bvp = shoot_homotopy_geodesics(dom, EmbeddingProfile::IntrinsicFlat, [0.25, 0.5], [0.35, 2.4], &[-1, 0, 1])?;
    let wun = evaluate_wunderlich_strip_benchmark(1.8, 0.35, 0.25, 64)?;
    let meeks = verify_meeks_minimal_mobius(0.55, 12, 24)?;
    let darboux = crosscap_geometry::analyze_darboux_bishop_bundle(
        QuotientDomain::mobius(0.8, 2.0 * std::f64::consts::PI)?,
        EmbeddingProfile::TwistedBand {
            major_radius: 1.5,
            half_twists: 1,
        },
        48,
    )?;

    let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 3.0, 4, 8))?;
    let nerve = build_cech_good_cover_nerve(SurfaceKind::Mobius, 1, 5)?;
    let int_f = analyze_mod2_intersection_form(&mob)?;
    let lef = verify_simplicial_lefschetz_hopf_trace(&mob)?;
    let vals: Vec<f64> = mob.vertices.iter().map(|v| (v.sigma - 0.5).abs() + 0.1 * v.tau.sin().abs()).collect();
    let pers = compute_lower_star_persistence(&mob, &vals)?;

    let stek = solve_steklov_fem_schur(SurfaceKind::Mobius, 1.0, 4.0, 8, 20, TwistSector::Untwisted, 6)?;
    let dtn = construct_calderon_dtn_operator(SurfaceKind::Mobius, 1.0, 3.0, 6, 12, TwistSector::Untwisted)?;
    let ned = solve_nedelec_whitney_cavity(&mob, false)?;
    let rt0 = solve_mixed_rt0_quotient(&mob, 1e-6)?;
    let mech = compare_flat_vs_curved_mobius_mechanics(0.8, 2.0 * std::f64::consts::PI, 1.0, 3, 6, 12)?;

    let bes = compare_bessel_images_vs_schwinger(
        SurfaceKind::Mobius,
        1.0,
        2.5,
        BoundaryCondition::Dirichlet,
        TwistSector::Twisted,
        1.5,
        [0.35, 0.7],
        [0.65, 1.5],
    )?;
    let ws = run_worldsheet_duality_suite()?;

    let bill_ok = bill.seam_crossings == 2 && bill.closure_distance < 1e-9 && bvp.shortest_path_length < 1.3;
    let min_ok = meeks.max_abs_mean_curvature < 1e-4 && wun.centerline_period_closure_err < 1e-10 && (darboux.transition_matrix_det + 1.0).abs() < 1e-6;
    let top_ok = nerve.betti_z == [1, 1, 0] && int_f.centerline_self_intersection_mod2 == 1 && lef.matches_expected_lefschetz && pers.infinite_betti_1 == 1;
    let fem_ok = stek.max_relative_error_first_4 < 0.05 && dtn.constant_vector_energy_defect < 1e-10 && ned.matches_homology_kernel && rt0.max_divergence_residual < 1e-7 && mech.compliance_energy_ratio > 0.5;
    let bes_ok = bes.rel_diff < 1e-5;
    let ws_ok = ws.all_verified;

    // Cross-validate newly added geometric, topological, collocation, torsion, and worldsheet invariants
    let knots = crosscap_geometry::mobius_knot_invariants::compute_calugareanu_white_invariants(
        0.4, 2.0 * std::f64::consts::PI * 1.4, 1.4, 1, 96,
    )?;
    let morse = crosscap_topology::morse_smale_strip::run_forman_discrete_morse(SurfaceKind::Mobius, 4, 6)?;
    let cheb = crosscap_fem::spectral_collocation::solve_chebyshev_fourier_collocation(
        SurfaceKind::Mobius, 1.0, 2.5, 14, 6, BoundaryCondition::Dirichlet, TwistSector::Untwisted, 6,
    )?;
    let torsion = crosscap_spectral::ray_singer_torsion::evaluate_ray_singer_torsion(
        1.0, 2.5, BoundaryCondition::Dirichlet,
    )?;
    let ghosts = crosscap_worldsheet::bosonic_ghost_bc::verify_worldsheet_ghost_cancellation(0.85)?;

    let ext_checks_ok = knots.calugareanu_residual < 0.02
        && morse.satisfies_strong_morse_inequalities
        && cheb.max_rel_error_first_6 < 1e-9
        && torsion.cover_product_residual < 1e-11
        && ghosts.bosonic_26d_matter_plus_ghost_rel_err < 1e-29;

    let _ = SpectralQuery {
        kind: SurfaceKind::Mobius,
        width: 1.0,
        length: 2.5,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: TwistSector::Untwisted,
    };

    Ok(CrossValidationMatrixReport {
        rational_hilbert_det_ok: det_ok,
        billiard_two_loop_closure_ok: bill_ok,
        minimal_mobius_h_zero_ok: min_ok,
        topology_leray_lefschetz_ok: top_ok,
        calderon_steklov_nedelec_ok: fem_ok && ext_checks_ok,
        bessel_schwinger_ok: bes_ok,
        worldsheet_suite_ok: ws_ok,
        all_passed: det_ok && bill_ok && min_ok && top_ok && fem_ok && ext_checks_ok && bes_ok && ws_ok,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cross_validation_matrix_verifies_all_extended_engines() {
        let rep = run_cross_validation_matrix().unwrap();
        assert!(rep.all_passed, "{rep:?}");
    }
}
