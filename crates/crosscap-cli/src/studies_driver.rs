//! Extended empirical research study artifact generator (`crosscap studies --out ...`)
//! producing source-bound JSON datasets across geometry, algebraic topology, FEM, spectral
//! asymptotics, and worldsheet CFT/Ising models for the 12 thesis/study documents.

use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use crosscap_fem::{
    compare_flat_vs_curved_mobius_mechanics, compute_chebyshev_dos,
    evaluate_eigenmode_residual_indicator, run_crank_nicolson_heat, run_newmark_wave,
    solve_amg_vcycle, solve_hodge_1_laplacian, solve_mixed_rt0_quotient,
    solve_nedelec_whitney_cavity, solve_steklov_fem_schur, verify_helmholtz_reciprocity,
    verify_p2_fourth_order_convergence, FemAssemblyConfig,
};
use crosscap_geometry::{
    evaluate_wunderlich_strip_benchmark, run_extrinsic_smoothing_flow, shoot_homotopy_geodesics,
    sweep_radius_deformation, trace_flat_billiard, verify_meeks_minimal_mobius,
    verify_stokes_and_seam_pullback, EmbeddingProfile, Form1, QuotientDomain,
};
use crosscap_spectral::{
    analyze_krein_spectral_shift, check_universal_eigenvalue_bounds,
    compare_heat_cutoff_vs_zeta, compute_local_heat_profile, enumerate_robin_spectrum,
    evaluate_mobius_spectral_flow, evaluate_spectral_propagator_equivariance,
    extract_heat_invariants, sweep_casimir_aspect_ratios, verify_periodic_orbit_trace_formula,
    SpectralQuery,
};
use crosscap_topology::{
    analyze_covering_tower, analyze_mod2_intersection_form, analyze_pin_structures,
    analyze_rank2_cellular_sheaf, build_barycentric_dual, build_cech_good_cover_nerve,
    build_quotient_mesh, compute_lower_star_persistence, compute_stiefel_whitney_w1,
    compute_twisted_homology, MeshSpec,
};
use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use crosscap_worldsheet::{
    compare_q3_potts_mobius_vs_enum, evaluate_bosonic_open_descendant_tadpole,
    evaluate_rp2_vertex_correlator, evaluate_z2_orbifold_partition, lu_wu_matrix::kaufman_torus_log_z_exact,
    run_ising_wolff_mc, verify_fock_crosscap_overlap, verify_ising_cft_crosscap_duality,
    verify_majorana_c_half_casimir_scaling, verify_tricritical_ising_cft,
    verify_type_i_nsr_gso_cancellation, IsingBoundary,
};

/// Emit all 6 structured research study datasets into `out_dir/studies_ext/`.
pub fn generate_extended_study_datasets(out_dir: &Path) -> Result<()> {
    let dir = out_dir.join("studies_ext");
    fs::create_dir_all(&dir)?;

    // Study Bundle 01: Billiards, Homotopy Shooting, Wunderlich Developables & Meeks Minimal Mobius
    let dom = QuotientDomain::mobius(1.0, 3.0)?;
    let dom_curved = QuotientDomain::mobius(0.8, 2.0 * PI)?;
    let bill_1 = trace_flat_billiard(SurfaceKind::Mobius, 1.0, 3.0, 0.25, 0.1, 0.0, 1.0, 3.0, 16)?;
    let bill_2 = trace_flat_billiard(SurfaceKind::Mobius, 1.0, 3.0, 0.25, 0.1, 0.0, 1.0, 6.0, 16)?;
    let bvp = shoot_homotopy_geodesics(dom, EmbeddingProfile::IntrinsicFlat, [0.25, 0.5], [0.35, 2.4], &[-1, 0, 1])?;
    let wunderlich = evaluate_wunderlich_strip_benchmark(1.8, 0.35, 0.25, 96)?;
    let meeks = verify_meeks_minimal_mobius(0.55, 16, 32)?;
    let def_sweep = sweep_radius_deformation(dom_curved, 1, &[1.0, 1.4, 2.0, 3.0, 5.0], 8, 24)?;
    let smooth_flow = run_extrinsic_smoothing_flow(0.6, 2.0 * PI, 1.5, true, 0.25, 20)?;
    let stokes = verify_stokes_and_seam_pullback(
        QuotientDomain::mobius(1.0, 2.0 * PI)?,
        20,
        40,
        |s, t| Form1 {
            a_sigma: (s - 0.5) * t.cos(),
            a_tau: (PI * s).sin().powi(2) * t.cos(),
        },
    )?;

    fs::write(
        dir.join("01_geometry_billiards_minimal.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "billiard_one_loop": bill_1,
            "billiard_two_loops": bill_2,
            "homotopy_bvp": bvp,
            "wunderlich": wunderlich,
            "meeks_minimal_mobius": meeks,
            "radius_deformation": def_sweep,
            "smoothing_flow": smooth_flow,
            "stokes_seam": stokes,
        }))?,
    )?;

    // Study Bundle 02: Algebraic Topology, Sheaves, Pin Structures, Persistence, Cech Nerve
    let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 4, 6))?;
    let kl = build_quotient_mesh(MeshSpec::klein(1.0, 2.5, 4, 6))?;
    let dual_m = build_barycentric_dual(&mob)?;
    let sw_m = compute_stiefel_whitney_w1(&mob)?;
    let sw_k = compute_stiefel_whitney_w1(&kl)?;
    let tw_hom = compute_twisted_homology(&kl)?;
    let nerve_m = build_cech_good_cover_nerve(SurfaceKind::Mobius, 1, 5)?;
    let nerve_k = build_cech_good_cover_nerve(SurfaceKind::KleinBottle, 4, 4)?;
    let mod2_int = analyze_mod2_intersection_form(&mob)?;
    let pin_k = analyze_pin_structures(&kl)?;
    let sheaf_triv = analyze_rank2_cellular_sheaf(&mob, false, 0.0)?;
    let sheaf_refl = analyze_rank2_cellular_sheaf(&mob, true, 0.0)?;
    let f_vals: Vec<f64> = mob.vertices.iter().map(|v| (v.sigma - 0.5).abs() + 0.1 * v.tau.sin().abs()).collect();
    let barcode = compute_lower_star_persistence(&mob, &f_vals)?;
    let tower = analyze_covering_tower(SurfaceKind::Mobius, 1.0, 2.0, 3, 4, 4)?;

    fs::write(
        dir.join("02_topology_sheaf_pin.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "barycentric_dual_mobius": dual_m,
            "stiefel_whitney_mobius": sw_m,
            "stiefel_whitney_klein": sw_k,
            "twisted_homology_klein": tw_hom,
            "cech_nerve_mobius": nerve_m,
            "cech_nerve_klein": nerve_k,
            "mod2_intersection_mobius": mod2_int,
            "pin_klein": pin_k,
            "sheaf_trivial": sheaf_triv,
            "sheaf_reflection": sheaf_refl,
            "persistence_mobius": barcode,
            "covering_tower": tower,
        }))?,
    )?;

    // Study Bundle 03: FEM Solvers, P2 Fourth-Order, Steklov Schur, Nedelec, AMG, RT0, PDEs
    let cfg = FemAssemblyConfig::mobius_flat(1.0, 2.5, 4, 8, BoundaryCondition::Dirichlet, TwistSector::Untwisted);
    let p2_conv = verify_p2_fourth_order_convergence(cfg)?;
    let steklov = solve_steklov_fem_schur(SurfaceKind::Mobius, 1.0, 4.0, 8, 20, TwistSector::Untwisted, 6)?;
    let hodge_un = solve_hodge_1_laplacian(&mob, false)?;
    let hodge_tw = solve_hodge_1_laplacian(&mob, true)?;
    let nedelec = solve_nedelec_whitney_cavity(&mob, false)?;
    let rt0 = solve_mixed_rt0_quotient(&mob, 1e-6)?;
    let op_helm = crosscap_fem::assemble_p1_quotient(FemAssemblyConfig::mobius_flat(
        1.0, 3.0, 8, 16, BoundaryCondition::Dirichlet, TwistSector::Twisted,
    ))?;
    let sys_a = op_helm.stiffness.add_scaled(1.0, &op_helm.mass, 4.0)?;
    let rhs_h: Vec<f64> = op_helm.dof_coords.iter().map(|&(s, t)| (PI * s).sin() + 0.25 * t.cos()).collect();
    let (_, amg) = solve_amg_vcycle(&sys_a, &rhs_h, 1e-8, 50)?;
    let green_rec = verify_helmholtz_reciprocity(&op_helm, 1.5, op_helm.num_dofs / 4, (3 * op_helm.num_dofs) / 4)?;
    let cheb_dos = compute_chebyshev_dos(&op_helm, 1200.0, 40, 16, 20, 77)?;
    let u0: Vec<f64> = op_helm.dof_coords.iter().map(|&(s, t)| (PI * s).sin() * (PI * t / 3.0).cos()).collect();
    let v0 = vec![0.0; op_helm.num_dofs];
    let heat_pde = run_crank_nicolson_heat(&op_helm, &u0, 0.01, 20)?;
    let wave_pde = run_newmark_wave(&op_helm, &u0, &v0, 0.01, 25)?;
    let adaptive = evaluate_eigenmode_residual_indicator(
        SurfaceKind::Mobius, 1.0, 4.0, 6, 16, BoundaryCondition::Dirichlet, TwistSector::Untwisted, 0,
    )?;
    let mechanics = compare_flat_vs_curved_mobius_mechanics(0.8, 2.0 * PI, 1.0, 3, 6, 16)?;

    fs::write(
        dir.join("03_fem_steklov_pde.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "p2_fourth_order": p2_conv,
            "steklov_schur": steklov,
            "hodge_untwisted": hodge_un,
            "hodge_twisted": hodge_tw,
            "nedelec_cavity": nedelec,
            "mixed_rt0": rt0,
            "amg_vcycle": amg,
            "green_reciprocity": green_rec,
            "chebyshev_dos": cheb_dos,
            "heat_pde": heat_pde,
            "wave_pde": wave_pde,
            "adaptive_indicator": adaptive,
            "curved_pullback_shift": mechanics,
        }))?,
    )?;

    // Study Bundle 04: Spectral Flow, Robin Continuum, Casimir Sweep, Krein Shift, Local Heat, Selberg, Invariants
    let cas_sweep = sweep_casimir_aspect_ratios(1.0, &[0.5, 0.8, 1.0, 1.4, 2.0, 2.8], BoundaryCondition::Dirichlet, TwistSector::Untwisted)?;
    let mut robin_sweep = Vec::new();
    for &alpha in &[0.0, 0.5, 2.0, 10.0, 100.0] {
        robin_sweep.push(enumerate_robin_spectrum(SurfaceKind::Mobius, 1.0, 3.0, alpha, TwistSector::Untwisted, 6)?);
    }
    let spec_flow = evaluate_mobius_spectral_flow(1.0, 3.0, BoundaryCondition::Dirichlet, 24)?;
    let krein = analyze_krein_spectral_shift(SurfaceKind::Mobius, 1.0, 4.0, TwistSector::Untwisted, 600.0, 20)?;
    let local_heat = compute_local_heat_profile(1.0, 2.5, BoundaryCondition::Dirichlet, TwistSector::Untwisted, 0.4, 32)?;
    let selberg = verify_periodic_orbit_trace_formula(1.0, 2.5, BoundaryCondition::Neumann, TwistSector::Untwisted, 0.3)?;
    let inv = extract_heat_invariants(SpectralQuery {
        kind: SurfaceKind::Mobius,
        width: 1.0,
        length: 2.5,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: TwistSector::Untwisted,
    })?;
    let bounds = check_universal_eigenvalue_bounds(SurfaceKind::Mobius, 1.0, 2.5, TwistSector::Untwisted)?;
    let cut_bridge = compare_heat_cutoff_vs_zeta(
        SurfaceKind::Mobius, 1.0, 2.0, BoundaryCondition::Dirichlet, TwistSector::Untwisted, 0.5,
        &[1e-2, 4e-3, 1e-3, 2.5e-4],
    )?;
    let prop_eq = evaluate_spectral_propagator_equivariance(
        SurfaceKind::Mobius, 1.0, 2.5, BoundaryCondition::Dirichlet, TwistSector::Twisted, 1.2,
        [0.35, 0.8], [0.65, 1.7],
    )?;

    fs::write(
        dir.join("04_spectral_casimir_flow.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "casimir_sweep": cas_sweep,
            "robin_sweep": robin_sweep,
            "spectral_flow": spec_flow,
            "krein_shift": krein,
            "local_heat_profile": local_heat,
            "selberg_trace": selberg,
            "heat_invariants": inv,
            "eigenvalue_bounds": bounds,
            "cutoff_zeta_bridge": cut_bridge,
            "propagator_equivariance": prop_eq,
        }))?,
    )?;

    // Study Bundle 05: Worldsheet CFT, NSR Superstring GSO, Open Descendants, Wolff & Potts Ising
    let ising_cft = verify_ising_cft_crosscap_duality(0.85)?;
    let tri_cft = verify_tricritical_ising_cft(0.85)?;
    let nsr = verify_type_i_nsr_gso_cancellation(0.95)?;
    let majorana = verify_majorana_c_half_casimir_scaling(128)?;
    let fock = verify_fock_crosscap_overlap(1.2, 24)?;
    let orbifold = evaluate_z2_orbifold_partition(1.1, 1.25)?;
    let tad_16 = evaluate_bosonic_open_descendant_tadpole(1.5, 16, 1)?;
    let tad_32 = evaluate_bosonic_open_descendant_tadpole(1.5, 32, 1)?;
    let rp2_corr = evaluate_rp2_vertex_correlator(0.4, 0.3, 0.7, 1.9, 1.0)?;
    let beta_c = 0.5 * (1.0 + 2.0_f64.sqrt()).ln();
    let wolff_mob = run_ising_wolff_mc(IsingBoundary::Mobius, 8, 16, beta_c, 300, 1500, 9911)?;
    let wolff_cyl = run_ising_wolff_mc(IsingBoundary::Cylinder, 8, 16, beta_c, 300, 1500, 9912)?;
    let kaufman = kaufman_torus_log_z_exact(8, 8, beta_c)?;
    let potts = compare_q3_potts_mobius_vs_enum(3, 4, (1.0 + 3.0_f64.sqrt()).ln())?;

    fs::write(
        dir.join("05_worldsheet_cft_spin.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "ising_cft": ising_cft,
            "tricritical_cft": tri_cft,
            "nsr_gso": nsr,
            "majorana_chain": majorana,
            "fock_crosscap": fock,
            "z2_orbifold": orbifold,
            "tadpole_n16": tad_16,
            "tadpole_so32": tad_32,
            "rp2_vertex_correlator": rp2_corr,
            "wolff_mobius_8x16": wolff_mob,
            "wolff_cylinder_8x16": wolff_cyl,
            "kaufman_torus_8x8": kaufman,
            "q3_potts_3x4": potts,
        }))?,
    )?;

    // Study Bundle 06: Differential Topology, Knot Linking, Cartan Structure & Forman Morse
    let knots: Vec<_> = [0, 1, 2, 3, 5]
        .iter()
        .map(|&k| crosscap_geometry::mobius_knot_invariants::compute_calugareanu_white_invariants(0.4, 2.0 * PI * 1.4, 1.4, k, 128))
        .collect::<Result<Vec<_>>>()?;
    let unfold = crosscap_geometry::developable_unfold::compare_classical_vs_wunderlich_unfolding(0.6, 1.6)?;
    let holonomy_sweep = crosscap_geometry::bishop_holonomy_flow::sweep_fiber_berry_holonomy(
        SurfaceKind::Mobius, 0.8, 2.0 * PI * 1.5,
        EmbeddingProfile::TwistedBand { major_radius: 1.5, half_twists: 1 }, 7,
    )?;
    let cartan = crosscap_geometry::spin_connection::verify_cartan_structure_equations(
        SurfaceKind::Mobius, 0.8, 2.0 * PI * 1.4,
        EmbeddingProfile::TwistedBand { major_radius: 1.4, half_twists: 1 }, 6, 18,
    )?;
    let jacobi = crosscap_geometry::ray_caustics::integrate_centerline_jacobi_deviation(
        SurfaceKind::Mobius, 0.8, 2.0 * PI * 1.4,
        EmbeddingProfile::TwistedBand { major_radius: 1.4, half_twists: 1 }, 1, 96,
    )?;
    let diff_emb = crosscap_geometry::spectral_embed_coords::evaluate_spectral_diffusion_embedding(1.0, 2.5, 0.02)?;
    let cw_klein = crosscap_topology::reidemeister_chain::analyze_minimal_cw_homology(SurfaceKind::KleinBottle)?;
    let pin_k = crosscap_topology::spin_pin_bordism::classify_pin_minus_bordism_classes(2)?;
    let cup_k = crosscap_topology::cohomology_ring::compute_klein_z2_cohomology_ring(4, 6)?;
    let morse_m = crosscap_topology::morse_smale_strip::run_forman_discrete_morse(SurfaceKind::Mobius, 5, 8)?;
    let braid_1 = crosscap_topology::braid_twist_group::analyze_ribbon_braid_invariants(1)?;
    let dec_hodge = crosscap_topology::discrete_exterior_complex::evaluate_dec_hodge_decomposition(SurfaceKind::Mobius, 4, 6)?;

    fs::write(
        dir.join("06_differential_and_cw_topology.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "calugareanu_white_knots": knots,
            "developable_vs_wunderlich": unfold,
            "bishop_holonomy_sweep": holonomy_sweep,
            "cartan_structure_equations": cartan,
            "jacobi_ray_caustics": jacobi,
            "spectral_r4_embedding": diff_emb,
            "cw_snf_klein": cw_klein,
            "pin_minus_bordism_klein": pin_k,
            "klein_z2_cup_ring": cup_k,
            "forman_morse_mobius": morse_m,
            "artin_braid_1twist": braid_1,
            "dec_orthogonal_hodge": dec_hodge,
        }))?,
    )?;

    // Study Bundle 07: Spectral Torsion, Landau Flux, Weyl Length Spectrum, Eisenstein & Fredholm
    let torsion_d = crosscap_spectral::ray_singer_torsion::evaluate_ray_singer_torsion(1.0, 2.5, BoundaryCondition::Dirichlet)?;
    let torsion_n = crosscap_spectral::ray_singer_torsion::evaluate_ray_singer_torsion(1.0, 2.5, BoundaryCondition::Neumann)?;
    let landau = crosscap_spectral::landau_levels_strip::sweep_mobius_landau_levels(1.0, 2.5, &[0.0, 8.0, 16.0], 24)?;
    let weyl_len = crosscap_spectral::weyl_remainder_spectral::analyze_weyl_remainder_and_length_spectrum(
        SpectralQuery {
            kind: SurfaceKind::Mobius, width: 1.0, length: 2.5,
            boundary_condition: BoundaryCondition::Dirichlet, twist_sector: TwistSector::Untwisted,
        },
        3500.0, 0.002,
    )?;
    let eisenstein = crosscap_spectral::zeta_special_functions::verify_eisenstein_modular_identities(1.0)?;
    let fredholm = crosscap_spectral::trace_class_fredholm::evaluate_birman_schwinger_fredholm(
        SurfaceKind::Mobius, 1.0, 2.5, TwistSector::Untwisted, 0.35, 250.0, 1.5,
    )?;
    let moments = crosscap_spectral::heat_trace_moments::extract_heat_asymptotic_moments_richardson(
        SurfaceKind::Mobius, 1.0, 2.5, BoundaryCondition::Dirichlet, TwistSector::Twisted, 0.015,
    )?;
    let gpe = crosscap_spectral::kohn_sham_strip::solve_mobius_gross_pitaevskii_flux(
        1.0, 2.5, 2.0, 12, &[0.0, 0.5 * PI, PI, 1.5 * PI, 2.0 * PI],
    )?;
    let scatter = crosscap_spectral::scatter_phase_shift::evaluate_coupled_strip_scattering(
        0.8, 3.0, 2.0, 0.9, &[3.5, 5.0, 8.0, 12.0],
    )?;
    let krein_res = crosscap_spectral::krein_bilinear::verify_krein_resolvent_trace_difference(
        SurfaceKind::Mobius, 1.0, 2.5, TwistSector::Untwisted, &[1.0, 3.0, 12.0],
    )?;

    fs::write(
        dir.join("07_spectral_torsion_fredholm_scattering.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "ray_singer_dirichlet": torsion_d,
            "ray_singer_neumann": torsion_n,
            "landau_strip": landau,
            "weyl_length_spectrum": weyl_len,
            "eisenstein_anomaly_j1728": eisenstein,
            "fredholm_birman_schwinger": fredholm,
            "richardson_heat_moments": moments,
            "gross_pitaevskii_ring": gpe,
            "waveguide_scattering": scatter,
            "krein_resolvent_diff": krein_res,
        }))?,
    )?;

    // Study Bundle 08: Extended FEM Solvers & Worldsheet Unoriented String Dualities
    let collocation = crosscap_fem::spectral_collocation::solve_chebyshev_fourier_collocation(
        SurfaceKind::Mobius, 1.0, 2.5, 16, 8, BoundaryCondition::Dirichlet, TwistSector::Untwisted, 8,
    )?;
    let biharm = crosscap_fem::biharmonic_plate::solve_hinged_biharmonic_plate(
        SurfaceKind::Mobius, 1.0, 2.5, 6, 12, TwistSector::Untwisted, 6,
    )?;
    let maxwell = crosscap_fem::maxwell_cavity_2d::solve_mobius_maxwell_cavity(
        SurfaceKind::Mobius, 1.0, 2.5, 6, 12, TwistSector::Twisted, 6,
    )?;
    let poiseuille = crosscap_fem::stokes_darcy_strip::solve_poiseuille_channel_stokes(
        SurfaceKind::Mobius, 1.0, 2.5, 10, 16, 2.0,
    )?;
    let su2_k2 = crosscap_worldsheet::su2_wzw_crosscap::verify_su2_wzw_crosscap(2, 0.75)?;
    let mm_ladder: Vec<_> = [3usize, 4, 5, 6]
        .iter()
        .map(|&m| crosscap_worldsheet::klein_minimal_models::verify_unitary_minimal_model(m, 0.70))
        .collect::<Result<Vec<_>>>()?;
    let tachyon = crosscap_worldsheet::tachyon_instability::analyze_bosonic_tachyon_vs_scalar(32)?;
    let ghosts = crosscap_worldsheet::bosonic_ghost_bc::verify_worldsheet_ghost_cancellation(0.85)?;
    let c1_tduality = crosscap_worldsheet::coulomb_gas_mobius::verify_c1_mobius_t_duality(0.85, &[0.5, 1.0, 2.0])?;
    let veneziano = crosscap_worldsheet::open_string_amplitude::verify_unoriented_open_string_amplitude(
        1.0, 32, true, &[(-1.35, -1.42), (-1.45, -1.35)],
    )?;

    fs::write(
        dir.join("08_advanced_fem_and_unoriented_cft.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "chebyshev_collocation": collocation,
            "biharmonic_ciarlet_raviart": biharm,
            "maxwell_tm_te_twisted": maxwell,
            "stokes_poiseuille_parabola": poiseuille,
            "su2_wzw_k2": su2_k2,
            "minimal_model_ladder": mm_ladder,
            "bosonic_tachyon_vs_scalar": tachyon,
            "worldsheet_ghost_cancellation": ghosts,
            "c1_t_duality": c1_tduality,
            "veneziano_so32_amplitude": veneziano,
        }))?,
    )?;

    Ok(())
}
