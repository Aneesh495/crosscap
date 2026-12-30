//! Domain campaign subcommands (`mesh`, `topology`, `spectrum`, `worldsheet`,
//! `bench`, `stress`, `fixtures`, `doctor`) producing structured artifacts.

use std::fs;
use std::path::Path;
use std::time::Instant;
use crosscap_fem::{
    assemble_fd_quotient, assemble_naive_untwisted_faulty, assemble_p1_quotient,
    compare_quotient_vs_double_cover, run_refinement_study, FemAssemblyConfig,
    GeneralizedEigenSolver,
};
use crosscap_geometry::{EmbeddingProfile, ParallelTransportEngine, QuotientDomain};
use crosscap_spectral::{
    compare_determinant_methods, compare_heat_trace_methods, enumerate_analytic_modes,
    SpectralQuery,
};
use crosscap_topology::{
    assemble_chain_complex, build_degenerate_edge_mesh, build_disconnected_mesh,
    compute_lower_star_betti_curve,
    build_quotient_mesh, compute_homology, DoubleCoverMap, MeshSpec,
};
use crosscap_types::{
    BoundaryCondition, ConventionsManifest, MassRegulator, ResourceLimits, Result, SurfaceKind,
    TwistSector,
};
use crosscap_worldsheet::{
    channel_identity_sweep, compare_correlator_images_vs_fem, compare_ising_enumeration_vs_transfer,
    ising_transfer_matrix, IsingBoundary,
};
use crate::svg_export::{render_channel_identity_svg, render_refinement_svg};

pub fn run_doctor() -> Result<()> {
    let cpus = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    let limits = ResourceLimits::default();
    let dd_pi_err = (crosscap_types::DdReal::PI.sin().abs()).hi;
    let info = serde_json::json!({
        "os": std::env::consts::OS,
        "arch": std::env::consts::ARCH,
        "cpu_cores": cpus,
        "dd106_sin_pi_error": dd_pi_err,
        "conventions": ConventionsManifest::default(),
        "resource_limits": limits,
    });
    println!("{}", serde_json::to_string_pretty(&info)?);
    Ok(())
}

pub fn run_fixtures(out_dir: &Path) -> Result<()> {
    fs::create_dir_all(out_dir)?;
    fs::write(
        out_dir.join("conventions.json"),
        serde_json::to_vec_pretty(&ConventionsManifest::default())?,
    )?;
    let aspect_ratios = [0.6, 1.0, 1.4, 2.0, 2.5, 3.2];
    fs::write(
        out_dir.join("aspect_ratios.json"),
        serde_json::to_vec_pretty(&aspect_ratios)?,
    )?;
    Ok(())
}

pub fn run_mesh_stage(out_dir: &Path) -> Result<()> {
    fs::create_dir_all(out_dir)?;
    let specs = [
        ("mobius_4x8", MeshSpec::mobius(1.0, 2.5, 4, 8)),
        ("annulus_4x8", MeshSpec::annulus(1.0, 2.5, 4, 8)),
        ("double_cover_4x16", MeshSpec::double_cover(1.0, 2.5, 4, 16)),
        ("klein_4x8", MeshSpec::klein(1.0, 2.5, 4, 8)),
    ];
    let mut summaries = Vec::new();
    for (name, spec) in specs {
        let mesh = build_quotient_mesh(spec)?;
        summaries.push(serde_json::json!({
            "name": name,
            "summary": mesh.summary(),
        }));
        fs::write(
            out_dir.join(format!("{name}.json")),
            serde_json::to_vec_pretty(&mesh)?,
        )?;
    }
    let dmap = DoubleCoverMap::build_for_mobius(MeshSpec::mobius(1.0, 2.5, 4, 8))?;
    dmap.verify_fiber_counts()?;
    fs::write(
        out_dir.join("double_cover_map.json"),
        serde_json::to_vec_pretty(&dmap)?,
    )?;
    fs::write(
        out_dir.join("mesh_summaries.json"),
        serde_json::to_vec_pretty(&summaries)?,
    )?;
    Ok(())
}

pub fn run_topology_stage(out_dir: &Path) -> Result<()> {
    fs::create_dir_all(out_dir)?;
    let mut reports = Vec::new();
    for (label, spec) in [
        ("mobius", MeshSpec::mobius(1.0, 2.5, 4, 8)),
        ("annulus", MeshSpec::annulus(1.0, 2.5, 4, 8)),
        ("klein", MeshSpec::klein(1.0, 2.5, 4, 8)),
    ] {
        let mesh = build_quotient_mesh(spec)?;
        let chains = assemble_chain_complex(&mesh)?;
        let hom = compute_homology(&mesh)?;
        reports.push(serde_json::json!({
            "label": label,
            "homology": hom,
            "boundary_cycles": chains.boundary_cycles,
            "chain_identity_z": chains.chain_identity_d1_d2_zero_z,
            "chain_identity_z2": chains.chain_identity_d1_d2_zero_z2,
        }));
    }
    fs::write(
        out_dir.join("topology_report.json"),
        serde_json::to_vec_pretty(&reports)?,
    )?;
    // Separate exact sublevel report: two resolutions on each actual
    // quotient, including a matched doubled longitudinal cover.
    let mut sublevel = Vec::new();
    for (ns, nt) in [(3,6),(4,8)] {
        for (label, mut spec) in [
            ("mobius", MeshSpec::mobius(1.0,2.5,ns,nt)),
            ("annulus", MeshSpec::annulus(1.0,2.5,ns,nt)),
            ("double_cover", MeshSpec::double_cover(1.0,2.5,ns,2*nt)),
            ("klein", MeshSpec::klein(1.0,2.5,ns,nt)),
        ] {
            spec.alternating_diagonals = ns == 4;
            let mesh = build_quotient_mesh(spec)?;
            for pattern in ["constant","five_levels"] {
                let field: Vec<f64> = mesh.vertices.iter().map(|v| {
                    if pattern=="constant" { 0.0 }
                    else { ((v.id*7 + v.id/3)%5) as f64 - 2.0 }
                }).collect();
                let curve = compute_lower_star_betti_curve(&mesh,&field)?;
                sublevel.push(serde_json::json!({
                    "surface": label,
                    "n_sigma": spec.n_sigma,
                    "n_tau": spec.n_tau,
                    "alternating_diagonals": spec.alternating_diagonals,
                    "field": pattern,
                    "curve": curve
                }));
            }
        }
    }
    fs::write(out_dir.join("sublevel_betti_report.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "schema": "crosscap-lower-star-betti-v1",
            "coefficients": "F2",
            "filtration": "max_vertex",
            "cases": sublevel,
        }))?)?;
    Ok(())
}

pub fn run_spectrum_stage(out_dir: &Path, run_id: &str) -> Result<()> {
    fs::create_dir_all(out_dir)?;
    let cfg = FemAssemblyConfig::mobius_flat(
        1.0,
        2.5,
        3,
        6,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    );
    let study = run_refinement_study(cfg, &[1, 2, 3, 4], std::f64::consts::PI.powi(2))?;
    let svg = render_refinement_svg(&study, run_id);
    fs::write(out_dir.join("refinement.svg"), svg)?;
    fs::write(
        out_dir.join("refinement_study.json"),
        serde_json::to_vec_pretty(&study)?,
    )?;

    let cmp = compare_quotient_vs_double_cover(
        FemAssemblyConfig::mobius_flat(1.0, 2.5, 6, 12, BoundaryCondition::Neumann, TwistSector::Untwisted),
        8,
    )?;
    fs::write(
        out_dir.join("cover_comparison.json"),
        serde_json::to_vec_pretty(&cmp)?,
    )?;
    Ok(())
}

pub fn run_worldsheet_stage(out_dir: &Path, run_id: &str) -> Result<()> {
    fs::create_dir_all(out_dir)?;
    let ts = [0.06, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2];
    let sweep = channel_identity_sweep(&ts, 1.3)?;
    fs::write(
        out_dir.join("channel_sweep.json"),
        serde_json::to_vec_pretty(&sweep)?,
    )?;
    fs::write(
        out_dir.join("channel_identity.svg"),
        render_channel_identity_svg(&sweep, run_id),
    )?;

    let beta_c = 0.5 * (1.0 + 2.0_f64.sqrt()).ln();
    let ising = compare_ising_enumeration_vs_transfer(3, 5, beta_c, 1.0)?;
    fs::write(
        out_dir.join("ising_comparison.json"),
        serde_json::to_vec_pretty(&ising)?,
    )?;

    let corr = compare_correlator_images_vs_fem(
        1.0,
        2.4,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
        MassRegulator::new(1.5)?,
        12,
        24,
    )?;
    fs::write(
        out_dir.join("correlator_comparison.json"),
        serde_json::to_vec_pretty(&corr)?,
    )?;
    Ok(())
}

pub fn run_bench_stage(out_dir: &Path) -> Result<()> {
    fs::create_dir_all(out_dir)?;
    let t0 = Instant::now();
    let op = assemble_p1_quotient(FemAssemblyConfig::mobius_flat(
        1.0,
        2.5,
        16,
        32,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    ))?;
    let t_asm = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let sol = GeneralizedEigenSolver::solve(&op, 12)?;
    let t_eig = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let heat = compare_heat_trace_methods(
        SpectralQuery {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 2.5,
            boundary_condition: BoundaryCondition::Neumann,
            twist_sector: TwistSector::Untwisted,
        },
        &[0.05, 0.2, 1.0, 3.0],
        300.0,
    )?;
    let t_heat = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let beta_c = 0.5 * (1.0 + 2.0_f64.sqrt()).ln();
    let _ising = ising_transfer_matrix(IsingBoundary::Mobius, 7, 24, beta_c, 1.0)?;
    let t_ising = t3.elapsed().as_secs_f64();

    let bench = serde_json::json!({
        "fem_assembly_16x32_sec": t_asm,
        "lanczos_12modes_16x32_sec": t_eig,
        "max_eigen_residual": sol.max_eigen_residual,
        "heat_trace_dd106_sec": t_heat,
        "heat_max_rel_diff": heat.max_rel_diff,
        "ising_transfer_7x24_sec": t_ising,
    });
    fs::write(
        out_dir.join("bench_results.json"),
        serde_json::to_vec_pretty(&bench)?,
    )?;
    println!("{}", serde_json::to_string_pretty(&bench)?);
    Ok(())
}

pub fn run_stress_stage(out_dir: &Path) -> Result<()> {
    fs::create_dir_all(out_dir)?;
    // Verify error handling on corrupt/singular/oversized inputs + repeated solves
    let bad_width = QuotientDomain::mobius(-1.0, 2.0).is_err();
    let singular_emb = EmbeddingProfile::TwistedBand {
        major_radius: 1.0,
        half_twists: 1,
    }
    .validate(QuotientDomain::mobius(3.0, 6.0)?)
    .is_err();
    let deg_mesh = build_degenerate_edge_mesh().validate().is_err();
    let disc_mesh = build_disconnected_mesh().validate().is_err();

    let mut seam_max_drift = 0.0_f64;
    let base_dom = QuotientDomain::mobius(0.8, 4.0)?;
    let prof = EmbeddingProfile::TwistedBand {
        major_radius: 1.4,
        half_twists: 1,
    };
    let r0 = ParallelTransportEngine::transport_longitudinal(base_dom, prof, 0.4, 1, 32)?;
    for shift in [0.5, 1.3, 2.7, 3.4] {
        let d = base_dom.with_seam_tau(shift)?;
        let r = ParallelTransportEngine::transport_longitudinal(d, prof, 0.4, 1, 32)?;
        seam_max_drift = seam_max_drift.max((r.normal_dot_product - r0.normal_dot_product).abs());
    }

    // Check FD + faulty untwisted + determinant comparison
    let fd = assemble_fd_quotient(FemAssemblyConfig::mobius_flat(
        1.0,
        2.5,
        8,
        16,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    ))?;
    let faulty = assemble_naive_untwisted_faulty(FemAssemblyConfig::mobius_flat(
        1.0,
        2.5,
        8,
        16,
        BoundaryCondition::Neumann,
        TwistSector::Untwisted,
    ))?;
    let _ = (fd.num_dofs, faulty.num_dofs);
    let _det = compare_determinant_methods(
        1.0,
        2.0,
        BoundaryCondition::Neumann,
        TwistSector::Untwisted,
        MassRegulator::new(0.0)?,
        6,
        12,
    )?;
    let _modes = enumerate_analytic_modes(
        SpectralQuery {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 2.0,
            boundary_condition: BoundaryCondition::Dirichlet,
            twist_sector: TwistSector::Twisted,
        },
        40.0,
    )?;

    let report = serde_json::json!({
        "rejected_negative_width": bad_width,
        "rejected_singular_embedding": singular_emb,
        "rejected_degenerate_mesh": deg_mesh,
        "rejected_disconnected_mesh": disc_mesh,
        "seam_gauge_max_drift": seam_max_drift,
        "all_guards_held": bad_width && singular_emb && deg_mesh && disc_mesh && seam_max_drift < 1e-6,
    });
    fs::write(
        out_dir.join("stress_report.json"),
        serde_json::to_vec_pretty(&report)?,
    )?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}
