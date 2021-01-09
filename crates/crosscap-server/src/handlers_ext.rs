//! Extended API handlers for Casimir energy, Riemannian geodesics, Gauss-Bonnet,
//! Hodge 1-form spectra, Stiefel-Whitney w1, PDE steppers, and Fock-space crosscap states.

use crosscap_fem::{
    assemble_p1_quotient, biharmonic_plate::solve_hinged_biharmonic_plate, run_crank_nicolson_heat,
    run_newmark_wave, solve_hodge_1_laplacian, solve_steklov_fem_schur, FemAssemblyConfig,
};
use crosscap_geometry::{
    analyze_conformal_and_linking, integrate_riemannian_geodesic, meeks_minimal_mobius_point,
    mobius_knot_invariants::compute_calugareanu_white_invariants,
    verify_gauss_bonnet_and_willmore, verify_meeks_minimal_mobius, EmbeddingProfile,
    QuotientDomain,
};
use crosscap_spectral::{
    analyze_weyl_staircase, evaluate_mobius_spectral_flow,
    landau_levels_strip::sweep_mobius_landau_levels, sweep_casimir_aspect_ratios,
    verify_periodic_orbit_trace_formula, SpectralQuery,
};
use crosscap_topology::{
    analyze_mayer_vietoris, build_quotient_mesh,
    cohomology_ring::compute_klein_z2_cohomology_ring, compute_stiefel_whitney_w1,
    compute_twisted_homology, MeshSpec,
};
use crosscap_types::{BoundaryCondition, Length, Result, SeamOrientation, SurfaceKind, TwistSector, Width};
use crosscap_worldsheet::{
    evaluate_bosonic_open_descendant_tadpole, evaluate_z2_orbifold_partition,
    su2_wzw_crosscap::verify_su2_wzw_crosscap,
    tachyon_instability::analyze_bosonic_tachyon_vs_scalar, verify_fock_crosscap_overlap,
    verify_ising_cft_crosscap_duality, verify_tricritical_ising_cft,
};
use crate::handlers::LabRequest;

pub fn handle_casimir(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = parse_surface_kind(&req.surface)?;
    let bc = parse_bc_kind(req.boundary_condition.as_deref(), kind)?;
    let twist = parse_twist_kind(req.twist_sector.as_deref())?;
    let ratios = [0.5, 0.8, 1.0, 1.4, 2.0, 2.8];
    let casimir = sweep_casimir_aspect_ratios(req.width, &ratios, bc, twist)?;
    let q = SpectralQuery {
        kind,
        width: req.width,
        length: req.length,
        boundary_condition: bc,
        twist_sector: twist,
    };
    let weyl = analyze_weyl_staircase(q, 500.0, 24)?;
    let selberg = if kind == SurfaceKind::Mobius {
        Some(verify_periodic_orbit_trace_formula(req.width, req.length, bc, twist, 0.35)?)
    } else {
        None
    };
    Ok(serde_json::to_value(&serde_json::json!({
        "casimir_sweep": casimir,
        "weyl_staircase": weyl,
        "selberg_trace": selberg,
    }))?)
}

pub fn handle_geodesics(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = parse_surface_kind(&req.surface)?;
    let seam_ori = match kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let dom = QuotientDomain::new(
        kind,
        Width::new(req.width)?,
        Length::new(req.length)?,
        seam_ori,
        req.seam_tau.unwrap_or(0.0),
    )?;
    let default_r = (req.length / (2.0 * std::f64::consts::PI)).max(req.width * 1.15);
    let r = req.major_radius.unwrap_or(default_r);
    let prof = match kind {
        SurfaceKind::Mobius | SurfaceKind::Annulus => EmbeddingProfile::TwistedBand {
            major_radius: r,
            half_twists: req.half_twists.unwrap_or(if kind == SurfaceKind::Mobius { 1 } else { 0 }),
        },
        SurfaceKind::DoubleCover => EmbeddingProfile::FlatCylinder { major_radius: r },
        SurfaceKind::KleinBottle => EmbeddingProfile::KleinFigure8Immersion {
            major_radius: r,
            minor_radius: (req.width / (2.0 * std::f64::consts::PI) * 0.45).max(0.08),
            allow_immersion_self_intersection: true,
        },
    };
    let traj = integrate_riemannian_geodesic(
        dom,
        prof,
        0.3 * req.width,
        0.1 * req.length,
        [0.45, 1.0],
        req.length * 1.6,
        120,
    )?;
    let conformal = analyze_conformal_and_linking(dom, prof, 8, 24)?;
    let gb = verify_gauss_bonnet_and_willmore(dom, prof, 12, 36)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "trajectory": traj,
        "conformal": conformal,
        "gauss_bonnet": gb,
    }))?)
}

pub fn handle_hodge(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = parse_surface_kind(&req.surface)?;
    let ns = req.n_sigma.unwrap_or(4).clamp(3, 10);
    let nt = req.n_tau.unwrap_or(6).clamp(3, 16);
    let spec = match kind {
        SurfaceKind::Mobius => MeshSpec::mobius(req.width, req.length, ns, nt),
        SurfaceKind::Annulus => MeshSpec::annulus(req.width, req.length, ns, nt),
        SurfaceKind::DoubleCover => MeshSpec::double_cover(req.width, req.length, ns, nt),
        SurfaceKind::KleinBottle => MeshSpec::klein(req.width, req.length, ns, nt),
    };
    let mesh = build_quotient_mesh(spec)?;
    let sw = compute_stiefel_whitney_w1(&mesh)?;
    let twisted_hom = compute_twisted_homology(&mesh)?;
    let mv = analyze_mayer_vietoris(&mesh)?;
    let hodge_un = solve_hodge_1_laplacian(&mesh, false)?;
    let hodge_tw = solve_hodge_1_laplacian(&mesh, true)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "stiefel_whitney": {
            "is_cocycle": sw.is_cocycle,
            "is_coboundary_trivial": sw.is_coboundary_trivial,
            "longitudinal_pairing_mod2": sw.longitudinal_pairing_mod2,
            "cohomology_betti_z2": sw.cohomology_betti_z2,
        },
        "twisted_homology": twisted_hom,
        "mayer_vietoris": mv,
        "hodge_untwisted": hodge_un,
        "hodge_twisted": hodge_tw,
    }))?)
}

pub fn handle_pde(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = parse_surface_kind(&req.surface)?;
    let bc = parse_bc_kind(req.boundary_condition.as_deref(), kind)?;
    let twist = parse_twist_kind(req.twist_sector.as_deref())?;
    let cfg = FemAssemblyConfig {
        kind,
        width: req.width,
        length: req.length,
        n_sigma: 6,
        n_tau: 12,
        boundary_condition: bc,
        twist_sector: twist,
        seam_tau: req.seam_tau.unwrap_or(0.0),
        use_lumped_mass: false,
        embedding: EmbeddingProfile::IntrinsicFlat,
    };
    let op = assemble_p1_quotient(cfg)?;
    let u0: Vec<f64> = op
        .dof_coords
        .iter()
        .map(|&(s, t)| {
            (std::f64::consts::PI * s / req.width).sin() + 0.5 * (std::f64::consts::PI * t / req.length).cos()
        })
        .collect();
    let v0 = vec![0.0; op.num_dofs];
    let heat_pde = run_crank_nicolson_heat(&op, &u0, 0.01, 25)?;
    let wave_pde = run_newmark_wave(&op, &u0, &v0, 0.01, 30)?;
    let fock = verify_fock_crosscap_overlap(1.0, 16)?;
    let tadpole_so32 = evaluate_bosonic_open_descendant_tadpole(1.5, 32, 1)?;
    let orbifold = evaluate_z2_orbifold_partition(1.1, 1.25)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "heat_pde": heat_pde,
        "wave_pde": wave_pde,
        "fock_crosscap": fock,
        "tadpole_so32": tadpole_so32,
        "orbifold": orbifold,
    }))?)
}

pub fn handle_steklov(req: &LabRequest) -> Result<serde_json::Value> {
    let raw_kind = parse_surface_kind(&req.surface)?;
    let kind = if matches!(raw_kind, SurfaceKind::Mobius | SurfaceKind::Annulus) {
        raw_kind
    } else {
        SurfaceKind::Mobius
    };
    let twist = parse_twist_kind(req.twist_sector.as_deref())?;
    let steklov = solve_steklov_fem_schur(kind, req.width, req.length, 4, 10, twist, 6)?;
    let biharmonic = solve_hinged_biharmonic_plate(kind, req.width, req.length, 4, 10, twist, 6)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "steklov": steklov,
        "biharmonic": biharmonic,
    }))?)
}

pub fn handle_spectral_flow(req: &LabRequest) -> Result<serde_json::Value> {
    let raw_kind = parse_surface_kind(&req.surface)?;
    let bc = if raw_kind == SurfaceKind::KleinBottle {
        BoundaryCondition::Dirichlet
    } else {
        parse_bc_kind(req.boundary_condition.as_deref(), raw_kind)?
    };
    let flow = evaluate_mobius_spectral_flow(req.width, req.length, bc, 21)?;
    let landau = sweep_mobius_landau_levels(req.width, req.length, &[0.0, 10.0], 14)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "spectral_flow": flow,
        "landau": landau,
    }))?)
}

pub fn handle_cft(_req: &LabRequest) -> Result<serde_json::Value> {
    let ising = verify_ising_cft_crosscap_duality(0.85)?;
    let tricritical = verify_tricritical_ising_cft(0.85)?;
    let su2_k2 = verify_su2_wzw_crosscap(2, 0.75)?;
    let tachyon_so32 = analyze_bosonic_tachyon_vs_scalar(32)?;
    let klein_ring = compute_klein_z2_cohomology_ring(4, 6)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "ising": ising,
        "tricritical": tricritical,
        "su2_k2": su2_k2,
        "tachyon_so32": tachyon_so32,
        "klein_ring": klein_ring,
    }))?)
}

pub fn handle_minimal_surface(req: &LabRequest) -> Result<serde_json::Value> {
    let minimal = verify_meeks_minimal_mobius(0.65, 10, 24)?;
    let half_twists = req.half_twists.unwrap_or(1);
    let r = req
        .major_radius
        .unwrap_or((req.length / (2.0 * std::f64::consts::PI)).max(req.width * 1.15));
    let knot = compute_calugareanu_white_invariants(req.width.min(0.65), req.length, r, half_twists, 64)?;
    let n_r = 12usize;
    let n_t = 36usize;
    let mut mesh_points = Vec::with_capacity((n_r + 1) * (n_t + 1));
    for ir in 0..=n_r {
        let r_val = 0.65 + (1.0 / 0.65 - 0.65) * (ir as f64) / (n_r as f64);
        for it in 0..=n_t {
            let th = std::f64::consts::TAU * (it as f64) / (n_t as f64);
            mesh_points.push(meeks_minimal_mobius_point(r_val, th));
        }
    }
    Ok(serde_json::to_value(&serde_json::json!({
        "minimal_mobius": minimal,
        "calugareanu_white": knot,
        "mesh_n_r": n_r,
        "mesh_n_t": n_t,
        "mesh_points_3d": mesh_points,
    }))?)
}

fn parse_surface_kind(s: &str) -> Result<SurfaceKind> {
    match s.to_lowercase().as_str() {
        "mobius" => Ok(SurfaceKind::Mobius),
        "annulus" | "cylinder" => Ok(SurfaceKind::Annulus),
        "double_cover" | "doublecover" => Ok(SurfaceKind::DoubleCover),
        "klein" | "klein_bottle" | "kleinbottle" => Ok(SurfaceKind::KleinBottle),
        other => Err(crosscap_types::CrosscapError::InvalidParameter {
            name: "surface".into(),
            reason: format!("unknown surface '{other}'"),
        }),
    }
}

fn parse_bc_kind(s: Option<&str>, kind: SurfaceKind) -> Result<BoundaryCondition> {
    match (s.unwrap_or("dirichlet").to_lowercase().as_str(), kind) {
        (_, SurfaceKind::KleinBottle) => Ok(BoundaryCondition::Periodic),
        ("dirichlet", _) => Ok(BoundaryCondition::Dirichlet),
        ("neumann", _) => Ok(BoundaryCondition::Neumann),
        (other, _) => Err(crosscap_types::CrosscapError::InvalidParameter {
            name: "boundary_condition".into(),
            reason: format!("invalid boundary condition '{other}'"),
        }),
    }
}

fn parse_twist_kind(s: Option<&str>) -> Result<TwistSector> {
    match s.unwrap_or("untwisted").to_lowercase().as_str() {
        "untwisted" | "+1" | "plus" => Ok(TwistSector::Untwisted),
        "twisted" | "-1" | "minus" => Ok(TwistSector::Twisted),
        other => Err(crosscap_types::CrosscapError::InvalidParameter {
            name: "twist_sector".into(),
            reason: format!("unknown twist sector '{other}'"),
        }),
    }
}
