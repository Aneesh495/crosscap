//! REST API request parsing and live engine execution handlers.

use crosscap_fem::{
    assemble_p1_quotient, run_refinement_study, FemAssemblyConfig, GeneralizedEigenSolver,
};
use crosscap_geometry::{
    EmbeddingDiagnostics, EmbeddingProfile, FrameTransportResult, ParallelTransportEngine,
    QuotientDomain,
};
use crosscap_spectral::{
    compare_determinant_methods, compare_heat_trace_methods, enumerate_analytic_modes,
    SpectralQuery,
};
use crosscap_topology::{
    assemble_chain_complex, build_quotient_mesh, compute_homology, compute_lower_star_betti_curve, MeshSpec,
};
use crosscap_types::{
    BoundaryCondition, ConventionsManifest, CrosscapError, Length, MassRegulator, ResourceLimits,
    Result, SeamOrientation, SurfaceKind, TwistSector, Width,
};
use crosscap_worldsheet::{
    channel_identity_sweep, compare_ising_enumeration_vs_transfer, WorldsheetChannelSummary,
};
use serde::{Deserialize, Serialize};

/// Shared configuration payload accepted by lab endpoints.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct LabRequest {
    pub surface: String,
    pub width: f64,
    pub length: f64,
    pub major_radius: Option<f64>,
    pub half_twists: Option<i32>,
    pub seam_tau: Option<f64>,
    pub n_sigma: Option<usize>,
    pub n_tau: Option<usize>,
    pub boundary_condition: Option<String>,
    pub twist_sector: Option<String>,
    pub mode_index: Option<usize>,
    pub mass: Option<f64>,
    pub use_pullback_metric: Option<bool>,
    pub num_transport_loops: Option<usize>,
}

/// Geometry + embedding + frame transport payload for the 3D/2D interactive canvas.
#[derive(Debug, Clone, Serialize)]
pub struct GeometryResponse {
    pub domain: QuotientDomain,
    pub embedding_name: String,
    pub diagnostics: EmbeddingDiagnostics,
    pub transport: FrameTransportResult,
    pub grid_n_sigma: usize,
    pub grid_n_tau: usize,
    pub positions_3d: Vec<[f64; 3]>,
    pub normals_3d: Vec<[f64; 3]>,
    pub flat_coords_2d: Vec<[f64; 2]>,
    pub metric_distortion: Vec<f64>,
    pub gauss_curvature: Vec<f64>,
    pub seam_curve_3d: Vec<[f64; 3]>,
    pub boundary_loops: Vec<crosscap_geometry::BoundaryLoopDesc>,
    pub cover_positions_2d: Vec<[f64; 2]>,
}

/// Dispatch an HTTP API route.
pub fn dispatch_api(method: &str, path: &str, body: &[u8]) -> Result<(u16, String, Vec<u8>)> {
    if method == "GET" && path == "/api/health" {
        let payload = serde_json::to_vec(&serde_json::json!({
            "status": "ok",
            "engine": "crosscap-lab",
            "conventions": ConventionsManifest::default(),
            "limits": ResourceLimits::default(),
            "worldsheet_scope": WorldsheetChannelSummary::default(),
        }))?;
        return Ok((200, "application/json".into(), payload));
    }

    if method != "POST" {
        return Err(CrosscapError::InvalidParameter {
            name: "http_method".into(),
            reason: format!("unsupported method {method} for {path}"),
        });
    }

    let req: LabRequest = serde_json::from_slice(body)?;
    match path {
        "/api/geometry" => json_ok(&handle_geometry(&req)?),
        "/api/topology" => json_ok(&handle_topology(&req)?),
        "/api/spectrum" => json_ok(&handle_spectrum(&req)?),
        "/api/heat-trace" => json_ok(&handle_heat_trace(&req)?),
        "/api/determinant" => json_ok(&handle_determinant(&req)?),
        "/api/worldsheet" => json_ok(&handle_worldsheet(&req)?),
        "/api/ising" => json_ok(&handle_ising(&req)?),
        "/api/casimir" => json_ok(&crate::handlers_ext::handle_casimir(&req)?),
        "/api/geodesics" => json_ok(&crate::handlers_ext::handle_geodesics(&req)?),
        "/api/hodge" => json_ok(&crate::handlers_ext::handle_hodge(&req)?),
        "/api/pde" => json_ok(&crate::handlers_ext::handle_pde(&req)?),
        "/api/steklov" => json_ok(&crate::handlers_ext::handle_steklov(&req)?),
        "/api/spectral-flow" => json_ok(&crate::handlers_ext::handle_spectral_flow(&req)?),
        "/api/cft" => json_ok(&crate::handlers_ext::handle_cft(&req)?),
        "/api/minimal-surface" => json_ok(&crate::handlers_ext::handle_minimal_surface(&req)?),
        "/api/wkb" => json_ok(&crate::analytics_api::handle_wkb(&req)?),
        "/api/sturm-liouville" => json_ok(&crate::analytics_api::handle_sturm_liouville(&req)?),
        "/api/parafermion" => json_ok(&crate::analytics_api::handle_parafermion(&req)?),
        "/api/cardy-ishibashi" => json_ok(&crate::analytics_api::handle_cardy_ishibashi(&req)?),
        "/api/heat-invariants" => json_ok(&crate::analytics_api::handle_heat_invariants(&req)?),
        "/api/export" => json_ok(&handle_export(&req)?),
        _ => Err(CrosscapError::InvalidParameter {
            name: "route".into(),
            reason: format!("unknown API endpoint {path}"),
        }),
    }
}

fn json_ok<T: Serialize>(value: &T) -> Result<(u16, String, Vec<u8>)> {
    Ok((200, "application/json".into(), serde_json::to_vec(value)?))
}

fn parse_surface(s: &str) -> Result<SurfaceKind> {
    match s.to_lowercase().as_str() {
        "mobius" => Ok(SurfaceKind::Mobius),
        "annulus" | "cylinder" => Ok(SurfaceKind::Annulus),
        "double_cover" | "doublecover" => Ok(SurfaceKind::DoubleCover),
        "klein" | "klein_bottle" | "kleinbottle" => Ok(SurfaceKind::KleinBottle),
        other => Err(CrosscapError::InvalidParameter {
            name: "surface".into(),
            reason: format!("unknown surface '{other}'"),
        }),
    }
}

fn parse_bc(s: Option<&str>, kind: SurfaceKind) -> Result<BoundaryCondition> {
    match (s.unwrap_or("dirichlet").to_lowercase().as_str(), kind) {
        (_, SurfaceKind::KleinBottle) => Ok(BoundaryCondition::Periodic),
        ("dirichlet", _) => Ok(BoundaryCondition::Dirichlet),
        ("neumann", _) => Ok(BoundaryCondition::Neumann),
        ("periodic", _) => Err(CrosscapError::InvalidParameter {
            name: "boundary_condition".into(),
            reason: "Periodic transverse BC is only valid on KleinBottle".into(),
        }),
        (other, _) => Err(CrosscapError::InvalidParameter {
            name: "boundary_condition".into(),
            reason: format!("unknown boundary condition '{other}'"),
        }),
    }
}

fn parse_twist(s: Option<&str>) -> Result<TwistSector> {
    match s.unwrap_or("untwisted").to_lowercase().as_str() {
        "untwisted" | "+1" | "plus" => Ok(TwistSector::Untwisted),
        "twisted" | "-1" | "minus" => Ok(TwistSector::Twisted),
        other => Err(CrosscapError::InvalidParameter {
            name: "twist_sector".into(),
            reason: format!("unknown twist sector '{other}'"),
        }),
    }
}

fn build_domain_and_profile(req: &LabRequest) -> Result<(QuotientDomain, EmbeddingProfile)> {
    let kind = parse_surface(&req.surface)?;
    let seam_ori = match kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let domain = QuotientDomain::new(
        kind,
        Width::new(req.width)?,
        Length::new(req.length)?,
        seam_ori,
        req.seam_tau.unwrap_or(0.0),
    )?;
    let default_r = (req.length / (2.0 * std::f64::consts::PI)).max(req.width * 1.15);
    let r = req.major_radius.unwrap_or(default_r);
    let half_twists = req.half_twists.unwrap_or(match kind {
        SurfaceKind::Mobius => 1,
        _ => 0,
    });
    let profile = match kind {
        SurfaceKind::Mobius | SurfaceKind::Annulus => EmbeddingProfile::TwistedBand {
            major_radius: r,
            half_twists,
        },
        SurfaceKind::DoubleCover => EmbeddingProfile::FlatCylinder { major_radius: r },
        SurfaceKind::KleinBottle => EmbeddingProfile::KleinFigure8Immersion {
            major_radius: r,
            minor_radius: (req.width / (2.0 * std::f64::consts::PI) * 0.45).max(0.08),
            allow_immersion_self_intersection: true,
        },
    };
    profile.validate(domain)?;
    Ok((domain, profile))
}

fn handle_geometry(req: &LabRequest) -> Result<GeometryResponse> {
    let (domain, profile) = build_domain_and_profile(req)?;
    let ns = req.n_sigma.unwrap_or(10).clamp(4, 40);
    let nt = req.n_tau.unwrap_or(32).clamp(8, 128);
    let diag = profile.diagnose(domain, ns, nt)?;

    let loops = req.num_transport_loops.unwrap_or(2).clamp(1, 3);
    let transport = ParallelTransportEngine::transport_longitudinal(
        domain,
        profile,
        0.5 * domain.width.get(),
        loops,
        48,
    )?;

    let period = if domain.kind == SurfaceKind::DoubleCover {
        2.0 * domain.length.get()
    } else {
        domain.length.get()
    };

    let mut positions_3d = Vec::with_capacity((ns + 1) * (nt + 1));
    let mut normals_3d = Vec::with_capacity((ns + 1) * (nt + 1));
    let mut flat_coords_2d = Vec::with_capacity((ns + 1) * (nt + 1));
    let mut metric_distortion = Vec::with_capacity((ns + 1) * (nt + 1));
    let mut gauss_curvature = Vec::with_capacity((ns + 1) * (nt + 1));

    for c in 0..=nt {
        let tau = domain.seam_tau + (c as f64) * (period / nt as f64);
        for r in 0..=ns {
            let sigma = (r as f64) * (domain.width.get() / ns as f64);
            let sp = profile.sample(domain, sigma, tau)?;
            positions_3d.push(sp.position);
            normals_3d.push(sp.normal);
            flat_coords_2d.push([sigma, tau - domain.seam_tau]);
            metric_distortion.push(sp.metric.flatness_deviation());
            gauss_curvature.push(sp.gauss_curvature);
        }
    }

    let seam_curve_3d: Vec<[f64; 3]> = (0..=ns)
        .map(|r| {
            let sigma = (r as f64) * (domain.width.get() / ns as f64);
            profile.position(domain, sigma, domain.seam_tau)
        })
        .collect();

    let cover_positions_2d = vec![
        [0.0, 0.0],
        [domain.width.get(), 2.0 * domain.length.get()],
    ];

    Ok(GeometryResponse {
        domain,
        embedding_name: profile.name().into(),
        diagnostics: diag,
        transport,
        grid_n_sigma: ns,
        grid_n_tau: nt,
        positions_3d,
        normals_3d,
        flat_coords_2d,
        metric_distortion,
        gauss_curvature,
        seam_curve_3d,
        boundary_loops: domain.boundary_loops(),
        cover_positions_2d,
    })
}

fn handle_topology(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = parse_surface(&req.surface)?;
    let ns = req.n_sigma.unwrap_or(6).clamp(2, 24);
    let nt = req.n_tau.unwrap_or(12).clamp(3, 48);
    let mut spec = match kind {
        SurfaceKind::Mobius => MeshSpec::mobius(req.width, req.length, ns, nt),
        SurfaceKind::Annulus => MeshSpec::annulus(req.width, req.length, ns, nt),
        SurfaceKind::DoubleCover => MeshSpec::double_cover(req.width, req.length, ns, nt),
        SurfaceKind::KleinBottle => MeshSpec::klein(req.width, req.length, ns, nt),
    };
    spec.seam_tau = req.seam_tau.unwrap_or(0.0);
    let complex = build_quotient_mesh(spec)?;
    let chains = assemble_chain_complex(&complex)?;
    let homology = compute_homology(&complex)?;
    // Explicit reproducible combinatorial field, not a physical scalar or
    // eigenmode. Evaluate the same native quotient currently being inspected.
    let diagnostic_field: Vec<f64> = complex.vertices.iter()
        .map(|v| ((v.id * 7 + v.id / 3) % 5) as f64 - 2.0)
        .collect();
    let sublevel_betti = compute_lower_star_betti_curve(&complex, &diagnostic_field)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "summary": complex.summary(),
        "homology": homology,
        "sublevel_betti": sublevel_betti,
        "sublevel_field": "vertex_id_five_levels",
        "boundary_cycles": chains.boundary_cycles,
        "chain_identity_d1_d2_zero_z": chains.chain_identity_d1_d2_zero_z,
        "chain_identity_d1_d2_zero_z2": chains.chain_identity_d1_d2_zero_z2,
        "vertices": complex.vertices,
        "edges": complex.edges,
        "faces": complex.faces,
    }))?)
}

fn handle_spectrum(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = parse_surface(&req.surface)?;
    let bc = parse_bc(req.boundary_condition.as_deref(), kind)?;
    let twist = parse_twist(req.twist_sector.as_deref())?;
    let ns = req.n_sigma.unwrap_or(8).clamp(3, 28);
    let nt = req.n_tau.unwrap_or(16).clamp(4, 56);
    let (_, profile) = build_domain_and_profile(req)?;
    let embedding = if req.use_pullback_metric.unwrap_or(false) {
        profile
    } else {
        EmbeddingProfile::IntrinsicFlat
    };

    let cfg = FemAssemblyConfig {
        kind,
        width: req.width,
        length: req.length,
        n_sigma: ns,
        n_tau: nt,
        boundary_condition: bc,
        twist_sector: twist,
        seam_tau: req.seam_tau.unwrap_or(0.0),
        use_lumped_mass: false,
        embedding,
    };
    let op = assemble_p1_quotient(cfg)?;
    let solve = GeneralizedEigenSolver::solve(&op, 12)?;

    let query = SpectralQuery {
        kind,
        width: req.width,
        length: req.length,
        boundary_condition: bc,
        twist_sector: twist,
    };
    let max_lam = solve.eigenvalues.last().copied().unwrap_or(50.0) * 1.4 + 20.0;
    let (analytic_modes, analytic_evals) = enumerate_analytic_modes(query, max_lam)?;

    // Build raw-sheet vertex values for selected mode for seamless 3D/2D shader coloring!
    let mode_idx = req.mode_index.unwrap_or(0).min(solve.eigenvectors.len().saturating_sub(1));
    let raw_mode_field = op.projection_p.mul_vec(&solve.eigenvectors[mode_idx])?;

    // Also include 4-level refinement study for intrinsic flat
    let first_nz_analytic = analytic_evals.iter().copied().find(|&v| v > 1e-8).unwrap_or(1.0);
    let mut base_ref = cfg;
    base_ref.n_sigma = 3;
    base_ref.n_tau = 6;
    base_ref.embedding = EmbeddingProfile::IntrinsicFlat;
    let refinement = run_refinement_study(base_ref, &[1, 2, 3, 4], first_nz_analytic)?;

    Ok(serde_json::to_value(&serde_json::json!({
        "solver_path": solve.solver_path,
        "num_dofs": solve.num_dofs,
        "numerical_eigenvalues": solve.eigenvalues,
        "analytic_eigenvalues": analytic_evals.iter().take(12).copied().collect::<Vec<_>>(),
        "analytic_modes": analytic_modes.iter().take(12).collect::<Vec<_>>(),
        "max_eigen_residual": solve.max_eigen_residual,
        "orthogonality_defect": solve.orthogonality_defect,
        "seam_constraint_residual": solve.seam_constraint_residual,
        "clusters": solve.clusters,
        "selected_mode_index": mode_idx,
        "raw_mode_field": raw_mode_field,
        "raw_n_sigma": ns,
        "raw_n_tau": nt,
        "refinement": refinement,
    }))?)
}

fn handle_heat_trace(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = parse_surface(&req.surface)?;
    let bc = parse_bc(req.boundary_condition.as_deref(), kind)?;
    let twist = parse_twist(req.twist_sector.as_deref())?;
    let q = SpectralQuery {
        kind,
        width: req.width,
        length: req.length,
        boundary_condition: bc,
        twist_sector: twist,
    };
    let ts = [0.04, 0.08, 0.16, 0.32, 0.64, 1.28, 2.56, 4.5];
    let cmp = compare_heat_trace_methods(q, &ts, 300.0)?;
    Ok(serde_json::to_value(&cmp)?)
}

fn handle_determinant(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = parse_surface(&req.surface)?;
    let bc = parse_bc(req.boundary_condition.as_deref(), kind)?;
    let twist = parse_twist(req.twist_sector.as_deref())?;
    let mass = MassRegulator::new(req.mass.unwrap_or(0.5))?;
    if kind == SurfaceKind::KleinBottle {
        return Err(CrosscapError::InvalidParameter {
            name: "surface".into(),
            reason: "Mobius/Annulus ratio endpoint expects Mobius or Annulus".into(),
        });
    }
    let ns = req.n_sigma.unwrap_or(8).clamp(4, 14);
    let nt = req.n_tau.unwrap_or(16).clamp(6, 28);
    let rep = compare_determinant_methods(req.width, req.length, bc, twist, mass, ns, nt)?;
    Ok(serde_json::to_value(&rep)?)
}

fn handle_worldsheet(req: &LabRequest) -> Result<serde_json::Value> {
    let _ = parse_surface(&req.surface)?;
    let ts = [0.06, 0.1, 0.18, 0.3, 0.5, 0.85, 1.4, 2.5, 4.0];
    let radius = (req.length / req.width).max(0.5);
    let sweep = channel_identity_sweep(&ts, radius)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "sweep": sweep,
        "summary": WorldsheetChannelSummary::default(),
    }))?)
}

fn handle_ising(req: &LabRequest) -> Result<serde_json::Value> {
    let ns = req.n_sigma.unwrap_or(3).clamp(2, 4);
    let nt = req.n_tau.unwrap_or(5).clamp(2, 5);
    let beta_c = 0.5 * (1.0 + 2.0_f64.sqrt()).ln();
    let rep = compare_ising_enumeration_vs_transfer(ns, nt, beta_c, 1.0)?;
    Ok(serde_json::to_value(&rep)?)
}

fn handle_export(req: &LabRequest) -> Result<serde_json::Value> {
    let geom = handle_geometry(req)?;
    let topo = handle_topology(req)?;
    let spec = handle_spectrum(req)?;
    let heat = handle_heat_trace(req)?;
    let ws = handle_worldsheet(req)?;
    Ok(serde_json::to_value(&serde_json::json!({
        "conventions": ConventionsManifest::default(),
        "geometry": geom,
        "topology": topo,
        "spectrum": spec,
        "heat_trace": heat,
        "worldsheet": ws,
    }))?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn api_sublevels_share_the_actual_quotient_and_full_homology() {
        for surface in ["mobius", "annulus", "double_cover", "klein"] {
            let request = serde_json::to_vec(&serde_json::json!({
                "surface": surface, "width": 0.8, "length": 4.5,
                "n_sigma": 3, "n_tau": 6,
            })).unwrap();
            let (_, _, bytes) = dispatch_api("POST", "/api/topology", &request).unwrap();
            let result: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
            let levels = result["sublevel_betti"]["levels"].as_array().unwrap();
            assert_eq!(result["sublevel_field"], "vertex_id_five_levels");
            assert_eq!(levels.len(), 5);
            for (i, level) in levels.iter().enumerate() {
                assert_eq!(level["threshold"].as_f64().unwrap(), i as f64 - 2.0);
            }
            assert_eq!(levels.last().unwrap()["betti"], result["homology"]["betti_z2"]);
            assert_eq!(levels.last().unwrap()["cells"], serde_json::json!([
                result["summary"]["vertices"], result["summary"]["edges"], result["summary"]["faces"],
            ]));
        }
    }

    #[test]
    fn api_handles_valid_mobius_and_rejects_singular_embedding() {
        let valid = serde_json::to_vec(&serde_json::json!({
            "surface": "mobius",
            "width": 0.8,
            "length": 4.5,
            "major_radius": 1.2,
            "half_twists": 1,
            "num_transport_loops": 1,
            "boundary_condition": "dirichlet",
            "twist_sector": "untwisted"
        }))
        .unwrap();
        let (st, _, body) = dispatch_api("POST", "/api/geometry", &valid).unwrap();
        assert_eq!(st, 200);
        let parsed: serde_json::Value = serde_json::from_slice(&body).unwrap();
        assert_eq!(parsed["transport"]["orientation_preserved"], false);

        // Singular wide strip W = 3.0 >= 2 * major_radius (1.0)
        let singular = serde_json::to_vec(&serde_json::json!({
            "surface": "mobius",
            "width": 3.0,
            "length": 6.0,
            "major_radius": 1.0,
            "half_twists": 1
        }))
        .unwrap();
        assert!(dispatch_api("POST", "/api/geometry", &singular).is_err());

        // Periodic BC on Mobius is invalid
        let bad_bc = serde_json::to_vec(&serde_json::json!({
            "surface": "mobius",
            "width": 1.0,
            "length": 3.0,
            "boundary_condition": "periodic"
        }))
        .unwrap();
        assert!(dispatch_api("POST", "/api/spectrum", &bad_bc).is_err());
    }
}
