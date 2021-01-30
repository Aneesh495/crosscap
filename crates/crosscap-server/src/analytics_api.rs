//! Advanced REST diagnostics handlers for WKB semiclassical quantization,
//! scaled Prufer Sturm-Liouville spectra, Z_k parafermion Klein duality,
//! c=1 Cardy/Ishibashi orientifold consistency, and heat-kernel Weyl invariants.

use crosscap_spectral::{
    extract_heat_invariants, sturm_liouville_1d::solve_prufer_sturm_liouville,
    wkb_semiclassical::compare_wkb_vs_exact_prufer, SpectralQuery,
};
use crosscap_types::{BoundaryCondition, CrosscapError, Result, SurfaceKind, TwistSector};
use crosscap_worldsheet::{
    boundary_state_ishibashi::{verify_u1_cardy_ishibashi_consistency, CircleOrientifold},
    parafermion_mobius::analyze_parafermion_klein_duality,
};
use serde::{Deserialize, Serialize};
use crate::handlers::LabRequest;

/// Summary payload returned by `/api/wkb`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WkbEndpointResponse {
    pub width: f64,
    pub barrier_amp: f64,
    pub boundary_condition: String,
    pub asymptotic_high_mode_rel_err: f64,
    pub lowest_exact_eigenvalues: Vec<f64>,
    pub lowest_wkb_eigenvalues: Vec<f64>,
    pub rel_errors: Vec<f64>,
}

/// Summary payload returned by `/api/sturm-liouville`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SturmLiouvilleEndpointResponse {
    pub width: f64,
    pub barrier_amp: f64,
    pub boundary_condition: String,
    pub exact_flat_comparison_max_rel_err: f64,
    pub eigenvalues: Vec<f64>,
    pub prufer_end_angles: Vec<f64>,
    pub reflection_parities: Vec<i32>,
}

/// Summary payload returned by `/api/parafermion`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ParafermionEndpointResponse {
    pub level_k: usize,
    pub central_charge: f64,
    pub modular_t: f64,
    pub kleinz_direct: f64,
    pub kleinz_dual: f64,
    pub klein_duality_rel_err: f64,
    pub num_primaries: usize,
    pub primary_weights: Vec<f64>,
}

/// Summary payload returned by `/api/cardy-ishibashi`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CardyEndpointResponse {
    pub rational_p: usize,
    pub num_primaries: usize,
    pub orientifold: String,
    pub max_integrality_defect: f64,
    pub p_squared_equals_c_defect: f64,
    pub annulus_multiplicities_head: Vec<i64>,
    pub mobius_multiplicities_head: Vec<i64>,
}

/// Parse strip boundary condition string cleanly for analytic handlers.
fn parse_strip_bc(s: Option<&str>) -> Result<BoundaryCondition> {
    match s.unwrap_or("dirichlet").to_lowercase().as_str() {
        "dirichlet" | "periodic" => Ok(BoundaryCondition::Dirichlet),
        "neumann" => Ok(BoundaryCondition::Neumann),
        other => Err(CrosscapError::InvalidParameter {
            name: "boundary_condition".into(),
            reason: format!("expected dirichlet or neumann, got '{other}'"),
        }),
    }
}

/// Parse orientifold projection mode from surface/twist parameters.
fn parse_orientifold(req: &LabRequest) -> CircleOrientifold {
    match req.twist_sector.as_deref().unwrap_or("untwisted").to_lowercase().as_str() {
        "twisted" | "-1" | "minus" | "o2" => CircleOrientifold::O2Shifted,
        _ => CircleOrientifold::O1Standard,
    }
}

/// Handle `/api/wkb` comparing Bohr-Sommerfeld + Langer WKB vs scaled Prufer shooting.
pub fn handle_wkb(req: &LabRequest) -> Result<WkbEndpointResponse> {
    let bc = parse_strip_bc(req.boundary_condition.as_deref())?;
    let barrier = req.seam_tau.unwrap_or(4.0).abs().clamp(0.0, 40.0);
    let n_modes = req.mode_index.unwrap_or(8).clamp(4, 24);
    let rep = compare_wkb_vs_exact_prufer(req.width, barrier, bc, n_modes)?;

    Ok(WkbEndpointResponse {
        width: rep.width,
        barrier_amp: rep.barrier_amp,
        boundary_condition: format!("{:?}", rep.boundary_condition),
        asymptotic_high_mode_rel_err: rep.asymptotic_high_mode_rel_err,
        lowest_exact_eigenvalues: rep.modes.iter().map(|m| m.exact_prufer_lambda).collect(),
        lowest_wkb_eigenvalues: rep.modes.iter().map(|m| m.wkb_lambda).collect(),
        rel_errors: rep.modes.iter().map(|m| m.rel_diff).collect(),
    })
}

/// Handle `/api/sturm-liouville` solving scaled Prufer shooting on `[0, width]`.
pub fn handle_sturm_liouville(req: &LabRequest) -> Result<SturmLiouvilleEndpointResponse> {
    let bc = parse_strip_bc(req.boundary_condition.as_deref())?;
    let barrier = req.seam_tau.unwrap_or(0.0).abs().clamp(0.0, 40.0);
    let n_modes = req.mode_index.unwrap_or(6).clamp(1, 24);
    let rep = solve_prufer_sturm_liouville(req.width, barrier, bc, n_modes)?;

    Ok(SturmLiouvilleEndpointResponse {
        width: rep.width,
        barrier_amp: rep.barrier_amp,
        boundary_condition: format!("{:?}", rep.boundary_condition),
        exact_flat_comparison_max_rel_err: rep.exact_flat_comparison_max_rel_err,
        eigenvalues: rep.modes.iter().map(|m| m.eigenvalue).collect(),
        prufer_end_angles: rep.modes.iter().map(|m| m.prufer_end_angle).collect(),
        reflection_parities: rep.modes.iter().map(|m| m.reflection_parity).collect(),
    })
}

/// Handle `/api/parafermion` evaluating Z_k Kac-Peterson string functions & Klein S-duality.
pub fn handle_parafermion(req: &LabRequest) -> Result<ParafermionEndpointResponse> {
    let level_k = (req.half_twists.unwrap_or(3).unsigned_abs() as usize).clamp(2, 6);
    let modular_t = req.mass.unwrap_or(0.75).clamp(0.15, 4.0);
    let rep = analyze_parafermion_klein_duality(level_k, modular_t)?;

    Ok(ParafermionEndpointResponse {
        level_k: rep.level_k,
        central_charge: rep.central_charge,
        modular_t: rep.modular_t,
        kleinz_direct: rep.kleinz_direct,
        kleinz_dual: rep.kleinz_dual,
        klein_duality_rel_err: rep.klein_duality_rel_err,
        num_primaries: rep.primary_weights.len(),
        primary_weights: rep.primary_weights.iter().map(|&(_, _, h)| h).collect(),
    })
}

/// Handle `/api/cardy-ishibashi` verifying P^2 = C and integer annulus/Mobius fusion rules.
pub fn handle_cardy_ishibashi(req: &LabRequest) -> Result<CardyEndpointResponse> {
    let p = req.mode_index.unwrap_or(2).clamp(1, 16);
    let ori = parse_orientifold(req);
    let rep = verify_u1_cardy_ishibashi_consistency(p, ori)?;

    Ok(CardyEndpointResponse {
        rational_p: rep.rational_p,
        num_primaries: rep.num_primaries,
        orientifold: format!("{:?}", rep.orientifold),
        max_integrality_defect: rep.max_integrality_defect,
        p_squared_equals_c_defect: rep.p_squared_equals_c_defect,
        annulus_multiplicities_head: rep.annulus_multiplicities_head,
        mobius_multiplicities_head: rep.mobius_multiplicities_head,
    })
}

/// Handle `/api/heat-invariants` extracting Minakshisundaram-Pleijel `(a_0, a_{1/2}, a_1)`.
pub fn handle_heat_invariants(req: &LabRequest) -> Result<serde_json::Value> {
    let kind = match req.surface.to_lowercase().as_str() {
        "mobius" => SurfaceKind::Mobius,
        "annulus" | "cylinder" => SurfaceKind::Annulus,
        "double_cover" | "doublecover" => SurfaceKind::DoubleCover,
        "klein" | "klein_bottle" | "kleinbottle" => SurfaceKind::KleinBottle,
        other => {
            return Err(CrosscapError::InvalidParameter {
                name: "surface".into(),
                reason: format!("unknown surface '{other}'"),
            })
        }
    };
    let bc = if kind == SurfaceKind::KleinBottle {
        BoundaryCondition::Periodic
    } else {
        parse_strip_bc(req.boundary_condition.as_deref())?
    };
    let twist = match req.twist_sector.as_deref().unwrap_or("untwisted").to_lowercase().as_str() {
        "twisted" | "-1" | "minus" => TwistSector::Twisted,
        _ => TwistSector::Untwisted,
    };
    let query = SpectralQuery {
        kind,
        width: req.width,
        length: req.length,
        boundary_condition: bc,
        twist_sector: twist,
    };
    let inv = extract_heat_invariants(query)?;
    Ok(serde_json::to_value(inv)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base_req() -> LabRequest {
        LabRequest {
            surface: "mobius".into(),
            width: 1.0,
            length: 2.4,
            major_radius: Some(0.9),
            half_twists: Some(1),
            seam_tau: Some(0.0),
            boundary_condition: Some("dirichlet".into()),
            twist_sector: Some("untwisted".into()),
            n_sigma: Some(8),
            n_tau: Some(24),
            mode_index: Some(6),
            mass: Some(0.75),
            use_pullback_metric: Some(false),
            num_transport_loops: Some(2),
        }
    }

    #[test]
    fn analytics_api_handlers_produce_valid_mathematical_reports() {
        let mut req = base_req();
        req.mode_index = Some(10);
        req.seam_tau = Some(4.0);
        let wkb = handle_wkb(&req).unwrap();
        assert!(wkb.asymptotic_high_mode_rel_err < 1e-2);
        assert_eq!(wkb.lowest_exact_eigenvalues.len(), 10);

        req.seam_tau = Some(0.0);
        let sl = handle_sturm_liouville(&req).unwrap();
        assert!(sl.exact_flat_comparison_max_rel_err < 1e-9);

        req.half_twists = Some(3);
        let pf = handle_parafermion(&req).unwrap();
        assert!((pf.central_charge - 0.8).abs() < 1e-12);
        assert!(pf.klein_duality_rel_err < 1e-12);

        req.mode_index = Some(3);
        let cardy = handle_cardy_ishibashi(&req).unwrap();
        assert!(cardy.p_squared_equals_c_defect < 1e-11);
        assert!(cardy.max_integrality_defect < 1e-11);

        let heat = handle_heat_invariants(&req).unwrap();
        assert!(heat["a0_rel_error"].as_f64().unwrap() < 1e-3);
    }
}
