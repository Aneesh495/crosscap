//! Required integrated walkthrough:
//! 1. Follow one frame around a twisted Mobius band (1 loop reverses normal, 2 loops restores).
//! 2. Switch from embedded 3D shape to intrinsic flat quotient and inspect pullback vs flat metric.
//! 3. Compare Dirichlet and Neumann mode parity and untwisted vs twisted spectra.
//! 4. Reproduce the open/closed channel-identity curve including numerical error and SVG plot.

use std::fs;
use std::path::Path;
use crosscap_fem::{assemble_p1_quotient, FemAssemblyConfig, GeneralizedEigenSolver};
use crosscap_geometry::{EmbeddingProfile, ParallelTransportEngine, QuotientDomain};
use crosscap_spectral::{enumerate_analytic_modes, SpectralQuery};
use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use crosscap_worldsheet::channel_identity_sweep;
use serde::Serialize;
use crate::svg_export::render_channel_identity_svg;

#[derive(Debug, Serialize)]
pub struct WalkthroughReport {
    pub step1_frame_transport_one_loop_normal_dot: f64,
    pub step1_frame_transport_two_loop_normal_dot: f64,
    pub step2_embedded_max_flatness_deviation: f64,
    pub step2_flat_quotient_max_flatness_deviation: f64,
    pub step2_embedded_vs_flat_first_eigenvalue_shift: f64,
    pub step3_dirichlet_untwisted_lowest: Vec<f64>,
    pub step3_neumann_untwisted_lowest: Vec<f64>,
    pub step3_neumann_twisted_lowest: Vec<f64>,
    pub step4_max_channel_rel_err_dd106: f64,
    pub step4_svg_path: String,
}

pub fn execute_integrated_walkthrough(out_dir: &Path, run_id: &str) -> Result<WalkthroughReport> {
    fs::create_dir_all(out_dir)?;
    let width = 0.8;
    let length = 2.0 * std::f64::consts::PI * 1.4;
    let dom = QuotientDomain::mobius(width, length)?;
    let emb = EmbeddingProfile::TwistedBand {
        major_radius: 1.4,
        half_twists: 1,
    };

    // Step 1: Frame transport around 1 loop and 2 loops
    let tr1 = ParallelTransportEngine::transport_longitudinal(dom, emb, 0.5 * width, 1, 64)?;
    let tr2 = ParallelTransportEngine::transport_longitudinal(dom, emb, 0.5 * width, 2, 64)?;

    // Step 2: Embedded 3D band vs Intrinsic flat quotient comparison
    let diag_emb = emb.diagnose(dom, 8, 24)?;
    let diag_flat = EmbeddingProfile::IntrinsicFlat.diagnose(dom, 8, 24)?;

    let cfg_flat = FemAssemblyConfig::mobius_flat(
        width,
        length,
        8,
        24,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    );
    let mut cfg_emb = cfg_flat;
    cfg_emb.embedding = emb;
    let eig_flat = GeneralizedEigenSolver::solve(&assemble_p1_quotient(cfg_flat)?, 4)?;
    let eig_emb = GeneralizedEigenSolver::solve(&assemble_p1_quotient(cfg_emb)?, 4)?;
    let shift = (eig_emb.eigenvalues[0] - eig_flat.eigenvalues[0]).abs();

    // Step 3: Dirichlet vs Neumann mode parity & twist sector comparison
    let (_, d_un) = enumerate_analytic_modes(
        SpectralQuery {
            kind: SurfaceKind::Mobius,
            width,
            length,
            boundary_condition: BoundaryCondition::Dirichlet,
            twist_sector: TwistSector::Untwisted,
        },
        60.0,
    )?;
    let (_, n_un) = enumerate_analytic_modes(
        SpectralQuery {
            kind: SurfaceKind::Mobius,
            width,
            length,
            boundary_condition: BoundaryCondition::Neumann,
            twist_sector: TwistSector::Untwisted,
        },
        60.0,
    )?;
    let (_, n_tw) = enumerate_analytic_modes(
        SpectralQuery {
            kind: SurfaceKind::Mobius,
            width,
            length,
            boundary_condition: BoundaryCondition::Neumann,
            twist_sector: TwistSector::Twisted,
        },
        60.0,
    )?;

    // Step 4: Worldsheet channel identity sweep + raw CSV + SVG figure
    let ts = [0.06, 0.1, 0.18, 0.3, 0.5, 0.85, 1.4, 2.5, 4.0];
    let sweep = channel_identity_sweep(&ts, 1.2)?;
    let svg = render_channel_identity_svg(&sweep, run_id);
    let svg_path = out_dir.join("channel_identity.svg");
    fs::write(&svg_path, svg)?;
    fs::write(
        out_dir.join("worldsheet_sweep.json"),
        serde_json::to_vec_pretty(&sweep)?,
    )?;
    fs::write(
        out_dir.join("transport_1loop.json"),
        serde_json::to_vec_pretty(&tr1)?,
    )?;

    let report = WalkthroughReport {
        step1_frame_transport_one_loop_normal_dot: tr1.normal_dot_product,
        step1_frame_transport_two_loop_normal_dot: tr2.normal_dot_product,
        step2_embedded_max_flatness_deviation: diag_emb.max_flatness_deviation,
        step2_flat_quotient_max_flatness_deviation: diag_flat.max_flatness_deviation,
        step2_embedded_vs_flat_first_eigenvalue_shift: shift,
        step3_dirichlet_untwisted_lowest: d_un.into_iter().take(6).collect(),
        step3_neumann_untwisted_lowest: n_un.into_iter().take(6).collect(),
        step3_neumann_twisted_lowest: n_tw.into_iter().take(6).collect(),
        step4_max_channel_rel_err_dd106: sweep.max_mobius_osc_rel_err,
        step4_svg_path: svg_path.display().to_string(),
    };
    fs::write(
        out_dir.join("walkthrough_report.json"),
        serde_json::to_vec_pretty(&report)?,
    )?;
    Ok(report)
}
