//! Independent semantic verifier for Crosscap evidence bundles.
//! Recomputes topological invariants, matrix residuals, parity multiplicities,
//! heat traces, zero-mode volume provenance, cutoff consistency, worldsheet P-duality,
//! and bounded Ising replay directly from raw saved artifacts.

pub mod controls;
pub mod convergence_audit;
pub mod cross_validation_matrix;
pub mod enclosure_checks;
pub mod replay_oracles;

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use crosscap_fem::{operator_spectral_residual_check, AssembledOperator};
use crosscap_spectral::{
    heat_trace_cover_images_dd, AnalyticMode, DeterminantComparisonReport, HeatTraceComparison,
};
use crosscap_topology::{compute_homology, HalfEdgeComplex};
use crosscap_types::{
    sha256_hex, AcceptanceBundle, BoundaryCondition, CrosscapError, DdReal, GateStatus, Result,
    SourceInputsManifest, SurfaceKind, TwistSector,
};
use crosscap_worldsheet::{
    hatted_eta_mobius_dd, ising_exact_enumeration, ChannelSweepReport, IsingBoundary,
    IsingComparisonReport,
};
use serde::{Deserialize, Serialize};

/// Saved raw topology record written by the engine for independent inspection.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SavedTopologyArtifact {
    pub label: String,
    pub complex: HalfEdgeComplex,
    pub expected_orientable: bool,
    pub expected_boundary_components: usize,
}

/// Saved raw FEM spectrum record including sparse operators and eigenvectors.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SavedSpectrumArtifact {
    pub label: String,
    pub operator: AssembledOperator,
    pub eigenvalues: Vec<f64>,
    pub eigenvectors: Vec<Vec<f64>>,
    pub analytic_modes: Vec<AnalyticMode>,
}

/// Outcome of a single independent verifier check.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VerifyCheckOutcome {
    pub check_id: String,
    pub passed: bool,
    pub detail: String,
}

/// Complete verification report returned by `crosscap-verify`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VerifyReport {
    pub evidence_dir: String,
    pub run_id: String,
    pub source_commit: String,
    pub passed: bool,
    pub checks: Vec<VerifyCheckOutcome>,
}

/// Independently verify an entire evidence bundle directory on disk.
pub fn verify_evidence_bundle(
    evidence_dir: &Path,
    expected_commit: Option<&str>,
) -> Result<VerifyReport> {
    if !evidence_dir.is_dir() {
        return Err(CrosscapError::VerificationRejected {
            gate: "bundle_root".into(),
            reason: format!("evidence directory does not exist: {}", evidence_dir.display()),
        });
    }

    let mut checks = Vec::new();

    // 1. Load and hash-check MANIFEST.json, SOURCE_INPUTS.json, ACCEPTANCE.json
    let manifest_bytes = fs::read(evidence_dir.join("MANIFEST.json"))?;
    let manifest: BTreeMap<String, String> = serde_json::from_slice(&manifest_bytes)?;

    let src_bytes = fs::read(evidence_dir.join("SOURCE_INPUTS.json"))?;
    let source_inputs: SourceInputsManifest = serde_json::from_slice(&src_bytes)?;

    let acc_bytes = fs::read(evidence_dir.join("ACCEPTANCE.json"))?;
    let acceptance: AcceptanceBundle = serde_json::from_slice(&acc_bytes)?;

    // Check expected commit if provided
    if let Some(exp) = expected_commit {
        if source_inputs.git_commit != exp || acceptance.source_commit != exp {
            return Err(CrosscapError::VerificationRejected {
                gate: "source_identity".into(),
                reason: format!(
                    "source commit mismatch: expected {exp}, got source_inputs={} acceptance={}",
                    source_inputs.git_commit, acceptance.source_commit
                ),
            });
        }
    }
    if acceptance.profile == "full" && source_inputs.git_dirty {
        return Err(CrosscapError::VerificationRejected {
            gate: "source_identity".into(),
            reason: "full acceptance bundle cannot be generated from a dirty git tree".into(),
        });
    }
    checks.push(VerifyCheckOutcome {
        check_id: "source_identity".into(),
        passed: true,
        detail: format!("commit {} profile {}", source_inputs.git_commit, acceptance.profile),
    });

    // Verify all declared SHA-256 digests in MANIFEST.json
    if manifest.is_empty() {
        return Err(CrosscapError::VerificationRejected {
            gate: "manifest_hashes".into(),
            reason: "MANIFEST.json is empty".into(),
        });
    }
    for (rel_path, expected_hash) in &manifest {
        let target = evidence_dir.join(rel_path);
        if !target.is_file() {
            return Err(CrosscapError::VerificationRejected {
                gate: "manifest_hashes".into(),
                reason: format!("missing declared artifact: {rel_path}"),
            });
        }
        let actual_hash = sha256_hex(&fs::read(&target)?);
        if &actual_hash != expected_hash {
            return Err(CrosscapError::VerificationRejected {
                gate: "manifest_hashes".into(),
                reason: format!(
                    "sha256 mismatch for {rel_path}: expected {expected_hash}, got {actual_hash}"
                ),
            });
        }
    }
    checks.push(VerifyCheckOutcome {
        check_id: "manifest_hashes".into(),
        passed: true,
        detail: format!("{} artifact SHA-256 digests verified", manifest.len()),
    });

    // Check acceptance gate statuses are all passed
    if acceptance.overall_status != GateStatus::Passed
        || acceptance.gates.iter().any(|g| g.status != GateStatus::Passed)
    {
        return Err(CrosscapError::VerificationRejected {
            gate: "acceptance_gates".into(),
            reason: "ACCEPTANCE.json contains non-passed gates".into(),
        });
    }

    // 2. Topology & Seam Verification (Rejects Untwisted Seam)
    let topo_files = collect_json_files(&evidence_dir.join("topology"))?;
    if topo_files.is_empty() {
        return Err(CrosscapError::VerificationRejected {
            gate: "G02_G03".into(),
            reason: "no topology artifacts found".into(),
        });
    }
    for path in &topo_files {
        let art: SavedTopologyArtifact = serde_json::from_slice(&fs::read(path)?)?;
        let hom = compute_homology(&art.complex)?;
        if hom.orientability.is_orientable() != art.expected_orientable {
            return Err(CrosscapError::VerificationRejected {
                gate: "G02_untwisted_seam".into(),
                reason: format!(
                    "{}: orientability mismatch (got {}, expected {})",
                    art.label,
                    hom.orientability.is_orientable(),
                    art.expected_orientable
                ),
            });
        }
        if hom.boundary_component_count != art.expected_boundary_components {
            return Err(CrosscapError::VerificationRejected {
                gate: "G02_boundary_cycles".into(),
                reason: format!(
                    "{}: boundary cycles {} != expected {}",
                    art.label, hom.boundary_component_count, art.expected_boundary_components
                ),
            });
        }
        if art.complex.surface_kind == SurfaceKind::Mobius && hom.orientability.is_orientable() {
            return Err(CrosscapError::VerificationRejected {
                gate: "G16_untwisted_seam".into(),
                reason: format!("{}: Mobius complex has untwisted orientable seam", art.label),
            });
        }
    }
    checks.push(VerifyCheckOutcome {
        check_id: "topology_homology".into(),
        passed: true,
        detail: format!("{} raw complexes verified independently", topo_files.len()),
    });

    // 3. Spectral Residuals, Parity Signs & Degeneracy Multiplicities
    let spec_files = collect_json_files(&evidence_dir.join("spectrum"))?;
    if spec_files.is_empty() {
        return Err(CrosscapError::VerificationRejected {
            gate: "G05_G06".into(),
            reason: "no spectrum artifacts found".into(),
        });
    }
    for path in &spec_files {
        let art: SavedSpectrumArtifact = serde_json::from_slice(&fs::read(path)?)?;
        if art.eigenvalues.is_empty() || art.eigenvalues.len() != art.eigenvectors.len() {
            return Err(CrosscapError::VerificationRejected {
                gate: "G06_empty_spectrum".into(),
                reason: format!("{}: empty or mismatched eigenpairs", art.label),
            });
        }
        for (idx, (&lam, vec)) in art.eigenvalues.iter().zip(art.eigenvectors.iter()).enumerate() {
            if !lam.is_finite() || vec.iter().any(|x| !x.is_finite()) {
                return Err(CrosscapError::VerificationRejected {
                    gate: "G06_nonfinite".into(),
                    reason: format!("{}: non-finite value at mode {idx}", art.label),
                });
            }
            let res = operator_spectral_residual_check(
                &art.operator.stiffness,
                &art.operator.mass,
                lam,
                vec,
            )?;
            if res > 1e-8 {
                return Err(CrosscapError::VerificationRejected {
                    gate: "G05_G06_residual".into(),
                    reason: format!("{}: mode {idx} residual {res:.3e} > 1e-8", art.label),
                });
            }
        }
        verify_analytic_modes_semantics(&art)?;
    }
    checks.push(VerifyCheckOutcome {
        check_id: "spectral_residuals_and_parity".into(),
        passed: true,
        detail: format!("{} spectrum bundles verified (residuals, parity signs, multiplicities)", spec_files.len()),
    });

    // 4. Heat Trace Independent Replay
    let heat_files = collect_json_files(&evidence_dir.join("heat_trace"))?;
    if heat_files.is_empty() {
        return Err(CrosscapError::VerificationRejected {
            gate: "G07".into(),
            reason: "no heat_trace artifacts found".into(),
        });
    }
    for path in &heat_files {
        let rep: HeatTraceComparison = serde_json::from_slice(&fs::read(path)?)?;
        if rep.points.is_empty() {
            return Err(CrosscapError::VerificationRejected {
                gate: "G07".into(),
                reason: "empty heat trace series".into(),
            });
        }
        for pt in &rep.points {
            let exact = heat_trace_cover_images_dd(rep.query, DdReal::from_f64(pt.t))?.to_f64();
            let rel = (exact - pt.mode_sum_f64).abs() / exact.abs().max(1e-30);
            if !exact.is_finite() || rel > 1e-10 {
                return Err(CrosscapError::VerificationRejected {
                    gate: "G07_heat_trace".into(),
                    reason: format!("t={}: independent trace {exact} vs mode_sum {} (rel={rel:.3e})", pt.t, pt.mode_sum_f64),
                });
            }
        }
    }
    checks.push(VerifyCheckOutcome {
        check_id: "heat_trace_replay".into(),
        passed: true,
        detail: format!("{} heat trace tables independently replayed", heat_files.len()),
    });

    // 5. Determinant Zero-Mode Provenance & Cutoff Consistency
    let det_files = collect_json_files(&evidence_dir.join("determinant"))?;
    if det_files.is_empty() {
        return Err(CrosscapError::VerificationRejected {
            gate: "G08_G09".into(),
            reason: "no determinant artifacts found".into(),
        });
    }
    for path in &det_files {
        let rep: DeterminantComparisonReport = serde_json::from_slice(&fs::read(path)?)?;
        verify_determinant_semantics(&rep)?;
    }
    checks.push(VerifyCheckOutcome {
        check_id: "determinant_zero_mode_and_cutoff".into(),
        passed: true,
        detail: format!("{} determinant comparisons verified", det_files.len()),
    });

    // 6. Worldsheet Open/Closed Channel Independent Verification
    let ws_files = collect_json_files(&evidence_dir.join("worldsheet"))?;
    if ws_files.is_empty() {
        return Err(CrosscapError::VerificationRejected {
            gate: "G10".into(),
            reason: "no worldsheet artifacts found".into(),
        });
    }
    for path in &ws_files {
        let sweep: ChannelSweepReport = serde_json::from_slice(&fs::read(path)?)?;
        if sweep.points.is_empty() {
            return Err(CrosscapError::VerificationRejected {
                gate: "G10".into(),
                reason: "empty worldsheet sweep".into(),
            });
        }
        for pt in &sweep.points {
            let t = DdReal::from_f64(pt.t_open);
            let l = DdReal::ONE / (DdReal::from_f64(4.0) * t);
            let open = (DdReal::ONE / hatted_eta_mobius_dd(t)?).to_f64();
            let closed = ((DdReal::TWO * t).sqrt() / hatted_eta_mobius_dd(l)?).to_f64();
            let rel_saved = (open - pt.open_oscillator_trace).abs() / open.abs().max(1e-30);
            let rel_dual = (open - closed).abs() / open.abs().max(1e-30);
            if rel_saved > 1e-12 || rel_dual > 1e-12 || pt.oscillator_rel_error_dd106 > 1e-24 {
                return Err(CrosscapError::VerificationRejected {
                    gate: "G10_worldsheet".into(),
                    reason: format!(
                        "t={}: worldsheet mismatch rel_saved={rel_saved:.3e} rel_dual={rel_dual:.3e} dd106={:.3e}",
                        pt.t_open, pt.oscillator_rel_error_dd106
                    ),
                });
            }
        }
    }
    checks.push(VerifyCheckOutcome {
        check_id: "worldsheet_p_duality".into(),
        passed: true,
        detail: format!("{} worldsheet sweeps verified", ws_files.len()),
    });

    // 7. Bounded Ising Replay
    let ising_files = collect_json_files(&evidence_dir.join("ising"))?;
    if ising_files.is_empty() {
        return Err(CrosscapError::VerificationRejected {
            gate: "G11".into(),
            reason: "no ising artifacts found".into(),
        });
    }
    for path in &ising_files {
        let rep: IsingComparisonReport = serde_json::from_slice(&fs::read(path)?)?;
        let replayed = ising_exact_enumeration(
            IsingBoundary::Mobius,
            rep.n_sigma,
            rep.n_tau,
            rep.beta,
            rep.mobius_transfer.coupling_j,
        )?;
        let rel = (replayed.log_z - rep.mobius_transfer.log_z).abs()
            / replayed.log_z.abs().max(1.0);
        if rel > 1e-11 {
            return Err(CrosscapError::VerificationRejected {
                gate: "G11_ising_replay".into(),
                reason: format!("Ising replay mismatch: rel={rel:.3e}"),
            });
        }
    }
    checks.push(VerifyCheckOutcome {
        check_id: "ising_bounded_replay".into(),
        passed: true,
        detail: format!("{} Ising exact comparisons replayed", ising_files.len()),
    });

    Ok(VerifyReport {
        evidence_dir: evidence_dir.display().to_string(),
        run_id: acceptance.run_id,
        source_commit: source_inputs.git_commit,
        passed: true,
        checks,
    })
}

fn verify_analytic_modes_semantics(art: &SavedSpectrumArtifact) -> Result<()> {
    let cfg = art.operator.config;
    if art.analytic_modes.is_empty() {
        return Err(CrosscapError::VerificationRejected {
            gate: "G06_empty_analytic".into(),
            reason: format!("{}: analytic_modes cannot be empty", art.label),
        });
    }
    let eta = cfg.twist_sector.sign_i32();
    let w = cfg.width;
    let l = cfg.length;

    for m in &art.analytic_modes {
        // Check reflection parity and longitudinal parity matching!
        if cfg.kind == SurfaceKind::Mobius {
            let expected_refl = match cfg.boundary_condition {
                BoundaryCondition::Neumann => {
                    if m.n % 2 == 0 { 1 } else { -1 }
                }
                BoundaryCondition::Dirichlet => {
                    if m.n == 0 {
                        return Err(CrosscapError::VerificationRejected {
                            gate: "G16_sign_error".into(),
                            reason: format!("{}: Dirichlet mode cannot have n=0", art.label),
                        });
                    }
                    if (m.n + 1) % 2 == 0 { 1 } else { -1 }
                }
                BoundaryCondition::Periodic => 1,
            };
            if m.reflection_parity != expected_refl {
                return Err(CrosscapError::VerificationRejected {
                    gate: "G16_sign_error".into(),
                    reason: format!(
                        "{}: mode (n={}, r={}) has reflection_parity {} != expected {}",
                        art.label, m.n, m.r_abs, m.reflection_parity, expected_refl
                    ),
                });
            }
            let tau_parity = if m.r_abs % 2 == 0 { 1 } else { -1 };
            if expected_refl * tau_parity != eta {
                return Err(CrosscapError::VerificationRejected {
                    gate: "G16_sign_error".into(),
                    reason: format!(
                        "{}: mode (n={}, r={}) violates parity matching rule for {:?}",
                        art.label, m.n, m.r_abs, cfg.twist_sector
                    ),
                });
            }
        }
        // Check exact real multiplicity (rejects double-counted r=0 degeneracy!)
        let expected_mult = if m.r_abs == 0 { 1 } else { 2 };
        if m.real_multiplicity != expected_mult {
            return Err(CrosscapError::VerificationRejected {
                gate: "G16_double_counted_degeneracy".into(),
                reason: format!(
                    "{}: mode (n={}, r={}) has real_multiplicity {} != expected {}",
                    art.label, m.n, m.r_abs, m.real_multiplicity, expected_mult
                ),
            });
        }
        // Recompute eigenvalue from integers
        let expected_lam = PI * PI
            * ((m.transverse_coeff_num as f64) / (w * w)
                + (m.longitudinal_coeff_num as f64) / (l * l));
        if (expected_lam - m.eigenvalue).abs() > 1e-10 * expected_lam.max(1.0) {
            return Err(CrosscapError::VerificationRejected {
                gate: "G06_eigenvalue_formula".into(),
                reason: format!(
                    "{}: mode (n={}, r={}) eigenvalue {} != exact {expected_lam}",
                    art.label, m.n, m.r_abs, m.eigenvalue
                ),
            });
        }
    }
    Ok(())
}

fn verify_determinant_semantics(rep: &DeterminantComparisonReport) -> Result<()> {
    let q = rep.query;
    let expects_zero_mode = matches!(
        (q.boundary_condition, q.twist_sector),
        (
            BoundaryCondition::Neumann | BoundaryCondition::Periodic,
            TwistSector::Untwisted
        )
    );
    let area = q.width * q.length;
    let expected_vol = if expects_zero_mode {
        (area / (2.0 * PI)).sqrt()
    } else {
        1.0
    };

    for det in [&rep.zeta_f64, &rep.zeta_dd106, &rep.cutoff_mode_sum, &rep.lattice_fem] {
        if !det.regulated_log_det_prime.is_finite() || !det.bare_log_det.is_finite() {
            return Err(CrosscapError::VerificationRejected {
                gate: "G08_G09_nonfinite".into(),
                reason: format!("{}: non-finite determinant value", det.method),
            });
        }
        if expects_zero_mode && det.mass == 0.0 {
            if det.zero_mode.num_zero_modes != 1
                || !det.zero_mode.excluded_from_det_prime
                || (det.zero_mode.omitted_volume_factor - expected_vol).abs() > 1e-10
            {
                return Err(CrosscapError::VerificationRejected {
                    gate: "G16_zero_mode_provenance".into(),
                    reason: format!(
                        "{}: discarded Neumann zero mode missing valid provenance (n0={}, excl={}, vol={}, expected_vol={})",
                        det.method,
                        det.zero_mode.num_zero_modes,
                        det.zero_mode.excluded_from_det_prime,
                        det.zero_mode.omitted_volume_factor,
                        expected_vol
                    ),
                });
            }
        }
    }

    // Verify cutoff subtraction is non-trivial and split invariance holds
    if rep.cutoff_mode_sum.cutoff_or_split <= 10.0
        || rep.cutoff_mode_sum.uv_counterterm_subtraction.abs() < 1e-6
    {
        return Err(CrosscapError::VerificationRejected {
            gate: "G16_mismatched_cutoff".into(),
            reason: "mode-cutoff determinant missing valid UV counterterm subtraction or cutoff scale".into(),
        });
    }
    if (rep.zeta_f64.cutoff_or_split - rep.zeta_dd106.cutoff_or_split).abs() > 1e-12 {
        return Err(CrosscapError::VerificationRejected {
            gate: "G16_mismatched_cutoff".into(),
            reason: "mismatched Mellin split cutoff between f64 and dd106 zeta determinants".into(),
        });
    }
    if rep.zeta_split_invariance_diff > 1e-10 {
        return Err(CrosscapError::VerificationRejected {
            gate: "G09_split_invariance".into(),
            reason: format!(
                "zeta split invariance violated: diff={}",
                rep.zeta_split_invariance_diff
            ),
        });
    }
    Ok(())
}

fn collect_json_files(dir: &Path) -> Result<Vec<std::path::PathBuf>> {
    if !dir.is_dir() {
        return Ok(Vec::new());
    }
    let mut files = Vec::new();
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        let path = entry.path();
        if path.is_file() && path.extension().and_then(|s| s.to_str()) == Some("json") {
            files.push(path);
        }
    }
    files.sort();
    Ok(files)
}
