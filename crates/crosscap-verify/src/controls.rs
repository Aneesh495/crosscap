//! Semantic negative-control suite invoking the real `crosscap-verify` subprocess
//! on hash-recomputed mutated copies of a valid evidence bundle.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use crosscap_spectral::DeterminantComparisonReport;
use crosscap_topology::{build_untwisted_seam_faulty_mobius, MeshSpec};
use crosscap_types::{sha256_hex, CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::{SavedSpectrumArtifact, SavedTopologyArtifact};

/// Record of one executed semantic negative control via real subprocess invocation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NegativeControlOutcome {
    pub control_id: String,
    pub mutation_description: String,
    pub verifier_binary: String,
    pub exit_code: Option<i32>,
    pub rejected_as_expected: bool,
    pub stderr_excerpt: String,
}

/// Run all 6 semantic negative controls against `valid_evidence` using `verifier_bin` subprocess.
/// Each control copies the evidence bundle to `scratch_root/<control_id>`, applies a semantic
/// corruption, RECOMPUTES valid SHA-256 hashes in MANIFEST.json (except the raw corruption test),
/// and asserts `crosscap-verify` rejects it with a nonzero exit code and semantic diagnostic.
pub fn run_semantic_negative_controls(
    valid_evidence: &Path,
    scratch_root: &Path,
    verifier_bin: &Path,
) -> Result<Vec<NegativeControlOutcome>> {
    if !verifier_bin.is_file() {
        return Err(CrosscapError::Io(format!(
            "verifier binary not found at {}",
            verifier_bin.display()
        )));
    }
    if scratch_root.exists() {
        fs::remove_dir_all(scratch_root)?;
    }
    fs::create_dir_all(scratch_root)?;

    let controls: Vec<(&str, &str, fn(&Path) -> Result<()>, Vec<&str>)> = vec![
        (
            "NC01_untwisted_seam",
            "Replace Mobius half-edge complex with untwisted-seam mesh and recompute MANIFEST.json hashes",
            mutate_untwisted_seam,
            vec!["untwisted", "orientable"],
        ),
        (
            "NC02_parity_sign_error",
            "Flip mode reflection_parity sign on Dirichlet mode and recompute MANIFEST.json hashes",
            mutate_parity_sign_error,
            vec!["sign_error", "reflection_parity"],
        ),
        (
            "NC03_double_counted_degeneracy",
            "Double-count r=0 mode multiplicity (1 -> 2) and recompute MANIFEST.json hashes",
            mutate_double_counted_degeneracy,
            vec!["double_counted_degeneracy", "real_multiplicity"],
        ),
        (
            "NC04_discarded_zero_mode_no_provenance",
            "Clear Neumann m=0 zero-mode provenance (excluded=false) and recompute MANIFEST.json hashes",
            mutate_discarded_zero_mode,
            vec!["zero_mode", "provenance"],
        ),
        (
            "NC05_mismatched_cutoff",
            "Set mismatched Mellin split cutoff between f64 and dd106 determinants and recompute hashes",
            mutate_mismatched_cutoff,
            vec!["mismatched", "cutoff"],
        ),
        (
            "NC06_corrupt_checksum_without_rehash",
            "Corrupt spectrum artifact bytes without updating MANIFEST.json",
            mutate_corrupt_bytes,
            vec!["sha256 mismatch"],
        ),
    ];

    let mut outcomes = Vec::with_capacity(controls.len());
    for (id, desc, mutator, expected_keywords) in controls {
        let dir = scratch_root.join(id);
        copy_dir_recursive(valid_evidence, &dir)?;
        mutator(&dir)?;

        let out = Command::new(verifier_bin)
            .arg("--evidence")
            .arg(&dir)
            .output()?;
        let code = out.status.code();
        let stderr = String::from_utf8_lossy(&out.stderr).to_string();
        let stdout = String::from_utf8_lossy(&out.stdout).to_string();
        let combined = format!("{stderr}\n{stdout}").to_lowercase();
        let has_semantic_reason = expected_keywords
            .iter()
            .any(|kw| combined.contains(&kw.to_lowercase()));
        let rejected = !out.status.success() && has_semantic_reason;

        outcomes.push(NegativeControlOutcome {
            control_id: id.into(),
            mutation_description: desc.into(),
            verifier_binary: verifier_bin.display().to_string(),
            exit_code: code,
            rejected_as_expected: rejected,
            stderr_excerpt: stderr.trim().chars().take(240).collect(),
        });
    }

    // Also test source commit mismatch via --expected-commit flag!
    let out_commit = Command::new(verifier_bin)
        .arg("--evidence")
        .arg(valid_evidence)
        .arg("--expected-commit")
        .arg("000000000000000000000000000000000000dead")
        .output()?;
    let stderr_commit = String::from_utf8_lossy(&out_commit.stderr).to_string();
    outcomes.push(NegativeControlOutcome {
        control_id: "NC07_source_commit_mismatch".into(),
        mutation_description: "Invoke verifier with mismatched --expected-commit".into(),
        verifier_binary: verifier_bin.display().to_string(),
        exit_code: out_commit.status.code(),
        rejected_as_expected: !out_commit.status.success()
            && stderr_commit.to_lowercase().contains("commit mismatch"),
        stderr_excerpt: stderr_commit.trim().chars().take(240).collect(),
    });

    Ok(outcomes)
}

fn mutate_untwisted_seam(dir: &Path) -> Result<()> {
    let topo_file = first_json_in(&dir.join("topology"))?;
    let mut art: SavedTopologyArtifact = serde_json::from_slice(&fs::read(&topo_file)?)?;
    let spec = MeshSpec::mobius(art.complex.width, art.complex.length, 4, 8);
    art.complex = build_untwisted_seam_faulty_mobius(spec)?;
    fs::write(&topo_file, serde_json::to_vec_pretty(&art)?)?;
    recompute_manifest(dir)
}

fn mutate_parity_sign_error(dir: &Path) -> Result<()> {
    let spec_file = first_json_in(&dir.join("spectrum"))?;
    let mut art: SavedSpectrumArtifact = serde_json::from_slice(&fs::read(&spec_file)?)?;
    if let Some(m) = art.analytic_modes.first_mut() {
        m.reflection_parity = -m.reflection_parity;
    }
    fs::write(&spec_file, serde_json::to_vec_pretty(&art)?)?;
    recompute_manifest(dir)
}

fn mutate_double_counted_degeneracy(dir: &Path) -> Result<()> {
    let spec_file = first_json_in(&dir.join("spectrum"))?;
    let mut art: SavedSpectrumArtifact = serde_json::from_slice(&fs::read(&spec_file)?)?;
    if let Some(m) = art.analytic_modes.iter_mut().find(|m| m.r_abs == 0) {
        m.real_multiplicity = 2;
    } else if let Some(m) = art.analytic_modes.first_mut() {
        m.real_multiplicity += 1;
    }
    fs::write(&spec_file, serde_json::to_vec_pretty(&art)?)?;
    recompute_manifest(dir)
}

fn mutate_discarded_zero_mode(dir: &Path) -> Result<()> {
    let det_files = all_json_in(&dir.join("determinant"))?;
    // Find Neumann m=0 file if present, otherwise pick first and make it Neumann untwisted m=0
    let target = det_files
        .iter()
        .find(|p| p.to_string_lossy().contains("neumann"))
        .cloned()
        .unwrap_or_else(|| det_files[0].clone());
    let mut rep: DeterminantComparisonReport = serde_json::from_slice(&fs::read(&target)?)?;
    rep.zeta_f64.zero_mode.excluded_from_det_prime = false;
    rep.zeta_f64.zero_mode.num_zero_modes = 0;
    fs::write(&target, serde_json::to_vec_pretty(&rep)?)?;
    recompute_manifest(dir)
}

fn mutate_mismatched_cutoff(dir: &Path) -> Result<()> {
    let det_file = first_json_in(&dir.join("determinant"))?;
    let mut rep: DeterminantComparisonReport = serde_json::from_slice(&fs::read(&det_file)?)?;
    rep.zeta_f64.cutoff_or_split *= 1.5;
    fs::write(&det_file, serde_json::to_vec_pretty(&rep)?)?;
    recompute_manifest(dir)
}

fn mutate_corrupt_bytes(dir: &Path) -> Result<()> {
    let spec_file = first_json_in(&dir.join("spectrum"))?;
    let mut bytes = fs::read(&spec_file)?;
    bytes.extend_from_slice(b"\n ");
    fs::write(&spec_file, bytes)?;
    Ok(())
}

fn recompute_manifest(dir: &Path) -> Result<()> {
    let manifest_path = dir.join("MANIFEST.json");
    let old: BTreeMap<String, String> = serde_json::from_slice(&fs::read(&manifest_path)?)?;
    let mut updated = BTreeMap::new();
    for rel in old.keys() {
        let data = fs::read(dir.join(rel))?;
        updated.insert(rel.clone(), sha256_hex(&data));
    }
    fs::write(&manifest_path, serde_json::to_vec_pretty(&updated)?)?;
    Ok(())
}

fn first_json_in(dir: &Path) -> Result<PathBuf> {
    let list = all_json_in(dir)?;
    list.into_iter().next().ok_or_else(|| {
        CrosscapError::Io(format!("no json files found in {}", dir.display()))
    })
}

fn all_json_in(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    for entry in fs::read_dir(dir)? {
        let p = entry?.path();
        if p.is_file() && p.extension().and_then(|s| s.to_str()) == Some("json") {
            files.push(p);
        }
    }
    files.sort();
    Ok(files)
}

fn copy_dir_recursive(src: &Path, dst: &Path) -> Result<()> {
    fs::create_dir_all(dst)?;
    for entry in fs::read_dir(src)? {
        let entry = entry?;
        let p = entry.path();
        let target = dst.join(entry.file_name());
        if p.is_dir() {
            copy_dir_recursive(&p, &target)?;
        } else {
            fs::copy(&p, &target)?;
        }
    }
    Ok(())
}
