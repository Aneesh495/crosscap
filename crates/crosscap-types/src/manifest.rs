//! Source-bound evidence schemas, frozen convention manifests, and SHA-256 hashing.

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;

/// Frozen mathematical convention specification recorded into every evidence bundle.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConventionsManifest {
    pub schema_version: String,
    pub quotient_generator: String,
    pub double_cover_period: String,
    pub seam_identification: String,
    pub neumann_parity_rule: String,
    pub dirichlet_parity_rule: String,
    pub open_channel_modulus: String,
    pub oscillator_parity_sign: String,
    pub zero_mode_convention: String,
    pub euler_characteristic_formula: String,
}

impl Default for ConventionsManifest {
    fn default() -> Self {
        Self {
            schema_version: "crosscap-conventions-v1".into(),
            quotient_generator: "gamma(sigma, tau) = (W - sigma, tau + L)".into(),
            double_cover_period: "gamma^2(sigma, tau) = (sigma, tau + 2L)".into(),
            seam_identification: "(sigma, L) ~ (W - sigma, 0)".into(),
            neumann_parity_rule: "(-1)^(n + r) = eta, n >= 0, r in Z".into(),
            dirichlet_parity_rule: "(-1)^(n + 1 + r) = eta, n >= 1, r in Z".into(),
            open_channel_modulus: "q_open = exp(-2*pi*t), tau_M = 1/2 + i*t".into(),
            oscillator_parity_sign: "Omega alpha_n Omega^(-1) = (-1)^n alpha_n (NN)".into(),
            zero_mode_convention: "exclude n=0,r=0 in det' with collective volume sqrt(Area/(2*pi))".into(),
            euler_characteristic_formula: "chi = V - E + F".into(),
        }
    }
}

/// Gate verification status.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GateStatus {
    Passed,
    Failed,
    Blocked,
    Unverified,
}

/// Single acceptance gate evaluation record.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GateRecord {
    pub gate_id: String,
    pub requirement: String,
    pub implementation_ref: String,
    pub test_or_campaign: String,
    pub artifact_path: String,
    pub observed_summary: String,
    pub threshold_summary: String,
    pub status: GateStatus,
}

/// Frozen source-input manifest capturing executable commit, file digests, and conventions.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SourceInputsManifest {
    pub run_id: String,
    pub profile: String,
    pub git_commit: String,
    pub git_dirty: bool,
    pub conventions: ConventionsManifest,
    pub file_sha256: BTreeMap<String, String>,
    pub generated_at_utc: String,
}

/// Execution environment metadata.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct EnvironmentRecord {
    pub os: String,
    pub arch: String,
    pub cpu_count: usize,
    pub rust_profile: String,
    pub hostname: String,
}

/// Top-level acceptance summary bundle.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AcceptanceBundle {
    pub run_id: String,
    pub profile: String,
    pub source_commit: String,
    pub overall_status: GateStatus,
    pub gates: Vec<GateRecord>,
    pub artifact_sha256: BTreeMap<String, String>,
}

/// Compute lowercase hex SHA-256 digest of arbitrary byte slice.
pub fn sha256_hex(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    let digest = hasher.finalize();
    let mut out = String::with_capacity(64);
    for b in digest {
        use std::fmt::Write;
        let _ = write!(&mut out, "{b:02x}");
    }
    out
}

/// Compute SHA-256 of canonical JSON serialization of any Serialize value.
pub fn canonical_json_sha256<T: Serialize>(value: &T) -> crate::error::Result<String> {
    let bytes = serde_json::to_vec(value)?;
    Ok(sha256_hex(&bytes))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sha256_matches_known_vector() {
        assert_eq!(
            sha256_hex(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
    }
}
