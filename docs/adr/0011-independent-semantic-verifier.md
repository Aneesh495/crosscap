# ADR 0011: Separate Independent Semantic Verifier Binary and Hash-Recomputed Negative Controls

## Status
Accepted

## Context
A test suite that shares its result-generation pipeline with its pass/fail assertions can mask systemic defects (e.g. a flipped sign or untwisted seam used consistently in both assembly and summary).

## Decision
Isolate `crosscap-verify` as a separate binary (`crates/crosscap-verify`) that reads raw meshes, sparse matrices, eigenvectors, and series JSON from disk, recomputes residuals, homology, mode parity, heat traces, and worldsheet identities independently, and validates against 7 semantic negative controls whose SHA-256 hashes are recomputed after corruption.

## Consequences
- Valid SHA-256 hashes never fool the verifier when physics or topology semantics are broken.
- Enforces strict separation between campaign execution (`crosscap`) and audit (`crosscap-verify`).
