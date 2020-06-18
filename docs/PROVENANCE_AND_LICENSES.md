# Dependency Policy and Provenance

## 1. Original Core Policy

All topological representations (half-edge complexes, seam maps, orientation obstruction traversal, chain/boundary matrices, $\mathbb{Z}_2$ and $\mathbb{Z}$ Smith Normal Form homology), finite-element / finite-difference assembly, quotient projection operators, double-double precision arithmetic, separation-of-variables spectral evaluators, heat kernels, regulated determinant evaluators, open/closed worldsheet channel transformations, exact Ising enumeration/transfer-matrix routines, cover-image correlators, and the independent semantic verifier are authored natively in this repository.

External dependencies provide only standard serialization, CLI parsing, hashing, parallelism, arbitrary-precision reference arithmetic (for independent differential checks), and build/test tooling.

## 2. Distinction from Related Repositories

- `calabi` (Kotlin/C SIMD): computes Ricci-flat Kahler metrics on compact Calabi-Yau projective hypersurfaces via Donaldson's balanced metric iterations and Picard-Fuchs mirror symmetry. It does not implement non-orientable flat quotients, orientation double covers, Mobius boundary cycles, crosscap parity traces, or scalar determinant/Ising studies.
- `lucent` / visualization utilities: general numerical graphing does not implement half-edge non-orientable complexes, seam gauge invariance, frame reversal transport, or crosscap worldsheet channel checks.

## 3. Dependency Inventory

| Component | Dependency | License | Role |
|---|---|---|---|
| Rust core | `serde`, `serde_json` | MIT / Apache-2.0 | Typed JSON artifact serialization |
| Rust core | `sha2` | MIT / Apache-2.0 | SHA-256 content addressing for manifests |
| Rust core | `thiserror`, `anyhow` | MIT / Apache-2.0 | Structured error taxonomy |
| Rust core | `clap` | MIT / Apache-2.0 | CLI command dispatch |
| Rust core | `rayon` | MIT / Apache-2.0 | Bounded parallel mesh/spectrum sweeps |
| Rust core | `num-bigint` | MIT / Apache-2.0 | Exact integer arithmetic for Smith Normal Form |
| Python oracle | `mpmath` (or stdlib `decimal`) | BSD-3-Clause | Independent 80-digit analytic reference oracle |
| Python tests | `pytest`, `ruff`, `mypy` | MIT / Apache-2.0 | Differential test and static analysis harness |
| Web build | TypeScript, `bun`, Playwright | Apache-2.0 / MIT | Interactive WebGL2 lab build and E2E verification |
| Diagrams | Graphviz (`dot`) | EPL-1.0 | Deterministic SVG diagram rendering |
