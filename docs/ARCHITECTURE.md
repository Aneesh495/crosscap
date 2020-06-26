# Crosscap System Architecture

## 1. Crate and Module Responsibility Split

```
crosscap-types       Typed units, DdReal 106-bit arithmetic, tolerance profiles, SHA-256 manifests
       |
crosscap-geometry    Quotient domain, double-cover lift, 3D embeddings, pullback metric, frame transport
       |
crosscap-topology    Half-edge complex, boundary cycles, chain matrices, Z2/SNF homology, obstruction witness
       |
crosscap-fem         CSR/dense matrices, P1 FEM & FD assembly, seam projection, Cholesky/Jacobi/Lanczos solver
       |
crosscap-spectral    Analytic mode sectors, heat traces (mode & cover images), zeta/cutoff determinants
       |
crosscap-worldsheet  Open-channel parity trace, P-transform crosscap channel, exact 2D Ising & cover correlators
       |
       +--> crosscap-verify   Independent semantic verifier & negative controls (separate binary)
       +--> crosscap-server   Bounded HTTP/REST lab backend serving WebGL2 UI
       +--> crosscap-cli      Reproducible CLI for figures, sweeps, walkthroughs, and acceptance
```

## 2. Independent Verification Boundary

`crosscap-verify` does not call the high-level campaign summarizer. It reads raw saved meshes, stiffness/mass triplets, eigenmodes, and series tables from disk, recomputes residuals, homology, mode multiplicities, heat traces, and worldsheet modular identities independently, and performs bounded replay checks.

## 3. Resource and Concurrency Bounds

- Mesh construction enforces `n_sigma <= 200`, `n_tau <= 400`, `max_vertices = 250_000`.
- Exact Ising state enumeration is bounded to `n_spins <= 22`; larger strips use exact transfer-matrix sector evaluation.
- HTTP lab server uses a fixed bounded worker pool and rejects oversized or degenerate parameters with HTTP 400 structured errors.
