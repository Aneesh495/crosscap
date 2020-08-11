# ADR 0001: Separate Intrinsic Flat Quotient, 3D Embedding, and Abstract Worldsheet

## Status
Accepted

## Context
Discussions of non-orientable strips frequently conflate the intrinsic flat quotient metric $ds^2 = d\sigma^2 + d\tau^2$, the pullback metric $g_{\alpha\beta}$ of an embedded band in $\mathbb{R}^3$, and the abstract worldsheet in unoriented string perturbation theory.

## Decision
Represent `QuotientDomain`, `EmbeddingProfile`, and worldsheet modular functions (`modular.rs`) as separate types and modules. Provide an explicit `use_pullback_metric` toggle in `FemAssemblyConfig` and record metric distortion and curvature diagnostics independently.

## Consequences
- Intrinsic spectral theorems and double-cover projections are never contaminated by embedding curvature.
- Embedded 3D bands show explicit metric stretching and non-zero Gaussian curvature except in flat cylinders or developable ruled strips.
- Worldsheet disclaimers and omitted string-amplitude ingredients remain structurally explicit.
