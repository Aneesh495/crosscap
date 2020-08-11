# ADR 0008: Explicit Zero-Mode Collective Volume Provenance in Determinants

## Status
Accepted

## Context
Neumann untwisted scalar fields on flat strips possess a constant zero mode $\phi_0 = \mathrm{Area}^{-1/2}$, making $\det(\Delta) = 0$. Silently dropping the zero mode breaks comparisons between cover ($\mathrm{Area} = 2WL$) and quotient ($\mathrm{Area} = WL$).

## Decision
Introduce `ZeroModeConvention` in `crosscap-spectral/src/determinant.rs` recording `num_zero_modes`, `surface_area`, `excluded_from_det_prime`, and `omitted_volume_factor = sqrt(Area / (2*pi))`. Require the independent verifier (`crosscap-verify`) to reject any Neumann $m=0$ determinant record lacking valid zero-mode provenance.

## Consequences
- Every $\det'(\Delta)$ report explicitly documents the omitted collective-coordinate volume factor.
- Prevents silent zero-mode omission bugs via semantic negative control `NC04`.
