# ADR 0002: Native Double-Double (106-Bit) Arithmetic Alongside IEEE-754 Binary64

## Status
Accepted

## Context
Evaluating worldsheet modular identities at small modular parameters ($t < 0.05$) and Mellin-Ewald determinant integrals in standard `f64` loses digits due to cancellation and slow product convergence, while linking external GMP/MPFR C libraries introduces platform-specific build fragility.

## Decision
Implement an original Dekker-Knuth double-double (`DdReal`, ~106-bit significand) and Neumaier compensated accumulator in `crosscap-types/src/dd_real.rs`, using Veltkamp splitting for deterministic cross-platform error-free products. Cross-check against an independent 80-digit Python `mpmath` oracle.

## Consequences
- Zero native C-library build dependencies for high-precision Rust computations.
- Enables direct quantitative precision-limit comparisons between `F64`, `F64Compensated`, and `DoubleDouble106`.
- Slower than native `f64` by roughly 8-15x, so `DdReal` is scoped to scalar traces, theta series, and quadrature rather than sparse FEM matrix assembly.
