# ADR 0010: Dual Ising Verification (Exact Enumeration + Transfer Matrix Parity Flip)

## Status
Accepted

## Context
Finite-lattice 2D Ising partition functions on Mobius strips shift non-trivially relative to cylinders due to seam spin reversal. A transfer-matrix implementation alone could harbor indexing errors in the reflection permutation $R_{\mathrm{flip}}$.

## Decision
Implement both an exact $2^{N_\sigma N_\tau}$ brute-force state enumeration oracle (strictly capped at 22 spins) and a scaled transfer-matrix trace evaluator $\mathrm{Tr}(R_{\mathrm{flip}} T^{N_\tau})$, plus an Onsager bulk integration check.

## Consequences
- Cross-checks Mobius, Cylinder, Torus, and Klein-bottle partition functions to $< 10^{-13}$ relative precision.
- Resource bounds prevent accidental exponential OOM on large spin lattices.
