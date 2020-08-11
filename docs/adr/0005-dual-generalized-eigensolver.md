# ADR 0005: Dual Generalized Eigensolver Strategy (Cholesky-Jacobi and Shift-Invert Lanczos)

## Status
Accepted

## Context
Small quotient meshes ($N \le 240$) benefit from full all-mode exact congruence diagonalization for determinant and verification checks, whereas finer meshes ($N > 240$) require sparse iterative extraction of the lowest modes.

## Decision
Use dense Cholesky congruence $L^{-1} K L^{-T}$ + cyclic Jacobi (cross-checked by Householder-QR) for $N \le 240$, and sparse preconditioned Shift-Invert Lanczos with two-pass $M$-reorthogonalization for $N > 240$.

## Consequences
- Machine-precision $M$-orthogonality and residual accuracy across all mesh sizes.
- Exact determinant log-det via Cholesky remains available without iterative truncation on diagnostic lattices.
