# ADR 0007: Mellin-Ewald Split with Gauss-Legendre Quadrature for Zeta Determinants

## Status
Accepted

## Context
Evaluating $\log \det'(\Delta + m^2) = -\zeta'(0)$ via direct mode truncation mixes universal finite parts with quadratic and linear Weyl UV divergences. Naively integrating the heat trace over $(0, \infty)$ fails at small $m$ when Neumann zero modes are present or at $t \to 0^+$ due to $\sqrt{t}$ boundary singularities.

## Decision
Separate $n_0$ zero modes analytically (retaining $+n_0 \ln m^2$ for $m > 0$ and collective volume provenance for $m = 0$), split the Mellin integral at $t_0 > 0$, remove $\frac{a_0}{t} + \frac{a_{1/2}}{\sqrt{t}}$ on $(0, t_0]$ with exact closed-form `Ein(m^2 t_0)` and `erfc` primitives, and integrate the smooth remainder using composite 8-point Gauss-Legendre quadrature in `DdReal`.

## Consequences
- Split-point $t_0$ invariance holds to $< 10^{-12}$ across both Dirichlet and Neumann BCs and $m \ge 0$.
- Smoothly connects the $m \to 0^+$ massive limit to $\det'(\Delta)$ without numerical breakdown.
