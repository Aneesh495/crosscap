# ADR 0006: Deck-Involution Mirrored Triangulation on Double Cover

## Status
Accepted

## Context
A uniform diagonal orientation `/` on `[0, W] x [0, 2L]` is not symmetric under the deck involution $\iota(\sigma, \tau) = (W - \sigma, \tau + L)$, introducing $O(h^2)$ triangulation asymmetry between quotient FEM and projected double-cover FEM at high modes.

## Decision
Use `/` diagonals on the first sheet $\tau \in [0, L]$ and mirrored `\` diagonals on the second sheet $\tau \in [L, 2L]$ when assembling the `DoubleCover` comparison mesh in `crosscap-fem/src/assembly.rs`.

## Consequences
- Makes $\iota$ an exact discrete automorphism of the double-cover triangulation.
- Quotient FEM and projected double-cover FEM agree to $< 10^{-9}$ across all modes rather than only asymptotically as $h \to 0$.
