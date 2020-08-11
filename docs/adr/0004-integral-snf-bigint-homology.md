# ADR 0004: Integral Smith Normal Form Over BigInt Alongside F2 Homology

## Status
Accepted

## Context
Over $\mathbb{Z}_2$, torsion information disappears ($2 \equiv 0 \pmod 2$), obscuring the distinction between orientable and non-orientable homology groups such as $H_1(K; \mathbb{Z}) = \mathbb{Z} \oplus \mathbb{Z}_2$ vs $H_1(K; \mathbb{Z}_2) = \mathbb{Z}_2^2$, and $H_1(M, \partial M; \mathbb{Z}) = \mathbb{Z}_2$.

## Decision
Implement exact $\mathbb{F}_2$ Gaussian elimination AND exact integral Smith Normal Form over `num_bigint::BigInt` in `crosscap-topology/src/homology.rs`, computing both absolute $(M)$ and relative $(M, \partial M)$ homology as well as local-coefficient twisted homology $H_*(M; \mathbb{Z}^w)$.

## Consequences
- Intermediate integer entries never overflow 64-bit integers on refined meshes.
- Torsion invariant factors explicitly distinguish Klein bottle, Mobius strip, and Annulus algebraically.
- SNF cost grows super-linearly with complex size, so full SNF is run on moderate topological complexes while $\mathbb{F}_2$ and Euler/obstruction BFS scale to finer grids.
