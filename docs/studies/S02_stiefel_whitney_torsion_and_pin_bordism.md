# Study S02: Algebraic Obstructions, Integral Torsion, and Pin Bordism of Non-Orientable Strips

## Question and Hypothesis

Whereas Mobius strips and flat annuli share vanishing Euler characteristic $\chi = 0$ and isomorphic $\mathbb{Z}_2$ Betti tuples $(1, 1, 0)$, algebraic topology must separate orientability cleanly through the first Stiefel-Whitney class $[w_1]$, integral SNF torsion ($H_1(K; \mathbb{Z}) \cong \mathbb{Z} \oplus \mathbb{Z}_2$), Klein $\mathbb{Z}_2$ cup products, and $Pin^-$ Arf-Brown-Kervaire $\mathbb{Z}/8\mathbb{Z}$ invariants.

## Methodology

1. Assemble explicit simplicial chain complexes and Alexander-Whitney mod-2 cup products in [cohomology.rs](../../crates/crosscap-topology/src/cohomology.rs), [cohomology_ring.rs](../../crates/crosscap-topology/src/cohomology_ring.rs), and [alexander_duality.rs](../../crates/crosscap-topology/src/alexander_duality.rs).
2. Verify double-cover direct-sum equivariant splitting and covering transfer `Tr * pi^* = 2 * Id` in [spectral_sequence_cover.rs](../../crates/crosscap-topology/src/spectral_sequence_cover.rs).
3. Cross-validate against independent pure-Python GF(2) reduction and ABK Gaussian sums in [topology_invariants.py](../../python/crosscap_lab/topology_invariants.py).

## Findings

- **Cohomological Separation (`G03`, `NC01`)**: The Mobius strip and Klein bottle exhibit non-cobounding Stiefel-Whitney cocycles ($[w_1] \neq 0$, pairing $1 \pmod 2$ on odd longitudinal loops), whereas an untwisted faulty glue returns $[w_1] = 0$ with two boundaries and triggers rejection of `NC01`.
- **Klein Cup Product and Wu Formula**: Evaluating Alexander-Whitney products on triangulated Klein bottle meshes yields a symmetric bilinear intersection matrix over $\mathbb{Z}_2$ with non-vanishing diagonal self-cup ($u \smile u \neq 0$), directly contrasting skew-symmetric orientable surfaces while honoring Wu's identity $w_1^2 \equiv w_2 \equiv \chi(K) \equiv 0 \pmod 2$.
- **Forman Morse Collapses and $Pin^-$ Classes**: Greedy lower-star collapses in [morse_smale_strip.rs](../../crates/crosscap-topology/src/morse_smale_strip.rs) satisfy strong Morse inequalities with exact $\chi = 0$, while the four $Pin^-$ structures of $K$ populate Arf-Brown-Kervaire residues $\{-2, 0, +2\} \pmod 8$.
