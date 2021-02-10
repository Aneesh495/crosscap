# Walkthrough W01: Mobius Geometry, Quotient Complexes, and Differential Topology

## Purpose and Scope

This walkthrough guides interactive exploration and CLI verification of the foundational geometric and algebraic-topological layer of `crosscap-lab` across [crosscap-geometry](../../crates/crosscap-geometry/src/lib.rs) and [crosscap-topology](../../crates/crosscap-topology/src/lib.rs). It contrasts intrinsic flat quotient domains with 3D twisted bands, Meeks minimal surfaces, and the immersed Klein bottle comparator.

## Step 1: Construct and Verify Quotient Domains

Run the geometry and topology engine tests or invoke the CLI validation subcommand:

```bash
cargo test -p crosscap-geometry -p crosscap-topology
cargo run --release --bin crosscap -- validate --out artifacts/runs/walkthrough-w01
```

Key mathematical guarantees enforced in code:

1. **Flat Intrinsic Identification**: On a strip $[0, W] \times [0, L]$, the canonical Mobius quotient identifies $(\sigma, L) \sim (W - \sigma, 0)$. The deck transformation $\gamma(\sigma, \tau) = (W - \sigma, \tau + L)$ satisfies $\gamma^2(\sigma, \tau) = (\sigma, \tau + 2L)$, matching an orientable double-cover strip of length $2L$ via [quotient.rs](../../crates/crosscap-geometry/src/quotient.rs).
2. **Singularity Guards**: Any ruled twisted band (`EmbeddingProfile::TwistedBand`) with major radius $R \le W/2$ is rejected deterministically by `DegenerateEmbedding` before coordinate sampling or matrix assembly.
3. **Intrinsic vs Extrinsic Frame Transport**: Along the centerline $\sigma = W/2$, the ambient 3D Darboux frame maps $e_\sigma \mapsto -e_\sigma$ and $n \mapsto -n$, whereas $e_\tau$ stays unchanged, giving a $\text{diag}(-1, +1)$ tangent return matrix with $\det = -1$ in $O(2)$ and ambient $n(L) \cdot n(0) = -1$ ([frenet_frame_bundle.rs](../../crates/crosscap-geometry/src/frenet_frame_bundle.rs)). After two full loops ($2L$), parallel transport returns with $+1$ determinant and fiber-dependent Gauss-Bonnet holonomy dispersion computed by [bishop_holonomy_flow.rs](../../crates/crosscap-geometry/src/bishop_holonomy_flow.rs).

## Step 2: Inspect Algebraic Homology, Stiefel-Whitney $w_1$, and $Pin^-$ Bordism

Using the live Web UI or `topology` / `hodge` endpoints:

- **Euler Characteristic and Boundaries**: Both Mobius strip ($b = 1$ boundary component of period $2L$) and Annulus ($b = 2$ boundary components of period $L$) yield $\chi = V - E + F = 0$, while the Klein bottle yields $b = 0, \chi = 0$.
- **Integral vs Mod-2 Homology**: Over $\mathbb{Z}_2$, the Mobius strip and Annulus share Betti numbers $(1, 1, 0)$, separated only by boundary component count and non-trivial Stiefel-Whitney first obstruction class $[w_1] \neq 0 \in H^1(M; \mathbb{Z}_2)$ verified in [cohomology.rs](../../crates/crosscap-topology/src/cohomology.rs). For the closed Klein bottle, Smith Normal Form recovers $H_1(K; \mathbb{Z}) \cong \mathbb{Z} \oplus \mathbb{Z}_2$ and Alexander-Whitney cup product evaluation proves non-alternating diagonal pairing alongside Wu's formula $w_1^2 \equiv w_2 \equiv 0 \pmod 2$ in [cohomology_ring.rs](../../crates/crosscap-topology/src/cohomology_ring.rs).
- **Minimal CW, Forman Morse, and $Pin^-$ Structures**: The Arf-Brown-Kervaire $\mathbb{Z}/8\mathbb{Z}$ classification produces invariant classes $\{-2, 0, +2\} \pmod 8$ across the four $Pin^-$ quadratic enhancements of the Klein bottle ([spin_pin_bordism.rs](../../crates/crosscap-topology/src/spin_pin_bordism.rs)).

## Step 3: Explore Minimal Surfaces and Knot Invariants

Switch the Web UI viewport dropdown to `Meeks Minimal Strip (H=0)` and open the `Steklov, Flow & Minimal` tab to inspect:

- Vanishing mean curvature $H = 0$ and exact antipodal identification $X(-1/\bar{z}) = X(z)$ computed in [minimal_mobius.rs](../../crates/crosscap-geometry/src/minimal_mobius.rs).
- Calugareanu-White conservation $Lk = Tw + Wr$ across odd and even half-twist bands ($k \in \{0, 1, 2, 3, 5\}$) verified in [mobius_knot_invariants.rs](../../crates/crosscap-geometry/src/mobius_knot_invariants.rs).
