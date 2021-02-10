# Study S01: Quotient Holonomy, Seam Equivalence, and Extrinsic vs Intrinsic Transport

## Question and Hypothesis

We test whether shifting the cut coordinate $\tau_{\text{seam}}$ or reversing the strip gauge orientation along a Mobius quotient preserves all intrinsic homological and spectral invariants, while an extrinsic 3D ruled embedding breaks flatness ($K < 0$) and induces fiber-dependent Bishop holonomy absent on an upright cylinder.

## Methodology

1. Construct flat Mobius, Annulus, DoubleCover, and KleinBottle quotient domains in [quotient.rs](../../crates/crosscap-geometry/src/quotient.rs) and half-edge triangulations in [builders.rs](../../crates/crosscap-topology/src/builders.rs).
2. Vary seam coordinate $\tau_{\text{seam}} \in [0, L)$ and toggle odd-column triangulation gauge (`flip_odd_column_gauge`).
3. Contrast flat Levi-Civita connection against 3D `TwistedBand` embeddings using [transport.rs](../../crates/crosscap-geometry/src/transport.rs), [frenet_frame_bundle.rs](../../crates/crosscap-geometry/src/frenet_frame_bundle.rs), and [bishop_holonomy_flow.rs](../../crates/crosscap-geometry/src/bishop_holonomy_flow.rs).

## Findings

- **Seam and Gauge Invariance**: Both $\mathbb{Z}_2$ and integral Smith Normal Form homology, boundary loop counts ($b = 1$ on Mobius vs $b = 2$ on Annulus), and assembled Laplacian eigenvalues remain invariant under seam relocation (`H01`, confirmed across `acceptance` gates `G02`, `G03`).
- **Intrinsic $O(2)$ Return Matrix**: Parallel transport around the core loop of length $L$ returns the intrinsic $(\hat{e}_\sigma, \hat{e}_\tau)$ frame with diagonal transformation $\text{diag}(-1, +1)$ ($\det = -1$ in $O(2) \setminus SO(2)$) and ambient normal inversion $n(L) \cdot n(0) = -1$. After $2L$, orientation restores ($\det = +1$), with continuous off-center holonomy angle dispersion proportional to the enclosed integral $\int K\, dA$.
- **Singularity Rejection Limit**: Ruled embeddings with major radius $R \le W/2$ collapse $g_{\tau\tau} \to 0$ on the inner edge and are blocked by `DegenerateEmbedding` guards (`test rejects_singular_wide_mobius_strip`).
