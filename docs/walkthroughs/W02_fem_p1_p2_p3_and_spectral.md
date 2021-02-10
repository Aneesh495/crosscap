# Walkthrough W02: Quotient Finite Elements, Hodge Forms, and Higher-Order Solvers

## Purpose and Scope

This walkthrough documents the numerical PDE and spectral discretization architecture implemented in [crosscap-fem](../../crates/crosscap-fem/src/lib.rs). It walks through matched projection operators, convergence ladders across P1, P2, P3, and Chebyshev-Fourier discretizations, Steklov Dirichlet-to-Neumann boundaries, and negative controls.

## Step 1: Algebraic Quotient Projection $P^T A_{\text{raw}} P$

On an unprojected planar rectangle mesh, seam column $\tau = L$ must map cleanly back to $\tau = 0$ with transverse mirror reversal $\sigma \mapsto W - \sigma$ and field sign $\eta \in \{+1, -1\}$:

1. Read [assembly.rs](../../crates/crosscap-fem/src/assembly.rs) to see how sparse projection $P \in \mathbb{R}^{N_{\text{raw}} \times N_{\text{quot}}}$ stitches degrees of freedom without introducing directional bias along diagonals (`alternating_diagonals: true`).
2. Compare against `assemble_naive_untwisted_faulty`, which omits the transverse reversal and drives negative control `NC04` (verified in acceptance checks). Faulty untwisted gluing fails to converge toward any Mobius parity mode and collapses eigenvalues to an untwisted annulus.

## Step 2: Convergence Hierarchy (P1 through Chebyshev)

Execute the discretization solvers:

```bash
cargo test -p crosscap-fem -- double_cover p2_fem p3_cubic_fem spectral_collocation
```

Expected theoretical and observed orders:

- **P1 Triangular FEM** ([double_cover_proj.rs](../../crates/crosscap-fem/src/double_cover_proj.rs)): Second-order $O(h^2)$ eigenvalue convergence matching double-cover parity projection cleanly across untwisted and twisted sectors.
- **P2 Quadratic FEM** ([p2_fem.rs](../../crates/crosscap-fem/src/p2_fem.rs)): Fourth-order $O(h^4)$ convergence rate on smooth eigenvalues.
- **P3 Lobatto Spectral Elements** ([p3_cubic_fem.rs](../../crates/crosscap-fem/src/p3_cubic_fem.rs)): Sixth-order $O(h^6)$ convergence rate reaching sub-$10^{-8}$ error with 8 elements.
- **Shen-Chebyshev Fourier Collocation** ([spectral_collocation.rs](../../crates/crosscap-fem/src/spectral_collocation.rs)): Exponential convergence reaching $< 10^{-10}$ relative eigenvalue error at `n_cheb = 16`.

## Step 3: Exterior Calculus, Steklov Boundary Operators, and Plate Bending

Explore additional variational operators built atop the quotient complex:

- **DEC Hodge 1-Laplacian and Nedelec Cavity** ([hodge_laplacian.rs](../../crates/crosscap-fem/src/hodge_laplacian.rs), [nedelec_edge.rs](../../crates/crosscap-fem/src/nedelec_edge.rs)): Exact zero-mode nullspace dimension matching discrete $b_1 = 1$ on Mobius and Klein quotients.
- **Steklov Boundary DtN Operator** ([steklov_modes.rs](../../crates/crosscap-fem/src/steklov_modes.rs)): Boundary Schur complement $S = K_{BB} - K_{BI} K_{II}^{-1} K_{IB}$ matching analytic parity eigenvalues $k_r \tanh(k_r W / 2)$ and $k_r \coth(k_r W / 2)$. Invoke directly from the CLI via `cargo run --release --bin crosscap -- steklov`.
- **Ciarlet-Raviart Biharmonic Plate** ([biharmonic_plate.rs](../../crates/crosscap-fem/src/biharmonic_plate.rs)): Confirms hinged Navier eigenvalue identity $\mu_k = \lambda_k^2$ to $< 10^{-10}$.
- **Poiseuille Stokes Channel Flow** ([stokes_darcy_strip.rs](../../crates/crosscap-fem/src/stokes_darcy_strip.rs)): Confirms nodal exactness ($< 10^{-11}$) for even parity Poiseuille profiles across the twisted seam.
