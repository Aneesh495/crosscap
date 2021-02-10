# Study S04: FEM Convergence Hierarchy (P1, P2, P3, Chebyshev) and Naive Seam Failure

## Question and Hypothesis

Using symmetry-selected quotient projection $P^T A_{\text{raw}} P$ cleanly resolves Mobius parity eigenstates without spectral bias, whereas naive untwisted rectangle gluing (`NC04`) breaks convergence completely. Increasing basis degree from P1 ($O(h^2)$) through P2 ($O(h^4)$), P3 Lobatto ($O(h^6)$), and Shen-Chebyshev collocation must demonstrate corresponding exponential and super-algebraic acceleration.

## Methodology

1. Assemble matched P1 operators (`double_cover_proj.rs`) comparing untwisted/twisted quotient eigenvalues against double-cover projections (`+` and `-` deck parity projectors).
2. Run refinement ladders for quadratic P2 ([p2_fem.rs](../../crates/crosscap-fem/src/p2_fem.rs)), cubic Lobatto P3 ([p3_cubic_fem.rs](../../crates/crosscap-fem/src/p3_cubic_fem.rs)), and Shen-Chebyshev Galerkin ([spectral_collocation.rs](../../crates/crosscap-fem/src/spectral_collocation.rs)).
3. Cross-check Hellmann-Feynman scaling derivatives against degree $-2$ Euler homogeneity ([eigen_sensitivity.rs](../../crates/crosscap-fem/src/eigen_sensitivity.rs)).

## Findings

- **Quotient vs Double Cover Identity**: Projected P1 FEM eigenvalues match analytic parity sectors to second order $O(h^2)$ while spanning identical invariant eigenspaces to double-cover orthogonal decomposition (`NC04` proves naive untwisted seam gluing fails by $> 50\%$ on the twisted lowest sector).
- **Refinement Scaling Ladder**:
  - P1 triangular FEM converges monotonically at empirical order $\approx 2.0$.
  - P2 quadratic FEM achieves empirical convergence order $> 3.8$.
  - P3 Lobatto spectral elements attain order $> 5.5$ with sub-$10^{-6}$ eigenvalue error at $8$ elements.
  - Shen-Chebyshev Fourier collocation hits $< 10^{-10}$ relative eigenvalue error at `n_cheb = 16`.
- **Shape Sensitivity Limitation**: On rational aspect ratios hosting exact Pythagorean degeneracies (Study S06), single-eigenvalue finite differences require symmetric cluster averaging because degenerate subspaces split under asymmetric perturbation.
