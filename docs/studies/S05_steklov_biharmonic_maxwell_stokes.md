# Study S05: Boundary Steklov DtN Operators, Biharmonic Plates, Maxwell Cavities, and Stokes Flow

## Question and Hypothesis

Extending scalar quotient operators to vector cavities, fourth-order thin plates, and boundary Dirichlet-to-Neumann (DtN) Schur maps tests whether twisted seam holonomy consistently reshapes higher-order and boundary-coupled spectra.

## Methodology

1. Compute Steklov boundary spectrum via interior Schur elimination $S = K_{BB} - K_{BI} K_{II}^{-1} K_{IB}$ in [steklov_modes.rs](../../crates/crosscap-fem/src/steklov_modes.rs) and verify Calderon symmetric positivity in [dtn_calderon.rs](../../crates/crosscap-fem/src/dtn_calderon.rs).
2. Solve hinged Navier Kirchhoff-Love biharmonic eigenvalues $\Delta^2 u = \mu u$ via Ciarlet-Raviart mixed reduction ([biharmonic_plate.rs](../../crates/crosscap-fem/src/biharmonic_plate.rs)).
3. Analyze TE/TM electromagnetic cutoffs ([maxwell_cavity_2d.rs](../../crates/crosscap-fem/src/maxwell_cavity_2d.rs)) and axial Poiseuille Stokes channel flow ([stokes_darcy_strip.rs](../../crates/crosscap-fem/src/stokes_darcy_strip.rs)).

## Findings

- **Steklov $\tanh / \coth$ Parity Alternation**: Along the single Mobius boundary curve, even longitudinal wavenumbers $k_r = \pi r / L$ couple to $\tanh(k_r W / 2)$ when $\eta = +1$, while odd $r$ select $\coth(k_r W / 2)$; FEM Schur eigenvalues match exact formulas across the lowest $4$ modes to $< 5\%$.
- **Biharmonic Spectral Squaring**: Ciarlet-Raviart eigenvalues match squared P1 Dirichlet Laplace eigenvalues $\mu_k = \lambda_k^2$ identically to $< 10^{-10}$ across both untwisted and twisted sectors.
- **EM TEM Gap and Nodal Poiseuille Exactness**: Twisted gauge parity lifts the static TEM Neumann mode ($\lambda_0 = 0$) by $(\pi / L)^2$, while even parabolic Poiseuille flow $u(\sigma) = \frac{G}{2\mu} \sigma (W - \sigma)$ is recovered by quotient P1 elements to nodal machine accuracy ($< 10^{-11}$) with zero flux loss across the twisted seam.
