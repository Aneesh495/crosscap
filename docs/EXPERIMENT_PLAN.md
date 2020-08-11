# Frozen Experiment Plan (`v1.0`)

## 1. Experimental Protocol & Freezing Policy

All hypotheses, baselines, aspect ratios, mesh refinement factors, boundary conditions, twist sectors, regulator families, precision profiles, and rejection criteria below are frozen before executing `make acceptance RUN_ID=<id> PROFILE=full`. Modifying any threshold or excluding a failing workload requires bumping the protocol version and preserving original evidence bundles.

## 2. Workloads and Parameter Grids

- **Aspect ratios** ($\rho = L/W$): `[0.6, 1.0, 1.4, 2.0, 2.5, 3.2]`
- **Mesh refinement series**: 4 levels (`1x, 2x, 3x, 4x` from `3x6` base grid for P1; `1x, 2x` for P2)
- **Surfaces**: `Mobius`, `Annulus`, `DoubleCover`, `KleinBottle`
- **Boundary conditions & twist sectors**: `Dirichlet`, `Neumann`, `Periodic` crossed with `Untwisted (+1)` and `Twisted (-1)`
- **Regulators & Precision Profiles**: Zeta Mellin-Ewald split (`F64` & `DoubleDouble106`), Weyl-subtracted mode cutoff (`F64Compensated`), finite-lattice Cholesky FEM (`F64`), plus Python 80-digit `mpmath` reference.
- **Ising study**: `3x4`, `3x5`, `4x4`, `4x5` exact enumeration vs transfer matrix at critical coupling $\beta_c = \frac{1}{2}\ln(1+\sqrt{2})$, plus width `4..7` scaling sweeps.

## 3. Predeclared Hypotheses (H01 through H13)

| ID | Hypothesis / Endpoint | Null / Baseline | Criterion |
|---|---|---|---|
| H01 | Orientability alters boundary component count independent of embedding | Annulus = 2 components | Mobius = 1 component |
| H02 | Parallel transport reverses normal after 1 loop and restores after 2 | Annulus 1-loop dot = +1 | 1-loop < -0.99, 2-loop > +0.99 |
| H03 | Field twist (-1) lifts Neumann ground state from 0 to $(\pi/L)^2$ | Untwisted $\lambda_0 = 0$ | $\lambda_0 > 0$ |
| H04 | Naive untwisted gluing fails on Mobius Neumann $n=1$ threshold | Correct quotient FEM | Error > 1.0 persists |
| H05 | Heat trace mode summation agrees with cover Poisson images | Cover image trace | Rel diff < $10^{-11}$ |
| H06 | Quotient P1 FEM achieves 2nd-order convergence across 4 refinements | Theoretical $p=2.0$ | Empirical $p > 1.85$ |
| H07 | Bare mode-cutoff determinants diverge across cutoffs without Weyl subtraction | Universal ratio | Bare drift > 10 when $\Lambda$ 4x |
| H08 | Direct `f64` open-channel product degrades at $t=0.015$ vs P-dual `DdReal` | P-dual `DdReal` | Precision loss preserved |
| H09 | Curved embedding metric alters eigenvalues relative to flat quotient | Flat quotient $\lambda_0$ | Shift > 0.05 at $W/R=0.71$ |
| H10 | Non-orientable seam lowers critical 2D Ising $\ln Z$ vs Cylinder | Cylinder $\ln Z$ | $\Delta \ln Z < 0$ |
| H11 | UV-free Mobius/Annulus determinant ratio matches between FEM and zeta | Continuum zeta ratio | $|\Delta| < 0.02$ |
| H12 | Cover-image Green's function matches FEM Helmholtz away from source | FEM Helmholtz solve | Mean rel diff < 0.05 |
| H13 | 5-pt FD bounds lowest Dirichlet mode from below while P1 FEM bounds above | Exact $\pi^2$ | FD < $\pi^2$ < FEM |

## 4. Profiles: Diagnostic vs Full

- `PROFILE=diagnostic`: runs all 16 gates and 7 negative controls on compact Ising lattices (`3x4, 3x5`).
- `PROFILE=full`: runs all 16 gates, 7 negative controls, extended Ising lattices (`3x5, 4x4, 4x5`), requires clean git tree (`git_dirty == false`), and requires external verification via `make verify`.
