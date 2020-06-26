# Numerical Contracts and Tolerance Profiles

## 1. Precision Tiers

Crosscap enforces explicit precision provenance on every numerical output:

1. `F64` (IEEE-754 binary64, unit roundoff $u = 2^{-53} \approx 1.11 \times 10^{-16}$): used for mesh coordinates, FEM assembly, Lanczos/Jacobi eigensolvers, and interactive WebGL2 vertex buffers.
2. `F64Compensated` (Neumaier compensated summation): used for inner products, heat-trace mode summations, and discrete lattice averages to prevent order-dependent drift.
3. `DoubleDouble106` (native Dekker-Knuth double-double, ~106-bit significand, $u \approx 4.93 \times 10^{-32}$): used for high-precision Jacobi theta / Dedekind eta worldsheet channel transforms, small-$t$ vs large-$t$ Mellin split determinant regularization, and ill-conditioned aspect-ratio boundary checks.
4. Independent Python 80-digit `mpmath` / `Decimal` oracle: used in differential verification outside the Rust binary.

## 2. Frozen Tolerance Derivation

Tolerances are derived prior to experiment execution from the operator condition number $\kappa$ and unit roundoff $u$:
$$\tau_{\mathrm{residual}} = \min(10^{-7}, \, 1000 \cdot \kappa \cdot u), \qquad \tau_{\mathrm{spectral}} = \min(10^{-6}, \, 10^4 \cdot \kappa \cdot u)$$

For worldsheet modular identities over the justified modulus domain $t \in [0.05, 5.0]$:
- `F64` channel relative tolerance: $10^{-11}$
- `DoubleDouble106` channel relative tolerance: $10^{-24}$

For P1 FEM mesh refinement across $h, h/2, h/4, h/8$:
- Theoretical eigenvalue convergence rate: $O(h^2)$ ($p = 2.0$)
- Minimum accepted empirical rate on smooth eigenmodes: $p_{\min} = 1.85$

## 3. Units and Regularization Conventions

- Lengths $W, L$ carry unit $\ell$; eigenvalues $\lambda_{n,r}$ carry unit $\ell^{-2}$; heat-kernel parameter $t$ carries unit $\ell^2$; mass regulator $m$ carries unit $\ell^{-1}$.
- Bare cutoff-dependent $\log \det_\Lambda(\Delta + m^2)$ is never compared across distinct topologies without subtracting local Weyl area/perimeter terms or forming cutoff-independent ratios / zeta-regularized values.
- Neumann zero-mode ($n=0, r=0$) exclusion is always tagged with the omitted collective-coordinate volume factor $\sqrt{\mathrm{Area}(M) / (2\pi)}$.
