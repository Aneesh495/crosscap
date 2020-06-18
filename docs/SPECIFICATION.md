# Crosscap Domain Specification and Frozen Conventions

## 1. Purpose and Physical Scope

Crosscap (`crosscap-lab`) is a computational mathematics and theoretical physics laboratory connecting the orientation reversal of a Mobius band to discrete algebraic topology, spectral geometry, Euclidean free-field partition functions, and the crosscap channel in unoriented worldsheet perturbation theory.

Scope boundaries are explicit and invariant:

1. **Three distinct mathematical objects**:
   - The **embedded 3D band** $M_{\mathrm{emb}} \subset \mathbb{R}^3$ with pullback metric $g_{\alpha\beta} = \partial_\alpha \mathbf{r} \cdot \partial_\beta \mathbf{r}$, non-zero extrinsic mean curvature $H$, and (in general) non-zero Gaussian curvature $K$ except for ruled developable strips.
   - The **intrinsic flat quotient** $M_{\mathrm{flat}} = (\mathbb{R} \times [0, W]) / \langle \gamma \rangle$ with flat Euclidean metric $ds^2 = d\sigma^2 + d\tau^2$, zero curvature, and global orientation reversal across the seam.
   - The **abstract Euclidean worldsheet** $(\Sigma, h)$ used in open-descendant string perturbation theory, where the Mobius strip appears as a genus-0 surface with one boundary and one crosscap ($\chi = 0$).
2. **Physical disclaimer**:
   - An ordinary macroscopic Mobius strip does not physically realize string theory, prove the Standard Model, or demonstrate quantum gravity.
   - The primary continuum model implemented here is a real free massive or massless scalar field on the flat cylinder quotient with explicit Dirichlet or Neumann boundary conditions and field twist $\eta \in \{+1, -1\}$.
   - Full unoriented string amplitudes additionally require target-space dimension selection ($D=26$ bosonic or $D=10$ superstring), $bc$ / $\beta\gamma$ worldsheet ghosts, integration over the real modular parameter, RNS spin structures, Chan-Paton gauge factors, and tadpole cancellation conditions. Those extensions are clearly isolated from the scalar determinant engine.

## 2. Frozen Coordinate and Quotient Conventions

Let $\sigma \in [0, W]$ denote the transverse coordinate across the strip width $W > 0$, and let $\tau \in \mathbb{R}$ denote the longitudinal coordinate on the universal cover.

### 2.1 Mobius Quotient and Orientation Double Cover

- **Mobius generator**:
  $$\gamma(\sigma, \tau) = (W - \sigma, \, \tau + L), \qquad L > 0$$
- **Square of the generator**:
  $$\gamma^2(\sigma, \tau) = (\sigma, \, \tau + 2L)$$
- **Fundamental domain**: $[0, W] \times [0, L]$ with seam identification $(\sigma, L) \sim (W - \sigma, 0)$. A user-configurable seam offset $\tau_{\mathrm{seam}} \in [0, L)$ moves the coordinate seam without changing intrinsic invariants.
- **Orientation double cover**: $\widetilde{M} = [0, W] \times [0, 2L]$ with periodic cylinder identification $(\sigma, 2L) \sim (\sigma, 0)$ and orientation-reversing deck involution $\iota(\sigma, \tau) = (W - \sigma, \tau + L \bmod 2L)$.
- **Boundary components**:
  - $\widetilde{M}$ has two disjoint boundary circles: $\sigma = 0$ and $\sigma = W$, each of length $2L$.
  - $M_{\mathrm{flat}} = \widetilde{M} / \langle \iota \rangle$ has one connected boundary circle of total length $2L$, formed by concatenating $\sigma = 0, \tau \in [0, L]$ with $\sigma = W, \tau \in [0, L]$.

### 2.2 Comparator Quotients

- **Annulus / Finite Cylinder**: $\gamma_{\mathrm{ann}}(\sigma, \tau) = (\sigma, \tau + L)$, orientable, two boundary components of length $L$, $\chi = 0$.
- **Klein Bottle**: $\gamma_1(\sigma, \tau) = (W - \sigma, \tau + L)$ and $\gamma_2(\sigma, \tau) = (\sigma + W, \tau)$, non-orientable, zero boundary components, $\chi = 0$, $H_1(K; \mathbb{Z}) = \mathbb{Z} \oplus \mathbb{Z}_2$.

### 2.3 Boundary Conditions, Field Twist, and Parity Sectors

A real scalar field $\phi(\sigma, \tau)$ on the double cover satisfies the twisted equivariance law:
$$\phi(\gamma(\sigma, \tau)) = \eta \, \phi(\sigma, \tau), \qquad \eta \in \{+1, -1\}$$
where $\eta = +1$ is the untwisted (ordinary) scalar on $M_{\mathrm{flat}}$ and $\eta = -1$ is the twisted scalar (section of the orientation bundle).

Transverse eigenfunctions on $[0, W]$:
- **Neumann** ($\partial_\sigma \phi = 0$ at $\sigma = 0, W$): $\chi_n^{(N)}(\sigma) = \cos\left(\frac{n\pi \sigma}{W}\right)$ for $n \in \mathbb{Z}_{\ge 0}$, reflection parity $\chi_n^{(N)}(W - \sigma) = (-1)^n \chi_n^{(N)}(\sigma)$.
- **Dirichlet** ($\phi = 0$ at $\sigma = 0, W$): $\chi_n^{(D)}(\sigma) = \sin\left(\frac{n\pi \sigma}{W}\right)$ for $n \in \mathbb{Z}_{\ge 1}$, reflection parity $\chi_n^{(D)}(W - \sigma) = (-1)^{n+1} \chi_n^{(D)}(\sigma)$.

Longitudinal eigenfunctions on $\tau \in [0, 2L]$ have wavevectors $k_r = \frac{r\pi}{L}$ for $r \in \mathbb{Z}$, transforming under $\tau \mapsto \tau + L$ by $(-1)^r$.
Parity matching yields:
- **Neumann**: $(-1)^{n+r} = \eta$
- **Dirichlet**: $(-1)^{n+1+r} = \eta$

Eigenvalues of $-\Delta = -(\partial_\sigma^2 + \partial_\tau^2)$:
$$\lambda_{n,r} = \left(\frac{n\pi}{W}\right)^2 + \left(\frac{r\pi}{L}\right)^2$$
with real multiplicity $1$ when $r = 0$ and $2$ when $r > 0$ (combining $+r$ and $-r$).

## 3. Acceptance Gates (G01 through G16)

| Gate | Requirement Summary |
|---|---|
| G01 | Source-linked quotient, double-cover and boundary derivations with valid fixtures |
| G02 | Independent orientation obstruction witness and correct boundary cycle/component counts |
| G03 | Chain identity and homology/Euler comparison across mesh and quotient changes |
| G04 | Embedded vs flat geometry separated; seam normals and frame transport correct |
| G05 | Mass/stiffness assembly and seam quotient agree with a separate matrix or tiny mesh oracle |
| G06 | Analytic parity/multiplicity and independent eigenvalue residuals with refinement series |
| G07 | Both heat trace methods agree within frozen numerical bounds |
| G08 | Neumann zero-mode and regulator changes behave as derived |
| G09 | Independently recomputed determinant ratios and error/cutoff diagnostics |
| G10 | Open-channel parity trace and separately justified crosscap channel verification |
| G11 | Cylinder/Klein comparators and an additional exact-checkable physics study |
| G12 | Twelve or more predeclared numerical or hypothesis comparisons with failures preserved |
| G13 | Live interactive quotient/cover/eigenmode lab verified end to end, including invalid input |
| G14 | At least ten written studies and a thesis, all numerical claims tied to exact run artifacts |
| G15 | Deterministic reproducible figures and documented limits across hardware/precision |
| G16 | Independent verifier rejects untwisted seam, sign error, double-counted degeneracy, discarded zero mode without provenance, and mismatched cutoff |
