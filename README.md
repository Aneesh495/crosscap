# Crosscap (`crosscap-lab`)

**Mobius geometry, discrete algebraic topology, spectral determinants, and unoriented worldsheet computation.**

Crosscap is a computational mathematics and theoretical physics laboratory connecting the non-orientable identification of a Mobius strip to:

1. **Quotient and Double-Cover Geometry**: Separating the intrinsic flat quotient $M_{\mathrm{flat}} = (\mathbb{R} \times [0, W]) / \langle \gamma \rangle$, its orientation double cover $\widetilde{M}$, and 3D embeddings $M_{\mathrm{emb}} \subset \mathbb{R}^3$ via pullback metrics, frame transport, and curvature analysis.
2. **Half-Edge Topology and Homology**: Computing boundary cycles, signed incidence matrices, orientation obstruction witnesses, Euler characteristics, $\mathbb{Z}_2$ homology, and integral Smith Normal Form homology (including torsion on Klein bottle comparators).
3. **Matched FEM/FD Operators and Spectral Geometry**: Assembling seam-constrained Dirichlet and Neumann Laplacians on quotient meshes, solving generalized eigenproblems, and verifying mode parity and refinement convergence against independent separation-of-variables derivations.
4. **Heat Kernels, Regulated Determinants, and Worldsheet Traces**: Comparing mode sums against double-cover image projections, handling Neumann zero-mode collective-coordinate volumes explicitly, evaluating open-channel parity traces $\mathrm{Tr}_{\mathrm{open}}(\Omega q^{L_0 - c/24})$ against closed crosscap-channel transforms, and checking exact 2D Ising partition functions on Mobius lattices.
5. **Interactive WebGL2 Lab and Independent Verifier**: Exploring 3D frame transport, seam gauges, nodal eigenmodes, and spectral curves live in the browser alongside an independent semantic verifier (`crosscap-verify`).

## Physical Scope

An ordinary Mobius strip does not physically realize string theory, prove the Standard Model, or establish quantum gravity. This repository studies a real free scalar field on flat quotient surfaces with explicit boundary conditions and isolated worldsheet channel identities, carefully distinguishing scalar determinants from full string amplitudes with ghosts, modular measures, spin structures, and tadpole constraints.

## Quick Start

```sh
make bootstrap
make doctor
make build
make test
make demo
make lab
```

See [docs/SPECIFICATION.md](docs/SPECIFICATION.md) for frozen conventions and [docs/BUILD_STATUS.md](docs/BUILD_STATUS.md) for current implementation progress.
