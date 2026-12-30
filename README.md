# Crosscap (`crosscap-lab`)

**Mobius geometry, discrete algebraic topology, spectral determinants, and unoriented worldsheet computation.**

Crosscap is a modular Rust, Python, and WebGL2 computational mathematics and theoretical physics laboratory connecting the non-orientable seam identification $(\sigma, \tau + L) \sim (W - \sigma, \tau)$ of a Mobius strip across five coupled layers:

1. **Quotient and Double-Cover Geometry ([`crosscap-geometry`](crates/crosscap-geometry/src/lib.rs))**: Separates the intrinsic flat quotient $M_{\mathrm{flat}} = (\mathbb{R} \times [0, W]) / \langle \gamma \rangle$, its orientable double cover $\widetilde{M}$, Meeks minimal embeddings ($H = 0$), Bonnet helicoid families, Darboux/Bishop frame transport, Cartan connection equations, and Calugareanu-White knot invariants ($Lk = Tw + Wr$).
2. **Half-Edge Topology and Homology ([`crosscap-topology`](crates/crosscap-topology/src/lib.rs))**: Computes boundary cycles, orientation obstruction witnesses, Euler characteristics, mod-2 cohomology rings, exact integral Smith Normal Form homology via `BigInt`, Mayer-Vietoris sequences, Forman discrete Morse theory, and $Pin^-$ Arf-Brown-Kervaire invariants on Mobius, Annulus, DoubleCover, and Klein bottle comparators.
3. **Matched FEM/FD Operators and High-Order Convergence ([`crosscap-fem`](crates/crosscap-fem/src/lib.rs))**: Assembles quotient-projected P1, quadratic P2 ($O(h^4)$), cubic Gauss-Lobatto P3 ($O(h^6)$), Shen-Chebyshev spectral collocation, mixed Raviart-Thomas / Nedelec / biharmonic, Steklov DtN, and curved pullback operators validated against independent orientation-double-cover eigendecompositions and Lanczos/Cholesky solvers.
4. **Heat Kernels, Regulated Determinants, and Worldsheet CFT ([`crosscap-spectral`](crates/crosscap-spectral/src/lib.rs), [`crosscap-worldsheet`](crates/crosscap-worldsheet/src/lib.rs))**: Cross-checks 106-bit `DdReal` and 212-bit `QdReal` mode-sum heat kernels against image-sum representations, Mellin-Ewald regulated $\zeta$-determinants (with explicit zero-mode collective-coordinate volume conventions), Ray-Singer covering torsion, Aharonov-Bohm spectral flow, $\hat{\eta}$ $P$-duality, unitary minimal models, $SU(2)_k$ WZW, $Z_k$ parafermions, $U(1)$ Cardy-Ishibashi states, $SO(32)$ dilaton tadpole cancellation, exact 2D Ising transfer/Pfaffian partition functions, and Wolff Monte Carlo estimators.
5. **Interactive WebGL2 Lab, Python Oracles, and Independent Verifier ([`crosscap-server`](crates/crosscap-server/src/lib.rs), [`crosscap-verify`](crates/crosscap-verify/src/lib.rs), [`web/`](web/src/main.ts), [`python/`](python/crosscap_lab/__init__.py))**: Serves 9 interactive tabbed analysis panels and live 3D WebGL2 visualization over HTTP, paired with an 80-digit `mpmath` differential oracle suite, exact rational symbolic checks, and a semantic verifier that recomputes topology, operator residuals, worldsheet duality, and 7 semantic negative controls (`NC01..NC07`) directly from raw exported artifacts.

## Browser-local numerical lab

The optional static build in `web/browser` sends the existing WebGL interface's numerical calls directly into the same Rust dispatcher in a local WebAssembly worker. No public HTTP server or uploaded data is required. New parameter changes cancel old worker batches rather than leave a backlog. The original geometry, topology, spectral and worldsheet computations and numerical guards remain the sources of truth. The physical scope below is unchanged.

To build: install the wasm32 target and wasm-bindgen CLI 0.2.105, run `bun run build`, then `sh web/browser/build.sh`; serve `web/browser/site` locally. Native parity and browser journey checks are distinct.

## Exact quotient sublevel topology

Run `cargo run --bin crosscap -- topology --out artifacts/topology` to generate the existing topology report plus `sublevel_betti_report.json`: exact F2 Betti dimensions H0–H2 for lower-star sublevels on Mobius, annulus, matched double cover and Klein meshes. Equal-height cells enter simultaneously. The curve uses primal and dual disjoint sets plus Euler-Poincare, independent of the existing persistence reduction. `python3 tests/python/verify_quotient_betti.py artifacts/topology/sublevel_betti_report.json` reconstructs the grids separately and checks each exported level via exact bitset ranks. The persistence reducer also reads each face's three native half-edge incidences directly, rather than scanning all edges per face. The native incidence-count test compares the old literal search and new indexed path while independently checking every sampled Betti level; this is an operation-count comparison, not a wall-clock speedup claim. The CI evidence artifact binds the report and independent verifier to the exact source head/tree with SHA-256 checksums; the report can be independently replayed without rebuilding the Rust workspace. The Topology tab also displays the exact native five-level diagnostic on the current quotient mesh. Select a threshold to inspect the cell counts and H0–H2 values; the JSON export includes the same curve and browser verification reconstructs its ranks independently. The named diagnostic vertex-ID field is combinatorial, not a physical scalar. This is scoped G03/G13 evidence, not full original acceptance.

For your own scalar values, the installed CLI accepts a JSON array in canonical column-major vertex order. Use `n_tau` columns (total columns on the double cover), with `n_sigma + 1` rows for open transverse boundaries or `n_sigma` for Klein. For example:

```sh
python3 -c 'import json; print(json.dumps([(i % 7) / 4 for i in range(20)]))' > field.json
cargo run --bin crosscap -- sublevel --surface mobius --n-sigma 3 --n-tau 5 --field field.json > curve.json
python3 tests/python/verify_custom_sublevel.py curve.json --field field.json
```

Both grid dimensions must be 3 through 64; the field must contain exactly one finite number per vertex and be at most one MiB. Optional `--alternating-diagonals` and `--flip-odd-column-gauge` select mesh conventions. The result includes the input field and exact F2 dimensions; it uses a fixed intrinsic comparison grid and does not infer a physical field. The separate Python verifier independently reconstructs cells and incrementally ranks the two boundary maps, without the native primal/dual union-find. It also binds the result to the optional original field. CI compares both independent rank oracles on plateaux and distinct thresholds, checks face gauge invariance and repeatability in a relocated executable, rejects invalid input and altered receipts, and emits a source-bound custom-field evidence archive.

## Physical Scope

An ordinary Mobius strip does not physically realize string theory, prove the Standard Model, or establish quantum gravity. This repository studies a real free scalar field and well-posed elliptic/parabolic/hyperbolic operators on quotient domains alongside isolated unoriented CFT channel identities, explicitly distinguishing bounded 2D scalar determinants from critical $D=26$ bosonic open-string amplitudes (where tachyonic $\exp(+2\pi t)$ poles and $SO(32)$ Chan-Paton tadpole conditions apply).

## Architecture and Documentation

- **Specification and Plan**: [SPECIFICATION.md](docs/SPECIFICATION.md), [EXPERIMENT_PLAN.md](docs/EXPERIMENT_PLAN.md), [BUILD_STATUS.md](docs/BUILD_STATUS.md)
- **Architecture Decision Records (`docs/adr/`)**: [12 ADRs](docs/adr/0001-separate-quotient-embedding-worldsheet.md) covering double-double precision, quotient seam projection, integral SNF `BigInt` homology, Mellin-Ewald splitting invariance, zero-mode volume provenance, dual Ising verification, and semantic verification.
- **System Diagrams (`docs/diagrams/`)**: 18 Graphviz `.dot` specifications and rendered `.svg` diagrams covering context, ownership, seam identification, chain complexes, sign sectors, and verification lineage.
- **Walkthroughs (`docs/walkthroughs/`)**: [W01](docs/walkthroughs/W01_geometry_and_topology.md), [W02](docs/walkthroughs/W02_fem_p1_p2_p3_and_spectral.md), [W03](docs/walkthroughs/W03_heat_determinants_and_casimir.md), [W04](docs/walkthroughs/W04_worldsheet_cft_and_ising.md).
- **Research Studies & Thesis (`docs/studies/`, `docs/thesis/`)**: 12 computational physics studies (`S01..S12`) and the unified [THESIS.md](docs/thesis/THESIS.md) synthesis report.

## Quick Start and Reproducibility

```sh
make bootstrap
make doctor
make build
make test
make bench
make stress
make docs
make acceptance RUN_ID=full-v1 PROFILE=full
make paper EVIDENCE=artifacts/runs/full-v1
make verify EVIDENCE=artifacts/runs/full-v1
make release RUN_ID=full-v1
make lab
```

Interactive E2E browser verification:

```sh
npm run test:e2e
```
