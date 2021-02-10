# Crosscap: Intrinsic Quotient Geometry, Spectral Regularization, and Unoriented Worldsheet Computation

**Authoritative Research Monorepo Synthesis (`crosscap-lab`)**

## Abstract

We construct and verify a multi-precision computational research laboratory studying scalar, vector, biharmonic, spin-lattice, and conformal worldsheet operators on non-orientable surfaces with and without boundary (Mobius strip $M$, flat orientable annulus $A$, orientation double cover $\tilde{M}$, and closed Klein bottle $K$). Treating intrinsic quotient identification $(\sigma, L) \sim (W - \sigma, 0)$ rigorously as an algebraically projected fundamental domain separates genuine topological invariants (the first Stiefel-Whitney class $[w_1] \in H^1(M; \mathbb{Z}_2)$, non-alternating Klein $\mathbb{Z}_2$ cup products, and Arf-Brown-Kervaire $Pin^-$ $\mathbb{Z}/8\mathbb{Z}$ residues) from extrinsic embedding curvature ($K < 0$ in $\mathbb{R}^3$ ruled twists vs $K = 0$ Wunderlich developables vs $H = 0$ Meeks minimal strips). Across finite elements (P1, P2, P3, Shen-Chebyshev collocation), heat kernels, Mellin-Ewald zeta determinants, Ray-Singer covering torsion, and open-closed worldsheet dualities ($c = 1/2$, $7/10$, $4/5$, $6/7$, $SU(2)_k$ WZW, $c = 1$ T-duality, Type I NSR GSO cancellation, and $SO(32)$ dilaton tadpole cancellation), all numerical claims are verified jointly by 106-bit `DdReal` and 212-bit `QdReal` Rust engines, an independent `crosscap-verify` auditor, an 80-digit Python `mpmath` and exact rational symbolic differential oracle, and seven hash-recomputed negative controls.

---

## Chapter 1: Foundational Quotient Geometry and Algebraic Obstructions

1. **Exact Domain Conventions (`G01`)**: Every quotient geometry specifies canonical strip width $W > 0$, fundamental period $L > 0$, cut coordinate $\tau_{\text{seam}} \in [0, L)$, boundary family (`Dirichlet`, `Neumann`, `Periodic`), and field equivariance twist $\eta \in \{+1, -1\}$ under the orientation-reversing deck map $\gamma(\sigma, \tau) = (W - \sigma, \tau + L)$ in [crosscap-types](../../crates/crosscap-types/src/lib.rs).
2. **Intrinsic Flatness vs 3D Curvature (`S01`, `S03`)**:
   - The abstract Mobius strip is intrinsically flat ($K \equiv 0$) up to seam holonomy $\text{diag}(-1, +1) \in O(2) \setminus SO(2)$ ([frenet_frame_bundle.rs](../../crates/crosscap-geometry/src/frenet_frame_bundle.rs)).
   - Classical 3D helicoidal ruled embeddings inject negative Gaussian curvature $K < 0$, causing Jacobi ray defocusing ([ray_caustics.rs](../../crates/crosscap-geometry/src/ray_caustics.rs)), fiber-dependent Bishop holonomy dispersion ([bishop_holonomy_flow.rs](../../crates/crosscap-geometry/src/bishop_holonomy_flow.rs)), and $O((W/R)^2)$ metric area excess ([curved_shell_stiffness.rs](../../crates/crosscap-fem/src/curved_shell_stiffness.rs)).
   - Isometric Cartan moving frames verify zero torsion and Gauss's Theorema Egregium directly against extrinsic shape operators ([spin_connection.rs](../../crates/crosscap-geometry/src/spin_connection.rs)), while explicit Weierstrass harmonic data produces Meeks minimal Mobius surfaces with $H = 0$ and antipodal identification $X(-1/\bar{z}) = X(z)$ ([minimal_mobius.rs](../../crates/crosscap-geometry/src/minimal_mobius.rs)).
   - Single boundary curves of odd $k$-half-twist bands close in period $2L$ and verify topological ribbon conservation $Lk = Tw + Wr = -k$ via Gauss linking quadratures ([mobius_knot_invariants.rs](../../crates/crosscap-geometry/src/mobius_knot_invariants.rs)).
3. **Homology, Stiefel-Whitney $w_1$, and $Pin^-$ Bordism (`G02`, `G03`, `S02`)**:
   - Half-edge triangulations guarantee combinatorial validity, boundary cycle counts ($b = 1$ Mobius, $b = 2$ Annulus, $b = 0$ Klein), and chain identities $\partial_1 \partial_2 = 0$ over both $\mathbb{Z}$ and $\mathbb{Z}_2$ ([chains.rs](../../crates/crosscap-topology/src/chains.rs)).
   - Integral Smith Normal Form separates orientable and non-orientable homology via 2-torsion ($H_1(K; \mathbb{Z}) \cong \mathbb{Z} \oplus \mathbb{Z}_2$), corroborated independently by minimal CW collapses ([reidemeister_chain.rs](../../crates/crosscap-topology/src/reidemeister_chain.rs)) and Forman discrete Morse reduction ([morse_smale_strip.rs](../../crates/crosscap-topology/src/morse_smale_strip.rs)).
   - Alexander-Whitney mod-2 cup products prove symmetric non-alternating intersection pairing on $H^1(K; \mathbb{Z}_2)$ while recovering Wu's theorem $w_1^2 \equiv \chi(K) \equiv 0 \pmod 2$ ([cohomology_ring.rs](../../crates/crosscap-topology/src/cohomology_ring.rs)), and $Pin^-$ quadratic Gauss-Brown sums classify Klein bordism residues $\beta \in \{-2, 0, +2\} \pmod 8$ ([spin_pin_bordism.rs](../../crates/crosscap-topology/src/spin_pin_bordism.rs)).

---

## Chapter 2: Quotient Discretizations, Higher-Order FEM, and Variational Operators

1. **Matched Seam Projection $P^T A_{\text{raw}} P$ (`G05`, `S04`)**:
   - Stitching $\tau = L$ back to $\tau = 0$ via sparse projection matrix $P$ with alternating mesh diagonals reproduces exact double-cover parity orthogonal sectors ($E_+$ untwisted and $E_-$ twisted) at $O(h^2)$ order for P1 elements ([double_cover_proj.rs](../../crates/crosscap-fem/src/double_cover_proj.rs)).
   - Negative control `NC04` proves naive untwisted seam gluing corrupts twisted eigenvalues by $> 50\%$ and destroys parity selection.
2. **Higher-Order and Spectral Solvers (`S04`)**:
   - Quadratic P2 triangular elements achieve $O(h^4)$ empirical order ([p2_fem.rs](../../crates/crosscap-fem/src/p2_fem.rs)).
   - Cubic Lobatto P3 spectral elements achieve $O(h^6)$ empirical order ([p3_cubic_fem.rs](../../crates/crosscap-fem/src/p3_cubic_fem.rs)).
   - Shen-Chebyshev Fourier tensor-product Galerkin reaches $< 10^{-10}$ relative eigenvalue error at $N = 16$ ([spectral_collocation.rs](../../crates/crosscap-fem/src/spectral_collocation.rs)).
3. **Boundary, Vector, and Fourth-Order Extensions (`S05`)**:
   - Boundary Schur Steklov solver $S = K_{BB} - K_{BI} K_{II}^{-1} K_{IB}$ matches analytic $\tanh/\coth$ alternation ([steklov_modes.rs](../../crates/crosscap-fem/src/steklov_modes.rs)).
   - Ciarlet-Raviart biharmonic plate eigenvalues match $\lambda_k^2$ to $< 10^{-10}$ ([biharmonic_plate.rs](../../crates/crosscap-fem/src/biharmonic_plate.rs)); Poiseuille Stokes flow attains $< 10^{-11}$ nodal accuracy ([stokes_darcy_strip.rs](../../crates/crosscap-fem/src/stokes_darcy_strip.rs)); DEC Hodge 1-Laplacian and Nedelec Whitney elements confirm exact discrete harmonic nullspace $b_1 = 1$.

---

## Chapter 3: Spectral Geometry, Regularized Determinants, and Vacuum Physics

1. **Analytic Mode Arithmetic and Level Statistics (`S06`)**:
   - Separation of variables yields exact rational frequencies modulo $(\pi/W)^2$ and $(\pi/L)^2$. Rational aspect ratios create exact Pythagorean collisions ($r_2(65) = 16$ verified in [rational.rs](../../crates/crosscap-types/src/rational.rs) and [multi_index.rs](../../crates/crosscap-types/src/multi_index.rs)), whereas golden-ratio strips remove accidental degeneracies while retaining integrable Poisson spacing statistics (`Brody q < 0.45` in [spectral_statistics.py](../../python/crosscap_lab/spectral_statistics.py)).
2. **Heat Kernel Duality and Multi-Precision Stabilization (`G06`, `G07`, `S07`)**:
   - Poisson-resummed cover image traces and direct mode sums agree to machine precision at moderate $t$, while small-$t$ geometric Richardson extrapolation recovers Weyl area $a_0$, perimeter $a_{1/2}$, and zero Euler coefficient $a_1 = 0$ to $< 10^{-9}$ ([heat_trace_moments.rs](../../crates/crosscap-spectral/src/heat_trace_moments.rs)).
   - Double-double (`DdReal`, 106-bit) and quad-double (`QdReal`, 212-bit) stabilize $\hat{\eta}(1/2 + i t)$ and Ramanujan's discriminant identity $E_4^3 - E_6^2 = 1728\eta^{24}$ to $< 10^{-58}$ ([lattice_sum_qd.rs](../../crates/crosscap-types/src/lattice_sum_qd.rs)).
3. **Zeta Determinants, Ray-Singer Torsion, and Casimir Physics (`G08`, `G09`, `S08`, `S09`)**:
   - Mellin-Ewald splitting at $t_0 > 0$ isolates $\log\det'(-\Delta + m^2)$ invariant to $< 10^{-11}$ under variation of $t_0$. Zero-mode conventions record the collective volume $\sqrt{\text{Area}/(2\pi)}$ explicitly (`NC02`, `NC06`).
   - Ray-Singer double-cover multiplicativity holds to $< 10^{-11}$ ([ray_singer_torsion.rs](../../crates/crosscap-spectral/src/ray_singer_torsion.rs)), Krein resolvent difference traces converge cleanly to $|\partial M|/(4m)$ ([krein_bilinear.rs](../../crates/crosscap-spectral/src/krein_bilinear.rs)), and Casimir energies $E_C(\rho) = \frac{1}{2}\zeta_\Delta(-1/2)$ flip between Mobius and Annulus across aspect ratios ([epstein_zeta.rs](../../crates/crosscap-spectral/src/epstein_zeta.rs)).
   - Magnetic flux sweep ($\theta \in [0, 2\pi]$) interpolates continuously between untwisted and twisted sectors, driving $2\pi$-periodic Gross-Pitaevskii superfluid currents and guiding-center domain walls under seam magnetic flux flips ([landau_levels_strip.rs](../../crates/crosscap-spectral/src/landau_levels_strip.rs)).

---

## Chapter 4: Unoriented Worldsheet Conformal Field Theory and Statistical Mechanics

1. **Open-Closed $P$-Duality (`G10`, `S10`)**:
   - Open-channel parity traces $\text{Tr}(\Omega q^{L_0 - c/24})$ match closed crosscap amplitudes under $P = T^{1/2} S T^2 S T^{1/2}$ to $25\text{--}31$ digits in `DdReal` (`50\text{--}80` digits in `mpmath`), verified across free bosons, $c=1/2$ Ising, $c=7/10$ Tricritical Ising, $M(6,5)$, $M(7,6)$, and affine $SU(2)_k$ WZW models (`klein_minimal_models.rs`, `su2_wzw_crosscap.rs`).
   - Condition-number growth $\kappa \sim e^{2\pi t h}$ for heavy $h = 3, 5$ boundary primaries quantitatively accounts for the $10^{-21}$ cancellation floor in 106-bit `DdReal` at extreme moduli.
2. **Ghosts, Type I NSR SUSY, $SO(32)$ Tadpole, and Scope Guards (`S11`)**:
   - Covariant $26D$ $(b, c)$ ghosts and $10D$ $(b, c) + (\beta, \gamma)$ superghosts reduce matter partition sums identically to lightcone transverse forms ($< 10^{-29}$).
   - Closed-channel massless dilaton cancellation holds exclusively at rank $N = 32$ ($SO(32)$) while $N = 16$ retains exact rational residue $1/32$ (`symbolic_checks.py`).
   - Explicit tachyon analysis ([tachyon_instability.rs](../../crates/crosscap-worldsheet/src/tachyon_instability.rs)) preserves the negative-control boundary (`NC05`): critical $D=26$ bosonic open/closed strings diverge with exponent $+2\pi$, cleanly separating them from stable bounded 2D Euclidean scalar determinants.
3. **Non-Orientable 2D Ising and Spin Models (`G11`, `S12`)**:
   - Exact $2^{N_\sigma N_\tau}$ Boltzmann sums match skewed transfer matrices $\text{Tr}(T^{N_\tau} \mathcal{R})$ to $\sim 10^{-14}$, Kaufman Pfaffians and Majorana chains recover the Ising Ramond scaling weight $h = 1/16$ and Onsager bulk limit, and Wolff cluster Monte Carlo with jackknife errors reproduces exact non-orientable finite-size shifts.

---

## Chapter 5: Verification Architecture, Negative Controls, and Reproducibility

1. **Predeclared Hypotheses and Acceptance Gates (`G01` through `G16`)**: All hypotheses (`H01..H12`) and gates (`G01..G16`) execute deterministically inside `crosscap acceptance --profile full`, hashing source manifests, conventions, and outputs into immutable SHA-256 `MANIFEST.json` and `ACCEPTANCE.json` bundles audited independently by [crosscap-verify](../../crates/crosscap-verify/src/main.rs).
2. **Semantic Negative Controls (`NC01..NC07`)**: Deliberately corrupted inputs covering untwisted faulty gluing (`NC01`, `NC04`), missing zero-mode normalization (`NC02`), under-converged mode cutoff (`NC03`), omitted string tadpole ingredients (`NC05`), unsubtracted determinant comparison (`NC06`), and schema tampering (`NC07`) must be cleanly detected and rejected on every verification pass.
3. **Verified Live Browser Interface (`G13`)**: An 8-panel bounded HTTP/1.1 + WebGL2 workspace renders real-time 3D frame transport, synchronized fundamental domains, spectral flow, Steklov Schur curves, bosonic tachyon vs scalar stability plots, and Meeks minimal meshes verified via automated desktop and mobile Playwright checks.
