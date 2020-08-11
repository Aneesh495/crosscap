# Findings and Limitations

## 1. Confirmed Mathematical and Computational Findings

1. **Topological separation**: Orientation-reversing quotient gluing reduces boundary components from 2 (Annulus / Double Cover) to 1 (Mobius) while keeping $\chi = 0$, introduces relative torsion $H_1(M, \partial M; \mathbb{Z}) = \mathbb{Z}_2$ on the Mobius strip and absolute torsion $H_1(K; \mathbb{Z}) = \mathbb{Z} \oplus \mathbb{Z}_2$ on the Klein bottle, and yields a non-trivial first Stiefel-Whitney cocycle $w_1 \in H^1(M; \mathbb{Z}_2)$.
2. **Intrinsic vs extrinsic geometry**: Parallel transport of a frame around 1 fundamental loop flips the normal ($\mathbf{n} \cdot \mathbf{n}_0 \approx -1$) regardless of 3D embedding profile, whereas pullback metric distortion and Gaussian curvature ($K < 0$ on helicoidal ruled strips vs $K = 0$ on developable strips and flat quotients) are purely extrinsic/embedding properties that shift FEM eigenvalues when `use_pullback_metric = true`.
3. **Quotient projection and spectral parity**: Projecting the double-cover spectrum via $\Pi_\eta = \frac{1}{2}(I + \eta \iota^*)$ matches quotient FEM assembly $P^T K_{\mathrm{raw}} P$ to $< 10^{-9}$. Naive untwisted gluing erroneously admits forbidden modes such as Neumann $(n=1, r=0)$ at $\lambda = \pi^2$.
4. **Heat kernels and regulated determinants**: Mode summation and Poisson-resummed cover images agree to $< 10^{-12}$ (`f64`) and $< 10^{-26}$ (`DdReal`), and UV-free ratios $\ln(\det'(\Delta_{\mathrm{Mobius}} + m^2) / \det'(\Delta_{\mathrm{Annulus}} + m^2))$ agree between lattice FEM and Mellin-Ewald zeta regularization.
5. **Worldsheet crosscap duality and Ising**: Open-channel parity traces match $P$-transformed closed crosscap overlaps to $< 10^{-26}$ in `DdReal`, Fock-space state counting reproduces $1/\hat{\eta}(\frac{1}{2} + il)$, and exact 2D Ising transfer matrices match $2^{N_\sigma N_\tau}$ enumeration to $< 10^{-13}$.

## 2. Explicit Numerical Limits and Negative/Boundary Observations

- **Direct product precision loss at small modular parameter (`H08`)**: Evaluating $\prod (1 - (-q)^n)$ directly in `f64` at $t = 0.015$ requires thousands of terms near $q \to 1$ and loses accuracy relative to $P$-dual `DdReal` evaluation.
- **Bare cutoff non-universality (`H07`)**: Bare mode-cutoff log-determinants shift dramatically with cutoff $\Lambda^2$ unless local Weyl area and perimeter counterterms are subtracted or topology-matched ratios are formed.
- **Casimir exponential decay at large aspect ratio**: At $L/W \ge 3$, $|E_C(\mathrm{Mobius}) - E_C(\mathrm{Annulus})|$ decays exponentially as $O(e^{-\pi L/W})$.
- **Ising exact enumeration ceiling**: Brute-force state enumeration is capped at 22 spins ($2^{22}$ states); wider strips use transfer-matrix parity traces (`n_sigma <= 9`).
- **Physical scope boundary**: Scalar determinants and modular $P$-duality on fixed flat quotients do not include $bc/\beta\gamma$ worldsheet ghosts, critical dimension selection, modular integration, spin structures, or Chan-Paton tadpole cancellation.
