# Study S10: Worldsheet P-Transformation, Minimal Model CFTs, SU(2)_k WZW, and C=1 T-Duality

## Question and Hypothesis

On unoriented worldsheets, open-channel traces with worldsheet parity operator $\Omega$ ($\text{Tr}(\Omega q^{L_0 - c/24})$ evaluated on $\tau_M = \frac{1}{2} + it$) must transform into closed tree-channel crosscap overlaps under $P = T^{1/2} S T^2 S T^{1/2}$ across free bosons, unitary minimal models $M(m+1,m)$, and affine $SU(2)_k$ WZW rational CFTs to $\ge 20$ decimal digits in 106-bit `DdReal`.

## Methodology

1. Verify Mobius $P$-duality and Annulus/Klein $S$-duality across $t \in [0.25, 2.2]$ in [modular.rs](../../crates/crosscap-worldsheet/src/modular.rs), [crosscap_states.rs](../../crates/crosscap-worldsheet/src/crosscap_states.rs), and [open_closed_duality_suite.rs](../../crates/crosscap-worldsheet/src/open_closed_duality_suite.rs).
2. Test unitary minimal models $m \in \{3, 4, 5, 6\}$ ([klein_minimal_models.rs](../../crates/crosscap-worldsheet/src/klein_minimal_models.rs)) and affine $SU(2)_k$ WZW ([su2_wzw_crosscap.rs](../../crates/crosscap-worldsheet/src/su2_wzw_crosscap.rs)).
3. Confirm $c=1$ compactified free-boson T-duality $R \leftrightarrow 1/R$ between Neumann momentum and Dirichlet winding open strips ([coulomb_gas_mobius.rs](../../crates/crosscap-worldsheet/src/coulomb_gas_mobius.rs)).

## Findings

- **Multi-Genus Closure to 25-31 Digits**: Scalar $\hat{\eta}$ $P$-duality, $\mathbb{Z}_2$ orbifold $S$-duality, $c=1/2$ Ising characters, and Fock-space partition sums hold to $10^{-25}\text{--}10^{-31}$ in `DdReal`, independently confirmed to $10^{-80}$ in Python `mpmath` and exact rational polynomial checks ([symbolic_checks.py](../../python/crosscap_lab/symbolic_checks.py)).
- **Condition-Number Scaling in Heavy Minimal Models**: For higher minimal models $M(6,5)$ and $M(7,6)$ at $t = 0.70\text{--}0.85$, heavy boundary characters $h_{1,m} = 3, 5$ decay as $O(10^{-10})$ while closed dual terms stay $O(1)$; cancelling $O(1)$ sums in 106-bit `DdReal` encounters condition number $\kappa \sim 10^{10}$, bounding accuracy cleanly at $20\text{--}24$ decimal digits rather than IEEE float limits.
- **Exact $SU(2)_k$ Parity Selection & $c=1$ T-Duality**: At $k=1$, $P = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$ swaps identity and spin-$1/2$ representations exactly (`a+b+k` selection), while compact torus and NN/DD open-string T-duality holds to $< 10^{-29}$.
