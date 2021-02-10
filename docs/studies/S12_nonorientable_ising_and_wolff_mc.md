# Study S12: Non-Orientable 2D Ising Transfer Matrices, Pfaffians, and Wolff Cluster Finite-Size Scaling

## Question and Hypothesis

Cross-cap topology introduces parity inversion across a spatial cut in discrete spin lattices ($Z_{\text{Mobius}}(\beta)$ vs orientable $Z_{\text{Cylinder}}(\beta)$). We test whether exact state enumeration, skewed transfer matrices, Kaufman-Lu-Wu Pfaffian determinants, and Wolff cluster Monte Carlo with jackknife error bars resolve the finite-size conformal $c = 1/2$ free-energy shift without systematic bias.

## Methodology

1. Verify skewed reflection operator $\text{Tr}(T^{N_\tau} \mathcal{R})$ against brute-force spin state enumeration on $3 \times 4$ strips and $q=3$ Potts chains in [ising.rs](../../crates/crosscap-worldsheet/src/ising.rs) and [potts_strip.rs](../../crates/crosscap-worldsheet/src/potts_strip.rs).
2. Compare finite-size critical free energy at $\beta_c = \frac{1}{2}\ln(1 + \sqrt{2})$ against Kaufman Pfaffian / Onsager bulk limit ([ising_pfaffian.rs](../../crates/crosscap-worldsheet/src/ising_pfaffian.rs), [lu_wu_matrix.rs](../../crates/crosscap-worldsheet/src/lu_wu_matrix.rs)) and free Majorana fermion APBC/PBC Ramond weight ([free_fermion_strip.rs](../../crates/crosscap-worldsheet/src/free_fermion_strip.rs)).
3. Run deterministic seeded Wolff cluster Monte Carlo on $8 \times 16$ Mobius vs Cylinder lattices with autocorrelation and jackknife error estimation in [lattice_correlation_mc.rs](../../crates/crosscap-worldsheet/src/lattice_correlation_mc.rs) and [statistical_analysis.py](../../python/crosscap_lab/statistical_analysis.py).

## Findings

- **Exact State-Sum Parity Match (`G11`)**: Transfer-matrix eigenvalues with reflection involution $\mathcal{R}$ match brute-force $2^{N_\sigma N_\tau}$ Boltzmann sums to machine precision ($\sim 10^{-14}$), proving exact Mobius lattice partition implementation without parity omission.
- **Conformal $c=1/2$ Shift & Spin Reflection Symmetry**: Transverse spin-spin correlators reflect symmetrically across the Mobius seam ([ising_correlators.rs](../../crates/crosscap-worldsheet/src/ising_correlators.rs)), while free Majorana chains recover the exact Ramond conformal weight $h = 1/16$ gap ratio to $4+$ digits.
- **Bulk Onsager Asymptotics and Jackknife Control**: Wolff cluster MC reproduces exact $4 \times 8$ Mobius energies cleanly within statistical jackknife uncertainty bands and converges monotonically with strip width toward Onsager's exact critical bulk free energy per site $f_{\text{bulk}}(\beta_c) \approx 0.929695$.
