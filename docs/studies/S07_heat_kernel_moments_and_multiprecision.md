# Study S07: Heat Kernel Duality, Richardson Moments, and Multi-Precision Stabilization

## Question and Hypothesis

Direct eigenvalue summation fails exponentially in the small-$t$ regime ($t \lambda_{\max} \lesssim 1$), whereas Poisson-resummed periodic image lattices converge rapidly as $t \to 0^+$. Conversely, IEEE-754 binary64 arithmetic breaks down under extreme aspect-ratio cancellation in $\hat{\eta}(1/2 + it)$ and worldsheet dualities; promoting the core evaluators to 106-bit `DdReal`, 212-bit `QdReal`, and 80-digit Python `mpmath` must stabilize these identities.

## Methodology

1. Evaluate mode sums against image lattices in [heat_kernel.rs](../../crates/crosscap-spectral/src/heat_kernel.rs) and extract Weyl asymptotic moments via three-point geometric Richardson extrapolation in [heat_trace_moments.rs](../../crates/crosscap-spectral/src/heat_trace_moments.rs).
2. Compare IEEE binary64, `DdReal`, and `QdReal` modular evaluations in [spectral_zeta_table.rs](../../crates/crosscap-spectral/src/spectral_zeta_table.rs) and [lattice_sum_qd.rs](../../crates/crosscap-types/src/lattice_sum_qd.rs).
3. Independently validate against arbitrary-precision quadratures in [oracle_mpmath.py](../../python/crosscap_lab/oracle_mpmath.py).

## Findings

- **Heat Trace Machine-Precision Agreement**: Across $t \in [0.05, 5.0]$, Poisson-resummed cover images agree with analytic mode sums to sub-$10^{-14}$ (`f64`) and $< 10^{-25}$ (`DdReal`), whereas direct sums truncated below asymptotic convergence fail negative control `NC03`.
- **Weyl Moment Inversion ($a_1 = 0$)**: Three-point geometric Richardson extrapolation at $t_{\text{base}} = 0.015$ recovers exact bulk area coefficient $a_0$ ($< 10^{-11}$), perimeter term $a_{1/2}$ ($< 10^{-10}$), and zero Euler coefficient $a_1 = 0$ ($< 10^{-9}$) on flat Mobius strips.
- **212-Bit `QdReal` vs 106-Bit `DdReal`**: Dedekind $\eta$ agrees between `DdReal` and `QdReal` to $< 10^{-30}$, while Ramanujan's cusp identity $E_4^3 - E_6^2 = 1728 \eta^{24}$ holds to $< 10^{-58}$ in `QdReal` and $j(i) = 1728$ matches to machine accuracy.
