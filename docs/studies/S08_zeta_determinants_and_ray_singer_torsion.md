# Study S08: Zeta Determinants, Zero-Mode Volume Provenance, and Ray-Singer Covering Torsion

## Question and Hypothesis

Euclidean partition determinants on compact strips require UV regularization and careful bookkeeping of Neumann zero modes. We verify $t_0$ split-point invariance of Mellin-Ewald determinants, trace zero-mode mass limits $\lim_{m \to 0^+} [\log\det(-\Delta + m^2) - n_0 \ln m^2] = \log\det'(-\Delta)$, test Cheeger-Muller double-cover factorization, and measure Birman-Schwinger Fredholm determinants.

## Methodology

1. Compute Mellin-Ewald determinants across $t_0 \in \{0.1, 0.25, 0.5\}$, cutoff mode sums, and finite-element lattice ratios in [determinant.rs](../../crates/crosscap-spectral/src/determinant.rs).
2. Check covering factorization $\log\det'(-\Delta_{\tilde{M}}) = \log\det'(-\Delta_{M,+}) + \log\det'(-\Delta_{M,-})$ in [ray_singer_torsion.rs](../../crates/crosscap-spectral/src/ray_singer_torsion.rs).
3. Compare Birman-Schwinger Fredholm Cholesky determinants against eigenvalue logs and trace-power series in [trace_class_fredholm.rs](../../crates/crosscap-spectral/src/trace_class_fredholm.rs).

## Findings

- **Split-Point Invariance and Lattice Cancellation**: Zeta determinants agree across splits $t_0$ to $< 10^{-11}$. Although bare finite-lattice determinants depend logarithmically on UV lattice spacing, taking the universal Mobius-to-Annulus difference $\log(\det'(M) / \det'(A))$ cancels UV counterterms cleanly and converges toward the continuum zeta ratio (`ratio_agreement_diff` verified in `G08` and [test_differential.py](../../tests/python/test_differential.py)).
- **Zero-Mode Collective Volume (`NC02`, `NC06`)**: Omitting $\sqrt{\text{Area}/(2\pi)}$ from $\det'$ leaves a known prefactor discrepancy documented in `ZeroModeConvention`; taking $m \to 0^+$ with $n_0 \ln m^2$ subtraction matches $\log\det'(-\Delta)$ continuously.
- **Covering Multiplicativity and Krein Shift**: Both Dirichlet and Neumann double-cover determinants factorize cleanly into untwisted plus twisted Mobius sectors ($< 10^{-11}$), and the Krein resolvent difference $\text{Tr}[(-\Delta_N + m^2)^{-1} - (-\Delta_D + m^2)^{-1}]$ is UV finite in 2D, converging toward $|\partial M|/(4m)$ as $m$ grows ([krein_bilinear.rs](../../crates/crosscap-spectral/src/krein_bilinear.rs)).
