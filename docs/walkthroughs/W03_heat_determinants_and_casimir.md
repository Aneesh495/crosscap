# Walkthrough W03: Heat Traces, Regularized Determinants, and Casimir Physics

## Purpose and Scope

This walkthrough details spectral zeta regularization, Mellin-Ewald splitting invariance, multi-precision stabilization, Ray-Singer covering torsion, and Casimir energy comparisons implemented in [crosscap-spectral](../../crates/crosscap-spectral/src/lib.rs) and cross-checked in [oracle_mpmath.py](../../python/crosscap_lab/oracle_mpmath.py).

## Step 1: Duality of Mode Summation vs Poisson-Resummed Cover Images

Evaluate heat trace identities across short and long proper times $t$:

```bash
cargo test -p crosscap-spectral -- heat_kernel heat_trace_moments
PYTHONPATH=python .venv/bin/pytest tests/python -k "differential"
```

- **Small-t Collapse of Direct Mode Sums**: Truncated mode sums $\sum e^{-t \lambda_k}$ fail exponentially unless $t \lambda_{\max} \gg 1$. Conversely, Poisson-resummed image lattices converge quadratically as $t \to 0^+$ while separating UV Weyl terms cleanly.
- **Richardson Heat Moment Inversion** ([heat_trace_moments.rs](../../crates/crosscap-spectral/src/heat_trace_moments.rs)): Extracts $a_0 = \text{Area}/(4\pi)$, $a_{1/2} = \pm |\partial M| / (8\sqrt{\pi})$, and vanishing $a_1 = 0$ (Euler characteristic zero) to $< 10^{-9}$ from `DdReal` heat samples.

## Step 2: Regularized Determinants and Zero-Mode Conventions

Open [determinant.rs](../../crates/crosscap-spectral/src/determinant.rs) and trace the Mellin-Ewald split at arbitrary $t_0 > 0$:

$$\log \det'(-\Delta + m^2) = -\zeta'_{\Delta + m^2}(0)$$

Critical provenance contracts (also tested in `NC02` and `NC06`):

1. **Zero-Mode Collective Volume**: For untwisted Neumann or Periodic sectors when $m = 0$, the constant zero mode ($\lambda_0 = 0$) is omitted from $\det'$ while its collective coordinate normalization factor $\sqrt{\text{Area}/(2\pi)}$ is tracked explicitly in `ZeroModeConvention`. Taking $\lim_{m \to 0^+} [\log\det(-\Delta + m^2) - n_0 \ln m^2]$ converges smoothly to $\log\det'(-\Delta)$.
2. **$t_0$-Split Invariance**: Varying $t_0 \in [0.1, 0.5]$ changes UV and IR quadratures individually while leaving their sum invariant to sub-$10^{-11}$.
3. **Ray-Singer Double-Cover Multiplicativity** ([ray_singer_torsion.rs](../../crates/crosscap-spectral/src/ray_singer_torsion.rs)): Confirms $\log\det'(-\Delta_{\tilde{M}}) = \log\det'(-\Delta_{M,+}) + \log\det'(-\Delta_{M,-})$ to $< 10^{-11}$.

## Step 3: Casimir Energy Sign Reversal, Aharonov-Bohm Flow, and Landau Walls

Run interactive or CLI sweeps over aspect ratio $\rho = L/W$ and U(1) seam phase $\theta \in [0, 2\pi]$:

```bash
cargo run --release --bin crosscap -- spectral-flow --width 1.0 --length 2.5
```

- **Casimir Energy Comparison** ([epstein_zeta.rs](../../crates/crosscap-spectral/src/epstein_zeta.rs)): Uses analytic continuation at $s = -1/2$ ($E_C = \frac{1}{2}\zeta_{\Delta}(-1/2)$) free of UV cutoff counterterms because $a_1 = 0$ on flat strips.
- **Spectral Flow & Magnetic Landau Walls** ([spectral_flow.rs](../../crates/crosscap-spectral/src/spectral_flow.rs), [landau_levels_strip.rs](../../crates/crosscap-spectral/src/landau_levels_strip.rs)): Inserting flux $\theta = \pi$ exchanges the untwisted and twisted sectors continuously, while an ordinary magnetic 2-form crossing an orientation-reversing seam reverses sign and stabilizes chiral guiding-center domain walls.
