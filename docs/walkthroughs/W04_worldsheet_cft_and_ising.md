# Walkthrough W04: Unoriented Worldsheet Channels, CFT Dualities, and 2D Ising

## Purpose and Scope

This walkthrough explains the worldsheet modular computations, multi-precision minimal models, Chan-Paton tadpole analysis, and non-orientable Ising spin models in [crosscap-worldsheet](../../crates/crosscap-worldsheet/src/lib.rs) and [symbolic_checks.py](../../python/crosscap_lab/symbolic_checks.py).

## Step 1: Open-Channel Parity Trace vs Closed Crosscap $P$-Transform

Inspect [modular.rs](../../crates/crosscap-worldsheet/src/modular.rs) and [crosscap_states.rs](../../crates/crosscap-worldsheet/src/crosscap_states.rs):

- Under orientation reversal $\Omega \alpha_n \Omega^{-1} = (-1)^n \alpha_n$, the open-channel Mobius trace evaluates at $\tau_M = \frac{1}{2} + i t$ via the hatted real function $\hat{\eta}(\frac{1}{2} + i t)$.
- Applying $P = T^{1/2} S T^2 S T^{1/2}$ maps open modular time $t$ to closed tree-channel length $\ell_{\text{closed}} = \frac{1}{4t}$ across Annulus, Mobius strip, and Klein bottle to $> 25$ decimal digits in 106-bit `DdReal` (`> 50` digits in `QdReal` / Python `mpmath`).
- **Scope Separation Guard (`NC05`)**: As documented in `WorldsheetChannelSummary` and quantified in [tachyon_instability.rs](../../crates/crosscap-worldsheet/src/tachyon_instability.rs), critical $D=26$ bosonic open/closed string amplitudes contain tachyonic poles ($\exp(+2\pi t)$) and require $N=32$ Chan-Paton factors ($SO(32)$) to cancel the massless dilaton pole, whereas the 2D Euclidean free scalar Laplacian studied on finite strips omits worldsheet ghosts (`bc` / $\beta\gamma$), critical dimension constraints, and tachyon instabilities.

## Step 2: Unitary Minimal Models, Affine $SU(2)_k$ WZW, and Type I NSR GSO

Verify all conformal dualities directly via Cargo tests and the interactive `WZW CFT, Tachyon & Cup` tab:

```bash
cargo test -p crosscap-worldsheet
PYTHONPATH=python .venv/bin/python -m crosscap_lab.symbolic_checks
```

1. **Minimal Model Ladder $M(m+1, m)$** ([klein_minimal_models.rs](../../crates/crosscap-worldsheet/src/klein_minimal_models.rs)): Rocha-Caridi characters for $m \in \{3, 4, 5, 6\}$ ($c = 1/2, 7/10, 4/5, 6/7$) verify $S^2 = I$, $P^2 = I$, and modular closure to $20\text{--}31$ digits (explicitly tracking condition number magnification $\kappa \sim e^{2\pi t h}$ for heavy primaries).
2. **Affine $SU(2)_k$ WZW** ([su2_wzw_crosscap.rs](../../crates/crosscap-worldsheet/src/su2_wzw_crosscap.rs)): Verifies Pradisi-Sagnotti-Stanev $P$-duality and simple-current parity selection ($k=1$ swaps identity and $j=1/2$).
3. **Ghost Reduction & Type I SUSY** ([bosonic_ghost_bc.rs](../../crates/crosscap-worldsheet/src/bosonic_ghost_bc.rs), [superstring_nsr.rs](../../crates/crosscap-worldsheet/src/superstring_nsr.rs)): Proves exact reduction from covariant $26D$/$10D$ oscillators plus $bc/\beta\gamma$ ghosts to lightcone $SO(24)$/$SO(8)$ forms and Jacobi abstruse cancellation to $30$ digits.

## Step 3: Exact Transfer Matrix vs Wolff Cluster Ising Monte Carlo

Compare non-orientable $Z_{\text{Mobius}}(\beta)$ against orientable cylinder $Z_{\text{Cylinder}}(\beta)$:

- Exact state enumeration matches transfer matrix $\text{Tr}(T^{N_\tau} \mathcal{R})$ to machine precision in [ising.rs](../../crates/crosscap-worldsheet/src/ising.rs).
- Kaufman spinor Pfaffian ([lu_wu_matrix.rs](../../crates/crosscap-worldsheet/src/lu_wu_matrix.rs)) and Onsager bulk asymptotics ([ising_pfaffian.rs](../../crates/crosscap-worldsheet/src/ising_pfaffian.rs)) verify finite-size free energy scaling, complemented by Wolff cluster Monte Carlo jackknife uncertainty analysis in [statistical_analysis.py](../../python/crosscap_lab/statistical_analysis.py).
