# Study S11: Ghost Decoupling, SO(32) Tadpole Cancellation, Type I SUSY, and Bosonic Tachyon Scope

## Question and Hypothesis

Equating finite-strip scalar traces to critical string partition amplitudes violates unitarity and ignores Chan-Paton anomaly cancellation. We quantify the distinction explicitly (`NC05`), verifying covariant ghost decoupling, Type I Jacobi GSO cancellation, $SO(32)$ vs $N=16$ massless dilaton residues, and the uncancelled $e^{+2\pi t}$ bosonic tachyon instability.

## Methodology

1. Verify covariant $(b, c)$ ($c = -26$) and NSR $(\beta, \gamma)$ ($c = +11$) ghost cancellation to lightcone transverse oscillators in [bosonic_ghost_bc.rs](../../crates/crosscap-worldsheet/src/bosonic_ghost_bc.rs) and Jacobi abstruse Type I cancellation in [superstring_nsr.rs](../../crates/crosscap-worldsheet/src/superstring_nsr.rs).
2. Compare closed-channel massless dilaton residues across $N = 16$ vs $SO(32)$ ($N = 32$) in [open_descendants.rs](../../crates/crosscap-worldsheet/src/open_descendants.rs) and Veneziano vs unoriented amplitudes in [open_string_amplitude.rs](../../crates/crosscap-worldsheet/src/open_string_amplitude.rs).
3. Measure UV and IR exponential tachyon growth slopes against the positive bounded 2D scalar determinant in [tachyon_instability.rs](../../crates/crosscap-worldsheet/src/tachyon_instability.rs).

## Findings

- **Covariant Ghost Reduction & Type I SUSY**: Ghost determinants reduce covariant $26D$ and $10D$ traces to lightcone $SO(24)$ and $SO(8)$ forms to $< 10^{-29}$ (`G10`), with exact integer rational cancellation in $q$-series (`symbolic_checks.py`).
- **Tadpole Cancellation Requires $N = 32$ (`SO(32)`)**: At $N = 32$, closed-channel Annulus + Mobius + Klein dilaton coefficients cancel identically ($0$ exact residue), whereas $N = 16$ leaves rational residue $1/32$ (`so32_dilaton_tadpole_exact_rational`).
- **Tachyon Scope Guard (`NC05`)**: In critical bosonic $D=26$ theory, both open ($t \to \infty$) and closed ($t \to 0^+$) integrands diverge exponentially with slope $+2\pi$, confirming that finite strip scalar determinants must never be misrepresented as physical unitary string scattering amplitudes.
