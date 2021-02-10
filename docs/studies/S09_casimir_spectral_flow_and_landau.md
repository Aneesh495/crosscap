# Study S09: Casimir Energy Sign Reversal, Aharonov-Bohm Spectral Flow, and Magnetic Landau Walls

## Question and Hypothesis

Because transverse boundary reflections flip longitudinal parity selection on a Mobius band relative to an untwisted annulus, finite-aspect vacuum energy $E_C(\rho) = \frac{1}{2}\zeta_\Delta(-1/2)$, continuous U(1) seam-holonomy spectra, and perpendicular magnetic flux bands must exhibit sharp topological phase shifts absent on orientable cylinders.

## Methodology

1. Sweep Casimir aspect ratio $\rho = L/W \in [0.5, 3.0]$ in both Rust ([epstein_zeta.rs](../../crates/crosscap-spectral/src/epstein_zeta.rs)) and Python 50-digit quadrature ([experiments.py](../../python/crosscap_lab/experiments.py)).
2. Track U(1) seam-holonomy eigenvalue branches $\lambda_k(\theta)$ for $\theta \in [0, 2\pi]$ ([spectral_flow.rs](../../crates/crosscap-spectral/src/spectral_flow.rs)) alongside repulsive Gross-Pitaevskii nonlinear persistent currents ([kohn_sham_strip.rs](../../crates/crosscap-spectral/src/kohn_sham_strip.rs)).
3. Diagonalize transverse magnetic Schrödinger operators under uniform pseudo-scalar $B$ vs sign-flipping seam magnetic 2-forms ([landau_levels_strip.rs](../../crates/crosscap-spectral/src/landau_levels_strip.rs)).

## Findings

- **Casimir Sign and Sector Divergence**: Mobius and Annulus Casimir energies diverge sharply across aspect ratios $\rho$ with split-point invariance $< 10^{-11}$, reflecting opposite parity shifts across longitudinal windings.
- **2-Pi Monodromy and Sector Swap**: Adiabatic insertion of holonomy $\theta: 0 \to \pi$ continuously transports the untwisted Mobius ground state into the twisted sector, returning identically to the starting spectrum at $\theta = 2\pi$ while driving $2\pi$-periodic nonlinear superfluid persistent currents.
- **Chiral Snake Domain Walls**: When an ordinary 2-form magnetic field crosses the orientation-reversing Mobius seam, $B \mapsto -B$ enforces a effective symmetric well $(k_y - B|\sigma - W/2|)^2$ that depresses the lowest magnetic subband energy relative to a uniform bulk annulus Landau level (`snake_state_gap_suppression > 0`).
