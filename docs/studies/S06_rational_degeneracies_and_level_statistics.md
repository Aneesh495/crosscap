# Study S06: Accidental Degeneracies, Continued Fractions, and Integrable Level Statistics

## Question and Hypothesis

Because separation-of-variables strip eigenvalues depend quadratically on $(n, r)$ weighted by inverse square aspect ratio $(L/W)^2$, rational aspect ratios must generate accidental number-theoretic degeneracies ($r_2(n)$ sum-of-squares pairs), whereas quadratic irrational ratios such as the golden ratio $\phi = (1+\sqrt{5})/2$ lift accidental clustering toward Poisson integrable spacing without reaching Wigner-Dyson GOE repulsion.

## Methodology

1. Detect exact integer eigenvalue collisions via `BigRational` tuple checks ([rational.rs](../../crates/crosscap-types/src/rational.rs)) and integer lattice counters ([multi_index.rs](../../crates/crosscap-types/src/multi_index.rs)).
2. Contrast Euclidean continued-fraction convergents ([continued_fraction.rs](../../crates/crosscap-types/src/continued_fraction.rs)) and Sturm root counts ([rational_poly.rs](../../crates/crosscap-types/src/rational_poly.rs)) on rational vs golden-ratio strips.
3. Evaluate smooth Weyl unfolding, Brody variance parameter $q_{\text{Brody}}$, and Dyson-Mehta spectral rigidity $\Delta_3(L)$ in Python ([spectral_statistics.py](../../python/crosscap_lab/spectral_statistics.py)).

## Findings

- **Exact Pythagorean Collisions**: On a square Mobius band ($W = L = 1$), level $\lambda / \pi^2 = 65$ hosts exact non-collinear triples $(7, 4), (1, 8), (8, 1)$ verified in exact rational arithmetic (`exact_rational_detects_pythagorean_accidental_degeneracy_on_square_mobius`), corresponding to classical divisor count $r_2(65) = 16$.
- **Golden Ratio Unfolded Statistics**: On golden-ratio bands ($L/W = \phi$), Hurwitz continued fractions prevent low-denominator Diophantine collapses (`89/55 = [1; 1,1,1,1,1,1,1,2]`), eliminating exact accidental degeneracies; unfolded spacings yield integrable Poisson-like Brody parameter $q < 0.45$ rather than GOE chaos ($q \approx 1$), in agreement with Berry-Tabor theory for separable billiards.
