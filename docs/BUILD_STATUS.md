# Build Status

- **Repository**: `Aneesh495/crosscap-lab`
- **Active Phase**: Complete implementation (`G01..G16`), Python/mpmath oracle suite, WebGL2 browser E2E, research studies (`S01..S12`), walkthroughs (`W01..W04`), and unified thesis synthesis
- **Source Footprint Gate**: Passed `30,070` nonblank, noncomment authored LOC across `crates/`, `python/`, and `web/src/` (minimum threshold: `30,000`)
- **Workspace Crates**: `crosscap-types`, `crosscap-geometry`, `crosscap-topology`, `crosscap-fem`, `crosscap-spectral`, `crosscap-worldsheet`, `crosscap-server`, `crosscap-verify`, `crosscap-cli`

## Requirement Gate Matrix

| Gate | Status | Backing Implementation and Verification |
|---|---|---|
| G01 | implemented | Frozen conventions in `docs/SPECIFICATION.md`, `crosscap-types` units/precision (`DdReal`, `QdReal`, `BigRational`), `ToleranceProfile` |
| G02 | implemented | `crosscap-topology`: half-edge cycles, orientation obstruction loop, integral SNF `BigInt` homology (`Z` + `Z2`), $w_1$, $Pin^-$ ABK |
| G03 | implemented | `crosscap-topology` & `crosscap-fem`: seam identification, quotient gauge shifts (`seam_gauge_max_drift = 0.0`), negative-width / singular / degenerate mesh rejections |
| G04 | implemented | `crosscap-geometry`: intrinsic flat quotient vs twisted pullback bands, Meeks minimal $H=0$, Darboux/Bishop holonomy, Calugareanu-White linking |
| G05 | implemented | `crosscap-fem`: quotient P1 ($O(h^2)$), P2 ($O(h^4)$), P3 Lobatto ($O(h^6)$), Shen-Chebyshev spectral collocation, double-cover deck parity projection |
| G06 | implemented | `crosscap-spectral`: analytic separation-of-variables enumeration, double-cover degenerate spectral pairing, Prufer shooting, WKB quantization |
| G07 | implemented | `crosscap-spectral`: mode-sum vs cover-image heat trace matching (`DdReal` / `QdReal`), Minakshisundaram-Pleijel heat moment extraction |
| G08 | implemented | `crosscap-spectral`: Mellin-Ewald split-invariant $\zeta$-determinant, lattice discrete product subtraction, explicit Neumann zero-mode volume |
| G09 | implemented | `crosscap-spectral`: Casimir energy aspect-ratio sweeps (`DdReal`), AB spectral flow, Landau strip spectra, Ray-Singer covering torsion |
| G10 | implemented | `crosscap-worldsheet`: real hatted $\hat{\eta}$ Mobius $P$-duality to 25+ digits, minimal model ladder, $SU(2)_k$ WZW, $Z_k$ parafermion, $U(1)$ Cardy-Ishibashi |
| G11 | implemented | `crosscap-worldsheet`: exact Ising enumeration vs transfer matrix, Kaufman Pfaffian, Onsager scaling, $Q=3$ Potts, Wolff MC, $SO(32)$ tadpole scope |
| G12 | implemented | `docs/EXPERIMENT_PLAN.md` (`H01..H12`) and `python/crosscap_lab/` (`mpmath` 80-digit oracles, statistical jackknife/Rigidity, symbolic checks) |
| G13 | implemented | `crosscap-server` + `web/` (TypeScript WebGL2 + 9 tabbed analysis panels) verified via `tsc`, `bun build`, and desktop/mobile Playwright E2E |
| G14 | implemented | 12 ADRs (`docs/adr/`), 18 `.dot`/`.svg` diagrams (`docs/diagrams/`), 4 walkthroughs (`W01..W04`), 12 studies (`S01..S12`), `docs/thesis/THESIS.md` |
| G15 | implemented | `python/crosscap_lab/figures.py` and `table_emitter.py` wired cleanly into `make paper` |
| G16 | implemented | `crosscap-verify`: semantic artifact replay, FEM residual audit, convergence audit, `cross_validation_matrix`, and 7/7 negative controls (`NC01..NC07`) |

## Observed Local Preflight Benchmarks

- `cargo test --workspace`: all crate unit suites passed with 0 failures (`fem`: 30, `geometry`: 32, `spectral`: 30, `worldsheet`: 27, `server`: 2, plus `types`, `topology`, `verify`, `cli`)
- `make bench`: 16x32 FEM assembly `0.00171 s`, 12-mode Lanczos solve `0.0581 s` (`max_eigen_residual = 8.43e-13`), `dd106` heat trace `0.000189 s` (`heat_max_rel_diff = 0.0`), 7x24 Ising transfer `0.00618 s`
- `make stress`: `all_guards_held = true`, `seam_gauge_max_drift = 0.0`
- `npm run test:e2e`: Playwright desktop (`1440x900`) and mobile (`390x844`) verification passed
- `make lint-prose`: passed with zero forbidden em-dash characters
- Python suite (`ruff`, `mypy`, `pytest` 6/6, `symbolic_checks` 4/4): passed

## Release Verification Protocol

Full acceptance (`--profile full`), independent verification (`make verify`), publication figure/table synthesis (`make paper`), live browser E2E (`npm run test:e2e`), and tarball packaging (`make release`) are executed from a clean, unmodified git checkout matching `origin/main` so `G16_self_verify` validates clean source identity (`git status --porcelain` empty).
