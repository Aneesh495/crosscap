# Contributing to Crosscap

## Development Workflow

1. Inspect `docs/SPECIFICATION.md` and `docs/NUMERICAL_CONTRACTS.md` before modifying mathematical conventions or tolerances.
2. Run the full verification checks locally before committing:
   ```sh
   make build
   make test
   make lint-prose
   ```
3. Any change to core Rust or WebGL2 sources invalidates prior acceptance bundles; regenerate evidence from a clean committed state with `make acceptance` and verify independently with `make verify`.
4. Keep public prose clear, direct, and free of em-dash punctuation.
