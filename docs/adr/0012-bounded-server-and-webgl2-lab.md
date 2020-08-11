# ADR 0012: Pure-Rust Bounded HTTP Server and Custom WebGL2 Lab Without Heavy Frontend Frameworks

## Status
Accepted

## Context
Running a live interactive 3D/2D spectral and topological lab requires low-latency communication with the Rust solver, deterministic keyboard/viewport control, and minimal disk footprint within the 5 GB project budget.

## Decision
Implement a bounded pure-Rust HTTP/1.1 static + REST server (`crosscap-server`) paired with zero-dependency strict TypeScript + custom WebGL2/GLSL shaders (`web/src/`) bundled via `bun build` (~24 KB).

## Consequences
- Total web bundle size is ~24 KB with zero `node_modules` bloat.
- Every UI state update executes real Rust computations and enforces domain validation guards synchronously via HTTP 400 structured errors.
