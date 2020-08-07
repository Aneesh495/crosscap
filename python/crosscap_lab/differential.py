"""Differential verification comparing Rust engine artifacts against the
independent 80-digit mpmath oracle.
"""
from __future__ import annotations

import json
import pathlib
from dataclasses import dataclass

import mpmath as mp

from .oracle_mpmath import (
    analytic_modes_mp,
    hatted_eta_mobius_mp,
    heat_trace_mp,
    zeta_determinant_mp,
)


@dataclass(frozen=True)
class DifferentialCheckResult:
    name: str
    rust_value: float
    mpmath_value: str
    abs_diff: float
    rel_diff: float
    passed: bool


def verify_evidence_against_mpmath(evidence_dir: pathlib.Path) -> list[DifferentialCheckResult]:
    """Compare heat traces, determinants, spectrum modes, and worldsheet eta_hat
    in `evidence_dir` against 60-80 digit mpmath."""
    mp.mp.dps = 60
    results: list[DifferentialCheckResult] = []

    # 1. Heat traces
    for path in sorted((evidence_dir / "heat_trace").glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        q = data["query"]
        for pt in data["points"]:
            t = float(pt["t"])
            ref = heat_trace_mp(
                q["kind"],
                q["width"],
                q["length"],
                q["boundary_condition"],
                q["twist_sector"],
                t,
                dps=60,
            )
            rust_v = float(pt["cover_images_f64"])
            abs_d = float(abs(mp.mpf(repr(rust_v)) - ref))
            rel_d = abs_d / float(abs(ref)) if abs(ref) > 0 else abs_d
            results.append(
                DifferentialCheckResult(
                    name=f"heat:{path.stem}:t={t}",
                    rust_value=rust_v,
                    mpmath_value=mp.nstr(ref, 25),
                    abs_diff=abs_d,
                    rel_diff=rel_d,
                    passed=rel_d < 1e-12,
                )
            )

    # 2. Determinants
    for path in sorted((evidence_dir / "determinant").glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        q = data["query"]
        m = float(data["mass"])
        t0 = float(data["zeta_dd106"]["cutoff_or_split"])
        ref = zeta_determinant_mp(
            q["kind"],
            q["width"],
            q["length"],
            q["boundary_condition"],
            q["twist_sector"],
            mass=m,
            t0=t0,
            dps=50,
        )
        rust_v = float(data["zeta_dd106"]["regulated_log_det_prime"])
        abs_d = float(abs(mp.mpf(repr(rust_v)) - ref))
        rel_d = abs_d / float(max(abs(ref), mp.mpf("1.0")))
        results.append(
            DifferentialCheckResult(
                name=f"zeta_det:{path.stem}",
                rust_value=rust_v,
                mpmath_value=mp.nstr(ref, 20),
                abs_diff=abs_d,
                rel_diff=rel_d,
                passed=abs_d < 1e-11,
            )
        )

    # 3. Worldsheet hatted eta P-duality
    for path in sorted((evidence_dir / "worldsheet").glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        for pt in data["points"]:
            t = float(pt["t_open"])
            ref = 1 / hatted_eta_mobius_mp(t, dps=60)
            rust_v = float(pt["open_oscillator_trace"])
            abs_d = float(abs(mp.mpf(repr(rust_v)) - ref))
            rel_d = abs_d / float(abs(ref))
            results.append(
                DifferentialCheckResult(
                    name=f"worldsheet:t={t}",
                    rust_value=rust_v,
                    mpmath_value=mp.nstr(ref, 25),
                    abs_diff=abs_d,
                    rel_diff=rel_d,
                    passed=rel_d < 1e-13,
                )
            )

    # 4. Spectrum analytic modes
    for path in sorted((evidence_dir / "spectrum").glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        cfg = data["operator"]["config"]
        ref_modes = analytic_modes_mp(
            cfg["kind"],
            cfg["width"],
            cfg["length"],
            cfg["boundary_condition"],
            cfg["twist_sector"],
            120.0,
            dps=60,
        )
        rust_modes = data["analytic_modes"]
        assert len(rust_modes) == len(ref_modes), f"{path.stem}: count {len(rust_modes)} != {len(ref_modes)}"
        max_rel = 0.0
        for rm, om in zip(rust_modes, ref_modes):
            assert rm["real_multiplicity"] == om.multiplicity
            rel = float(abs(mp.mpf(repr(rm["eigenvalue"])) - om.eigenvalue) / max(om.eigenvalue, mp.mpf(1)))
            max_rel = max(max_rel, rel)
        results.append(
            DifferentialCheckResult(
                name=f"modes:{path.stem}",
                rust_value=float(rust_modes[-1]["eigenvalue"]),
                mpmath_value=mp.nstr(ref_modes[-1].eigenvalue, 20),
                abs_diff=max_rel,
                rel_diff=max_rel,
                passed=max_rel < 1e-13,
            )
        )

    return results
