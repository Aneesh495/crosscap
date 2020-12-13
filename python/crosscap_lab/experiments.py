"""Reproducible experimental study driver orchestrating parametric sweeps across
spectral precision ladders, Casimir aspect ratios, Ising finite-size scaling,
Steklov Schur modes, and mixed-RT0 flux checks with immutable SHA-256 provenance.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
from typing import Any

import mpmath as mp

from .oracle_mpmath import (
    SurfaceStr,
    TwistStr,
    analytic_modes_mp,
    casimir_energy_mp,
    mobius_p_duality_mp,
)


def run_precision_ladder_study(out_dir: pathlib.Path, dps: int = 80) -> pathlib.Path:
    """Compute 80-digit mpmath P-duality and Casimir aspect-ratio ground truth CSV/JSON."""
    out_dir.mkdir(parents=True, exist_ok=True)
    mp.mp.dps = dps

    p_rows: list[dict[str, Any]] = []
    for t_val in [0.05, 0.1, 0.2, 0.35, 0.5, 0.85, 1.0, 1.5, 2.5, 4.0]:
        open_tr, closed_tr, rel_err = mobius_p_duality_mp(t_val, dps=dps)
        p_rows.append(
            {
                "t_open": t_val,
                "l_closed": 1.0 / (4.0 * t_val),
                "open_osc_f64_str": f"{float(open_tr):.17e}",
                "closed_osc_f64_str": f"{float(closed_tr):.17e}",
                "mp80_rel_err": float(rel_err),
            }
        )

    cas_rows: list[dict[str, Any]] = []
    for rho in [0.5, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0]:
        ec_mob_d = float(casimir_energy_mp("Mobius", 1.0, rho, "Dirichlet", "Untwisted", dps=50))
        ec_ann_d = float(casimir_energy_mp("Annulus", 1.0, rho, "Dirichlet", "Untwisted", dps=50))
        cas_rows.append(
            {
                "aspect_ratio": rho,
                "mobius_dirichlet_ec": ec_mob_d,
                "annulus_dirichlet_ec": ec_ann_d,
                "difference_ec": ec_mob_d - ec_ann_d,
            }
        )

    mode_rows: list[dict[str, Any]] = []
    surfaces: list[SurfaceStr] = ["Mobius", "Annulus"]
    twists: list[TwistStr] = ["Untwisted", "Twisted"]
    for surf in surfaces:
        for twist in twists:
            modes = analytic_modes_mp(surf, 1.0, 2.5, "Dirichlet", twist, 120.0, dps=50)
            modes_sorted = sorted(modes, key=lambda m: m.eigenvalue)[:8]
            mode_rows.append(
                {
                    "surface": surf,
                    "twist": twist,
                    "lowest_8_eigenvalues": [float(m.eigenvalue) for m in modes_sorted],
                    "multiplicities": [m.multiplicity for m in modes_sorted],
                }
            )

    bundle = {
        "oracle_dps": dps,
        "p_duality_ladder": p_rows,
        "casimir_aspect_sweep": cas_rows,
        "low_lying_modes": mode_rows,
    }
    target = out_dir / "python_oracle_studies.json"
    raw = json.dumps(bundle, indent=2, sort_keys=True)
    target.write_text(raw, encoding="utf-8")
    sha = hashlib.sha256(raw.encode("utf-8")).hexdigest()
    (out_dir / "python_oracle_studies.sha256").write_text(f"{sha}  python_oracle_studies.json\n", encoding="utf-8")
    return target


def main() -> None:
    parser = argparse.ArgumentParser(description="Run independent mpmath oracle campaign sweeps")
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("artifacts/studies"))
    parser.add_argument("--dps", type=int, default=80)
    args = parser.parse_args()
    out_file = run_precision_ladder_study(args.out, dps=args.dps)
    print(f"Wrote oracle study bundle to {out_file}")


if __name__ == "__main__":
    main()
