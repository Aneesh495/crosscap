"""Differential tests comparing Rust engine outputs against 80-digit mpmath."""
from __future__ import annotations

import pathlib
import subprocess

import mpmath as mp
from crosscap_lab.differential import verify_evidence_against_mpmath
from crosscap_lab.oracle_mpmath import (
    analytic_modes_mp,
    dedekind_eta_mp,
    hatted_eta_mobius_mp,
    heat_trace_mp,
    zeta_determinant_mp,
)


def test_mpmath_oracle_p_duality_to_70_digits() -> None:
    mp.mp.dps = 80
    for t in [0.07, 0.25, 0.8, 2.5]:
        t_mp = mp.mpf(str(t))
        lhs = 1 / hatted_eta_mobius_mp(t_mp, dps=80)
        rhs = mp.sqrt(2 * t_mp) / hatted_eta_mobius_mp(1 / (4 * t_mp), dps=80)
        rel = abs(lhs - rhs) / abs(lhs)
        assert rel < mp.mpf("1e-70"), f"t={t}: rel={rel}"


def test_mpmath_oracle_s_duality_dedekind_eta() -> None:
    mp.mp.dps = 80
    for t in [0.2, 0.9, 3.1]:
        t_mp = mp.mpf(str(t))
        lhs = dedekind_eta_mp(1 / t_mp, dps=80)
        rhs = mp.sqrt(t_mp) * dedekind_eta_mp(t_mp, dps=80)
        assert abs(lhs - rhs) / abs(lhs) < mp.mpf("1e-70")


def test_mpmath_zeta_determinant_split_invariance() -> None:
    z1 = zeta_determinant_mp("Mobius", 1.0, 2.0, "Dirichlet", "Untwisted", mass=0.5, t0=0.15, dps=50)
    z2 = zeta_determinant_mp("Mobius", 1.0, 2.0, "Dirichlet", "Untwisted", mass=0.5, t0=0.45, dps=50)
    assert abs(z1 - z2) < mp.mpf("1e-25")


def test_rust_engine_matches_mpmath_oracle(tmp_path: pathlib.Path) -> None:
    root = pathlib.Path(__file__).resolve().parents[2]
    ev_dir = tmp_path / "ev"
    # Run crosscap validate (or acceptance) into tmp_path
    proc = subprocess.run(
        ["cargo", "run", "--quiet", "--bin", "crosscap", "--", "validate", "--out", str(ev_dir)],
        cwd=root,
        check=False,
        capture_output=True,
        text=True,
    )
    # Note: validate may exit nonzero until docs/thesis is written, but all raw artifacts exist!
    assert (ev_dir / "heat_trace").is_dir(), proc.stderr
    checks = verify_evidence_against_mpmath(ev_dir)
    assert len(checks) >= 15
    failed = [c for c in checks if not c.passed]
    assert not failed, f"Differential mismatches: {failed}"


def test_analytic_mode_cover_union() -> None:
    m_plus = analytic_modes_mp("Mobius", 1.0, 2.1, "Neumann", "Untwisted", 80.0, dps=40)
    m_minus = analytic_modes_mp("Mobius", 1.0, 2.1, "Neumann", "Twisted", 80.0, dps=40)
    m_cov = analytic_modes_mp("DoubleCover", 1.0, 2.1, "Neumann", "Untwisted", 80.0, dps=40)
    sum_mult = sum(m.multiplicity for m in m_plus) + sum(m.multiplicity for m in m_minus)
    assert sum_mult == sum(m.multiplicity for m in m_cov)
    h_mob = heat_trace_mp("Mobius", 1.0, 2.1, "Neumann", "Untwisted", 0.4, dps=50)
    h_tw = heat_trace_mp("Mobius", 1.0, 2.1, "Neumann", "Twisted", 0.4, dps=50)
    h_cov = heat_trace_mp("DoubleCover", 1.0, 2.1, "Neumann", "Untwisted", 0.4, dps=50)
    assert abs((h_mob + h_tw) - h_cov) < mp.mpf("1e-45")


def test_python_spectral_statistics_and_topology_oracle() -> None:
    from crosscap_lab.spectral_statistics import analyze_mobius_level_statistics
    from crosscap_lab.symbolic_checks import run_all_symbolic_checks
    from crosscap_lab.topology_invariants import triangulated_grid_homology_z2

    sym = run_all_symbolic_checks()
    assert len(sym) == 4
    assert all(r.passed for r in sym)

    rep_irr = analyze_mobius_level_statistics("Mobius", 1.0, (1.0 + 5.0**0.5) * 0.5, "Dirichlet", "Untwisted", 1800.0)
    assert rep_irr.num_unfolded_levels > 80
    assert rep_irr.estimated_brody_q < 0.45

    mob = triangulated_grid_homology_z2("Mobius", 4, 6)
    ann = triangulated_grid_homology_z2("Annulus", 4, 6)
    kln = triangulated_grid_homology_z2("KleinBottle", 4, 6)
    assert mob.euler_characteristic == 0 and mob.betti_z2 == (1, 1, 0)
    assert ann.euler_characteristic == 0 and ann.betti_z2 == (1, 1, 0)
    assert kln.euler_characteristic == 0 and kln.betti_z2 == (1, 2, 1)
    assert kln.abk_pin_minus_classes == (-2, 0, 2)
