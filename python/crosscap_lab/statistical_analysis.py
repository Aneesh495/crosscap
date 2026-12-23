"""Rigorous statistical and spectral fluctuation analysis tools for Crosscap:
1. Berry-Tabor / Bohigas-Giannoni-Schmit (BGS) level-spacing ratio <r> statistic
   testing Poissonian integrability of separable flat strips vs avoided-crossing lifting
   in curved / Aharonov-Bohm holonomy sectors;
2. Ordinary least-squares (OLS) convergence order slope +/- 1-sigma SE estimation
   on FEM P1 O(h^2) and P2 O(h^4) refinement ladders;
3. Autocorrelation and binning/jackknife uncertainty estimator for Wolff cluster MC time series.
"""
from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class SpacingStatisticsReport:
    num_spacings: int
    mean_ratio_r: float
    poisson_expected_r: float
    goe_expected_r: float
    classification: str


@dataclass(frozen=True)
class OlsConvergenceReport:
    slope_order: float
    standard_error: float
    r_squared: float
    intercept_log10: float


def compute_level_spacing_ratio_r(eigenvalues: list[float], tol_deg: float = 1e-9) -> SpacingStatisticsReport:
    """Evaluate consecutive unfolded spacing ratio r_n = min(s_n, s_{n-1}) / max(s_n, s_{n-1}).
    Recall (Oganesyan-Huse 2007):
    - Uncorrelated Poisson spectrum (integrable rectangular/Mobius flat separable billiards): <r> ~ 2 ln(2) - 1 = 0.38629
    - Random Matrix GOE (chaotic / generic non-integrable time-reversal symmetric): <r> ~ 0.5307.
    Note: exact symmetry degeneracies (e.g. s_n == 0 within tol_deg for +-r pairs) are filtered out
    into desymmetrized distinct energy levels before computing consecutive gaps!
    """
    distinct: list[float] = []
    for v in sorted(eigenvalues):
        if v <= 1e-10:
            continue
        if not distinct or abs(v - distinct[-1]) > tol_deg:
            distinct.append(v)

    spacings = [distinct[i + 1] - distinct[i] for i in range(len(distinct) - 1)]
    ratios: list[float] = []
    for i in range(len(spacings) - 1):
        s0, s1 = spacings[i], spacings[i + 1]
        hi = max(s0, s1)
        if hi > 1e-12:
            ratios.append(min(s0, s1) / hi)

    mean_r = sum(ratios) / len(ratios) if ratios else 0.0
    poisson_r = 2.0 * math.log(2.0) - 1.0  # ~0.38629
    goe_r = 0.5307
    cls = "integrable_poisson_like" if abs(mean_r - poisson_r) < abs(mean_r - goe_r) else "repulsive_goe_like"

    return SpacingStatisticsReport(
        num_spacings=len(ratios),
        mean_ratio_r=mean_r,
        poisson_expected_r=poisson_r,
        goe_expected_r=goe_r,
        classification=cls,
    )


def fit_ols_convergence_order(mesh_h: list[float], errors: list[float]) -> OlsConvergenceReport:
    """Fit log10(err) = p * log10(h) + c via ordinary least squares with standard error."""
    if len(mesh_h) != len(errors) or len(mesh_h) < 3:
        raise ValueError("Need at least 3 refinement points of equal length")
    if any(not math.isfinite(h) or h <= 0 for h in mesh_h):
        raise ValueError("Mesh widths must be finite and positive")
    if any(not math.isfinite(e) or e < 0 for e in errors):
        raise ValueError("Errors must be finite and nonnegative")
    xs = [math.log10(h) for h in mesh_h]
    ys = [math.log10(max(e, 1e-16)) for e in errors]
    n = float(len(xs))
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if min(xs) == max(xs):
        raise ValueError("Need distinct mesh widths to identify a convergence slope")
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    slope = sxy / max(sxx, 1e-30)
    intercept = my - slope * mx
    ssr = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt((ssr / max(len(xs) - 2, 1)) / max(sxx, 1e-30))
    r2 = 1.0 - (ssr / max(syy, 1e-30))
    return OlsConvergenceReport(
        slope_order=slope,
        standard_error=se,
        r_squared=r2,
        intercept_log10=intercept,
    )


def jackknife_mean_and_error(samples: list[float], num_blocks: int = 10) -> tuple[float, float]:
    """Delete-1 block jackknife estimator accounting for correlated Monte Carlo blocks."""
    n = len(samples)
    if n < num_blocks or num_blocks < 2:
        mean_v = sum(samples) / max(n, 1)
        return mean_v, 0.0
    bsize = n // num_blocks
    block_means = [
        sum(samples[k * bsize : (k + 1) * bsize]) / bsize
        for k in range(num_blocks)
    ]
    full_mean = sum(block_means) / num_blocks
    var = ((num_blocks - 1.0) / num_blocks) * sum((bm - full_mean) ** 2 for bm in block_means)
    return full_mean, math.sqrt(var)
