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
    if not math.isfinite(tol_deg) or tol_deg < 0:
        raise ValueError("Degeneracy tolerance must be finite and nonnegative")
    if any(not math.isfinite(v) for v in eigenvalues):
        raise ValueError("Eigenvalues must be finite")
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
    # Preserve the numeric zero sentinel for existing report readers, but
    # explicitly mark the absence of ratio evidence rather than classifying it.
    cls = ("insufficient_spacing_data" if not ratios else
           "integrable_poisson_like" if abs(mean_r - poisson_r) < abs(mean_r - goe_r)
           else "repulsive_goe_like")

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
    if any(not math.isfinite(e) or e <= 0 for e in errors):
        raise ValueError("Errors must be finite and positive for logarithmic convergence")
    # Log coordinates relative to a represented reference preserve differences
    # of adjacent large values whose absolute log10 values round identically.
    def relative_log(value, reference):
        difference = value - reference
        if abs(difference) <= 0.5 * reference:
            return math.log1p(difference / reference) / math.log(10.)
        return math.log10(value) - math.log10(reference)
    x0, y0 = mesh_h[0], errors[0]
    xs = [relative_log(h, x0) for h in mesh_h]
    ys = [relative_log(e, y0) for e in errors]
    n = float(len(xs))
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if min(xs) == max(xs):
        raise ValueError("Need distinct mesh widths to identify a convergence slope")
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    slope = sxy / sxx
    intercept = (math.log10(y0) + my) - slope * (math.log10(x0) + mx)
    ssr = sum(((y - my) - slope * (x - mx)) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt((ssr / max(len(xs) - 2, 1)) / sxx)
    r2 = 1.0 - ssr / syy if syy > 0 else (1.0 if ssr == 0 else 0.0)
    return OlsConvergenceReport(
        slope_order=slope,
        standard_error=se,
        r_squared=r2,
        intercept_log10=intercept,
    )


def jackknife_mean_and_error(samples: list[float], num_blocks: int = 10) -> tuple[float, float]:
    """Balanced contiguous delete-block jackknife for a correlated series.

    All observations participate. For unequal blocks use deletion weights
    (1 - block_size/n), reducing to the usual (B-1)/B jackknife formula
    for equal blocks. The statistic is the full-sample mean, not the
    unweighted mean of a truncated set of block means.
    """
    n = len(samples)
    if any(not math.isfinite(x) for x in samples):
        raise ValueError("Jackknife samples must be finite")
    mean_v = math.fsum(x / n for x in samples) if n else 0.0
    if n < num_blocks or num_blocks < 2:
        return mean_v, 0.0
    bsize, remainder = divmod(n, num_blocks)
    start = 0
    scaled_errors = []
    for k in range(num_blocks):
        size = bsize + (k < remainder)
        block_mean = math.fsum(x / size for x in samples[start : start + size])
        # theta_(-block) - theta = w/(1-w) * (theta - block_mean).
        # Weighted squared deviations avoid separately reconstructing large sums.
        weight = size / n
        scaled_errors.append(weight / math.sqrt(1.0 - weight) * (mean_v - block_mean))
        start += size
    return mean_v, math.hypot(*scaled_errors)
