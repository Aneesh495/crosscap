"""Quantum chaos and integrable spectral statistics analyzer for Mobius quotients:
unfolds eigenvalue sequences via smooth two-term Weyl integration, computes normalized
nearest-neighbor spacing distribution P(s), Brody repulsion parameter q_Brody, and
Dyson-Mehta spectral rigidity Delta_3(L) separating Poisson integrable rectangles/Mobius
bands from Wigner-Dyson GOE chaotic billiards.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .oracle_mpmath import BcStr, SurfaceStr, TwistStr, analytic_modes_mp


@dataclass(frozen=True)
class SpectralStatisticsReport:
    surface: str
    aspect_ratio: float
    num_unfolded_levels: int
    mean_spacing: float
    spacing_variance: float
    small_spacing_fraction: float
    dyson_mehta_delta3_at_l5: float
    estimated_brody_q: float


def weyl_smooth_count(
    surface: SurfaceStr,
    width: float,
    length: float,
    bc: BcStr,
    lam: float,
) -> float:
    area = 2.0 * width * length if surface == "DoubleCover" else width * length
    if surface == "KleinBottle":
        perim = 0.0
    elif surface == "DoubleCover":
        perim = 4.0 * length
    else:
        perim = 2.0 * length
    bc_sign = 1.0 if bc == "Neumann" else (-1.0 if bc == "Dirichlet" else 0.0)
    return (area / (4.0 * math.pi)) * lam + bc_sign * (perim / (4.0 * math.pi)) * math.sqrt(max(0.0, lam))


def compute_dyson_mehta_delta3(unfolded: list[float], window_l: float) -> float:
    """Compute least-squares best-fit linear deviation Delta_3(L) over non-overlapping
    windows of length L in unfolded energy units `e_i` (Poisson gives L/15, GOE gives ~ (1/pi^2) ln L).
    """
    if not unfolded or window_l <= 0.5:
        return 0.0
    e_min = unfolded[0]
    e_max = unfolded[-1]
    n_win = max(1, int((e_max - e_min) / window_l) - 1)
    deltas: list[float] = []
    for w in range(n_win):
        a = e_min + w * window_l
        b = a + window_l
        pts = [x for x in unfolded if a <= x < b]
        if len(pts) < 2:
            continue
        # Sample 24 quadrature points inside [a, b] for exact piecewise staircase least-squares variance
        m = 24
        xs: list[float] = []
        ys: list[float] = []
        for k in range(m):
            xk = a + (k + 0.5) * window_l / m
            count = sum(1 for p in pts if p <= xk)
            xs.append(xk - (a + 0.5 * window_l))
            ys.append(float(count))
        mean_y = sum(ys) / m
        sxx = sum(x * x for x in xs)
        sxy = sum(x * (y - mean_y) for x, y in zip(xs, ys, strict=True))
        slope = sxy / max(sxx, 1e-12)
        sse = sum((y - (mean_y + slope * x)) ** 2 for x, y in zip(xs, ys, strict=True))
        deltas.append(sse / m)
    return sum(deltas) / max(len(deltas), 1)


def analyze_mobius_level_statistics(
    surface: SurfaceStr,
    width: float,
    length: float,
    bc: BcStr,
    twist: TwistStr,
    lam_max: float = 2200.0,
) -> SpectralStatisticsReport:
    modes = analytic_modes_mp(surface, width, length, bc, twist, lam_max, dps=30)
    raw_levels: list[float] = []
    for m in sorted(modes, key=lambda x: float(x.eigenvalue)):
        val = float(m.eigenvalue)
        if val <= 1e-10:
            continue
        for _ in range(m.multiplicity):
            raw_levels.append(val)

    unfolded = [weyl_smooth_count(surface, width, length, bc, lam) for lam in raw_levels]
    # Shift so first unfolded point > 0
    spacings = [unfolded[i + 1] - unfolded[i] for i in range(len(unfolded) - 1)]
    mean_s = sum(spacings) / max(len(spacings), 1)
    norm_sp = [s / max(mean_s, 1e-12) for s in spacings]
    var_s = sum((s - 1.0) ** 2 for s in norm_sp) / max(len(norm_sp), 1)
    small_frac = sum(1 for s in norm_sp if s < 0.25) / max(len(norm_sp), 1)

    # Brody variance interpolation: Poisson -> var=1.0 (q=0), Wigner GOE -> var=(4/pi - 1) ~ 0.273 (q=1)
    q_est = max(0.0, min(1.0, (1.0 - var_s) / (1.0 - (4.0 / math.pi - 1.0))))
    delta3_5 = compute_dyson_mehta_delta3(unfolded, 5.0)

    return SpectralStatisticsReport(
        surface=surface,
        aspect_ratio=length / width,
        num_unfolded_levels=len(unfolded),
        mean_spacing=mean_s,
        spacing_variance=var_s,
        small_spacing_fraction=small_frac,
        dyson_mehta_delta3_at_l5=delta3_5,
        estimated_brody_q=q_est,
    )
