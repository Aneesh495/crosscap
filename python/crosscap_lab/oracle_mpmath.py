"""Independent 80-digit mpmath reference oracle for Mobius spectral geometry,
heat kernels, zeta determinants, Casimir energy, and worldsheet P-duality.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import mpmath as mp

SurfaceStr = Literal["Mobius", "Annulus", "DoubleCover", "KleinBottle"]
BcStr = Literal["Dirichlet", "Neumann", "Periodic"]
TwistStr = Literal["Untwisted", "Twisted"]


@dataclass(frozen=True)
class OracleMode:
    n: int
    r_abs: int
    multiplicity: int
    eigenvalue: mp.mpf


def set_precision(dps: int = 80) -> None:
    mp.mp.dps = dps


def analytic_modes_mp(
    surface: SurfaceStr,
    width: float,
    length: float,
    bc: BcStr,
    twist: TwistStr,
    lambda_max: float,
    dps: int = 80,
) -> list[OracleMode]:
    """Enumerate exact eigenvalues and real multiplicities in mpmath."""
    mp.mp.dps = dps
    w = mp.mpf(str(width))
    l = mp.mpf(str(length))
    pi2 = mp.pi**2
    eta = 1 if twist == "Untwisted" else -1
    max_n = int(mp.ceil(mp.sqrt(lambda_max) * w / mp.pi)) + 2
    max_r = int(mp.ceil(mp.sqrt(lambda_max) * l / mp.pi)) + 2

    modes: list[OracleMode] = []
    if surface == "Mobius":
        n_start = 0 if bc == "Neumann" else 1
        shift = 0 if bc == "Neumann" else 1
        for n in range(n_start, max_n + 1):
            refl = 1 if (n + shift) % 2 == 0 else -1
            for r in range(max_r + 1):
                tau_p = 1 if r % 2 == 0 else -1
                if refl * tau_p != eta:
                    continue
                lam = pi2 * (mp.mpf(n * n) / (w * w) + mp.mpf(r * r) / (l * l))
                if lam > mp.mpf(str(lambda_max)) + mp.mpf("1e-20"):
                    break
                modes.append(OracleMode(n=n, r_abs=r, multiplicity=1 if r == 0 else 2, eigenvalue=lam))
    elif surface in ("Annulus", "DoubleCover"):
        n_start = 0 if bc == "Neumann" else 1
        l_eff = 2 * l if surface == "DoubleCover" else l
        anti = surface == "Annulus" and twist == "Twisted"
        max_m = int(mp.ceil(mp.sqrt(lambda_max) * l_eff / (2 * mp.pi))) + 2
        for n in range(n_start, max_n + 1):
            for m in range(max_m + 1):
                r_int = 2 * m + 1 if anti else 2 * m
                lam = pi2 * (mp.mpf(n * n) / (w * w) + mp.mpf(r_int * r_int) / (l_eff * l_eff))
                if lam > mp.mpf(str(lambda_max)) + mp.mpf("1e-20"):
                    break
                modes.append(
                    OracleMode(n=n, r_abs=r_int, multiplicity=1 if r_int == 0 else 2, eigenvalue=lam)
                )
    else:  # KleinBottle
        for n in range(max_n + 1):
            branches = [(1, "cos")] if n == 0 else [(1, "cos"), (-1, "sin")]
            for refl, _ in branches:
                for r in range(max_r + 1):
                    tau_p = 1 if r % 2 == 0 else -1
                    if refl * tau_p != eta:
                        continue
                    lam = pi2 * (mp.mpf((2 * n) ** 2) / (w * w) + mp.mpf(r * r) / (l * l))
                    if lam > mp.mpf(str(lambda_max)) + mp.mpf("1e-20"):
                        break
                    modes.append(
                        OracleMode(n=n, r_abs=r, multiplicity=1 if r == 0 else 2, eigenvalue=lam)
                    )
    modes.sort(key=lambda m: m.eigenvalue)
    return modes


def heat_trace_mp(
    surface: SurfaceStr,
    width: float,
    length: float,
    bc: BcStr,
    twist: TwistStr,
    t: float,
    dps: int = 80,
) -> mp.mpf:
    """Evaluate exact heat trace via mpmath jtheta / mode sum."""
    mp.mp.dps = dps
    t_mp = mp.mpf(str(t))
    lam_cut = float(mp.mpf("120") / t_mp) + 100.0
    modes = analytic_modes_mp(surface, width, length, bc, twist, lam_cut, dps=dps)
    return mp.fsum(m.multiplicity * mp.exp(-t_mp * m.eigenvalue) for m in modes)


def hatted_eta_mobius_mp(t: float | mp.mpf, dps: int = 80) -> mp.mpf:
    """Evaluate real hatted Mobius Dedekind eta(1/2 + i*t) to 80 digits."""
    mp.mp.dps = dps
    t_mp = t if isinstance(t, mp.mpf) else mp.mpf(str(t))
    if t_mp < mp.mpf("0.4"):
        return mp.power(2 * t_mp, -mp.mpf("0.5")) * hatted_eta_mobius_mp(1 / (4 * t_mp), dps=dps)
    q = mp.exp(-2 * mp.pi * t_mp)
    pref = mp.exp(-mp.pi * t_mp / 12)
    prod = mp.mpf(1)
    qn = q
    for n in range(1, 512):
        prod *= 1 + qn if n % 2 == 1 else 1 - qn
        if abs(qn) < mp.mpf("1e-85"):
            break
        qn *= q
    return pref * prod


def dedekind_eta_mp(t: float | mp.mpf, dps: int = 80) -> mp.mpf:
    """Evaluate real Dedekind eta(i*t) to 80 digits."""
    mp.mp.dps = dps
    t_mp = t if isinstance(t, mp.mpf) else mp.mpf(str(t))
    if t_mp < mp.mpf("0.6"):
        return mp.power(t_mp, -mp.mpf("0.5")) * dedekind_eta_mp(1 / t_mp, dps=dps)
    q = mp.exp(-2 * mp.pi * t_mp)
    pref = mp.exp(-mp.pi * t_mp / 12)
    prod = mp.mpf(1)
    qn = q
    for _ in range(1, 512):
        prod *= 1 - qn
        if abs(qn) < mp.mpf("1e-85"):
            break
        qn *= q
    return pref * prod


def zeta_determinant_mp(
    surface: SurfaceStr,
    width: float,
    length: float,
    bc: BcStr,
    twist: TwistStr,
    mass: float = 0.0,
    t0: float = 0.25,
    dps: int = 60,
) -> mp.mpf:
    """Independent mpmath adaptive Mellin-split evaluator for log det'(Delta + m^2)."""
    mp.mp.dps = dps
    w = mp.mpf(str(width))
    l = mp.mpf(str(length))
    m = mp.mpf(str(mass))
    m2 = m * m
    t0_mp = mp.mpf(str(t0))

    area = 2 * w * l if surface == "DoubleCover" else w * l
    perim = mp.mpf(0) if surface == "KleinBottle" else (4 * l if surface == "DoubleCover" else 2 * l)
    bc_sign = 1 if bc == "Neumann" else (-1 if bc == "Dirichlet" else 0)
    has_zero = (bc in ("Neumann", "Periodic")) and twist == "Untwisted"
    n0 = mp.mpf(1 if has_zero else 0)

    a0 = area / (4 * mp.pi)
    a_half = bc_sign * perim / (8 * mp.sqrt(mp.pi))

    def k_cover(t_val: mp.mpf) -> mp.mpf:
        # Exact Poisson-resummed mpmath theta evaluator
        return _heat_cover_mp(surface, w, l, bc, twist, t_val)

    def uv_integrand(u: mp.mpf) -> mp.mpf:
        t = t0_mp * u * u
        if t < mp.mpf("1e-4") * min(w * w, l * l):
            return mp.mpf(0)
        kt = k_cover(t)
        asymp = a0 / t + a_half / mp.sqrt(t)
        return (2 / u) * mp.exp(-m2 * t) * (kt - asymp)

    # Find decay scale from lowest nonzero mode
    modes = analytic_modes_mp(surface, width, length, bc, twist, 150.0, dps=dps)
    lam1 = next((mod.eigenvalue for mod in modes if mod.eigenvalue > mp.mpf("1e-12")), mp.mpf(1))
    t_max = t0_mp + 65 / (m2 + lam1)

    uv_int = mp.quad(uv_integrand, [0, 1])
    ir_int = mp.quad(lambda t: mp.exp(-m2 * t) * (k_cover(t) - n0) / t, [t0_mp, t_max])

    z_mp = m2 * t0_mp
    ein_z = mp.quad(lambda u: (1 - mp.exp(-u)) / u, [0, z_mp]) if z_mp > 0 else mp.mpf(0)
    term_a0 = a0 * (-mp.exp(-z_mp) / t0_mp - m2 * (1 + mp.euler + mp.log(t0_mp) - ein_z))
    term_ahalf = a_half * (
        -2 * mp.exp(-z_mp) / mp.sqrt(t0_mp)
        - 2 * m * mp.sqrt(mp.pi) * mp.erf(m * mp.sqrt(t0_mp))
    )
    term_n0 = -n0 * (mp.euler + mp.log(t0_mp) - ein_z)
    log_det_prime = -(uv_int + ir_int + term_a0 + term_ahalf + term_n0)
    if m > 0 and n0 > 0:
        return log_det_prime + n0 * mp.log(m2)
    return log_det_prime


def mobius_p_duality_mp(t: float, dps: int = 80) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """Verify Mobius P-duality open-channel hatted eta vs closed crosscap trace to 80 digits."""
    mp.mp.dps = dps
    t_mp = mp.mpf(str(t))
    l_cl = 1 / (4 * t_mp)
    q = mp.exp(-2 * mp.pi * t_mp)
    pref_open = mp.exp(-mp.pi * t_mp / 12)
    prod_open = mp.mpf(1)
    qn = q
    for n in range(1, 1024):
        prod_open *= 1 + qn if n % 2 == 1 else 1 - qn
        if abs(qn) < mp.mpf("1e-85"):
            break
        qn *= q
    open_osc = 1 / (pref_open * prod_open)
    closed_osc = mp.sqrt(2 * t_mp) / hatted_eta_mobius_mp(l_cl, dps=dps)
    rel_err = abs(open_osc - closed_osc) / abs(open_osc)
    return open_osc, closed_osc, rel_err


def casimir_energy_mp(
    surface: SurfaceStr,
    width: float,
    length: float,
    bc: BcStr,
    twist: TwistStr,
    t0: float = 0.25,
    dps: int = 50,
) -> mp.mpf:
    """Independent 50-digit mpmath evaluator for Casimir energy E_C = 1/2 * zeta_Delta(-1/2)."""
    mp.mp.dps = dps
    w = mp.mpf(str(width))
    l = mp.mpf(str(length))
    t0_mp = mp.mpf(str(t0))

    area = 2 * w * l if surface == "DoubleCover" else w * l
    perim = mp.mpf(0) if surface == "KleinBottle" else (4 * l if surface == "DoubleCover" else 2 * l)
    bc_sign = 1 if bc == "Neumann" else (-1 if bc == "Dirichlet" else 0)
    has_zero = (bc in ("Neumann", "Periodic")) and twist == "Untwisted"
    n0 = mp.mpf(1 if has_zero else 0)

    a0 = area / (4 * mp.pi)
    a_half = bc_sign * perim / (8 * mp.sqrt(mp.pi))

    def k_cover(t_val: mp.mpf) -> mp.mpf:
        return _heat_cover_mp(surface, w, l, bc, twist, t_val)

    def uv_integrand(u: mp.mpf) -> mp.mpf:
        t = t0_mp * u * u
        if t < mp.mpf("1e-4") * min(w * w, l * l):
            return mp.mpf(0)
        kt = k_cover(t)
        asymp = a0 / t + a_half / mp.sqrt(t)
        return (2 / (mp.sqrt(t0_mp) * u * u)) * (kt - asymp)

    modes = analytic_modes_mp(surface, width, length, bc, twist, 150.0, dps=dps)
    lam1 = next((mod.eigenvalue for mod in modes if mod.eigenvalue > mp.mpf("1e-12")), mp.mpf(1))
    t_max = t0_mp + 65 / lam1

    uv_int = mp.quad(uv_integrand, [0, 1])
    ir_int = mp.quad(lambda t: (k_cover(t) - n0) / (t * mp.sqrt(t)), [t0_mp, t_max])
    analytic = (
        -mp.mpf(2) / 3 * a0 / (t0_mp * mp.sqrt(t0_mp))
        - a_half / t0_mp
        + 2 * n0 / mp.sqrt(t0_mp)
    )
    gamma_neg_half = -2 * mp.sqrt(mp.pi)
    zeta_neg_half = (uv_int + ir_int + analytic) / gamma_neg_half
    return mp.mpf("0.5") * zeta_neg_half


def _theta_transverse_mp(w: mp.mpf, t: mp.mpf, bc: BcStr, reflected: bool) -> mp.mpf:
    alpha = t * (mp.pi / w) ** 2
    if alpha >= mp.pi:
        s = mp.mpf(1)
        for n in range(1, 80):
            term = mp.exp(-alpha * n * n)
            if term < mp.mpf("1e-70"):
                break
            sign = -1 if (reflected and n % 2 == 1) else 1
            s += 2 * sign * term
        half_z = mp.mpf("0.5") * s
    else:
        pref = mp.mpf("0.5") * mp.sqrt(mp.pi / alpha)
        inv = (mp.pi**2) / alpha
        s = mp.mpf(0)
        if not reflected:
            s += 1
            for m in range(1, 80):
                term = mp.exp(-inv * m * m)
                if term < mp.mpf("1e-70"):
                    break
                s += 2 * term
        else:
            for m in range(80):
                sh = mp.mpf(m) + mp.mpf("0.5")
                term = mp.exp(-inv * sh * sh)
                if term < mp.mpf("1e-70"):
                    break
                s += 2 * term
        half_z = pref * s

    if bc == "Neumann":
        return half_z + mp.mpf("0.5")
    if bc == "Dirichlet":
        return (mp.mpf("0.5") - half_z) if reflected else (half_z - mp.mpf("0.5"))
    return 2 * half_z


def _theta_long_mp(l: mp.mpf, t: mp.mpf, alternating: bool) -> mp.mpf:
    alpha = t * (mp.pi / l) ** 2
    if alpha >= mp.pi:
        s = mp.mpf(1)
        for r in range(1, 80):
            term = mp.exp(-alpha * r * r)
            if term < mp.mpf("1e-70"):
                break
            sign = -1 if (alternating and r % 2 == 1) else 1
            s += 2 * sign * term
        return s
    pref = mp.sqrt(mp.pi / alpha)
    inv = (mp.pi**2) / alpha
    s = mp.mpf(0)
    if not alternating:
        s += 1
        for k in range(1, 80):
            term = mp.exp(-inv * k * k)
            if term < mp.mpf("1e-70"):
                break
            s += 2 * term
    else:
        for k in range(80):
            sh = mp.mpf(k) + mp.mpf("0.5")
            term = mp.exp(-inv * sh * sh)
            if term < mp.mpf("1e-70"):
                break
            s += 2 * term
    return pref * s


def _heat_cover_mp(
    surface: SurfaceStr, w: mp.mpf, l: mp.mpf, bc: BcStr, twist: TwistStr, t: mp.mpf
) -> mp.mpf:
    eta = 1 if twist == "Untwisted" else -1
    if surface == "Mobius":
        kp_u = _theta_transverse_mp(w, t, bc, False)
        kp_t = _theta_transverse_mp(w, t, bc, True)
        kl_u = _theta_long_mp(l, t, False)
        kl_t = _theta_long_mp(l, t, True)
        return mp.mpf("0.5") * (kp_u * kl_u + eta * kp_t * kl_t)
    if surface == "Annulus":
        kp = _theta_transverse_mp(w, t, bc, False)
        if twist == "Untwisted":
            return kp * _theta_long_mp(l / 2, t, False)
        return kp * (_theta_long_mp(l, t, False) - _theta_long_mp(l / 2, t, False))
    if surface == "DoubleCover":
        return _theta_transverse_mp(w, t, bc, False) * _theta_long_mp(l, t, False)
    kp_u = _theta_long_mp(w / 2, t, False)
    kl_u = _theta_long_mp(l, t, False)
    kl_t = _theta_long_mp(l, t, True)
    return mp.mpf("0.5") * (kp_u * kl_u + eta * kl_t)
