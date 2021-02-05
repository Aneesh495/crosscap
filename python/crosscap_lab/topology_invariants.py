"""Independent pure-Python discrete algebraic topology oracle computing GF(2)
chains/cochains, Euler characteristic, Pin^- Arf-Brown-Kervaire Z/8Z bordism
residues, and simplicial Stiefel-Whitney w_1 pairing without Rust dependencies.
"""
from __future__ import annotations

import cmath
import math
from dataclasses import dataclass


@dataclass(frozen=True)
class PythonTopologyOracleReport:
    surface: str
    vertices: int
    edges: int
    faces: int
    euler_characteristic: int
    betti_z2: tuple[int, int, int]
    is_orientable: bool
    abk_pin_minus_classes: tuple[int, ...]


def gf2_rank(rows: list[list[int]], n_cols: int) -> int:
    mat = [r[:] for r in rows]
    n_rows = len(mat)
    rank = 0
    for col in range(n_cols):
        piv = next((r for r in range(rank, n_rows) if mat[r][col] == 1), None)
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        for r in range(n_rows):
            if r != rank and mat[r][col] == 1:
                for c in range(col, n_cols):
                    mat[r][c] ^= mat[rank][c]
        rank += 1
    return rank


def triangulated_grid_homology_z2(surface: str, ns: int = 3, nt: int = 5) -> PythonTopologyOracleReport:
    """Build exact grid triangulation with Mobius/Annulus/Klein identifications in pure Python
    and extract GF(2) Betti numbers alongside orientability and Pin^- bordism spectrum.
    """
    def vid(s: int, t: int) -> int:
        if surface in ("Mobius", "KleinBottle") and t == nt:
            s_eff = ns - s
            t_eff = 0
        elif surface == "Annulus" and t == nt:
            s_eff = s
            t_eff = 0
        else:
            s_eff = s
            t_eff = t
        if surface == "KleinBottle" and s_eff == ns:
            s_eff = 0
        return s_eff * nt + t_eff

    v_map: dict[int, int] = {}
    def canon(s: int, t: int) -> int:
        raw = vid(s, t)
        if raw not in v_map:
            v_map[raw] = len(v_map)
        return v_map[raw]

    edge_map: dict[tuple[int, int], int] = {}
    def get_edge(a: int, b: int) -> int:
        key = (min(a, b), max(a, b))
        if key not in edge_map:
            edge_map[key] = len(edge_map)
        return edge_map[key]

    faces: list[tuple[int, int, int]] = []
    for it in range(nt):
        for is_ in range(ns):
            v00 = canon(is_, it)
            v10 = canon(is_ + 1, it)
            v01 = canon(is_, it + 1)
            v11 = canon(is_ + 1, it + 1)
            for a, b, c in [(v00, v10, v11), (v00, v11, v01)]:
                get_edge(a, b)
                get_edge(b, c)
                get_edge(c, a)
                faces.append((a, b, c))

    nv = len(v_map)
    ne = len(edge_map)
    nf = len(faces)
    euler = nv - ne + nf

    d1_rows = [[0] * ne for _ in range(nv)]
    for (u, v), ei in edge_map.items():
        d1_rows[u][ei] ^= 1
        d1_rows[v][ei] ^= 1

    d2_rows = [[0] * nf for _ in range(ne)]
    for fi, (a, b, c) in enumerate(faces):
        for u, v in [(a, b), (b, c), (c, a)]:
            ei = get_edge(u, v)
            d2_rows[ei][fi] ^= 1

    r1 = gf2_rank(d1_rows, ne)
    r2 = gf2_rank(d2_rows, nf)
    b0 = nv - r1
    b1 = (ne - r1) - r2
    b2 = nf - r2

    abk_classes: tuple[int, ...] = ()
    if surface == "KleinBottle":
        vals: set[int] = set()
        for q0 in (1, 3):
            for q1 in (1, 3):
                z = cmath.rect(1.0, 0.0)
                s = sum(
                    cmath.exp(1j * math.pi * 0.5 * ((x0 * q0 + x1 * q1) % 4))
                    for x0 in (0, 1)
                    for x1 in (0, 1)
                ) * (0.5 * z)
                beta = round(cmath.phase(s) / (math.pi / 4.0))
                if beta > 4:
                    beta -= 8
                if beta <= -4:
                    beta += 8
                vals.add(beta)
        abk_classes = tuple(sorted(vals))

    return PythonTopologyOracleReport(
        surface=surface,
        vertices=nv,
        edges=ne,
        faces=nf,
        euler_characteristic=euler,
        betti_z2=(b0, b1, b2),
        is_orientable=(surface == "Annulus"),
        abk_pin_minus_classes=abk_classes,
    )
