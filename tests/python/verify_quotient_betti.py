#!/usr/bin/env python3
"""Independently reconstruct quotient cells and compute F2 ranks of exported CLI levels.

No Rust-generated incidence, DSU state, or claimed Betti count is used
to construct the oracle. The finite grid convention is explicit.
"""
import json
import copy
import sys
from pathlib import Path


def grid(surface, ns, nt, alternating):
    periodic = surface == "klein"
    reverse = surface in ("mobius", "klein")
    rows = ns if periodic else ns + 1

    def vertex(c, r):
        row = r % ns if periodic else r
        if c < nt:
            return c * rows + row
        if reverse:
            return (-row) % ns if periodic else ns - row
        return row

    faces = []
    edges = set()
    for c in range(nt):
        for r in range(ns):
            a, b, d, e = vertex(c, r), vertex(c + 1, r), vertex(c, r + 1), vertex(c + 1, r + 1)
            tris = [(a, b, d), (b, e, d)] if alternating and (c + r) % 2 else [(a, b, e), (a, e, d)]
            for f in tris:
                faces.append(f)
                edges.update(tuple(sorted((f[i], f[(i+1)%3]))) for i in range(3))
    return nt * rows, sorted(edges), faces


def rank(columns):
    pivots = {}
    for col in columns:
        while col:
            p = col.bit_length() - 1
            if p not in pivots:
                pivots[p] = col
                break
            col ^= pivots[p]
    return len(pivots)


def verify(data):
    assert data["schema"] == "crosscap-lower-star-betti-v1"
    assert data["coefficients"] == "F2" and data["filtration"] == "max_vertex"
    expected = {(kind, ns, nt*(2 if kind=="double_cover" else 1), ns==4, pattern)
                for ns, nt in ((3,6),(4,8))
                for kind in ("mobius","annulus","double_cover","klein")
                for pattern in ("constant","five_levels")}
    found = set()
    checked = 0
    for case in data["cases"]:
        key = (case["surface"],case["n_sigma"],case["n_tau"],case["alternating_diagonals"],case["field"])
        assert key in expected and key not in found, key
        found.add(key)
        kind, ns, nt, alt, pattern = key
        nv, edges, faces = grid(kind,ns,nt,alt)
        field = [0 if pattern=="constant" else (i*7+i//3)%5-2 for i in range(nv)]
        eid = {e:i for i,e in enumerate(edges)}
        face_edges = [[eid[tuple(sorted((f[i],f[(i+1)%3])))] for i in range(3)] for f in faces]
        curve = case["curve"]
        assert [r["threshold"] for r in curve["levels"]] == sorted(set(field))
        for level in curve["levels"]:
            at = level["threshold"]
            av = sum(v<=at for v in field)
            ae = [e for e in edges if all(field[v]<=at for v in e)]
            af = [face_edges[i] for i,f in enumerate(faces) if all(field[v]<=at for v in f)]
            r1 = rank([(1<<u) ^ (1<<v) for u,v in ae])
            r2 = rank([sum(1<<e for e in boundary) for boundary in af])
            cells = [av,len(ae),len(af)]
            betti = [av-r1,len(ae)-r1-r2,len(af)-r2]
            assert level["cells"] == cells and level["betti"] == betti, (key, at, cells, betti)
            checked += 1
        assert curve["cell_events"] == nv+len(edges)+len(faces)
        assert curve["primal_merges"] == nv-1
        assert curve["dual_gluings"] == 3*len(faces)-len(edges)
    assert found == expected
    assert checked == 48, checked
    return len(found), checked


if __name__ == "__main__":
    data = json.loads(Path(sys.argv[1]).read_text())
    cases, levels = verify(data)
    for mutate in (
        lambda d: d["cases"][0]["curve"]["levels"][0]["betti"].__setitem__(1, 99),
        lambda d: d["cases"][1]["curve"]["levels"].pop(),
        lambda d: d["cases"].append(copy.deepcopy(d["cases"][0])),
        lambda d: d["cases"][0]["curve"].__setitem__("dual_gluings", -1),
    ):
        bad = copy.deepcopy(data)
        mutate(bad)
        try:
            verify(bad)
        except AssertionError:
            continue
        raise AssertionError("incorrect sublevel certificate accepted")
    print(f"verified {cases} native quotient cases, {levels} independent F2 sublevel ranks; 4 invalid certificates rejected")
