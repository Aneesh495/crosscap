#!/usr/bin/env python3
"""Independently verify a custom quotient receipt with incremental F2 ranks.

Uses independently reconstructed grid incidence and global-coordinate bit
columns. This oracle never uses the native primal/dual union-find state.
"""
import argparse
import json
import math
from pathlib import Path

from verify_quotient_betti import grid


class Rank:
    def __init__(self):
        self.pivots = {}

    def add(self, column):
        while column:
            pivot = column.bit_length() - 1
            previous = self.pivots.get(pivot)
            if previous is None:
                self.pivots[pivot] = column
                return
            column ^= previous

    def __len__(self):
        return len(self.pivots)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def numbers(values, count):
    require(isinstance(values, list) and len(values) == count, "wrong vertex field length")
    require(all(type(v) in (int, float) for v in values), "field values must be numbers")
    try:
        field = [float(v) for v in values]
    except (OverflowError, ValueError) as exc:
        raise ValueError("non-finite field") from exc
    require(all(math.isfinite(v) for v in field), "non-finite field")
    return field


_ABSENT = object()


def verify(report, source_field=_ABSENT):
    require(isinstance(report, dict) and report.get("schema") == "crosscap-custom-sublevel-v1",
            "wrong receipt schema")
    require(report.get("coefficients") == "F2" and report.get("filtration") == "max_vertex",
            "wrong coefficient or filtration convention")
    kind = report["surface"]
    require(kind in ("mobius", "annulus", "double_cover", "klein"), "unknown quotient")
    ns, nt = report["n_sigma"], report["n_tau"]
    require(type(ns) is int and type(nt) is int and 3 <= ns <= 64 and 3 <= nt <= 64,
            "unsupported grid dimensions")
    alternate = report["alternating_diagonals"]
    require(type(alternate) is bool and type(report["flip_odd_column_gauge"]) is bool,
            "invalid mesh convention")
    nv, edges, faces = grid(kind, ns, nt, alternate)
    field = numbers(report["vertex_values"], nv)
    if source_field is not _ABSENT:
        require(field == numbers(source_field, nv), "source vertex field differs from receipt")

    edge_ids = {e: i for i, e in enumerate(edges)}
    events = [(v, 0, 0) for v in field]
    events += [(max(field[a], field[b]), 1, (1 << a) ^ (1 << b)) for a, b in edges]
    for face in faces:
        ids = [edge_ids[tuple(sorted((face[i], face[(i + 1) % 3])))] for i in range(3)]
        events.append((max(field[v] for v in face), 2, sum(1 << i for i in ids)))
    events.sort()
    d1, d2 = Rank(), Rank()
    counts = [0, 0, 0]
    expected = []
    for i, (threshold, dim, column) in enumerate(events):
        counts[dim] += 1
        if dim == 1:
            d1.add(column)
        elif dim == 2:
            d2.add(column)
        if i + 1 == len(events) or events[i + 1][0] != threshold:
            expected.append({"threshold": threshold, "cells": counts.copy(),
                             "betti": [counts[0] - len(d1), counts[1] - len(d1) - len(d2),
                                       counts[2] - len(d2)]})
    curve = report["curve"]
    require(isinstance(curve, dict) and isinstance(curve.get("levels"), list), "invalid curve")
    for row in curve["levels"]:
        require(isinstance(row, dict) and type(row.get("threshold")) in (int, float)
                and math.isfinite(row["threshold"]), "invalid threshold")
        for key in ("cells", "betti"):
            require(isinstance(row.get(key), list) and len(row[key]) == 3 and
                    all(type(x) is int and x >= 0 for x in row[key]), "invalid dimension count")
    for key in ("cell_events", "primal_merges", "dual_gluings"):
        require(type(curve.get(key)) is int and curve[key] >= 0, "invalid incidence count")
    require(curve["levels"] == expected, "sublevel dimensions or thresholds differ from F2 ranks")
    require(curve["cell_events"] == len(events) and curve["primal_merges"] == len(d1)
            and curve["dual_gluings"] == 3 * len(faces) - len(edges), "inconsistent incidence counts")
    return len(expected)


def read_json(path, limit):
    with path.open("rb") as stream:
        data = stream.read(limit + 1)
    require(len(data) <= limit, "JSON input exceeds verification limit")
    return json.loads(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--field", type=Path, help="also compare the original caller field")
    args = parser.parse_args()
    try:
        data = read_json(args.report, 8 << 20)
        field = read_json(args.field, 1 << 20) if args.field else _ABSENT
        count = verify(data, field)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"invalid custom quotient receipt: {exc}\n")
    print(f"verified {count} custom sublevels by independent incremental F2 ranks")


if __name__ == "__main__":
    main()
