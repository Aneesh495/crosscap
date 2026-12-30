#!/usr/bin/env python3
"""Exercise the relocated native CLI with independent quotient-grid ranks."""
import json
import copy
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from verify_quotient_betti import grid, rank
from verify_custom_sublevel import verify as verify_custom


def check_curve(curve, field, edges, faces):
    eid = {edge: i for i, edge in enumerate(edges)}
    face_edges = [[eid[tuple(sorted((f[i], f[(i + 1) % 3])))] for i in range(3)]
                  for f in faces]
    thresholds = sorted(set(field))
    assert [row["threshold"] for row in curve["levels"]] == thresholds
    for row in curve["levels"]:
        t = row["threshold"]
        v = sum(x <= t for x in field)
        es = [e for e in edges if all(field[u] <= t for u in e)]
        fs = [face_edges[i] for i, f in enumerate(faces) if all(field[u] <= t for u in f)]
        r1 = rank([(1 << a) ^ (1 << b) for a, b in es])
        r2 = rank([sum(1 << i for i in f) for f in fs])
        assert row["cells"] == [v, len(es), len(fs)], row
        assert row["betti"] == [v - r1, len(es) - r1 - r2, len(fs) - r2], row
    assert curve["cell_events"] == len(field) + len(edges) + len(faces)
    assert curve["primal_merges"] == len(field) - 1
    assert curve["dual_gluings"] == 3 * len(faces) - len(edges)
    return len(thresholds)


def main(binary):
    count = levels = unique_levels = rejected = 0
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        installed = root / "crosscap"
        shutil.copy2(binary, installed)
        field_file = root / "input.json"

        def run(surface, ns, nt, values, *flags, failure=False):
            field_file.write_text(values if isinstance(values, str) else json.dumps(values))
            res = subprocess.run([str(installed), "sublevel", "--surface", surface,
                                  "--n-sigma", str(ns), "--n-tau", str(nt),
                                  "--field", str(field_file), *flags],
                                 cwd=root, capture_output=True, text=True, timeout=20)
            if failure:
                assert res.returncode != 0 and not res.stdout.strip(), (res.returncode, res.stdout)
                assert "panicked" not in res.stderr.lower(), res.stderr
                return None
            assert res.returncode == 0, res.stderr
            return json.loads(res.stdout), res.stdout

        for kind in ("mobius", "annulus", "double-cover", "klein"):
            label = kind.replace("-", "_")
            for ns, nt in ((3, 5), (4, 8)):
                for alt in (False, True):
                    nv, edges, faces = grid(label, ns, nt, alt)
                    # Caller-defined nonuniform values, including plateaux and fractions.
                    field = [((i * 19 + i // 4) % 11 - 5) / 4 for i in range(nv)]
                    flags = ("--alternating-diagonals",) if alt else ()
                    report, encoded = run(kind, ns, nt, field, *flags)
                    assert report["schema"] == "crosscap-custom-sublevel-v1"
                    assert report["coefficients"] == "F2" and report["filtration"] == "max_vertex"
                    assert (report["surface"], report["n_sigma"], report["n_tau"]) == (label, ns, nt)
                    assert report["alternating_diagonals"] is alt
                    assert report["vertex_values"] == field
                    checked = check_curve(report["curve"], field, edges, faces)
                    assert verify_custom(report, field) == checked
                    levels += checked
                    count += 1
                    flipped, _ = run(kind, ns, nt, field, *flags, "--flip-odd-column-gauge")
                    assert flipped["flip_odd_column_gauge"] is True
                    assert flipped["curve"] == report["curve"]
                    # Fresh process, actual installed binary and exact serialized receipt.
                    assert run(kind, ns, nt, field, *flags)[1] == encoded
        # Distinct caller fields stress every threshold, not just tied plateaux.
        for kind in ("mobius", "annulus", "double-cover", "klein"):
            label = kind.replace("-", "_")
            nv, edges, faces = grid(label, 3, 5, True)
            field = [(nv - i) / 8 for i in range(nv)]
            report, _ = run(kind, 3, 5, field, "--alternating-diagonals")
            checked = check_curve(report["curve"], field, edges, faces)
            assert checked == nv == verify_custom(report, field)
            unique_levels += checked
            mutations = (
                lambda r: r["curve"]["levels"][0]["betti"].__setitem__(0, 7),
                lambda r: r["curve"]["levels"][0]["betti"].__setitem__(0, True),
                lambda r: r["curve"]["levels"].pop(),
                lambda r: r["curve"]["levels"][0].__setitem__("threshold", 99),
                lambda r: r["curve"].__setitem__("cell_events", 0),
                lambda r: r["vertex_values"].__setitem__(0, field[0] + 1),
                lambda r: r["vertex_values"].__setitem__(0, False),
                lambda r: r.__setitem__("schema", "wrong"),
            )
            for mutate in mutations:
                bad = copy.deepcopy(report)
                mutate(bad)
                try:
                    verify_custom(bad, field)
                except ValueError:
                    rejected += 1
                else:
                    raise AssertionError("altered custom receipt accepted")
            try:
                verify_custom(report, None)
            except ValueError:
                rejected += 1
            else:
                raise AssertionError("null external field accepted")
        for surface, ns, nt, data in (
            ("not-a-surface", 3, 5, [0]*20),
            ("mobius", 2, 5, [0]*15),
            ("mobius", 65, 5, [0]*330),
            ("mobius", 3, 5, [0]*19),
            ("mobius", 3, 5, [0]*21),
            ("mobius", 3, 5, "[NaN]"),
            ("mobius", 3, 5, "{" ),
            ("mobius", 3, 5, "[" + " "*(1 << 20) + "]"),
        ):
            run(surface, ns, nt, data, failure=True)
    assert count == 16 and unique_levels == 75 and rejected == 36
    print(f"relocated native sublevel CLI: {count} custom fields, {levels} independent levels, "
          "16 gauge and byte-repeat controls, 8 invalid inputs rejected")
    print(f"custom receipt verification: {unique_levels} additional distinct levels; "
          f"{rejected} altered receipts or source fields rejected")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
