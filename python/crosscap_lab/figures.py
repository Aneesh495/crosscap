"""Deterministic reproducible SVG figure generator linking raw Rust/Python
experiment runs to publication figures for the thesis and research studies.
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib


def _svg_wrap(width: float, height: float, body: str) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">\n'
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>\n'
        f"{body}\n</svg>\n"
    )


def _line_plot_svg(
    title: str,
    xlabel: str,
    ylabel: str,
    series: list[tuple[str, str, list[tuple[float, float]]]],
    run_id: str,
    width: float = 760.0,
    height: float = 420.0,
) -> str:
    pad_l, pad_r, pad_t, pad_b = 82.0, 28.0, 52.0, 62.0
    pw = width - pad_l - pad_r
    ph = height - pad_t - pad_b

    all_pts = [pt for _, _, pts in series for pt in pts]
    xs = [p[0] for p in all_pts]
    ys = [p[1] for p in all_pts]
    x_min, x_max = min(xs), max(xs)
    y_min, y_max = min(ys), max(ys)
    if x_max <= x_min:
        x_max = x_min + 1.0
    if y_max <= y_min:
        y_max = y_min + 1.0
    y_pad = 0.08 * (y_max - y_min)
    y_min -= y_pad
    y_max += y_pad

    def mx(x: float) -> float:
        return pad_l + ((x - x_min) / (x_max - x_min)) * pw

    def my(y: float) -> float:
        return pad_t + ((y_max - y) / (y_max - y_min)) * ph

    parts: list[str] = [
        f'<text x="{pad_l}" y="28" font-family="Helvetica, sans-serif" font-size="15" font-weight="bold" fill="#0f172a">{title}</text>',
        f'<text x="{pad_l}" y="44" font-family="monospace" font-size="11" fill="#64748b">source run_id: {run_id}</text>',
        f'<line x1="{pad_l}" y1="{pad_t + ph}" x2="{pad_l + pw}" y2="{pad_t + ph}" stroke="#334155" stroke-width="1.5"/>',
        f'<line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{pad_t + ph}" stroke="#334155" stroke-width="1.5"/>',
    ]

    for i in range(5):
        yv = y_min + i * (y_max - y_min) / 4.0
        yy = my(yv)
        parts.append(
            f'<line x1="{pad_l}" y1="{yy:.1f}" x2="{pad_l + pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-dasharray="4,4"/>'
        )
        parts.append(
            f'<text x="{pad_l - 8}" y="{yy + 4:.1f}" text-anchor="end" font-family="monospace" font-size="10" fill="#475569">{yv:.3g}</text>'
        )

    for i in range(5):
        xv = x_min + i * (x_max - x_min) / 4.0
        xx = mx(xv)
        parts.append(
            f'<text x="{xx:.1f}" y="{pad_t + ph + 18}" text-anchor="middle" font-family="monospace" font-size="10" fill="#475569">{xv:.3g}</text>'
        )

    for idx, (label, color, pts) in enumerate(series):
        if not pts:
            continue
        d = " ".join(f"{'M' if j == 0 else 'L'}{mx(px):.2f},{my(py):.2f}" for j, (px, py) in enumerate(pts))
        parts.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.2"/>')
        for px, py in pts:
            parts.append(f'<circle cx="{mx(px):.2f}" cy="{my(py):.2f}" r="3.2" fill="{color}"/>')
        ly = pad_t + 16 + idx * 18
        lx = pad_l + pw - 210
        parts.append(f'<rect x="{lx}" y="{ly - 9}" width="12" height="4" fill="{color}"/>')
        parts.append(f'<text x="{lx + 18}" y="{ly}" font-family="Helvetica, sans-serif" font-size="11" fill="#1e293b">{label}</text>')

    parts.append(
        f'<text x="{pad_l + 0.5 * pw}" y="{height - 14}" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="12" fill="#1e293b">{xlabel}</text>'
    )
    parts.append(
        f'<text x="18" y="{pad_t + 0.5 * ph}" text-anchor="middle" transform="rotate(-90 18 {pad_t + 0.5 * ph})" font-family="Helvetica, sans-serif" font-size="12" fill="#1e293b">{ylabel}</text>'
    )
    return _svg_wrap(width, height, "\n".join(parts))


def generate_all_figures(evidence_dir: pathlib.Path, out_dir: pathlib.Path) -> list[pathlib.Path]:
    """Generate deterministic thesis/study SVG figures from raw `evidence_dir` artifacts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    acc = json.loads((evidence_dir / "ACCEPTANCE.json").read_text(encoding="utf-8"))
    run_id = acc["run_id"]
    written: list[pathlib.Path] = []

    # Fig 1: Spectrum comparison across Mobius Dirichlet/Neumann Untwisted/Twisted
    spec_series = []
    colors = ["#0369a1", "#0f766e", "#c2410c", "#7c3aed"]
    for idx, fname in enumerate([
        "mobius_dirichlet_untwisted.json",
        "mobius_dirichlet_twisted.json",
        "mobius_neumann_untwisted.json",
        "mobius_neumann_twisted.json",
    ]):
        p = evidence_dir / "spectrum" / fname
        if p.exists():
            d = json.loads(p.read_text(encoding="utf-8"))
            pts = [(float(i), float(v)) for i, v in enumerate(d["eigenvalues"][:8])]
            spec_series.append((fname.replace("mobius_", "").replace(".json", ""), colors[idx], pts))
    p1 = out_dir / "fig01_spectrum_parity_sectors.svg"
    p1.write_text(_line_plot_svg("Mobius Spectrum Across Boundary Conditions and Twist Sectors", "Mode index k", "Eigenvalue lambda_k", spec_series, run_id), encoding="utf-8")
    written.append(p1)

    # Fig 2: Heat trace mode sum vs cover images & Weyl asymptotic
    ht = json.loads((evidence_dir / "heat_trace" / "mobius_neumann_untwisted.json").read_text(encoding="utf-8"))
    ht_pts_m = [(math.log10(p["t"]), math.log10(p["mode_sum_f64"])) for p in ht["points"]]
    ht_pts_w = [(math.log10(p["t"]), math.log10(max(p["weyl_two_term_asymptotic"], 1e-12))) for p in ht["points"]]
    p2 = out_dir / "fig02_heat_trace_vs_weyl.svg"
    p2.write_text(_line_plot_svg("Heat Kernel Trace K(t) vs Two-Term Weyl Asymptotic", "log10(t)", "log10 K(t)", [("Mode Sum / Cover Images", "#0369a1", ht_pts_m), ("2-Term Weyl", "#c2410c", ht_pts_w)], run_id), encoding="utf-8")
    written.append(p2)

    # Fig 3: Worldsheet open/closed P-duality f64 vs dd106 relative error
    ws = json.loads((evidence_dir / "worldsheet" / "channel_sweep.json").read_text(encoding="utf-8"))
    ws_f64 = [(math.log10(p["t_open"]), math.log10(max(p["oscillator_rel_error_f64"], 1e-34))) for p in ws["points"]]
    ws_dd = [(math.log10(p["t_open"]), math.log10(max(p["oscillator_rel_error_dd106"], 1e-34))) for p in ws["points"]]
    p3 = out_dir / "fig03_worldsheet_p_duality_precision.svg"
    p3.write_text(_line_plot_svg("Mobius Open/Closed P-Duality Error: f64 vs DdReal-106", "log10(t_open)", "log10(relative error)", [("IEEE-754 f64", "#c2410c", ws_f64), ("DdReal 106-bit", "#0369a1", ws_dd)], run_id), encoding="utf-8")
    written.append(p3)

    # Fig 4: Cover-image Green's function vs FEM Helmholtz
    corr = json.loads((evidence_dir / "correlator" / "green_dirichlet.json").read_text(encoding="utf-8"))
    pairs = sorted(zip(corr["sample_distances"], corr["green_analytic_images"], corr["green_fem_values"]))
    g_img = [(d, g) for d, g, _ in pairs]
    g_fem = [(d, f) for d, _, f in pairs]
    p4 = out_dir / "fig04_correlator_images_vs_fem.svg"
    p4.write_text(_line_plot_svg("Mobius 2-Point Green's Function: Cover Images vs P1 FEM", "Quotient geodesic distance d(x, y)", "G(x, y; m=1.5)", [("Cover Images", "#0369a1", g_img), ("FEM Helmholtz", "#0f766e", g_fem)], run_id), encoding="utf-8")
    written.append(p4)

    # Copy walkthrough channel_identity.svg if present
    wt_svg = evidence_dir / "figures" / "channel_identity.svg"
    if wt_svg.exists():
        dst = out_dir / "fig05_walkthrough_channel_identity.svg"
        dst.write_text(wt_svg.read_text(encoding="utf-8"), encoding="utf-8")
        written.append(dst)

    return written


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate deterministic SVG thesis figures")
    parser.add_argument("--evidence", type=pathlib.Path, default=pathlib.Path("artifacts/runs/diag-check"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("docs/thesis/figures"))
    args = parser.parse_args()
    if not args.evidence.exists():
        raise SystemExit(f"Evidence directory not found: {args.evidence}")
    files = generate_all_figures(args.evidence, args.out)
    for f in files:
        print(f"wrote {f}")


if __name__ == "__main__":
    main()
