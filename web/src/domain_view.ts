import type {
  CasimirResponse,
  GeometryResponse,
  HeatTraceResponse,
  SpectrumResponse,
  TopologyResponse,
  WorldsheetResponse,
} from "./types";

export class DomainAndChartsView {
  private canvas: HTMLCanvasElement;
  private ctx: CanvasRenderingContext2D | null;
  private geom: GeometryResponse | null = null;
  private topo: TopologyResponse | null = null;
  private spec: SpectrumResponse | null = null;
  private selectedCell: { face: number; sheet: number } | null = null;
  private cover = false;

  constructor(
    canvas: HTMLCanvasElement,
    private inspectorReadout: HTMLElement
  ) {
    this.canvas = canvas;
    this.ctx = canvas.getContext("2d");
    this.canvas.addEventListener("click", (e) => this.handleClick(e));
  }

  public setData(
    geom: GeometryResponse,
    topo: TopologyResponse,
    spec: SpectrumResponse
  ): void {
    this.geom = geom;
    this.topo = topo;
    this.spec = spec;
  }

  private handleClick(e: MouseEvent): void {
    if (!this.topo) return;
    const rect = this.canvas.getBoundingClientRect();
    const x = e.clientX - rect.left;
    const y = e.clientY - rect.top;
    const pad = 34;
    const pw = rect.width - 2 * pad;
    const ph = rect.height - 2 * pad;
    const w = this.geom?.domain.width ?? 1;
    const l = this.geom?.domain.length ?? 1;
    if (pw <= 0 || ph <= 0 || x < pad || x > pad + pw || y < pad || y > pad + ph) return;
    const across = (x - pad) / pw * (this.cover ? 2 : 1);
    const sheet = this.cover && across >= 1 ? 1 : 0;
    const tau = (across - sheet) * l;
    const drawnSigma = (1 - (y - pad) / ph) * w;
    const sigma = this.sheetSigma(drawnSigma, sheet, w);

    let bestFace: TopologyResponse["faces"][number] | undefined;
    let bestDist = Infinity;
    for (const f of this.topo.faces) {
      const v0 = this.topo.vertices[f.vertices[0]];
      const v1 = this.topo.vertices[f.vertices[1]];
      const v2 = this.topo.vertices[f.vertices[2]];
      if (!v0 || !v1 || !v2) continue;
      const cs = (v0.sigma + v1.sigma + v2.sigma) / 3;
      const ct = (v0.tau + v1.tau + v2.tau) / 3;
      const d = Math.hypot(cs - sigma, ct - tau);
      if (d < bestDist) {
        bestDist = d;
        bestFace = f;
      }
    }
    if (!bestFace) return;
    this.selectedCell = { face: bestFace.id, sheet };
    const location = this.cover ? ` | Sheet ${sheet + 1}` : "";
    this.inspectorReadout.textContent = `Face #${bestFace.id}${location} | vertices=${JSON.stringify(bestFace.vertices)} | area=${bestFace.intrinsic_area.toFixed(5)} | chi=${this.topo.summary.euler_characteristic}`;
  }

  private sheetSigma(sigma: number, sheet: number, width: number): number {
    return sheet === 1 && this.geom?.domain.seam_orientation === "Reversed" ? width - sigma : sigma;
  }

  public drawDomain(transportFrac: number, viewMode: string): void {
    const ctx = this.ctx;
    if (!ctx || !this.geom) return;
    const dpr = window.devicePixelRatio || 1;
    const rect = this.canvas.getBoundingClientRect();
    const cw = Math.max(1, Math.floor(rect.width * dpr));
    const ch = Math.max(1, Math.floor(rect.height * dpr));
    if (this.canvas.width !== cw || this.canvas.height !== ch) {
      this.canvas.width = cw;
      this.canvas.height = ch;
    }
    ctx.save();
    ctx.scale(dpr, dpr);
    const widthPx = rect.width;
    const heightPx = rect.height;

    ctx.fillStyle = "#080d16";
    ctx.fillRect(0, 0, widthPx, heightPx);

    const pad = 34;
    const pw = widthPx - 2 * pad;
    const ph = heightPx - 2 * pad;
    const wDom = this.geom.domain.width;
    const lDom = this.geom.domain.length;
    const isCover = viewMode === "cover";
    this.cover = isCover;
    const totalTau = isCover ? 2 * lDom : lDom;

    const mapX = (tau: number) => pad + (tau / totalTau) * pw;
    const mapY = (sigma: number) => pad + (1 - sigma / wDom) * ph;

    // Draw eigenmode field heatmap on grid cells
    if (this.spec && this.spec.raw_mode_field.length > 0) {
      const ns = this.spec.raw_n_sigma;
      const nt = this.spec.raw_n_tau;
      const rows = ns + 1;
      let maxVal = 1e-6;
      for (const v of this.spec.raw_mode_field) maxVal = Math.max(maxVal, Math.abs(v));

      const sheets = isCover ? 2 : 1;
      for (let sheet = 0; sheet < sheets; sheet++) {
        for (let c = 0; c < nt; c++) {
          for (let r = 0; r < ns; r++) {
            const v0 = this.spec.raw_mode_field[c * rows + r] ?? 0;
            const val = v0 / maxVal;
            const rCol = val > 0 ? Math.floor(40 + 200 * val) : 25;
            const bCol = val < 0 ? Math.floor(40 + 200 * -val) : 35;
            ctx.fillStyle = `rgb(${rCol}, 55, ${bCol})`;
            const tauCoord =
              sheet === 0 ? (c / nt) * lDom : lDom + (c / nt) * lDom;
            const sigCoord =
              sheet === 1 && this.geom.domain.seam_orientation === "Reversed"
                ? ((ns - 1 - r) / ns) * wDom
                : (r / ns) * wDom;
            const x = mapX(tauCoord);
            const y = mapY(sigCoord + wDom / ns);
            ctx.fillRect(x, y, pw / (nt * sheets) + 0.6, ph / ns + 0.6);
          }
        }
      }
    }

    // Draw topological mesh wireframe if available
    if (this.topo) {
      ctx.strokeStyle = "rgba(148, 163, 184, 0.35)";
      ctx.lineWidth = 1;
      for (let sheet = 0; sheet < (isCover ? 2 : 1); sheet++) {
        for (const f of this.topo.faces) {
          const v0 = this.topo.vertices[f.vertices[0]];
          const v1 = this.topo.vertices[f.vertices[1]];
          const v2 = this.topo.vertices[f.vertices[2]];
          if (!v0 || !v1 || !v2) continue;
          const offset = sheet * lDom;
          const y = (sigma: number) => mapY(this.sheetSigma(sigma, sheet, wDom));
          ctx.beginPath();
          ctx.moveTo(mapX(offset + v0.tau), y(v0.sigma));
          ctx.lineTo(mapX(offset + v1.tau), y(v1.sigma));
          ctx.lineTo(mapX(offset + v2.tau), y(v2.sigma));
          ctx.closePath();
          ctx.stroke();
          if (this.selectedCell?.face === f.id && this.selectedCell.sheet === sheet) {
            ctx.fillStyle = "rgba(250, 204, 21, 0.32)";
            ctx.fill();
          }
        }
      }
    }

    // Draw seam lines (amber dashed) and orientation arrows
    ctx.strokeStyle = "#fb923c";
    ctx.lineWidth = 2.5;
    ctx.beginPath();
    ctx.moveTo(mapX(0), mapY(0));
    ctx.lineTo(mapX(0), mapY(wDom));
    ctx.moveTo(mapX(lDom), mapY(0));
    ctx.lineTo(mapX(lDom), mapY(wDom));
    ctx.stroke();

    // Draw moving transport sample dot & orientation parity label
    const samples = this.geom.transport.samples;
    if (samples.length > 0) {
      const idx = Math.min(samples.length - 1, Math.floor(transportFrac * (samples.length - 1)));
      const s = samples[idx]!;
      const px = mapX(((s.tau - this.geom.domain.seam_tau) % totalTau + totalTau) % totalTau);
      const py = mapY(s.sigma);
      ctx.fillStyle = s.orientation_parity > 0 ? "#34d399" : "#f43f5e";
      ctx.beginPath();
      ctx.arc(px, py, 6, 0, Math.PI * 2);
      ctx.fill();
      ctx.fillStyle = "#e2e8f0";
      ctx.font = "11px monospace";
      ctx.fillText(`parity=${s.orientation_parity > 0 ? "+1" : "-1"}`, px + 8, py - 6);
    }

    ctx.fillStyle = "#94a3b8";
    ctx.font = "11px sans-serif";
    ctx.fillText(`tau in [0, ${totalTau.toFixed(2)}]`, pad, heightPx - 10);
    ctx.fillText(`sigma in [0, ${wDom.toFixed(2)}]`, pad, 20);
    ctx.restore();
  }
}

export function drawConvergenceChart(canvas: HTMLCanvasElement, spec: SpectrumResponse): void {
  const ctx = prepareChart(canvas);
  if (!ctx) return;
  const w = canvas.clientWidth;
  const h = canvas.clientHeight;
  const pad = 42;
  const lv = spec.refinement.levels;
  const errs = spec.refinement.errors_first_nonzero;
  if (lv.length === 0) return;

  const xs = lv.map((l) => Math.log10(l.mesh_h));
  const ys = errs.map((e) => Math.log10(Math.max(e, 1e-16)));
  plotXY(ctx, w, h, pad, xs, [ys], ["#34d399"], `FEM O(h^p) order = ${spec.refinement.mean_convergence_order.toFixed(2)}`);
}

export function drawHeatChart(canvas: HTMLCanvasElement, heat: HeatTraceResponse): void {
  const ctx = prepareChart(canvas);
  if (!ctx || heat.points.length === 0) return;
  const xs = heat.points.map((p) => Math.log10(p.t));
  const yMode = heat.points.map((p) => Math.log10(Math.max(p.mode_sum_f64, 1e-16)));
  const yCov = heat.points.map((p) => Math.log10(Math.max(p.cover_images_f64, 1e-16)));
  plotXY(
    ctx,
    canvas.clientWidth,
    canvas.clientHeight,
    42,
    xs,
    [yMode, yCov],
    ["#38bdf8", "#fb923c"],
    `Heat Trace log10 K(t) | max_rel=${heat.max_rel_diff.toExponential(2)}`
  );
}

export function drawWorldsheetChart(canvas: HTMLCanvasElement, ws: WorldsheetResponse): void {
  const ctx = prepareChart(canvas);
  if (!ctx || ws.sweep.points.length === 0) return;
  const xs = ws.sweep.points.map((p) => Math.log10(p.t_open));
  const yF64 = ws.sweep.points.map((p) => Math.log10(Math.max(p.oscillator_rel_error_f64, 1e-34)));
  const yDd = ws.sweep.points.map((p) => Math.log10(Math.max(p.oscillator_rel_error_dd106, 1e-34)));
  plotXY(
    ctx,
    canvas.clientWidth,
    canvas.clientHeight,
    42,
    xs,
    [yF64, yDd],
    ["#fb923c", "#38bdf8"],
    `Mobius P-Duality log10 Rel Error (f64 orange vs dd106 cyan)`
  );
}

export function drawCasimirChart(canvas: HTMLCanvasElement, cas: CasimirResponse): void {
  const ctx = prepareChart(canvas);
  if (!ctx || cas.casimir_sweep.length === 0) return;
  const xs = cas.casimir_sweep.map((p) => p.aspect_ratio_l_over_w);
  const yMob = cas.casimir_sweep.map((p) => p.mobius_casimir_energy);
  const yAnn = cas.casimir_sweep.map((p) => p.annulus_casimir_energy);
  plotXY(
    ctx,
    canvas.clientWidth,
    canvas.clientHeight,
    42,
    xs,
    [yMob, yAnn],
    ["#fb923c", "#38bdf8"],
    `Casimir Energy E_C(rho) (Mobius orange vs Annulus cyan)`
  );
}

function prepareChart(canvas: HTMLCanvasElement): CanvasRenderingContext2D | null {
  const ctx = canvas.getContext("2d");
  if (!ctx) return null;
  const dpr = window.devicePixelRatio || 1;
  const cw = Math.max(1, Math.floor(canvas.clientWidth * dpr));
  const ch = Math.max(1, Math.floor(canvas.clientHeight * dpr));
  if (canvas.width !== cw || canvas.height !== ch) {
    canvas.width = cw;
    canvas.height = ch;
  }
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.fillStyle = "#0a101b";
  ctx.fillRect(0, 0, canvas.clientWidth, canvas.clientHeight);
  return ctx;
}

function plotXY(
  ctx: CanvasRenderingContext2D,
  w: number,
  h: number,
  pad: number,
  xs: number[],
  series: number[][],
  colors: string[],
  title: string
): void {
  const pw = w - 2 * pad;
  const ph = h - 2 * pad;
  const xMin = Math.min(...xs);
  const xMax = Math.max(...xs, xMin + 1e-6);
  const flatY = series.flat();
  const yMin = Math.min(...flatY) - 0.3;
  const yMax = Math.max(...flatY, yMin + 0.6) + 0.3;

  ctx.strokeStyle = "#334155";
  ctx.beginPath();
  ctx.moveTo(pad, pad);
  ctx.lineTo(pad, h - pad);
  ctx.lineTo(w - pad, h - pad);
  ctx.stroke();

  series.forEach((ys, sIdx) => {
    ctx.strokeStyle = colors[sIdx] ?? "#ffffff";
    ctx.lineWidth = 2;
    ctx.beginPath();
    ys.forEach((y, i) => {
      const px = pad + (((xs[i] ?? xMin) - xMin) / (xMax - xMin)) * pw;
      const py = pad + ((yMax - y) / (yMax - yMin)) * ph;
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    });
    ctx.stroke();
  });

  ctx.fillStyle = "#e2e8f0";
  ctx.font = "11px sans-serif";
  ctx.fillText(title, pad, 18);
}
