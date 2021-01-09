import type { MinimalSurfaceResponse, SpectralFlowResponse, SteklovResponse } from "./types";

function setupHiDpiCanvas(canvas: HTMLCanvasElement): { ctx: CanvasRenderingContext2D; w: number; h: number } | null {
  const ctx = canvas.getContext("2d");
  if (!ctx) return null;
  const dpr = Math.min(2, window.devicePixelRatio || 1);
  const rect = canvas.getBoundingClientRect();
  const w = Math.max(280, rect.width || canvas.clientWidth || 520);
  const h = Math.max(220, rect.height || canvas.clientHeight || 260);
  if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
  }
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  ctx.fillStyle = "#0b1120";
  ctx.fillRect(0, 0, w, h);
  return { ctx, w, h };
}

export function drawSpectralFlowChart(
  canvas: HTMLCanvasElement,
  flowResp: SpectralFlowResponse
): void {
  const setup = setupHiDpiCanvas(canvas);
  if (!setup) return;
  const { ctx, w, h } = setup;
  const padL = 52;
  const padR = 20;
  const padT = 28;
  const padB = 34;
  const pw = w - padL - padR;
  const ph = h - padT - padB;

  const samples = flowResp.spectral_flow.samples;
  const firstSample = samples[0];
  if (!firstSample) return;

  const nBranches = Math.min(6, firstSample.lowest_eigenvalues.length);
  let minLam = Infinity;
  let maxLam = -Infinity;
  for (const s of samples) {
    for (let k = 0; k < nBranches; k++) {
      const v = s.lowest_eigenvalues[k] ?? 0;
      if (v < minLam) minLam = v;
      if (v > maxLam) maxLam = v;
    }
  }
  const span = Math.max(1e-6, maxLam - minLam);
  const xFor = (theta: number) => padL + (theta / (2 * Math.PI)) * pw;
  const yFor = (lam: number) => padT + ph - ((lam - minLam) / span) * ph;

  // Grid & axes
  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  ctx.strokeRect(padL, padT, pw, ph);

  // Dashed guide lines at theta = pi (twisted sector) and theta = 2*pi
  ctx.setLineDash([4, 4]);
  ctx.strokeStyle = "#475569";
  ctx.beginPath();
  ctx.moveTo(xFor(Math.PI), padT);
  ctx.lineTo(xFor(Math.PI), padT + ph);
  ctx.stroke();
  ctx.setLineDash([]);

  const palette = ["#38bdf8", "#34d399", "#f472b6", "#fbbf24", "#a78bfa", "#fb923c"];
  for (let k = 0; k < nBranches; k++) {
    ctx.strokeStyle = palette[k % palette.length] ?? "#38bdf8";
    ctx.lineWidth = 2;
    ctx.beginPath();
    samples.forEach((s, idx) => {
      const x = xFor(s.theta);
      const y = yFor(s.lowest_eigenvalues[k] ?? minLam);
      if (idx === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    });
    ctx.stroke();
  }

  ctx.fillStyle = "#e2e8f0";
  ctx.font = "12px monospace";
  ctx.fillText("Aharonov-Bohm U(1) Spectral Flow lambda_k(theta)", padL, 18);
  ctx.fillStyle = "#94a3b8";
  ctx.font = "11px monospace";
  ctx.fillText("0 (untwisted)", padL, h - 10);
  ctx.fillText("pi (twisted)", xFor(Math.PI) - 34, h - 10);
  ctx.fillText("2pi", xFor(2 * Math.PI) - 18, h - 10);
  ctx.fillText(maxLam.toFixed(1), 6, padT + 10);
  ctx.fillText(minLam.toFixed(1), 6, padT + ph);
}

export function renderSteklovFlowCards(
  container: HTMLElement,
  steklovResp: SteklovResponse,
  flowResp: SpectralFlowResponse,
  minimalResp: MinimalSurfaceResponse
): void {
  const st = steklovResp.steklov;
  const bh = steklovResp.biharmonic;
  const sf = flowResp.spectral_flow;
  const ld = flowResp.landau;
  const mm = minimalResp.minimal_mobius;
  const cw = minimalResp.calugareanu_white;

  container.innerHTML = `
    <div class="info-card">
      <h4>Steklov DtN Schur vs Analytic</h4>
      <p>Surface: ${st.kind} (B=${st.num_boundary_dofs}, I=${st.num_interior_dofs})</p>
      <p>First 4 FEM: ${st.schur_fem_steklov_eigenvalues.slice(0, 4).map((x) => x.toFixed(4)).join(", ")}</p>
      <p>Max rel diff (first 4): ${st.max_relative_error_first_4.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Ciarlet-Raviart Biharmonic Plate</h4>
      <p>Lowest mu_0: ${bh.biharmonic_eigenvalues[0]?.toFixed(4) ?? "n/a"} (analytic ${bh.analytic_biharmonic_lowest.toFixed(4)})</p>
      <p>Max |mu - lambda^2| rel diff: ${bh.max_spectral_square_rel_diff.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Spectral Flow &amp; Magnetic Landau</h4>
      <p>Ground untwisted -> twisted: ${sf.untwisted_ground.toFixed(4)} -> ${sf.twisted_ground.toFixed(4)}</p>
      <p>2pi periodicity diff: ${sf.endpoint_periodicity_diff.toExponential(2)}</p>
      <p>Snake-wall gap suppression: ${ld.snake_state_gap_suppression.toFixed(4)}</p>
    </div>
    <div class="info-card">
      <h4>Meeks Minimal (H=0) &amp; Ribbon Knot</h4>
      <p>Antipodal closure err: ${mm.antipodal_closure_error.toExponential(2)}</p>
      <p>Max |H| / Min K: ${mm.max_abs_mean_curvature.toExponential(2)} / ${mm.min_gauss_curvature.toFixed(3)}</p>
      <p>Lk = ${cw.gauss_linking_number.toFixed(4)} (Tw + Wr = ${(cw.ribbon_twist + cw.centerline_writhe).toFixed(4)})</p>
    </div>
  `;
}
