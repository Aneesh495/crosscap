export interface WkbEndpointResponse {
  width: number;
  barrier_amp: number;
  boundary_condition: string;
  asymptotic_high_mode_rel_err: number;
  lowest_exact_eigenvalues: number[];
  lowest_wkb_eigenvalues: number[];
  rel_errors: number[];
}

export interface ParafermionEndpointResponse {
  level_k: number;
  central_charge: number;
  modular_t: number;
  kleinz_direct: number;
  kleinz_dual: number;
  klein_duality_rel_err: number;
  num_primaries: number;
  primary_weights: number[];
}

export interface CardyEndpointResponse {
  rational_p: number;
  num_primaries: number;
  orientifold: string;
  max_integrality_defect: number;
  p_squared_equals_c_defect: number;
  annulus_multiplicities_head: number[];
  mobius_multiplicities_head: number[];
}

export interface HeatInvariantsEndpointResponse {
  exact_a0: number;
  extracted_a0: number;
  exact_a_half: number;
  extracted_a_half: number;
  a0_rel_error: number;
  a_half_rel_error: number;
}

export function drawWkbConvergenceChart(
  canvas: HTMLCanvasElement,
  wkb: WkbEndpointResponse,
): void {
  const ctx = canvas.getContext("2d");
  if (!ctx) return;

  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.max(canvas.clientWidth || 420, 320);
  const h = Math.max(canvas.clientHeight || 220, 200);
  canvas.width = w * dpr;
  canvas.height = h * dpr;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

  ctx.fillStyle = "#09111f";
  ctx.fillRect(0, 0, w, h);

  const padL = 52;
  const padR = 18;
  const padT = 22;
  const padB = 34;
  const plotW = Math.max(40, w - padL - padR);
  const plotH = Math.max(40, h - padT - padB);

  const exactVals = wkb.lowest_exact_eigenvalues;
  const wkbVals = wkb.lowest_wkb_eigenvalues;
  const count = Math.min(exactVals.length, wkbVals.length);
  if (count < 2) return;

  const yMax = Math.max(...exactVals, ...wkbVals, 1.0);
  const yMin = 0.0;

  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  for (let g = 0; g <= 4; g++) {
    const gy = padT + (plotH * g) / 4;
    ctx.beginPath();
    ctx.moveTo(padL, gy);
    ctx.lineTo(w - padR, gy);
    ctx.stroke();
    const labelVal = yMax * (1 - g / 4);
    ctx.fillStyle = "#94a3b8";
    ctx.font = "11px ui-monospace, monospace";
    ctx.fillText(labelVal.toFixed(0), 6, gy + 4);
  }

  const mapX = (i: number) => padL + (plotW * i) / Math.max(1, count - 1);
  const mapY = (v: number) => padT + plotH * (1 - (v - yMin) / Math.max(1e-9, yMax - yMin));

  // Plot exact Prufer ladder
  ctx.strokeStyle = "#38bdf8";
  ctx.lineWidth = 2;
  ctx.beginPath();
  for (let i = 0; i < count; i++) {
    const px = mapX(i);
    const py = mapY(exactVals[i] ?? 0);
    if (i === 0) ctx.moveTo(px, py);
    else ctx.lineTo(px, py);
  }
  ctx.stroke();

  // Overlay Bohr-Sommerfeld / Langer WKB points
  ctx.strokeStyle = "#f59e0b";
  ctx.lineWidth = 1.6;
  ctx.setLineDash([4, 3]);
  ctx.beginPath();
  for (let i = 0; i < count; i++) {
    const px = mapX(i);
    const py = mapY(wkbVals[i] ?? 0);
    if (i === 0) ctx.moveTo(px, py);
    else ctx.lineTo(px, py);
  }
  ctx.stroke();
  ctx.setLineDash([]);

  for (let i = 0; i < count; i++) {
    ctx.fillStyle = "#38bdf8";
    ctx.beginPath();
    ctx.arc(mapX(i), mapY(exactVals[i] ?? 0), 3.5, 0, Math.PI * 2);
    ctx.fill();

    ctx.fillStyle = "#f59e0b";
    ctx.beginPath();
    ctx.arc(mapX(i), mapY(wkbVals[i] ?? 0), 2.6, 0, Math.PI * 2);
    ctx.fill();
  }

  ctx.fillStyle = "#cbd5e1";
  ctx.font = "11px system-ui, sans-serif";
  ctx.fillText("Exact Prufer (cyan) vs WKB Semiclassical (amber)", padL, 14);
  ctx.fillText(`Mode Index (1..${count})`, padL + plotW * 0.35, h - 8);
}

export function renderAnalyticsCards(
  container: HTMLDivElement,
  wkb: WkbEndpointResponse,
  pf: ParafermionEndpointResponse,
  cardy: CardyEndpointResponse,
  heatInv: HeatInvariantsEndpointResponse,
): void {
  const exact0 = wkb.lowest_exact_eigenvalues[0] ?? 0;
  const wkb0 = wkb.lowest_wkb_eigenvalues[0] ?? 0;
  container.innerHTML = `
    <div class="info-card">
      <h4>Prufer Shooting &amp; Langer WKB</h4>
      <p>BC: ${wkb.boundary_condition} (q_amp=${wkb.barrier_amp.toFixed(2)}, W=${wkb.width.toFixed(2)})</p>
      <p>Lowest exact / WKB: ${exact0.toFixed(4)} / ${wkb0.toFixed(4)}</p>
      <p>Asymptotic high-mode rel err: ${wkb.asymptotic_high_mode_rel_err.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Z_${pf.level_k} Parafermion &amp; Klein Duality</h4>
      <p>Central charge c=${pf.central_charge.toFixed(4)} (${pf.num_primaries} primaries)</p>
      <p>Z_K(${pf.modular_t.toFixed(2)}): direct=${pf.kleinz_direct.toFixed(6)}, dual=${pf.kleinz_dual.toFixed(6)}</p>
      <p>S-duality defect: ${pf.klein_duality_rel_err.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>U(1)_{${cardy.num_primaries}} Cardy &amp; Orientifold</h4>
      <p>Sector: ${cardy.orientifold} | P^2 - C defect: ${cardy.p_squared_equals_c_defect.toExponential(2)}</p>
      <p>Integrality defect: ${cardy.max_integrality_defect.toExponential(2)}</p>
      <p>Mobius M_1^c head: [${cardy.mobius_multiplicities_head.slice(0, 6).join(", ")}]</p>
    </div>
    <div class="info-card">
      <h4>Minakshisundaram-Pleijel Heat Invariants</h4>
      <p>a_0 (Area / 4pi): exact=${heatInv.exact_a0.toFixed(5)}, fit=${heatInv.extracted_a0.toFixed(5)}</p>
      <p>a_{1/2} (Perim): exact=${heatInv.exact_a_half.toFixed(5)}, fit=${heatInv.extracted_a_half.toFixed(5)}</p>
      <p>a_0 / a_{1/2} rel err: ${heatInv.a0_rel_error.toExponential(2)} / ${heatInv.a_half_rel_error.toExponential(2)}</p>
    </div>
  `;
}
