import type { CftResponse } from "./types";

export function drawTachyonVsScalarChart(canvas: HTMLCanvasElement, cft: CftResponse): void {
  const ctx = canvas.getContext("2d");
  if (!ctx) return;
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

  const samples = cft.tachyon_so32.samples;
  if (samples.length === 0) return;

  const padL = 56;
  const padR = 20;
  const padT = 28;
  const padB = 34;
  const pw = w - padL - padR;
  const ph = h - padT - padB;

  const ysBos = samples.map((s) => Math.log10(Math.max(1e-6, Math.abs(s.annulus_integrand))));
  const ysSca = samples.map((s) => Math.log10(Math.max(1e-6, Math.abs(s.scalar_det_stable_log))));
  const allY = [...ysBos, ...ysSca];
  const minY = Math.min(...allY);
  const maxY = Math.max(...allY, minY + 1e-3);

  const tMin = samples[0]?.t_open ?? 0.05;
  const tMax = samples[samples.length - 1]?.t_open ?? 2.5;
  const xFor = (t: number) => padL + ((t - tMin) / Math.max(1e-9, tMax - tMin)) * pw;
  const yFor = (val: number) => padT + ph - ((val - minY) / (maxY - minY)) * ph;

  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  ctx.strokeRect(padL, padT, pw, ph);

  // Plot log10 |D=26 bosonic annulus integrand| (shows UV dilaton/tachyon + IR tachyon)
  ctx.strokeStyle = "#f43f5e";
  ctx.lineWidth = 2.2;
  ctx.beginPath();
  samples.forEach((s, idx) => {
    const x = xFor(s.t_open);
    const y = yFor(ysBos[idx] ?? minY);
    if (idx === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  });
  ctx.stroke();

  // Plot log10 |2D scalar det trace| (finite & stable across modular interval)
  ctx.strokeStyle = "#34d399";
  ctx.lineWidth = 2.2;
  ctx.beginPath();
  samples.forEach((s, idx) => {
    const x = xFor(s.t_open);
    const y = yFor(ysSca[idx] ?? minY);
    if (idx === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  });
  ctx.stroke();

  ctx.fillStyle = "#e2e8f0";
  ctx.font = "12px monospace";
  ctx.fillText("log10 D=26 Bosonic Tachyon (red) vs Scalar Trace (green)", padL, 18);
  ctx.fillStyle = "#94a3b8";
  ctx.font = "11px monospace";
  ctx.fillText(`t=${tMin.toFixed(2)}`, padL, h - 10);
  ctx.fillText(`t=${tMax.toFixed(2)}`, w - padR - 44, h - 10);
  ctx.fillText(maxY.toFixed(1), 6, padT + 10);
  ctx.fillText(minY.toFixed(1), 6, padT + ph);
}

export function renderCftCards(container: HTMLElement, cft: CftResponse): void {
  const isg = cft.ising;
  const tri = cft.tricritical;
  const wzw = cft.su2_k2;
  const tac = cft.tachyon_so32;
  const kr = cft.klein_ring;

  container.innerHTML = `
    <div class="info-card">
      <h4>Ising c=1/2 &amp; Tricritical c=7/10 CFT</h4>
      <p>Ising S-duality dd106 err: ${isg.s_duality_max_rel_err_dd106.toExponential(2)}</p>
      <p>Characters [id, eps, sigma]: [${isg.chi_id.toFixed(4)}, ${isg.chi_eps.toFixed(4)}, ${isg.chi_sigma.toFixed(4)}]</p>
      <p>Tricritical M(5,4) S-err: ${tri.s_duality_max_rel_err_dd106.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Affine SU(2)_2 WZW Crosscap</h4>
      <p>Central charge c = ${wzw.central_charge.toFixed(2)} | S^2 err: ${wzw.s_matrix_unitarity_err.toExponential(2)}</p>
      <p>P^2 involution err: ${wzw.p_matrix_involution_err.toExponential(2)}</p>
      <p>Mobius P-duality dd106 err: ${wzw.p_duality_max_rel_err_dd106.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Bosonic D=26 Tachyon vs Scalar</h4>
      <p>SO(32) dilaton cancelled: ${tac.massless_dilaton_cancelled}</p>
      <p>Open / Closed tachyon slope: ${tac.open_tachyon_exponent_slope.toFixed(4)} / ${tac.closed_tachyon_exponent_slope.toFixed(4)}</p>
      <p>Closed tachyon persists: ${tac.bosonic_closed_tachyon_persists}</p>
    </div>
    <div class="info-card">
      <h4>Klein Bottle Z2 Cohomology Ring</h4>
      <p>dim H^1(K; Z2): ${kr.betti1_z2}</p>
      <p>Cup matrix: [[${kr.cup_matrix[0][0]}, ${kr.cup_matrix[0][1]}], [${kr.cup_matrix[1][0]}, ${kr.cup_matrix[1][1]}]]</p>
      <p>Wu theorem w_1^2 mod 2: ${kr.stiefel_whitney_w1_square} (non-zero diag=${kr.has_nonzero_diagonal_self_cup})</p>
    </div>
  `;
}
