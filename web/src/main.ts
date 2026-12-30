import {hosted, browserPost, restartHostedWorker} from "./browser_transport";
import {
  drawWkbConvergenceChart,
  renderAnalyticsCards,
  type CardyEndpointResponse,
  type HeatInvariantsEndpointResponse,
  type ParafermionEndpointResponse,
  type WkbEndpointResponse,
} from "./analytics_view";
import {
  DomainAndChartsView,
  drawCasimirChart,
  drawConvergenceChart,
  drawHeatChart,
  drawWorldsheetChart,
} from "./domain_view";
import { drawTachyonVsScalarChart, renderCftCards } from "./ising_lattice_view";
import { drawSpectralFlowChart, renderSteklovFlowCards } from "./spectral_flow_view";
import type {
  CasimirResponse,
  CftResponse,
  DeterminantResponse,
  GeodesicsResponse,
  GeometryResponse,
  HeatTraceResponse,
  HodgeResponse,
  IsingResponse,
  LabRequest,
  MinimalSurfaceResponse,
  PdeResponse,
  SpectralFlowResponse,
  SpectrumResponse,
  SteklovResponse,
  TopologyResponse,
  WorldsheetResponse,
} from "./types";
import { WebGLViewport } from "./webgl_view";

const el = <T extends HTMLElement>(id: string): T => {
  const node = document.getElementById(id);
  if (!node) throw new Error(`Missing element #${id}`);
  return node as T;
};

const statusEl = el<HTMLDivElement>("engine-status");
const errBanner = el<HTMLDivElement>("error-banner");
const transportBadge = el<HTMLSpanElement>("transport-badge");
const ctrlSurface = el<HTMLSelectElement>("ctrl-surface");
const ctrlView = el<HTMLSelectElement>("ctrl-view");
const ctrlBc = el<HTMLSelectElement>("ctrl-bc");
const ctrlTwist = el<HTMLSelectElement>("ctrl-twist");
const ctrlWidth = el<HTMLInputElement>("ctrl-width");
const ctrlLength = el<HTMLInputElement>("ctrl-length");
const ctrlRadius = el<HTMLInputElement>("ctrl-radius");
const ctrlSeam = el<HTMLInputElement>("ctrl-seam");
const ctrlMode = el<HTMLInputElement>("ctrl-mode");
const ctrlMass = el<HTMLInputElement>("ctrl-mass");
const ctrlPullback = el<HTMLInputElement>("ctrl-pullback");
const btnPlay = el<HTMLButtonElement>("btn-play");
const btnExport = el<HTMLButtonElement>("btn-export");
const btnResetCam = el<HTMLButtonElement>("btn-reset-cam");

const glView = new WebGLViewport(el<HTMLCanvasElement>("gl-canvas"));
const domainView = new DomainAndChartsView(
  el<HTMLCanvasElement>("domain-canvas"),
  el<HTMLElement>("cell-inspector-readout")
);

let playing = true;
let transportFrac = 0.0;
let modePhase = 0.0;
let lastFrameTime = performance.now();
let currentRequestId = 0;

function readPayload(): LabRequest {
  const surface = ctrlSurface.value;
  return {
    surface,
    width: parseFloat(ctrlWidth.value),
    length: parseFloat(ctrlLength.value),
    major_radius: parseFloat(ctrlRadius.value),
    half_twists: surface === "mobius" ? 1 : 0,
    seam_tau: parseFloat(ctrlSeam.value),
    boundary_condition: ctrlBc.value,
    twist_sector: ctrlTwist.value,
    mode_index: parseInt(ctrlMode.value, 10) || 0,
    mass: parseFloat(ctrlMass.value),
    use_pullback_metric: ctrlPullback.checked,
    num_transport_loops: 1,
  };
}

async function postJson<T>(url: string, body: LabRequest): Promise<T> {
  if (hosted) return browserPost<T>(url,body);
  const res = await fetch(url, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  const text = await res.text();
  if (!res.ok) {
    let msg = text;
    try {
      const parsed = JSON.parse(text) as { error?: string };
      if (parsed.error) msg = parsed.error;
    } catch {
      // keep raw text
    }
    throw new Error(msg);
  }
  return JSON.parse(text) as T;
}

function showError(msg: string | null): void {
  if (!msg) {
    errBanner.classList.add("hidden");
    errBanner.textContent = "";
  } else {
    errBanner.textContent = `Invalid configuration or numerical guard triggered: ${msg}`;
    errBanner.classList.remove("hidden");
  }
}

async function refreshAll(): Promise<void> {
  const reqId = ++currentRequestId;
  if (hosted) restartHostedWorker();
  const payload = readPayload();
  statusEl.textContent = "Computing...";
  statusEl.style.color = "#38bdf8";

  try {
    const [geom, topo, spec, heat, ws] = await Promise.all([
      postJson<GeometryResponse>("/api/geometry", payload),
      postJson<TopologyResponse>("/api/topology", payload),
      postJson<SpectrumResponse>("/api/spectrum", payload),
      postJson<HeatTraceResponse>("/api/heat-trace", payload),
      postJson<WorldsheetResponse>("/api/worldsheet", payload),
    ]);
    if (reqId !== currentRequestId) return;

    const [ising, casimir, geo, hodge, pde] = await Promise.all([
      postJson<IsingResponse>("/api/ising", payload),
      postJson<CasimirResponse>("/api/casimir", payload),
      postJson<GeodesicsResponse>("/api/geodesics", payload),
      postJson<HodgeResponse>("/api/hodge", payload),
      postJson<PdeResponse>("/api/pde", payload),
    ]);
    if (reqId !== currentRequestId) return;

    const [steklov, spectralFlow, cft, minSurface, wkbRep, pfRep, cardyRep, heatInvRep] =
      await Promise.all([
        postJson<SteklovResponse>("/api/steklov", payload),
        postJson<SpectralFlowResponse>("/api/spectral-flow", payload),
        postJson<CftResponse>("/api/cft", payload),
        postJson<MinimalSurfaceResponse>("/api/minimal-surface", payload),
        postJson<WkbEndpointResponse>("/api/wkb", {
          ...payload,
          mode_index: 10,
          seam_tau: Math.max(payload.seam_tau ?? 0, 2.0),
        }),
        postJson<ParafermionEndpointResponse>("/api/parafermion", payload),
        postJson<CardyEndpointResponse>("/api/cardy-ishibashi", payload),
        postJson<HeatInvariantsEndpointResponse>("/api/heat-invariants", payload),
      ]);
    let det: DeterminantResponse | null = null;
    if (payload.surface !== "klein") {
      det = await postJson<DeterminantResponse>("/api/determinant", payload);
    }

    if (reqId !== currentRequestId) return;
    showError(null);
    statusEl.textContent = hosted ? "Local WASM Engine Synchronized" : "Live Engine Synchronized";
    statusEl.style.color = "#34d399";

    const viewMode = ctrlView.value;
    glView.setMinimalMesh(minSurface);
    glView.setData(geom, spec, viewMode);
    glView.setGeodesic(geo.trajectory.points_3d, geo.trajectory.points_domain);
    domainView.setData(geom, topo, spec);

    transportBadge.textContent = `1-loop normal dot: ${geom.transport.normal_dot_product.toFixed(4)} (${
      geom.transport.orientation_preserved ? "preserved" : "REVERSED"
    })`;
    transportBadge.style.color = geom.transport.orientation_preserved ? "#34d399" : "#fb923c";

    renderSpectrumPanel(spec);
    renderTopologyPanel(topo, geom);
    renderDeterminantPanel(heat, det);
    renderWorldsheetPanel(ws, ising);
    renderCasimirPanel(casimir, geo);
    renderHodgePanel(hodge, pde);
    drawSpectralFlowChart(el<HTMLCanvasElement>("chart-spectral-flow"), spectralFlow);
    renderSteklovFlowCards(el<HTMLDivElement>("steklov-cards"), steklov, spectralFlow, minSurface);
    drawTachyonVsScalarChart(el<HTMLCanvasElement>("chart-tachyon"), cft);
    renderCftCards(el<HTMLDivElement>("cft-cards"), cft);
    drawWkbConvergenceChart(el<HTMLCanvasElement>("chart-wkb"), wkbRep);
    renderAnalyticsCards(
      el<HTMLDivElement>("analytics-cards"),
      wkbRep,
      pfRep,
      cardyRep,
      heatInvRep,
    );
  } catch (err) {
    if (reqId !== currentRequestId) return;
    const message = err instanceof Error ? err.message : String(err);
    showError(message);
    statusEl.textContent = "Validation Guard";
    statusEl.style.color = "#f87171";
  }
}

function renderSpectrumPanel(spec: SpectrumResponse): void {
  const metrics = el<HTMLDivElement>("spectrum-metrics");
  metrics.innerHTML = `
    <span class="metric-chip">Solver: ${spec.solver_path}</span>
    <span class="metric-chip">DOFs: ${spec.num_dofs}</span>
    <span class="metric-chip">Max residual: ${spec.max_eigen_residual.toExponential(2)}</span>
    <span class="metric-chip">M-ortho defect: ${spec.orthogonality_defect.toExponential(2)}</span>
    <span class="metric-chip">Seam residual: ${spec.seam_constraint_residual.toExponential(2)}</span>
    <span class="metric-chip">FEM order: ${spec.refinement.mean_convergence_order.toFixed(3)}</span>
  `;

  const tbody = el<HTMLTableSectionElement>("spectrum-table").querySelector("tbody");
  if (tbody) {
    const rows = spec.numerical_eigenvalues.slice(0, 8).map((numVal, i) => {
      const anaVal = spec.analytic_eigenvalues[i] ?? NaN;
      const modeMeta = spec.analytic_modes[i];
      const rel = Number.isFinite(anaVal) && anaVal > 1e-9 ? Math.abs(numVal - anaVal) / anaVal : 0;
      const nr = modeMeta ? `(${modeMeta.n}, ${modeMeta.r_abs})` : "-";
      const mult = modeMeta ? modeMeta.real_multiplicity : 1;
      return `<tr>
        <td>${i}</td><td>${nr}</td><td>${mult}</td>
        <td>${Number.isFinite(anaVal) ? anaVal.toFixed(5) : "-"}</td>
        <td>${numVal.toFixed(5)}</td>
        <td>${rel.toExponential(2)}</td>
      </tr>`;
    });
    tbody.innerHTML = rows.join("");
  }
  drawConvergenceChart(el<HTMLCanvasElement>("chart-refinement"), spec);
}

function renderTopologyPanel(topo: TopologyResponse, geom: GeometryResponse): void {
  const container = el<HTMLDivElement>("topology-summary");
  const isOri = Boolean(topo.homology.orientability.Orientable);
  container.innerHTML = `
    <div class="info-card">
      <h4>Cell Complex &amp; Euler Characteristic</h4>
      <p>V=${topo.summary.vertices}, E=${topo.summary.edges}, F=${topo.summary.faces}</p>
      <p>chi = V - E + F = ${topo.summary.euler_characteristic}</p>
      <p>Boundary components: ${topo.homology.boundary_component_count} (seam edges: ${topo.summary.seam_edges})</p>
    </div>
    <div class="info-card">
      <h4>Orientability &amp; Chain Complex</h4>
      <p>Orientable: <strong>${isOri ? "YES" : "NO (obstruction loop found)"}</strong></p>
      <p>d1*d2=0 (Z / Z2): ${topo.chain_identity_d1_d2_zero_z} / ${topo.chain_identity_d1_d2_zero_z2}</p>
    </div>
    <div class="info-card">
      <h4>Homology over Z2 &amp; Integral SNF</h4>
      <p>Z2 Betti: [${topo.homology.betti_z2.join(", ")}]</p>
      <p>Z Betti: [${topo.homology.betti_z.join(", ")}] | H1 torsion: [${topo.homology.torsion_h1_z.join(", ")}]</p>
      <p>Relative H*(M,dM; Z) torsion: [${topo.homology.relative_torsion_h1_z.join(", ")}]</p>
    </div>
    <div class="info-card">
      <h4>Intrinsic vs Pullback Geometry</h4>
      <p>Embedding: ${geom.embedding_name}</p>
      <p>Max metric distortion: ${geom.diagnostics.max_flatness_deviation.toExponential(3)}</p>
      <p>Gauss curvature range: [${geom.diagnostics.min_gauss_curvature.toFixed(3)}, ${geom.diagnostics.max_gauss_curvature.toFixed(3)}]</p>
    </div>
    <div class="info-card betti-card">
      <h4>Exact lower-star sublevel homology (F2)</h4>
      <p>Native quotient cells enter at the maximum vertex value. Diagnostic field:
        ((7 × vertex ID + floor(ID / 3)) mod 5) − 2; not an eigenmode or physical scalar.</p>
      <label class="ctrl" for="betti-threshold"><span>Sublevel threshold</span>
        <select id="betti-threshold">${topo.sublevel_betti.levels.map((level,i) =>
          `<option value="${i}">${level.threshold}</option>`).join("")}</select>
      </label>
      <p id="betti-selection" class="betti-selection" aria-live="polite"></p>
      <div class="betti-table-wrap">
        <table id="betti-levels">
          <thead><tr><th>t</th><th>V</th><th>E</th><th>F</th><th>H0</th><th>H1</th><th>H2</th></tr></thead>
          <tbody>${topo.sublevel_betti.levels.map(level =>
            `<tr><th scope="row">${level.threshold}</th>${[...level.cells,...level.betti].map(v =>
              `<td>${v}</td>`).join("")}</tr>`).join("")}</tbody>
        </table>
      </div>
      <p>${topo.sublevel_betti.cell_events} exact cell events · ${topo.sublevel_betti.primal_merges} primal joins · ${topo.sublevel_betti.dual_gluings} dual gluings</p>
    </div>
  `;
  const threshold = el<HTMLSelectElement>("betti-threshold");
  const levels = topo.sublevel_betti.levels;
  const summary = el<HTMLElement>("betti-selection");
  const rows = Array.from(el<HTMLTableElement>("betti-levels").tBodies[0]!.rows);
  function selectLevel() {
    const index = Number(threshold.value);
    const level = levels[index]!;
    summary.textContent = `t = ${level.threshold} · H0 = ${level.betti[0]} · H1 = ${level.betti[1]} · H2 = ${level.betti[2]}`;
    rows.forEach((row,i) => row.classList.toggle("selected-level", i === index));
  }
  threshold.value = String(levels.length - 1);
  threshold.addEventListener("change", selectLevel);
  selectLevel();
}

function renderDeterminantPanel(heat: HeatTraceResponse, det: DeterminantResponse | null): void {
  drawHeatChart(el<HTMLCanvasElement>("chart-heat"), heat);
  const cards = el<HTMLDivElement>("determinant-cards");
  if (!det) {
    cards.innerHTML = `<div class="info-card"><h4>Klein Bottle</h4><p>Mobius/Annulus ratio applies to strip topologies.</p></div>`;
    return;
  }
  cards.innerHTML = `
    <div class="info-card">
      <h4>Zeta Regularized log det'(Delta + m^2)</h4>
      <p>f64 Mellin: ${det.zeta_f64.regulated_log_det_prime.toFixed(8)}</p>
      <p>dd106 Mellin: ${det.zeta_dd106.regulated_log_det_prime.toFixed(8)}</p>
      <p>t0 split invariance: ${det.zeta_split_invariance_diff.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Cutoff vs Lattice FEM Ratios</h4>
      <p>Bare cutoff log det: ${det.cutoff_mode_sum.bare_log_det.toFixed(4)}</p>
      <p>Weyl UV subtraction: ${det.cutoff_mode_sum.uv_counterterm_subtraction.toFixed(4)}</p>
      <p>Mobius/Annulus zeta ratio: ${det.mobius_over_annulus_log_ratio_zeta.toFixed(6)}</p>
      <p>Mobius/Annulus lattice ratio: ${det.mobius_over_annulus_log_ratio_lattice.toFixed(6)}</p>
    </div>
    <div class="info-card">
      <h4>Neumann Zero-Mode Provenance</h4>
      <p>Zero modes: ${det.zeta_f64.zero_mode.num_zero_modes}</p>
      <p>Omitted collective volume sqrt(Area/2pi): ${det.zeta_f64.zero_mode.omitted_volume_factor.toFixed(6)}</p>
    </div>
  `;
}

function renderWorldsheetPanel(ws: WorldsheetResponse, ising: IsingResponse): void {
  drawWorldsheetChart(el<HTMLCanvasElement>("chart-worldsheet"), ws);
  const cards = el<HTMLDivElement>("worldsheet-cards");
  cards.innerHTML = `
    <div class="info-card">
      <h4>Open / Closed Crosscap Channels</h4>
      <p>Mobius P-duality dd106 err: ${ws.sweep.max_mobius_osc_rel_err.toExponential(2)}</p>
      <p>Annulus S-duality dd106 err: ${ws.sweep.max_annulus_rel_err.toExponential(2)}</p>
      <p>Klein crosscap dd106 err: ${ws.sweep.max_klein_rel_err.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Exact 2D Ising (${ising.n_sigma}x${ising.n_tau} at beta_c)</h4>
      <p>Mobius log Z: ${ising.mobius_transfer.log_z.toFixed(6)}</p>
      <p>Cylinder log Z: ${ising.cylinder_transfer.log_z.toFixed(6)}</p>
      <p>Finite-size shift: ${ising.finite_size_log_z_shift.toFixed(6)}</p>
      <p>Enum vs Transfer diff: ${ising.mobius_enum_rel_diff.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Worldsheet Perturbative Scope</h4>
      <p>${ws.summary.oscillator_parity_convention}</p>
      <p>${ws.summary.tadpole_assumption_note}</p>
    </div>
  `;
}

function renderCasimirPanel(cas: CasimirResponse, geo: GeodesicsResponse): void {
  drawCasimirChart(el<HTMLCanvasElement>("chart-casimir"), cas);
  const cards = el<HTMLDivElement>("casimir-cards");
  const selbergLine = cas.selberg_trace
    ? `<p>Selberg trace rel diff: ${cas.selberg_trace.rel_diff.toExponential(2)}</p>`
    : "<p>Selberg trace: enabled for Mobius strips</p>";
  cards.innerHTML = `
    <div class="info-card">
      <h4>Riemannian Geodesic &amp; Linking</h4>
      <p>Arc length: ${geo.trajectory.total_arc_length.toFixed(4)} | Seam crossings: ${geo.trajectory.seam_crossings}</p>
      <p>Max Beltrami |mu|: ${geo.conformal.max_beltrami_modulus.toExponential(3)}</p>
      <p>Lk(dM, centerline): ${geo.conformal.boundary_centerline_linking_number.toFixed(4)}</p>
    </div>
    <div class="info-card">
      <h4>Gauss-Bonnet &amp; Willmore Energy</h4>
      <p>int K dA: ${geo.gauss_bonnet.total_gauss_curvature_integral.toFixed(5)} | int kg ds: ${geo.gauss_bonnet.total_geodesic_curvature_integral.toFixed(5)}</p>
      <p>Euler defect: ${geo.gauss_bonnet.gauss_bonnet_error.toExponential(2)} | Willmore: ${geo.gauss_bonnet.willmore_bending_energy.toFixed(4)}</p>
    </div>
    <div class="info-card">
      <h4>Weyl Staircase &amp; Selberg Trace</h4>
      <p>Modes (&lt;=${cas.weyl_staircase.lambda_max}): ${cas.weyl_staircase.total_modes} | RMS fluc: ${cas.weyl_staircase.rms_fluctuation.toFixed(3)}</p>
      ${selbergLine}
    </div>
  `;
}

function renderHodgePanel(hodge: HodgeResponse, pde: PdeResponse): void {
  const cards = el<HTMLDivElement>("hodge-cards");
  cards.innerHTML = `
    <div class="info-card">
      <h4>Stiefel-Whitney w1 &amp; Twisted Homology</h4>
      <p>w1 cocycle / trivial: ${hodge.stiefel_whitney.is_cocycle} / ${hodge.stiefel_whitney.is_coboundary_trivial}</p>
      <p>Longitudinal pairing (mod 2): ${hodge.stiefel_whitney.longitudinal_pairing_mod2}</p>
      <p>H*(M; Z^w) rel Betti: [${hodge.twisted_homology.relative_twisted_betti.join(", ")}] (fund=${hodge.twisted_homology.has_twisted_fundamental_class})</p>
    </div>
    <div class="info-card">
      <h4>DEC Hodge 1-Laplacian</h4>
      <p>Untwisted harmonic modes: ${hodge.hodge_untwisted.num_harmonic_one_forms} (gap=${hodge.hodge_untwisted.smallest_nonzero_gap.toFixed(4)})</p>
      <p>Twisted harmonic modes: ${hodge.hodge_twisted.num_harmonic_one_forms} (gap=${hodge.hodge_twisted.smallest_nonzero_gap.toFixed(4)})</p>
    </div>
    <div class="info-card">
      <h4>Time-Domain Heat &amp; Wave Steppers</h4>
      <p>Crank-Nicolson decay rate: ${pde.heat_pde.final_empirical_decay_rate.toFixed(5)} (final ||u||^2: ${pde.heat_pde.final_l2_norm_sq.toFixed(3)})</p>
      <p>Symplectic Newmark energy drift: ${pde.wave_pde.max_relative_energy_drift.toExponential(2)}</p>
    </div>
    <div class="info-card">
      <h4>Fock Crosscap, Orbifold &amp; SO(32)</h4>
      <p>Fock &lt;B|q^H|C&gt; rel diff: ${pde.fock_crosscap.rel_diff.toExponential(2)}</p>
      <p>Z2 orbifold S-duality dd106 diff: ${pde.orbifold.s_invariance_rel_err_dd106.toExponential(2)}</p>
      <p>SO(32) dilaton tadpole: ${pde.tadpole_so32.total_closed_tadpole_sum.toExponential(2)} (cancelled=${pde.tadpole_so32.is_tadpole_cancelled})</p>
    </div>
  `;
}

function setupControls(): void {
  const inputs = [
    ctrlSurface,
    ctrlView,
    ctrlBc,
    ctrlTwist,
    ctrlWidth,
    ctrlLength,
    ctrlRadius,
    ctrlSeam,
    ctrlMode,
    ctrlMass,
    ctrlPullback,
  ];
  for (const inp of inputs) {
    inp.addEventListener("change", () => {
      if (ctrlSurface.value === "klein") {
        ctrlBc.value = "periodic";
      } else if (ctrlBc.value === "periodic") {
        ctrlBc.value = "dirichlet";
      }
      void refreshAll();
    });
  }

  btnPlay.addEventListener("click", () => {
    playing = !playing;
    btnPlay.textContent = playing ? "Pause Frame" : "Play Frame";
  });
  btnResetCam.addEventListener("click", () => glView.resetCamera());

  btnExport.addEventListener("click", async () => {
    try {
      const data = await postJson<unknown>("/api/export", readPayload());
      const blob = new Blob([JSON.stringify(data, null, 2)], { type: "application/json" });
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = `crosscap-export-${ctrlSurface.value}.json`;
      a.click();
      URL.revokeObjectURL(url);
    } catch (err) {
      showError(err instanceof Error ? err.message : String(err));
    }
  });

  // Tab navigation
  const tabs = document.querySelectorAll<HTMLButtonElement>(".tab-btn");
  tabs.forEach((btn) => {
    btn.addEventListener("click", () => {
      const target = btn.dataset.tab;
      tabs.forEach((b) => {
        b.classList.remove("active");
        b.setAttribute("aria-selected", "false");
      });
      document.querySelectorAll(".tab-panel").forEach((p) => p.classList.remove("active"));
      btn.classList.add("active");
      btn.setAttribute("aria-selected", "true");
      if (target) {
        document.getElementById(`panel-${target}`)?.classList.add("active");
      }
      void refreshAll();
    });
  });

  window.addEventListener("keydown", (e) => {
    if (e.target instanceof HTMLInputElement || e.target instanceof HTMLSelectElement) return;
    if (e.code === "Space") {
      e.preventDefault();
      playing = !playing;
      btnPlay.textContent = playing ? "Pause Frame" : "Play Frame";
    } else if (e.code === "ArrowRight") {
      transportFrac = (transportFrac + 0.05) % 1.0;
    } else if (e.code === "ArrowLeft") {
      transportFrac = (transportFrac + 0.95) % 1.0;
    }
  });
}

function animate(now: number): void {
  const dt = Math.min(0.05, (now - lastFrameTime) / 1000);
  lastFrameTime = now;
  if (playing) {
    transportFrac = (transportFrac + dt * 0.16) % 1.0;
    modePhase = (modePhase + dt * 2.4) % (Math.PI * 2);
  }
  glView.render(transportFrac, modePhase);
  domainView.drawDomain(transportFrac, ctrlView.value);
  requestAnimationFrame(animate);
}

setupControls();
void refreshAll();
requestAnimationFrame(animate);
