import { buildBoundarySegments } from "./boundary_tracer";
import { LINE_FRAG, LINE_VERT, SURFACE_FRAG, SURFACE_VERT } from "./shaders";
import type { GeometryResponse, MinimalSurfaceResponse, SpectrumResponse } from "./types";

function compileShader(gl: WebGL2RenderingContext, type: number, src: string): WebGLShader {
  const sh = gl.createShader(type);
  if (!sh) throw new Error("Failed to allocate shader");
  gl.shaderSource(sh, src);
  gl.compileShader(sh);
  if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) {
    const log = gl.getShaderInfoLog(sh) ?? "unknown shader error";
    gl.deleteShader(sh);
    throw new Error(log);
  }
  return sh;
}

function createProgram(gl: WebGL2RenderingContext, vsSrc: string, fsSrc: string): WebGLProgram {
  const vs = compileShader(gl, gl.VERTEX_SHADER, vsSrc);
  const fs = compileShader(gl, gl.FRAGMENT_SHADER, fsSrc);
  const prog = gl.createProgram();
  if (!prog) throw new Error("Failed to allocate GL program");
  gl.attachShader(prog, vs);
  gl.attachShader(prog, fs);
  gl.linkProgram(prog);
  gl.deleteShader(vs);
  gl.deleteShader(fs);
  if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) {
    throw new Error(gl.getProgramInfoLog(prog) ?? "link failed");
  }
  return prog;
}

function perspective(fovy: number, aspect: number, near: number, far: number): Float32Array {
  const f = 1.0 / Math.tan(fovy / 2);
  const nf = 1 / (near - far);
  return new Float32Array([
    f / aspect, 0, 0, 0,
    0, f, 0, 0,
    0, 0, (far + near) * nf, -1,
    0, 0, 2 * far * near * nf, 0,
  ]);
}

function lookAt(eye: [number, number, number], target: [number, number, number]): Float32Array {
  let zx = eye[0] - target[0];
  let zy = eye[1] - target[1];
  let zz = eye[2] - target[2];
  const zLen = Math.hypot(zx, zy, zz) || 1;
  zx /= zLen; zy /= zLen; zz /= zLen;

  let xx = 0 * zz - 1 * zy;
  let xy = 1 * zx - 0 * zz;
  let xz = 0 * zy - 0 * zx;
  // Use Y-up fallback if parallel to Z
  if (Math.hypot(xx, xy, xz) < 1e-4) {
    xx = 1; xy = 0; xz = 0;
  } else {
    const xl = Math.hypot(xx, xy, xz);
    xx /= xl; xy /= xl; xz /= xl;
  }
  const yx = zy * xz - zz * xy;
  const yy = zz * xx - zx * xz;
  const yz = zx * xy - zy * xx;

  return new Float32Array([
    xx, yx, zx, 0,
    xy, yy, zy, 0,
    xz, yz, zz, 0,
    -(xx * eye[0] + xy * eye[1] + xz * eye[2]),
    -(yx * eye[0] + yy * eye[1] + yz * eye[2]),
    -(zx * eye[0] + zy * eye[1] + zz * eye[2]),
    1,
  ]);
}

function mulMat4(a: Float32Array, b: Float32Array): Float32Array {
  const out = new Float32Array(16);
  for (let c = 0; c < 4; c++) {
    for (let r = 0; r < 4; r++) {
      let s = 0;
      for (let k = 0; k < 4; k++) {
        s += (a[k * 4 + r] ?? 0) * (b[c * 4 + k] ?? 0);
      }
      out[c * 4 + r] = s;
    }
  }
  return out;
}

export class WebGLViewport {
  private canvas: HTMLCanvasElement;
  private gl: WebGL2RenderingContext | null = null;
  private surfProg: WebGLProgram | null = null;
  private lineProg: WebGLProgram | null = null;
  private surfVao: WebGLVertexArrayObject | null = null;
  private lineVao: WebGLVertexArrayObject | null = null;
  private surfBuf: WebGLBuffer | null = null;
  private lineBuf: WebGLBuffer | null = null;
  private surfVertCount = 0;
  private seamVertCount = 0;
  private yaw = 0.65;
  private pitch = 0.55;
  private dist = 5.2;
  private dragging = false;
  private lastX = 0;
  private lastY = 0;
  private geom: GeometryResponse | null = null;
  private spec: SpectrumResponse | null = null;
  private viewMode = "embedded";
  private geodesicPts3d: [number, number, number][] = [];
  private geodesicFlatPts: [number, number][] = [];
  private minimalMesh: MinimalSurfaceResponse | null = null;

  constructor(canvas: HTMLCanvasElement) {
    this.canvas = canvas;
    this.initGL();
    this.attachEvents();
  }

  private initGL(): void {
    const gl = this.canvas.getContext("webgl2", { antialias: true });
    if (!gl) return;
    this.gl = gl;
    this.surfProg = createProgram(gl, SURFACE_VERT, SURFACE_FRAG);
    this.lineProg = createProgram(gl, LINE_VERT, LINE_FRAG);
    this.surfVao = gl.createVertexArray();
    this.lineVao = gl.createVertexArray();
    this.surfBuf = gl.createBuffer();
    this.lineBuf = gl.createBuffer();
  }

  private attachEvents(): void {
    this.canvas.addEventListener("pointerdown", (e) => {
      this.dragging = true;
      this.lastX = e.clientX;
      this.lastY = e.clientY;
    });
    window.addEventListener("pointerup", () => {
      this.dragging = false;
    });
    window.addEventListener("pointermove", (e) => {
      if (!this.dragging) return;
      const dx = e.clientX - this.lastX;
      const dy = e.clientY - this.lastY;
      this.lastX = e.clientX;
      this.lastY = e.clientY;
      this.yaw += dx * 0.008;
      this.pitch = Math.max(-1.45, Math.min(1.45, this.pitch + dy * 0.008));
    });
    this.canvas.addEventListener(
      "wheel",
      (e) => {
        e.preventDefault();
        this.dist = Math.max(1.8, Math.min(14.0, this.dist * (1 + e.deltaY * 0.001)));
      },
      { passive: false }
    );
  }

  public resetCamera(): void {
    this.yaw = 0.65;
    this.pitch = 0.55;
    this.dist = 5.2;
  }

  public setData(geom: GeometryResponse, spec: SpectrumResponse, viewMode: string): void {
    this.geom = geom;
    this.spec = spec;
    this.viewMode = viewMode;
    this.rebuildSurfaceBuffer();
  }

  public setGeodesic(points3d: [number, number, number][], flatPoints: [number, number][]): void {
    this.geodesicPts3d = points3d;
    this.geodesicFlatPts = flatPoints;
  }

  public setMinimalMesh(minSurf: MinimalSurfaceResponse | null): void {
    this.minimalMesh = minSurf;
    if (this.viewMode === "minimal") {
      this.rebuildSurfaceBuffer();
    }
  }

  private sampleFieldAt(sigma: number, tau: number): number {
    if (!this.spec || this.spec.raw_mode_field.length === 0) return 0;
    const ns = this.spec.raw_n_sigma;
    const nt = this.spec.raw_n_tau;
    const w = this.geom?.domain.width ?? 1;
    const l = this.geom?.domain.length ?? 1;
    const u = Math.max(0, Math.min(1, sigma / w)) * ns;
    const v = (((tau - (this.geom?.domain.seam_tau ?? 0)) % l + l) % l) / l * nt;
    const r0 = Math.min(ns, Math.floor(u));
    const c0 = Math.min(nt, Math.floor(v));
    const idx = c0 * (ns + 1) + r0;
    return this.spec.raw_mode_field[idx] ?? 0;
  }

  private rebuildSurfaceBuffer(): void {
    const gl = this.gl;
    const geom = this.geom;
    if (!gl || !geom || !this.surfVao || !this.surfBuf) return;

    const ns = geom.grid_n_sigma;
    const nt = geom.grid_n_tau;
    const rows = ns + 1;

    // Normalize mode field amplitude for visualization
    let maxField = 1e-6;
    if (this.spec) {
      for (const v of this.spec.raw_mode_field) {
        maxField = Math.max(maxField, Math.abs(v));
      }
    }
    const maxDist = Math.max(1e-4, ...geom.metric_distortion);

    const stride = 10; // pos(3) + normal(3) + scalar(1) + bary(3)
    const verts: number[] = [];

    if (this.viewMode === "minimal" && this.minimalMesh && this.minimalMesh.mesh_points_3d.length > 0) {
      const mr = this.minimalMesh.mesh_n_r;
      const mt = this.minimalMesh.mesh_n_t;
      const pts = this.minimalMesh.mesh_points_3d;
      const cols = mt + 1;
      for (let ir = 0; ir < mr; ir++) {
        for (let it = 0; it < mt; it++) {
          const i00 = ir * cols + it;
          const i10 = (ir + 1) * cols + it;
          const i01 = ir * cols + (it + 1);
          const i11 = (ir + 1) * cols + (it + 1);
          const triPairs: [[number, number, number], [number, number, number], [number, number, number]][] = [
            [pts[i00] ?? [0, 0, 0], pts[i10] ?? [0, 0, 0], pts[i11] ?? [0, 0, 0]],
            [pts[i00] ?? [0, 0, 0], pts[i11] ?? [0, 0, 0], pts[i01] ?? [0, 0, 0]],
          ];
          const barys: [number, number, number][] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
          for (const tri of triPairs) {
            const p0 = tri[0];
            const p1 = tri[1];
            const p2 = tri[2];
            const ux = p1[0] - p0[0];
            const uy = p1[1] - p0[1];
            const uz = p1[2] - p0[2];
            const vx = p2[0] - p0[0];
            const vy = p2[1] - p0[1];
            const vz = p2[2] - p0[2];
            const nx = uy * vz - uz * vy;
            const ny = uz * vx - ux * vz;
            const nz = ux * vy - uy * vx;
            const nl = Math.hypot(nx, ny, nz) || 1;
            for (let k = 0; k < 3; k++) {
              const p = tri[k]!;
              const b = barys[k]!;
              verts.push(p[0] * 0.45, p[1] * 0.45, p[2] * 0.45, nx / nl, ny / nl, nz / nl, 0.35, b[0], b[1], b[2]);
            }
          }
        }
      }
      this.surfVertCount = verts.length / stride;
      gl.bindVertexArray(this.surfVao);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.surfBuf);
      gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(verts), gl.STATIC_DRAW);
      const bpe = 4;
      gl.enableVertexAttribArray(0);
      gl.vertexAttribPointer(0, 3, gl.FLOAT, false, stride * bpe, 0);
      gl.enableVertexAttribArray(1);
      gl.vertexAttribPointer(1, 3, gl.FLOAT, false, stride * bpe, 3 * bpe);
      gl.enableVertexAttribArray(2);
      gl.vertexAttribPointer(2, 1, gl.FLOAT, false, stride * bpe, 6 * bpe);
      gl.enableVertexAttribArray(3);
      gl.vertexAttribPointer(3, 3, gl.FLOAT, false, stride * bpe, 7 * bpe);
      gl.bindVertexArray(null);
      return;
    }

    const getPos = (idx: number): [number, number, number] => {
      if (this.viewMode === "flat" || this.viewMode === "cover") {
        const fc = geom.flat_coords_2d[idx] ?? [0, 0];
        const l = geom.domain.length;
        const w = geom.domain.width;
        return [fc[1] - 0.5 * l, fc[0] - 0.5 * w, 0.0];
      }
      return geom.positions_3d[idx] ?? [0, 0, 0];
    };

    const getNorm = (idx: number): [number, number, number] => {
      if (this.viewMode === "flat" || this.viewMode === "cover") return [0, 0, 1];
      return geom.normals_3d[idx] ?? [0, 0, 1];
    };

    const getScalar = (idx: number): number => {
      if (this.viewMode === "metric") {
        return (geom.metric_distortion[idx] ?? 0) / maxDist;
      }
      const fc = geom.flat_coords_2d[idx] ?? [0, 0];
      return this.sampleFieldAt(fc[0], fc[1] + geom.domain.seam_tau) / maxField;
    };

    const pushTri = (i0: number, i1: number, i2: number) => {
      const ids = [i0, i1, i2];
      const barys: [number, number, number][] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
      for (let k = 0; k < 3; k++) {
        const id = ids[k]!;
        const p = getPos(id);
        const n = getNorm(id);
        const s = getScalar(id);
        const b = barys[k]!;
        verts.push(p[0], p[1], p[2], n[0], n[1], n[2], s, b[0], b[1], b[2]);
      }
    };

    for (let c = 0; c < nt; c++) {
      for (let r = 0; r < ns; r++) {
        const i00 = c * rows + r;
        const i10 = (c + 1) * rows + r;
        const i01 = c * rows + (r + 1);
        const i11 = (c + 1) * rows + (r + 1);
        pushTri(i00, i10, i11);
        pushTri(i00, i11, i01);
      }
    }

    this.surfVertCount = verts.length / stride;
    gl.bindVertexArray(this.surfVao);
    gl.bindBuffer(gl.ARRAY_BUFFER, this.surfBuf);
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(verts), gl.STATIC_DRAW);

    const fSize = 4;
    gl.enableVertexAttribArray(0);
    gl.vertexAttribPointer(0, 3, gl.FLOAT, false, stride * fSize, 0);
    gl.enableVertexAttribArray(1);
    gl.vertexAttribPointer(1, 3, gl.FLOAT, false, stride * fSize, 3 * fSize);
    gl.enableVertexAttribArray(2);
    gl.vertexAttribPointer(2, 1, gl.FLOAT, false, stride * fSize, 6 * fSize);
    gl.enableVertexAttribArray(3);
    gl.vertexAttribPointer(3, 3, gl.FLOAT, false, stride * fSize, 7 * fSize);
    gl.bindVertexArray(null);
  }

  public render(transportFrac: number, modePhase: number): void {
    const gl = this.gl;
    if (!gl || !this.surfProg || !this.lineProg) return;

    const dpr = window.devicePixelRatio || 1;
    const rect = this.canvas.getBoundingClientRect();
    const w = Math.max(1, Math.floor(rect.width * dpr));
    const h = Math.max(1, Math.floor(rect.height * dpr));
    if (this.canvas.width !== w || this.canvas.height !== h) {
      this.canvas.width = w;
      this.canvas.height = h;
    }

    gl.viewport(0, 0, w, h);
    gl.clearColor(0.03, 0.05, 0.09, 1.0);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.enable(gl.DEPTH_TEST);

    const ex = this.dist * Math.cos(this.pitch) * Math.cos(this.yaw);
    const ey = this.dist * Math.cos(this.pitch) * Math.sin(this.yaw);
    const ez = this.dist * Math.sin(this.pitch);

    const proj = perspective(0.75, w / h, 0.1, 50.0);
    const view = lookAt([ex, ey, ez], [0, 0, 0]);
    const model = new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]);
    const mvp = mulMat4(proj, view);

    if (this.surfVertCount > 0 && this.surfVao) {
      gl.useProgram(this.surfProg);
      gl.uniformMatrix4fv(gl.getUniformLocation(this.surfProg, "u_mvp"), false, mvp);
      gl.uniformMatrix4fv(gl.getUniformLocation(this.surfProg, "u_model"), false, model);
      gl.uniform1i(
        gl.getUniformLocation(this.surfProg, "u_color_mode"),
        this.viewMode === "metric" ? 1 : 0
      );
      gl.uniform1f(gl.getUniformLocation(this.surfProg, "u_anim_phase"), modePhase);
      gl.bindVertexArray(this.surfVao);
      gl.drawArrays(gl.TRIANGLES, 0, this.surfVertCount);
      gl.bindVertexArray(null);
    }

    this.drawLinesAndFrame(mvp, transportFrac);
  }

  private drawLinesAndFrame(mvp: Float32Array, transportFrac: number): void {
    const gl = this.gl;
    const geom = this.geom;
    if (!gl || !geom || !this.lineProg || !this.lineVao || !this.lineBuf) return;

    const lineVerts: number[] = [];
    const pushSeg = (a: [number, number, number], b: [number, number, number], col: [number, number, number]) => {
      lineVerts.push(a[0], a[1], a[2], col[0], col[1], col[2]);
      lineVerts.push(b[0], b[1], b[2], col[0], col[1], col[2]);
    };

    // Highlight seam curve (amber)
    if (this.viewMode !== "flat" && this.viewMode !== "cover") {
      for (let i = 0; i + 1 < geom.seam_curve_3d.length; i++) {
        pushSeg(geom.seam_curve_3d[i]!, geom.seam_curve_3d[i + 1]!, [1.0, 0.72, 0.15]);
      }
    }

    // Boundary tracer overlay (1-loop vs 2-loop distinction)
    const isFlat = this.viewMode === "flat" || this.viewMode === "cover";
    for (const seg of buildBoundarySegments(geom, transportFrac, isFlat)) {
      pushSeg(seg.a, seg.b, seg.color);
    }

    // Geodesic overlay (emerald)
    if (isFlat && this.geodesicFlatPts.length > 1) {
      const l = geom.domain.length;
      const w = geom.domain.width;
      for (let i = 0; i + 1 < this.geodesicFlatPts.length; i++) {
        const p0 = this.geodesicFlatPts[i]!;
        const p1 = this.geodesicFlatPts[i + 1]!;
        if (Math.abs(p1[1] - p0[1]) < 0.45 * l) {
          pushSeg([p0[1] - 0.5 * l, p0[0] - 0.5 * w, 0.025], [p1[1] - 0.5 * l, p1[0] - 0.5 * w, 0.025], [0.55, 0.95, 0.42]);
        }
      }
    } else if (!isFlat && this.geodesicPts3d.length > 1) {
      for (let i = 0; i + 1 < this.geodesicPts3d.length; i++) {
        pushSeg(this.geodesicPts3d[i]!, this.geodesicPts3d[i + 1]!, [0.55, 0.95, 0.42]);
      }
    }

    // Highlight moving tangent/normal frame along transport path
    const samples = geom.transport.samples;
    if (samples.length > 0) {
      const idx = Math.min(samples.length - 1, Math.floor(transportFrac * (samples.length - 1)));
      const s = samples[idx]!;
      const p: [number, number, number] =
        this.viewMode === "flat" || this.viewMode === "cover"
          ? [s.tau - 0.5 * geom.domain.length, s.sigma - 0.5 * geom.domain.width, 0.02]
          : s.position_3d;
      const scale = 0.42;
      const tipE1: [number, number, number] = [
        p[0] + scale * s.e1_3d[0],
        p[1] + scale * s.e1_3d[1],
        p[2] + scale * s.e1_3d[2],
      ];
      const tipE2: [number, number, number] = [
        p[0] + scale * s.e2_3d[0],
        p[1] + scale * s.e2_3d[1],
        p[2] + scale * s.e2_3d[2],
      ];
      const tipN: [number, number, number] = [
        p[0] + 1.2 * scale * s.normal_3d[0],
        p[1] + 1.2 * scale * s.normal_3d[1],
        p[2] + 1.2 * scale * s.normal_3d[2],
      ];
      // e1 = cyan, e2 = green, normal = magenta/coral
      pushSeg(p, tipE1, [0.22, 0.78, 0.98]);
      pushSeg(p, tipE2, [0.24, 0.88, 0.55]);
      pushSeg(p, tipN, [0.98, 0.32, 0.52]);
    }

    this.seamVertCount = lineVerts.length / 6;
    if (this.seamVertCount === 0) return;

    gl.useProgram(this.lineProg);
    gl.uniformMatrix4fv(gl.getUniformLocation(this.lineProg, "u_mvp"), false, mvp);
    gl.bindVertexArray(this.lineVao);
    gl.bindBuffer(gl.ARRAY_BUFFER, this.lineBuf);
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(lineVerts), gl.DYNAMIC_DRAW);
    gl.enableVertexAttribArray(0);
    gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 24, 0);
    gl.enableVertexAttribArray(1);
    gl.vertexAttribPointer(1, 3, gl.FLOAT, false, 24, 12);
    gl.drawArrays(gl.LINES, 0, this.seamVertCount);
    gl.bindVertexArray(null);
  }
}
