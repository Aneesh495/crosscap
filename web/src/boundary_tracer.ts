import type { GeometryResponse } from "./types";

export interface BoundaryTraceSegment {
  a: [number, number, number];
  b: [number, number, number];
  color: [number, number, number];
}

/**
 * Extract 3D boundary loop segments and an animated boundary tracer point
 * distinguishing Mobius (1 loop of length 2L) from Annulus (2 disjoint loops).
 */
export function buildBoundarySegments(
  geom: GeometryResponse,
  phase: number,
  flatMode: boolean
): BoundaryTraceSegment[] {
  const ns = geom.grid_n_sigma;
  const nt = geom.grid_n_tau;
  const rows = ns + 1;
  if (geom.domain.kind === "KleinBottle") return [];

  const getPt = (c: number, r: number): [number, number, number] => {
    const idx = c * rows + r;
    if (flatMode) {
      const fc = geom.flat_coords_2d[idx] ?? [0, 0];
      return [fc[1] - 0.5 * geom.domain.length, fc[0] - 0.5 * geom.domain.width, 0.015];
    }
    return geom.positions_3d[idx] ?? [0, 0, 0];
  };

  const segs: BoundaryTraceSegment[] = [];
  const colLoop0: [number, number, number] = [0.22, 0.85, 0.96];
  const colLoop1: [number, number, number] = [0.98, 0.55, 0.25];

  // sigma = 0 edge (row 0) and sigma = W edge (row ns)
  for (let c = 0; c < nt; c++) {
    segs.push({ a: getPt(c, 0), b: getPt(c + 1, 0), color: colLoop0 });
    const c2Color = geom.domain.kind === "Mobius" ? colLoop0 : colLoop1;
    segs.push({ a: getPt(c, ns), b: getPt(c + 1, ns), color: c2Color });
  }

  // Animated bright marker along boundary cycle
  const totalCols = geom.domain.kind === "Mobius" ? 2 * nt : nt;
  const posIdx = Math.floor(((phase % 1) * totalCols)) % totalCols;
  const onSecondBranch = geom.domain.kind === "Mobius" && posIdx >= nt;
  const c = onSecondBranch ? posIdx - nt : posIdx;
  const r = onSecondBranch ? ns : 0;
  const p = getPt(c, r);
  const pNext = getPt(Math.min(nt, c + 1), r);
  segs.push({ a: p, b: pNext, color: [1.0, 1.0, 0.35] });

  return segs;
}
