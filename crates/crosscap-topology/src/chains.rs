//! Boundary cycle extraction and sparse chain-complex boundary matrices
//! over Z, Z2, and relative chain subcomplexes (M, dM).

use std::collections::BTreeMap;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::halfedge::HalfEdgeComplex;

/// Connected boundary loop extracted by walking boundary half-edges.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BoundaryCycle {
    pub cycle_id: usize,
    pub vertex_sequence: Vec<usize>,
    pub edge_sequence: Vec<usize>,
    pub total_intrinsic_length: f64,
}

/// Sparse COO/row-indexed integer matrix representation for d1: C1 -> C0 and d2: C2 -> C1.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SparseBoundaryMatrix {
    pub rows: usize,
    pub cols: usize,
    /// Non-zero entries (row, col, coeff).
    pub entries: Vec<(usize, usize, i64)>,
}

impl SparseBoundaryMatrix {
    pub fn to_dense_i64(&self) -> Vec<Vec<i64>> {
        let mut mat = vec![vec![0i64; self.cols]; self.rows];
        for &(r, c, v) in &self.entries {
            mat[r][c] += v;
        }
        mat
    }

    pub fn to_dense_mod2(&self) -> Vec<Vec<u8>> {
        let mut mat = vec![vec![0u8; self.cols]; self.rows];
        for &(r, c, v) in &self.entries {
            let parity = (v.rem_euclid(2)) as u8;
            mat[r][c] ^= parity;
        }
        mat
    }

    /// Compute matrix product A * B over Z to verify chain identity d1 * d2 = 0.
    pub fn multiply_dense_i64(a: &SparseBoundaryMatrix, b: &SparseBoundaryMatrix) -> Result<Vec<Vec<i64>>> {
        if a.cols != b.rows {
            return Err(CrosscapError::TopologicalDefect(format!(
                "incompatible chain matrix product {}x{} * {}x{}",
                a.rows, a.cols, b.rows, b.cols
            )));
        }
        let mut out = vec![vec![0i64; b.cols]; a.rows];
        let mut b_by_row: Vec<Vec<(usize, i64)>> = vec![Vec::new(); b.rows];
        for &(r, c, v) in &b.entries {
            b_by_row[r].push((c, v));
        }
        for &(ar, ac, av) in &a.entries {
            for &(bc, bv) in &b_by_row[ac] {
                out[ar][bc] += av * bv;
            }
        }
        Ok(out)
    }
}

/// Full chain complex report including d1*d2 = 0 check and boundary cycles.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChainComplexReport {
    pub boundary_cycles: Vec<BoundaryCycle>,
    pub chain_identity_d1_d2_zero_z: bool,
    pub chain_identity_d1_d2_zero_z2: bool,
    pub fundamental_chain_boundary_l1_norm: i64,
    pub fundamental_chain_interior_residual_count: usize,
    pub d1: SparseBoundaryMatrix,
    pub d2: SparseBoundaryMatrix,
}

/// Extract connected boundary cycles by traversing unpaired half-edge complements.
pub fn extract_boundary_cycles(complex: &HalfEdgeComplex) -> Result<Vec<BoundaryCycle>> {
    let boundary_edges: Vec<usize> = complex
        .edges
        .iter()
        .enumerate()
        .filter(|(_, e)| e.is_boundary)
        .map(|(i, _)| i)
        .collect();
    if boundary_edges.is_empty() {
        return Ok(Vec::new());
    }

    // Build vertex -> incident boundary edges map (each boundary vertex has degree 2 on a 2-manifold).
    let mut adj: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &ei in &boundary_edges {
        let e = &complex.edges[ei];
        adj.entry(e.v0).or_default().push(ei);
        adj.entry(e.v1).or_default().push(ei);
    }
    for (&v, inc) in &adj {
        if inc.len() != 2 {
            return Err(CrosscapError::TopologicalDefect(format!(
                "boundary vertex {v} has degree {} != 2",
                inc.len()
            )));
        }
    }

    let mut visited_edge = vec![false; complex.edges.len()];
    let mut cycles = Vec::new();
    for &start_edge in &boundary_edges {
        if visited_edge[start_edge] {
            continue;
        }
        let mut vert_seq = Vec::new();
        let mut edge_seq = Vec::new();
        let mut total_len = 0.0;

        let e0 = &complex.edges[start_edge];
        let he0 = &complex.half_edges[e0.he0];
        let start_v = he0.origin;
        let mut cur_v = he0.target;
        let mut cur_e = start_edge;
        visited_edge[cur_e] = true;
        vert_seq.push(start_v);
        edge_seq.push(cur_e);
        total_len += edge_intrinsic_length(complex, cur_e);

        while cur_v != start_v {
            vert_seq.push(cur_v);
            let inc = &adj[&cur_v];
            let next_e = if inc[0] == cur_e { inc[1] } else { inc[0] };
            if visited_edge[next_e] {
                return Err(CrosscapError::TopologicalDefect(
                    "boundary cycle failed to close cleanly".into(),
                ));
            }
            visited_edge[next_e] = true;
            edge_seq.push(next_e);
            total_len += edge_intrinsic_length(complex, next_e);
            let ed = &complex.edges[next_e];
            cur_v = if ed.v0 == cur_v { ed.v1 } else { ed.v0 };
            cur_e = next_e;
        }

        cycles.push(BoundaryCycle {
            cycle_id: cycles.len(),
            vertex_sequence: vert_seq,
            edge_sequence: edge_seq,
            total_intrinsic_length: total_len,
        });
    }
    Ok(cycles)
}

fn edge_intrinsic_length(complex: &HalfEdgeComplex, edge_id: usize) -> f64 {
    let e = &complex.edges[edge_id];
    let a = &complex.vertices[e.v0];
    let b = &complex.vertices[e.v1];
    let ds = a.sigma - b.sigma;
    // Account for longitudinal period wrap along boundary if crossing seam.
    let raw_dt = (a.tau - b.tau).abs();
    let period = if complex.surface_kind == crosscap_types::SurfaceKind::DoubleCover {
        2.0 * complex.length
    } else {
        complex.length
    };
    let dt = raw_dt.min((period - raw_dt).abs());
    (ds * ds + dt * dt).sqrt()
}

/// Assemble sparse boundary matrices d1: C1 -> C0 and d2: C2 -> C1, and verify d1*d2 = 0.
pub fn assemble_chain_complex(complex: &HalfEdgeComplex) -> Result<ChainComplexReport> {
    complex.validate()?;
    let n_v = complex.vertices.len();
    let n_e = complex.edges.len();
    let n_f = complex.faces.len();

    let mut d1_entries = Vec::with_capacity(2 * n_e);
    for (ei, e) in complex.edges.iter().enumerate() {
        d1_entries.push((e.v0, ei, -1));
        d1_entries.push((e.v1, ei, 1));
    }
    let d1 = SparseBoundaryMatrix {
        rows: n_v,
        cols: n_e,
        entries: d1_entries,
    };

    let mut d2_entries = Vec::with_capacity(3 * n_f);
    for (fi, face) in complex.faces.iter().enumerate() {
        for &hid in &face.half_edges {
            let he = &complex.half_edges[hid];
            let ed = &complex.edges[he.edge];
            let sign = if he.origin == ed.v0 && he.target == ed.v1 {
                1
            } else {
                -1
            };
            d2_entries.push((he.edge, fi, sign));
        }
    }
    let d2 = SparseBoundaryMatrix {
        rows: n_e,
        cols: n_f,
        entries: d2_entries,
    };

    let prod = SparseBoundaryMatrix::multiply_dense_i64(&d1, &d2)?;
    let mut z_ok = true;
    let mut z2_ok = true;
    for row in &prod {
        for &val in row {
            if val != 0 {
                z_ok = false;
            }
            if val.rem_euclid(2) != 0 {
                z2_ok = false;
            }
        }
    }

    // Evaluate boundary of the raw fundamental 2-chain sum_f f on interior edges.
    let mut edge_sum = vec![0i64; n_e];
    for &(_r, _c, _v) in &d2.entries {
        edge_sum[_r] += _v;
    }
    let mut interior_nonzero = 0usize;
    let mut l1 = 0i64;
    for (ei, &val) in edge_sum.iter().enumerate() {
        l1 += val.abs();
        if !complex.edges[ei].is_boundary && val != 0 {
            interior_nonzero += 1;
        }
    }

    let boundary_cycles = extract_boundary_cycles(complex)?;
    Ok(ChainComplexReport {
        boundary_cycles,
        chain_identity_d1_d2_zero_z: z_ok,
        chain_identity_d1_d2_zero_z2: z2_ok,
        fundamental_chain_boundary_l1_norm: l1,
        fundamental_chain_interior_residual_count: interior_nonzero,
        d1,
        d2,
    })
}

/// Build relative chain matrices (M, dM) by quotienting out vertices and edges on dM.
pub fn assemble_relative_matrices(complex: &HalfEdgeComplex) -> (SparseBoundaryMatrix, SparseBoundaryMatrix) {
    let mut interior_v_map = vec![None; complex.vertices.len()];
    let mut n_iv = 0usize;
    for (vi, v) in complex.vertices.iter().enumerate() {
        if !v.is_boundary {
            interior_v_map[vi] = Some(n_iv);
            n_iv += 1;
        }
    }
    let mut interior_e_map = vec![None; complex.edges.len()];
    let mut n_ie = 0usize;
    for (ei, e) in complex.edges.iter().enumerate() {
        if !e.is_boundary {
            interior_e_map[ei] = Some(n_ie);
            n_ie += 1;
        }
    }

    let mut d1_rel = Vec::new();
    for (ei, e) in complex.edges.iter().enumerate() {
        if let Some(col) = interior_e_map[ei] {
            if let Some(r0) = interior_v_map[e.v0] {
                d1_rel.push((r0, col, -1));
            }
            if let Some(r1) = interior_v_map[e.v1] {
                d1_rel.push((r1, col, 1));
            }
        }
    }

    let mut d2_rel = Vec::new();
    for (fi, face) in complex.faces.iter().enumerate() {
        for &hid in &face.half_edges {
            let he = &complex.half_edges[hid];
            if let Some(row) = interior_e_map[he.edge] {
                let ed = &complex.edges[he.edge];
                let sign = if he.origin == ed.v0 && he.target == ed.v1 {
                    1
                } else {
                    -1
                };
                d2_rel.push((row, fi, sign));
            }
        }
    }

    (
        SparseBoundaryMatrix {
            rows: n_iv,
            cols: n_ie,
            entries: d1_rel,
        },
        SparseBoundaryMatrix {
            rows: n_ie,
            cols: complex.faces.len(),
            entries: d2_rel,
        },
    )
}
