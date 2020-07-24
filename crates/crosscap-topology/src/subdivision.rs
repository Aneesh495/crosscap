//! Topology-preserving 1-to-4 simplicial subdivision and dual graph extraction
//! for quotient half-edge complexes.

use std::collections::BTreeMap;
use crosscap_types::Result;
use serde::{Deserialize, Serialize};
use crate::halfedge::{
    EdgeRecord, FaceRecord, HalfEdgeComplex, HalfEdgeRecord, VertexRecord,
};

/// Dual cell graph summary (nodes = primal faces, edges = shared primal interior edges).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DualGraphSummary {
    pub num_dual_vertices: usize,
    pub num_dual_edges: usize,
    pub dual_cycles_rank: usize,
    pub reversing_dual_edges: usize,
}

/// Extract dual adjacency graph from a validated half-edge complex.
pub fn extract_dual_graph(complex: &HalfEdgeComplex) -> Result<DualGraphSummary> {
    complex.validate()?;
    let n_f = complex.faces.len();
    let mut dual_edges = 0usize;
    let mut rev_edges = 0usize;
    for ed in &complex.edges {
        if !ed.is_boundary {
            dual_edges += 1;
            let h0 = &complex.half_edges[ed.he0];
            let h1 = &complex.half_edges[ed.he1.unwrap()];
            if h0.origin == h1.origin {
                rev_edges += 1;
            }
        }
    }
    Ok(DualGraphSummary {
        num_dual_vertices: n_f,
        num_dual_edges: dual_edges,
        dual_cycles_rank: dual_edges + 1 - n_f,
        reversing_dual_edges: rev_edges,
    })
}

/// Perform exact 1-to-4 midpoint triangle subdivision on a HalfEdgeComplex,
/// multiplying faces by 4 and preserving Euler characteristic, boundary components,
/// and orientation transition signs across the seam!
pub fn subdivide_1_to_4(complex: &HalfEdgeComplex) -> Result<HalfEdgeComplex> {
    complex.validate()?;
    let mut vertices = complex.vertices.clone();
    let mut edge_midpoints: BTreeMap<usize, usize> = BTreeMap::new();
    let period = if complex.surface_kind == crosscap_types::SurfaceKind::DoubleCover {
        2.0 * complex.length
    } else {
        complex.length
    };

    for (ei, ed) in complex.edges.iter().enumerate() {
        let a = &complex.vertices[ed.v0];
        let b = &complex.vertices[ed.v1];
        let mid_s = 0.5 * (a.sigma + b.sigma);
        let dt = (b.tau - a.tau).abs();
        let mid_t = if dt > 0.5 * period {
            (0.5 * (a.tau + b.tau + period)).rem_euclid(period)
        } else {
            0.5 * (a.tau + b.tau)
        };
        let vid = vertices.len();
        vertices.push(VertexRecord {
            id: vid,
            sigma: mid_s,
            tau: mid_t,
            is_boundary: ed.is_boundary,
            is_seam: a.is_seam && b.is_seam,
            canonical_index: vid,
        });
        edge_midpoints.insert(ei, vid);
    }

    let mut faces = Vec::with_capacity(complex.faces.len() * 4);
    let mut half_edges = Vec::with_capacity(complex.half_edges.len() * 4);
    let mut edge_groups: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();

    for face in &complex.faces {
        let h0 = face.half_edges[0];
        let h1 = face.half_edges[1];
        let h2 = face.half_edges[2];
        let v0 = complex.half_edges[h0].origin;
        let v1 = complex.half_edges[h1].origin;
        let v2 = complex.half_edges[h2].origin;
        let m01 = edge_midpoints[&complex.half_edges[h0].edge];
        let m12 = edge_midpoints[&complex.half_edges[h1].edge];
        let m20 = edge_midpoints[&complex.half_edges[h2].edge];

        let sub_tris = [
            [v0, m01, m20],
            [m01, v1, m12],
            [m20, m12, v2],
            [m01, m12, m20],
        ];
        let sub_area = 0.25 * face.intrinsic_area;
        for tri in sub_tris {
            let fi = faces.len();
            let h_base = half_edges.len();
            for k in 0..3 {
                let u = tri[k];
                let v = tri[(k + 1) % 3];
                let hid = h_base + k;
                half_edges.push(HalfEdgeRecord {
                    id: hid,
                    origin: u,
                    target: v,
                    edge: usize::MAX,
                    face: Some(fi),
                    twin: None,
                    next: Some(h_base + ((k + 1) % 3)),
                    prev: Some(h_base + ((k + 2) % 3)),
                });
                let key = (u.min(v), u.max(v));
                edge_groups.entry(key).or_default().push(hid);
            }
            faces.push(FaceRecord {
                id: fi,
                vertices: tri,
                half_edges: [h_base, h_base + 1, h_base + 2],
                gauge_sign: face.gauge_sign,
                intrinsic_area: sub_area,
            });
        }
    }

    let mut edges = Vec::with_capacity(edge_groups.len());
    for ((u, v), hids) in edge_groups {
        let ei = edges.len();
        if hids.len() == 1 {
            let h0 = hids[0];
            half_edges[h0].edge = ei;
            edges.push(EdgeRecord {
                id: ei,
                v0: u,
                v1: v,
                he0: h0,
                he1: None,
                is_boundary: true,
                is_seam: false,
                transition_sign: 1,
            });
        } else {
            let h0 = hids[0];
            let h1 = hids[1];
            half_edges[h0].edge = ei;
            half_edges[h1].edge = ei;
            half_edges[h0].twin = Some(h1);
            half_edges[h1].twin = Some(h0);
            let f0 = half_edges[h0].face.unwrap();
            let f1 = half_edges[h1].face.unwrap();
            let dir_factor: i8 = if half_edges[h0].origin == half_edges[h1].origin {
                -1
            } else {
                1
            };
            let is_seam = vertices[u].is_seam && vertices[v].is_seam;
            edges.push(EdgeRecord {
                id: ei,
                v0: u,
                v1: v,
                he0: h0,
                he1: Some(h1),
                is_boundary: false,
                is_seam,
                transition_sign: dir_factor * faces[f0].gauge_sign * faces[f1].gauge_sign,
            });
        }
    }

    let out = HalfEdgeComplex {
        surface_kind: complex.surface_kind,
        width: complex.width,
        length: complex.length,
        seam_tau: complex.seam_tau,
        vertices,
        half_edges,
        edges,
        faces,
    };
    out.validate()?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{build_quotient_mesh, MeshSpec};
    use crate::homology::compute_homology;

    #[test]
    fn subdivision_1_to_4_preserves_mobius_homology_and_euler_characteristic() {
        let base = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 3, 5)).unwrap();
        let fine = subdivide_1_to_4(&base).unwrap();
        assert_eq!(fine.faces.len(), 4 * base.faces.len());
        assert_eq!(fine.summary().euler_characteristic, 0);

        let h_base = compute_homology(&base).unwrap();
        let h_fine = compute_homology(&fine).unwrap();
        assert_eq!(h_base.orientability.is_orientable(), h_fine.orientability.is_orientable());
        assert_eq!(h_base.boundary_component_count, h_fine.boundary_component_count);
        assert_eq!(h_base.betti_z2, h_fine.betti_z2);
        assert_eq!(h_base.relative_torsion_h1_z, h_fine.relative_torsion_h1_z);

        let dual = extract_dual_graph(&fine).unwrap();
        assert!(dual.reversing_dual_edges > 0);
    }
}
