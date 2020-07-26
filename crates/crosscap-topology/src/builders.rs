//! Structured quotient triangulation builders, user-configurable seam gauge,
//! double-cover lifting map, and deliberate faulty-mesh fixtures for verification.

use std::collections::BTreeMap;
use crosscap_geometry::QuotientDomain;
use crosscap_types::{CrosscapError, Result, SeamOrientation, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::halfedge::{
    EdgeRecord, FaceRecord, HalfEdgeComplex, HalfEdgeRecord, VertexRecord,
};

/// Parameters controlling quotient mesh discretization.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MeshSpec {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub n_sigma: usize,
    pub n_tau: usize,
    pub seam_tau: f64,
    /// Alternates triangle diagonal orientation on checkerboard quads when true.
    pub alternating_diagonals: bool,
    /// Randomizes/flips face gauge sign on odd columns to test gauge invariance.
    pub flip_odd_column_gauge: bool,
}

impl MeshSpec {
    pub fn mobius(width: f64, length: f64, n_sigma: usize, n_tau: usize) -> Self {
        Self {
            kind: SurfaceKind::Mobius,
            width,
            length,
            n_sigma,
            n_tau,
            seam_tau: 0.0,
            alternating_diagonals: false,
            flip_odd_column_gauge: false,
        }
    }

    pub fn annulus(width: f64, length: f64, n_sigma: usize, n_tau: usize) -> Self {
        Self {
            kind: SurfaceKind::Annulus,
            width,
            length,
            n_sigma,
            n_tau,
            seam_tau: 0.0,
            alternating_diagonals: false,
            flip_odd_column_gauge: false,
        }
    }

    pub fn double_cover(width: f64, length: f64, n_sigma: usize, n_tau: usize) -> Self {
        Self {
            kind: SurfaceKind::DoubleCover,
            width,
            length,
            n_sigma,
            n_tau,
            seam_tau: 0.0,
            alternating_diagonals: false,
            flip_odd_column_gauge: false,
        }
    }

    pub fn klein(width: f64, length: f64, n_sigma: usize, n_tau: usize) -> Self {
        Self {
            kind: SurfaceKind::KleinBottle,
            width,
            length,
            n_sigma,
            n_tau,
            seam_tau: 0.0,
            alternating_diagonals: false,
            flip_odd_column_gauge: false,
        }
    }
}

/// Explicit 2-to-1 double-cover projection map between quotient mesh and cover mesh.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DoubleCoverMap {
    pub quotient_vertices: usize,
    pub cover_vertices: usize,
    pub quotient_faces: usize,
    pub cover_faces: usize,
    /// For each cover vertex id, its projected quotient vertex id.
    pub vertex_projection: Vec<usize>,
    /// For each cover vertex id, its deck-involution partner cover vertex id.
    pub deck_partner_vertex: Vec<usize>,
    /// For each cover face id, its projected quotient face id.
    pub face_projection: Vec<usize>,
    /// For each cover face id, its deck-involution partner cover face id.
    pub deck_partner_face: Vec<usize>,
}

impl DoubleCoverMap {
    /// Construct and verify the 2-to-1 covering map from DoubleCover (n_sigma, 2*n_tau)
    /// onto Mobius (n_sigma, n_tau).
    pub fn build_for_mobius(spec: MeshSpec) -> Result<Self> {
        if spec.kind != SurfaceKind::Mobius {
            return Err(CrosscapError::InvalidParameter {
                name: "surface_kind".into(),
                reason: "DoubleCoverMap requires Mobius base spec".into(),
            });
        }
        let quot = build_quotient_mesh(spec)?;
        let mut cov_spec = spec;
        cov_spec.kind = SurfaceKind::DoubleCover;
        cov_spec.n_tau = 2 * spec.n_tau;
        cov_spec.flip_odd_column_gauge = false;
        let cover = build_quotient_mesh(cov_spec)?;

        let ns = spec.n_sigma;
        let nt = spec.n_tau;
        let cols_cov = 2 * nt;
        let rows = ns + 1;

        let mut vertex_projection = vec![0usize; cover.vertices.len()];
        let mut deck_partner_vertex = vec![0usize; cover.vertices.len()];
        for c in 0..cols_cov {
            for r in 0..rows {
                let cv = c * rows + r;
                // Deck involution: (sigma, tau) -> (W - sigma, tau + L)
                let dc = (c + nt) % cols_cov;
                let dr = ns - r;
                deck_partner_vertex[cv] = dc * rows + dr;

                let (qc, qr) = if c < nt { (c, r) } else { (c - nt, ns - r) };
                vertex_projection[cv] = qc * rows + qr;
            }
        }

        // Each grid cell has 2 triangles.
        let mut face_projection = vec![0usize; cover.faces.len()];
        let mut deck_partner_face = vec![0usize; cover.faces.len()];
        let quot_faces_per_col = 2 * ns;
        for c in 0..cols_cov {
            for r in 0..ns {
                for t in 0..2 {
                    let cf = (c * ns + r) * 2 + t;
                    let dc = (c + nt) % cols_cov;
                    let dr = ns - 1 - r;
                    // On alternating=false, diagonal reflection swaps triangle slot 0 <-> 1.
                    let dt = if spec.alternating_diagonals {
                        t
                    } else {
                        1 - t
                    };
                    deck_partner_face[cf] = (dc * ns + dr) * 2 + dt;
                    let qf = if c < nt {
                        c * quot_faces_per_col + 2 * r + t
                    } else {
                        (c - nt) * quot_faces_per_col + 2 * (ns - 1 - r) + dt
                    };
                    face_projection[cf] = qf;
                }
            }
        }

        Ok(Self {
            quotient_vertices: quot.vertices.len(),
            cover_vertices: cover.vertices.len(),
            quotient_faces: quot.faces.len(),
            cover_faces: cover.faces.len(),
            vertex_projection,
            deck_partner_vertex,
            face_projection,
            deck_partner_face,
        })
    }

    /// Verify every quotient vertex and face has exactly 2 cover preimages and iota^2 = id.
    pub fn verify_fiber_counts(&self) -> Result<()> {
        if self.cover_faces != 2 * self.quotient_faces {
            return Err(CrosscapError::TopologicalDefect(format!(
                "cover faces {} != 2 * quotient faces {}",
                self.cover_faces, self.quotient_faces
            )));
        }
        let mut face_counts = vec![0usize; self.quotient_faces];
        for (cf, &qf) in self.face_projection.iter().enumerate() {
            face_counts[qf] += 1;
            let p = self.deck_partner_face[cf];
            if p == cf || self.deck_partner_face[p] != cf {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "deck involution broken on cover face {cf}"
                )));
            }
            if self.face_projection[p] != qf {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "deck partner {p} of face {cf} projects to different quotient face"
                )));
            }
        }
        if face_counts.iter().any(|&c| c != 2) {
            return Err(CrosscapError::TopologicalDefect(
                "not every quotient face has exactly 2 preimages".into(),
            ));
        }
        for (cv, &p) in self.deck_partner_vertex.iter().enumerate() {
            if self.deck_partner_vertex[p] != cv {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "deck vertex involution broken at {cv}"
                )));
            }
            if self.vertex_projection[p] != self.vertex_projection[cv] {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "deck partner vertex {p} does not project to same quotient vertex as {cv}"
                )));
            }
        }
        Ok(())
    }
}

/// Build a valid triangulated quotient half-edge complex according to `MeshSpec`.
pub fn build_quotient_mesh(spec: MeshSpec) -> Result<HalfEdgeComplex> {
    let seam_ori = match spec.kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let domain = QuotientDomain::new(
        spec.kind,
        crosscap_types::Width::new(spec.width)?,
        crosscap_types::Length::new(spec.length)?,
        seam_ori,
        spec.seam_tau,
    )?;
    build_quotient_mesh_with_seam_override(spec, domain.seam_orientation)
}

/// Deliberately assemble a Mobius-labeled mesh using untwisted gluing (for G16 negative control).
pub fn build_untwisted_seam_faulty_mobius(spec: MeshSpec) -> Result<HalfEdgeComplex> {
    let mut faulty = build_quotient_mesh_with_seam_override(spec, SeamOrientation::Preserved)?;
    faulty.surface_kind = SurfaceKind::Mobius;
    Ok(faulty)
}

/// Deliberately construct a degenerate zero-area triangle complex for negative validation.
pub fn build_degenerate_edge_mesh() -> HalfEdgeComplex {
    let vertices = vec![
        VertexRecord { id: 0, sigma: 0.0, tau: 0.0, is_boundary: true, is_seam: false, canonical_index: 0 },
        VertexRecord { id: 1, sigma: 0.5, tau: 0.0, is_boundary: true, is_seam: false, canonical_index: 1 },
        VertexRecord { id: 2, sigma: 1.0, tau: 0.0, is_boundary: true, is_seam: false, canonical_index: 2 },
    ];
    let half_edges = vec![
        HalfEdgeRecord { id: 0, origin: 0, target: 1, edge: 0, face: Some(0), twin: None, next: Some(1), prev: Some(2) },
        HalfEdgeRecord { id: 1, origin: 1, target: 2, edge: 1, face: Some(0), twin: None, next: Some(2), prev: Some(0) },
        HalfEdgeRecord { id: 2, origin: 2, target: 0, edge: 2, face: Some(0), twin: None, next: Some(0), prev: Some(1) },
    ];
    let edges = vec![
        EdgeRecord { id: 0, v0: 0, v1: 1, he0: 0, he1: None, is_boundary: true, is_seam: false, transition_sign: 1 },
        EdgeRecord { id: 1, v0: 1, v1: 2, he0: 1, he1: None, is_boundary: true, is_seam: false, transition_sign: 1 },
        EdgeRecord { id: 2, v0: 2, v1: 0, he0: 2, he1: None, is_boundary: true, is_seam: false, transition_sign: 1 },
    ];
    let faces = vec![FaceRecord {
        id: 0,
        vertices: [0, 1, 2],
        half_edges: [0, 1, 2],
        gauge_sign: 1,
        intrinsic_area: 0.0,
    }];
    HalfEdgeComplex {
        surface_kind: SurfaceKind::Annulus,
        width: 1.0,
        length: 1.0,
        seam_tau: 0.0,
        vertices,
        half_edges,
        edges,
        faces,
    }
}

/// Deliberately construct a two-component disconnected complex for validation tests.
pub fn build_disconnected_mesh() -> HalfEdgeComplex {
    let vertices = vec![
        VertexRecord { id: 0, sigma: 0.0, tau: 0.0, is_boundary: true, is_seam: false, canonical_index: 0 },
        VertexRecord { id: 1, sigma: 1.0, tau: 0.0, is_boundary: true, is_seam: false, canonical_index: 1 },
        VertexRecord { id: 2, sigma: 0.0, tau: 1.0, is_boundary: true, is_seam: false, canonical_index: 2 },
        VertexRecord { id: 3, sigma: 0.0, tau: 2.0, is_boundary: true, is_seam: false, canonical_index: 3 },
        VertexRecord { id: 4, sigma: 1.0, tau: 2.0, is_boundary: true, is_seam: false, canonical_index: 4 },
        VertexRecord { id: 5, sigma: 0.0, tau: 3.0, is_boundary: true, is_seam: false, canonical_index: 5 },
    ];
    let half_edges = vec![
        HalfEdgeRecord { id: 0, origin: 0, target: 1, edge: 0, face: Some(0), twin: None, next: Some(1), prev: Some(2) },
        HalfEdgeRecord { id: 1, origin: 1, target: 2, edge: 1, face: Some(0), twin: None, next: Some(2), prev: Some(0) },
        HalfEdgeRecord { id: 2, origin: 2, target: 0, edge: 2, face: Some(0), twin: None, next: Some(0), prev: Some(1) },
        HalfEdgeRecord { id: 3, origin: 3, target: 4, edge: 3, face: Some(1), twin: None, next: Some(4), prev: Some(5) },
        HalfEdgeRecord { id: 4, origin: 4, target: 5, edge: 4, face: Some(1), twin: None, next: Some(5), prev: Some(3) },
        HalfEdgeRecord { id: 5, origin: 5, target: 3, edge: 5, face: Some(1), twin: None, next: Some(3), prev: Some(4) },
    ];
    let edges = (0..6)
        .map(|i| {
            let he = &half_edges[i];
            EdgeRecord {
                id: i,
                v0: he.origin,
                v1: he.target,
                he0: i,
                he1: None,
                is_boundary: true,
                is_seam: false,
                transition_sign: 1,
            }
        })
        .collect();
    let faces = vec![
        FaceRecord { id: 0, vertices: [0, 1, 2], half_edges: [0, 1, 2], gauge_sign: 1, intrinsic_area: 0.5 },
        FaceRecord { id: 1, vertices: [3, 4, 5], half_edges: [3, 4, 5], gauge_sign: 1, intrinsic_area: 0.5 },
    ];
    HalfEdgeComplex {
        surface_kind: SurfaceKind::Annulus,
        width: 1.0,
        length: 3.0,
        seam_tau: 0.0,
        vertices,
        half_edges,
        edges,
        faces,
    }
}

fn build_quotient_mesh_with_seam_override(
    spec: MeshSpec,
    seam_ori: SeamOrientation,
) -> Result<HalfEdgeComplex> {
    if spec.kind == SurfaceKind::KleinBottle && spec.n_sigma < 3 {
        return Err(CrosscapError::InvalidParameter {
            name: "mesh_resolution".into(),
            reason: "KleinBottle simplicial transverse circle requires n_sigma >= 3".into(),
        });
    }
    if spec.n_sigma < 2 || spec.n_tau < 3 {
        return Err(CrosscapError::InvalidParameter {
            name: "mesh_resolution".into(),
            reason: format!(
                "requires n_sigma >= 2 and n_tau >= 3 to prevent self-edge collisions, got {}x{}",
                spec.n_sigma, spec.n_tau
            ),
        });
    }
    if spec.n_sigma > 200 || spec.n_tau > 400 {
        return Err(CrosscapError::BudgetExceeded {
            resource: "mesh_grid_dim".into(),
            requested: spec.n_sigma * spec.n_tau,
            limit: 80_000,
        });
    }
    if !spec.width.is_finite() || spec.width <= 0.0 || !spec.length.is_finite() || spec.length <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "dimensions".into(),
            reason: "width and length must be finite and positive".into(),
        });
    }

    let ns = spec.n_sigma;
    let nt = spec.n_tau;
    let period = if spec.kind == SurfaceKind::DoubleCover {
        2.0 * spec.length
    } else {
        spec.length
    };
    let ds = spec.width / (ns as f64);
    let dt = period / (nt as f64);

    let is_periodic_sigma = spec.kind == SurfaceKind::KleinBottle;
    let rows = if is_periodic_sigma { ns } else { ns + 1 };

    // Determine which longitudinal column index carries the coordinate seam jump.
    let seam_col = (((spec.seam_tau / period).rem_euclid(1.0)) * (nt as f64)).round() as usize % nt;

    let mut vertices = Vec::with_capacity(nt * rows);
    for c in 0..nt {
        let tau = spec.seam_tau + (c as f64) * dt;
        for r in 0..rows {
            let sigma = (r as f64) * ds;
            let id = c * rows + r;
            let is_boundary = !is_periodic_sigma && (r == 0 || r == ns);
            let is_seam = c == 0;
            vertices.push(VertexRecord {
                id,
                sigma,
                tau: tau.rem_euclid(period),
                is_boundary,
                is_seam,
                canonical_index: id,
            });
        }
    }

    // Helper mapping grid coordinate (col in 0..=nt, row in 0..=ns) to quotient vertex id.
    let v_idx = |col: usize, row: usize| -> usize {
        let rr_base = if is_periodic_sigma { row % ns } else { row };
        if col < nt {
            col * rows + rr_base
        } else {
            // Crossing the closure edge at col == nt back to col == 0
            let mapped_r = match seam_ori {
                SeamOrientation::Reversed => {
                    if is_periodic_sigma {
                        (ns - (row % ns)) % ns
                    } else {
                        ns - row
                    }
                }
                SeamOrientation::Preserved => rr_base,
            };
            mapped_r
        }
    };

    let cell_area = 0.5 * ds * dt;
    let mut faces = Vec::with_capacity(2 * ns * nt);
    let mut half_edges = Vec::with_capacity(6 * ns * nt);

    // Map directed vertex pair (u, v) -> half-edge id (or list if parallel, which won't occur for >=2x3)
    let mut dir_map: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    let mut seam_pair_set: BTreeMap<(usize, usize), bool> = BTreeMap::new();

    for c in 0..nt {
        let is_closure_col = c + 1 == nt;
        let _ = seam_col;
        for r in 0..ns {
            let v00 = v_idx(c, r);
            let v10 = v_idx(c + 1, r);
            let v01 = v_idx(c, r + 1);
            let v11 = v_idx(c + 1, r + 1);

            if is_closure_col {
                seam_pair_set.insert((v10.min(v11), v10.max(v11)), true);
            }

            let flip_diag = spec.alternating_diagonals && ((c + r) % 2 == 1);
            let tris = if !flip_diag {
                [[v00, v10, v11], [v00, v11, v01]]
            } else {
                [[v00, v10, v01], [v10, v11, v01]]
            };

            let gauge_sign: i8 = if spec.flip_odd_column_gauge && (c % 2 == 1) {
                -1
            } else {
                1
            };

            for tri_raw in tris {
                let tri = if gauge_sign < 0 {
                    [tri_raw[0], tri_raw[2], tri_raw[1]]
                } else {
                    tri_raw
                };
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
                    dir_map.entry((u, v)).or_default().push(hid);
                }
                faces.push(FaceRecord {
                    id: fi,
                    vertices: tri,
                    half_edges: [h_base, h_base + 1, h_base + 2],
                    gauge_sign,
                    intrinsic_area: cell_area,
                });
            }
        }
    }

    // Build undirected edges by grouping half-edges by unordered endpoint pair {u, v}.
    let mut edge_groups: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for he in &half_edges {
        let key = (he.origin.min(he.target), he.origin.max(he.target));
        edge_groups.entry(key).or_default().push(he.id);
    }

    let mut edges = Vec::with_capacity(edge_groups.len());
    for ((u, v), hids) in edge_groups {
        let ei = edges.len();
        match hids.len() {
            1 => {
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
            }
            2 => {
                let h0 = hids[0];
                let h1 = hids[1];
                half_edges[h0].edge = ei;
                half_edges[h1].edge = ei;
                half_edges[h0].twin = Some(h1);
                half_edges[h1].twin = Some(h0);
                // If h0 and h1 traverse the undirected edge in the SAME direction
                // (h0.origin == h1.origin), their parent faces induce opposing local
                // orientation across this shared edge -> transition_sign = -1 (unless
                // accounted for by opposite face gauge_sign).
                let f0 = half_edges[h0].face.unwrap();
                let f1 = half_edges[h1].face.unwrap();
                let same_dir = half_edges[h0].origin == half_edges[h1].origin;
                let dir_factor: i8 = if same_dir { -1 } else { 1 };
                let transition_sign = dir_factor * faces[f0].gauge_sign * faces[f1].gauge_sign;
                let is_seam = seam_pair_set.contains_key(&(u, v));
                edges.push(EdgeRecord {
                    id: ei,
                    v0: u,
                    v1: v,
                    he0: h0,
                    he1: Some(h1),
                    is_boundary: false,
                    is_seam,
                    transition_sign,
                });
            }
            other => {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "non-manifold edge ({u}, {v}) shared by {other} half-edges"
                )));
            }
        }
    }

    let complex = HalfEdgeComplex {
        surface_kind: spec.kind,
        width: spec.width,
        length: spec.length,
        seam_tau: spec.seam_tau,
        vertices,
        half_edges,
        edges,
        faces,
    };
    complex.validate()?;
    Ok(complex)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_annulus_klein_meshes_validate_with_exact_euler_characteristic() {
        let m = build_quotient_mesh(MeshSpec::mobius(1.0, 3.0, 4, 8)).unwrap();
        let ms = m.summary();
        assert_eq!(ms.euler_characteristic, 0);
        assert_eq!(ms.boundary_edges, 16); // 2 * n_tau

        let a = build_quotient_mesh(MeshSpec::annulus(1.0, 3.0, 4, 8)).unwrap();
        assert_eq!(a.summary().euler_characteristic, 0);
        assert_eq!(a.summary().boundary_edges, 16);

        let k = build_quotient_mesh(MeshSpec::klein(1.0, 3.0, 4, 8)).unwrap();
        assert_eq!(k.summary().euler_characteristic, 0);
        assert_eq!(k.summary().boundary_edges, 0);
    }

    #[test]
    fn double_cover_map_satisfies_exact_two_to_one_fibers() {
        let spec = MeshSpec::mobius(1.0, 2.5, 4, 6);
        let dmap = DoubleCoverMap::build_for_mobius(spec).unwrap();
        dmap.verify_fiber_counts().unwrap();
    }

    #[test]
    fn degenerate_and_disconnected_meshes_are_rejected() {
        assert!(build_degenerate_edge_mesh().validate().is_err());
        assert!(build_disconnected_mesh().validate().is_err());
    }
}
