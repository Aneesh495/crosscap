//! Half-edge cell complex representation supporting non-orientable seam twists,
//! arbitrary boundary ordering, and topological integrity verification.

use std::collections::{BTreeSet, VecDeque};
use crosscap_types::{CrosscapError, Result, SurfaceKind};
use serde::{Deserialize, Serialize};

/// Vertex in a discrete quotient surface complex.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VertexRecord {
    pub id: usize,
    pub sigma: f64,
    pub tau: f64,
    pub is_boundary: bool,
    pub is_seam: bool,
    /// Optional reference coordinate on the fundamental sheet before quotient gluing.
    pub canonical_index: usize,
}

/// Directed half-edge belonging to one face (or None if boundary exterior placeholder).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct HalfEdgeRecord {
    pub id: usize,
    pub origin: usize,
    pub target: usize,
    pub edge: usize,
    pub face: Option<usize>,
    pub twin: Option<usize>,
    pub next: Option<usize>,
    pub prev: Option<usize>,
}

/// Undirected 1-cell connecting two vertices, shared by 1 (boundary) or 2 (interior) faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct EdgeRecord {
    pub id: usize,
    pub v0: usize,
    pub v1: usize,
    pub he0: usize,
    pub he1: Option<usize>,
    pub is_boundary: bool,
    pub is_seam: bool,
    /// +1 if the two incident faces share opposite half-edge directions in the canonical
    /// orientation (standard orientable glue), -1 if crossing this edge reverses local orientation.
    pub transition_sign: i8,
}

/// Triangular 2-cell face with three oriented boundary half-edges.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FaceRecord {
    pub id: usize,
    pub vertices: [usize; 3],
    pub half_edges: [usize; 3],
    /// Local coordinate orientation sign (+1 or -1) for gauge testing.
    pub gauge_sign: i8,
    pub intrinsic_area: f64,
}

/// Complete topological invariant summary computed directly from the half-edge complex.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ComplexSummary {
    pub vertices: usize,
    pub edges: usize,
    pub faces: usize,
    pub half_edges: usize,
    pub euler_characteristic: i64,
    pub connected_components: usize,
    pub boundary_edges: usize,
    pub seam_edges: usize,
}

/// Half-edge cell complex for quotient manifolds with boundaries and seams.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HalfEdgeComplex {
    pub surface_kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub seam_tau: f64,
    pub vertices: Vec<VertexRecord>,
    pub half_edges: Vec<HalfEdgeRecord>,
    pub edges: Vec<EdgeRecord>,
    pub faces: Vec<FaceRecord>,
}

impl HalfEdgeComplex {
    pub fn summary(&self) -> ComplexSummary {
        let v = self.vertices.len();
        let e = self.edges.len();
        let f = self.faces.len();
        let chi = (v as i64) - (e as i64) + (f as i64);
        let boundary_edges = self.edges.iter().filter(|ed| ed.is_boundary).count();
        let seam_edges = self.edges.iter().filter(|ed| ed.is_seam).count();
        ComplexSummary {
            vertices: v,
            edges: e,
            faces: f,
            half_edges: self.half_edges.len(),
            euler_characteristic: chi,
            connected_components: self.count_connected_components(),
            boundary_edges,
            seam_edges,
        }
    }

    pub fn count_connected_components(&self) -> usize {
        let n = self.vertices.len();
        if n == 0 {
            return 0;
        }
        let mut adj = vec![Vec::new(); n];
        for ed in &self.edges {
            if ed.v0 < n && ed.v1 < n {
                adj[ed.v0].push(ed.v1);
                adj[ed.v1].push(ed.v0);
            }
        }
        let mut visited = vec![false; n];
        let mut components = 0;
        let mut queue = VecDeque::new();
        for start in 0..n {
            if visited[start] {
                continue;
            }
            components += 1;
            visited[start] = true;
            queue.push_back(start);
            while let Some(u) = queue.pop_front() {
                for &v in &adj[u] {
                    if !visited[v] {
                        visited[v] = true;
                        queue.push_back(v);
                    }
                }
            }
        }
        components
    }

    /// Strict topological and geometric integrity validator.
    pub fn validate(&self) -> Result<ComplexSummary> {
        if self.vertices.is_empty() || self.faces.is_empty() {
            return Err(CrosscapError::TopologicalDefect(
                "complex must contain at least one vertex and one face".into(),
            ));
        }
        let n_v = self.vertices.len();
        let n_he = self.half_edges.len();
        let n_e = self.edges.len();
        let n_f = self.faces.len();

        for (i, v) in self.vertices.iter().enumerate() {
            if v.id != i || !v.sigma.is_finite() || !v.tau.is_finite() {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "vertex {i} has invalid id or non-finite coordinates"
                )));
            }
        }

        for (i, he) in self.half_edges.iter().enumerate() {
            if he.id != i || he.origin >= n_v || he.target >= n_v || he.edge >= n_e {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "half-edge {i} references out-of-range entity"
                )));
            }
            if he.origin == he.target {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "degenerate self-loop half-edge {i} at vertex {}",
                    he.origin
                )));
            }
            if let Some(tw) = he.twin {
                if tw >= n_he || self.half_edges[tw].twin != Some(i) {
                    return Err(CrosscapError::TopologicalDefect(format!(
                        "half-edge {i} twin involution broken"
                    )));
                }
                if self.half_edges[tw].edge != he.edge {
                    return Err(CrosscapError::TopologicalDefect(format!(
                        "half-edge {i} and twin {tw} disagree on parent edge"
                    )));
                }
            }
            if let Some(f) = he.face {
                if f >= n_f {
                    return Err(CrosscapError::TopologicalDefect(format!(
                        "half-edge {i} references invalid face {f}"
                    )));
                }
                if !self.faces[f].half_edges.contains(&i) {
                    return Err(CrosscapError::TopologicalDefect(format!(
                        "half-edge {i} is not listed in its incident face {f}"
                    )));
                }
            }
        }

        for (fi, face) in self.faces.iter().enumerate() {
            if face.id != fi {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "face id mismatch at {fi}"
                )));
            }
            if !face.intrinsic_area.is_finite() || face.intrinsic_area <= 1e-14 {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "degenerate zero-area face {fi}: area={}",
                    face.intrinsic_area
                )));
            }
            let uniq: BTreeSet<usize> = face.vertices.iter().copied().collect();
            if uniq.len() != 3 {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "face {fi} has repeated vertices {:?}",
                    face.vertices
                )));
            }
            for k in 0..3 {
                let h = face.half_edges[k];
                let h_next = face.half_edges[(k + 1) % 3];
                if h >= n_he || h_next >= n_he {
                    return Err(CrosscapError::TopologicalDefect(format!(
                        "face {fi} half-edge index out of bounds"
                    )));
                }
                let he = &self.half_edges[h];
                let he_n = &self.half_edges[h_next];
                let h_prev = face.half_edges[(k + 2) % 3];
                if he.face != Some(fi)
                    || he.next != Some(h_next)
                    || he.prev != Some(h_prev)
                    || he.target != he_n.origin
                    || he.origin != face.vertices[k]
                    || he.target != face.vertices[(k + 1) % 3]
                {
                    return Err(CrosscapError::TopologicalDefect(format!(
                        "face {fi} half-edge cycle broken at slot {k}"
                    )));
                }
            }
        }

        let mut represented = vec![false; n_he];
        for (ei, ed) in self.edges.iter().enumerate() {
            if ed.id != ei || ed.v0 >= n_v || ed.v1 >= n_v || ed.v0 == ed.v1 {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "edge {ei} endpoints invalid"
                )));
            }
            if ed.he0 >= n_he {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "edge {ei} he0 out of bounds"
                )));
            }
            if ed.is_boundary && ed.he1.is_some() {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "boundary edge {ei} cannot have two half-edges"
                )));
            }
            if !ed.is_boundary && ed.he1.is_none() {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "interior edge {ei} missing twin half-edge"
                )));
            }
            let h0 = &self.half_edges[ed.he0];
            if represented[ed.he0] || h0.edge != ei || h0.face.is_none()
                || !((h0.origin == ed.v0 && h0.target == ed.v1)
                    || (h0.origin == ed.v1 && h0.target == ed.v0))
                || h0.twin != ed.he1
            {
                return Err(CrosscapError::TopologicalDefect(format!(
                    "edge {ei} disagrees with its first incident half-edge"
                )));
            }
            represented[ed.he0] = true;
            if let Some(h1_index) = ed.he1 {
                let Some(h1) = self.half_edges.get(h1_index) else {
                    return Err(CrosscapError::TopologicalDefect(format!(
                        "edge {ei} second half-edge index is invalid"
                    )));
                };
                if represented[h1_index] || h1.edge != ei || h1.face.is_none()
                    || !((h1.origin == ed.v0 && h1.target == ed.v1)
                        || (h1.origin == ed.v1 && h1.target == ed.v0))
                    || h1.twin != Some(ed.he0)
                {
                    return Err(CrosscapError::TopologicalDefect(format!(
                        "edge {ei} disagrees with its second incident half-edge"
                    )));
                }
                represented[h1_index] = true;
            }
        }
        if represented.iter().any(|value| !*value) {
            return Err(CrosscapError::TopologicalDefect(
                "half-edge is missing from its parent edge record".into(),
            ));
        }

        let summary = self.summary();
        if summary.connected_components != 1 {
            return Err(CrosscapError::TopologicalDefect(format!(
                "complex is disconnected: {} components",
                summary.connected_components
            )));
        }
        Ok(summary)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{build_quotient_mesh, MeshSpec};

    #[test]
    fn validation_rejects_inconsistent_incidence_records() {
        let mesh = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 3, 5)).unwrap();
        assert!(mesh.validate().is_ok());

        let mut face_vertices = mesh.clone();
        face_vertices.faces[0].vertices.swap(0, 1);
        assert!(face_vertices.validate().is_err(), "face vertex order contradicts its cycle");

        let mut previous = mesh.clone();
        let half_edge = previous.faces[0].half_edges[0];
        previous.half_edges[half_edge].prev = None;
        assert!(previous.validate().is_err(), "half-edge previous link contradicts its cycle");

        let mut edge_endpoints = mesh.clone();
        let e = edge_endpoints.edges[0];
        let replacement = (0..mesh.vertices.len()).find(|v| *v != e.v0 && *v != e.v1).unwrap();
        edge_endpoints.edges[0].v1 = replacement;
        assert!(edge_endpoints.validate().is_err(), "edge endpoints contradict its half-edge");

        let mut edge_membership = mesh.clone();
        let edge = edge_membership.edges.iter().position(|e| !e.is_boundary).unwrap();
        let alternate = edge_membership.edges.iter().find(|e| e.id != edge).unwrap().he0;
        edge_membership.edges[edge].he1 = Some(alternate);
        assert!(edge_membership.validate().is_err(), "edge points to another edge's half-edge");
    }
}
