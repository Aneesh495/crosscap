//! Independent exact sublevel Betti curves for triangular quotient surfaces.
//!
//! Over F2 a triangle chain is a cycle iff every edge has even incidence.
//! In a two-manifold this means choosing entire connected components of
//! the active dual face graph that have no unpaired side. Consequently b2
//! equals the number of closed dual components. A primal disjoint-set
//! gives b0, and Euler-Poincare determines b1. No persistence reduction
//! or floating-point rank tolerance is used.

use crate::halfedge::HalfEdgeComplex;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BettiLevel {
    pub threshold: f64,
    pub cells: [usize; 3],
    pub betti: [usize; 3],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LowerStarBettiCurve {
    pub levels: Vec<BettiLevel>,
    pub cell_events: usize,
    pub primal_merges: usize,
    pub dual_gluings: usize,
}

fn defect(message: &str) -> CrosscapError {
    CrosscapError::TopologicalDefect(message.into())
}

struct Sets {
    parent: Vec<usize>,
    size: Vec<usize>,
}

impl Sets {
    fn new(n: usize) -> Self {
        Self { parent: (0..n).collect(), size: vec![1; n] }
    }

    fn root(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    fn join_roots(&mut self, mut a: usize, mut b: usize) -> usize {
        if a == b { return a; }
        if self.size[a] < self.size[b] { std::mem::swap(&mut a, &mut b); }
        self.parent[b] = a;
        self.size[a] += self.size[b];
        a
    }
}

/// Exact H0/H1/H2 dimensions at every distinct vertex threshold, for a
/// validated triangular 2-manifold with boundary. Filtration uses vertex
/// maximum on every edge and face. Equal-valued cell events are processed
/// as one level (vertices before edges before faces).
pub fn compute_lower_star_betti_curve(
    complex: &HalfEdgeComplex,
    vertex_values: &[f64],
) -> Result<LowerStarBettiCurve> {
    complex.validate()?;
    let nv = complex.vertices.len();
    let ne = complex.edges.len();
    let nf = complex.faces.len();
    if vertex_values.len() != nv || vertex_values.iter().any(|v| !v.is_finite()) {
        return Err(CrosscapError::InvalidParameter {
            name: "vertex_values".into(),
            reason: "one finite value per mesh vertex is required".into(),
        });
    }

    // Index exact face-edge incidences; no endpoint search or reduction
    // matrix. Verify each triangular boundary and manifold edge degree
    // explicitly, including the consistency of the edge's boundary flag.
    let mut sides = Vec::with_capacity(nf);
    let mut incidence = vec![0usize; ne];
    for face in &complex.faces {
        let mut edge_ids = [0; 3];
        for (k, &hid) in face.half_edges.iter().enumerate() {
            let he = &complex.half_edges[hid];
            let ed = &complex.edges[he.edge];
            if he.origin != face.vertices[k] || he.target != face.vertices[(k+1)%3] ||
                !((ed.v0 == he.origin && ed.v1 == he.target) ||
                  (ed.v1 == he.origin && ed.v0 == he.target)) {
                return Err(defect("triangular face boundary incidence mismatch"));
            }
            edge_ids[k] = he.edge;
            incidence[he.edge] += 1;
        }
        if edge_ids[0] == edge_ids[1] || edge_ids[0] == edge_ids[2] || edge_ids[1] == edge_ids[2] {
            return Err(defect("face repeats an edge"));
        }
        sides.push(edge_ids);
    }
    for (e, &degree) in complex.edges.iter().zip(&incidence) {
        if degree != if e.is_boundary { 1 } else { 2 } {
            return Err(defect("edge incidence is not a triangular 2-manifold"));
        }
    }

    let mut events = Vec::with_capacity(nv + ne + nf);
    for (v, &value) in vertex_values.iter().enumerate() {
        events.push((value, 0usize, v));
    }
    for e in &complex.edges {
        events.push((vertex_values[e.v0].max(vertex_values[e.v1]), 1, e.id));
    }
    for f in &complex.faces {
        let [a, b, c] = f.vertices;
        events.push((vertex_values[a].max(vertex_values[b]).max(vertex_values[c]), 2, f.id));
    }
    events.sort_by(|a,b| a.0.partial_cmp(&b.0).unwrap()
        .then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));

    let mut primal = Sets::new(nv);
    let mut dual = Sets::new(nf);
    let mut exposed = vec![0usize; nf];
    let mut owner: Vec<Option<usize>> = vec![None; ne];
    let mut cells = [0usize; 3];
    let mut b0 = 0usize;
    let mut b2 = 0usize;
    let mut primal_merges = 0usize;
    let mut dual_gluings = 0usize;
    let mut levels = Vec::new();

    for (i, &(value, dim, id)) in events.iter().enumerate() {
        cells[dim] += 1;
        match dim {
            0 => b0 += 1,
            1 => {
                let edge = &complex.edges[id];
                let a = primal.root(edge.v0);
                let b = primal.root(edge.v1);
                if a != b {
                    primal.join_roots(a,b);
                    b0 -= 1;
                    primal_merges += 1;
                }
            },
            2 => {
                // Every new active triangle starts with three exposed
                // sides. Each second incident face glues one pair of
                // sides, even when both faces already share a component.
                exposed[id] = 3;
                for &e in &sides[id] {
                    if let Some(other) = owner[e] {
                        let a = dual.root(id);
                        let b = dual.root(other);
                        b2 -= usize::from(exposed[a] == 0);
                        let remaining = if a == b {
                            exposed[a].checked_sub(2)
                        } else {
                            b2 -= usize::from(exposed[b] == 0);
                            (exposed[a] + exposed[b]).checked_sub(2)
                        }.ok_or_else(|| defect("invalid dual side count"))?;
                        let root = dual.join_roots(a,b);
                        exposed[root] = remaining;
                        b2 += usize::from(remaining == 0);
                        dual_gluings += 1;
                    } else {
                        owner[e] = Some(id);
                    }
                }
            },
            _ => unreachable!(),
        }
        if events.get(i+1).map_or(true, |next| next.0 != value) {
            let b1 = cells[1].checked_add(b0).and_then(|n| n.checked_add(b2))
                .and_then(|n| n.checked_sub(cells[0])).and_then(|n| n.checked_sub(cells[2]))
                .ok_or_else(|| defect("inconsistent Euler-Poincare dimensions"))?;
            levels.push(BettiLevel { threshold: value, cells, betti: [b0,b1,b2] });
        }
    }
    Ok(LowerStarBettiCurve { levels, cell_events: events.len(), primal_merges, dual_gluings })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{build_quotient_mesh, MeshSpec, compute_lower_star_persistence};
    use crate::homology::rank_mod2;

    // Independent dense matrix ranks at every level. Construct boundary
    // matrices afresh, from edge endpoints and face incidences, rather
    // than reusing either disjoint-set or persistence reduction state.
    fn rank_oracle(mesh: &HalfEdgeComplex, field: &[f64], at: f64) -> ([usize;3], [usize;3]) {
        let v: Vec<_> = mesh.vertices.iter().filter(|v| field[v.id] <= at).map(|v| v.id).collect();
        let e: Vec<_> = mesh.edges.iter().filter(|e| field[e.v0] <= at && field[e.v1] <= at).collect();
        let f: Vec<_> = mesh.faces.iter().filter(|f| f.vertices.iter().all(|&v| field[v] <= at)).collect();
        let mut d1 = vec![vec![0u8; e.len()]; v.len()];
        for (j, ed) in e.iter().enumerate() {
            d1[v.iter().position(|&i| i==ed.v0).unwrap()][j] ^= 1;
            d1[v.iter().position(|&i| i==ed.v1).unwrap()][j] ^= 1;
        }
        let mut d2 = vec![vec![0u8; f.len()]; e.len()];
        for (j, face) in f.iter().enumerate() {
            for &h in &face.half_edges {
                let id = mesh.half_edges[h].edge;
                d2[e.iter().position(|ed| ed.id == id).unwrap()][j] ^= 1;
            }
        }
        let r1 = rank_mod2(&d1);
        let r2 = rank_mod2(&d2);
        ([v.len(), e.len(), f.len()], [v.len()-r1, e.len()-r1-r2, f.len()-r2])
    }

    #[test]
    fn quotient_betti_sweep_matches_dense_ranks_and_barcode_at_every_level() {
        let mut checked = 0;
        for (ns, nt) in [(3,6),(4,8)] {
            for spec in [MeshSpec::mobius(1.0,3.0,ns,nt),
                         MeshSpec::annulus(1.0,3.0,ns,nt),
                         MeshSpec::double_cover(1.0,3.0,ns,nt),
                         MeshSpec::klein(1.0,3.0,ns,nt)] {
                for alternate in [false,true] {
                    let mut spec = spec;
                    spec.alternating_diagonals = alternate;
                    let mesh = build_quotient_mesh(spec).unwrap();
                    for pattern in 0..3 {
                        let values: Vec<f64> = mesh.vertices.iter().map(|v| match pattern {
                            0 => 0.0,
                            1 => ((v.id * 7 + v.id / 3) % 5) as f64 - 2.0,
                            _ => ((v.id * 13 + v.id / 5) % 7) as f64,
                        }).collect();
                        let curve = compute_lower_star_betti_curve(&mesh, &values).unwrap();
                        let bars = compute_lower_star_persistence(&mesh, &values).unwrap();
                        for level in &curve.levels {
                            let (cells,betti) = rank_oracle(&mesh,&values,level.threshold);
                            assert_eq!((level.cells,level.betti),(cells,betti));
                            for dim in 0..2 {
                                let alive = bars.pairs.iter().filter(|p| p.dimension==dim &&
                                    p.birth<=level.threshold &&
                                    p.death.map_or(true,|d|level.threshold<d)).count();
                                assert_eq!(alive, betti[dim]);
                            }
                            checked += 1;
                        }
                        let end = curve.levels.last().unwrap();
                        assert_eq!(end.betti[0],1);
                        assert_eq!(end.betti[2],usize::from(spec.kind==crosscap_types::SurfaceKind::KleinBottle));
                        assert_eq!(curve.cell_events, mesh.vertices.len()+mesh.edges.len()+mesh.faces.len());
                        assert_eq!(curve.primal_merges, mesh.vertices.len()-1);
                        assert_eq!(curve.dual_gluings,mesh.edges.iter().filter(|e|!e.is_boundary).count());
                    }
                }
            }
        }
        assert!(checked >= 180, "only {checked} independent levels");
        println!("quotient Betti sweep: {checked} independent rank and barcode levels");
    }

    #[test]
    fn quotient_betti_curve_rejects_bad_field_and_inconsistent_incidence() {
        let mut mesh = build_quotient_mesh(MeshSpec::mobius(1.0,3.0,3,6)).unwrap();
        let values = vec![0.0; mesh.vertices.len()];
        assert!(compute_lower_star_betti_curve(&mesh,&values[..1]).is_err());
        let mut bad = values.clone();
        bad[0] = f64::NAN;
        assert!(compute_lower_star_betti_curve(&mesh,&bad).is_err());
        mesh.faces[0].vertices.swap(0,1);
        assert!(compute_lower_star_betti_curve(&mesh,&values).is_err());
    }
}
