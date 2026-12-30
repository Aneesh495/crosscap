//! Sublevel-set persistent homology (0D and 1D barcodes over F2) on discrete
//! quotient complexes filtered by eigenmode scalar height or distance to boundary.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::halfedge::HalfEdgeComplex;

/// Single topological persistence feature `(dimension, birth, death)` (`death = None` for infinite class).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PersistencePair {
    pub dimension: usize,
    pub birth: f64,
    pub death: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PersistenceBarcodeReport {
    pub pairs: Vec<PersistencePair>,
    pub infinite_betti_0: usize,
    pub infinite_betti_1: usize,
    pub num_finite_pairs: usize,
}

/// Simplex item sorted by filtration value, then dimension, then canonical id.
#[derive(Clone)]
struct FiltSimplex {
    dim: usize,
    val: f64,
    boundary: Vec<usize>,
}

/// Compute 0D and 1D persistent homology over Z_2 for an arbitrary scalar filtration `f(v)`
/// assigned to the vertices of `complex` using the lower-star filtration and elder/leftmost column reduction.
pub fn compute_lower_star_persistence(
    complex: &HalfEdgeComplex,
    vertex_values: &[f64],
) -> Result<PersistenceBarcodeReport> {
    compute_with_boundary_visits(complex, vertex_values).map(|(report, _)| report)
}

// Separate measured incidence work from the public barcode format.
fn compute_with_boundary_visits(
    complex: &HalfEdgeComplex,
    vertex_values: &[f64],
) -> Result<(PersistenceBarcodeReport, usize)> {
    let nv = complex.vertices.len();
    if vertex_values.len() != nv || vertex_values.iter().any(|v| !v.is_finite()) {
        return Err(CrosscapError::InvalidParameter {
            name: "vertex_values".into(),
            reason: "length must match complex vertices with finite values".into(),
        });
    }

    // Collect ordered simplices (0, 1, 2) with exact lower-star max vertex value
    #[derive(Clone)]
    struct RawCell {
        dim: usize,
        val: f64,
        key: usize,
        raw_bdry: Vec<usize>,
    }

    let mut cells: Vec<RawCell> = Vec::new();
    for v in &complex.vertices {
        cells.push(RawCell {
            dim: 0,
            val: vertex_values[v.id],
            key: v.id,
            raw_bdry: Vec::new(),
        });
    }
    let edge_offset = nv;
    for e in &complex.edges {
        let val = vertex_values[e.v0].max(vertex_values[e.v1]);
        cells.push(RawCell {
            dim: 1,
            val,
            key: edge_offset + e.id,
            raw_bdry: vec![e.v0, e.v1],
        });
    }
    let face_offset = edge_offset + complex.edges.len();
    let mut face_boundary_visits = 0usize;
    for f in &complex.faces {
        let val = vertex_values[f.vertices[0]]
            .max(vertex_values[f.vertices[1]])
            .max(vertex_values[f.vertices[2]]);
        // Face records already contain the three exact boundary incidences.
        // Avoid searching the entire edge array by endpoint for each face.
        let mut raw_bdry = Vec::with_capacity(3);
        for &hid in &f.half_edges {
            let he = complex.half_edges.get(hid).ok_or_else(||
                CrosscapError::TopologicalDefect("missing face half-edge".into()))?;
            let u = he.origin;
            let v = he.target;
            let e = complex.edges.get(he.edge).ok_or_else(||
                CrosscapError::TopologicalDefect("missing face boundary edge".into()))?;
            face_boundary_visits += 1;
            if he.face != Some(f.id) || u == v || !f.vertices.contains(&u) || !f.vertices.contains(&v) ||
                !((e.v0==u && e.v1==v) || (e.v0==v && e.v1==u)) || raw_bdry.contains(&(edge_offset + e.id)) {
                return Err(CrosscapError::TopologicalDefect("inconsistent face boundary edge".into()));
            }
            raw_bdry.push(edge_offset + e.id);
        }
        cells.push(RawCell {
            dim: 2,
            val,
            key: face_offset + f.id,
            raw_bdry,
        });
    }

    // Sort lexicographically by (val, dim, key)
    cells.sort_by(|a, b| {
        a.val
            .partial_cmp(&b.val)
            .unwrap()
            .then_with(|| a.dim.cmp(&b.dim))
            .then_with(|| a.key.cmp(&b.key))
    });

    let total = cells.len();
    let mut key_to_filt_idx = vec![0usize; total];
    for (idx, cell) in cells.iter().enumerate() {
        key_to_filt_idx[cell.key] = idx;
    }

    let simplices: Vec<FiltSimplex> = cells
        .iter()
        .map(|c| {
            let mut b: Vec<usize> = c.raw_bdry.iter().map(|&k| key_to_filt_idx[k]).collect();
            b.sort_unstable();
            b.dedup();
            FiltSimplex {
                dim: c.dim,
                val: c.val,
                boundary: b,
            }
        })
        .collect();

    // Standard F2 matrix column reduction
    let mut pivot_owner: Vec<Option<usize>> = vec![None; total];
    let mut paired = vec![false; total];
    let mut pairs = Vec::new();
    let mut columns: Vec<Vec<usize>> = simplices.iter().map(|s| s.boundary.clone()).collect();

    for j in 0..total {
        while let Some(&low) = columns[j].last() {
            if let Some(prev_col) = pivot_owner[low] {
                // Symmetric difference over F2 sorted vectors
                let mut merged = Vec::with_capacity(columns[j].len() + columns[prev_col].len());
                let (mut a, mut b) = (0usize, 0usize);
                let col_j = &columns[j];
                let col_p = &columns[prev_col];
                while a < col_j.len() && b < col_p.len() {
                    if col_j[a] < col_p[b] {
                        merged.push(col_j[a]);
                        a += 1;
                    } else if col_p[b] < col_j[a] {
                        merged.push(col_p[b]);
                        b += 1;
                    } else {
                        a += 1;
                        b += 1;
                    }
                }
                while a < col_j.len() {
                    merged.push(col_j[a]);
                    a += 1;
                }
                while b < col_p.len() {
                    merged.push(col_p[b]);
                    b += 1;
                }
                columns[j] = merged;
            } else {
                pivot_owner[low] = Some(j);
                paired[low] = true;
                paired[j] = true;
                let birth_dim = simplices[low].dim;
                if birth_dim <= 1 && simplices[j].val > simplices[low].val {
                    pairs.push(PersistencePair {
                        dimension: birth_dim,
                        birth: simplices[low].val,
                        death: Some(simplices[j].val),
                    });
                }
                break;
            }
        }
    }

    let mut inf_b0 = 0usize;
    let mut inf_b1 = 0usize;
    for (i, s) in simplices.iter().enumerate() {
        if !paired[i] && s.dim <= 1 {
            if s.dim == 0 {
                inf_b0 += 1;
            } else {
                inf_b1 += 1;
            }
            pairs.push(PersistencePair {
                dimension: s.dim,
                birth: s.val,
                death: None,
            });
        }
    }
    let finite_count = pairs.iter().filter(|p| p.death.is_some()).count();

    Ok((PersistenceBarcodeReport {
        pairs,
        infinite_betti_0: inf_b0,
        infinite_betti_1: inf_b1,
        num_finite_pairs: finite_count,
    }, face_boundary_visits))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{build_quotient_mesh, MeshSpec};


    #[test]
    fn indexed_face_boundaries_match_literal_search_and_independent_betti_curve() {
        use crate::compute_lower_star_betti_curve;
        let mut direct_total = 0;
        let mut scan_total = 0;
        let mut level_total = 0;
        for spec in [
            MeshSpec::mobius(1.0,3.0,4,8),
            MeshSpec::annulus(1.0,3.0,4,8),
            MeshSpec::double_cover(1.0,3.0,4,16),
            MeshSpec::klein(1.0,3.0,4,8),
            MeshSpec::mobius(1.0,3.0,16,32),
        ] {
            let mut spec = spec;
            spec.flip_odd_column_gauge = true;
            spec.alternating_diagonals = true;
            let mesh = build_quotient_mesh(spec).unwrap();
            let field: Vec<f64> = mesh.vertices.iter().map(|v| ((v.id*7+v.id/3)%5) as f64).collect();
            let (report, direct) = compute_with_boundary_visits(&mesh,&field).unwrap();
            assert_eq!(direct,3*mesh.faces.len());
            assert_eq!(report,compute_lower_star_persistence(&mesh,&field).unwrap());
            let mut scans = 0;
            for f in &mesh.faces {
                for k in 0..3 {
                    let u=f.vertices[k];
                    let v=f.vertices[(k+1)%3];
                    let literal=mesh.edges.iter().find(|e| { scans+=1;
                        (e.v0==u && e.v1==v) || (e.v0==v && e.v1==u)
                    }).unwrap();
                    assert_eq!(literal.id,mesh.half_edges[f.half_edges[k]].edge);
                }
            }
            let curve=compute_lower_star_betti_curve(&mesh,&field).unwrap();
            for level in curve.levels {
                for dim in 0..2 {
                    let live=report.pairs.iter().filter(|p| p.dimension==dim &&
                        p.birth<=level.threshold &&
                        p.death.map_or(true,|d|level.threshold<d)).count();
                    assert_eq!(live,level.betti[dim]);
                }
                level_total+=1;
            }
            assert!(scans>direct*10);
            direct_total+=direct;
            scan_total+=scans;
        }
        assert_eq!(level_total,25);
        println!("native face incidence visits: literal scan {scan_total}, indexed {direct_total}; {level_total} independent Betti levels");
    }

    #[test]
    fn lower_star_preserves_distinct_tiny_lifetime_bars_under_scaling() {
        let mesh = build_quotient_mesh(MeshSpec::mobius(1.0, 3.0, 4, 8)).unwrap();
        let nonadjacent = (1..mesh.vertices.len())
            .find(|&v| {
                !mesh.edges.iter().any(|e| {
                    (e.v0 == 0 && e.v1 == v) || (e.v1 == 0 && e.v0 == v)
                })
            })
            .unwrap();
        let mut field = vec![1.0; mesh.vertices.len()];
        field[0] = 0.0;
        field[nonadjacent] = 0.0;
        let ordinary = compute_lower_star_persistence(&mesh, &field).unwrap();
        assert!(ordinary.pairs.iter().any(|p| {
            p.dimension == 0 && p.birth == 0.0 && p.death == Some(1.0)
        }));
        let scaled: Vec<_> = field.iter().map(|v| v * 1e-15).collect();
        let tiny = compute_lower_star_persistence(&mesh, &scaled).unwrap();
        let expected: Vec<_> = ordinary.pairs.iter().map(|p| PersistencePair {
            dimension: p.dimension,
            birth: p.birth * 1e-15,
            death: p.death.map(|d| d * 1e-15),
        }).collect();
        assert_eq!(tiny.pairs, expected);
        assert_eq!(tiny.num_finite_pairs, ordinary.num_finite_pairs);
        assert_eq!(tiny.infinite_betti_0, ordinary.infinite_betti_0);
        assert_eq!(tiny.infinite_betti_1, ordinary.infinite_betti_1);
    }

    #[test]
    fn lower_star_persistence_recovers_exact_infinite_betti_bars_on_mobius_and_klein() {
        let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 3.0, 4, 8)).unwrap();
        let f_mob: Vec<f64> = mob
            .vertices
            .iter()
            .map(|v| (v.sigma - 0.5).abs() + 0.15 * (v.tau).sin().abs())
            .collect();
        let rep_m = compute_lower_star_persistence(&mob, &f_mob).unwrap();
        assert_eq!(rep_m.infinite_betti_0, 1);
        assert_eq!(rep_m.infinite_betti_1, 1);

        let kl = build_quotient_mesh(MeshSpec::klein(1.0, 3.0, 4, 8)).unwrap();
        let f_kl: Vec<f64> = kl
            .vertices
            .iter()
            .map(|v| (std::f64::consts::TAU * v.tau / 3.0).cos() + 0.3 * (std::f64::consts::TAU * v.sigma).sin())
            .collect();
        let rep_k = compute_lower_star_persistence(&kl, &f_kl).unwrap();
        assert_eq!(rep_k.infinite_betti_0, 1);
        assert_eq!(rep_k.infinite_betti_1, 2);
    }
}
