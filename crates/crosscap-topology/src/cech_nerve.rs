//! Good-cover Cech nerve simplicial complex builder and Leray Nerve Theorem verifier:
//! partitions quotient manifolds into contractible open rectangles covering [0, L) across
//! the twisted Mobius seam and checks that H_*(Nerve(U)) agrees with H_*(M) over Z and Z_2.

use crosscap_types::{CrosscapError, Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::chains::SparseBoundaryMatrix;
use crate::homology::smith_normal_form_diagonal;

/// Abstract simplicial 2-complex storing 0-simplices, 1-simplices, and 2-simplices.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SimplicialNerve {
    pub num_covers: usize,
    pub edges: Vec<[usize; 2]>,
    pub triangles: Vec<[usize; 3]>,
    pub euler_characteristic: i64,
    pub betti_z2: [usize; 3],
    pub betti_z: [usize; 3],
    pub torsion_h1: Vec<String>,
}

#[cfg(test)]
fn rank_f2(rows: &mut [Vec<u8>], cols: usize) -> usize {
    let m = rows.len();
    let mut r = 0usize;
    for c in 0..cols {
        if r >= m {
            break;
        }
        let mut piv = None;
        for i in r..m {
            if rows[i][c] & 1 == 1 {
                piv = Some(i);
                break;
            }
        }
        if let Some(p) = piv {
            rows.swap(r, p);
            for i in (r + 1)..m {
                if rows[i][c] & 1 == 1 {
                    for j in c..cols {
                        rows[i][j] ^= rows[r][j];
                    }
                }
            }
            r += 1;
        }
    }
    r
}

// Sparse F2 elimination by maximum occupied row. Column support is parity,
// so duplicate odd entries cancel, even coefficients have no effect, and each
// independent pivot increases rank exactly once. This avoids allocating the
// entire dense mod-2 matrix; integral Smith form remains a separate computation.
fn rank_sparse_f2(matrix: &SparseBoundaryMatrix) -> usize {
    use std::collections::BTreeSet;

    let mut columns = vec![BTreeSet::new(); matrix.cols];
    for &(r, c, value) in &matrix.entries {
        if value.rem_euclid(2) == 1 && !columns[c].insert(r) {
            columns[c].remove(&r);
        }
    }

    let mut basis: Vec<Option<BTreeSet<usize>>> = vec![None; matrix.rows];
    let mut rank = 0;
    for mut column in columns {
        while let Some(pivot) = column.iter().next_back().copied() {
            if let Some(previous) = &basis[pivot] {
                for &row in previous {
                    if !column.insert(row) {
                        column.remove(&row);
                    }
                }
            } else {
                basis[pivot] = Some(column);
                rank += 1;
                break;
            }
        }
    }
    rank
}

/// Construct a good cover Cech nerve matching the cyclic/Mobius/Klein topology and compute
/// exact Z and Z2 homology of the nerve complex to verify Leray's Nerve Theorem.
/// For a ring (Mobius or Annulus), `k >= 3` overlapping rectangle strips along tau give a
/// circular 1D nerve (`k` vertices, `k` edges -> circle S^1 with chi=0, b0=1, b1=1).
/// For a Klein bottle, a `m x n` grid of `m >= 3, n >= 3` good-cover rectangles forms a
/// triangulated Klein nerve with `m*n` vertices, `3*m*n` edges, `2*m*n` triangles, H1=Z + Z/2!
pub fn build_cech_good_cover_nerve(
    kind: SurfaceKind,
    n_sigma_covers: usize,
    n_tau_covers: usize,
) -> Result<SimplicialNerve> {
    if n_tau_covers < 3 || n_sigma_covers < 1 {
        return Err(CrosscapError::InvalidParameter {
            name: "cech_cover".into(),
            reason: "requires n_tau_covers >= 3 and n_sigma_covers >= 1".into(),
        });
    }
    if kind == SurfaceKind::KleinBottle && n_sigma_covers < 3 {
        return Err(CrosscapError::InvalidParameter {
            name: "cech_cover".into(),
            reason: "KleinBottle good cover requires n_sigma_covers >= 3".into(),
        });
    }

    let mut num_verts = n_tau_covers;
    let mut edge_set = std::collections::BTreeSet::<[usize; 2]>::new();
    let mut tri_set = std::collections::BTreeSet::<[usize; 3]>::new();

    if matches!(kind, SurfaceKind::Mobius | SurfaceKind::Annulus | SurfaceKind::DoubleCover) {
        // Transverse dimension covered by 1 strip [0, W] is convex/contractible; cover along tau with k>=3 strips
        for c in 0..n_tau_covers {
            let a = c;
            let b = (c + 1) % n_tau_covers;
            let e = if a < b { [a, b] } else { [b, a] };
            edge_set.insert(e);
        }
    } else {
        // KleinBottle: (n_sigma x n_tau) torus/Klein patch decomposition with non-empty triple intersections
        num_verts = n_sigma_covers * n_tau_covers;
        let vid = |r: usize, c: usize| -> usize {
            let cw = c.rem_euclid(n_tau_covers);
            let rw = if c >= n_tau_covers {
                (n_sigma_covers - 1 - r.rem_euclid(n_sigma_covers)) % n_sigma_covers
            } else {
                r.rem_euclid(n_sigma_covers)
            };
            rw * n_tau_covers + cw
        };
        let mut add_tri = |a: usize, b: usize, c: usize| {
            let mut v = [a, b, c];
            v.sort_unstable();
            if v[0] != v[1] && v[1] != v[2] {
                edge_set.insert([v[0], v[1]]);
                edge_set.insert([v[1], v[2]]);
                edge_set.insert([v[0], v[2]]);
                tri_set.insert(v);
            }
        };
        for c in 0..n_tau_covers {
            for r in 0..n_sigma_covers {
                let v00 = vid(r, c);
                let v10 = vid(r, c + 1);
                let v01 = vid(r + 1, c);
                let v11 = vid(r + 1, c + 1);
                add_tri(v00, v10, v11);
                add_tri(v00, v11, v01);
            }
        }
    }

    let edges: Vec<[usize; 2]> = edge_set.into_iter().collect();
    let triangles: Vec<[usize; 3]> = tri_set.into_iter().collect();
    let ne = edges.len();
    let nf = triangles.len();
    let chi = (num_verts as i64) - (ne as i64) + (nf as i64);

    // Build boundary matrices d1 (nv x ne) and d2 (ne x nf)
    let mut edge_map = std::collections::HashMap::<[usize; 2], usize>::new();
    for (idx, &e) in edges.iter().enumerate() {
        edge_map.insert(e, idx);
    }

    let mut d1_entries = Vec::new();
    for (ei, &[u, v]) in edges.iter().enumerate() {
        d1_entries.push((u, ei, -1));
        d1_entries.push((v, ei, 1));
    }

    let mut d2_entries = Vec::new();
    for (fi, &[a, b, c]) in triangles.iter().enumerate() {
        // Canonical boundary d[a, b, c] = [b, c] - [a, c] + [a, b]
        let e_ab = edge_map[&[a, b]];
        let e_ac = edge_map[&[a, c]];
        let e_bc = edge_map[&[b, c]];
        d2_entries.push((e_ab, fi, 1));
        d2_entries.push((e_ac, fi, -1));
        d2_entries.push((e_bc, fi, 1));
    }

    let d1_sp = SparseBoundaryMatrix {
        rows: num_verts,
        cols: ne,
        entries: d1_entries,
    };
    let d2_sp = SparseBoundaryMatrix {
        rows: ne,
        cols: nf,
        entries: d2_entries,
    };
    let r1_f2 = rank_sparse_f2(&d1_sp);
    let r2_f2 = rank_sparse_f2(&d2_sp);
    let b0_z2 = num_verts - r1_f2;
    let b1_z2 = (ne - r1_f2) - r2_f2;
    let b2_z2 = nf - r2_f2;

    let snf1 = smith_normal_form_diagonal(&d1_sp);
    let snf2 = smith_normal_form_diagonal(&d2_sp);
    let r1_z = snf1.len();
    let r2_z = snf2.len();
    let b0_z = num_verts - r1_z;
    let b1_z = (ne - r1_z) - r2_z;
    let b2_z = nf - r2_z;
    let torsion_h1: Vec<String> = snf2
        .into_iter()
        .filter(|d| d > &1i64.into())
        .map(|d| format!("Z/{d}Z"))
        .collect();

    Ok(SimplicialNerve {
        num_covers: num_verts,
        edges,
        triangles,
        euler_characteristic: chi,
        betti_z2: [b0_z2, b1_z2, b2_z2],
        betti_z: [b0_z, b1_z, b2_z],
        torsion_h1,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn leray_nerve_theorem_holds_for_mobius_and_klein_good_covers() {
        let mob_nerve = build_cech_good_cover_nerve(SurfaceKind::Mobius, 1, 5).unwrap();
        assert_eq!(mob_nerve.euler_characteristic, 0);
        assert_eq!(mob_nerve.betti_z, [1, 1, 0]);
        assert!(mob_nerve.torsion_h1.is_empty());

        let klein_nerve = build_cech_good_cover_nerve(SurfaceKind::KleinBottle, 4, 4).unwrap();
        assert_eq!(klein_nerve.euler_characteristic, 0);
        assert_eq!(klein_nerve.betti_z2, [1, 2, 1]);
        assert_eq!(klein_nerve.betti_z, [1, 1, 0]);
        assert_eq!(klein_nerve.torsion_h1, vec!["Z/2Z"]);
    }

    #[test]
    fn sparse_nerve_f2_rank_matches_literal_dense_elimination() {
        let mut seed = 98_173u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut dense_cells = 0usize;
        let mut entries_total = 0usize;
        for case in 0..512 {
            let rows = case % 32;
            let cols = case * 7 % 31;
            let mut entries = Vec::new();
            for c in 0..cols {
                for r in 0..rows {
                    if next() % 10 == 0 {
                        entries.push((r, c, (next() % 7) as i64 - 3));
                        if next() % 5 == 0 {
                            entries.push((r, c, (next() % 7) as i64 - 3));
                        }
                    }
                }
            }
            dense_cells += rows * cols;
            entries_total += entries.len();
            let matrix = SparseBoundaryMatrix { rows, cols, entries };
            let mut literal = matrix.to_dense_mod2();
            assert_eq!(rank_sparse_f2(&matrix), rank_f2(&mut literal, cols), "case {case}");
        }
        println!("Native sparse nerve rank: 512 controls, {dense_cells} dense input cells, {entries_total} COO entries");
        for (kind, rows, cols, expected) in [
            (SurfaceKind::Mobius, 1, 11, [1, 1, 0]),
            (SurfaceKind::Annulus, 1, 7, [1, 1, 0]),
            (SurfaceKind::KleinBottle, 3, 3, [1, 2, 1]),
            (SurfaceKind::KleinBottle, 4, 5, [1, 2, 1]),
        ] {
            let actual = build_cech_good_cover_nerve(kind, rows, cols).unwrap();
            assert_eq!(actual.betti_z2, expected);
            assert_eq!(actual.euler_characteristic, 0);
        }
    }
}
