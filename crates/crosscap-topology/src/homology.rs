//! Orientability certificates with minimal obstruction cycle witnesses,
//! F2 (Z2) homology rank computation, and exact integral Smith Normal Form homology.

use std::collections::VecDeque;
use crosscap_types::Result;
use num_bigint::BigInt;
use serde::{Deserialize, Serialize};
use crate::chains::{assemble_chain_complex, assemble_relative_matrices, SparseBoundaryMatrix};
use crate::halfedge::HalfEdgeComplex;

/// Certificate proving orientability or exhibiting a closed orientation-reversing cycle.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum OrientabilityCertificate {
    Orientable {
        consistent_face_signs: Vec<i8>,
    },
    NonOrientable {
        obstruction_cycle_faces: Vec<usize>,
        obstruction_cycle_edges: Vec<usize>,
        conflict_edge: usize,
    },
}

impl OrientabilityCertificate {
    pub fn is_orientable(&self) -> bool {
        matches!(self, OrientabilityCertificate::Orientable { .. })
    }
}

/// Complete homological and orientability analysis over Z2 and Z.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct HomologyReport {
    pub orientability: OrientabilityCertificate,
    pub euler_characteristic: i64,
    pub boundary_component_count: usize,
    /// Z2 Betti numbers dim H_k(M; Z2) for k = 0, 1, 2.
    pub betti_z2: [usize; 3],
    /// Integral free ranks beta_k(M; Z) for k = 0, 1, 2.
    pub betti_z: [usize; 3],
    /// Torsion invariant factors of H_1(M; Z) (e.g. [2] for Klein bottle).
    pub torsion_h1_z: Vec<String>,
    /// Relative Z2 Betti numbers dim H_k(M, dM; Z2) for k = 0, 1, 2.
    pub relative_betti_z2: [usize; 3],
    /// Relative integral free ranks beta_k(M, dM; Z) for k = 0, 1, 2.
    pub relative_betti_z: [usize; 3],
    /// Relative torsion invariant factors of H_1(M, dM; Z) (e.g. [2] for Mobius!).
    pub relative_torsion_h1_z: Vec<String>,
}

/// Certify orientability by BFS sign propagation across dual face adjacency.
pub fn certify_orientability(complex: &HalfEdgeComplex) -> Result<OrientabilityCertificate> {
    complex.validate()?;
    let n_f = complex.faces.len();
    let mut adj: Vec<Vec<(usize, usize, i8)>> = vec![Vec::new(); n_f];

    for (ei, ed) in complex.edges.iter().enumerate() {
        if ed.is_boundary {
            continue;
        }
        let h0 = &complex.half_edges[ed.he0];
        let h1 = &complex.half_edges[ed.he1.expect("interior edge has twin")];
        let f0 = h0.face.expect("interior halfedge has face");
        let f1 = h1.face.expect("interior halfedge has face");
        // For consistent global boundary cancellation across an interior edge,
        // the two half-edges must traverse the shared edge in opposite directions.
        // If h0.origin == h1.origin, crossing edge ei forces sign flip (-1).
        let rel_sign: i8 = if h0.origin == h1.origin { -1 } else { 1 };
        adj[f0].push((f1, ei, rel_sign));
        adj[f1].push((f0, ei, rel_sign));
    }

    let mut signs: Vec<Option<i8>> = vec![None; n_f];
    let mut parent_face: Vec<Option<usize>> = vec![None; n_f];
    let mut parent_edge: Vec<Option<usize>> = vec![None; n_f];
    let mut queue = VecDeque::new();

    signs[0] = Some(1);
    queue.push_back(0usize);

    while let Some(u) = queue.pop_front() {
        let su = signs[u].unwrap();
        for &(v, edge_id, rel_sign) in &adj[u] {
            let expected_sv = su * rel_sign;
            match signs[v] {
                None => {
                    signs[v] = Some(expected_sv);
                    parent_face[v] = Some(u);
                    parent_edge[v] = Some(edge_id);
                    queue.push_back(v);
                }
                Some(existing_sv) => {
                    if existing_sv != expected_sv {
                        // Reconstruct minimal obstruction loop from LCA of u and v in BFS tree.
                        let (cycle_faces, cycle_edges) =
                            reconstruct_cycle(u, v, edge_id, &parent_face, &parent_edge);
                        return Ok(OrientabilityCertificate::NonOrientable {
                            obstruction_cycle_faces: cycle_faces,
                            obstruction_cycle_edges: cycle_edges,
                            conflict_edge: edge_id,
                        });
                    }
                }
            }
        }
    }

    let consistent_face_signs = signs.into_iter().map(|s| s.unwrap_or(1)).collect();
    Ok(OrientabilityCertificate::Orientable {
        consistent_face_signs,
    })
}

fn reconstruct_cycle(
    u: usize,
    v: usize,
    closing_edge: usize,
    parent_face: &[Option<usize>],
    parent_edge: &[Option<usize>],
) -> (Vec<usize>, Vec<usize>) {
    let mut path_u = Vec::new();
    let mut edges_u = Vec::new();
    let mut cur = u;
    loop {
        path_u.push(cur);
        if let (Some(pf), Some(pe)) = (parent_face[cur], parent_edge[cur]) {
            edges_u.push(pe);
            cur = pf;
        } else {
            break;
        }
    }

    let mut path_v = Vec::new();
    let mut edges_v = Vec::new();
    let mut curv = v;
    loop {
        path_v.push(curv);
        if let (Some(pf), Some(pe)) = (parent_face[curv], parent_edge[curv]) {
            edges_v.push(pe);
            curv = pf;
        } else {
            break;
        }
    }

    // Find lowest common ancestor index from the roots backward.
    let mut iu = path_u.len();
    let mut iv = path_v.len();
    while iu > 0 && iv > 0 && path_u[iu - 1] == path_v[iv - 1] {
        iu -= 1;
        iv -= 1;
    }
    let lca = path_u[iu];
    let mut cycle_faces = Vec::new();
    let mut cycle_edges = Vec::new();
    for k in 0..iu {
        cycle_faces.push(path_u[k]);
        cycle_edges.push(edges_u[k]);
    }
    cycle_faces.push(lca);
    for k in (0..iv).rev() {
        cycle_edges.push(edges_v[k]);
        cycle_faces.push(path_v[k]);
    }
    cycle_edges.push(closing_edge);
    (cycle_faces, cycle_edges)
}

/// Exact Gaussian elimination rank over F2 (Z2).
pub fn rank_mod2(mat: &[Vec<u8>]) -> usize {
    if mat.is_empty() || mat[0].is_empty() {
        return 0;
    }
    let rows = mat.len();
    let cols = mat[0].len();
    let mut a = mat.to_vec();
    let mut r = 0usize;
    for c in 0..cols {
        if r >= rows {
            break;
        }
        let mut piv = None;
        for (i, row) in a.iter().enumerate().skip(r) {
            if row[c] & 1 == 1 {
                piv = Some(i);
                break;
            }
        }
        let Some(p) = piv else {
            continue;
        };
        a.swap(r, p);
        let pivot_row = a[r].clone();
        for (i, row) in a.iter_mut().enumerate() {
            if i != r && (row[c] & 1 == 1) {
                for (dst, &src) in row.iter_mut().zip(pivot_row.iter()) {
                    *dst ^= src;
                }
            }
        }
        r += 1;
    }
    r
}

/// Exact Smith Normal Form diagonal invariant factors (non-zero positive diagonal entries)
/// over Z using `BigInt` arithmetic so intermediate entries never overflow.
pub fn smith_normal_form_diagonal(mat: &SparseBoundaryMatrix) -> Vec<BigInt> {
    if mat.rows == 0 || mat.cols == 0 {
        return Vec::new();
    }
    let m = mat.rows;
    let n = mat.cols;
    let mut a: Vec<Vec<BigInt>> = vec![vec![BigInt::from(0); n]; m];
    for &(r, c, v) in &mat.entries {
        a[r][c] += BigInt::from(v);
    }

    let mut diag = Vec::new();
    let mut k = 0usize;
    while k < m && k < n {
        // Find smallest nonzero entry in submatrix [k..m, k..n] by absolute value.
        let mut best: Option<(usize, usize, BigInt)> = None;
        for (i, row) in a.iter().enumerate().skip(k) {
            for (j, val) in row.iter().enumerate().skip(k) {
                if val.sign() != num_bigint::Sign::NoSign {
                    let abs_v = abs_bigint(val);
                    let take = match &best {
                        None => true,
                        Some((_, _, b_abs)) => abs_v < *b_abs,
                    };
                    if take {
                        best = Some((i, j, abs_v));
                    }
                }
            }
        }
        let Some((bi, bj, _)) = best else {
            break;
        };
        a.swap(k, bi);
        if bj != k {
            for row in &mut a {
                row.swap(k, bj);
            }
        }
        if a[k][k].sign() == num_bigint::Sign::Minus {
            for val in &mut a[k] {
                *val = -val.clone();
            }
        }

        // Eliminate row k and col k repeatedly until all off-diagonal entries in row/col k vanish.
        loop {
            let mut changed = false;
            // Column elimination
            for i in (k + 1)..m {
                if a[i][k].sign() != num_bigint::Sign::NoSign {
                    let q = &a[i][k] / &a[k][k];
                    if q.sign() != num_bigint::Sign::NoSign {
                        for j in k..n {
                            let sub = &q * &a[k][j];
                            a[i][j] -= sub;
                        }
                        changed = true;
                    }
                    if a[i][k].sign() != num_bigint::Sign::NoSign {
                        // Remainder is nonzero and |rem| < |a[k][k]| -> swap rows and restart
                        a.swap(k, i);
                        if a[k][k].sign() == num_bigint::Sign::Minus {
                            for val in &mut a[k] {
                                *val = -val.clone();
                            }
                        }
                        changed = true;
                        break;
                    }
                }
            }
            if changed {
                continue;
            }
            // Row elimination
            for j in (k + 1)..n {
                if a[k][j].sign() != num_bigint::Sign::NoSign {
                    let q = &a[k][j] / &a[k][k];
                    if q.sign() != num_bigint::Sign::NoSign {
                        for row in a.iter_mut().skip(k) {
                            let sub = &q * &row[k];
                            row[j] -= sub;
                        }
                        changed = true;
                    }
                    if a[k][j].sign() != num_bigint::Sign::NoSign {
                        for row in &mut a {
                            row.swap(k, j);
                        }
                        if a[k][k].sign() == num_bigint::Sign::Minus {
                            for val in &mut a[k] {
                                *val = -val.clone();
                            }
                        }
                        changed = true;
                        break;
                    }
                }
            }
            if !changed {
                // Check divisibility condition across submatrix [k+1.., k+1..].
                let piv = &a[k][k];
                let mut non_div = None;
                'outer: for (i, row) in a.iter().enumerate().skip(k + 1) {
                    for (j, val) in row.iter().enumerate().skip(k + 1) {
                        if (val % piv).sign() != num_bigint::Sign::NoSign {
                            non_div = Some((i, j));
                            break 'outer;
                        }
                    }
                }
                if let Some((ni, _nj)) = non_div {
                    let row_ni = a[ni].clone();
                    for (dst, src) in a[k].iter_mut().zip(row_ni.iter()) {
                        *dst += src;
                    }
                    continue;
                }
                break;
            }
        }
        diag.push(a[k][k].clone());
        k += 1;
    }
    diag
}

fn abs_bigint(x: &BigInt) -> BigInt {
    if x.sign() == num_bigint::Sign::Minus {
        -x.clone()
    } else {
        x.clone()
    }
}

/// Compute absolute and relative Z2 and Z homology plus orientability certificate.
pub fn compute_homology(complex: &HalfEdgeComplex) -> Result<HomologyReport> {
    let orientability = certify_orientability(complex)?;
    let chains = assemble_chain_complex(complex)?;
    let n_v = complex.vertices.len();
    let n_e = complex.edges.len();
    let n_f = complex.faces.len();

    // Absolute Z2 homology
    let r1_z2 = rank_mod2(&chains.d1.to_dense_mod2());
    let r2_z2 = rank_mod2(&chains.d2.to_dense_mod2());
    let betti_z2 = [n_v - r1_z2, n_e - r1_z2 - r2_z2, n_f - r2_z2];

    // Absolute Z homology via Smith Normal Form
    let snf1 = smith_normal_form_diagonal(&chains.d1);
    let snf2 = smith_normal_form_diagonal(&chains.d2);
    let r1_z = snf1.len();
    let r2_z = snf2.len();
    let betti_z = [n_v - r1_z, n_e - r1_z - r2_z, n_f - r2_z];
    let one = BigInt::from(1);
    let torsion_h1_z: Vec<String> = snf2
        .iter()
        .filter(|d| *d > &one)
        .map(|d| d.to_string())
        .collect();

    // Relative homology (M, dM)
    let (d1_rel, d2_rel) = assemble_relative_matrices(complex);
    let n_iv = d1_rel.rows;
    let n_ie = d1_rel.cols;
    let r1_rel_z2 = rank_mod2(&d1_rel.to_dense_mod2());
    let r2_rel_z2 = rank_mod2(&d2_rel.to_dense_mod2());
    let relative_betti_z2 = [
        n_iv - r1_rel_z2,
        n_ie - r1_rel_z2 - r2_rel_z2,
        n_f - r2_rel_z2,
    ];

    let snf1_rel = smith_normal_form_diagonal(&d1_rel);
    let snf2_rel = smith_normal_form_diagonal(&d2_rel);
    let r1_rel_z = snf1_rel.len();
    let r2_rel_z = snf2_rel.len();
    let relative_betti_z = [
        n_iv - r1_rel_z,
        n_ie - r1_rel_z - r2_rel_z,
        n_f - r2_rel_z,
    ];
    let relative_torsion_h1_z: Vec<String> = snf2_rel
        .iter()
        .filter(|d| *d > &one)
        .map(|d| d.to_string())
        .collect();

    Ok(HomologyReport {
        orientability,
        euler_characteristic: complex.summary().euler_characteristic,
        boundary_component_count: chains.boundary_cycles.len(),
        betti_z2,
        betti_z,
        torsion_h1_z,
        relative_betti_z2,
        relative_betti_z,
        relative_torsion_h1_z,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{
        build_quotient_mesh, build_untwisted_seam_faulty_mobius, MeshSpec,
    };

    #[test]
    fn mobius_annulus_klein_homology_and_orientability_match_exact_theorems() {
        // Mobius: non-orientable, 1 boundary, H_* = (Z, Z, 0), H_*(M, dM; Z) = (0, Z2, 0), H_2(M, dM; Z2) = Z2!
        let m = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 3, 5)).unwrap();
        let hm = compute_homology(&m).unwrap();
        assert!(!hm.orientability.is_orientable());
        assert_eq!(hm.boundary_component_count, 1);
        assert_eq!(hm.betti_z2, [1, 1, 0]);
        assert_eq!(hm.betti_z, [1, 1, 0]);
        assert!(hm.torsion_h1_z.is_empty());
        assert_eq!(hm.relative_betti_z2, [0, 1, 1]);
        assert_eq!(hm.relative_betti_z, [0, 0, 0]);
        assert_eq!(hm.relative_torsion_h1_z, vec!["2".to_string()]);

        // Annulus: orientable, 2 boundaries, H_*(A, dA; Z) = (0, Z, Z)
        let a = build_quotient_mesh(MeshSpec::annulus(1.0, 2.5, 3, 5)).unwrap();
        let ha = compute_homology(&a).unwrap();
        assert!(ha.orientability.is_orientable());
        assert_eq!(ha.boundary_component_count, 2);
        assert_eq!(ha.betti_z2, [1, 1, 0]);
        assert_eq!(ha.betti_z, [1, 1, 0]);
        assert_eq!(ha.relative_betti_z, [0, 1, 1]);
        assert!(ha.relative_torsion_h1_z.is_empty());

        // Klein bottle: non-orientable, 0 boundaries, H_1(K; Z) = Z + Z2, H_2(K; Z2) = Z2
        let k = build_quotient_mesh(MeshSpec::klein(1.0, 2.5, 3, 5)).unwrap();
        let hk = compute_homology(&k).unwrap();
        assert!(!hk.orientability.is_orientable());
        assert_eq!(hk.boundary_component_count, 0);
        assert_eq!(hk.betti_z2, [1, 2, 1]);
        assert_eq!(hk.betti_z, [1, 1, 0]);
        assert_eq!(hk.torsion_h1_z, vec!["2".to_string()]);
    }

    #[test]
    fn seam_shift_and_gauge_flip_preserve_all_homological_invariants() {
        let mut spec = MeshSpec::mobius(1.0, 3.0, 3, 6);
        let h0 = compute_homology(&build_quotient_mesh(spec).unwrap()).unwrap();
        spec.seam_tau = 1.4;
        spec.alternating_diagonals = true;
        spec.flip_odd_column_gauge = true;
        let h1 = compute_homology(&build_quotient_mesh(spec).unwrap()).unwrap();
        assert_eq!(h0.orientability.is_orientable(), h1.orientability.is_orientable());
        assert_eq!(h0.boundary_component_count, h1.boundary_component_count);
        assert_eq!(h0.betti_z2, h1.betti_z2);
        assert_eq!(h0.betti_z, h1.betti_z);
        assert_eq!(h0.relative_torsion_h1_z, h1.relative_torsion_h1_z);
    }

    #[test]
    fn faulty_untwisted_mobius_is_detected_as_orientable_two_boundary_defect() {
        let faulty = build_untwisted_seam_faulty_mobius(MeshSpec::mobius(1.0, 2.5, 3, 5)).unwrap();
        let h = compute_homology(&faulty).unwrap();
        assert!(h.orientability.is_orientable());
        assert_eq!(h.boundary_component_count, 2);
    }
}

/// Coefficient-field rank of an abstract Smith diagonal certificate.
/// Unimodular transformations preserve rank after reduction modulo a prime.
/// This is not a new homology computation, and does not assert that the
/// supplied factors belong to any particular surface.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SmithFieldRankProfile {
    pub integral_rank: usize,
    pub field_rank: usize,
    pub kernel_dimension: usize,
    pub vanished_factors: Vec<usize>,
}

/// The positive nonzero Smith factors must form a divisibility chain.
/// Fixed small primes are enough for the mathematical diagnostic.
pub fn smith_field_rank_profile(rows: usize, cols: usize, diagonal: &[BigInt], prime: u8)
    -> Option<SmithFieldRankProfile> {
    if !matches!(prime, 2 | 3 | 5) || diagonal.len() > rows.min(cols) ||
        diagonal.iter().any(|x| x.sign() != num_bigint::Sign::Plus) {
        return None;
    }
    let zero = BigInt::from(0);
    if diagonal.windows(2).any(|w| &w[1] % &w[0] != zero) { return None; }
    let p = BigInt::from(prime);
    let vanished: Vec<_> = diagonal.iter().enumerate().filter_map(|(i,d)|
        (d % &p == zero).then_some(i)).collect();
    let field_rank = diagonal.len() - vanished.len();
    Some(SmithFieldRankProfile {
        integral_rank: diagonal.len(), field_rank,
        kernel_dimension: cols-field_rank, vanished_factors: vanished,
    })
}

#[cfg(test)]
mod smith_field_rank_tests {
    use super::*;

    #[test]
    fn smith_rank_loss_matches_direct_finite_kernel_after_unimodular_changes() {
        for a in 1..=8_i32 {
            for b in 1..=8_i32 {
                for c in 1..=8_i32 {
                    if b%a != 0 || c%b != 0 { continue; }
                    let d = [BigInt::from(a),BigInt::from(b),BigInt::from(c)];
                    // Row 1 += row 0; column 2 -= column 1.
                    let matrix = [[a,0,0],[a,b,-b],[0,0,c]];
                    for p in [2_i32,3,5] {
                        let report = smith_field_rank_profile(3,3,&d,p as u8).unwrap();
                        let mut kernel = 0_u32;
                        for x in 0..p { for y in 0..p { for z in 0..p {
                            let v = [x,y,z];
                            if matrix.iter().all(|row| {
                                row.iter().zip(v).map(|(a,b)| a*b).sum::<i32>().rem_euclid(p) == 0
                            }) { kernel += 1; }
                        }}}
                        assert_eq!(kernel, (p as u32).pow(report.kernel_dimension as u32));
                        assert_eq!(report.field_rank + report.vanished_factors.len(), 3);
                        if p == 2 {
                            let dense: Vec<Vec<u8>> = matrix.iter().map(|r| r.iter().map(|x| x.rem_euclid(2) as u8).collect()).collect();
                            assert_eq!(rank_mod2(&dense), report.field_rank);
                        }
                    }
                }
            }
        }
        let factors = [BigInt::from(1),BigInt::from(2),BigInt::from(6)];
        let report = smith_field_rank_profile(4,5,&factors,2).unwrap();
        assert_eq!((report.integral_rank,report.field_rank,report.kernel_dimension),(3,1,4));
        assert_eq!(report.vanished_factors,vec![1,2]);
        assert!(smith_field_rank_profile(2,2,&[BigInt::from(2),BigInt::from(3)],2).is_none());
        assert!(smith_field_rank_profile(3,3,&factors,4).is_none());
    }
}
