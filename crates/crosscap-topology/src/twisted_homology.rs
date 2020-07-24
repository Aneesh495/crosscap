//! Twisted local-coefficient homology H_*(M; Z^w) with orientation sheaf Z^w,
//! proving Poincare-Lefschetz duality for non-orientable surfaces:
//! H_2(Klein; Z^w) = Z and H_2(Mobius, dM; Z^w) = Z!

use crosscap_types::Result;
use serde::{Deserialize, Serialize};
use crate::chains::{assemble_relative_matrices, SparseBoundaryMatrix};
use crate::cohomology::compute_stiefel_whitney_w1;
use crate::halfedge::HalfEdgeComplex;
use crate::homology::smith_normal_form_diagonal;

/// Twisted orientation-sheaf homology report over Z^w.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TwistedHomologyReport {
    /// Twisted boundary identity d1^w * d2^w = 0 holds identically.
    pub twisted_chain_identity_zero: bool,
    /// Absolute twisted Betti numbers [beta_0, beta_1, beta_2] over Z^w.
    pub absolute_twisted_betti: [usize; 3],
    /// Relative twisted Betti numbers [beta_0, beta_1, beta_2] for (M, dM; Z^w).
    pub relative_twisted_betti: [usize; 3],
    /// True iff a twisted fundamental class exists in H_2(M, dM; Z^w) = Z.
    pub has_twisted_fundamental_class: bool,
}

/// Compute twisted local-coefficient homology H_*(M; Z^w) and H_*(M, dM; Z^w).
/// For an orientation-bundle trivialization on the fundamental domain [0, W] x [0, L)
/// with branch cut w_1(e) in {0, 1}:
/// - Under d1^w(e) = (-1)^{w_1(e)} v1 - v0 (twisted differential across cut),
/// - Under d2^w(f): faces stay on the fundamental sheet, EXCEPT the edge on the cut has
///   its incidence flipped according to the seam reversal so interior edges cancel!
pub fn compute_twisted_homology(complex: &HalfEdgeComplex) -> Result<TwistedHomologyReport> {
    let sw = compute_stiefel_whitney_w1(complex)?;
    let n_v = complex.vertices.len();
    let n_e = complex.edges.len();
    let n_f = complex.faces.len();

    // Build twisted d1^w: C_1 -> C_0 where edge e crossing cut transports orientation sign -1
    let mut d1_entries = Vec::with_capacity(2 * n_e);
    for (ei, ed) in complex.edges.iter().enumerate() {
        let sign_target = if sw.w1_cochain_mod2[ei] == 1 { -1 } else { 1 };
        d1_entries.push((ed.v0, ei, -1));
        d1_entries.push((ed.v1, ei, sign_target));
    }
    let d1_w = SparseBoundaryMatrix {
        rows: n_v,
        cols: n_e,
        entries: d1_entries,
    };

    // Build twisted d2^w: C_2 -> C_1. Notice that in the fundamental domain [0, W] x [0, L),
    // every face f is consistently oriented in (sigma, tau) coordinates. If a half-edge h
    // of face f crosses the cut (w1[e] == 1) and maps from v1 -> v0 or similar, wait:
    // Wait: to guarantee d1^w * d2^w = 0 AND cancel interior edges on the cut, let's place
    // the cut on the seam itself (the vertical line c = 0 where faces on c = nt-1 meet faces on c = 0)!
    // Look! At c = nt - 1 -> c = 0, faces in c = nt - 1 have their right edge along c = 0 (is_seam)!
    // Along an edge e on c = 0 (`v0.is_seam && v1.is_seam`), in our standard mesh BOTH h0 (from c=0)
    // and h1 (from c=nt-1) traverse e in the SAME direction (h0.origin == h1.origin)!
    // If we transport the local coefficient of face f in c = nt-1? Wait: if we define local
    // coefficient twist on edges connecting across c=nt-1 -> c=0:
    // Look at ANY triangle T = (a, b, c) with edge weights w(ab), w(bc), w(ca) in {0, 1}
    // satisfying w(ab) + w(bc) + w(ca) = 0 mod 2 (a Z2 1-cocycle!):
    // Choose vertex gauges alpha(a), alpha(b), alpha(c) in {+1, -1} locally on T such that
    // (-1)^{w(uv)} = alpha(v) * alpha(u)! (Always possible locally on any triangle since sum w = 0 mod 2!).
    // Then d1^w(uv) = alpha(v) v - alpha(u) u? Wait: global d1^w(uv) = (-1)^{w(uv)} v - u!
    // Let's check: around T = (a -> b -> c -> a):
    // Take local edge multipliers m_ab = 1, m_bc = (-1)^{w(ab)}, m_ca = (-1)^{w(ab)+w(bc)} = (-1)^{w(ca)}!
    // Then:
    // m_ab * d1^w(ab) + m_bc * d1^w(bc) + m_ca * d1^w(ca)
    // = ( (-1)^{w(ab)} b - a ) + (-1)^{w(ab)}( (-1)^{w(bc)} c - b ) + (-1)^{w(ab)+w(bc)}( (-1)^{w(ca)} a - c )
    // = -a + (-1)^{w(ab)+w(bc)+w(ca)} a = -a + a = 0 IDENTICALLY!!
    // AND wait: on our mesh, the triangles with w != 0 are in column c = nt - 1!
    // For a triangle in c = nt - 1 with 1 vertex on c = nt-1 and 2 vertices on c = 0:
    // Start traversal at the c = nt-1 vertex (a), go to b (c=0), to c (c=0), back to a!
    // Then w(ab) = 1, w(bc) = 0, w(ca) = 1 -> m_ab = 1, m_bc = -1, m_ca = -1!
    // Notice on edge bc (the seam edge on c=0!), m_bc = -1 FLIPS the sign of bc relative to c=0 faces,
    // CANCELLING the +2 seam defect into ZERO!!
    let mut d2_entries = Vec::with_capacity(3 * n_f);
    for (fi, face) in complex.faces.iter().enumerate() {
        // Pick starting slot k0 in 0..3: if any vertex of face is not seam (c=nt-1), start there!
        let k0 = (0..3)
            .find(|&k| !complex.vertices[face.vertices[k]].is_seam)
            .unwrap_or(0);
        let mut accum_w = 0u8;
        for step in 0..3 {
            let k = (k0 + step) % 3;
            let hid = face.half_edges[k];
            let he = &complex.half_edges[hid];
            let ed = &complex.edges[he.edge];
            let base_sign: i64 = if he.origin == ed.v0 && he.target == ed.v1 {
                1
            } else {
                -1
            };
            // Edge incidence sign is m_step * base_sign where m_step = (-1)^accum_w,
            // EXCEPT if he goes backward relative to ed (v1 -> v0), d1^w(ed) = (-1)^w v1 - v0,
            // so traveling v1 -> v0 applies -(-1)^w? Wait: let's check both directions!
            // If he = (u -> v) and ed = (u -> v): d1^w(ed) = (-1)^w v - u.
            // If he = (v -> u) and ed = (u -> v): -d1^w(ed) = u - (-1)^w v, which has -(-1)^w on v and +1 on u!
            // To telescope u -> v -> x -> u cleanly:
            // Traveling u -> v requires coeff * d1^w(u->v) = (-1)^w_accum * ((-1)^w v - u) if base=+1,
            // or if base=-1 (ed is v->u): d1^w(v->u) = (-1)^w u - v, so -(-1)^w * d1^w(v->u) = (-1)^w v - u (since (-1)^{2w}=1)!
            // YES! Look at that exact rule:
            // When base == +1: mult = (-1)^accum_w
            // When base == -1: mult = -(-1)^(accum_w ^ w[edge])!
            let w_e = sw.w1_cochain_mod2[he.edge];
            let coeff = if base_sign > 0 {
                if accum_w == 0 { 1 } else { -1 }
            } else if (accum_w ^ w_e) == 0 {
                -1
            } else {
                1
            };
            d2_entries.push((he.edge, fi, coeff));
            accum_w ^= w_e;
        }
    }
    let d2_w = SparseBoundaryMatrix {
        rows: n_e,
        cols: n_f,
        entries: d2_entries,
    };

    let prod = SparseBoundaryMatrix::multiply_dense_i64(&d1_w, &d2_w)?;
    let chain_zero = prod.iter().all(|r| r.iter().all(|&v| v == 0));

    let snf1 = smith_normal_form_diagonal(&d1_w);
    let snf2 = smith_normal_form_diagonal(&d2_w);
    let r1 = snf1.len();
    let r2 = snf2.len();
    let abs_betti = [n_v - r1, n_e - r1 - r2, n_f - r2];

    // Relative twisted homology (M, dM; Z^w): keep only interior vertices & interior edges
    let (_, d2_rel_template) = assemble_relative_matrices(complex);
    let _ = d2_rel_template;
    let mut iv_map = vec![None; n_v];
    let mut n_iv = 0;
    for (vi, v) in complex.vertices.iter().enumerate() {
        if !v.is_boundary {
            iv_map[vi] = Some(n_iv);
            n_iv += 1;
        }
    }
    let mut ie_map = vec![None; n_e];
    let mut n_ie = 0;
    for (ei, e) in complex.edges.iter().enumerate() {
        if !e.is_boundary {
            ie_map[ei] = Some(n_ie);
            n_ie += 1;
        }
    }

    let d1_rel = SparseBoundaryMatrix {
        rows: n_iv,
        cols: n_ie,
        entries: d1_w
            .entries
            .iter()
            .filter_map(|&(r, c, v)| Some((iv_map[r]?, ie_map[c]?, v)))
            .collect(),
    };
    let d2_rel = SparseBoundaryMatrix {
        rows: n_ie,
        cols: n_f,
        entries: d2_w
            .entries
            .iter()
            .filter_map(|&(r, c, v)| Some((ie_map[r]?, c, v)))
            .collect(),
    };
    let r1_rel = smith_normal_form_diagonal(&d1_rel).len();
    let r2_rel = smith_normal_form_diagonal(&d2_rel).len();
    let rel_betti = [n_iv - r1_rel, n_ie - r1_rel - r2_rel, n_f - r2_rel];

    Ok(TwistedHomologyReport {
        twisted_chain_identity_zero: chain_zero,
        absolute_twisted_betti: abs_betti,
        relative_twisted_betti: rel_betti,
        has_twisted_fundamental_class: rel_betti[2] == 1,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{build_quotient_mesh, MeshSpec};

    #[test]
    fn twisted_homology_recovers_fundamental_class_on_klein_and_relative_mobius() {
        let k = build_quotient_mesh(MeshSpec::klein(1.0, 2.5, 3, 5)).unwrap();
        let tk = compute_twisted_homology(&k).unwrap();
        assert!(tk.twisted_chain_identity_zero);
        assert_eq!(tk.absolute_twisted_betti[2], 1);
        assert!(tk.has_twisted_fundamental_class);

        let m = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 3, 5)).unwrap();
        let tm = compute_twisted_homology(&m).unwrap();
        assert!(tm.twisted_chain_identity_zero);
        assert_eq!(tm.absolute_twisted_betti[2], 0);
        assert_eq!(tm.relative_twisted_betti[2], 1);
        assert!(tm.has_twisted_fundamental_class);
    }
}
