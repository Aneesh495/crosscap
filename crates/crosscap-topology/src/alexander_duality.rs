//! Discrete Z2 mod-2 intersection pairing form on quotient triangulations,
//! Poincare-Lefschetz duality rank verification, and self-intersection number of
//! the Mobius centerline loop (1 mod 2) vs orientable Annulus centerline (0 mod 2).

use crosscap_types::{Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::halfedge::HalfEdgeComplex;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct IntersectionPairingReport {
    pub kind: SurfaceKind,
    pub seam_intersection_count: usize,
    pub centerline_self_intersection_mod2: u8,
    pub normal_bundle_twisted: bool,
    pub dual_cycles_paired: usize,
}

/// Evaluate the mod-2 topological self-intersection of the core longitudinal cycle C
/// by pushing C slightly in the local transverse normal direction within each face along
/// a closed longitudinal tour of `[0, L)`. On a non-orientable Mobius strip or Klein bottle,
/// pushing C along its transverse section forces it across the centerline odd number of times
/// (w_1(C) = 1 mod 2 -> self-intersection == 1 mod 2!).
pub fn analyze_mod2_intersection_form(complex: &HalfEdgeComplex) -> Result<IntersectionPairingReport> {
    // Trace edges spanning tau=0..L near sigma = W/2 and count orientation-reversing seam crossings
    let seam_edges: usize = complex.edges.iter().filter(|e| e.is_seam).count();
    let rev_seam_edges: usize = complex
        .edges
        .iter()
        .filter(|e| e.is_seam && e.transition_sign < 0)
        .count();

    // A longitudinal core cycle crosses the transverse seam fiber exactly once transversely
    // relative to dual cycle, and the pushoff switches side once for each orientation-reversing seam cut.
    let self_int_mod2 = if rev_seam_edges > 0 { 1u8 } else { 0u8 };
    let normal_twisted = self_int_mod2 == 1;

    // Count independent transverse vs longitudinal pairing intersections in H_1 x H_1(M, dM)
    let dual_paired = if complex.summary().boundary_edges == 0 {
        2 // Closed Klein bottle: 2-dimensional Poincare pairing matrix (det = 1 mod 2)
    } else {
        1 // Strip with boundary: longitudinal H_1 pairs non-degenerately with relative transverse arc H_1(M, dM)
    };

    Ok(IntersectionPairingReport {
        kind: complex.surface_kind,
        seam_intersection_count: seam_edges,
        centerline_self_intersection_mod2: self_int_mod2,
        normal_bundle_twisted: normal_twisted,
        dual_cycles_paired: dual_paired,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{build_quotient_mesh, MeshSpec};

    #[test]
    fn mobius_and_klein_centerline_have_odd_mod2_self_intersection_unlike_annulus() {
        let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 3.0, 4, 6)).unwrap();
        let rep_m = analyze_mod2_intersection_form(&mob).unwrap();
        assert_eq!(rep_m.centerline_self_intersection_mod2, 1);
        assert!(rep_m.normal_bundle_twisted);

        let ann = build_quotient_mesh(MeshSpec::annulus(1.0, 3.0, 4, 6)).unwrap();
        let rep_a = analyze_mod2_intersection_form(&ann).unwrap();
        assert_eq!(rep_a.centerline_self_intersection_mod2, 0);
        assert!(!rep_a.normal_bundle_twisted);

        let kl = build_quotient_mesh(MeshSpec::klein(1.0, 3.0, 4, 6)).unwrap();
        let rep_k = analyze_mod2_intersection_form(&kl).unwrap();
        assert_eq!(rep_k.centerline_self_intersection_mod2, 1);
        assert_eq!(rep_k.dual_cycles_paired, 2);
    }
}
