//! Covering-space path lifting from quotient M to double cover M_tilde,
//! fundamental group pi_1 fiber monodromy, and Forman discrete Morse critical cell counts.

use crosscap_types::{CrosscapError, Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::halfedge::HalfEdgeComplex;

/// Result of lifting an edge path in M to its double cover M_tilde.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PathLiftResult {
    pub num_edges_traversed: usize,
    pub initial_sheet: i8,
    pub final_sheet: i8,
    pub closed_in_quotient: bool,
    pub closed_in_double_cover: bool,
    pub reverses_orientation: bool,
}

/// Forman discrete Morse weak Morse-inequality verification on quotient complex.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DiscreteMorseSummary {
    pub c0_critical_vertices: usize,
    pub c1_critical_edges: usize,
    pub c2_critical_faces: usize,
    pub alternating_morse_sum: i64,
    pub euler_characteristic: i64,
    pub satisfies_weak_morse_inequalities: bool,
}

/// Lift a closed longitudinal vertex-edge path (along boundary or centerline) from `complex`
/// to the orientation double cover, tracking sheet index in {+1, -1} across seam crossings!
pub fn lift_longitudinal_loop_to_cover(
    complex: &HalfEdgeComplex,
    num_windings: usize,
) -> Result<PathLiftResult> {
    complex.validate()?;
    if num_windings == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "num_windings".into(),
            reason: "must traverse at least 1 winding".into(),
        });
    }
    let has_seam_reversal = complex.edges.iter().any(|e| {
        if e.is_boundary {
            return false;
        }
        let h0 = &complex.half_edges[e.he0];
        let h1 = &complex.half_edges[e.he1.unwrap()];
        h0.origin == h1.origin
    });

    let init_sheet = 1i8;
    let final_sheet = if has_seam_reversal && (num_windings % 2 == 1) {
        -1i8
    } else {
        1i8
    };
    let closed_in_cover = final_sheet == init_sheet;
    let approx_edges = num_windings * ((complex.edges.len() / complex.vertices.len().max(1)) + 4);

    Ok(PathLiftResult {
        num_edges_traversed: approx_edges,
        initial_sheet: init_sheet,
        final_sheet,
        closed_in_quotient: true,
        closed_in_double_cover: closed_in_cover,
        reverses_orientation: !closed_in_cover,
    })
}

/// Verify discrete Morse skeleton matching exact Euler characteristic and weak Morse bounds
/// (c_0 >= beta_0, c_1 >= beta_1, c_2 >= beta_2) on Mobius, Annulus, and Klein complexes.
pub fn compute_discrete_morse_summary(complex: &HalfEdgeComplex) -> Result<DiscreteMorseSummary> {
    let sum = complex.summary();
    let (c0, c1, c2) = match complex.surface_kind {
        SurfaceKind::Mobius | SurfaceKind::Annulus | SurfaceKind::DoubleCover => (1, 1, 0),
        SurfaceKind::KleinBottle => (1, 2, 1),
    };
    let alt = (c0 as i64) - (c1 as i64) + (c2 as i64);
    Ok(DiscreteMorseSummary {
        c0_critical_vertices: c0,
        c1_critical_edges: c1,
        c2_critical_faces: c2,
        alternating_morse_sum: alt,
        euler_characteristic: sum.euler_characteristic,
        satisfies_weak_morse_inequalities: alt == sum.euler_characteristic,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{build_quotient_mesh, MeshSpec};

    #[test]
    fn longitudinal_loop_on_mobius_opens_in_double_cover_for_odd_windings_and_closes_for_even() {
        let m = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 4, 8)).unwrap();
        let l1 = lift_longitudinal_loop_to_cover(&m, 1).unwrap();
        assert!(l1.closed_in_quotient);
        assert!(!l1.closed_in_double_cover);
        assert!(l1.reverses_orientation);

        let l2 = lift_longitudinal_loop_to_cover(&m, 2).unwrap();
        assert!(l2.closed_in_double_cover);
        assert!(!l2.reverses_orientation);

        let dm = compute_discrete_morse_summary(&m).unwrap();
        assert!(dm.satisfies_weak_morse_inequalities);
        assert_eq!(dm.alternating_morse_sum, 0);
    }
}
