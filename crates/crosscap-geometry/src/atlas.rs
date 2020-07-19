//! Two-chart orientation-bundle atlas (U_1, U_2) and explicit transition cocycle
//! g_{12} in {+1, -1} certifying the first Stiefel-Whitney obstruction class.

use crosscap_types::{Result, SeamOrientation};
use serde::{Deserialize, Serialize};
use crate::quotient::QuotientDomain;

/// Local coordinate chart U_i covering an open longitudinal interval of the quotient.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AtlasChart {
    pub chart_id: usize,
    pub tau_start: f64,
    pub tau_end: f64,
    pub width: f64,
}

/// Overlap transition map between U_1 and U_2 with Jacobian determinant sign.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AtlasTransition {
    pub overlap_name: String,
    pub tau_sample: f64,
    pub sigma_sample: f64,
    pub mapped_sigma: f64,
    pub jacobian_det_sign: i32,
}

/// Complete two-chart atlas proving triviality on each open patch and sign flip on one overlap.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OrientationAtlas {
    pub charts: [AtlasChart; 2],
    pub transitions: [AtlasTransition; 2],
    pub cocycle_product: i32,
    pub is_orientable_from_atlas: bool,
}

/// Construct a canonical two-chart atlas on [0, W] x [0, L) with two disjoint overlap regions:
/// - Overlap A (interior, tau ~ 0.5 * L): direct identity map (det = +1)
/// - Overlap B (across seam, tau ~ 0): identity for Annulus (+1), reflection sigma -> W - sigma for Mobius (-1)!
pub fn build_two_chart_atlas(domain: QuotientDomain) -> Result<OrientationAtlas> {
    let w = domain.width.get();
    let l = domain.length.get();
    let c1 = AtlasChart {
        chart_id: 1,
        tau_start: -0.1 * l,
        tau_end: 0.6 * l,
        width: w,
    };
    let c2 = AtlasChart {
        chart_id: 2,
        tau_start: 0.4 * l,
        tau_end: 1.1 * l,
        width: w,
    };
    let sig_sample = 0.25 * w;
    let t_interior = AtlasTransition {
        overlap_name: "interior_overlap".into(),
        tau_sample: 0.5 * l,
        sigma_sample: sig_sample,
        mapped_sigma: sig_sample,
        jacobian_det_sign: 1,
    };
    let (mapped_seam, seam_det) = match domain.seam_orientation {
        SeamOrientation::Preserved => (sig_sample, 1),
        SeamOrientation::Reversed => (w - sig_sample, -1),
    };
    let t_seam = AtlasTransition {
        overlap_name: "seam_overlap".into(),
        tau_sample: 0.0,
        sigma_sample: sig_sample,
        mapped_sigma: mapped_seam,
        jacobian_det_sign: seam_det,
    };
    let cocycle = t_interior.jacobian_det_sign * t_seam.jacobian_det_sign;
    Ok(OrientationAtlas {
        charts: [c1, c2],
        transitions: [t_interior, t_seam],
        cocycle_product: cocycle,
        is_orientable_from_atlas: cocycle > 0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_chart_atlas_cocycle_detects_mobius_vs_annulus() {
        let am = build_two_chart_atlas(QuotientDomain::mobius(1.0, 3.0).unwrap()).unwrap();
        assert_eq!(am.cocycle_product, -1);
        assert!(!am.is_orientable_from_atlas);

        let aa = build_two_chart_atlas(QuotientDomain::annulus(1.0, 3.0).unwrap()).unwrap();
        assert_eq!(aa.cocycle_product, 1);
        assert!(aa.is_orientable_from_atlas);
    }
}
