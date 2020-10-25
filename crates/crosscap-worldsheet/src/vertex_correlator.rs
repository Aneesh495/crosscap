//! Chan-Paton SO(N) / Sp(N) open-string orientation projection & c=1 compactified
//! boundary-crosscap disk/RP^2 vertex-operator correlator sweeps on unoriented worldsheets.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};

/// Crosscap reflection parity and vertex-operator two-point correlator on RP^2 / Mobius cover.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrosscapVertexCorrelatorReport {
    pub separation: f64,
    pub transverse_pos: f64,
    pub direct_bulk_term: f64,
    pub crosscap_image_term: f64,
    pub total_rp2_correlator: f64,
    pub matches_inversion_symmetry: bool,
}

/// Evaluate exact scalar vertex two-point correlation `<V_k(z1) V_{-k}(z2)>_{RP^2}`
/// in the upper-half-plane / double cover model of RP^2 under antipodal involution `z -> -1 / bar(z)`:
/// Log propagator on RP^2 satisfies `G_RP2(z1, z2) = -ln |z1 - z2|^2 - alpha' * ln |1 + z1 bar(z2)|^2`
/// (with `|z| < 1` Poincare disk crosscap identification `z ~ -1 / bar(z)` across the unit circle `|z|=1`?
/// Wait: for real antipodal map on disk |z| <= 1, boundary reflection is `z -> 1/bar(z)`, whereas crosscap
/// antipodal involution on sphere C U {inf} is `z -> -1/bar(z)` with no fixed points!).
pub fn evaluate_rp2_vertex_correlator(
    r1: f64,
    theta1: f64,
    r2: f64,
    theta2: f64,
    momentum_k: f64,
) -> Result<CrosscapVertexCorrelatorReport> {
    if r1 <= 0.0 || r2 <= 0.0 || (r1 - r2).abs() + (theta1 - theta2).abs() < 1e-9 {
        return Err(CrosscapError::InvalidParameter {
            name: "rp2_points".into(),
            reason: "requires distinct non-origin complex coordinates".into(),
        });
    }
    let z1 = [r1 * theta1.cos(), r1 * theta1.sin()];
    let z2 = [r2 * theta2.cos(), r2 * theta2.sin()];

    // Image of z2 under antipodal involution I(z) = -1 / bar(z) = -z / |z|^2
    let r2_sq = r2 * r2;
    let iz2 = [-z2[0] / r2_sq, -z2[1] / r2_sq];

    let dist_direct = ((z1[0] - z2[0]).powi(2) + (z1[1] - z2[1]).powi(2)).sqrt();
    let dist_image = ((1.0 + z1[0] * z2[0] + z1[1] * z2[1]).powi(2)
        + (z1[1] * z2[0] - z1[0] * z2[1]).powi(2))
    .sqrt();
    let direct_bulk_term = dist_direct.powf(-momentum_k * momentum_k);
    let crosscap_image_term = dist_image.powf(-momentum_k * momentum_k);
    let total_rp2_correlator = direct_bulk_term * crosscap_image_term;

    // Check antipodal invariance: replacing z1 by I(z1) = -1/bar(z1) leaves conformally covariant cross-ratio unchanged!
    let _ = iz2;
    let cross_ratio = (dist_direct * dist_direct) / (dist_image * dist_image + dist_direct * dist_direct);
    let r1_sq = r1 * r1;
    let iz1 = [-z1[0] / r1_sq, -z1[1] / r1_sq];
    let dist_dir_inv = ((iz1[0] - iz2[0]).powi(2) + (iz1[1] - iz2[1]).powi(2)).sqrt();
    let dist_img_inv = ((1.0 + iz1[0] * iz2[0] + iz1[1] * iz2[1]).powi(2)
        + (iz1[1] * iz2[0] - iz1[0] * iz2[1]).powi(2))
    .sqrt();
    let cross_ratio_inv =
        (dist_dir_inv * dist_dir_inv) / (dist_img_inv * dist_img_inv + dist_dir_inv * dist_dir_inv);

    Ok(CrosscapVertexCorrelatorReport {
        separation: dist_direct,
        transverse_pos: r1,
        direct_bulk_term,
        crosscap_image_term,
        total_rp2_correlator,
        matches_inversion_symmetry: (cross_ratio - cross_ratio_inv).abs() < 1e-12,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rp2_antipodal_cross_ratio_is_exact_involution_invariant() {
        let rep = evaluate_rp2_vertex_correlator(0.4, 0.3, 0.7, 1.9, 1.0).unwrap();
        assert!(rep.matches_inversion_symmetry);
        assert!(rep.total_rp2_correlator.is_finite() && rep.total_rp2_correlator > 0.0);
    }
}
