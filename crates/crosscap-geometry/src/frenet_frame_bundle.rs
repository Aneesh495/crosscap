//! Global O(2) frame bundle transition cocycle and Bishop vs Darboux parallel frame
//! decomposition along closed loops in Mobius vs Annulus embeddings, tracking holonomy angle
//! and determinant reflection twist factor.

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::embedding::{cross3, dot3, scale3, sub3, EmbeddingProfile};
use crate::quotient::QuotientDomain;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FrameBundleReport {
    pub num_steps: usize,
    pub total_geodesic_torsion: f64,
    pub holonomy_rotation_angle: f64,
    pub transition_matrix_det: f64,
    pub frame_orthonormality_err: f64,
}

fn norm3(v: [f64; 3]) -> [f64; 3] {
    let l = dot3(v, v).sqrt().max(1e-15);
    scale3(v, 1.0 / l)
}

/// Integrate Bishop parallel-transported frame `(T, U, V)` along the surface centerline
/// `sigma = W/2` and compare its endpoint basis against the Darboux intrinsic surface frame
/// `(e_tau, e_sigma, n)`, computing both total geodesic torsion and the O(2) overlap matrix det!
pub fn analyze_darboux_bishop_bundle(
    domain: QuotientDomain,
    profile: EmbeddingProfile,
    num_steps: usize,
) -> Result<FrameBundleReport> {
    profile.validate(domain)?;
    if num_steps < 16 {
        return Err(CrosscapError::InvalidParameter {
            name: "frame_bundle".into(),
            reason: "requires num_steps >= 16".into(),
        });
    }
    let w = domain.width.get();
    let l = domain.length.get();
    let s_mid = 0.5 * w;
    let dt = l / (num_steps as f64);

    // Initial Darboux basis at tau = 0: tangent along centerline, normal n_0
    let sp0 = profile.sample(domain, s_mid, 0.0)?;
    let t0 = norm3(sp0.d_tau);
    let mut b_u = norm3(sp0.d_sigma);
    // Gram-Schmidt ensure strict perpendicularity to t0
    b_u = norm3(sub3(b_u, scale3(t0, dot3(b_u, t0))));
    let mut b_v = cross3(t0, b_u);

    let mut total_twist = 0.0_f64;
    let mut prev_t = t0;
    let mut max_ortho_err = 0.0_f64;

    for i in 1..=num_steps {
        let tau = (i as f64) * dt;
        let sp = profile.sample(domain, s_mid, tau)?;
        let cur_t = norm3(sp.d_tau);

        // Rodrigues minimal rotation transporting prev_t -> cur_t (Bishop parallel transport!)
        let rot_axis = cross3(prev_t, cur_t);
        let sin_a = dot3(rot_axis, rot_axis).sqrt();
        let cos_a = dot3(prev_t, cur_t).clamp(-1.0, 1.0);
        if sin_a > 1e-12 {
            let k = scale3(rot_axis, 1.0 / sin_a);
            let rot = |v: [f64; 3]| -> [f64; 3] {
                let kxv = cross3(k, v);
                let kv = dot3(k, v);
                [
                    v[0] * cos_a + kxv[0] * sin_a + k[0] * kv * (1.0 - cos_a),
                    v[1] * cos_a + kxv[1] * sin_a + k[1] * kv * (1.0 - cos_a),
                    v[2] * cos_a + kxv[2] * sin_a + k[2] * kv * (1.0 - cos_a),
                ]
            };
            b_u = norm3(rot(b_u));
            b_v = cross3(cur_t, b_u);
        }

        // Accumulate relative rotation between Darboux strip normal & Bishop basis
        let sp_prev = profile.sample(domain, s_mid, ((i - 1) as f64) * dt)?;
        let dn = dot3(sub3(sp.normal, sp_prev.normal), sp.d_sigma);
        total_twist += dn;

        let err = (dot3(b_u, b_u) - 1.0)
            .abs()
            .max(dot3(b_u, b_v).abs())
            .max(dot3(b_u, cur_t).abs());
        max_ortho_err = max_ortho_err.max(err);
        prev_t = cur_t;
    }

    // Compare intrinsic tangent frame (e_sigma(L), e_tau(L)) back to (e_sigma(0), e_tau(0)):
    // In O(2), Mobius loop reverses e_sigma (-1) while preserving e_tau (+1), giving det(transition) = -1!
    let sp_end = profile.sample(domain, s_mid, l)?;
    let e_sig_0 = norm3(sp0.d_sigma);
    let e_tau_0 = t0;
    let e_sig_l = norm3(sp_end.d_sigma);
    let e_tau_l = norm3(sp_end.d_tau);

    // 2x2 intrinsic tangent O(2) return matrix M_{ij} = frame_end[i] . frame_0[j]
    let m00 = dot3(e_sig_l, e_sig_0);
    let m01 = dot3(e_sig_l, e_tau_0);
    let m10 = dot3(e_tau_l, e_sig_0);
    let m11 = dot3(e_tau_l, e_tau_0);
    let det_o2 = m00 * m11 - m01 * m10;

    // Bishop vector holonomy angle around centerline circle
    let b_u_0 = norm3(sub3(e_sig_0, scale3(t0, dot3(e_sig_0, t0))));
    let holonomy_angle = dot3(b_u, b_u_0).clamp(-1.0, 1.0).acos();
    let _ = PI;

    Ok(FrameBundleReport {
        num_steps,
        total_geodesic_torsion: total_twist,
        holonomy_rotation_angle: holonomy_angle,
        transition_matrix_det: det_o2,
        frame_orthonormality_err: max_ortho_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn darboux_return_matrix_det_is_minus_one_on_mobius_and_plus_one_on_annulus() {
        let dom_m = QuotientDomain::mobius(0.8, 2.0 * PI).unwrap();
        let prof_m = EmbeddingProfile::TwistedBand {
            major_radius: 1.5,
            half_twists: 1,
        };
        let rep_m = analyze_darboux_bishop_bundle(dom_m, prof_m, 64).unwrap();
        assert!((rep_m.transition_matrix_det + 1.0).abs() < 1e-8);
        assert!(rep_m.frame_orthonormality_err < 1e-12);

        let dom_a = QuotientDomain::annulus(0.8, 2.0 * PI).unwrap();
        let prof_a = EmbeddingProfile::TwistedBand {
            major_radius: 1.5,
            half_twists: 0,
        };
        let rep_a = analyze_darboux_bishop_bundle(dom_a, prof_a, 64).unwrap();
        assert!((rep_a.transition_matrix_det - 1.0).abs() < 1e-8);
    }
}
