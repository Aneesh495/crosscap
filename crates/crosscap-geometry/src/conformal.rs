//! Quasi-conformal Beltrami distortion of 3D embedded bands and Gauss linking
//! integral between the single Mobius boundary loop and centerline curve.

use std::f64::consts::PI;
use crosscap_types::Result;
use serde::{Deserialize, Serialize};
use crate::embedding::{cross3, dot3, sub3, EmbeddingProfile};
use crate::quotient::QuotientDomain;

/// Conformal / Beltrami distortion summary for an embedded strip vs flat quotient.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConformalDistortionReport {
    pub max_beltrami_modulus: f64,
    pub mean_beltrami_modulus: f64,
    pub max_quasi_conformal_dilatation: f64,
    pub boundary_centerline_linking_number: f64,
}

/// Evaluate the Beltrami coefficient |mu| = |(E - G + 2iF)/(E + G + 2 sqrt(EG-F^2))|
/// measuring departure from conformality of the 3D embedding in (sigma, tau) coordinates,
/// plus the Gauss linking integral Lk(boundary, centerline).
pub fn analyze_conformal_and_linking(
    domain: QuotientDomain,
    profile: EmbeddingProfile,
    n_sigma: usize,
    n_tau: usize,
) -> Result<ConformalDistortionReport> {
    profile.validate(domain)?;
    let w = domain.width.get();
    let l = domain.length.get();
    let ns = n_sigma.max(6);
    let nt = n_tau.max(16);

    let mut max_mu = 0.0_f64;
    let mut sum_mu = 0.0_f64;
    let mut count = 0usize;

    for it in 0..nt {
        let tau = ((it as f64) + 0.5) * l / (nt as f64);
        for is in 0..ns {
            let sigma = ((is as f64) + 0.5) * w / (ns as f64);
            let sp = profile.sample(domain, sigma, tau)?;
            let e = sp.metric.g_ss;
            let f = sp.metric.g_st;
            let g = sp.metric.g_tt;
            let root = (e * g - f * f).max(0.0).sqrt();
            let num = (e - g).hypot(2.0 * f);
            let den = (e + g + 2.0 * root).max(1e-12);
            let mu = num / den;
            max_mu = max_mu.max(mu);
            sum_mu += mu;
            count += 1;
        }
    }
    let max_dil = (1.0 + max_mu) / (1.0 - max_mu).max(1e-6);

    // Gauss linking integral between boundary curve (length 2L on Mobius) and centerline (traversed twice)
    let n_curve = 96usize;
    let mut lk = 0.0_f64;
    if !matches!(profile, EmbeddingProfile::IntrinsicFlat) && domain.kind == crosscap_types::SurfaceKind::Mobius {
        let ds_t = (2.0 * l) / (n_curve as f64);
        let b_pts: Vec<[f64; 3]> = (0..n_curve)
            .map(|i| {
                let t = (i as f64) * ds_t;
                let dom = domain.canonicalize(0.0, t).unwrap();
                profile.position(domain, dom.sigma, dom.tau)
            })
            .collect();
        let ds_c = l / (n_curve as f64);
        let c_pts: Vec<[f64; 3]> = (0..n_curve)
            .map(|i| {
                let t = (i as f64) * ds_c;
                let dom = domain.canonicalize(0.5 * w, t).unwrap();
                profile.position(domain, dom.sigma, dom.tau)
            })
            .collect();

        for i in 0..n_curve {
            let i_n = (i + 1) % n_curve;
            let dr1 = sub3(b_pts[i_n], b_pts[i]);
            let r1 = b_pts[i];
            for j in 0..n_curve {
                let j_n = (j + 1) % n_curve;
                let dr2 = sub3(c_pts[j_n], c_pts[j]);
                let r2 = c_pts[j];
                let diff = sub3(r1, r2);
                let dist = dot3(diff, diff).sqrt().max(1e-8);
                let num = dot3(cross3(dr1, dr2), diff);
                lk += num / (dist * dist * dist);
            }
        }
        lk /= 4.0 * PI;
    }

    Ok(ConformalDistortionReport {
        max_beltrami_modulus: max_mu,
        mean_beltrami_modulus: sum_mu / (count as f64),
        max_quasi_conformal_dilatation: max_dil,
        boundary_centerline_linking_number: lk,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn intrinsic_flat_has_zero_beltrami_and_embedded_mobius_has_nonzero_linking() {
        let dom = QuotientDomain::mobius(0.7, 2.0 * PI * 1.4).unwrap();
        let flat = analyze_conformal_and_linking(dom, EmbeddingProfile::IntrinsicFlat, 6, 18).unwrap();
        assert!(flat.max_beltrami_modulus < 1e-9);

        let prof = EmbeddingProfile::TwistedBand {
            major_radius: 1.4,
            half_twists: 1,
        };
        let emb = analyze_conformal_and_linking(dom, prof, 6, 18).unwrap();
        assert!(emb.max_beltrami_modulus > 0.01);
        // Single boundary winds twice around centerline with 1 half-twist => |Lk| ~ 1.0!
        assert!(
            (emb.boundary_centerline_linking_number.abs() - 1.0).abs() < 0.08,
            "Lk={}",
            emb.boundary_centerline_linking_number
        );
    }
}
