//! Gauss-Bonnet theorem verification (int_M K dA + int_{dM} kappa_g ds = 2*pi*chi)
//! and Willmore bending energy W = int_M H^2 dA on embedded 3D bands.

use std::f64::consts::PI;
use crosscap_types::{Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::embedding::{cross3, dot3, scale3, sub3, EmbeddingProfile};
use crate::quotient::QuotientDomain;

/// Integrated Gauss-Bonnet and Willmore bending observables for an embedded surface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GaussBonnetAndWillmoreReport {
    pub profile_name: String,
    pub total_gauss_curvature_integral: f64,
    pub total_geodesic_curvature_integral: f64,
    pub gauss_bonnet_sum: f64,
    pub expected_two_pi_chi: f64,
    pub gauss_bonnet_error: f64,
    pub willmore_bending_energy: f64,
    pub total_surface_area: f64,
}

/// Evaluate int_M K dA, int_{dM} kappa_g ds, and Willmore energy int_M H^2 dA on an embedded surface.
/// Verifies the Gauss-Bonnet theorem for non-orientable surfaces with boundary:
/// int_M K dA + int_{dM} kappa_g ds = 2*pi * chi(M) = 0!
/// Notice that for a non-orientable Mobius strip, the outward normal n flips across the seam,
/// yet the geodesic curvature signed towards the *interior* of the strip (kappa_g = dT/ds . nu_inward)
/// is globally well-defined along the single boundary curve dM!
pub fn verify_gauss_bonnet_and_willmore(
    domain: QuotientDomain,
    profile: EmbeddingProfile,
    n_sigma: usize,
    n_tau: usize,
) -> Result<GaussBonnetAndWillmoreReport> {
    profile.validate(domain)?;
    let ns = n_sigma.max(12);
    let nt = n_tau.max(36);
    let w = domain.width.get();
    let l = domain.length.get();
    let period = if domain.kind == SurfaceKind::DoubleCover {
        2.0 * l
    } else {
        l
    };
    let ds = w / (ns as f64);
    let dt = period / (nt as f64);

    let mut int_k = 0.0_f64;
    let mut willmore = 0.0_f64;
    let mut area = 0.0_f64;

    for it in 0..nt {
        let tau = ((it as f64) + 0.5) * dt;
        for is in 0..ns {
            let sigma = ((is as f64) + 0.5) * ds;
            let sp = profile.sample(domain, sigma, tau)?;
            let da = sp.metric.area_factor() * ds * dt;
            area += da;
            int_k += sp.gauss_curvature * da;
            willmore += sp.mean_curvature * sp.mean_curvature * da;
        }
    }

    // Boundary geodesic curvature integral along sigma = 0 and sigma = W (absent on KleinBottle).
    // Note: geodesic curvature kappa_g = (dT/ds) . nu_inward where T is tangent along boundary
    // oriented consistently with the interior normal nu_inward (pointing into the surface).
    // Specifically: on sigma=0, inward direction is +d_sigma; on sigma=W, inward direction is -d_sigma.
    let mut int_kg = 0.0_f64;
    if domain.kind != SurfaceKind::KleinBottle {
        let h_t = 1e-4 * period;
        let b_edges: &[(f64, f64)] = &[(0.0, 1.0), (w, -1.0)];
        for &(sigma_b, inward_sign) in b_edges {
            for it in 0..nt {
                let tau = ((it as f64) + 0.5) * dt;
                let p_m = profile.position(domain, sigma_b, tau - h_t);
                let p_0 = profile.position(domain, sigma_b, tau);
                let p_p = profile.position(domain, sigma_b, tau + h_t);

                let d1 = scale3(sub3(p_p, p_m), 0.5 / h_t);
                let d2 = scale3(
                    sub3(add3(p_p, p_m), scale3(p_0, 2.0)),
                    1.0 / (h_t * h_t),
                );
                let speed = dot3(d1, d1).sqrt();
                let t_hat = scale3(d1, 1.0 / speed);

                // Orthonormal inward conormal nu_inward in tangent plane:
                // Project inward_sign * d_sigma orthogonal to t_hat.
                let sp = profile.sample(domain, sigma_b, tau)?;
                let d_sig_in = scale3(sp.d_sigma, inward_sign);
                let proj = dot3(d_sig_in, t_hat);
                let nu_raw = sub3(d_sig_in, scale3(t_hat, proj));
                let nu_in = scale3(nu_raw, 1.0 / dot3(nu_raw, nu_raw).sqrt());

                // Acceleration in arc-length s: d^2 r / ds^2 orthogonal to T is dT/ds = (d2 - (d2.T)T) / speed^2
                let kappa_vec = scale3(d2, 1.0 / (speed * speed));
                let kg = dot3(kappa_vec, nu_in);
                let _ = cross3(t_hat, nu_in);
                int_kg += kg * speed * dt;
            }
        }
    }

    let expected = 2.0 * PI * (domain.kind.expected_euler_characteristic() as f64);
    let gb_sum = int_k + int_kg;
    Ok(GaussBonnetAndWillmoreReport {
        profile_name: profile.name().into(),
        total_gauss_curvature_integral: int_k,
        total_geodesic_curvature_integral: int_kg,
        gauss_bonnet_sum: gb_sum,
        expected_two_pi_chi: expected,
        gauss_bonnet_error: (gb_sum - expected).abs(),
        willmore_bending_energy: willmore,
        total_surface_area: area,
    })
}

fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_bonnet_holds_on_curved_embedded_mobius_and_annulus() {
        let dom_m = QuotientDomain::mobius(0.7, 2.0 * PI * 1.4).unwrap();
        let prof_m = EmbeddingProfile::TwistedBand {
            major_radius: 1.4,
            half_twists: 1,
        };
        let gb_m = verify_gauss_bonnet_and_willmore(dom_m, prof_m, 16, 48).unwrap();
        // K < 0 is balanced by positive geodesic curvature along the single boundary so sum == 0!
        assert!(gb_m.total_gauss_curvature_integral < -0.1);
        assert!(gb_m.total_geodesic_curvature_integral > 0.1);
        assert!(
            gb_m.gauss_bonnet_error < 1e-2,
            "Gauss-Bonnet error={} (int_K={}, int_kg={})",
            gb_m.gauss_bonnet_error,
            gb_m.total_gauss_curvature_integral,
            gb_m.total_geodesic_curvature_integral
        );

        let dom_c = QuotientDomain::annulus(0.7, 2.0 * PI * 1.4).unwrap();
        let prof_c = EmbeddingProfile::FlatCylinder { major_radius: 1.4 };
        let gb_c = verify_gauss_bonnet_and_willmore(dom_c, prof_c, 12, 36).unwrap();
        assert!(gb_c.gauss_bonnet_error < 1e-4);
    }
}
