//! Geodesic deviation (Jacobi equation `D''(s) + K(s) D(s) = 0`) and ray caustic spreading
//! along flat quotient vs negatively curved embedded Mobius centerlines!
//!
//! On the flat strip / developable cylinder (`K = 0`), nearby rays separate strictly linearly `D(s) = s`.
//! On the negatively curved ruled classical Mobius band (`K < 0`), geodesics exponentially defocus
//! (`D(s) ~ sinh(sqrt(|K|) s) / sqrt(|K|) > s`) with zero interior focal conjugate points!

use crosscap_types::{Length, Result, SeamOrientation, SurfaceKind, Width};
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::quotient::QuotientDomain;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JacobiDeviationPoint {
    pub tau: f64,
    pub arc_length: f64,
    pub gauss_curvature: f64,
    pub jacobi_separation: f64,
    pub flat_linear_reference: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RayCausticsReport {
    pub profile_name: String,
    pub final_jacobi_separation: f64,
    pub final_flat_linear_separation: f64,
    pub defocusing_amplification_ratio: f64,
    pub conjugate_point_count: usize,
    pub samples: Vec<JacobiDeviationPoint>,
}

/// Integrate the scalar orthogonal Jacobi deviation ODE `d^2 J / ds^2 + K(s) J = 0`
/// along centerline `sigma = W/2` for `tau in [0, total_tau]` using 4th-order RK4,
/// starting from initial fan spread `(J(0) = 0, J'(0) = 1)`.
pub fn integrate_centerline_jacobi_deviation(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    profile: EmbeddingProfile,
    num_loops: usize,
    n_steps: usize,
) -> Result<RayCausticsReport> {
    let seam = match kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let domain = QuotientDomain::new(kind, Width::new(width)?, Length::new(length)?, seam, 0.0)?;
    profile.validate(domain)?;

    let total_tau = (num_loops as f64) * length;
    let dtau = total_tau / (n_steps as f64);
    let sigma_c = 0.5 * width;

    let mut s_arc = 0.0_f64;
    let mut j_val = 0.0_f64;
    let mut j_prime = 1.0_f64;
    let mut conjugates = 0usize;
    let mut samples = Vec::with_capacity(n_steps + 1);

    let k_at = |t: f64| -> Result<(f64, f64)> {
        let dom = domain.canonicalize(sigma_c, t)?;
        let sp = profile.sample(domain, dom.sigma, dom.tau)?;
        Ok((sp.gauss_curvature, sp.metric.g_tt.sqrt()))
    };

    for step in 0..=n_steps {
        let tau = (step as f64) * dtau;
        let (k_cur, speed) = k_at(tau)?;
        samples.push(JacobiDeviationPoint {
            tau,
            arc_length: s_arc,
            gauss_curvature: k_cur,
            jacobi_separation: j_val,
            flat_linear_reference: s_arc,
        });
        if step == n_steps {
            break;
        }
        let ds = speed * dtau;
        let (k_mid, _) = k_at(tau + 0.5 * dtau)?;
        let (k_end, _) = k_at(tau + dtau)?;

        // RK4 for J' = V, V' = -K * J
        let k1_j = j_prime;
        let k1_v = -k_cur * j_val;

        let j2 = j_val + 0.5 * ds * k1_j;
        let v2 = j_prime + 0.5 * ds * k1_v;
        let k2_j = v2;
        let k2_v = -k_mid * j2;

        let j3 = j_val + 0.5 * ds * k2_j;
        let v3 = j_prime + 0.5 * ds * k2_v;
        let k3_j = v3;
        let k3_v = -k_mid * j3;

        let j4 = j_val + ds * k3_j;
        let v4 = j_prime + ds * k3_v;
        let k4_j = v4;
        let k4_v = -k_end * j4;

        let prev_j = j_val;
        j_val += (ds / 6.0) * (k1_j + 2.0 * k2_j + 2.0 * k3_j + k4_j);
        j_prime += (ds / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v);
        if prev_j > 0.0 && j_val <= 0.0 {
            conjugates += 1;
        }
        s_arc += ds;
    }

    let flat_ref = s_arc.max(1e-12);
    Ok(RayCausticsReport {
        profile_name: profile.name().to_string(),
        final_jacobi_separation: j_val,
        final_flat_linear_separation: flat_ref,
        defocusing_amplification_ratio: j_val / flat_ref,
        conjugate_point_count: conjugates,
        samples,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn negatively_curved_mobius_defocuses_geodesic_rays_without_conjugate_points() {
        let flat = integrate_centerline_jacobi_deviation(
            SurfaceKind::Annulus,
            0.8,
            2.0 * PI * 1.4,
            EmbeddingProfile::FlatCylinder { major_radius: 1.4 },
            1,
            96,
        )
        .unwrap();
        assert!((flat.defocusing_amplification_ratio - 1.0).abs() < 1e-6);
        assert_eq!(flat.conjugate_point_count, 0);

        let mob = integrate_centerline_jacobi_deviation(
            SurfaceKind::Mobius,
            0.8,
            2.0 * PI * 1.4,
            EmbeddingProfile::TwistedBand {
                major_radius: 1.4,
                half_twists: 1,
            },
            1,
            96,
        )
        .unwrap();
        // K < 0 => hyperbolic spreading J(s) > s STRICTLY and zero caustics!
        assert_eq!(mob.conjugate_point_count, 0);
        assert!(mob.defocusing_amplification_ratio > 1.2);
    }
}
