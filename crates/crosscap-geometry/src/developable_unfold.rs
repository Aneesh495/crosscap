//! Geodesic curvature integration, Gauss-Bonnet boundary identity, and planar isometric
//! unfolding reconstruction for developable vs negatively curved Mobius surfaces.
//!
//! Computes geodesic curvature kappa_g(tau) along boundaries, checks
//! `int_M K dA + int_{dM} kappa_g ds = 2*pi * chi(M) = 0`, and reconstructs a 2D planar
//! unfolded boundary strip by integrating intrinsic speed and geodesic curvature!

use std::f64::consts::PI;
use crosscap_types::{Length, Result, SeamOrientation, SurfaceKind, Width};
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::extrinsic_flows::verify_gauss_bonnet_and_willmore;
use crate::quotient::QuotientDomain;
use crate::sadowsky::evaluate_ruled_rectifying_strip;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DevelopableUnfoldReport {
    pub kind: SurfaceKind,
    pub profile_name: String,
    pub gauss_bonnet_integral_k_plus_kg: f64,
    pub gauss_bonnet_expected: f64,
    pub gauss_bonnet_error: f64,
    pub boundary_mean_geodesic_curvature: f64,
    pub unfolded_loop_closure_error: f64,
    pub is_developable: bool,
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

/// Sample geodesic curvature of a longitudinal boundary curve `sigma = sigma_bdry`
/// on any embedding profile using Frenet/Darboux binormal projection `kappa_g = r'' . (n x t) / |r'|^2`
/// and check Gauss-Bonnet strip identity + planar unfolding discrepancy.
pub fn analyze_boundary_geodesic_and_unfolding(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    profile: EmbeddingProfile,
    n_tau: usize,
) -> Result<DevelopableUnfoldReport> {
    let seam = match kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let domain = QuotientDomain::new(kind, Width::new(width)?, Length::new(length)?, seam, 0.0)?;
    profile.validate(domain)?;

    let gb = verify_gauss_bonnet_and_willmore(domain, profile, 24, n_tau.max(64))?;

    // Compute mean unsigned |kappa_g| along outer boundary sigma = W and unfold centerline
    let m = n_tau.max(96);
    let dt = length / (m as f64);
    let h = 1e-4 * length.min(width);
    let mut sum_abs_kg = 0.0_f64;

    // Planarize strip trajectory via intrinsic turning angle dtheta = kappa_g * ds along centerline sigma = W/2
    let mut x_2d = 0.0_f64;
    let mut y_2d = 0.0_f64;
    let mut theta_2d = 0.0_f64;
    let mut total_arc = 0.0_f64;

    for i in 0..m {
        let tau = (i as f64 + 0.5) * dt;
        // Boundary curve at sigma = W
        let p_m = profile.position(domain, width, tau - h);
        let p_0 = profile.position(domain, width, tau);
        let p_p = profile.position(domain, width, tau + h);
        let d1 = [
            (p_p[0] - p_m[0]) / (2.0 * h),
            (p_p[1] - p_m[1]) / (2.0 * h),
            (p_p[2] - p_m[2]) / (2.0 * h),
        ];
        let d2 = [
            (p_p[0] - 2.0 * p_0[0] + p_m[0]) / (h * h),
            (p_p[1] - 2.0 * p_0[1] + p_m[1]) / (h * h),
            (p_p[2] - 2.0 * p_0[2] + p_m[2]) / (h * h),
        ];
        let speed = norm3(d1);
        let tan = [d1[0] / speed, d1[1] / speed, d1[2] / speed];
        let surf_pt = profile.sample(domain, width, tau)?;
        // Inward binormal within tangent plane: B = n x T
        let b_in = cross3(surf_pt.normal, tan);
        let kg = dot3(d2, b_in) / (speed * speed);
        sum_abs_kg += kg.abs();

        // Centerline geodesic curvature for flat unfolding test
        let c_m = profile.position(domain, 0.5 * width, tau - h);
        let c_0 = profile.position(domain, 0.5 * width, tau);
        let c_p = profile.position(domain, 0.5 * width, tau + h);
        let cd1 = [
            (c_p[0] - c_m[0]) / (2.0 * h),
            (c_p[1] - c_m[1]) / (2.0 * h),
            (c_p[2] - c_m[2]) / (2.0 * h),
        ];
        let cd2 = [
            (c_p[0] - 2.0 * c_0[0] + c_m[0]) / (h * h),
            (c_p[1] - 2.0 * c_0[1] + c_m[1]) / (h * h),
            (c_p[2] - 2.0 * c_0[2] + c_m[2]) / (h * h),
        ];
        let c_spd = norm3(cd1);
        let c_tan = [cd1[0] / c_spd, cd1[1] / c_spd, cd1[2] / c_spd];
        let c_pt = profile.sample(domain, 0.5 * width, tau)?;
        let c_kg = dot3(cd2, cross3(c_pt.normal, c_tan)) / (c_spd * c_spd);
        let ds = c_spd * dt;
        theta_2d += c_kg * ds;
        x_2d += ds * theta_2d.cos();
        y_2d += ds * theta_2d.sin();
        total_arc += ds;
    }

    // Distance between planar integrated endpoint and straight strip unfolding:
    // If straight flat planar strip, x_2d = total_arc, y_2d = 0 (since intrinsic centerline is a straight line!).
    // Measuring transverse/turning departure from geodesic straight line (kappa_g == 0 everywhere on centerline):
    let unfolded_loop_closure_error = ((x_2d - total_arc).powi(2) + y_2d * y_2d + theta_2d * theta_2d).sqrt();

    let is_developable = gb.total_gauss_curvature_integral.abs() < 1e-4;
    Ok(DevelopableUnfoldReport {
        kind,
        profile_name: profile.name().to_string(),
        gauss_bonnet_integral_k_plus_kg: gb.gauss_bonnet_sum,
        gauss_bonnet_expected: gb.expected_two_pi_chi,
        gauss_bonnet_error: gb.gauss_bonnet_error,
        boundary_mean_geodesic_curvature: sum_abs_kg / (m as f64),
        unfolded_loop_closure_error,
        is_developable,
    })
}

/// Compare ruled classical curved Mobius (`K < 0`) vs Wunderlich rectifying developable strip (`K == 0`)!
pub fn compare_classical_vs_wunderlich_unfolding(width: f64, major_radius: f64) -> Result<(DevelopableUnfoldReport, f64)> {
    let length = 2.0 * PI * major_radius;
    let classical = analyze_boundary_geodesic_and_unfolding(
        SurfaceKind::Mobius,
        width,
        length,
        EmbeddingProfile::TwistedBand {
            major_radius,
            half_twists: 1,
        },
        96,
    )?;
    let (_pts, wund_diag) = evaluate_ruled_rectifying_strip(major_radius, width, 96, 12)?;
    Ok((classical, wund_diag.max_abs_gauss_curvature))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_cylinder_unfolds_isometrically_and_ruled_mobius_satisfies_gauss_bonnet() {
        let r = 1.6_f64;
        let cyl = analyze_boundary_geodesic_and_unfolding(
            SurfaceKind::Annulus,
            0.6,
            2.0 * PI * r,
            EmbeddingProfile::FlatCylinder { major_radius: r },
            96,
        )
        .unwrap();
        assert!(cyl.is_developable);
        assert!(cyl.unfolded_loop_closure_error < 1e-5, "cyl unfold err = {}", cyl.unfolded_loop_closure_error);
        assert!(cyl.gauss_bonnet_error < 1e-3);

        let (classical, wund_max_k) = compare_classical_vs_wunderlich_unfolding(0.6, r).unwrap();
        assert!(!classical.is_developable, "Ruled Mobius has nonzero K < 0");
        assert!(classical.gauss_bonnet_error < 2e-2);
        assert!(wund_max_k < 1e-10, "Wunderlich developable K = {wund_max_k}");
    }
}
