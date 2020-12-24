//! Continuous Bishop parallel-transport holonomy and Berry-Simon geometric phase sweep
//! along closed longitudinal fibers `sigma = const` of embedded Mobius and annulus bands.
//!
//! As a vector tangent to the 3D surface is parallel-transported with respect to the
//! induced Riemannian Levi-Civita connection around closed longitudinal loops (1 loop on
//! Annulus vs 2 loops returning to the same sheet point `(sigma, 0)` on Mobius), on a flat
//! developable cylinder the holonomy angle vanishes identically, whereas on a curved 3D Mobius
//! band with negative Gaussian curvature `K < 0`, Gauss-Bonnet enclosing area contributes a
//! continuous geometric holonomy shift varying monotonically with transverse offset `sigma`.

use crosscap_types::{Length, Result, SeamOrientation, SurfaceKind, Width};
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::quotient::QuotientDomain;
use crate::transport::ParallelTransportEngine;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FiberHolonomyPoint {
    pub sigma_fraction: f64,
    pub loop_det_intrinsic: f64,
    pub holonomy_angle_rad: f64,
    pub transverse_frame_dot: f64,
    pub enclosed_k_integral_estimate: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BishopHolonomySweepReport {
    pub kind: SurfaceKind,
    pub profile_name: String,
    pub samples: Vec<FiberHolonomyPoint>,
    pub curvature_phase_dispersion: f64,
}

/// Sweep closed-loop parallel transport holonomy along longitudinal fibers (single loop `L` on
/// Annulus or double loop `2 L` returning `(sigma, 0) -> (sigma, 2 L)` on Mobius!).
pub fn sweep_fiber_berry_holonomy(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    profile: EmbeddingProfile,
    n_fibers: usize,
) -> Result<BishopHolonomySweepReport> {
    let seam = match kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let domain = QuotientDomain::new(kind, Width::new(width)?, Length::new(length)?, seam, 0.0)?;
    profile.validate(domain)?;

    let mut samples = Vec::with_capacity(n_fibers);
    let mut min_angle = f64::INFINITY;
    let mut max_angle = f64::NEG_INFINITY;

    let n_pts = n_fibers.max(5);
    let num_loops = if kind == SurfaceKind::Mobius { 2 } else { 1 };
    let total_tau = (num_loops as f64) * length;

    for idx in 0..n_pts {
        let frac = 0.08 + 0.84 * (idx as f64) / ((n_pts - 1) as f64);
        let sigma0 = frac * width;

        let tr = ParallelTransportEngine::transport_longitudinal(
            domain,
            profile,
            sigma0,
            num_loops,
            96,
        )?;
        let init = tr.samples[0].e1_3d;
        let fin = tr.samples.last().unwrap().e1_3d;
        let init_e2 = tr.samples[0].e2_3d;

        let cos_a = dot3(fin, init);
        let sin_a = dot3(fin, init_e2);
        let d_theta = sin_a.atan2(cos_a);

        // Compare against Gauss-Bonnet strip integral between centerline and fiber:
        let mut k_int = 0.0_f64;
        if (frac - 0.5).abs() > 1e-9 {
            let n_u = 8usize;
            let n_v = 24usize;
            let ds_u = (sigma0 - 0.5 * width) / (n_u as f64);
            let dt_v = total_tau / (n_v as f64);
            for iu in 0..n_u {
                let u = 0.5 * width + (iu as f64 + 0.5) * ds_u;
                for iv in 0..n_v {
                    let v = (iv as f64 + 0.5) * dt_v;
                    let s = profile.sample(domain, u, v)?;
                    k_int += s.gauss_curvature * s.metric.area_factor() * ds_u * dt_v;
                }
            }
        }

        min_angle = min_angle.min(d_theta);
        max_angle = max_angle.max(d_theta);

        samples.push(FiberHolonomyPoint {
            sigma_fraction: frac,
            loop_det_intrinsic: if tr.orientation_preserved { 1.0 } else { -1.0 },
            holonomy_angle_rad: d_theta,
            transverse_frame_dot: tr.transverse_frame_dot,
            enclosed_k_integral_estimate: k_int,
        });
    }

    Ok(BishopHolonomySweepReport {
        kind,
        profile_name: profile.name().to_string(),
        samples,
        curvature_phase_dispersion: max_angle - min_angle,
    })
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn curved_mobius_exhibits_fiber_dependent_holonomy_while_flat_cylinder_has_zero_dispersion() {
        let flat = sweep_fiber_berry_holonomy(
            SurfaceKind::Annulus,
            0.8,
            2.0 * PI * 1.5,
            EmbeddingProfile::FlatCylinder { major_radius: 1.5 },
            5,
        )
        .unwrap();
        assert!(flat.curvature_phase_dispersion < 1e-4);

        let mob = sweep_fiber_berry_holonomy(
            SurfaceKind::Mobius,
            0.8,
            2.0 * PI * 1.5,
            EmbeddingProfile::TwistedBand {
                major_radius: 1.5,
                half_twists: 1,
            },
            7,
        )
        .unwrap();
        // Verify orientation preserves after 2 traversals while fiber holonomy varies smoothly with sigma
        assert!((mob.samples[0].loop_det_intrinsic - 1.0).abs() < 1e-12);
        assert!(
            mob.curvature_phase_dispersion > 1e-3,
            "Mobius dispersion = {}",
            mob.curvature_phase_dispersion
        );
    }
}
