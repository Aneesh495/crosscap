//! Intrinsic flat quotient geodesics, closed periodic billiard orbits,
//! and Riemannian RK4 geodesic shooting on curved 3D embedded bands.

use crosscap_types::{CrosscapError, Result, SeamOrientation, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::quotient::QuotientDomain;

/// A sampled geodesic trajectory in (sigma, tau) and R^3.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GeodesicTrajectory {
    pub total_arc_length: f64,
    pub max_speed_drift: f64,
    pub points_domain: Vec<(f64, f64)>,
    pub points_3d: Vec<[f64; 3]>,
    pub seam_crossings: usize,
    pub boundary_bounces: usize,
}

/// Closed periodic orbit summary on the flat Mobius quotient for Weyl/Gutzwiller length spectrum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PeriodicOrbitRecord {
    pub transverse_bounces: usize,
    pub longitudinal_windings: usize,
    pub length: f64,
    pub is_orientation_reversing: bool,
}

/// Integrate a Riemannian geodesic on an embedded surface via RK4 on the geodesic ODE:
/// d^2 x^k / ds^2 + Gamma^k_{ij} (dx^i/ds) (dx^j/ds) = 0, reflecting elastically off sigma=0, W
/// and crossing the quotient seam cleanly.
pub fn integrate_riemannian_geodesic(
    domain: QuotientDomain,
    profile: EmbeddingProfile,
    start_sigma: f64,
    start_tau: f64,
    init_vel: [f64; 2],
    arc_length: f64,
    steps: usize,
) -> Result<GeodesicTrajectory> {
    profile.validate(domain)?;
    if steps < 4 || arc_length <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "geodesic_params".into(),
            reason: "requires steps >= 4 and arc_length > 0".into(),
        });
    }
    let w = domain.width.get();
    let l = domain.length.get();
    let ds_step = arc_length / (steps as f64);

    let mut sig = start_sigma.clamp(0.0, w);
    let mut tau = start_tau.rem_euclid(l);
    // Normalize initial velocity in local metric
    let sp0 = profile.sample(domain, sig, tau)?;
    let v0_norm = (sp0.metric.g_ss * init_vel[0] * init_vel[0]
        + 2.0 * sp0.metric.g_st * init_vel[0] * init_vel[1]
        + sp0.metric.g_tt * init_vel[1] * init_vel[1])
        .sqrt()
        .max(1e-12);
    let mut vs = init_vel[0] / v0_norm;
    let mut vt = init_vel[1] / v0_norm;

    let mut pts_dom = Vec::with_capacity(steps + 1);
    let mut pts_3d = Vec::with_capacity(steps + 1);
    let mut seam_crossings = 0usize;
    let mut boundary_bounces = 0usize;
    let mut max_speed_drift = 0.0_f64;
    let mut acc_len = 0.0_f64;

    pts_dom.push((sig, tau));
    pts_3d.push(sp0.position);

    for _ in 0..steps {
        let g = profile.christoffel(domain, sig.clamp(1e-4, w - 1e-4), tau)?;
        // RK4 step on state [sig, tau, vs, vt]
        let deriv = |vel_s: f64, vel_t: f64, gam: &[[[f64; 2]; 2]; 2]| -> (f64, f64) {
            let as_ = -(gam[0][0][0] * vel_s * vel_s
                + 2.0 * gam[0][0][1] * vel_s * vel_t
                + gam[0][1][1] * vel_t * vel_t);
            let at_ = -(gam[1][0][0] * vel_s * vel_s
                + 2.0 * gam[1][0][1] * vel_s * vel_t
                + gam[1][1][1] * vel_t * vel_t);
            (as_, at_)
        };
        let (a1s, a1t) = deriv(vs, vt, &g);
        let (a2s, a2t) = deriv(vs + 0.5 * ds_step * a1s, vt + 0.5 * ds_step * a1t, &g);
        let (a3s, a3t) = deriv(vs + 0.5 * ds_step * a2s, vt + 0.5 * ds_step * a2t, &g);
        let (a4s, a4t) = deriv(vs + ds_step * a3s, vt + ds_step * a3t, &g);

        let next_sig = sig + ds_step * (vs + (ds_step / 6.0) * (a1s + 2.0 * a2s + 2.0 * a3s));
        let next_tau = tau + ds_step * (vt + (ds_step / 6.0) * (a1t + 2.0 * a2t + 2.0 * a3t));
        vs += (ds_step / 6.0) * (a1s + 2.0 * a2s + 2.0 * a3s + a4s);
        vt += (ds_step / 6.0) * (a1t + 2.0 * a2t + 2.0 * a3t + a4t);

        sig = next_sig;
        tau = next_tau;

        // Elastic billiard reflection at boundaries sigma = 0 or sigma = W (for strip quotients)
        if domain.kind != SurfaceKind::KleinBottle {
            if sig < 0.0 {
                sig = -sig;
                vs = -vs;
                boundary_bounces += 1;
            } else if sig > w {
                sig = 2.0 * w - sig;
                vs = -vs;
                boundary_bounces += 1;
            }
        } else {
            sig = sig.rem_euclid(w);
        }

        // Cross quotient seam tau in [0, L)
        if tau >= l || tau < 0.0 {
            let k = (tau / l).floor() as i64;
            tau = tau.rem_euclid(l);
            if domain.seam_orientation == SeamOrientation::Reversed && k.rem_euclid(2) != 0 {
                sig = w - sig;
                vs = -vs;
            }
            seam_crossings += k.unsigned_abs() as usize;
        }

        let sp = profile.sample(domain, sig.clamp(0.0, w), tau)?;
        let speed = (sp.metric.g_ss * vs * vs + 2.0 * sp.metric.g_st * vs * vt + sp.metric.g_tt * vt * vt)
            .sqrt();
        max_speed_drift = max_speed_drift.max((speed - 1.0).abs());
        acc_len += ds_step;
        pts_dom.push((sig, tau));
        pts_3d.push(sp.position);
    }

    Ok(GeodesicTrajectory {
        total_arc_length: acc_len,
        max_speed_drift,
        points_domain: pts_dom,
        points_3d: pts_3d,
        seam_crossings,
        boundary_bounces,
    })
}

/// Enumerate flat periodic geodesic billiard orbits on [0, W] x [0, L] up to `max_length`.
/// On the Mobius quotient:
/// - Even winding k = 2m: periodic return requires (2*n_bounces*W, 2*m*L) -> L_orb = sqrt((2*n*W)^2 + (2*m*L)^2)
/// - Odd winding k = 2m+1: sigma -> W - sigma combines with mirror bounce, giving odd half-width offsets!
pub fn enumerate_flat_periodic_orbits(
    domain: QuotientDomain,
    max_bounces: usize,
    max_windings: usize,
) -> Vec<PeriodicOrbitRecord> {
    let w = domain.width.get();
    let l = domain.length.get();
    let mut orbits = Vec::new();
    for m in 0..=max_windings {
        let is_rev = domain.seam_orientation == SeamOrientation::Reversed && (m % 2 == 1);
        for n in 0..=max_bounces {
            if m == 0 && n == 0 {
                continue;
            }
            let dx = if is_rev {
                ((2 * n + 1) as f64) * w
            } else {
                ((2 * n) as f64) * w
            };
            let dy = (m as f64) * l;
            orbits.push(PeriodicOrbitRecord {
                transverse_bounces: n,
                longitudinal_windings: m,
                length: dx.hypot(dy),
                is_orientation_reversing: is_rev,
            });
        }
    }
    orbits.sort_by(|a, b| a.length.total_cmp(&b.length));
    orbits
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn flat_geodesic_crosses_mobius_seam_and_preserves_unit_speed() {
        let dom = QuotientDomain::mobius(1.0, 3.0).unwrap();
        let traj = integrate_riemannian_geodesic(
            dom,
            EmbeddingProfile::IntrinsicFlat,
            0.2,
            2.5,
            [0.3, 1.0],
            2.0,
            80,
        )
        .unwrap();
        assert!(traj.seam_crossings >= 1);
        assert!(traj.max_speed_drift < 1e-10);
    }

    #[test]
    fn curved_cylinder_geodesic_preserves_unit_speed_along_helix() {
        let dom = QuotientDomain::annulus(1.0, 2.0 * PI * 1.2).unwrap();
        let prof = EmbeddingProfile::FlatCylinder { major_radius: 1.2 };
        let traj = integrate_riemannian_geodesic(dom, prof, 0.5, 0.0, [0.2, 0.9], 2.5, 100).unwrap();
        assert!(traj.max_speed_drift < 1e-4);
    }
}
