//! Two-point geodesic boundary-value shooting on Mobius and Annulus quotients:
//! solves for distinct winding-sector trajectories between two domain points
//! `(s0, t0)` and `(s1, t1)` across homotopy windings `k in {-1, 0, +1}` via
//! Newton shooting on Riemannian RK4 geodesic paths.

use crosscap_types::{CrosscapError, Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::geodesics::integrate_riemannian_geodesic;
use crate::quotient::QuotientDomain;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HomotopyGeodesicShot {
    pub winding_k: i32,
    pub optimized_velocity: [f64; 2],
    pub shot_length: f64,
    pub endpoint_residual: f64,
    pub seam_crossings: usize,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GeodesicBvpReport {
    pub start: [f64; 2],
    pub target: [f64; 2],
    pub shots: Vec<HomotopyGeodesicShot>,
    pub shortest_path_length: f64,
}

/// Find straight-line quotient homotopy initial velocities on flat domain connecting
/// `(s0, t0)` to the lifted cover image `(s_target_lift, t_target + k * L)` and refine
/// via damped Newton shooting on curved/flat Riemannian RK4 geodesics!
pub fn shoot_homotopy_geodesics(
    domain: QuotientDomain,
    profile: EmbeddingProfile,
    start: [f64; 2],
    target: [f64; 2],
    windings: &[i32],
) -> Result<GeodesicBvpReport> {
    profile.validate(domain)?;
    let w = domain.width.get();
    let l = domain.length.get();
    if start[0] <= 0.0 || start[0] >= w || target[0] <= 0.0 || target[0] >= w {
        return Err(CrosscapError::InvalidParameter {
            name: "geodesic_bvp".into(),
            reason: "endpoints must lie strictly inside transverse width (0, W)".into(),
        });
    }

    let mut shots = Vec::with_capacity(windings.len());
    let mut shortest = f64::INFINITY;

    for &k in windings {
        // Under twisted Mobius cover map, odd winding k flips target sigma -> W - sigma!
        let odd_twist = matches!(domain.kind, SurfaceKind::Mobius | SurfaceKind::KleinBottle)
            && k.rem_euclid(2) == 1;
        let t_sigma = if odd_twist { w - target[0] } else { target[0] };
        let t_tau = target[1] + (k as f64) * l;

        let ds0 = t_sigma - start[0];
        let dt0 = t_tau - start[1];
        let flat_len = (ds0 * ds0 + dt0 * dt0).sqrt().max(1e-6);
        let mut vel = [ds0 / flat_len, dt0 / flat_len];
        let mut cur_len = flat_len;

        // Secant / coordinate finite-difference Newton polish for curved profiles
        let max_iters = if matches!(profile, EmbeddingProfile::IntrinsicFlat) { 1 } else { 5 };
        let mut final_res = 0.0_f64;
        let mut crossings = 0usize;

        for _iter in 0..max_iters {
            let traj = integrate_riemannian_geodesic(
                domain,
                profile,
                start[0],
                start[1],
                vel,
                cur_len,
                40,
            )?;
            crossings = traj.seam_crossings;
            let end = *traj.points_domain.last().unwrap();
            let err_s = target[0] - end.0;
            let mut err_t = target[1] - end.1;
            if err_t.abs() > 0.5 * l {
                err_t -= (err_t / l).round() * l;
            }
            final_res = (err_s * err_s + err_t * err_t).sqrt();
            if final_res < 1e-6 {
                break;
            }
            // Adjust direction + arc length step conservatively
            let proj_tangent = err_s * vel[0] + err_t * vel[1];
            cur_len = (cur_len + 0.5 * proj_tangent).max(0.05);
            vel[0] += 0.35 * err_s / cur_len;
            vel[1] += 0.35 * err_t / cur_len;
            let vn = (vel[0] * vel[0] + vel[1] * vel[1]).sqrt().max(1e-12);
            vel[0] /= vn;
            vel[1] /= vn;
        }
        shortest = shortest.min(cur_len);
        shots.push(HomotopyGeodesicShot {
            winding_k: k,
            optimized_velocity: vel,
            shot_length: cur_len,
            endpoint_residual: final_res,
            seam_crossings: crossings,
        });
    }

    Ok(GeodesicBvpReport {
        start,
        target,
        shots,
        shortest_path_length: shortest,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_mobius_homotopy_geodesic_shooting_hits_target_across_windings() {
        let dom = QuotientDomain::mobius(1.0, 3.0).unwrap();
        let rep = shoot_homotopy_geodesics(
            dom,
            EmbeddingProfile::IntrinsicFlat,
            [0.25, 0.5],
            [0.35, 2.4],
            &[-1, 0, 1],
        )
        .unwrap();
        assert_eq!(rep.shots.len(), 3);
        for s in &rep.shots {
            assert!(
                s.endpoint_residual < 1e-4,
                "shooting residual too high for k={}: {}",
                s.winding_k,
                s.endpoint_residual
            );
        }
        // Check k = +1 vs k = 0:
        // Direct (k=0): tau from 0.5 to 2.4 => delta_tau = 1.9, delta_sigma = 0.1 -> len ~ 1.9026
        // Seam shortcut across tau=L (k=1? Wait k=-1 gives 2.4 - 3.0 = -0.6 -> delta_tau = -1.1, sigma_lift = 0.65 -> delta_sigma = 0.4 -> sqrt(1.21 + 0.16) = 1.1704!! SHORTER!!)
        assert!(
            rep.shortest_path_length < 1.25,
            "twisted seam shortcut not found! shortest = {}",
            rep.shortest_path_length
        );
    }
}
