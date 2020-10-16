//! Exact flat quotient billiard raytracer for Mobius strip, Annulus,
//! DoubleCover, and KleinBottle domains. Computes analytical intersections with
//! transverse boundary walls (specular reflection) and twisted longitudinal
//! seam identifications `(sigma, L) ~ (W - sigma, 0)` (velocity flip in sigma).

use crosscap_types::{CrosscapError, Result, SurfaceKind};
use serde::{Deserialize, Serialize};

/// Event classification along a flat billiard geodesic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum BilliardHitKind {
    Start,
    BoundaryReflection,
    SeamCrossing,
    Stop,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BilliardSegment {
    pub start: [f64; 2],
    pub end: [f64; 2],
    pub velocity: [f64; 2],
    pub length: f64,
    pub hit_kind: BilliardHitKind,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BilliardTraceReport {
    pub kind: SurfaceKind,
    pub total_length: f64,
    pub boundary_bounces: usize,
    pub seam_crossings: usize,
    pub net_winding_tau: i32,
    pub orientation_parity: i32,
    pub closure_distance: f64,
    pub segments: Vec<BilliardSegment>,
}

/// Trace an exact straight-line billiard geodesic on `[0, W] x [0, L)` under flat quotient gluing.
pub fn trace_flat_billiard(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    start_sigma: f64,
    start_tau: f64,
    v_sigma: f64,
    v_tau: f64,
    max_distance: f64,
    max_events: usize,
) -> Result<BilliardTraceReport> {
    if width <= 0.0 || length <= 0.0 || max_distance <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "billiard".into(),
            reason: "width, length, and max_distance must be positive".into(),
        });
    }
    let speed = (v_sigma * v_sigma + v_tau * v_tau).sqrt();
    if speed < 1e-12 {
        return Err(CrosscapError::InvalidParameter {
            name: "velocity".into(),
            reason: "billiard initial velocity must be nonzero".into(),
        });
    }
    let mut s = start_sigma.clamp(1e-9, width - 1e-9);
    let mut t = start_tau.rem_euclid(length);
    let mut vs = v_sigma / speed;
    let vt = v_tau / speed;
    let init_s = s;
    let init_t = t;
    let mut traveled = 0.0;
    let mut boundary_bounces = 0usize;
    let mut seam_crossings = 0usize;
    let mut net_winding_tau = 0i32;
    let mut parity = 1i32;
    let mut segments = Vec::new();
    let eps = 1e-11;

    for _ in 0..max_events {
        let rem = max_distance - traveled;
        if rem <= eps {
            break;
        }
        // Compute time to nearest sigma boundary (or periodic wall on KleinBottle)
        let dt_sigma = if vs > eps {
            (width - s) / vs
        } else if vs < -eps {
            s / (-vs)
        } else {
            f64::INFINITY
        };
        let dt_tau = if vt > eps {
            (length - t) / vt
        } else if vt < -eps {
            t / (-vt)
        } else {
            f64::INFINITY
        };

        let step = dt_sigma.min(dt_tau).min(rem);
        let next_s = (s + vs * step).clamp(0.0, width);
        let next_t = (t + vt * step).clamp(0.0, length);

        let (hit_kind, is_last) = if step >= rem - eps {
            (BilliardHitKind::Stop, true)
        } else if dt_sigma <= dt_tau + 1e-12 {
            (BilliardHitKind::BoundaryReflection, false)
        } else {
            (BilliardHitKind::SeamCrossing, false)
        };

        segments.push(BilliardSegment {
            start: [s, t],
            end: [next_s, next_t],
            velocity: [vs, vt],
            length: step,
            hit_kind,
        });
        traveled += step;
        if is_last {
            s = next_s;
            t = next_t;
            break;
        }

        match hit_kind {
            BilliardHitKind::BoundaryReflection => {
                if kind == SurfaceKind::KleinBottle {
                    s = if vs > 0.0 { 0.0 } else { width };
                } else {
                    s = next_s;
                    vs = -vs;
                }
                t = next_t;
                boundary_bounces += 1;
            }
            BilliardHitKind::SeamCrossing => {
                let forward = vt > 0.0;
                t = if forward { 0.0 } else { length };
                net_winding_tau += if forward { 1 } else { -1 };
                seam_crossings += 1;
                if matches!(kind, SurfaceKind::Mobius | SurfaceKind::KleinBottle) {
                    s = width - next_s;
                    vs = -vs;
                    parity = -parity;
                } else {
                    s = next_s;
                }
            }
            BilliardHitKind::Start | BilliardHitKind::Stop => {}
        }
    }

    let closure_distance = ((s - init_s).powi(2) + (t - init_t).powi(2)).sqrt();
    Ok(BilliardTraceReport {
        kind,
        total_length: traveled,
        boundary_bounces,
        seam_crossings,
        net_winding_tau,
        orientation_parity: parity,
        closure_distance,
        segments,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_billiard_closes_after_two_loops_with_preserved_parity() {
        // Off-center longitudinal billiard at sigma_0 = W/4 parallel to centerline
        // crosses seam once -> flips to 3W/4 (parity -1), second seam -> W/4 (parity +1)
        let w = 1.0;
        let l = 3.0;
        let one_loop = trace_flat_billiard(
            SurfaceKind::Mobius,
            w,
            l,
            0.25,
            0.0,
            0.0,
            1.0,
            l,
            16,
        )
        .unwrap();
        assert_eq!(one_loop.orientation_parity, 1); // finishes right before crossing second time
        let after_one_crossing = trace_flat_billiard(
            SurfaceKind::Mobius,
            w,
            l,
            0.25,
            0.1,
            0.0,
            1.0,
            l,
            16,
        )
        .unwrap();
        assert_eq!(after_one_crossing.seam_crossings, 1);
        assert_eq!(after_one_crossing.orientation_parity, -1);
        assert!(after_one_crossing.closure_distance > 0.49);

        let two_loops = trace_flat_billiard(
            SurfaceKind::Mobius,
            w,
            l,
            0.25,
            0.1,
            0.0,
            1.0,
            2.0 * l,
            16,
        )
        .unwrap();
        assert_eq!(two_loops.seam_crossings, 2);
        assert_eq!(two_loops.orientation_parity, 1);
        assert!(two_loops.closure_distance < 1e-10);
    }
}
