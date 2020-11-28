//! Geodesic Voronoi tessellation and Delaunay dual metric cells on flat quotient
//! manifolds respecting twisted Mobius seam wrap-around minimum distances.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::quotient::QuotientDomain;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QuotientVoronoiReport {
    pub num_sites: usize,
    pub sample_nx: usize,
    pub sample_ny: usize,
    pub cell_fractions: Vec<f64>,
    pub max_nearest_dist: f64,
    pub seam_straddling_cells: usize,
}

/// Evaluate exact intrinsic flat geodesic quotient distance between `(s1, t1)` and `(s2, t2)`
/// on `QuotientDomain` across deck-cover translates (up to winding `k in -2..=2`).
pub fn flat_quotient_geodesic_distance(domain: QuotientDomain, a: [f64; 2], b: [f64; 2]) -> f64 {
    let w = domain.width.get();
    let l = domain.length.get();
    let mut best_sq = f64::INFINITY;
    for k in -2i32..=2i32 {
        let odd_twist = matches!(
            domain.kind,
            crosscap_types::SurfaceKind::Mobius | crosscap_types::SurfaceKind::KleinBottle
        ) && k.rem_euclid(2) == 1;
        let bs = if odd_twist { w - b[0] } else { b[0] };
        let bt = b[1] + (k as f64) * l;
        if domain.kind == crosscap_types::SurfaceKind::KleinBottle {
            for mw in -1i32..=1i32 {
                let ds = a[0] - (bs + (mw as f64) * w);
                let dt = a[1] - bt;
                best_sq = best_sq.min(ds * ds + dt * dt);
            }
        } else {
            let ds = a[0] - bs;
            let dt = a[1] - bt;
            best_sq = best_sq.min(ds * ds + dt * dt);
        }
    }
    best_sq.sqrt()
}

/// Partition `[0, W] x [0, L)` into discrete Voronoi cells around seed sites
/// using twisted quotient metric distance, identifying cells that straddle the seam cut `tau = 0 ~ L`!
pub fn compute_quotient_voronoi(
    domain: QuotientDomain,
    sites: &[[f64; 2]],
    n_sigma: usize,
    n_tau: usize,
) -> Result<QuotientVoronoiReport> {
    if sites.is_empty() || n_sigma < 8 || n_tau < 8 {
        return Err(CrosscapError::InvalidParameter {
            name: "voronoi".into(),
            reason: "requires >= 1 site and grid >= 8x8".into(),
        });
    }
    let k = sites.len();
    let w = domain.width.get();
    let l = domain.length.get();
    let ds = w / (n_sigma as f64);
    let dt = l / (n_tau as f64);

    let mut counts = vec![0usize; k];
    let mut touches_start = vec![false; k];
    let mut touches_end = vec![false; k];
    let mut max_dist = 0.0_f64;

    for it in 0..n_tau {
        let tau = ((it as f64) + 0.5) * dt;
        for is in 0..n_sigma {
            let sigma = ((is as f64) + 0.5) * ds;
            let mut best_id = 0usize;
            let mut best_d = f64::INFINITY;
            for (idx, &site) in sites.iter().enumerate() {
                let d = flat_quotient_geodesic_distance(domain, [sigma, tau], site);
                if d < best_d {
                    best_d = d;
                    best_id = idx;
                }
            }
            counts[best_id] += 1;
            max_dist = max_dist.max(best_d);
            if it == 0 {
                touches_start[best_id] = true;
            }
            if it + 1 == n_tau {
                touches_end[best_id] = true;
            }
        }
    }

    let total = (n_sigma * n_tau) as f64;
    let fracs = counts.into_iter().map(|c| (c as f64) / total).collect();
    let straddling = (0..k).filter(|&i| touches_start[i] && touches_end[i]).count();

    Ok(QuotientVoronoiReport {
        num_sites: k,
        sample_nx: n_sigma,
        sample_ny: n_tau,
        cell_fractions: fracs,
        max_nearest_dist: max_dist,
        seam_straddling_cells: straddling,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_voronoi_detects_seam_straddling_cell_between_twisted_halves() {
        let dom = QuotientDomain::mobius(1.0, 3.0).unwrap();
        // Site 0 at (0.2, 0.1) is right near (0.8, 2.9) across the twisted Mobius seam!
        let d_seam = flat_quotient_geodesic_distance(dom, [0.2, 0.1], [0.8, 2.9]);
        assert!((d_seam - 0.2).abs() < 1e-10, "twisted seam dist = {d_seam}");

        let rep = compute_quotient_voronoi(
            dom,
            &[[0.2, 0.05], [0.5, 1.5]],
            20,
            40,
        )
        .unwrap();
        assert_eq!(rep.seam_straddling_cells, 1);
        let sum: f64 = rep.cell_fractions.iter().sum();
        assert!((sum - 1.0).abs() < 1e-12);
    }
}
