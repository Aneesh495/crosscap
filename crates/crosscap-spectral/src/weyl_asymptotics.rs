//! Weyl eigenvalue counting staircase N(lambda), smoothed Weyl asymptotic curve,
//! and spectral fluctuation analysis on Mobius vs Annulus vs Klein quotients.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};

/// Sampled Weyl staircase point comparing exact mode count vs smoothed Weyl formula.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WeylStaircasePoint {
    pub lambda: f64,
    pub exact_counting_n: usize,
    pub smoothed_weyl_n: f64,
    pub fluctuation_delta_n: f64,
}

/// Complete Weyl spectral counting report up to `lambda_max`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WeylAsymptoticsReport {
    pub query: SpectralQuery,
    pub lambda_max: f64,
    pub total_modes: usize,
    pub max_abs_fluctuation: f64,
    pub rms_fluctuation: f64,
    pub points: Vec<WeylStaircasePoint>,
}

/// Evaluate exact spectral staircase N(lambda) and smoothed two-term Weyl prediction
/// N_Weyl(lambda) = (Area / (4*pi)) * lambda + bc_sign * (|dM| / (4*pi)) * sqrt(lambda)
/// over a grid up to `lambda_max`.
pub fn analyze_weyl_staircase(
    query: SpectralQuery,
    lambda_max: f64,
    num_samples: usize,
) -> Result<WeylAsymptoticsReport> {
    let (_, evals) = enumerate_analytic_modes(query, lambda_max)?;
    let area = if query.kind == SurfaceKind::DoubleCover {
        2.0 * query.width * query.length
    } else {
        query.width * query.length
    };
    let perim = match query.kind {
        SurfaceKind::KleinBottle => 0.0,
        SurfaceKind::DoubleCover => 4.0 * query.length,
        _ => 2.0 * query.length,
    };
    let bc_sign = match query.boundary_condition {
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Periodic => 0.0,
    };

    let n_samp = num_samples.max(8);
    let mut points = Vec::with_capacity(n_samp);
    let mut max_fluct = 0.0_f64;
    let mut sum_sq = 0.0_f64;

    for i in 1..=n_samp {
        let lam = lambda_max * (i as f64) / (n_samp as f64);
        let exact_n = evals.iter().filter(|&&v| v <= lam + 1e-12).count();
        let weyl_n = (area / (4.0 * PI)) * lam + bc_sign * (perim / (4.0 * PI)) * lam.sqrt();
        let delta = (exact_n as f64) - weyl_n;
        max_fluct = max_fluct.max(delta.abs());
        sum_sq += delta * delta;
        points.push(WeylStaircasePoint {
            lambda: lam,
            exact_counting_n: exact_n,
            smoothed_weyl_n: weyl_n,
            fluctuation_delta_n: delta,
        });
    }

    Ok(WeylAsymptoticsReport {
        query,
        lambda_max,
        total_modes: evals.len(),
        max_abs_fluctuation: max_fluct,
        rms_fluctuation: (sum_sq / (n_samp as f64)).sqrt(),
        points,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::TwistSector;

    #[test]
    fn weyl_staircase_tracks_area_and_perimeter_terms_closely() {
        let q = SpectralQuery {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 2.5,
            boundary_condition: BoundaryCondition::Dirichlet,
            twist_sector: TwistSector::Untwisted,
        };
        let rep = analyze_weyl_staircase(q, 2000.0, 20).unwrap();
        let last = rep.points.last().unwrap();
        let rel = last.fluctuation_delta_n.abs() / (last.exact_counting_n as f64);
        assert!(rel < 0.03, "Weyl counting rel fluctuation too large: {rel}");
    }
}
