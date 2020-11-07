//! Krein spectral shift function N_N(lambda) - N_D(lambda), Dirichlet-Neumann
//! interleaving inequalities, and Weyl perimeter shift verification on Mobius
//! vs Annulus flat quotients across untwisted and twisted sectors.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KreinShiftPoint {
    pub lambda: f64,
    pub count_neumann: usize,
    pub count_dirichlet: usize,
    pub spectral_shift_n_minus_d: i64,
    pub weyl_perimeter_prediction: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KreinShiftReport {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub twist: TwistSector,
    pub points: Vec<KreinShiftPoint>,
    pub dirichlet_interleaves_neumann: bool,
    pub mean_boundary_ratio_accuracy: f64,
}

/// Compare Neumann vs Dirichlet eigenvalue counting functions `N_N(lambda)` and `N_D(lambda)`
/// up to `lambda_max`. By variational bracketing (`H_0^1 subset H^1`), `lambda_k^N <= lambda_k^D`
/// for every index `k >= 0`, so `N_N(lambda) >= N_D(lambda)` pointwise, and their difference
/// tracks the Weyl boundary perimeter term `(2 * L / (2 * pi)) * sqrt(lambda)` asymptotically!
pub fn analyze_krein_spectral_shift(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    twist: TwistSector,
    lambda_max: f64,
    num_samples: usize,
) -> Result<KreinShiftReport> {
    let q_neu = SpectralQuery {
        kind,
        width,
        length,
        boundary_condition: BoundaryCondition::Neumann,
        twist_sector: twist,
    };
    let q_dir = SpectralQuery {
        kind,
        width,
        length,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: twist,
    };
    let (_, evals_n) = enumerate_analytic_modes(q_neu, lambda_max)?;
    let (_, evals_d) = enumerate_analytic_modes(q_dir, lambda_max)?;

    // Check strict pointwise variational bracketing lambda_k^N <= lambda_k^D
    let min_len = evals_n.len().min(evals_d.len());
    let mut interleaves = true;
    for k in 0..min_len {
        if evals_n[k] > evals_d[k] + 1e-10 {
            interleaves = false;
            break;
        }
    }

    let perim = if kind == SurfaceKind::DoubleCover {
        4.0 * length
    } else {
        2.0 * length
    };
    // N_N(lam) ~ Area/(4pi) lam + |dM|/(4pi) sqrt(lam), N_D(lam) ~ Area/(4pi) lam - |dM|/(4pi) sqrt(lam)
    // Difference N_N - N_D ~ |dM| / (2 * pi) * sqrt(lambda)
    let mut points = Vec::with_capacity(num_samples);
    let mut ratio_errs = Vec::new();

    for i in 1..=num_samples {
        let lam = lambda_max * (i as f64) / (num_samples as f64);
        let cn = evals_n.iter().filter(|&&v| v <= lam + 1e-10).count();
        let cd = evals_d.iter().filter(|&&v| v <= lam + 1e-10).count();
        let shift = (cn as i64) - (cd as i64);
        let weyl_pred = (perim / (2.0 * PI)) * lam.sqrt();
        if i >= num_samples / 2 && weyl_pred > 1.0 {
            ratio_errs.push(((shift as f64) - weyl_pred).abs() / weyl_pred);
        }
        points.push(KreinShiftPoint {
            lambda: lam,
            count_neumann: cn,
            count_dirichlet: cd,
            spectral_shift_n_minus_d: shift,
            weyl_perimeter_prediction: weyl_pred,
        });
    }

    let mean_acc = if ratio_errs.is_empty() {
        0.0
    } else {
        ratio_errs.iter().sum::<f64>() / (ratio_errs.len() as f64)
    };

    Ok(KreinShiftReport {
        kind,
        width,
        length,
        twist,
        points,
        dirichlet_interleaves_neumann: interleaves,
        mean_boundary_ratio_accuracy: mean_acc,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neumann_strictly_brackets_dirichlet_and_shift_tracks_weyl_perimeter_on_mobius() {
        let rep = analyze_krein_spectral_shift(
            SurfaceKind::Mobius,
            1.0,
            4.0,
            TwistSector::Untwisted,
            800.0,
            20,
        )
        .unwrap();
        assert!(rep.dirichlet_interleaves_neumann);
        for p in &rep.points {
            assert!(p.spectral_shift_n_minus_d >= 0);
        }
        assert!(
            rep.mean_boundary_ratio_accuracy < 0.08,
            "perimeter shift accuracy = {}",
            rep.mean_boundary_ratio_accuracy
        );
    }
}
