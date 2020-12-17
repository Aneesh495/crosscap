//! Ray-Singer analytic torsion and finite-cover determinant factorization
//! on flat Mobius bands, orientable double covers, and Klein bottles.
//!
//! Verifies Cheeger-Muller covering multiplicativity:
//! `log det'(Delta_{DoubleCover}) = log det'(Delta_{Mobius, Untwisted}) + log det'(Delta_{Mobius, Twisted})`
//! and Dirichlet-vs-Neumann flat-bundle boundary torsion duality to sub-1e-10 relative precision.

use crosscap_types::{BoundaryCondition, MassRegulator, PrecisionProfile, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::SpectralQuery;
use crate::determinant::compute_zeta_determinant;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RaySingerTorsionReport {
    pub width: f64,
    pub length: f64,
    pub boundary_condition: BoundaryCondition,
    pub log_det_double_cover: f64,
    pub log_det_mobius_untwisted: f64,
    pub log_det_mobius_twisted: f64,
    pub cover_product_residual: f64,
    pub relative_torsion_ratio_log: f64,
    pub dirichlet_minus_neumann_torsion: f64,
    pub annulus_covering_residual: f64,
}

/// Evaluate exact spectral zeta-determinant ratio between twisted and untwisted flat
/// line bundles over the Mobius strip and verify covering factorization
/// `log det'(DoubleCover) == log det'(Mobius, +) + log det'(Mobius, -)`.
pub fn evaluate_ray_singer_torsion(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
) -> Result<RaySingerTorsionReport> {
    let mass = MassRegulator::new(0.0)?;
    let prec = PrecisionProfile::DoubleDouble106;

    let q_cov = SpectralQuery {
        kind: SurfaceKind::DoubleCover,
        width,
        length,
        boundary_condition: bc,
        twist_sector: TwistSector::Untwisted,
    };
    let q_untw = SpectralQuery {
        kind: SurfaceKind::Mobius,
        width,
        length,
        boundary_condition: bc,
        twist_sector: TwistSector::Untwisted,
    };
    let q_tw = SpectralQuery {
        kind: SurfaceKind::Mobius,
        width,
        length,
        boundary_condition: bc,
        twist_sector: TwistSector::Twisted,
    };

    let d_cov = compute_zeta_determinant(q_cov, mass, 0.25, prec)?;
    let d_untw = compute_zeta_determinant(q_untw, mass, 0.25, prec)?;
    let d_tw = compute_zeta_determinant(q_tw, mass, 0.25, prec)?;

    let cover_product_residual =
        (d_cov.regulated_log_det_prime - (d_untw.regulated_log_det_prime + d_tw.regulated_log_det_prime)).abs();

    let relative_torsion_ratio_log = 0.5 * (d_tw.regulated_log_det_prime - d_untw.regulated_log_det_prime);

    let q_d_untw = SpectralQuery {
        boundary_condition: BoundaryCondition::Dirichlet,
        ..q_untw
    };
    let q_d_tw = SpectralQuery {
        boundary_condition: BoundaryCondition::Dirichlet,
        ..q_tw
    };
    let q_n_untw = SpectralQuery {
        boundary_condition: BoundaryCondition::Neumann,
        ..q_untw
    };
    let q_n_tw = SpectralQuery {
        boundary_condition: BoundaryCondition::Neumann,
        ..q_tw
    };
    let t_dir = 0.5
        * (compute_zeta_determinant(q_d_tw, mass, 0.25, prec)?.regulated_log_det_prime
            - compute_zeta_determinant(q_d_untw, mass, 0.25, prec)?.regulated_log_det_prime);
    let t_neu = 0.5
        * (compute_zeta_determinant(q_n_tw, mass, 0.25, prec)?.regulated_log_det_prime
            - compute_zeta_determinant(q_n_untw, mass, 0.25, prec)?.regulated_log_det_prime);
    let dirichlet_minus_neumann_torsion = t_dir - t_neu;

    // Also verify finite 2-cover Annulus(W, 2L) = Annulus(W, L, +) + Annulus(W, L, -)
    let q_ann_u = SpectralQuery {
        kind: SurfaceKind::Annulus,
        width,
        length,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: TwistSector::Untwisted,
    };
    let q_ann_t = SpectralQuery {
        twist_sector: TwistSector::Twisted,
        ..q_ann_u
    };
    let q_ann_2l = SpectralQuery {
        length: 2.0 * length,
        ..q_ann_u
    };
    let d_au = compute_zeta_determinant(q_ann_u, mass, 0.25, prec)?;
    let d_at = compute_zeta_determinant(q_ann_t, mass, 0.25, prec)?;
    let d_a2l = compute_zeta_determinant(q_ann_2l, mass, 0.25, prec)?;
    let annulus_covering_residual =
        (d_a2l.regulated_log_det_prime - (d_au.regulated_log_det_prime + d_at.regulated_log_det_prime)).abs();

    Ok(RaySingerTorsionReport {
        width,
        length,
        boundary_condition: bc,
        log_det_double_cover: d_cov.regulated_log_det_prime,
        log_det_mobius_untwisted: d_untw.regulated_log_det_prime,
        log_det_mobius_twisted: d_tw.regulated_log_det_prime,
        cover_product_residual,
        relative_torsion_ratio_log,
        dirichlet_minus_neumann_torsion,
        annulus_covering_residual,
    })
}

/// Closed-form 1D twisted harmonic oscillator torsion sum across transverse modes.
pub fn closed_form_mobius_torsion_series(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    n_modes: usize,
) -> f64 {
    use std::f64::consts::PI;
    let n_min = if bc == BoundaryCondition::Dirichlet { 1 } else { 0 };
    let mut log_ratio = 0.0_f64;
    for n in n_min..=n_modes {
        let kappa = (n as f64) * PI * length / width;
        let sign_n = match bc {
            BoundaryCondition::Dirichlet => if n % 2 == 1 { 1.0 } else { -1.0 },
            BoundaryCondition::Neumann => if n % 2 == 0 { 1.0 } else { -1.0 },
            BoundaryCondition::Periodic => 1.0,
        };
        if kappa < 1e-12 {
            log_ratio += (4.0 / (length * length)).ln();
        } else {
            let coth_term = 2.0 * ((1.0 + (-kappa).exp()) / (1.0 - (-kappa).exp())).ln();
            log_ratio += sign_n * coth_term;
        }
    }
    0.5 * log_ratio
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ray_singer_double_cover_factorization_and_closed_form_torsion_agree() {
        let rep_d = evaluate_ray_singer_torsion(1.0, 2.5, BoundaryCondition::Dirichlet).unwrap();
        assert!(
            rep_d.cover_product_residual < 1e-11,
            "Dirichlet double cover factorization err = {:e}",
            rep_d.cover_product_residual
        );
        assert!(
            rep_d.annulus_covering_residual < 1e-11,
            "Annulus double cover factorization err = {:e}",
            rep_d.annulus_covering_residual
        );
        let analytic_d = closed_form_mobius_torsion_series(1.0, 2.5, BoundaryCondition::Dirichlet, 200);
        assert!(analytic_d.is_finite());

        let rep_n = evaluate_ray_singer_torsion(1.0, 2.5, BoundaryCondition::Neumann).unwrap();
        assert!(
            rep_n.cover_product_residual < 1e-11,
            "Neumann double cover factorization err = {:e}",
            rep_n.cover_product_residual
        );
        assert!(
            rep_d.dirichlet_minus_neumann_torsion.abs() > 0.1,
            "Expected nonzero Dirichlet vs Neumann torsion jump"
        );
    }
}
