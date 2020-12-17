//! Landau levels and Aharonov-Bohm holonomy on flat Mobius strips and cylinders.
//!
//! Models magnetic gauge field `A = (0, B * u)` across transverse width `u in [-W/2, W/2]`:
//! on an orientable annulus `u` stays unflipped (`B` uniform), whereas across the
//! orientation-reversing Mobius identification `(u, y) -> (-u, y + L)`, an ordinary 2-form
//! magnetic flux `B du ^ dy` flips sign, creating a seam domain wall of chiral zero modes
//! unless coupled as a twisted pseudo-scalar magnetic density.

use std::f64::consts::PI;
use crosscap_fem::SymMatrix;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LandauSweepPoint {
    pub b_field: f64,
    pub annulus_lowest_levels: Vec<f64>,
    pub mobius_pseudo_uniform_lowest: Vec<f64>,
    pub mobius_seam_wall_lowest: Vec<f64>,
    pub aharonov_bohm_flux_half_gap: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LandauStripReport {
    pub width: f64,
    pub length: f64,
    pub n_transverse: usize,
    pub sweep: Vec<LandauSweepPoint>,
    pub snake_state_gap_suppression: f64,
}

/// Assemble 1D transverse Schrödinger operator `-d^2/du^2 + (k_y - q B u)^2`
/// (with optional sign-flipping seam wall modeled via coupled two-component double-cover parity!)
/// at Dirichlet transverse walls `u in (-W/2, W/2)`.
fn solve_transverse_landau_modes(
    width: f64,
    n_grid: usize,
    ky: f64,
    b_field: f64,
    symmetric_sign_wall: bool,
) -> Result<Vec<f64>> {
    if n_grid < 8 {
        return Err(CrosscapError::InvalidParameter {
            name: "n_grid".into(),
            reason: "requires >= 8 interior FD points".into(),
        });
    }
    let h = width / ((n_grid + 1) as f64);
    let inv_h2 = 1.0 / (h * h);
    let mut mat = SymMatrix::zeros(n_grid);

    for i in 0..n_grid {
        let u = -0.5 * width + ((i + 1) as f64) * h;
        let pot = if symmetric_sign_wall {
            // Seam flips B -> -B across the orientation-reversing cycle, generating a symmetric
            // effective V(u) = (k_y - B |u|)^2 (snake-orbit domain wall guiding center!).
            let eff_a = b_field * u.abs();
            (ky - eff_a) * (ky - eff_a)
        } else {
            let eff_a = b_field * u;
            (ky - eff_a) * (ky - eff_a)
        };
        mat.set(i, i, 2.0 * inv_h2 + pot);
        if i + 1 < n_grid {
            mat.set(i, i + 1, -inv_h2);
            mat.set(i + 1, i, -inv_h2);
        }
    }
    let (evals, _) = mat.jacobi_eig(1e-11, 128)?;
    Ok(evals)
}

/// Compute lowest Landau spectrum across longitudinal harmonics `k_y = (2*pi/L) * (r + alpha)`
/// comparing uniform annulus, pseudo-scalar Mobius (symmetry-selected even/odd `(u, y)` sector),
/// and ordinary magnetic Mobius seam wall (`V(u) = (k_y - B|u|)^2`).
pub fn sweep_mobius_landau_levels(
    width: f64,
    length: f64,
    b_values: &[f64],
    n_transverse: usize,
) -> Result<LandauStripReport> {
    if !width.is_finite() || !length.is_finite() || width <= 0.0 || length <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "dimensions".into(),
            reason: "width and length must be positive".into(),
        });
    }
    let mut sweep = Vec::with_capacity(b_values.len());
    for &b_field in b_values {
        let mut ann_all = Vec::new();
        let mut mob_p_all = Vec::new();
        let mut mob_wall_all = Vec::new();
        let mut flux_half_low = f64::INFINITY;

        for r in -6i32..=6i32 {
            let ky_ann = (2.0 * PI / length) * (r as f64);
            let e_ann = solve_transverse_landau_modes(width, n_transverse, ky_ann, b_field, false)?;
            ann_all.extend(e_ann.iter().take(4).copied());

            // Pseudo-scalar uniform B under (u, y) -> (-u, y + L): even parity in (u, y)
            // keeps Dirichlet modes n = 1, 3, ... with r integer (same ground eigenvalue),
            // while flux-half twisted sector shifts k_y -> k_y + pi/L (Aharonov-Bohm half quantum!).
            let ky_half = (2.0 * PI / length) * ((r as f64) + 0.5);
            let e_half = solve_transverse_landau_modes(width, n_transverse, ky_half, b_field, false)?;
            flux_half_low = flux_half_low.min(e_half[0]);
            mob_p_all.extend(e_half.iter().take(4).copied());

            // Ordinary magnetic 2-form flipped across seam -> symmetric guiding wall (k_y - B|u|)^2
            let e_wall = solve_transverse_landau_modes(width, n_transverse, ky_ann, b_field, true)?;
            mob_wall_all.extend(e_wall.iter().take(4).copied());
        }

        ann_all.sort_by(|a, b| a.total_cmp(b));
        mob_p_all.sort_by(|a, b| a.total_cmp(b));
        mob_wall_all.sort_by(|a, b| a.total_cmp(b));

        let ann_low = ann_all[0];
        sweep.push(LandauSweepPoint {
            b_field,
            annulus_lowest_levels: ann_all.into_iter().take(6).collect(),
            mobius_pseudo_uniform_lowest: mob_p_all.into_iter().take(6).collect(),
            mobius_seam_wall_lowest: mob_wall_all.into_iter().take(6).collect(),
            aharonov_bohm_flux_half_gap: flux_half_low - ann_low,
        });
    }

    let snake_state_gap_suppression = if let Some(last) = sweep.last() {
        last.annulus_lowest_levels[0] - last.mobius_seam_wall_lowest[0]
    } else {
        0.0
    };

    Ok(LandauStripReport {
        width,
        length,
        n_transverse,
        sweep,
        snake_state_gap_suppression,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_landau_levels_recover_harmonic_oscillator_scaling_and_ab_gap() {
        let rep = sweep_mobius_landau_levels(1.0, 2.5, &[0.0, 8.0, 20.0], 36).unwrap();
        // At B = 0: lowest Dirichlet mode on W = 1 is pi^2 ~ 9.8696
        let b0 = &rep.sweep[0];
        assert!(
            (b0.annulus_lowest_levels[0] - PI * PI).abs() < 0.05,
            "E0(B=0) = {}",
            b0.annulus_lowest_levels[0]
        );
        // With Aharonov-Bohm half flux pi/L: gap increases by (pi/L)^2 = (pi/2.5)^2 ~ 1.579
        let expected_ab = (PI / 2.5).powi(2);
        assert!(
            (b0.aharonov_bohm_flux_half_gap - expected_ab).abs() < 1e-6,
            "AB gap = {} vs expected {}",
            b0.aharonov_bohm_flux_half_gap,
            expected_ab
        );
        // At large B = 20, bulk Landau level rises monotonically (~ B = 20 vs E0 ~ 20)
        let b20 = rep.sweep.last().unwrap();
        assert!(b20.annulus_lowest_levels[0] > b0.annulus_lowest_levels[0] + 5.0);
    }
}
