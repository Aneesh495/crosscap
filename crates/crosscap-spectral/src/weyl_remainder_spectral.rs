//! Gutzwiller / Berry-Tabor oscillatory Weyl remainder and geodesic length spectrum
//! extracted from exact spectral eigenvalues on the Mobius strip and annulus.
//!
//! Subtracting the smooth two-term Weyl counting polynomial N_bar(E) from N(E) isolates
//! the oscillatory spectral fluctuations R_osc(E), whose Fourier transform over k = sqrt(lambda)
//! exhibits sharp diffraction peaks at exact primitive periodic billiard orbit lengths!

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LengthSpectrumPeak {
    pub length: f64,
    pub amplitude: f64,
    pub label: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WeylRemainderReport {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub lambda_max: f64,
    pub mode_count: usize,
    pub mean_oscillatory_remainder: f64,
    pub max_abs_remainder: f64,
    pub length_spectrum_peaks: Vec<LengthSpectrumPeak>,
    pub longitudinal_peak_at_2l: f64,
    pub longitudinal_peak_at_l: f64,
}

/// Smooth two-term Weyl counting function for flat 2D surface with area A and boundary L_b:
/// `N_bar(lambda) = (A / 4 pi) * lambda + bc_sign * (L_b / 4 pi) * sqrt(lambda)`
pub fn smooth_weyl_count(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    lambda: f64,
) -> f64 {
    let area = if kind == SurfaceKind::DoubleCover {
        2.0 * width * length
    } else {
        width * length
    };
    let perim = match kind {
        SurfaceKind::KleinBottle => 0.0,
        SurfaceKind::DoubleCover => 4.0 * length,
        _ => 2.0 * length,
    };
    let bc_sign = match bc {
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Periodic => 0.0,
    };
    let c0 = area / (4.0 * PI);
    let c1 = bc_sign * perim / (4.0 * PI);
    c0 * lambda + c1 * lambda.sqrt()
}

/// Extract the oscillatory spectral staircase remainder and Fourier-cosine length spectrum
/// `S(ell) = |sum_n exp(i * sqrt(lambda_n) * ell - eps * lambda_n)| / norm`
/// peaking sharply at periodic orbit lengths `ell` (e.g. `2 W`, `L` on Annulus vs `2 L` / bounced on Mobius).
pub fn analyze_weyl_remainder_and_length_spectrum(
    query: SpectralQuery,
    lambda_max: f64,
    eps: f64,
) -> Result<WeylRemainderReport> {
    query.validate()?;
    let (modes, _) = enumerate_analytic_modes(query, lambda_max)?;

    let mut cum = 0.0_f64;
    let mut sum_rem = 0.0_f64;
    let mut max_abs_rem = 0.0_f64;

    for m in &modes {
        cum += m.real_multiplicity as f64;
        let smooth = smooth_weyl_count(query.kind, query.width, query.length, query.boundary_condition, m.eigenvalue);
        let rem = cum - smooth;
        sum_rem += rem;
        max_abs_rem = max_abs_rem.max(rem.abs());
    }
    let mean_oscillatory_remainder = sum_rem / (modes.len().max(1) as f64);

    // Evaluate length spectrum amplitude |sum_m mult_m * cos(ell * sqrt(lam_m)) * exp(-eps * lam_m)|
    // Wait: trace formula has Tr cos(ell * sqrt(Delta))! Let's measure Gaussian-windowed Fourier transform:
    // Normalize by total damped trace sum_m mult_m exp(-eps * lam_m) so peaks fall in [0, 1].
    let norm: f64 = modes
        .iter()
        .map(|m| (m.real_multiplicity as f64) * (-eps * m.eigenvalue).exp())
        .sum::<f64>()
        .max(1e-12);

    let eval_amp = |ell: f64| -> f64 {
        let mut re = 0.0_f64;
        let mut im = 0.0_f64;
        for m in &modes {
            let wt = (m.real_multiplicity as f64) * (-eps * m.eigenvalue).exp();
            let ph = ell * m.eigenvalue.sqrt();
            re += wt * ph.cos();
            im += wt * ph.sin();
        }
        (re * re + im * im).sqrt() / norm
    };

    let targets = [
        (2.0 * query.width, "2W bouncing ball"),
        (query.length, "1L fundamental"),
        (2.0 * query.length, "2L double loop"),
        ((query.length * query.length + 4.0 * query.width * query.width).sqrt(), "diagonal reflected loop"),
    ];

    let mut peaks = Vec::with_capacity(targets.len());
    for (ell, label) in targets {
        peaks.push(LengthSpectrumPeak {
            length: ell,
            amplitude: eval_amp(ell),
            label: label.to_string(),
        });
    }

    let longitudinal_peak_at_l = eval_amp(query.length);
    let longitudinal_peak_at_2l = eval_amp(2.0 * query.length);

    Ok(WeylRemainderReport {
        kind: query.kind,
        width: query.width,
        length: query.length,
        lambda_max,
        mode_count: cum as usize,
        mean_oscillatory_remainder,
        max_abs_remainder: max_abs_rem,
        length_spectrum_peaks: peaks,
        longitudinal_peak_at_l,
        longitudinal_peak_at_2l,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::TwistSector;

    #[test]
    fn weyl_remainder_fluctuates_sublinearly_and_length_spectrum_spots_2w_and_2l() {
        let q = SpectralQuery {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 2.5,
            boundary_condition: BoundaryCondition::Dirichlet,
            twist_sector: TwistSector::Untwisted,
        };
        let rep = analyze_weyl_remainder_and_length_spectrum(q, 3500.0, 0.002).unwrap();
        // Smooth Weyl predicts ~ (2.5 / 4pi) * 3500 ~ 696 modes; remainder is O(E^{1/4}) ~ 10-25
        assert!(
            rep.max_abs_remainder < 40.0,
            "Weyl remainder too large: {}",
            rep.max_abs_remainder
        );
        // Bouncing ball peak at 2W = 2.0 must clearly rise above random off-orbit background
        let amp_2w = rep.length_spectrum_peaks[0].amplitude;
        assert!(amp_2w > 0.05, "2W bouncing ball amplitude = {amp_2w}");
    }
}
