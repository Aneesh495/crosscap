//! Isometric and extrinsic deformation sweeps tracking Willmore energy,
//! flatness deviation, and Gauss-Bonnet invariance across twist and aspect families.

use crosscap_types::Result;
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::extrinsic_flows::verify_gauss_bonnet_and_willmore;
use crate::quotient::QuotientDomain;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DeformationSample {
    pub parameter: f64,
    pub willmore_energy: f64,
    pub euler_defect: f64,
    pub max_flatness_deviation: f64,
    pub min_metric_det: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DeformationSweepReport {
    pub samples: Vec<DeformationSample>,
    pub max_euler_defect: f64,
    pub min_willmore_energy: f64,
}

/// Evaluate Willmore bending energy and Gauss-Bonnet defect along major radius expansion `R`.
pub fn sweep_radius_deformation(
    domain: QuotientDomain,
    half_twists: i32,
    radii: &[f64],
    n_sigma: usize,
    n_tau: usize,
) -> Result<DeformationSweepReport> {
    let mut samples = Vec::with_capacity(radii.len());
    let mut max_euler_defect = 0.0f64;
    let mut min_willmore_energy = f64::INFINITY;

    for &r in radii {
        let prof = EmbeddingProfile::TwistedBand {
            major_radius: r,
            half_twists,
        };
        let diag = prof.diagnose(domain, n_sigma, n_tau)?;
        let gb = verify_gauss_bonnet_and_willmore(domain, prof, n_sigma, n_tau)?;
        max_euler_defect = max_euler_defect.max(gb.gauss_bonnet_error.abs());
        min_willmore_energy = min_willmore_energy.min(gb.willmore_bending_energy);
        samples.push(DeformationSample {
            parameter: r,
            willmore_energy: gb.willmore_bending_energy,
            euler_defect: gb.gauss_bonnet_error,
            max_flatness_deviation: diag.max_flatness_deviation,
            min_metric_det: diag.min_metric_det,
        });
    }

    Ok(DeformationSweepReport {
        samples,
        max_euler_defect,
        min_willmore_energy,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::{Length, SeamOrientation, SurfaceKind, Width};

    #[test]
    fn radius_expansion_preserves_gauss_bonnet_and_relaxes_bending_energy() {
        let dom = QuotientDomain::new(
            SurfaceKind::Mobius,
            Width::new(0.4).unwrap(),
            Length::new(std::f64::consts::TAU).unwrap(),
            SeamOrientation::Reversed,
            0.0,
        )
        .unwrap();
        let sweep = sweep_radius_deformation(dom, 1, &[1.0, 1.5, 2.5, 4.0], 8, 24).unwrap();
        assert!(sweep.max_euler_defect < 1e-2, "euler defect = {}", sweep.max_euler_defect);
        let first_w = sweep.samples.first().unwrap().willmore_energy;
        let last_w = sweep.samples.last().unwrap().willmore_energy;
        assert!(last_w < first_w, "larger radius relaxes mean curvature: {first_w} -> {last_w}");
    }
}
