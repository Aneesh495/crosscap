//! Kronecker limit formula and local diagonal heat-kernel spatial profile K(t; sigma, sigma)
//! on flat Mobius strips, demonstrating how crosscap seam parity modifies local zero-point density
//! near the centerline (sigma = W/2) vs boundary (sigma = 0, W).

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};

/// Sample of local diagonal heat-kernel density `K(t; sigma, tau)` across transverse width.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LocalHeatProfilePoint {
    pub sigma: f64,
    pub mobius_local_k: f64,
    pub annulus_local_k: f64,
    pub crosscap_correction: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LocalHeatProfileReport {
    pub width: f64,
    pub length: f64,
    pub t: f64,
    pub integrated_mobius_trace: f64,
    pub integrated_annulus_trace: f64,
    pub profile: Vec<LocalHeatProfilePoint>,
}

/// Evaluate exact spatial diagonal heat kernel K_M(t; sigma) and K_A(t; sigma) via mode eigenfunctions
/// |phi_{n,r}(sigma, tau)|^2 averaged longitudinally (uniform in tau due to continuous tau-translation symmetry!).
/// Notice that unlike Annulus (constant factor 1/L longitudinally), the Mobius strip's reflection coupling
/// concentrates parity-projected twisted crosscap images strongly near sigma = W/2!
pub fn compute_local_heat_profile(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    t: f64,
    num_samples: usize,
) -> Result<LocalHeatProfileReport> {
    if width <= 0.0 || length <= 0.0 || t <= 0.0 || num_samples < 5 {
        return Err(CrosscapError::InvalidParameter {
            name: "local_heat_profile".into(),
            reason: "requires width > 0, length > 0, t > 0, num_samples >= 5".into(),
        });
    }
    let eta = twist.sign_f64() as i32;
    let max_n = 48usize;
    let max_r = 48usize;

    let mut profile = Vec::with_capacity(num_samples);
    let mut sum_mob = 0.0_f64;
    let mut sum_ann = 0.0_f64;

    for i in 0..num_samples {
        let sigma = (i as f64 + 0.5) * width / (num_samples as f64);
        let mut k_mob = 0.0_f64;
        let mut k_ann = 0.0_f64;

        let n_start = match bc {
            BoundaryCondition::Dirichlet => 1usize,
            BoundaryCondition::Neumann => 0usize,
            BoundaryCondition::Periodic => 0usize,
        };
        for n in n_start..=max_n {
            let k_s = (n as f64) * PI / width;
            let phi_s2 = match bc {
                BoundaryCondition::Dirichlet => {
                    let s = (k_s * sigma).sin();
                    (2.0 / width) * s * s
                }
                BoundaryCondition::Neumann => {
                    if n == 0 {
                        1.0 / width
                    } else {
                        let c = (k_s * sigma).cos();
                        (2.0 / width) * c * c
                    }
                }
                BoundaryCondition::Periodic => 1.0 / width,
            };
            let parity = match bc {
                BoundaryCondition::Dirichlet => {
                    if (n - 1) % 2 == 0 { 1 } else { -1 }
                }
                BoundaryCondition::Neumann | BoundaryCondition::Periodic => {
                    if n % 2 == 0 { 1 } else { -1 }
                }
            };

            // Sum over longitudinal modes r in Z (note uniform |psi_r(tau)|^2 = 1/L)
            for r in -(max_r as i32)..=(max_r as i32) {
                let k_t_mob = (r as f64) * PI / length;
                let w_mob = phi_s2 / length * (-(k_s * k_s + k_t_mob * k_t_mob) * t).exp();
                let target_parity = if r.rem_euclid(2) == 0 { eta } else { -eta };
                if parity == target_parity {
                    k_mob += w_mob;
                }

                let k_t_ann = (r as f64) * 2.0 * PI / length;
                k_ann += (phi_s2 / length) * (-(k_s * k_s + k_t_ann * k_t_ann) * t).exp();
            }
        }

        // Spatial density per unit tau, integrated along longitudinal L -> L * density(sigma)
        let line_mob = length * k_mob;
        let line_ann = length * k_ann;
        sum_mob += line_mob * (width / num_samples as f64);
        sum_ann += line_ann * (width / num_samples as f64);

        profile.push(LocalHeatProfilePoint {
            sigma,
            mobius_local_k: line_mob,
            annulus_local_k: line_ann,
            crosscap_correction: line_mob - line_ann,
        });
    }

    let _ = SurfaceKind::Mobius;
    Ok(LocalHeatProfileReport {
        width,
        length,
        t,
        integrated_mobius_trace: sum_mob,
        integrated_annulus_trace: sum_ann,
        profile,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analytic_modes::SpectralQuery;
    use crate::heat_kernel::heat_trace_cover_images_f64;

    #[test]
    fn spatial_heat_integral_recovers_global_trace_and_dirichlet_vanishes_at_edges() {
        let rep = compute_local_heat_profile(
            1.0,
            2.5,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
            0.5,
            64,
        )
        .unwrap();
        let ref_mob = heat_trace_cover_images_f64(
            SpectralQuery {
                kind: SurfaceKind::Mobius,
                width: 1.0,
                length: 2.5,
                boundary_condition: BoundaryCondition::Dirichlet,
                twist_sector: TwistSector::Untwisted,
            },
            0.5,
        )
        .unwrap();
        assert!(
            (rep.integrated_mobius_trace - ref_mob).abs() / ref_mob < 1e-4,
            "integral {} vs global {}",
            rep.integrated_mobius_trace,
            ref_mob
        );
        // Dirichlet local kernel peaks in interior while approaching 0 near boundary walls,
        // and symmetric (n odd) modes cancel Annulus leaving n=2 crosscap peak near quarter width W/4.
        let quarter_idx = rep.profile.len() / 4;
        assert!(rep.profile[quarter_idx].mobius_local_k > rep.profile[0].mobius_local_k);
        assert!(
            rep.profile[quarter_idx].crosscap_correction.abs()
                > rep.profile[0].crosscap_correction.abs()
        );
    }
}
