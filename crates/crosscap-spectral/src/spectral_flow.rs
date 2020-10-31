//! Aharonov-Bohm / continuous U(1) seam-holonomy spectral flow
//! u(sigma, L) = e^{i theta} u(W - sigma, 0) for theta in [0, 2*pi],
//! tracking continuous eigenvalue branches connecting Untwisted (theta = 0)
//! to Twisted (theta = pi) boundary sectors and verifying 2*pi spectral flow periodicity.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, Result};
use serde::{Deserialize, Serialize};

/// Spectral flow sample at phase theta in [0, 2*pi].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpectralFlowSample {
    pub theta: f64,
    pub lowest_eigenvalues: Vec<f64>,
    pub spectral_sum_top_6: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpectralFlowReport {
    pub width: f64,
    pub length: f64,
    pub boundary_condition: BoundaryCondition,
    pub samples: Vec<SpectralFlowSample>,
    pub untwisted_ground: f64,
    pub twisted_ground: f64,
    pub endpoint_periodicity_diff: f64,
}

/// Evaluate exact analytical spectral flow of `-Delta` on the Mobius strip of `(width, length)`
/// as longitudinal boundary phase `theta` varies in `[0, 2*pi]`.
/// Under reflection `u(W-s, 0) = p * u(s, 0)` with transverse parity `p in {+1, -1}`,
/// longitudinal wavefunctions satisfy `e^{i k_tau L} = p * e^{i theta}`, so
/// `k_tau = (2*pi*m + phi_p(theta)) / L` with `phi_{+1}(theta) = theta`, `phi_{-1}(theta) = theta + pi`!
/// At `theta = 0`, `phi_{+1}=0, phi_{-1}=pi` (Untwisted!). At `theta = pi`, `phi_{+1}=pi, phi_{-1}=2*pi = 0` (Twisted!).
pub fn evaluate_mobius_spectral_flow(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    num_steps: usize,
) -> Result<SpectralFlowReport> {
    if width <= 0.0 || length <= 0.0 || num_steps < 4 || bc == BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "spectral_flow".into(),
            reason: "requires Dirichlet/Neumann Mobius with positive width/length and num_steps >= 4".into(),
        });
    }
    let n_start = match bc {
        BoundaryCondition::Dirichlet => 1usize,
        BoundaryCondition::Neumann => 0usize,
        BoundaryCondition::Periodic => 0usize,
    };

    let mut samples = Vec::with_capacity(num_steps + 1);
    for step in 0..=num_steps {
        let theta = 2.0 * PI * (step as f64) / (num_steps as f64);
        let mut evals = Vec::new();
        for n in n_start..=10 {
            let k_s = (n as f64) * PI / width;
            let p = match bc {
                BoundaryCondition::Dirichlet => {
                    if (n - 1) % 2 == 0 { 1 } else { -1 }
                }
                BoundaryCondition::Neumann => {
                    if n % 2 == 0 { 1 } else { -1 }
                }
                BoundaryCondition::Periodic => 1,
            };
            let shift = if p > 0 { theta } else { theta + PI };
            for m in -10i32..=10i32 {
                let k_t = (2.0 * PI * (m as f64) + shift) / length;
                evals.push(k_s * k_s + k_t * k_t);
            }
        }
        evals.sort_by(|a, b| a.partial_cmp(b).unwrap());
        evals.truncate(6);
        let sum6: f64 = evals.iter().sum();
        samples.push(SpectralFlowSample {
            theta,
            lowest_eigenvalues: evals,
            spectral_sum_top_6: sum6,
        });
    }

    let untwisted_ground = samples.first().unwrap().lowest_eigenvalues[0];
    // Closest sample to theta = pi
    let mid = &samples[num_steps / 2];
    let twisted_ground = mid.lowest_eigenvalues[0];
    let end = samples.last().unwrap().lowest_eigenvalues[0];

    Ok(SpectralFlowReport {
        width,
        length,
        boundary_condition: bc,
        samples,
        untwisted_ground,
        twisted_ground,
        endpoint_periodicity_diff: (untwisted_ground - end).abs(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spectral_flow_connects_untwisted_to_twisted_with_exact_two_pi_periodicity() {
        let dir = evaluate_mobius_spectral_flow(1.0, 3.0, BoundaryCondition::Dirichlet, 16).unwrap();
        assert!(dir.endpoint_periodicity_diff < 1e-12);
        // Untwisted ground = pi^2, Twisted ground = pi^2 + (pi/3)^2 (or n=2 zero mode if shorter)
        assert!((dir.untwisted_ground - PI * PI).abs() < 1e-12);
        assert!(dir.twisted_ground > dir.untwisted_ground);

        let neu = evaluate_mobius_spectral_flow(1.0, 3.0, BoundaryCondition::Neumann, 16).unwrap();
        assert!(neu.untwisted_ground.abs() < 1e-12);
        assert!(neu.twisted_ground > 0.5);
    }
}
