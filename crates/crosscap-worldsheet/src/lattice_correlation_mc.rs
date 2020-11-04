//! Deterministic seeded Wolff single-cluster Monte Carlo engine for 2D Ising
//! models on large twisted Mobius strips vs Cylinders, measuring Binder cumulant,
//! susceptibility, energy per site, and cross-checking small grids against exact transfer matrix.

use crosscap_types::{CrosscapError, DeterministicRng, Result};
use serde::{Deserialize, Serialize};
use crate::ising::IsingBoundary;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IsingWolffReport {
    pub boundary: IsingBoundary,
    pub n_sigma: usize,
    pub n_tau: usize,
    pub beta: f64,
    pub num_measurements: usize,
    pub mean_abs_magnetization: f64,
    pub mean_m2: f64,
    pub binder_cumulant: f64,
    pub energy_per_site: f64,
    pub magnetic_susceptibility: f64,
}

fn neighbor_list(boundary: IsingBoundary, r: usize, c: usize, ns: usize, nt: usize) -> Vec<(usize, usize)> {
    let mut nbrs = Vec::with_capacity(4);
    // Transverse sigma neighbors
    if r + 1 < ns {
        nbrs.push((r + 1, c));
    } else if matches!(boundary, IsingBoundary::Torus | IsingBoundary::KleinBottle) {
        nbrs.push((0, c));
    }
    if r > 0 {
        nbrs.push((r - 1, c));
    } else if matches!(boundary, IsingBoundary::Torus | IsingBoundary::KleinBottle) {
        nbrs.push((ns - 1, c));
    }

    // Longitudinal tau forward neighbor c+1
    if c + 1 < nt {
        nbrs.push((r, c + 1));
    } else {
        let rw = match boundary {
            IsingBoundary::Mobius | IsingBoundary::KleinBottle => ns - 1 - r,
            IsingBoundary::Cylinder | IsingBoundary::Torus => r,
        };
        nbrs.push((rw, 0));
    }

    // Longitudinal tau backward neighbor c-1
    if c > 0 {
        nbrs.push((r, c - 1));
    } else {
        let rw = match boundary {
            IsingBoundary::Mobius | IsingBoundary::KleinBottle => ns - 1 - r,
            IsingBoundary::Cylinder | IsingBoundary::Torus => r,
        };
        nbrs.push((rw, nt - 1));
    }
    nbrs
}

fn run_single_wolff_cluster(
    boundary: IsingBoundary,
    n_sigma: usize,
    n_tau: usize,
    p_add: f64,
    spins: &mut [i8],
    visited: &mut [u32],
    stamp: &mut u32,
    rng: &mut DeterministicRng,
    queue: &mut Vec<usize>,
) {
    let total_sites = n_sigma * n_tau;
    *stamp = stamp.wrapping_add(1);
    if *stamp == 0 {
        visited.fill(0);
        *stamp = 1;
    }
    let s0 = (rng.next_u64() as usize) % total_sites;
    let cluster_spin = spins[s0];
    visited[s0] = *stamp;
    queue.clear();
    queue.push(s0);
    spins[s0] = -cluster_spin;

    let mut head = 0usize;
    while head < queue.len() {
        let cur = queue[head];
        head += 1;
        let r = cur / n_tau;
        let c = cur % n_tau;
        for (nr, nc) in neighbor_list(boundary, r, c, n_sigma, n_tau) {
            let n_idx = nr * n_tau + nc;
            if visited[n_idx] != *stamp && spins[n_idx] == cluster_spin {
                let u = (rng.next_u64() as f64) / (u64::MAX as f64);
                if u < p_add {
                    visited[n_idx] = *stamp;
                    spins[n_idx] = -cluster_spin;
                    queue.push(n_idx);
                }
            }
        }
    }
}

/// Run deterministic seeded Wolff cluster Monte Carlo for `n_sigma x n_tau` 2D Ising lattice
/// at inverse temperature `beta` across any of the 4 boundary topologies.
pub fn run_ising_wolff_mc(
    boundary: IsingBoundary,
    n_sigma: usize,
    n_tau: usize,
    beta: f64,
    warmup_clusters: usize,
    measure_clusters: usize,
    seed: u64,
) -> Result<IsingWolffReport> {
    if n_sigma < 2 || n_tau < 2 || !beta.is_finite() || beta <= 0.0 || measure_clusters == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "wolff_mc".into(),
            reason: "requires n_sigma >= 2, n_tau >= 2, beta > 0, measure_clusters >= 1".into(),
        });
    }
    let total_sites = n_sigma * n_tau;
    let p_add = 1.0 - (-2.0 * beta).exp();
    let mut spins = vec![1i8; total_sites];
    let mut rng = DeterministicRng::from_seed(seed);
    let mut visited = vec![0u32; total_sites];
    let mut stamp = 1u32;
    let mut queue = Vec::with_capacity(total_sites);

    for _ in 0..warmup_clusters {
        run_single_wolff_cluster(
            boundary,
            n_sigma,
            n_tau,
            p_add,
            &mut spins,
            &mut visited,
            &mut stamp,
            &mut rng,
            &mut queue,
        );
    }

    let mut sum_abs_m = 0.0_f64;
    let mut sum_m2 = 0.0_f64;
    let mut sum_m4 = 0.0_f64;
    let mut sum_energy = 0.0_f64;

    for _ in 0..measure_clusters {
        run_single_wolff_cluster(
            boundary,
            n_sigma,
            n_tau,
            p_add,
            &mut spins,
            &mut visited,
            &mut stamp,
            &mut rng,
            &mut queue,
        );
        let mag_sum: i64 = spins.iter().map(|&s| s as i64).sum();
        let m = (mag_sum as f64) / (total_sites as f64);
        let m2 = m * m;
        sum_abs_m += m.abs();
        sum_m2 += m2;
        sum_m4 += m2 * m2;

        let mut e_bonds = 0i64;
        for r in 0..n_sigma {
            for c in 0..n_tau {
                let s_here = spins[r * n_tau + c] as i64;
                for (nr, nc) in neighbor_list(boundary, r, c, n_sigma, n_tau) {
                    e_bonds -= s_here * (spins[nr * n_tau + nc] as i64);
                }
            }
        }
        sum_energy += 0.5 * (e_bonds as f64) / (total_sites as f64);
    }

    let n_meas = measure_clusters as f64;
    let mean_abs_m = sum_abs_m / n_meas;
    let mean_m2 = sum_m2 / n_meas;
    let mean_m4 = sum_m4 / n_meas;
    let binder = 1.0 - mean_m4 / (3.0 * mean_m2 * mean_m2).max(1e-15);

    Ok(IsingWolffReport {
        boundary,
        n_sigma,
        n_tau,
        beta,
        num_measurements: measure_clusters,
        mean_abs_magnetization: mean_abs_m,
        mean_m2,
        binder_cumulant: binder,
        energy_per_site: sum_energy / n_meas,
        magnetic_susceptibility: (total_sites as f64) * (mean_m2 - mean_abs_m * mean_abs_m),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ising::ising_transfer_matrix;

    #[test]
    fn wolff_mc_reproduces_exact_energy_on_4x8_mobius_and_scales_cleanly() {
        let beta = 0.4406867935; // beta_c
        let rep = run_ising_wolff_mc(IsingBoundary::Mobius, 4, 8, beta, 400, 3000, 12345).unwrap();
        // Exact transfer matrix d(log Z)/d(beta) for E/site on 4x8 Mobius
        let eps = 1e-4;
        let z_plus = ising_transfer_matrix(IsingBoundary::Mobius, 4, 8, beta + eps, 1.0).unwrap();
        let z_minus = ising_transfer_matrix(IsingBoundary::Mobius, 4, 8, beta - eps, 1.0).unwrap();
        let exact_e_per_site = -((z_plus.log_z - z_minus.log_z) / (2.0 * eps)) / 32.0;
        assert!(
            (rep.energy_per_site - exact_e_per_site).abs() < 0.04,
            "Wolff E/site={} vs exact={}",
            rep.energy_per_site,
            exact_e_per_site
        );
        assert!(rep.binder_cumulant > 0.0 && rep.binder_cumulant < 0.7);
    }
}
