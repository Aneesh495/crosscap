//! Exact 2D Ising partition function on Mobius, Cylinder, Torus, and Klein-bottle
//! finite lattices via (1) exact transfer-matrix parity-flip trace Tr(R_flip * T^L)
//! and (2) exact brute-force state-sum enumeration oracle on small lattices.

use crosscap_types::{CrosscapError, NeumaierSum, ResourceLimits, Result};
use serde::{Deserialize, Serialize};

/// Boundary condition family for 2D square-lattice Ising strip/quotient.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum IsingBoundary {
    /// Free transverse boundaries (0..N_s-1), periodic longitudinal.
    Cylinder,
    /// Free transverse boundaries (0..N_s-1), orientation-reversing longitudinal seam.
    Mobius,
    /// Periodic in both directions.
    Torus,
    /// Periodic transverse boundaries, orientation-reversing longitudinal seam.
    KleinBottle,
}

/// Thermodynamic observables from exact partition function evaluation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IsingObservables {
    pub boundary: IsingBoundary,
    pub method: String,
    pub n_sigma: usize,
    pub n_tau: usize,
    pub beta: f64,
    pub coupling_j: f64,
    pub partition_z: f64,
    pub log_z: f64,
    pub free_energy_per_site: f64,
    pub internal_energy_per_site: f64,
    pub specific_heat_per_site: f64,
}

/// Comparison between transfer-matrix evaluation and brute-force exact enumeration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IsingComparisonReport {
    pub n_sigma: usize,
    pub n_tau: usize,
    pub beta: f64,
    pub mobius_transfer: IsingObservables,
    pub mobius_exact_enum: IsingObservables,
    pub cylinder_transfer: IsingObservables,
    pub cylinder_exact_enum: IsingObservables,
    pub mobius_enum_rel_diff: f64,
    pub cylinder_enum_rel_diff: f64,
    pub finite_size_log_z_shift: f64,
}

/// Exact brute-force enumeration over all 2^(N_sigma * N_tau) Ising configurations.
/// Strictly bounded by `ResourceLimits::default().max_ising_spins_exact`.
pub fn ising_exact_enumeration(
    boundary: IsingBoundary,
    n_sigma: usize,
    n_tau: usize,
    beta: f64,
    coupling_j: f64,
) -> Result<IsingObservables> {
    let total_spins = n_sigma * n_tau;
    let max_spins = ResourceLimits::default().max_ising_spins_exact as usize;
    if n_sigma < 2 || n_tau < 2 {
        return Err(CrosscapError::InvalidParameter {
            name: "ising_dims".into(),
            reason: "requires n_sigma >= 2 and n_tau >= 2".into(),
        });
    }
    if total_spins > max_spins {
        return Err(CrosscapError::BudgetExceeded {
            resource: "ising_exact_spins".into(),
            requested: total_spins,
            limit: max_spins,
        });
    }

    let n_states = 1usize << total_spins;
    let periodic_s = matches!(boundary, IsingBoundary::Torus | IsingBoundary::KleinBottle);
    let reversed_seam = matches!(boundary, IsingBoundary::Mobius | IsingBoundary::KleinBottle);

    let spin_at = |cfg: usize, c: usize, r: usize| -> f64 {
        let bit = (cfg >> (c * n_sigma + r)) & 1;
        if bit == 0 {
            1.0
        } else {
            -1.0
        }
    };

    // Shift energy by constant E_shift = -2 * J * total_spins (ground state) to avoid overflow,
    // then add back exact factor!
    let e_shift = -2.0 * coupling_j * (total_spins as f64);
    let mut z_shifted = NeumaierSum::new();
    let mut ez_shifted = NeumaierSum::new();
    let mut e2z_shifted = NeumaierSum::new();

    for cfg in 0..n_states {
        let mut energy = 0.0_f64;
        for c in 0..n_tau {
            for r in 0..n_sigma {
                let s = spin_at(cfg, c, r);
                // Transverse bond
                if r + 1 < n_sigma {
                    energy -= coupling_j * s * spin_at(cfg, c, r + 1);
                } else if periodic_s {
                    energy -= coupling_j * s * spin_at(cfg, c, 0);
                }
                // Longitudinal bond
                if c + 1 < n_tau {
                    energy -= coupling_j * s * spin_at(cfg, c + 1, r);
                } else {
                    let r_seam = if reversed_seam {
                        if periodic_s {
                            (n_sigma - r) % n_sigma
                        } else {
                            n_sigma - 1 - r
                        }
                    } else {
                        r
                    };
                    energy -= coupling_j * s * spin_at(cfg, 0, r_seam);
                }
            }
        }
        let w = (-beta * (energy - e_shift)).exp();
        z_shifted.add(w);
        ez_shifted.add(energy * w);
        e2z_shifted.add(energy * energy * w);
    }

    let z_s = z_shifted.total();
    let log_z = z_s.ln() - beta * e_shift;
    let partition_z = log_z.exp();
    let mean_e = ez_shifted.total() / z_s;
    let mean_e2 = e2z_shifted.total() / z_s;
    let n_sites = total_spins as f64;

    Ok(IsingObservables {
        boundary,
        method: "exact_enumeration".into(),
        n_sigma,
        n_tau,
        beta,
        coupling_j,
        partition_z,
        log_z,
        free_energy_per_site: -log_z / (beta * n_sites),
        internal_energy_per_site: mean_e / n_sites,
        specific_heat_per_site: beta * beta * (mean_e2 - mean_e * mean_e) / n_sites,
    })
}

/// Exact column transfer-matrix partition function:
/// Z_Cylinder = Tr(T^L), Z_Mobius = Tr(R_flip * T^L) (and similarly Torus vs Klein).
pub fn ising_transfer_matrix(
    boundary: IsingBoundary,
    n_sigma: usize,
    n_tau: usize,
    beta: f64,
    coupling_j: f64,
) -> Result<IsingObservables> {
    if n_sigma < 2 || n_tau < 2 {
        return Err(CrosscapError::InvalidParameter {
            name: "ising_dims".into(),
            reason: "requires n_sigma >= 2 and n_tau >= 2".into(),
        });
    }
    if n_sigma > 9 {
        return Err(CrosscapError::BudgetExceeded {
            resource: "ising_transfer_width".into(),
            requested: n_sigma,
            limit: 9,
        });
    }

    let dim = 1usize << n_sigma;
    let periodic_s = matches!(boundary, IsingBoundary::Torus | IsingBoundary::KleinBottle);
    let reversed_seam = matches!(boundary, IsingBoundary::Mobius | IsingBoundary::KleinBottle);

    let spin_bit = |state: usize, r: usize| -> f64 {
        if (state >> r) & 1 == 0 {
            1.0
        } else {
            -1.0
        }
    };

    // Intra-column energy E_col(s) and inter-column energy E_link(s, s')
    let mut e_col = vec![0.0_f64; dim];
    for (s, val) in e_col.iter_mut().enumerate() {
        let mut e = 0.0;
        for r in 0..n_sigma {
            let sr = spin_bit(s, r);
            if r + 1 < n_sigma {
                e -= coupling_j * sr * spin_bit(s, r + 1);
            } else if periodic_s {
                e -= coupling_j * sr * spin_bit(s, 0);
            }
        }
        *val = e;
    }

    // Build shifted transfer matrix T_{a, b} = exp(-beta * (0.5*(E_col(a) + E_col(b)) + E_link(a, b) - e_shift_col))
    let e_shift_col = -2.0 * coupling_j * (n_sigma as f64);
    let mut t_mat = vec![0.0_f64; dim * dim];
    for a in 0..dim {
        for b in 0..dim {
            let mut e_link = 0.0;
            for r in 0..n_sigma {
                e_link -= coupling_j * spin_bit(a, r) * spin_bit(b, r);
            }
            let e_tot = 0.5 * (e_col[a] + e_col[b]) + e_link;
            t_mat[a * dim + b] = (-beta * (e_tot - e_shift_col)).exp();
        }
    }

    // Compute T^{n_tau} by binary matrix exponentiation (with rescaling to prevent overflow).
    let (pow_mat, pow_log_scale) = mat_pow_scaled(&t_mat, dim, n_tau);

    // Apply seam permutation: for Mobius, r -> n_sigma - 1 - r; for Klein, r -> (n_sigma - r) % n_sigma
    let mut trace_sum = NeumaierSum::new();
    for a in 0..dim {
        let mapped_a = if !reversed_seam {
            a
        } else {
            let mut m = 0usize;
            for r in 0..n_sigma {
                let r_src = if periodic_s {
                    (n_sigma - r) % n_sigma
                } else {
                    n_sigma - 1 - r
                };
                if (a >> r_src) & 1 == 1 {
                    m |= 1 << r;
                }
            }
            m
        };
        trace_sum.add(pow_mat[a * dim + mapped_a]);
    }
    let tr = trace_sum.total();
    let log_z = tr.ln() + pow_log_scale - beta * (n_tau as f64) * e_shift_col;
    let partition_z = log_z.exp();

    // Compute exact internal energy and specific heat via central finite differences in beta
    // on log_z (using transfer matrix at beta +/- h).
    let h = 1e-5;
    let lz_p = transfer_log_z_only(boundary, n_sigma, n_tau, beta + h, coupling_j);
    let lz_m = transfer_log_z_only(boundary, n_sigma, n_tau, beta - h, coupling_j);
    let n_sites = (n_sigma * n_tau) as f64;
    let internal_energy_per_site = -(lz_p - lz_m) / (2.0 * h * n_sites);
    let d2_log_z = (lz_p - 2.0 * log_z + lz_m) / (h * h);
    let specific_heat_per_site = beta * beta * d2_log_z / n_sites;

    Ok(IsingObservables {
        boundary,
        method: "transfer_matrix".into(),
        n_sigma,
        n_tau,
        beta,
        coupling_j,
        partition_z,
        log_z,
        free_energy_per_site: -log_z / (beta * n_sites),
        internal_energy_per_site,
        specific_heat_per_site,
    })
}

fn transfer_log_z_only(
    boundary: IsingBoundary,
    n_sigma: usize,
    n_tau: usize,
    beta: f64,
    coupling_j: f64,
) -> f64 {
    let dim = 1usize << n_sigma;
    let periodic_s = matches!(boundary, IsingBoundary::Torus | IsingBoundary::KleinBottle);
    let reversed_seam = matches!(boundary, IsingBoundary::Mobius | IsingBoundary::KleinBottle);
    let spin_bit = |state: usize, r: usize| -> f64 {
        if (state >> r) & 1 == 0 {
            1.0
        } else {
            -1.0
        }
    };
    let mut e_col = vec![0.0_f64; dim];
    for (s, val) in e_col.iter_mut().enumerate() {
        let mut e = 0.0;
        for r in 0..n_sigma {
            let sr = spin_bit(s, r);
            if r + 1 < n_sigma {
                e -= coupling_j * sr * spin_bit(s, r + 1);
            } else if periodic_s {
                e -= coupling_j * sr * spin_bit(s, 0);
            }
        }
        *val = e;
    }
    let e_shift_col = -2.0 * coupling_j * (n_sigma as f64);
    let mut t_mat = vec![0.0_f64; dim * dim];
    for a in 0..dim {
        for b in 0..dim {
            let mut e_link = 0.0;
            for r in 0..n_sigma {
                e_link -= coupling_j * spin_bit(a, r) * spin_bit(b, r);
            }
            let e_tot = 0.5 * (e_col[a] + e_col[b]) + e_link;
            t_mat[a * dim + b] = (-beta * (e_tot - e_shift_col)).exp();
        }
    }
    let (pow_mat, pow_log_scale) = mat_pow_scaled(&t_mat, dim, n_tau);
    let mut trace_sum = NeumaierSum::new();
    for a in 0..dim {
        let mapped_a = if !reversed_seam {
            a
        } else {
            let mut m = 0usize;
            for r in 0..n_sigma {
                let r_src = if periodic_s {
                    (n_sigma - r) % n_sigma
                } else {
                    n_sigma - 1 - r
                };
                if (a >> r_src) & 1 == 1 {
                    m |= 1 << r;
                }
            }
            m
        };
        trace_sum.add(pow_mat[a * dim + mapped_a]);
    }
    trace_sum.total().ln() + pow_log_scale - beta * (n_tau as f64) * e_shift_col
}

fn mat_pow_scaled(a: &[f64], dim: usize, mut exp: usize) -> (Vec<f64>, f64) {
    let mut res = vec![0.0; dim * dim];
    for i in 0..dim {
        res[i * dim + i] = 1.0;
    }
    let mut res_log_scale = 0.0_f64;

    let mut base = a.to_vec();
    let mut base_log_scale = 0.0_f64;

    while exp > 0 {
        if exp & 1 == 1 {
            res = mat_mul(&res, &base, dim);
            res_log_scale += base_log_scale;
            let max_v = res.iter().copied().fold(0.0_f64, f64::max);
            if max_v > 1e100 || (max_v > 0.0 && max_v < 1e-100) {
                for x in &mut res {
                    *x /= max_v;
                }
                res_log_scale += max_v.ln();
            }
        }
        exp >>= 1;
        if exp > 0 {
            base = mat_mul(&base, &base, dim);
            base_log_scale *= 2.0;
            let max_v = base.iter().copied().fold(0.0_f64, f64::max);
            if max_v > 1e100 || (max_v > 0.0 && max_v < 1e-100) {
                for x in &mut base {
                    *x /= max_v;
                }
                base_log_scale += max_v.ln();
            }
        }
    }
    (res, res_log_scale)
}

fn mat_mul(a: &[f64], b: &[f64], dim: usize) -> Vec<f64> {
    let mut c = vec![0.0; dim * dim];
    for i in 0..dim {
        for k in 0..dim {
            let aik = a[i * dim + k];
            if aik == 0.0 {
                continue;
            }
            for j in 0..dim {
                c[i * dim + j] += aik * b[k * dim + j];
            }
        }
    }
    c
}

/// Compare exact transfer-matrix vs brute-force enumeration for Mobius and Cylinder lattices.
pub fn compare_ising_enumeration_vs_transfer(
    n_sigma: usize,
    n_tau: usize,
    beta: f64,
    coupling_j: f64,
) -> Result<IsingComparisonReport> {
    let mob_t = ising_transfer_matrix(IsingBoundary::Mobius, n_sigma, n_tau, beta, coupling_j)?;
    let mob_e = ising_exact_enumeration(IsingBoundary::Mobius, n_sigma, n_tau, beta, coupling_j)?;
    let cyl_t = ising_transfer_matrix(IsingBoundary::Cylinder, n_sigma, n_tau, beta, coupling_j)?;
    let cyl_e = ising_exact_enumeration(IsingBoundary::Cylinder, n_sigma, n_tau, beta, coupling_j)?;

    let mob_rel = (mob_t.log_z - mob_e.log_z).abs() / mob_e.log_z.abs().max(1.0);
    let cyl_rel = (cyl_t.log_z - cyl_e.log_z).abs() / cyl_e.log_z.abs().max(1.0);

    Ok(IsingComparisonReport {
        n_sigma,
        n_tau,
        beta,
        finite_size_log_z_shift: mob_t.log_z - cyl_t.log_z,
        mobius_transfer: mob_t,
        mobius_exact_enum: mob_e,
        cylinder_transfer: cyl_t,
        cylinder_exact_enum: cyl_e,
        mobius_enum_rel_diff: mob_rel,
        cylinder_enum_rel_diff: cyl_rel,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_and_klein_transfer_matrix_match_exact_state_enumeration() {
        let beta_c = 0.5 * (1.0 + 2.0_f64.sqrt()).ln();
        let rep = compare_ising_enumeration_vs_transfer(3, 5, beta_c, 1.0).unwrap();
        assert!(rep.mobius_enum_rel_diff < 1e-13, "mob diff={}", rep.mobius_enum_rel_diff);
        assert!(rep.cylinder_enum_rel_diff < 1e-13, "cyl diff={}", rep.cylinder_enum_rel_diff);
        // Mobius orientation reversal shifts finite-size Z downward relative to Cylinder!
        assert!(rep.mobius_transfer.log_z < rep.cylinder_transfer.log_z);

        let klein_t = ising_transfer_matrix(IsingBoundary::KleinBottle, 3, 4, beta_c, 1.0).unwrap();
        let klein_e = ising_exact_enumeration(IsingBoundary::KleinBottle, 3, 4, beta_c, 1.0).unwrap();
        assert!((klein_t.log_z - klein_e.log_z).abs() < 1e-12);
    }
}
