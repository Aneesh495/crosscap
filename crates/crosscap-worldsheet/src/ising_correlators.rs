//! Exact 2-point spin-spin correlation function <sigma_{r1,0} sigma_{r2,dt}>
//! and parity-sector transfer matrix eigenvalue spectrum on Mobius vs Cylinder Ising lattices.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::ising::IsingBoundary;

/// Two-point spin correlation comparison between Mobius and Cylinder lattices.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IsingSpinCorrelatorReport {
    pub n_sigma: usize,
    pub n_tau: usize,
    pub beta: f64,
    pub row_1: usize,
    pub row_2: usize,
    pub separation_dtau: usize,
    pub mobius_spin_corr: f64,
    pub cylinder_spin_corr: f64,
    pub correlation_shift: f64,
}

/// Compute exact 2-point spin-spin correlation function <sigma(r1, 0) sigma(r2, dt)>
/// via transfer matrix insertion Tr(R * S_{r1} * T^{dt} * S_{r2} * T^{L - dt}) / Z!
pub fn compute_ising_spin_correlator(
    boundary: IsingBoundary,
    n_sigma: usize,
    n_tau: usize,
    beta: f64,
    row_1: usize,
    row_2: usize,
    dt: usize,
) -> Result<f64> {
    if n_sigma < 2 || n_sigma > 7 || dt >= n_tau || row_1 >= n_sigma || row_2 >= n_sigma {
        return Err(CrosscapError::InvalidParameter {
            name: "ising_correlator".into(),
            reason: "invalid lattice dimensions or spin coordinates".into(),
        });
    }
    let dim = 1usize << n_sigma;
    let periodic_s = matches!(boundary, IsingBoundary::Torus | IsingBoundary::KleinBottle);
    let reversed_seam = matches!(boundary, IsingBoundary::Mobius | IsingBoundary::KleinBottle);

    let spin_bit = |state: usize, r: usize| -> f64 {
        if (state >> r) & 1 == 0 { 1.0 } else { -1.0 }
    };

    let mut e_col = vec![0.0_f64; dim];
    for (s, val) in e_col.iter_mut().enumerate() {
        let mut e = 0.0;
        for r in 0..n_sigma {
            let sr = spin_bit(s, r);
            if r + 1 < n_sigma {
                e -= sr * spin_bit(s, r + 1);
            } else if periodic_s {
                e -= sr * spin_bit(s, 0);
            }
        }
        *val = e;
    }

    let mut t_mat = vec![0.0_f64; dim * dim];
    for a in 0..dim {
        for b in 0..dim {
            let mut e_link = 0.0;
            for r in 0..n_sigma {
                e_link -= spin_bit(a, r) * spin_bit(b, r);
            }
            let e_tot = 0.5 * (e_col[a] + e_col[b]) + e_link;
            t_mat[a * dim + b] = (-beta * e_tot).exp();
        }
    }

    let t_dt = mat_pow(&t_mat, dim, dt);
    let t_rem = mat_pow(&t_mat, dim, n_tau - dt);

    let map_seam = |a: usize| -> usize {
        if !reversed_seam {
            return a;
        }
        let mut m = 0usize;
        for r in 0..n_sigma {
            let r_src = if periodic_s { (n_sigma - r) % n_sigma } else { n_sigma - 1 - r };
            if (a >> r_src) & 1 == 1 {
                m |= 1 << r;
            }
        }
        m
    };

    // Z = sum_a (T^{n_tau})_{a, map_seam(a)}
    let t_all = mat_mul(&t_dt, &t_rem, dim);
    let mut z = 0.0_f64;
    for a in 0..dim {
        z += t_all[a * dim + map_seam(a)];
    }

    // Numerator: sum_{a, b} (T^{dt})_{a, b} * spin(b, row_2) * (T^{n_tau - dt})_{b, map_seam(a)} * spin(a, row_1)
    let mut num = 0.0_f64;
    for a in 0..dim {
        let s1 = spin_bit(a, row_1);
        let ma = map_seam(a);
        for b in 0..dim {
            let s2 = spin_bit(b, row_2);
            num += s1 * t_dt[a * dim + b] * s2 * t_rem[b * dim + ma];
        }
    }

    Ok(num / z)
}

/// Compare Mobius vs Cylinder spin correlation across reflected seam coordinates.
pub fn compare_mobius_cylinder_spin_correlator(
    n_sigma: usize,
    n_tau: usize,
    beta: f64,
    row_1: usize,
    row_2: usize,
    dt: usize,
) -> Result<IsingSpinCorrelatorReport> {
    let mob = compute_ising_spin_correlator(IsingBoundary::Mobius, n_sigma, n_tau, beta, row_1, row_2, dt)?;
    let cyl = compute_ising_spin_correlator(IsingBoundary::Cylinder, n_sigma, n_tau, beta, row_1, row_2, dt)?;
    Ok(IsingSpinCorrelatorReport {
        n_sigma,
        n_tau,
        beta,
        row_1,
        row_2,
        separation_dtau: dt,
        mobius_spin_corr: mob,
        cylinder_spin_corr: cyl,
        correlation_shift: mob - cyl,
    })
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

fn mat_pow(a: &[f64], dim: usize, mut exp: usize) -> Vec<f64> {
    let mut res = vec![0.0; dim * dim];
    for i in 0..dim {
        res[i * dim + i] = 1.0;
    }
    let mut base = a.to_vec();
    while exp > 0 {
        if exp & 1 == 1 {
            res = mat_mul(&res, &base, dim);
        }
        exp >>= 1;
        if exp > 0 {
            base = mat_mul(&base, &base, dim);
        }
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_spin_correlator_shows_transverse_reflection_symmetry_across_seam() {
        let beta_c = 0.5 * (1.0 + 2.0_f64.sqrt()).ln();
        // Correlating row 0 at tau=0 with row 0 at tau=3 vs row (ns-1) at tau=3 on 4x6 Mobius:
        // Because tau=3 is halfway around L=6, row 0 and row 3 couple differently than on Cylinder!
        let c_same = compare_mobius_cylinder_spin_correlator(4, 6, beta_c, 0, 0, 3).unwrap();
        let c_opp = compare_mobius_cylinder_spin_correlator(4, 6, beta_c, 0, 3, 3).unwrap();
        // On Mobius, crossing the seam correlates edge 0 with edge 3 at large tau:
        assert!(c_opp.mobius_spin_corr > c_opp.cylinder_spin_corr);
        assert!(c_same.mobius_spin_corr < c_same.cylinder_spin_corr);
    }
}
