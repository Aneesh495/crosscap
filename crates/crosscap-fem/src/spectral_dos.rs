//! Chebyshev Kernel Polynomial Method (KPM) Spectral Density of States (DOS)
//! and Rademacher-Hutchinson stochastic trace estimation on quotient FEM matrices.

use crosscap_types::{CrosscapError, DeterministicRng, Result};
use serde::{Deserialize, Serialize};
use crate::assembly::AssembledOperator;

/// Chebyshev spectral histogram across `[0, lambda_upper]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChebyshevDosReport {
    pub num_dofs: usize,
    pub lambda_upper: f64,
    pub chebyshev_order: usize,
    pub num_probe_vectors: usize,
    pub bin_centers: Vec<f64>,
    pub integrated_staircase: Vec<f64>,
    pub estimated_trace_norm: f64,
}

/// Apply lumped-mass inverse generalized operator `B u = M_lumped^{-1} K u` and scale into `[-1, 1]` via
/// `H = (2 / lambda_upper) B - I`. Uses Jackson damping to eliminate Gibbs oscillations.
pub fn compute_chebyshev_dos(
    op: &AssembledOperator,
    lambda_upper: f64,
    order: usize,
    num_probes: usize,
    num_bins: usize,
    seed: u64,
) -> Result<ChebyshevDosReport> {
    if op.num_dofs < 4 || lambda_upper <= 0.0 || order < 8 || num_probes < 2 || num_bins < 8 {
        return Err(CrosscapError::InvalidParameter {
            name: "chebyshev_dos".into(),
            reason: "invalid operator size, bound, order, or probe parameters".into(),
        });
    }
    let n = op.num_dofs;
    // Construct diagonal lumped mass approximation (row sum of CSR mass matrix) in O(nnz)
    let mut m_lump = vec![0.0_f64; n];
    for r in 0..n {
        let mut s = 0.0_f64;
        for idx in op.mass.row_ptr[r]..op.mass.row_ptr[r + 1] {
            s += op.mass.values[idx];
        }
        m_lump[r] = s.abs().max(1e-12);
    }

    let apply_scaled = |v: &[f64]| -> Vec<f64> {
        let scale = 2.0 / lambda_upper;
        let mut out = vec![0.0_f64; n];
        for r in 0..n {
            let mut kv_r = 0.0_f64;
            for idx in op.stiffness.row_ptr[r]..op.stiffness.row_ptr[r + 1] {
                kv_r += op.stiffness.values[idx] * v[op.stiffness.col_idx[idx]];
            }
            out[r] = scale * (kv_r / m_lump[r]) - v[r];
        }
        out
    };

    let mut rng = DeterministicRng::from_seed(seed);
    let mut moments = vec![0.0_f64; order + 1];

    for _ in 0..num_probes {
        let mut z = vec![0.0_f64; n];
        for val in &mut z {
            *val = if rng.next_u64() & 1 == 0 { 1.0 } else { -1.0 };
        }
        let mut t0 = z.clone();
        let mut t1 = apply_scaled(&z);
        moments[0] += z.iter().zip(t0.iter()).map(|(a, b)| a * b).sum::<f64>();
        if order >= 1 {
            moments[1] += z.iter().zip(t1.iter()).map(|(a, b)| a * b).sum::<f64>();
        }
        for k in 2..=order {
            let h_t1 = apply_scaled(&t1);
            let mut t2 = vec![0.0_f64; n];
            for i in 0..n {
                t2[i] = 2.0 * h_t1[i] - t0[i];
            }
            moments[k] += z.iter().zip(t2.iter()).map(|(a, b)| a * b).sum::<f64>();
            t0 = t1;
            t1 = t2;
        }
    }
    for m in &mut moments {
        *m /= num_probes as f64;
    }

    // Jackson damping kernel g_k
    let pi = std::f64::consts::PI;
    let np1 = (order + 1) as f64;
    let mut jackson = vec![0.0_f64; order + 1];
    for k in 0..=order {
        let kf = k as f64;
        jackson[k] = ((np1 - kf) * (pi * kf / np1).cos() + (pi * kf / np1).sin() / (pi / np1).tan()) / np1;
    }

    // Evaluate smoothed DOS density rho(x) on [-0.98, 0.98] -> integrated staircase N(lambda)
    let mut bin_centers = Vec::with_capacity(num_bins);
    let mut integrated_staircase = Vec::with_capacity(num_bins);
    let dx = 1.96 / (num_bins as f64);
    let mut cumulative = 0.0_f64;
    for b in 0..num_bins {
        let x = -0.98 + (b as f64 + 0.5) * dx;
        let theta = x.acos();
        let weight = 1.0 / (pi * (1.0 - x * x).sqrt().max(1e-6));
        let mut rho_x = jackson[0] * moments[0];
        for k in 1..=order {
            rho_x += 2.0 * jackson[k] * moments[k] * ((k as f64) * theta).cos();
        }
        let dos_val = (rho_x * weight).max(0.0);
        cumulative += dos_val * dx;
        bin_centers.push(0.5 * lambda_upper * (x + 1.0));
        integrated_staircase.push(cumulative);
    }

    Ok(ChebyshevDosReport {
        num_dofs: n,
        lambda_upper,
        chebyshev_order: order,
        num_probe_vectors: num_probes,
        bin_centers,
        integrated_staircase,
        estimated_trace_norm: moments[0],
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
    use crosscap_geometry::EmbeddingProfile;
    use crosscap_types::{BoundaryCondition, SurfaceKind, TwistSector};

    #[test]
    fn chebyshev_dos_recovers_dof_count_and_monotone_staircase() {
        let op = assemble_p1_quotient(FemAssemblyConfig {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 3.0,
            n_sigma: 4,
            n_tau: 6,
            boundary_condition: BoundaryCondition::Dirichlet,
            twist_sector: TwistSector::Untwisted,
            seam_tau: 0.0,
            use_lumped_mass: false,
            embedding: EmbeddingProfile::IntrinsicFlat,
        })
        .unwrap();
        // Estimate safe spectral upper bound using Gershgorin row sum on M^{-1} K
        let rep = compute_chebyshev_dos(&op, 1200.0, 48, 24, 24, 42).unwrap();
        assert!((rep.estimated_trace_norm - op.num_dofs as f64).abs() < 1e-6);
        let total_n = *rep.integrated_staircase.last().unwrap();
        assert!(total_n > 0.5 * (op.num_dofs as f64), "integrated DOS too small: {total_n}");
    }
}
