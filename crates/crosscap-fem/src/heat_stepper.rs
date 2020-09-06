//! Implicit Crank-Nicolson parabolic heat equation stepper (M + 0.5*dt*K) u^{n+1} = (M - 0.5*dt*K) u^n
//! on quotient meshes, cross-checking decay rates and trace against eigenvalues.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::assembly::AssembledOperator;
use crate::sparse::dot;

/// Snapshot of energy and L2 norm during heat diffusion.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeatStepSnapshot {
    pub step: usize,
    pub time: f64,
    pub l2_norm_sq: f64,
    pub dirichlet_energy: f64,
    pub empirical_decay_rate: f64,
}

/// Complete parabolic heat-diffusion run summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeatDiffusionReport {
    pub dt: f64,
    pub num_steps: usize,
    pub final_l2_norm_sq: f64,
    pub final_empirical_decay_rate: f64,
    pub snapshots: Vec<HeatStepSnapshot>,
}

/// Propagate initial field `u0` via unconditionally stable Crank-Nicolson scheme.
pub fn run_crank_nicolson_heat(
    op: &AssembledOperator,
    u0: &[f64],
    dt: f64,
    num_steps: usize,
) -> Result<HeatDiffusionReport> {
    if u0.len() != op.num_dofs || dt <= 0.0 || num_steps == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "heat_stepper".into(),
            reason: "invalid initial vector length, dt, or num_steps".into(),
        });
    }
    let lhs = op.mass.add_scaled(1.0, &op.stiffness, 0.5 * dt)?;
    let rhs_op = op.mass.add_scaled(1.0, &op.stiffness, -0.5 * dt)?;

    let mut u = u0.to_vec();
    let mut snapshots = Vec::with_capacity(num_steps + 1);
    let mut prev_norm_sq = {
        let mu = op.mass.mul_vec(&u)?;
        dot(&u, &mu)
    };
    let ku0 = op.stiffness.mul_vec(&u)?;
    snapshots.push(HeatStepSnapshot {
        step: 0,
        time: 0.0,
        l2_norm_sq: prev_norm_sq,
        dirichlet_energy: 0.5 * dot(&u, &ku0),
        empirical_decay_rate: 0.0,
    });

    for step in 1..=num_steps {
        let b = rhs_op.mul_vec(&u)?;
        let (next_u, _) = lhs.solve_pcg(&b, 1e-12, 2000)?;
        u = next_u;
        let mu = op.mass.mul_vec(&u)?;
        let ku = op.stiffness.mul_vec(&u)?;
        let norm_sq = dot(&u, &mu);
        let rate = if norm_sq > 1e-30 && prev_norm_sq > 1e-30 {
            -(norm_sq / prev_norm_sq).ln() / (2.0 * dt)
        } else {
            0.0
        };
        prev_norm_sq = norm_sq;
        snapshots.push(HeatStepSnapshot {
            step,
            time: (step as f64) * dt,
            l2_norm_sq: norm_sq,
            dirichlet_energy: 0.5 * dot(&u, &ku),
            empirical_decay_rate: rate,
        });
    }

    let last = snapshots.last().unwrap().clone();
    Ok(HeatDiffusionReport {
        dt,
        num_steps,
        final_l2_norm_sq: last.l2_norm_sq,
        final_empirical_decay_rate: last.empirical_decay_rate,
        snapshots,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
    use crate::solver::GeneralizedEigenSolver;
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn crank_nicolson_asymptotic_decay_converges_to_lowest_mobius_eigenvalue() {
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            6,
            12,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        );
        let op = assemble_p1_quotient(cfg).unwrap();
        let sol = GeneralizedEigenSolver::solve(&op, 2).unwrap();
        let lam0 = sol.eigenvalues[0];
        let u0: Vec<f64> = op
            .dof_coords
            .iter()
            .map(|&(s, _t)| (std::f64::consts::PI * s).sin())
            .collect();
        let rep = run_crank_nicolson_heat(&op, &u0, 0.01, 40).unwrap();
        assert!(
            (rep.final_empirical_decay_rate - lam0).abs() < 0.05,
            "decay={} lam0={lam0}",
            rep.final_empirical_decay_rate
        );
    }
}
