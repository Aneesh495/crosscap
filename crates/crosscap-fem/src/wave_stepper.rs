//! Symplectic Newmark-beta (average-acceleration) hyperbolic wave propagator
//! M u'' + K u = 0 on the Mobius quotient, conserving discrete energy across the twisted seam.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::assembly::AssembledOperator;
use crate::sparse::dot;

/// Energy-conservation summary for the symplectic wave propagator.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WavePropagationReport {
    pub dt: f64,
    pub num_steps: usize,
    pub initial_energy: f64,
    pub final_energy: f64,
    pub max_relative_energy_drift: f64,
    pub energy_series: Vec<f64>,
}

/// Propagate M d^2 u / dt^2 + K u = 0 via unconditionally stable symplectic Newmark (gamma=1/2, beta=1/4).
pub fn run_newmark_wave(
    op: &AssembledOperator,
    u0: &[f64],
    v0: &[f64],
    dt: f64,
    num_steps: usize,
) -> Result<WavePropagationReport> {
    if u0.len() != op.num_dofs || v0.len() != op.num_dofs || dt <= 0.0 || num_steps == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "wave_stepper".into(),
            reason: "invalid state dimensions, dt, or num_steps".into(),
        });
    }
    let sys = op.mass.add_scaled(1.0, &op.stiffness, 0.25 * dt * dt)?;
    let mut u = u0.to_vec();
    let mut v = v0.to_vec();
    let ku0 = op.stiffness.mul_vec(&u)?;
    let neg_ku0: Vec<f64> = ku0.iter().map(|&x| -x).collect();
    let (mut a, _) = op.mass.solve_pcg(&neg_ku0, 1e-12, 2000)?;

    let energy_of = |uu: &[f64], vv: &[f64]| -> Result<f64> {
        let mv = op.mass.mul_vec(vv)?;
        let ku = op.stiffness.mul_vec(uu)?;
        Ok(0.5 * dot(vv, &mv) + 0.5 * dot(uu, &ku))
    };

    let e0 = energy_of(&u, &v)?;
    let mut series = Vec::with_capacity(num_steps + 1);
    series.push(e0);
    let mut max_drift = 0.0_f64;

    for _ in 0..num_steps {
        let mut u_pred = vec![0.0_f64; op.num_dofs];
        for i in 0..op.num_dofs {
            u_pred[i] = u[i] + dt * v[i] + 0.25 * dt * dt * a[i];
        }
        let ku_pred = op.stiffness.mul_vec(&u_pred)?;
        let rhs: Vec<f64> = ku_pred.iter().map(|&x| -x).collect();
        let (a_next, _) = sys.solve_pcg(&rhs, 1e-12, 2000)?;

        for i in 0..op.num_dofs {
            v[i] += 0.5 * dt * (a[i] + a_next[i]);
            u[i] = u_pred[i] + 0.25 * dt * dt * a_next[i];
        }
        a = a_next;
        let e = energy_of(&u, &v)?;
        max_drift = max_drift.max((e - e0).abs() / e0.abs().max(1e-15));
        series.push(e);
    }

    Ok(WavePropagationReport {
        dt,
        num_steps,
        initial_energy: e0,
        final_energy: *series.last().unwrap(),
        max_relative_energy_drift: max_drift,
        energy_series: series,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn symplectic_newmark_wave_conserves_energy_across_twisted_mobius_seam() {
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            6,
            12,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
        );
        let op = assemble_p1_quotient(cfg).unwrap();
        let u0: Vec<f64> = op
            .dof_coords
            .iter()
            .map(|&(s, t)| (std::f64::consts::PI * s).sin() * (std::f64::consts::PI * t / 2.5).cos())
            .collect();
        let v0 = vec![0.0; op.num_dofs];
        let rep = run_newmark_wave(&op, &u0, &v0, 0.01, 60).unwrap();
        assert!(
            rep.max_relative_energy_drift < 1e-9,
            "energy drift={}",
            rep.max_relative_energy_drift
        );
    }
}
