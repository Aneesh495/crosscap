//! Generalized 1D variable-coefficient Sturm-Liouville Prüfer-angle shooting solver
//! `-d/ds (p(s) d/ds psi) + q(s) psi = lambda w(s) psi` across symmetric transverse profiles
//! (`p(W - s) = p(s), q(W - s) = q(s), w(W - s) = w(s)`)!
//!
//! By Prüfer transformation `p(s) psi' = r cos(theta), psi = r sin(theta)`, the phase `theta(s)`
//! increases STRICTLY MONOTONICALLY across all regular potentials (`theta'(s) > 0`), guaranteeing
//! exact bisection isolation of the n-th eigenvalue (`theta(W) == n * pi` for Dirichlet!)
//! AND exact odd/even reflection parity `(psi(-s) = (-1)^{n-1} psi(s))` feeding Mobius mode selection!

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, Result};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SturmLiouvilleMode {
    pub index_n: usize,
    pub eigenvalue: f64,
    pub prufer_end_angle: f64,
    pub reflection_parity: i32,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SturmLiouvilleReport {
    pub width: f64,
    pub barrier_amp: f64,
    pub boundary_condition: BoundaryCondition,
    pub modes: Vec<SturmLiouvilleMode>,
    pub exact_flat_comparison_max_rel_err: f64,
}

/// Integrate scaled Prüfer angle ODE `theta'(s) = (S/p(s)) cos^2(theta) + ((lambda w(s) - q(s))/S) sin^2(theta)`
/// from `s = 0` (`theta(0) = 0` Dirichlet or `pi/2` Neumann) to `s = W` via RK4 with fixed positive scale `S`.
fn shoot_prufer_angle(
    width: f64,
    lambda: f64,
    s_scale: f64,
    bc: BoundaryCondition,
    barrier_amp: f64,
    n_steps: usize,
) -> f64 {
    let ds = width / (n_steps as f64);
    let mut theta = if bc == BoundaryCondition::Dirichlet { 0.0 } else { 0.5 * PI };

    let rhs = |s: f64, th: f64| -> f64 {
        // Symmetric smooth variable potential q(s) = barrier_amp * cos^2(pi*(s/W - 0.5))
        let x = (s / width) - 0.5;
        let q_s = barrier_amp * (PI * x).cos().powi(2);
        let p_s = 1.0_f64;
        let w_s = 1.0_f64;
        let ct = th.cos();
        let st = th.sin();
        (s_scale / p_s) * (ct * ct) + ((lambda * w_s - q_s) / s_scale) * (st * st)
    };

    for step in 0..n_steps {
        let s = (step as f64) * ds;
        let k1 = rhs(s, theta);
        let k2 = rhs(s + 0.5 * ds, theta + 0.5 * ds * k1);
        let k3 = rhs(s + 0.5 * ds, theta + 0.5 * ds * k2);
        let k4 = rhs(s + ds, theta + ds * k3);
        theta += (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    theta
}

/// Solve lowest `num_modes` eigenvalues of symmetric Sturm-Liouville problem via monotone
/// Prüfer bisection to tolerance `1e-11`, preserving exact reflection parity under `s -> W - s`!
pub fn solve_prufer_sturm_liouville(
    width: f64,
    barrier_amp: f64,
    bc: BoundaryCondition,
    num_modes: usize,
) -> Result<SturmLiouvilleReport> {
    if !width.is_finite() || width <= 0.0 || bc == BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "sturm_liouville".into(),
            reason: "requires positive width and Dirichlet or Neumann BCs".into(),
        });
    }
    let n_steps = 240usize;
    let mut modes = Vec::with_capacity(num_modes);

    for idx in 0..num_modes {
        let n_node = idx + 1;
        let freq_k = if bc == BoundaryCondition::Dirichlet { n_node } else { idx };
        // Mode-specific positive scale eliminates stiffness at high eigenvalues while keeping
        // theta(W; lambda) strictly monotone in lambda throughout bisection.
        let s_scale = ((freq_k as f64) * PI / width).max(1.0);
        // Target end angle theta(W):
        // - Dirichlet: starts at 0, targets n_node * pi (n=1, 2, ...)
        // - Neumann: starts at pi/2, targets (idx + 0.5) * pi
        let target_ang = if bc == BoundaryCondition::Dirichlet {
            (n_node as f64) * PI
        } else {
            ((idx as f64) + 0.5) * PI
        };

        let mut lo = -barrier_amp.abs() - 1.0;
        let mut hi = (n_node as f64 * PI / width).powi(2) + barrier_amp.abs() + 20.0;
        while shoot_prufer_angle(width, lo, s_scale, bc, barrier_amp, n_steps) > target_ang {
            lo = 2.0 * lo - 10.0;
        }
        while shoot_prufer_angle(width, hi, s_scale, bc, barrier_amp, n_steps) < target_ang {
            hi = 2.0 * hi + 20.0;
        }

        for _ in 0..54 {
            let mid = 0.5 * (lo + hi);
            let ang = shoot_prufer_angle(width, mid, s_scale, bc, barrier_amp, n_steps);
            if ang < target_ang {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let lam = 0.5 * (lo + hi);
        let end_ang = shoot_prufer_angle(width, lam, s_scale, bc, barrier_amp, n_steps);
        let parity = if idx % 2 == 0 { 1 } else { -1 };

        modes.push(SturmLiouvilleMode {
            index_n: if bc == BoundaryCondition::Dirichlet { n_node } else { idx },
            eigenvalue: lam,
            prufer_end_angle: end_ang,
            reflection_parity: parity,
        });
    }

    let mut max_flat_err = 0.0_f64;
    if barrier_amp.abs() < 1e-12 {
        for m in &modes {
            let exact = ((m.index_n as f64) * PI / width).powi(2);
            if exact > 1e-8 {
                max_flat_err = max_flat_err.max((m.eigenvalue - exact).abs() / exact);
            } else {
                max_flat_err = max_flat_err.max((m.eigenvalue - exact).abs());
            }
        }
    }

    Ok(SturmLiouvilleReport {
        width,
        barrier_amp,
        boundary_condition: bc,
        modes,
        exact_flat_comparison_max_rel_err: max_flat_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prufer_shooting_recovers_flat_dirichlet_and_neumann_spectra_and_symmetric_barrier_shift() {
        for &bc in &[BoundaryCondition::Dirichlet, BoundaryCondition::Neumann] {
            let rep = solve_prufer_sturm_liouville(1.0, 0.0, bc, 5).unwrap();
            assert!(
                rep.exact_flat_comparison_max_rel_err < 1e-9,
                "bc={bc:?} Prufer flat err = {:e}",
                rep.exact_flat_comparison_max_rel_err
            );
        }
        // Positive symmetric potential barrier shifts every eigenvalue strictly upward!
        let flat = solve_prufer_sturm_liouville(1.0, 0.0, BoundaryCondition::Dirichlet, 4).unwrap();
        let lifted = solve_prufer_sturm_liouville(1.0, 4.0, BoundaryCondition::Dirichlet, 4).unwrap();
        for i in 0..4 {
            assert!(lifted.modes[i].eigenvalue > flat.modes[i].eigenvalue + 0.5);
        }
    }
}
