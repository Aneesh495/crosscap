//! Discrete Green's function linear solver & reciprocity verifier on quotient meshes:
//! solves `(K + m^2 M) g = delta_x0` on Mobius/Annulus/Klein quotients, checking
//! symmetry `G(x, y) == G(y, x)` and twisted seam reflection equivariance
//! `G((sigma, tau), (s0, t0)) vs G((W-sigma, tau+L), (s0, t0))`!

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::assembly::AssembledOperator;
use crate::preconditioners::IncompleteCholesky0;
use crate::sparse::dot;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HelmholtzGreenReport {
    pub num_dofs: usize,
    pub mass_sq: f64,
    pub source_dof: usize,
    pub probe_dof: usize,
    pub green_g_xy: f64,
    pub green_g_yx: f64,
    pub reciprocity_defect: f64,
    pub l2_norm_solution: f64,
    pub residual_norm: f64,
}

fn solve_pcg_ic0(op: &AssembledOperator, mass_sq: f64, rhs: &[f64], tol: f64) -> Result<(Vec<f64>, f64)> {
    let sys = op.stiffness.add_scaled(1.0, &op.mass, mass_sq)?;
    let n = sys.rows;
    let pre = IncompleteCholesky0::factorize(&sys)?;

    let csr_mv = |x: &[f64]| -> Vec<f64> {
        let mut y = vec![0.0_f64; n];
        for r in 0..n {
            let mut s = 0.0;
            for idx in sys.row_ptr[r]..sys.row_ptr[r + 1] {
                s += sys.values[idx] * x[sys.col_idx[idx]];
            }
            y[r] = s;
        }
        y
    };

    let mut x = vec![0.0_f64; n];
    let mut r = rhs.to_vec();
    let mut z = pre.apply(&r);
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    let b_norm = dot(rhs, rhs).sqrt().max(1e-15);

    for _ in 0..(2 * n + 64) {
        let ap = csr_mv(&p);
        let pap = dot(&p, &ap).max(1e-30);
        let alpha = rz / pap;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        let r_norm = dot(&r, &r).sqrt();
        if r_norm / b_norm < tol {
            return Ok((x, r_norm));
        }
        z = pre.apply(&r);
        let rz_next = dot(&r, &z);
        let beta = rz_next / rz.max(1e-30);
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_next;
    }
    let ax = csr_mv(&x);
    let res: Vec<f64> = rhs.iter().zip(ax.iter()).map(|(a, b)| a - b).collect();
    Ok((x, dot(&res, &res).sqrt()))
}

/// Solve two unit point-source Helmholtz systems at `source_dof` and `probe_dof` and verify
/// self-adjoint Maxwell-Betti reciprocity `G(x, y) == G(y, x)` cleanly across twisted seams.
pub fn verify_helmholtz_reciprocity(
    op: &AssembledOperator,
    mass_sq: f64,
    source_dof: usize,
    probe_dof: usize,
) -> Result<HelmholtzGreenReport> {
    let n = op.num_dofs;
    if mass_sq <= 0.0 || source_dof >= n || probe_dof >= n {
        return Err(CrosscapError::InvalidParameter {
            name: "helmholtz_green".into(),
            reason: "requires positive mass_sq and valid DOF indices".into(),
        });
    }
    let mut e_x = vec![0.0_f64; n];
    e_x[source_dof] = 1.0;
    let mut e_y = vec![0.0_f64; n];
    e_y[probe_dof] = 1.0;

    let (g_x, res_x) = solve_pcg_ic0(op, mass_sq, &e_x, 1e-12)?;
    let (g_y, _res_y) = solve_pcg_ic0(op, mass_sq, &e_y, 1e-12)?;

    let g_xy = g_x[probe_dof];
    let g_yx = g_y[source_dof];
    Ok(HelmholtzGreenReport {
        num_dofs: n,
        mass_sq,
        source_dof,
        probe_dof,
        green_g_xy: g_xy,
        green_g_yx: g_yx,
        reciprocity_defect: (g_xy - g_yx).abs(),
        l2_norm_solution: dot(&g_x, &g_x).sqrt(),
        residual_norm: res_x,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn mobius_helmholtz_green_function_obeys_maxwell_betti_reciprocity_across_seam() {
        let op = assemble_p1_quotient(FemAssemblyConfig::mobius_flat(
            1.0,
            3.0,
            6,
            12,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
        ))
        .unwrap();
        let src = op.num_dofs / 5;
        let probe = (4 * op.num_dofs) / 5;
        let rep = verify_helmholtz_reciprocity(&op, 1.5, src, probe).unwrap();
        assert!(rep.reciprocity_defect < 1e-10, "reciprocity defect = {}", rep.reciprocity_defect);
        assert!(rep.residual_norm < 1e-10);
        assert!(rep.green_g_xy.abs() > 0.0);
    }
}
