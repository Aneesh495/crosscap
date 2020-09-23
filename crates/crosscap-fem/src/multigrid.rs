//! Geometric two-grid V-cycle multigrid Helmholtz solver (K + m^2 M) u = b
//! with quotient-seam-aware prolongation P_{2h -> h} and Gauss-Seidel smoother.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::sparse::{norm2, CooMatrix, CsrMatrix};

/// Convergence summary for geometric two-grid Helmholtz solver.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MultigridSolveReport {
    pub fine_dofs: usize,
    pub coarse_dofs: usize,
    pub v_cycles: usize,
    pub initial_residual_norm: f64,
    pub final_residual_norm: f64,
    pub relative_residual: f64,
    pub reduction_factor_per_cycle: f64,
}

/// Build linear interpolation prolongation matrix P_{2h -> h} mapping coarse quotient DOFs
/// (n_sigma, n_tau) to fine quotient DOFs (2*n_sigma, 2*n_tau), preserving twist eta across seam!
pub fn build_quotient_prolongation(coarse_cfg: FemAssemblyConfig) -> Result<CsrMatrix> {
    let mut fine_cfg = coarse_cfg;
    fine_cfg.n_sigma *= 2;
    fine_cfg.n_tau *= 2;

    let ns_c = coarse_cfg.n_sigma;
    let nt_c = coarse_cfg.n_tau;
    let ns_f = fine_cfg.n_sigma;
    let nt_f = fine_cfg.n_tau;

    let periodic_s = coarse_cfg.kind == crosscap_types::SurfaceKind::KleinBottle;
    let is_dir = coarse_cfg.boundary_condition == crosscap_types::BoundaryCondition::Dirichlet;
    let (r_start_c, rows_c) = if periodic_s {
        (0usize, ns_c)
    } else if is_dir {
        (1usize, ns_c - 1)
    } else {
        (0usize, ns_c + 1)
    };
    let (r_start_f, rows_f) = if periodic_s {
        (0usize, ns_f)
    } else if is_dir {
        (1usize, ns_f - 1)
    } else {
        (0usize, ns_f + 1)
    };

    let n_coarse = nt_c * rows_c;
    let n_fine = nt_f * rows_f;
    let mut coo = CooMatrix::new(n_fine, n_coarse);

    let rev = matches!(
        coarse_cfg.kind,
        crosscap_types::SurfaceKind::Mobius | crosscap_types::SurfaceKind::KleinBottle
    );
    let eta = coarse_cfg.twist_sector.sign_f64();

    // Helper returning (coarse_col, coarse_row, weight) for grid point (cc, rr)
    let add_coarse = |coo: &mut CooMatrix, f_idx: usize, cc: usize, rr: usize, wt: f64| {
        let (mc, mr, sign) = if cc < nt_c {
            let r_mod = if periodic_s { rr % ns_c } else { rr };
            (cc, r_mod, 1.0)
        } else {
            let r_map = if rev {
                if periodic_s { (ns_c - (rr % ns_c)) % ns_c } else { ns_c - rr }
            } else if periodic_s {
                rr % ns_c
            } else {
                rr
            };
            (0usize, r_map, eta)
        };
        if mr >= r_start_c && mr < r_start_c + rows_c {
            let c_idx = mc * rows_c + (mr - r_start_c);
            coo.push(f_idx, c_idx, wt * sign);
        }
    };

    for cf in 0..nt_f {
        let cc0 = cf / 2;
        let odd_c = cf % 2 == 1;
        for rf_rel in 0..rows_f {
            let rf = rf_rel + r_start_f;
            let rc0 = rf / 2;
            let odd_r = rf % 2 == 1;
            let f_idx = cf * rows_f + rf_rel;

            match (odd_c, odd_r) {
                (false, false) => add_coarse(&mut coo, f_idx, cc0, rc0, 1.0),
                (true, false) => {
                    add_coarse(&mut coo, f_idx, cc0, rc0, 0.5);
                    add_coarse(&mut coo, f_idx, cc0 + 1, rc0, 0.5);
                }
                (false, true) => {
                    add_coarse(&mut coo, f_idx, cc0, rc0, 0.5);
                    add_coarse(&mut coo, f_idx, cc0, rc0 + 1, 0.5);
                }
                (true, true) => {
                    add_coarse(&mut coo, f_idx, cc0, rc0, 0.25);
                    add_coarse(&mut coo, f_idx, cc0 + 1, rc0, 0.25);
                    add_coarse(&mut coo, f_idx, cc0, rc0 + 1, 0.25);
                    add_coarse(&mut coo, f_idx, cc0 + 1, rc0 + 1, 0.25);
                }
            }
        }
    }

    Ok(coo.to_csr())
}

/// Forward + backward Gauss-Seidel smoothing sweeps on CSR SPD matrix A x = b.
fn gauss_seidel_smooth(a: &CsrMatrix, x: &mut [f64], b: &[f64], sweeps: usize) {
    let n = a.rows;
    for _ in 0..sweeps {
        for i in 0..n {
            let mut sum = b[i];
            let mut diag = 1.0;
            for idx in a.row_ptr[i]..a.row_ptr[i + 1] {
                let j = a.col_idx[idx];
                if j == i {
                    diag = a.values[idx];
                } else {
                    sum -= a.values[idx] * x[j];
                }
            }
            if diag.abs() > 1e-15 {
                x[i] = sum / diag;
            }
        }
        for i in (0..n).rev() {
            let mut sum = b[i];
            let mut diag = 1.0;
            for idx in a.row_ptr[i]..a.row_ptr[i + 1] {
                let j = a.col_idx[idx];
                if j == i {
                    diag = a.values[idx];
                } else {
                    sum -= a.values[idx] * x[j];
                }
            }
            if diag.abs() > 1e-15 {
                x[i] = sum / diag;
            }
        }
    }
}

/// Solve (K + m^2 M) u = b via geometric two-grid V-cycles with exact coarse PCG solve.
pub fn solve_two_grid_helmholtz(
    coarse_cfg: FemAssemblyConfig,
    mass_sq: f64,
    rhs_fine: &[f64],
    tol: f64,
    max_cycles: usize,
) -> Result<(Vec<f64>, MultigridSolveReport)> {
    let mut fine_cfg = coarse_cfg;
    fine_cfg.n_sigma *= 2;
    fine_cfg.n_tau *= 2;

    let op_f = assemble_p1_quotient(fine_cfg)?;
    let op_c = assemble_p1_quotient(coarse_cfg)?;
    if rhs_fine.len() != op_f.num_dofs {
        return Err(CrosscapError::InvalidParameter {
            name: "rhs_fine".into(),
            reason: "rhs length mismatch".into(),
        });
    }

    let a_f = op_f.stiffness.add_scaled(1.0, &op_f.mass, mass_sq)?;
    let a_c = op_c.stiffness.add_scaled(1.0, &op_c.mass, mass_sq)?;
    let p_mat = build_quotient_prolongation(coarse_cfg)?;

    let mut x = vec![0.0_f64; op_f.num_dofs];
    let r0_norm = norm2(rhs_fine).max(1e-15);
    let mut cur_norm = r0_norm;
    let mut used_cycles = 0usize;

    for cyc in 1..=max_cycles {
        used_cycles = cyc;
        // Pre-smooth
        gauss_seidel_smooth(&a_f, &mut x, rhs_fine, 2);

        // Compute residual r = b - A_f x and restrict r_c = P^T r
        let ax = a_f.mul_vec(&x)?;
        let r: Vec<f64> = rhs_fine.iter().zip(ax.iter()).map(|(&bi, &axi)| bi - axi).collect();
        let mut r_c = vec![0.0_f64; op_c.num_dofs];
        for row in 0..p_mat.rows {
            for idx in p_mat.row_ptr[row]..p_mat.row_ptr[row + 1] {
                r_c[p_mat.col_idx[idx]] += p_mat.values[idx] * r[row];
            }
        }

        // Coarse solve
        let (e_c, _) = a_c.solve_pcg(&r_c, 1e-12, 1000)?;
        // Prolongate & correct x += P e_c
        let e_f = p_mat.mul_vec(&e_c)?;
        for (xi, &ei) in x.iter_mut().zip(e_f.iter()) {
            *xi += ei;
        }

        // Post-smooth
        gauss_seidel_smooth(&a_f, &mut x, rhs_fine, 2);

        let ax2 = a_f.mul_vec(&x)?;
        let r2: Vec<f64> = rhs_fine.iter().zip(ax2.iter()).map(|(&bi, &axi)| bi - axi).collect();
        cur_norm = norm2(&r2);
        if cur_norm / r0_norm <= tol {
            break;
        }
    }

    let rel = cur_norm / r0_norm;
    let rate = rel.powf(1.0 / (used_cycles.max(1) as f64));
    Ok((
        x,
        MultigridSolveReport {
            fine_dofs: op_f.num_dofs,
            coarse_dofs: op_c.num_dofs,
            v_cycles: used_cycles,
            initial_residual_norm: r0_norm,
            final_residual_norm: cur_norm,
            relative_residual: rel,
            reduction_factor_per_cycle: rate,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn two_grid_helmholtz_converges_rapidly_on_twisted_mobius() {
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            6,
            12,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
        );
        let mut fine = cfg;
        fine.n_sigma *= 2;
        fine.n_tau *= 2;
        let op_f = assemble_p1_quotient(fine).unwrap();
        let rhs = vec![1.0; op_f.num_dofs];
        let (_sol, rep) = solve_two_grid_helmholtz(cfg, 1.0, &rhs, 1e-9, 25).unwrap();
        assert!(rep.relative_residual <= 1e-9, "rel={}", rep.relative_residual);
        assert!(rep.v_cycles <= 18, "cycles={}", rep.v_cycles);
    }
}
