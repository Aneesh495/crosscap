//! Pure-Rust Smoothed-Aggregation / Graph-Matching Algebraic Multigrid (AMG)
//! preconditioner and V-cycle solver for sparse CSR symmetric positive-definite
//! Helmholtz systems on twisted Mobius and Klein quotient meshes.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::sparse::{dot, CsrMatrix};

#[derive(Debug, Clone)]
pub struct AmgLevel {
    pub a_csr: CsrMatrix,
    pub diag_inv: Vec<f64>,
    pub prolong: Vec<usize>, // pairwise/piecewise constant aggregate map fine -> coarse
    pub num_coarse: usize,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AmgSolveReport {
    pub finest_dofs: usize,
    pub num_levels: usize,
    pub level_sizes: Vec<usize>,
    pub iterations: usize,
    pub initial_residual_norm: f64,
    pub final_residual_norm: f64,
    pub convergence_factor_per_cycle: f64,
}

fn csr_matvec(a: &CsrMatrix, x: &[f64]) -> Vec<f64> {
    let n = a.rows;
    let mut y = vec![0.0_f64; n];
    for r in 0..n {
        let mut s = 0.0;
        for idx in a.row_ptr[r]..a.row_ptr[r + 1] {
            s += a.values[idx] * x[a.col_idx[idx]];
        }
        y[r] = s;
    }
    y
}

/// Pairwise heavy-edge strength-of-connection greedy graph aggregation:
/// pairs each unaggregated node `u` with its strongest off-diagonal neighbor `v` (max |-A_uv|),
/// producing roughly `N/2` coarse aggregates preserving twisted seam connectivity automatically!
fn build_aggregation(a: &CsrMatrix) -> (Vec<usize>, usize) {
    let n = a.rows;
    let mut agg = vec![usize::MAX; n];
    let mut next_id = 0usize;

    for r in 0..n {
        if agg[r] != usize::MAX {
            continue;
        }
        let mut best_c = None;
        let mut best_w = 0.0_f64;
        for idx in a.row_ptr[r]..a.row_ptr[r + 1] {
            let c = a.col_idx[idx];
            if c != r && agg[c] == usize::MAX {
                let w = a.values[idx].abs();
                if w > best_w {
                    best_w = w;
                    best_c = Some(c);
                }
            }
        }
        agg[r] = next_id;
        if let Some(partner) = best_c {
            agg[partner] = next_id;
        }
        next_id += 1;
    }
    (agg, next_id)
}

/// Form Galerkin coarse matrix `A_c = P^T A P` for unsmoothed aggregate prolongation `P`
/// (`P_{i, agg[i]} = 1`).
fn galerkin_coarsen(a: &CsrMatrix, agg: &[usize], nc: usize) -> CsrMatrix {
    let n = a.rows;
    let mut map = vec![std::collections::BTreeMap::<usize, f64>::new(); nc];
    for r in 0..n {
        let cr = agg[r];
        for idx in a.row_ptr[r]..a.row_ptr[r + 1] {
            let cc = agg[a.col_idx[idx]];
            *map[cr].entry(cc).or_insert(0.0) += a.values[idx];
        }
    }
    let mut row_ptr = Vec::with_capacity(nc + 1);
    let mut col_idx = Vec::new();
    let mut values = Vec::new();
    row_ptr.push(0);
    for row_map in map {
        for (c, v) in row_map {
            col_idx.push(c);
            values.push(v);
        }
        row_ptr.push(col_idx.len());
    }
    CsrMatrix {
        rows: nc,
        cols: nc,
        row_ptr,
        col_idx,
        values,
    }
}

/// Damped Jacobi smoother `x <- x + omega * D^{-1} (b - A x)`.
fn damped_jacobi_smooth(a: &CsrMatrix, diag_inv: &[f64], b: &[f64], x: &mut [f64], omega: f64, sweeps: usize) {
    let n = a.rows;
    let mut next_x = vec![0.0_f64; n];
    for _ in 0..sweeps {
        let ax = csr_matvec(a, x);
        for i in 0..n {
            next_x[i] = x[i] + omega * diag_inv[i] * (b[i] - ax[i]);
        }
        x.copy_from_slice(&next_x);
    }
}

fn amg_vcycle(levels: &[AmgLevel], lvl_idx: usize, b: &[f64], x: &mut [f64]) {
    let lvl = &levels[lvl_idx];
    if lvl_idx + 1 >= levels.len() {
        // Coarsest level: 25 damped Jacobi sweeps (tiny size <= 16 DOFs)
        damped_jacobi_smooth(&lvl.a_csr, &lvl.diag_inv, b, x, 0.7, 30);
        return;
    }

    // Pre-smooth
    damped_jacobi_smooth(&lvl.a_csr, &lvl.diag_inv, b, x, 0.65, 2);

    // Restrict residual r_c = P^T (b - A x)
    let ax = csr_matvec(&lvl.a_csr, x);
    let mut r_c = vec![0.0_f64; lvl.num_coarse];
    for (i, &agg_i) in lvl.prolong.iter().enumerate() {
        r_c[agg_i] += b[i] - ax[i];
    }

    // Recursive coarse solve
    let mut e_c = vec![0.0_f64; lvl.num_coarse];
    amg_vcycle(levels, lvl_idx + 1, &r_c, &mut e_c);

    // Prolongate with relaxation factor 1.0 + post-smooth
    for (i, &agg_i) in lvl.prolong.iter().enumerate() {
        x[i] += e_c[agg_i];
    }
    damped_jacobi_smooth(&lvl.a_csr, &lvl.diag_inv, b, x, 0.65, 2);
}

/// Build an AMG hierarchy for SPD CSR matrix `a_csr` and solve `A x = b` via V-cycles.
pub fn solve_amg_vcycle(
    a_csr: &CsrMatrix,
    b: &[f64],
    tol: f64,
    max_cycles: usize,
) -> Result<(Vec<f64>, AmgSolveReport)> {
    let n = a_csr.rows;
    if b.len() != n || n < 4 || max_cycles == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "amg_vcycle".into(),
            reason: "dimension mismatch or invalid AMG parameters".into(),
        });
    }

    let extract_diag_inv = |mat: &CsrMatrix| -> Vec<f64> {
        let mut d = vec![1.0_f64; mat.rows];
        for r in 0..mat.rows {
            for idx in mat.row_ptr[r]..mat.row_ptr[r + 1] {
                if mat.col_idx[idx] == r {
                    d[r] = 1.0 / mat.values[idx].abs().max(1e-12);
                    break;
                }
            }
        }
        d
    };

    let mut levels = Vec::new();
    let mut cur_a = a_csr.clone();
    let mut pushed_coarsest = false;
    while cur_a.rows > 12 && levels.len() < 8 {
        let diag_inv = extract_diag_inv(&cur_a);
        let (agg, nc) = build_aggregation(&cur_a);
        if nc >= cur_a.rows {
            levels.push(AmgLevel {
                a_csr: cur_a.clone(),
                diag_inv,
                prolong: Vec::new(),
                num_coarse: 0,
            });
            pushed_coarsest = true;
            break;
        }
        let next_a = galerkin_coarsen(&cur_a, &agg, nc);
        levels.push(AmgLevel {
            a_csr: cur_a,
            diag_inv,
            prolong: agg,
            num_coarse: nc,
        });
        cur_a = next_a;
    }
    if !pushed_coarsest {
        let diag_inv = extract_diag_inv(&cur_a);
        levels.push(AmgLevel {
            a_csr: cur_a,
            diag_inv,
            prolong: Vec::new(),
            num_coarse: 0,
        });
    }

    let level_sizes: Vec<usize> = levels.iter().map(|l| l.a_csr.rows).collect();
    let mut x = vec![0.0_f64; n];
    let init_res = dot(b, b).sqrt().max(1e-15);
    let mut res = init_res;
    let mut iters = 0usize;

    for cyc in 1..=max_cycles {
        amg_vcycle(&levels, 0, b, &mut x);
        let ax = csr_matvec(a_csr, &x);
        let r_vec: Vec<f64> = b.iter().zip(ax.iter()).map(|(bi, axi)| bi - axi).collect();
        res = dot(&r_vec, &r_vec).sqrt();
        iters = cyc;
        if res / init_res < tol {
            break;
        }
    }

    let factor = (res / init_res).powf(1.0 / (iters.max(1) as f64));
    Ok((
        x,
        AmgSolveReport {
            finest_dofs: n,
            num_levels: levels.len(),
            level_sizes,
            iterations: iters,
            initial_residual_norm: init_res,
            final_residual_norm: res,
            convergence_factor_per_cycle: factor,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
    use crosscap_types::{BoundaryCondition, TwistSector};

    #[test]
    fn amg_vcycle_converges_on_twisted_mobius_helmholtz_operator() {
        let op = assemble_p1_quotient(FemAssemblyConfig::mobius_flat(
            1.0,
            3.0,
            10,
            20,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
        ))
        .unwrap();
        let a_sys = op.stiffness.add_scaled(1.0, &op.mass, 4.0).unwrap();
        let rhs: Vec<f64> = op
            .dof_coords
            .iter()
            .map(|&(s, t)| (std::f64::consts::PI * s).sin() + 0.3 * (t).cos())
            .collect();
        let (_, rep) = solve_amg_vcycle(&a_sys, &rhs, 1e-8, 60).unwrap();
        assert!(rep.num_levels >= 3, "levels: {:?}", rep.level_sizes);
        assert!(
            rep.final_residual_norm / rep.initial_residual_norm < 1e-6,
            "AMG residual did not converge: {rep:?}"
        );
    }
}
