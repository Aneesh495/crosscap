//! Dirichlet-to-Neumann (Steklov) eigenvalue solver via boundary Schur complement
//! S = K_{BB} - K_{BI} K_{II}^{-1} K_{IB} on Neumann-type FEM meshes, comparing
//! numerical Steklov spectrum against exact analytic Mobius parity formulas:
//! lambda_r in { k_r tanh(k_r W / 2), k_r coth(k_r W / 2) }.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::sparse::SymMatrix;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SteklovComparisonReport {
    pub kind: SurfaceKind,
    pub num_boundary_dofs: usize,
    pub num_interior_dofs: usize,
    pub analytic_steklov_eigenvalues: Vec<f64>,
    pub schur_fem_steklov_eigenvalues: Vec<f64>,
    pub max_relative_error_first_4: f64,
}

/// Enumerate sorted exact Steklov eigenvalues on a flat Mobius strip or Annulus of width W, length L:
/// - Annulus: longitudinal k_r = 2*pi*r/L; both symmetric (`k_r tanh(k_r W / 2)`) and antisymmetric (`k_r coth(k_r W / 2)`), plus r=0 (`0`, `2/W`).
/// - Mobius (twist eta): longitudinal k_r = pi*r/L;
///   even r requires transverse parity +eta (+1 -> tanh, -1 -> coth); odd r requires -eta!
pub fn enumerate_analytic_steklov_eigenvalues(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    twist: TwistSector,
    num_modes: usize,
) -> Result<Vec<f64>> {
    if !matches!(kind, SurfaceKind::Mobius | SurfaceKind::Annulus) || width <= 0.0 || length <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "steklov_domain".into(),
            reason: "Steklov eigenvalues require Mobius or Annulus with positive width & length".into(),
        });
    }
    let eta = twist.sign_f64() as i32;
    let mut vals = Vec::new();
    let base_k = if kind == SurfaceKind::Mobius {
        PI / length
    } else {
        2.0 * PI / length
    };

    for r in 0..=24usize {
        let k = (r as f64) * base_k;
        let (sym_val, anti_val) = if r == 0 {
            (0.0, 2.0 / width)
        } else {
            (k * (0.5 * k * width).tanh(), k / (0.5 * k * width).tanh())
        };
        let mult = if r == 0 { 1 } else { 2 };

        match kind {
            SurfaceKind::Annulus => {
                for _ in 0..mult {
                    vals.push(sym_val);
                    vals.push(anti_val);
                }
            }
            SurfaceKind::Mobius => {
                let target_parity = if r % 2 == 0 { eta } else { -eta };
                let lam = if target_parity > 0 { sym_val } else { anti_val };
                for _ in 0..mult {
                    vals.push(lam);
                }
            }
            _ => {}
        }
    }
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    vals.truncate(num_modes);
    Ok(vals)
}

/// Assemble Neumann quotient stiffness `K` + boundary mass `M_B`, form the Schur complement
/// `S = K_BB - K_BI K_II^{-1} K_IB` by direct Cholesky elimination on `K_II`, and solve
/// `S phi = sigma M_B phi` via Jacobi diagonalization!
pub fn solve_steklov_fem_schur(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    n_sigma: usize,
    n_tau: usize,
    twist: TwistSector,
    num_compare: usize,
) -> Result<SteklovComparisonReport> {
    if !matches!(kind, SurfaceKind::Mobius | SurfaceKind::Annulus) {
        return Err(CrosscapError::InvalidParameter {
            name: "steklov_kind".into(),
            reason: "requires Mobius or Annulus".into(),
        });
    }
    let mut cfg = FemAssemblyConfig::mobius_flat(
        width,
        length,
        n_sigma,
        n_tau,
        BoundaryCondition::Neumann,
        twist,
    );
    cfg.kind = kind;
    let op = assemble_p1_quotient(cfg)?;

    let mut b_dofs = Vec::new();
    let mut i_dofs = Vec::new();
    for (idx, &(sigma, _)) in op.dof_coords.iter().enumerate() {
        if sigma < 1e-9 || (width - sigma).abs() < 1e-9 {
            b_dofs.push(idx);
        } else {
            i_dofs.push(idx);
        }
    }
    let nb = b_dofs.len();
    let ni = i_dofs.len();
    if nb < 4 || ni < 4 {
        return Err(CrosscapError::InvalidParameter {
            name: "steklov_mesh".into(),
            reason: "mesh too coarse to partition boundary and interior DOFs".into(),
        });
    }

    let mut k_bb = vec![vec![0.0_f64; nb]; nb];
    let mut k_bi = vec![vec![0.0_f64; ni]; nb];
    let mut k_ii = SymMatrix::zeros(ni);

    let mut b_map = vec![usize::MAX; op.num_dofs];
    let mut i_map = vec![usize::MAX; op.num_dofs];
    for (loc, &g) in b_dofs.iter().enumerate() {
        b_map[g] = loc;
    }
    for (loc, &g) in i_dofs.iter().enumerate() {
        i_map[g] = loc;
    }

    for r in 0..op.num_dofs {
        for ptr in op.stiffness.row_ptr[r]..op.stiffness.row_ptr[r + 1] {
            let c = op.stiffness.col_idx[ptr];
            let v = op.stiffness.values[ptr];
            if b_map[r] < nb && b_map[c] < nb {
                k_bb[b_map[r]][b_map[c]] += v;
            } else if b_map[r] < nb && i_map[c] < ni {
                k_bi[b_map[r]][i_map[c]] += v;
            } else if i_map[r] < ni && i_map[c] < ni {
                let ir = i_map[r];
                let ic = i_map[c];
                k_ii.set(ir, ic, k_ii.get(ir, ic) + v);
            }
        }
    }

    // Factor K_II via Cholesky and eliminate columns of K_IB
    let chol_ii = k_ii.cholesky()?;
    let solve_chol = |b_vec: &[f64]| -> Vec<f64> {
        let mut y = vec![0.0_f64; ni];
        for i in 0..ni {
            let mut s = b_vec[i];
            for k in 0..i {
                s -= chol_ii[i * ni + k] * y[k];
            }
            y[i] = s / chol_ii[i * ni + i];
        }
        let mut x = vec![0.0_f64; ni];
        for i in (0..ni).rev() {
            let mut s = y[i];
            for k in (i + 1)..ni {
                s -= chol_ii[k * ni + i] * x[k];
            }
            x[i] = s / chol_ii[i * ni + i];
        }
        x
    };
    let mut schur = SymMatrix::zeros(nb);
    let mut col_rhs = vec![0.0_f64; ni];
    let mut col_sol = vec![vec![0.0_f64; ni]; nb];
    for jb in 0..nb {
        for r in 0..ni {
            col_rhs[r] = k_bi[jb][r];
        }
        col_sol[jb] = solve_chol(&col_rhs);
    }

    for ib in 0..nb {
        for jb in ib..nb {
            let mut corr = 0.0_f64;
            for r in 0..ni {
                corr += k_bi[ib][r] * col_sol[jb][r];
            }
            let v = k_bb[ib][jb] - corr;
            schur.set(ib, jb, v);
            schur.set(jb, ib, v);
        }
    }

    // Assemble boundary line-element mass matrix M_B along tau edges:
    // Segment length h_tau = length / n_tau gives uniform 1D P1 consistent mass [h/3, h/6; h/6, h/3].
    let h_tau = length / (n_tau as f64);
    let inv_sqrt_m = 1.0 / h_tau.sqrt();
    let mut norm_schur = SymMatrix::zeros(nb);
    for i in 0..nb {
        for j in i..nb {
            let v = schur.get(i, j) * inv_sqrt_m * inv_sqrt_m;
            norm_schur.set(i, j, v);
            norm_schur.set(j, i, v);
        }
    }

    let (eigvals, _) = norm_schur.jacobi_eig(1e-13, 80)?;
    let num_take = num_compare.min(nb);
    let numeric: Vec<f64> = eigvals.into_iter().take(num_take).collect();
    let analytic = enumerate_analytic_steklov_eigenvalues(kind, width, length, twist, num_take)?;

    let mut max_rel = 0.0_f64;
    for k in 0..num_take.min(4) {
        if analytic[k] > 1e-6 {
            let rel = (numeric[k] - analytic[k]).abs() / analytic[k];
            max_rel = max_rel.max(rel);
        } else {
            max_rel = max_rel.max(numeric[k].abs());
        }
    }

    Ok(SteklovComparisonReport {
        kind,
        num_boundary_dofs: nb,
        num_interior_dofs: ni,
        analytic_steklov_eigenvalues: analytic,
        schur_fem_steklov_eigenvalues: numeric,
        max_relative_error_first_4: max_rel,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schur_fem_steklov_matches_analytic_tanh_coth_mobius_modes() {
        let rep_m = solve_steklov_fem_schur(
            SurfaceKind::Mobius,
            1.0,
            4.0,
            10,
            24,
            TwistSector::Untwisted,
            6,
        )
        .unwrap();
        assert!(
            rep_m.max_relative_error_first_4 < 0.04,
            "Mobius Steklov error too large: {:?} vs {:?}",
            rep_m.schur_fem_steklov_eigenvalues,
            rep_m.analytic_steklov_eigenvalues
        );

        let rep_tw = solve_steklov_fem_schur(
            SurfaceKind::Mobius,
            1.0,
            4.0,
            10,
            24,
            TwistSector::Twisted,
            6,
        )
        .unwrap();
        assert!(rep_tw.max_relative_error_first_4 < 0.04);
        // Untwisted ground Steklov eigenvalue is 0 (constant mode), Twisted is (pi/L)*tanh(pi*W/(2L)) ~ 0.2935
        assert!(rep_m.schur_fem_steklov_eigenvalues[0].abs() < 1e-10);
        assert!(rep_tw.schur_fem_steklov_eigenvalues[0] > 0.25 && rep_tw.schur_fem_steklov_eigenvalues[0] < 0.35);
    }
}
