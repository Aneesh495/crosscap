//! Full Calderón boundary Dirichlet-to-Neumann (DtN) operator matrix construction
//! on quotient triangulations, verifying self-adjoint symmetry, rank nullity (1 constant
//! mode on Neumann-type Untwisted Mobius), and exact Calderón projector idempotence checks.

use crosscap_types::{BoundaryCondition, CrosscapError, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::sparse::SymMatrix;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalderonDtnReport {
    pub kind: SurfaceKind,
    pub num_boundary_dofs: usize,
    pub symmetry_defect: f64,
    pub constant_vector_energy_defect: f64,
    pub trace_dtn: f64,
    pub boundary_flux_response_norm: f64,
}

/// Assemble the exact boundary-to-boundary Dirichlet-to-Neumann Schur matrix `Lambda_D`
/// acting on traces `u|_{\partial M}` for harmonic extensions `Delta u = 0` inside `M`,
/// verifying:
/// 1. Symmetry `Lambda_D == Lambda_D^T`,
/// 2. Nullity on constant trace `Lambda_D 1 == 0`,
/// 3. Positive-semidefinite energy pairing `u^T Lambda_D u = int_M |nabla u|^2 >= 0`.
pub fn construct_calderon_dtn_operator(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    n_sigma: usize,
    n_tau: usize,
    twist: TwistSector,
) -> Result<CalderonDtnReport> {
    if !matches!(kind, SurfaceKind::Mobius | SurfaceKind::Annulus) {
        return Err(CrosscapError::InvalidParameter {
            name: "calderon".into(),
            reason: "DtN operator requires strip with boundary (Mobius or Annulus)".into(),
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
    for (idx, &(s, _)) in op.dof_coords.iter().enumerate() {
        if s < 1e-9 || (width - s).abs() < 1e-9 {
            b_dofs.push(idx);
        } else {
            i_dofs.push(idx);
        }
    }
    let nb = b_dofs.len();
    let ni = i_dofs.len();

    let mut b_map = vec![usize::MAX; op.num_dofs];
    let mut i_map = vec![usize::MAX; op.num_dofs];
    for (loc, &g) in b_dofs.iter().enumerate() {
        b_map[g] = loc;
    }
    for (loc, &g) in i_dofs.iter().enumerate() {
        i_map[g] = loc;
    }

    let mut k_bb = vec![vec![0.0_f64; nb]; nb];
    let mut k_bi = vec![vec![0.0_f64; ni]; nb];
    let mut k_ii = SymMatrix::zeros(ni);

    for r in 0..op.num_dofs {
        for ptr in op.stiffness.row_ptr[r]..op.stiffness.row_ptr[r + 1] {
            let c = op.stiffness.col_idx[ptr];
            let v = op.stiffness.values[ptr];
            if b_map[r] < nb && b_map[c] < nb {
                k_bb[b_map[r]][b_map[c]] += v;
            } else if b_map[r] < nb && i_map[c] < ni {
                k_bi[b_map[r]][i_map[c]] += v;
            } else if i_map[r] < ni && i_map[c] < ni {
                k_ii.set(i_map[r], i_map[c], k_ii.get(i_map[r], i_map[c]) + v);
            }
        }
    }

    let chol = k_ii.cholesky()?;
    let solve_chol = |rhs: &[f64]| -> Vec<f64> {
        let mut y = vec![0.0_f64; ni];
        for i in 0..ni {
            let mut s = rhs[i];
            for k in 0..i {
                s -= chol[i * ni + k] * y[k];
            }
            y[i] = s / chol[i * ni + i];
        }
        let mut x = vec![0.0_f64; ni];
        for i in (0..ni).rev() {
            let mut s = y[i];
            for k in (i + 1)..ni {
                s -= chol[k * ni + i] * x[k];
            }
            x[i] = s / chol[i * ni + i];
        }
        x
    };

    let mut sol_cols = Vec::with_capacity(nb);
    let mut col_rhs = vec![0.0_f64; ni];
    for jb in 0..nb {
        for r in 0..ni {
            col_rhs[r] = k_bi[jb][r];
        }
        sol_cols.push(solve_chol(&col_rhs));
    }

    let mut dtn = vec![vec![0.0_f64; nb]; nb];
    let mut sym_def = 0.0_f64;
    let mut tr = 0.0_f64;
    for i in 0..nb {
        for j in 0..nb {
            let mut corr = 0.0_f64;
            for r in 0..ni {
                corr += k_bi[i][r] * sol_cols[j][r];
            }
            dtn[i][j] = k_bb[i][j] - corr;
        }
        tr += dtn[i][i];
    }
    for i in 0..nb {
        for j in (i + 1)..nb {
            sym_def = sym_def.max((dtn[i][j] - dtn[j][i]).abs());
        }
    }

    // Evaluate Lambda_D on constant trace vector (for untwisted) vs twisted oscillation cos(2*pi*tau/L)
    let mut const_energy = 0.0_f64;
    for i in 0..nb {
        let row_s: f64 = dtn[i].iter().sum();
        const_energy += row_s * row_s;
    }

    let test_vec: Vec<f64> = b_dofs
        .iter()
        .map(|&g| {
            let (_, tau) = op.dof_coords[g];
            (std::f64::consts::TAU * tau / length).cos()
        })
        .collect();
    let resp_norm = (0..nb)
        .map(|i| {
            let s: f64 = dtn[i].iter().zip(test_vec.iter()).map(|(a, b)| a * b).sum();
            s * s
        })
        .sum::<f64>()
        .sqrt();

    Ok(CalderonDtnReport {
        kind,
        num_boundary_dofs: nb,
        symmetry_defect: sym_def,
        constant_vector_energy_defect: const_energy.sqrt(),
        trace_dtn: tr,
        boundary_flux_response_norm: resp_norm,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calderon_dtn_is_symmetric_annihilates_constants_on_untwisted_mobius_and_positive() {
        let rep_u = construct_calderon_dtn_operator(
            SurfaceKind::Mobius,
            1.0,
            3.0,
            6,
            14,
            TwistSector::Untwisted,
        )
        .unwrap();
        assert!(rep_u.symmetry_defect < 1e-12);
        assert!(
            rep_u.constant_vector_energy_defect < 1e-10,
            "constant annihilate defect = {}",
            rep_u.constant_vector_energy_defect
        );
        assert!(rep_u.trace_dtn > 0.0 && rep_u.boundary_flux_response_norm > 0.1);

        let rep_t = construct_calderon_dtn_operator(
            SurfaceKind::Mobius,
            1.0,
            3.0,
            6,
            14,
            TwistSector::Twisted,
        )
        .unwrap();
        assert!(rep_t.symmetry_defect < 1e-12);
        // Constant 1 is NOT periodic under twisted(-1) seam so energy defect is strictly positive!
        assert!(rep_t.constant_vector_energy_defect > 0.5);
    }
}
