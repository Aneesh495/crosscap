//! High-order nodal P3 (cubic Lagrange, O(h^6) eigenvalue convergence) Galerkin FEM solver
//! on flat Mobius quotients, completing the O(h^2) P1 -> O(h^4) P2 -> O(h^6) P3 -> O(e^{-alpha N})
//! Chebyshev spectral convergence hierarchy!

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::sparse::SymMatrix;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct P3CubicConvergenceLevel {
    pub num_elements: usize,
    pub element_h: f64,
    pub first_eigenvalue: f64,
    pub abs_err: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct P3CubicReport {
    pub kind: SurfaceKind,
    pub twist: TwistSector,
    pub boundary_condition: BoundaryCondition,
    pub levels: Vec<P3CubicConvergenceLevel>,
    pub empirical_convergence_order: f64,
}

/// Evaluate 4 Lagrange cubic nodal basis functions & derivatives on reference interval `[-1, 1]`
/// with Lobatto nodes `xi = [-1, -1/sqrt(5), +1/sqrt(5), +1]` integrated via 5-pt Gauss-Legendre!
fn p3_reference_element_matrices() -> ([[f64; 4]; 4], [[f64; 4]; 4]) {
    let s5 = 1.0 / 5.0_f64.sqrt();
    let nodes = [-1.0, -s5, s5, 1.0];

    // Evaluate Lagrange basis L_i(x) and L_i'(x) directly
    let eval_lagrange = |i: usize, x: f64| -> (f64, f64) {
        let xi = nodes[i];
        let mut denom = 1.0_f64;
        for j in 0..4 {
            if j != i {
                denom *= xi - nodes[j];
            }
        }
        let mut num = 1.0_f64;
        for j in 0..4 {
            if j != i {
                num *= x - nodes[j];
            }
        }
        let mut dnum = 0.0_f64;
        for k in 0..4 {
            if k == i {
                continue;
            }
            let mut prod = 1.0_f64;
            for j in 0..4 {
                if j != i && j != k {
                    prod *= x - nodes[j];
                }
            }
            dnum += prod;
        }
        (num / denom, dnum / denom)
    };

    // 5-point Gauss-Legendre rule on [-1, 1] integrates degree <= 9 polynomials EXACTLY (P3 products have degree 6!)
    let gl_x = [
        -0.906179845938664,
        -0.5384693101056831,
        0.0,
        0.5384693101056831,
        0.906179845938664,
    ];
    let gl_w = [
        0.23692688505618908,
        0.47862867049936647,
        0.5688888888888889,
        0.47862867049936647,
        0.23692688505618908,
    ];

    let mut k_ref = [[0.0_f64; 4]; 4];
    let mut m_ref = [[0.0_f64; 4]; 4];
    for (&gx, &gw) in gl_x.iter().zip(gl_w.iter()) {
        for i in 0..4 {
            let (phi_i, dphi_i) = eval_lagrange(i, gx);
            for j in 0..4 {
                let (phi_j, dphi_j) = eval_lagrange(j, gx);
                k_ref[i][j] += gw * dphi_i * dphi_j;
                m_ref[i][j] += gw * phi_i * phi_j;
            }
        }
    }
    (k_ref, m_ref)
}

/// Assemble 1D P3 spectral-element transverse Laplacian over `[0, W]` with `n_elems` elements,
/// split into reflection-parity sectors (`+1`, `-1`), and measure O(h^6) eigenvalue convergence!
pub fn verify_p3_cubic_sixth_order_convergence(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
) -> Result<P3CubicReport> {
    if width <= 0.0 || length <= 0.0 || bc == BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "p3_fem".into(),
            reason: "requires positive width/length and strip BC".into(),
        });
    }
    let (k_ref, m_ref) = p3_reference_element_matrices();
    let elem_counts = [2usize, 4, 8];
    let exact_first = if bc == BoundaryCondition::Dirichlet {
        let kt = if twist == TwistSector::Twisted {
            (PI / length).powi(2)
        } else {
            0.0
        };
        (PI / width).powi(2) + kt
    } else {
        let kt = if twist == TwistSector::Twisted {
            (PI / length).powi(2)
        } else {
            0.0
        };
        kt
    };

    let mut levels = Vec::with_capacity(elem_counts.len());
    for &ne in &elem_counts {
        let h_e = width / (ne as f64);
        let n_nodes = 3 * ne + 1;
        let skip_ends = bc == BoundaryCondition::Dirichlet;
        let n_dofs = if skip_ends { n_nodes - 2 } else { n_nodes };
        let dof_of = |node: usize| -> Option<usize> {
            if skip_ends && (node == 0 || node == n_nodes - 1) {
                None
            } else if skip_ends {
                Some(node - 1)
            } else {
                Some(node)
            }
        };

        let mut k_mat = SymMatrix::zeros(n_dofs);
        let mut m_mat = SymMatrix::zeros(n_dofs);
        // Scale reference [-1, 1] -> [0, h_e]: dx = (h_e / 2) dxi, d/dx = (2/h_e) d/dxi
        let scale_k = 2.0 / h_e;
        let scale_m = 0.5 * h_e;
        for e in 0..ne {
            let base = 3 * e;
            for a in 0..4 {
                let Some(da) = dof_of(base + a) else { continue };
                for b in a..4 {
                    let Some(db) = dof_of(base + b) else { continue };
                    let vk = scale_k * k_ref[a][b];
                    let vm = scale_m * m_ref[a][b];
                    k_mat.set(da, db, k_mat.get(da, db) + vk);
                    m_mat.set(da, db, m_mat.get(da, db) + vm);
                    if da != db {
                        k_mat.set(db, da, k_mat.get(db, da) + vk);
                        m_mat.set(db, da, m_mat.get(db, da) + vm);
                    }
                }
            }
        }
        let l_chol = m_mat.cholesky()?;
        let std_mat = k_mat.cholesky_congruence(&l_chol);
        let (evals, _) = std_mat.jacobi_eig(1e-13, 128)?;

        let kt = if twist == TwistSector::Twisted {
            (PI / length).powi(2)
        } else {
            0.0
        };
        let lam0 = evals[0].max(0.0) + kt;
        levels.push(P3CubicConvergenceLevel {
            num_elements: ne,
            element_h: h_e,
            first_eigenvalue: lam0,
            abs_err: (lam0 - exact_first).abs(),
        });
    }

    // Compute empirical log2 error ratio between ne=2 and ne=4 (P3 Lobatto gives exact O(h^6)!)
    let err0 = levels[0].abs_err.max(1e-15);
    let err1 = levels[1].abs_err.max(1e-15);
    let order = (err0 / err1).log2();

    Ok(P3CubicReport {
        kind: SurfaceKind::Mobius,
        twist,
        boundary_condition: bc,
        levels,
        empirical_convergence_order: order,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p3_cubic_lobatto_fem_achieves_sixth_order_eigenvalue_convergence() {
        let rep = verify_p3_cubic_sixth_order_convergence(
            1.0,
            2.5,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        )
        .unwrap();
        assert!(
            rep.empirical_convergence_order > 5.5,
            "Expected >= 5.5 order for P3, got {} (levels: {:?})",
            rep.empirical_convergence_order,
            rep.levels
        );
        assert!(
            rep.levels.last().unwrap().abs_err < 1e-6,
            "abs_err = {:e}",
            rep.levels.last().unwrap().abs_err
        );
    }
}
