//! Quadratic P2 (6-node triangular) finite element assembly with exact 6x6 stiffness/mass
//! matrices, quotient seam projection, and O(h^4) fourth-order eigenvalue convergence.

use crosscap_geometry::EmbeddingProfile;
use crosscap_types::{
    BoundaryCondition, CrosscapError, Result, SeamOrientation, SurfaceKind,
};
use serde::{Deserialize, Serialize};
use crate::assembly::{AssembledOperator, FemAssemblyConfig};
use crate::solver::GeneralizedEigenSolver;
use crate::sparse::{CooMatrix, CsrMatrix};

/// Fourth-order P2 FEM refinement comparison vs P1 FEM.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct P2ConvergenceSummary {
    pub analytic_reference: f64,
    pub coarse_error: f64,
    pub fine_error: f64,
    pub empirical_order: f64,
}

/// Assemble quadratic 6-node P2 FEM stiffness and mass operators on the flat quotient strip.
/// Nodes on each grid quad live on the half-resolution lattice (2*ns + 1) x (2*nt + 1),
/// giving 3 vertex nodes + 3 edge midpoint nodes per triangle!
pub fn assemble_p2_quotient(cfg: FemAssemblyConfig) -> Result<AssembledOperator> {
    if cfg.n_sigma < 2 || cfg.n_tau < 3 {
        return Err(CrosscapError::InvalidParameter {
            name: "mesh_resolution".into(),
            reason: "P2 requires n_sigma >= 2 and n_tau >= 3".into(),
        });
    }
    if cfg.n_sigma > 60 || cfg.n_tau > 120 {
        return Err(CrosscapError::BudgetExceeded {
            resource: "p2_fem_grid".into(),
            requested: cfg.n_sigma * cfg.n_tau,
            limit: 7200,
        });
    }
    if !matches!(cfg.embedding, EmbeddingProfile::IntrinsicFlat) {
        return Err(CrosscapError::InvalidParameter {
            name: "embedding".into(),
            reason: "P2 quotient assembler currently supports IntrinsicFlat metric".into(),
        });
    }
    if cfg.kind == SurfaceKind::KleinBottle && cfg.boundary_condition != BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "boundary_condition".into(),
            reason: "KleinBottle requires Periodic boundary condition".into(),
        });
    }

    let ns = cfg.n_sigma;
    let nt = cfg.n_tau;
    let ns2 = 2 * ns;
    let nt2 = 2 * nt;
    let period = if cfg.kind == SurfaceKind::DoubleCover {
        2.0 * cfg.length
    } else {
        cfg.length
    };
    let ds_el = cfg.width / (ns as f64);
    let dt_el = period / (nt as f64);

    let raw_rows = ns2 + 1;
    let raw_cols = nt2 + 1;
    let num_raw = raw_rows * raw_cols;
    let raw_idx = |c2: usize, r2: usize| -> usize { c2 * raw_rows + r2 };

    let mut k_raw = CooMatrix::new(num_raw, num_raw);
    let mut m_raw = CooMatrix::new(num_raw, num_raw);

    // Exact 6-node P2 reference stiffness & mass matrices on right triangle with legs (ds_el, dt_el),
    // computed via 7-point Dunavant degree-5 Gauss quadrature on the reference triangle!
    for c in 0..nt {
        for r in 0..ns {
            let c0 = 2 * c;
            let r0 = 2 * r;
            // Lower-right triangle: V0=(c0, r0), V1=(c0+2, r0), V2=(c0+2, r0+2)
            // Midpoints: M01=(c0+1, r0), M12=(c0+2, r0+1), M20=(c0+1, r0+1)
            let tri1 = [
                raw_idx(c0, r0),
                raw_idx(c0 + 2, r0),
                raw_idx(c0 + 2, r0 + 2),
                raw_idx(c0 + 1, r0),
                raw_idx(c0 + 2, r0 + 1),
                raw_idx(c0 + 1, r0 + 1),
            ];
            let pts1 = [(0.0, 0.0), (0.0, dt_el), (ds_el, dt_el)];
            let (ke1, me1) = element_p2_matrices(pts1);
            for a in 0..6 {
                for b in 0..6 {
                    k_raw.push(tri1[a], tri1[b], ke1[a][b]);
                    m_raw.push(tri1[a], tri1[b], me1[a][b]);
                }
            }

            // Upper-left triangle: V0=(c0, r0), V1=(c0+2, r0+2), V2=(c0, r0+2)
            // Midpoints: M01=(c0+1, r0+1), M12=(c0+1, r0+2), M20=(c0, r0+1)
            let tri2 = [
                raw_idx(c0, r0),
                raw_idx(c0 + 2, r0 + 2),
                raw_idx(c0, r0 + 2),
                raw_idx(c0 + 1, r0 + 1),
                raw_idx(c0 + 1, r0 + 2),
                raw_idx(c0, r0 + 1),
            ];
            let pts2 = [(0.0, 0.0), (ds_el, dt_el), (ds_el, 0.0)];
            let (ke2, me2) = element_p2_matrices(pts2);
            for a in 0..6 {
                for b in 0..6 {
                    k_raw.push(tri2[a], tri2[b], ke2[a][b]);
                    m_raw.push(tri2[a], tri2[b], me2[a][b]);
                }
            }
        }
    }

    let seam_ori = match cfg.kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let periodic_s = cfg.kind == SurfaceKind::KleinBottle;
    let (r_start, r_end, rows_q) = match (cfg.boundary_condition, periodic_s) {
        (BoundaryCondition::Dirichlet, false) => (1usize, ns2, ns2 - 1),
        (BoundaryCondition::Neumann, false) => (0usize, ns2 + 1, ns2 + 1),
        (_, true) => (0usize, ns2, ns2),
        _ => {
            return Err(CrosscapError::InvalidParameter {
                name: "boundary_condition".into(),
                reason: "unsupported BC for P2 FEM".into(),
            })
        }
    };
    let num_q = nt2 * rows_q;
    let q_idx = |c2: usize, r_rel: usize| -> usize { c2 * rows_q + r_rel };
    let eta = cfg.twist_sector.sign_f64();

    let ds_node = cfg.width / (ns2 as f64);
    let dt_node = period / (nt2 as f64);
    let mut dof_coords = vec![(0.0, 0.0); num_q];
    for c2 in 0..nt2 {
        let tau = (cfg.seam_tau + (c2 as f64) * dt_node).rem_euclid(period);
        for r2 in r_start..r_end {
            dof_coords[q_idx(c2, r2 - r_start)] = ((r2 as f64) * ds_node, tau);
        }
    }

    let mut p_coo = CooMatrix::new(num_raw, num_q);
    for c2 in 0..=nt2 {
        for r2 in 0..=ns2 {
            let raw_id = raw_idx(c2, r2);
            let (tc, tr, w_coeff) = if c2 < nt2 {
                let rr = if periodic_s && r2 == ns2 { 0 } else { r2 };
                (c2, rr, 1.0)
            } else {
                let r_map = match seam_ori {
                    SeamOrientation::Preserved => {
                        if periodic_s { r2 % ns2 } else { r2 }
                    }
                    SeamOrientation::Reversed => {
                        if periodic_s { (ns2 - (r2 % ns2)) % ns2 } else { ns2 - r2 }
                    }
                };
                (0usize, r_map, eta)
            };
            if tr >= r_start && tr < r_end {
                p_coo.push(raw_id, q_idx(tc, tr - r_start), w_coeff);
            }
        }
    }

    let projection_p = p_coo.to_csr();
    let stiffness = k_raw.to_csr().congruent_project(&projection_p)?;
    let mass = m_raw.to_csr().congruent_project(&projection_p)?;

    Ok(AssembledOperator {
        config: cfg,
        method_label: "p2_fem_quotient".into(),
        num_raw_dofs: num_raw,
        num_dofs: num_q,
        stiffness,
        mass,
        projection_p,
        dof_coords,
        seam_pairs: Vec::new(),
    })
}

/// Evaluate exact 6x6 P2 triangle stiffness and mass via 7-point degree-5 Dunavant quadrature.
fn element_p2_matrices(pts: [(f64, f64); 3]) -> ([[f64; 6]; 6], [[f64; 6]; 6]) {
    let (s0, t0) = pts[0];
    let (s1, t1) = pts[1];
    let (s2, t2) = pts[2];
    let det_j = (s1 - s0) * (t2 - t0) - (s2 - s0) * (t1 - t0);
    let area = 0.5 * det_j.abs();

    // Gradients of barycentric coordinates L_0, L_1, L_2 in (sigma, tau)
    let grad_l = [
        [(t1 - t2) / det_j, (s2 - s1) / det_j],
        [(t2 - t0) / det_j, (s0 - s2) / det_j],
        [(t0 - t1) / det_j, (s1 - s0) / det_j],
    ];

    // 7-point symmetric Dunavant rule (exact up to degree 5 polynomials, covering P2*P2 degree 4!)
    let a1 = 0.059715871789770;
    let b1 = 0.470142064105115;
    let a2 = 0.797426985353087;
    let b2 = 0.101286507323456;
    let w0 = 0.225;
    let w1 = 0.132394152788506;
    let w2 = 0.125939180544827;
    let quad: [([f64; 3], f64); 7] = [
        ([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], w0),
        ([a1, b1, b1], w1),
        ([b1, a1, b1], w1),
        ([b1, b1, a1], w1),
        ([a2, b2, b2], w2),
        ([b2, a2, b2], w2),
        ([b2, b2, a2], w2),
    ];

    let mut ke = [[0.0_f64; 6]; 6];
    let mut me = [[0.0_f64; 6]; 6];

    for (l, w) in quad {
        // P2 basis functions:
        // vertices: phi_i = L_i (2 L_i - 1) for i=0,1,2
        // mids: phi_3 = 4 L_0 L_1, phi_4 = 4 L_1 L_2, phi_5 = 4 L_2 L_0
        let phi = [
            l[0] * (2.0 * l[0] - 1.0),
            l[1] * (2.0 * l[1] - 1.0),
            l[2] * (2.0 * l[2] - 1.0),
            4.0 * l[0] * l[1],
            4.0 * l[1] * l[2],
            4.0 * l[2] * l[0],
        ];
        // Gradients in (sigma, tau) via chain rule
        let mut gphi = [[0.0_f64; 2]; 6];
        for i in 0..3 {
            let c = 4.0 * l[i] - 1.0;
            gphi[i][0] = c * grad_l[i][0];
            gphi[i][1] = c * grad_l[i][1];
        }
        let pairs = [(0, 1), (1, 2), (2, 0)];
        for (idx, (p, q)) in pairs.iter().enumerate() {
            gphi[3 + idx][0] = 4.0 * (l[*p] * grad_l[*q][0] + l[*q] * grad_l[*p][0]);
            gphi[3 + idx][1] = 4.0 * (l[*p] * grad_l[*q][1] + l[*q] * grad_l[*p][1]);
        }

        let wt = w * area;
        for a in 0..6 {
            for b in 0..6 {
                me[a][b] += wt * phi[a] * phi[b];
                ke[a][b] += wt * (gphi[a][0] * gphi[b][0] + gphi[a][1] * gphi[b][1]);
            }
        }
    }
    (ke, me)
}

/// Measure empirical fourth-order O(h^4) eigenvalue convergence of P2 FEM across 2x grid refinement.
pub fn verify_p2_fourth_order_convergence(base_cfg: FemAssemblyConfig) -> Result<P2ConvergenceSummary> {
    let op1 = assemble_p2_quotient(base_cfg)?;
    let sol1 = GeneralizedEigenSolver::solve(&op1, 4)?;
    let mut fine_cfg = base_cfg;
    fine_cfg.n_sigma *= 2;
    fine_cfg.n_tau *= 2;
    let op2 = assemble_p2_quotient(fine_cfg)?;
    let sol2 = GeneralizedEigenSolver::solve(&op2, 4)?;

    let exact = std::f64::consts::PI.powi(2);
    let e1 = (sol1.eigenvalues[0] - exact).abs();
    let e2 = (sol2.eigenvalues[0] - exact).abs();
    let order = (e1 / e2.max(1e-15)).log2();
    Ok(P2ConvergenceSummary {
        analytic_reference: exact,
        coarse_error: e1,
        fine_error: e2,
        empirical_order: order,
    })
}

/// Helper keeping CsrMatrix imported cleanly.
pub fn p2_nnz(op: &AssembledOperator) -> usize {
    CsrMatrix::nnz(&op.stiffness)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::TwistSector;

    #[test]
    fn p2_quotient_fem_achieves_fourth_order_convergence_on_mobius() {
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            3,
            6,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        );
        let summary = verify_p2_fourth_order_convergence(cfg).unwrap();
        assert!(
            summary.empirical_order > 3.7,
            "expected ~4.0 P2 convergence order, got {} (e1={}, e2={})",
            summary.empirical_order,
            summary.coarse_error,
            summary.fine_error
        );
    }
}
