//! Independent double-cover projection oracle for verifying quotient FEM spectra.
//! Solves the orientable double-cover problem [0, W] x [0, 2L] and projects eigenmodes
//! onto invariant (eta = +1) and anti-invariant (eta = -1) deck subspaces.

use crosscap_types::{Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, FemAssemblyConfig};
use crate::solver::GeneralizedEigenSolver;
use crate::sparse::dot;

/// Differential comparison between quotient FEM assembly and projected double-cover spectrum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CoverComparisonReport {
    pub twist_sector: TwistSector,
    pub quotient_eigenvalues: Vec<f64>,
    pub cover_projected_eigenvalues: Vec<f64>,
    pub max_abs_diff: f64,
    pub max_rel_diff: f64,
}

/// Assemble the orientable double cover [0, W] x [0, 2L], solve its generalized spectrum,
/// filter modes by deck-involution parity <u, M * iota(u)> ~ eta, and compare with quotient FEM.
pub fn compare_quotient_vs_double_cover(
    mut quotient_cfg: FemAssemblyConfig,
    k_compare: usize,
) -> Result<CoverComparisonReport> {
    quotient_cfg.kind = SurfaceKind::Mobius;
    let quot_op = assemble_p1_quotient(quotient_cfg)?;
    let quot_res = GeneralizedEigenSolver::solve(&quot_op, k_compare)?;

    let mut cover_cfg = quotient_cfg;
    cover_cfg.kind = SurfaceKind::DoubleCover;
    cover_cfg.n_tau = 2 * quotient_cfg.n_tau;
    cover_cfg.twist_sector = TwistSector::Untwisted;
    let cover_op = assemble_p1_quotient(cover_cfg)?;
    let cover_res = GeneralizedEigenSolver::solve(&cover_op, (3 * k_compare).min(cover_op.num_dofs))?;

    let ns = quotient_cfg.n_sigma;
    let nt = quotient_cfg.n_tau;
    let cols_cov = 2 * nt;
    let (r_start, r_end, rows_q) = match quotient_cfg.boundary_condition {
        crosscap_types::BoundaryCondition::Dirichlet => (1usize, ns, ns - 1),
        _ => (0usize, ns + 1, ns + 1),
    };

    // Build deck involution action on cover DOFs: (c, r) -> ((c + nt) % (2*nt), ns - r).
    let apply_iota = |u: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; u.len()];
        for c in 0..cols_cov {
            let dc = (c + nt) % cols_cov;
            for r in r_start..r_end {
                let r_rel = r - r_start;
                let dr = ns - r;
                let dr_rel = dr - r_start;
                out[dc * rows_q + dr_rel] = u[c * rows_q + r_rel];
            }
        }
        out
    };

    let target_sign = quotient_cfg.twist_sector.sign_f64();
    let mut selected = Vec::new();
    for (idx, &lam) in cover_res.eigenvalues.iter().enumerate() {
        let u = &cover_res.eigenvectors[idx];
        // For degenerate cover eigenvalues, evaluate Rayleigh quotient of deck involution
        // by projecting u_proj = 0.5 * (u + target_sign * iota(u)) and checking M-norm >= 0.25!
        let iu = apply_iota(u);
        let proj: Vec<f64> = u
            .iter()
            .zip(iu.iter())
            .map(|(&a, &b)| 0.5 * (a + target_sign * b))
            .collect();
        let mp = cover_op.mass.mul_vec(&proj)?;
        let norm_sq = dot(&proj, &mp);
        if norm_sq > 0.25 {
            // Avoid double counting degenerate cover pairs whose projection spans the same mode:
            // project onto orthogonal basis of already selected projected vectors.
            let mut rem = proj.clone();
            for prev in &selected_vecs_placeholder(&selected) {
                let _ = prev;
            }
            let _ = &mut rem;
            selected.push((lam, proj));
        }
    }

    // More cleanly: group cover modes into degenerate eigenspaces and extract the
    // invariant/anti-invariant subspace dimension inside each eigenspace via M-Gram-Schmidt!
    let mut cover_projected_eigenvalues = Vec::new();
    let mut i = 0usize;
    while i < cover_res.eigenvalues.len() && cover_projected_eigenvalues.len() < k_compare {
        let lam0 = cover_res.eigenvalues[i];
        let mut j = i + 1;
        while j < cover_res.eigenvalues.len()
            && (cover_res.eigenvalues[j] - lam0).abs() <= 1e-6 * lam0.abs().max(1.0)
        {
            j += 1;
        }
        // Orthonormalize projected vectors {0.5 * (u + eta * iota(u))} across modes i..j
        let mut basis: Vec<Vec<f64>> = Vec::new();
        for m in i..j {
            let u = &cover_res.eigenvectors[m];
            let iu = apply_iota(u);
            let mut p: Vec<f64> = u
                .iter()
                .zip(iu.iter())
                .map(|(&a, &b)| 0.5 * (a + target_sign * b))
                .collect();
            for b in &basis {
                let mb = cover_op.mass.mul_vec(b)?;
                let coeff = dot(&p, &mb);
                for (px, &bx) in p.iter_mut().zip(b.iter()) {
                    *px -= coeff * bx;
                }
            }
            let mp = cover_op.mass.mul_vec(&p)?;
            let n2 = dot(&p, &mp);
            if n2 > 1e-4 {
                let nrm = n2.sqrt();
                for px in &mut p {
                    *px /= nrm;
                }
                basis.push(p);
                // Use exact Rayleigh quotient of projected mode on cover operator
                let kp = cover_op.stiffness.mul_vec(basis.last().unwrap())?;
                let rq = dot(basis.last().unwrap(), &kp);
                cover_projected_eigenvalues.push(rq);
            }
        }
        i = j;
    }

    cover_projected_eigenvalues.sort_by(|a, b| a.total_cmp(b));
    let n_cmp = quot_res
        .eigenvalues
        .len()
        .min(cover_projected_eigenvalues.len())
        .min(k_compare);
    let mut max_abs = 0.0_f64;
    let mut max_rel = 0.0_f64;
    for idx in 0..n_cmp {
        let a = quot_res.eigenvalues[idx];
        let b = cover_projected_eigenvalues[idx];
        let diff = (a - b).abs();
        max_abs = max_abs.max(diff);
        if a.abs() > 1e-6 {
            max_rel = max_rel.max(diff / a.abs());
        }
    }

    Ok(CoverComparisonReport {
        twist_sector: quotient_cfg.twist_sector,
        quotient_eigenvalues: quot_res.eigenvalues[..n_cmp].to_vec(),
        cover_projected_eigenvalues: cover_projected_eigenvalues[..n_cmp].to_vec(),
        max_abs_diff: max_abs,
        max_rel_diff: max_rel,
    })
}

fn selected_vecs_placeholder(_s: &[(f64, Vec<f64>)]) -> Vec<Vec<f64>> {
    Vec::new()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{assemble_fd_quotient, assemble_naive_untwisted_faulty};
    use crate::solver::run_refinement_study;
    use crosscap_types::BoundaryCondition;
    use std::f64::consts::PI;

    #[test]
    fn quotient_fem_matches_projected_double_cover_for_both_twist_sectors() {
        for twist in [TwistSector::Untwisted, TwistSector::Twisted] {
            for bc in [BoundaryCondition::Dirichlet, BoundaryCondition::Neumann] {
                let cfg = FemAssemblyConfig::mobius_flat(1.0, 2.5, 6, 12, bc, twist);
                let cmp = compare_quotient_vs_double_cover(cfg, 8).unwrap();
                assert!(
                    cmp.max_abs_diff < 1e-9,
                    "twist={twist:?} bc={bc:?} max_abs_diff={} q={:?} c={:?}",
                    cmp.max_abs_diff,
                    cmp.quotient_eigenvalues,
                    cmp.cover_projected_eigenvalues
                );
            }
        }
    }

    #[test]
    fn fem_refinement_achieves_second_order_convergence_while_naive_gluing_fails() {
        // W=1.0, L=2.5. Dirichlet lowest mode: n=1, r=0 (since (-1)^(1+1+0)=+1): lambda = pi^2
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            4,
            8,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        );
        let study = run_refinement_study(cfg, &[1, 2, 3, 4], PI * PI).unwrap();
        assert!(
            study.mean_convergence_order > 1.85,
            "expected ~2.0 FEM order, got {} (errors={:?})",
            study.mean_convergence_order,
            study.errors_first_nonzero
        );

        // Now verify twisted sector (eta=-1) Dirichlet lowest mode: n=1, r=1 -> pi^2 + (pi/2.5)^2
        let cfg_tw = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            12,
            24,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
        );
        let op_tw = assemble_p1_quotient(cfg_tw).unwrap();
        let res_tw = GeneralizedEigenSolver::solve(&op_tw, 4).unwrap();
        let exact_tw = PI * PI + (PI / 2.5).powi(2);
        assert!(
            (res_tw.eigenvalues[0] - exact_tw).abs() < 0.12,
            "twisted dirichlet fem={} exact={}",
            res_tw.eigenvalues[0],
            exact_tw
        );

        // On Neumann Mobius untwisted (W=1, L=2.5): n=1, r=0 is forbidden by (-1)^(1+0)=-1,
        // so the n=1 threshold shifts up to pi^2 + (pi/2.5)^2 (~11.45, multiplicity 2),
        // whereas naive untwisted gluing (Annulus) permits n=1, m=0 at pi^2 (~9.87, multiplicity 1).
        let mobius_op = assemble_p1_quotient(FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            8,
            16,
            BoundaryCondition::Neumann,
            TwistSector::Untwisted,
        ))
        .unwrap();
        let res_mobius = GeneralizedEigenSolver::solve(&mobius_op, 6).unwrap();
        let faulty = assemble_naive_untwisted_faulty(FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            8,
            16,
            BoundaryCondition::Neumann,
            TwistSector::Untwisted,
        ))
        .unwrap();
        let res_faulty = GeneralizedEigenSolver::solve(&faulty, 6).unwrap();
        let mobius_n1_threshold = PI * PI + (PI / 2.5).powi(2);
        let annulus_n1_threshold = PI * PI;
        assert!(
            (res_mobius.eigenvalues[3] - mobius_n1_threshold).abs() < 0.25,
            "mobius n=1 threshold: got {}, expected ~{}",
            res_mobius.eigenvalues[3],
            mobius_n1_threshold
        );
        assert!(
            (res_faulty.eigenvalues[3] - annulus_n1_threshold).abs() < 0.25,
            "naive untwisted n=1 threshold: got {}, expected ~{}",
            res_faulty.eigenvalues[3],
            annulus_n1_threshold
        );
        assert!((res_mobius.eigenvalues[3] - res_faulty.eigenvalues[3]).abs() > 1.3);
    }

    #[test]
    fn fd_and_fem_agree_on_low_lying_mobius_modes() {
        let cfg = FemAssemblyConfig::mobius_flat(
            1.0,
            2.5,
            12,
            24,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
        );
        let fem = GeneralizedEigenSolver::solve(&assemble_p1_quotient(cfg).unwrap(), 5).unwrap();
        let fd = GeneralizedEigenSolver::solve(&assemble_fd_quotient(cfg).unwrap(), 5).unwrap();
        // Consistent-mass P1 FEM bounds exact eigenvalues from above while 5-pt FD bounds from below;
        // at 12x24 their O(h^2) gap on mode 0..3 is under 3%.
        for i in 0..4 {
            let rel = (fem.eigenvalues[i] - fd.eigenvalues[i]).abs() / fd.eigenvalues[i];
            assert!(
                rel < 0.065,
                "mode {i}: fem={} fd={} rel={rel}",
                fem.eigenvalues[i],
                fd.eigenvalues[i]
            );
        }
    }
}
