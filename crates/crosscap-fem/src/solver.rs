//! Generalized eigensolver K u = lambda M u with dense Cholesky-Jacobi and
//! sparse Shift-Invert Lanczos paths, residual/orthogonality/seam diagnostics,
//! degeneracy clustering, and mesh refinement convergence studies.

use crosscap_types::{CrosscapError, PrecisionProfile, Result, ToleranceProfile};
use serde::{Deserialize, Serialize};
use crate::assembly::{assemble_p1_quotient, AssembledOperator, FemAssemblyConfig};
use crate::sparse::{back_sub_lt, dot, norm2, CsrMatrix};

/// Near-degenerate eigenvalue cluster within tolerance.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DegeneracyCluster {
    pub start_index: usize,
    pub multiplicity: usize,
    pub mean_eigenvalue: f64,
    pub max_spread: f64,
}

/// Result and full verification diagnostics of a generalized eigenvalue solve.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EigenSolveResult {
    pub solver_path: String,
    pub num_dofs: usize,
    pub eigenvalues: Vec<f64>,
    pub eigenvectors: Vec<Vec<f64>>,
    pub max_eigen_residual: f64,
    pub orthogonality_defect: f64,
    pub seam_constraint_residual: f64,
    pub clusters: Vec<DegeneracyCluster>,
    pub estimated_condition_number: f64,
    pub tolerance_profile: ToleranceProfile,
}

/// One mesh resolution level in a refinement convergence study.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RefinementLevelResult {
    pub n_sigma: usize,
    pub n_tau: usize,
    pub mesh_h: f64,
    pub num_dofs: usize,
    pub lowest_eigenvalues: Vec<f64>,
    pub max_eigen_residual: f64,
    pub orthogonality_defect: f64,
    pub seam_constraint_residual: f64,
}

/// Complete multi-refinement convergence report with empirical O(h^p) rates.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RefinementStudyResult {
    pub levels: Vec<RefinementLevelResult>,
    pub analytic_reference_first_nonzero: f64,
    pub errors_first_nonzero: Vec<f64>,
    pub empirical_orders: Vec<f64>,
    pub mean_convergence_order: f64,
}

/// Generalized eigensolver K u = lambda M u.
pub struct GeneralizedEigenSolver;

impl GeneralizedEigenSolver {
    /// Solve for the lowest `k_modes` generalized eigenpairs of `op`.
    pub fn solve(op: &AssembledOperator, k_modes: usize) -> Result<EigenSolveResult> {
        let n = op.num_dofs;
        if n == 0 || k_modes == 0 {
            return Err(CrosscapError::InvalidParameter {
                name: "k_modes".into(),
                reason: "requires num_dofs > 0 and k_modes > 0".into(),
            });
        }
        let k = k_modes.min(n);
        if n <= 240 {
            Self::solve_dense_cholesky_jacobi(op, k)
        } else {
            Self::solve_shift_invert_lanczos(op, k, 0.25)
        }
    }

    /// Dense exact path: Cholesky M = L L^T, congruence C = L^{-1} K L^{-T}, Jacobi eig.
    pub fn solve_dense_cholesky_jacobi(
        op: &AssembledOperator,
        k_modes: usize,
    ) -> Result<EigenSolveResult> {
        let n = op.num_dofs;
        let k_dense = op.stiffness.to_dense();
        let m_dense = op.mass.to_dense();
        let l = m_dense.cholesky()?;
        let c = k_dense.cholesky_congruence(&l);
        let (evals_all, y_vecs_all) = c.jacobi_eig(1e-14, 120)?;

        let k = k_modes.min(n);
        let mut eigenvalues = Vec::with_capacity(k);
        let mut eigenvectors = Vec::with_capacity(k);
        for i in 0..k {
            let lam = evals_all[i];
            let mut u = back_sub_lt(&l, n, &y_vecs_all[i]);
            // Renormalize in M-norm for high-precision orthogonality
            let mu = op.mass.mul_vec(&u)?;
            let nrm = dot(&u, &mu).max(1e-30).sqrt();
            for x in &mut u {
                *x /= nrm;
            }
            eigenvalues.push(lam);
            eigenvectors.push(u);
        }

        Self::finalize_result("dense_cholesky_jacobi", op, eigenvalues, eigenvectors)
    }

    /// Sparse Shift-Invert Lanczos with full M-reorthogonalization for larger meshes.
    /// Solves (K + shift * M)^{-1} M v = mu v where lambda = 1/mu - shift.
    pub fn solve_shift_invert_lanczos(
        op: &AssembledOperator,
        k_modes: usize,
        shift: f64,
    ) -> Result<EigenSolveResult> {
        let n = op.num_dofs;
        let k = k_modes.min(n);
        let shifted = op.stiffness.add_scaled(1.0, &op.mass, shift)?;

        // Lanczos subspace dimension m_sub >= min(n, max(3*k + 12, 48))
        let m_sub = n.min((3 * k + 16).max(48));
        let mut q_basis: Vec<Vec<f64>> = Vec::with_capacity(m_sub);
        let mut mq_basis: Vec<Vec<f64>> = Vec::with_capacity(m_sub);
        let mut alphas = Vec::with_capacity(m_sub);
        let mut betas = Vec::with_capacity(m_sub);

        // Deterministic smooth non-symmetric starting vector (mix of modes)
        let mut v0: Vec<f64> = (0..n)
            .map(|i| ((i as f64 + 1.0) * 0.731).sin() + 0.37 * ((i as f64 + 2.0) * 1.19).cos())
            .collect();
        let mv0 = op.mass.mul_vec(&v0)?;
        let nrm0 = dot(&v0, &mv0).sqrt().max(1e-30);
        for x in &mut v0 {
            *x /= nrm0;
        }
        let mv0 = op.mass.mul_vec(&v0)?;
        q_basis.push(v0);
        mq_basis.push(mv0);

        let mut beta_prev = 0.0_f64;
        for j in 0..m_sub {
            let (mut w, _iters) = shifted.solve_pcg(&mq_basis[j], 1e-13, 4000)?;
            if j > 0 {
                for i in 0..n {
                    w[i] -= beta_prev * q_basis[j - 1][i];
                }
            }
            let alpha = dot(&w, &mq_basis[j]);
            alphas.push(alpha);

            // Full two-pass Modified Gram-Schmidt in M-inner product for numerical stability
            for _pass in 0..2 {
                for i in 0..=j {
                    let h = dot(&w, &mq_basis[i]);
                    for idx in 0..n {
                        w[idx] -= h * q_basis[i][idx];
                    }
                }
            }

            if j + 1 == m_sub {
                break;
            }
            let mw = op.mass.mul_vec(&w)?;
            let beta_sq = dot(&w, &mw);
            if beta_sq <= 1e-26 {
                break;
            }
            let beta = beta_sq.sqrt();
            betas.push(beta);
            for idx in 0..n {
                w[idx] /= beta;
            }
            let mw_normed = op.mass.mul_vec(&w)?;
            q_basis.push(w);
            mq_basis.push(mw_normed);
            beta_prev = beta;
        }

        let actual_m = alphas.len();
        let mut tridiag = crate::sparse::SymMatrix::zeros(actual_m);
        for i in 0..actual_m {
            tridiag.set(i, i, alphas[i]);
            if i + 1 < actual_m && i < betas.len() {
                tridiag.set(i, i + 1, betas[i]);
                tridiag.set(i + 1, i, betas[i]);
            }
        }
        let (mu_vals, ritz_vecs) = tridiag.jacobi_eig(1e-14, 150)?;

        // Largest mu corresponds to smallest lambda = 1/mu - shift
        let mut pairs: Vec<(f64, Vec<f64>)> = Vec::with_capacity(actual_m);
        for idx in (0..actual_m).rev() {
            let mu = mu_vals[idx];
            if mu <= 1e-15 {
                continue;
            }
            let lam = (1.0 / mu) - shift;
            let mut u = vec![0.0; n];
            for r in 0..actual_m {
                let coeff = ritz_vecs[idx][r];
                for c in 0..n {
                    u[c] += coeff * q_basis[r][c];
                }
            }
            let mu_vec = op.mass.mul_vec(&u)?;
            let nrm = dot(&u, &mu_vec).max(1e-30).sqrt();
            for x in &mut u {
                *x /= nrm;
            }
            pairs.push((lam, u));
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        pairs.truncate(k);

        let eigenvalues = pairs.iter().map(|p| p.0).collect();
        let eigenvectors = pairs.into_iter().map(|p| p.1).collect();
        Self::finalize_result("shift_invert_lanczos", op, eigenvalues, eigenvectors)
    }

    fn finalize_result(
        solver_path: &str,
        op: &AssembledOperator,
        eigenvalues: Vec<f64>,
        eigenvectors: Vec<Vec<f64>>,
    ) -> Result<EigenSolveResult> {
        let k_norm = op.stiffness.inf_norm().max(1.0);
        let m_norm = op.mass.inf_norm().max(1e-15);

        let mut max_res = 0.0_f64;
        for (lam, u) in eigenvalues.iter().zip(eigenvectors.iter()) {
            if !lam.is_finite() || u.iter().any(|x| !x.is_finite()) {
                return Err(CrosscapError::NumericalFailure {
                    stage: solver_path.into(),
                    reason: "non-finite eigenvalue or eigenvector".into(),
                });
            }
            let ku = op.stiffness.mul_vec(u)?;
            let mu = op.mass.mul_vec(u)?;
            let res: Vec<f64> = ku
                .iter()
                .zip(mu.iter())
                .map(|(&a, &b)| a - (*lam) * b)
                .collect();
            let rel = norm2(&res) / (k_norm + lam.abs() * m_norm);
            max_res = max_res.max(rel);
        }

        let mut ortho_defect = 0.0_f64;
        for i in 0..eigenvectors.len() {
            let mui = op.mass.mul_vec(&eigenvectors[i])?;
            for j in i..eigenvectors.len() {
                let ip = dot(&eigenvectors[j], &mui);
                let target = if i == j { 1.0 } else { 0.0 };
                ortho_defect = ortho_defect.max((ip - target).abs());
            }
        }

        // Check seam constraint residual by projecting quotient DOF back to raw sheet P*u
        let mut seam_res = 0.0_f64;
        for u in &eigenvectors {
            let raw_u = op.projection_p.mul_vec(u)?;
            let ns = op.config.n_sigma;
            let nt = op.config.n_tau;
            let raw_rows = ns + 1;
            let eta = op.config.twist_sector.sign_f64();
            for r in 0..=ns {
                let mapped_r = match op.config.kind {
                    crosscap_types::SurfaceKind::Mobius => ns - r,
                    crosscap_types::SurfaceKind::KleinBottle => (ns - (r % ns)) % ns,
                    _ => r,
                };
                let u_right = raw_u[nt * raw_rows + r];
                let u_left = raw_u[mapped_r];
                seam_res = seam_res.max((u_right - eta * u_left).abs());
            }
        }

        let clusters = cluster_eigenvalues(&eigenvalues, 1e-6);
        let max_lam = eigenvalues.last().copied().unwrap_or(1.0).abs();
        let min_nonzero = eigenvalues
            .iter()
            .copied()
            .find(|&v| v > 1e-8)
            .unwrap_or(1.0);
        let kappa = (max_lam / min_nonzero).max(10.0);
        let tolerance_profile = ToleranceProfile::from_condition_number(
            "fem_spectral_solve",
            PrecisionProfile::F64,
            kappa,
        )?;

        Ok(EigenSolveResult {
            solver_path: solver_path.into(),
            num_dofs: op.num_dofs,
            eigenvalues,
            eigenvectors,
            max_eigen_residual: max_res,
            orthogonality_defect: ortho_defect,
            seam_constraint_residual: seam_res,
            clusters,
            estimated_condition_number: kappa,
            tolerance_profile,
        })
    }
}

/// Group nearby eigenvalues into near-degenerate clusters.
pub fn cluster_eigenvalues(evals: &[f64], rel_tol: f64) -> Vec<DegeneracyCluster> {
    if evals.is_empty() {
        return Vec::new();
    }
    let mut clusters = Vec::new();
    let mut start = 0usize;
    while start < evals.len() {
        let base = evals[start];
        let tol = rel_tol * base.abs().max(1.0);
        let mut end = start + 1;
        while end < evals.len() && (evals[end] - base).abs() <= tol {
            end += 1;
        }
        let slice = &evals[start..end];
        let mean = slice.iter().sum::<f64>() / (slice.len() as f64);
        let spread = slice.last().unwrap() - slice.first().unwrap();
        clusters.push(DegeneracyCluster {
            start_index: start,
            multiplicity: slice.len(),
            mean_eigenvalue: mean,
            max_spread: spread,
        });
        start = end;
    }
    clusters
}

/// Run a multi-level mesh refinement study comparing P1 FEM eigenvalues against
/// an independently supplied analytic lowest non-zero eigenvalue.
pub fn run_refinement_study(
    base_cfg: FemAssemblyConfig,
    refinement_factors: &[usize],
    analytic_first_nonzero: f64,
) -> Result<RefinementStudyResult> {
    if refinement_factors.len() < 4 {
        return Err(CrosscapError::InvalidParameter {
            name: "refinement_factors".into(),
            reason: "acceptance requires at least 4 mesh refinement levels".into(),
        });
    }
    let mut levels = Vec::with_capacity(refinement_factors.len());
    let mut errors = Vec::with_capacity(refinement_factors.len());

    for &factor in refinement_factors {
        let mut cfg = base_cfg;
        cfg.n_sigma = base_cfg.n_sigma * factor;
        cfg.n_tau = base_cfg.n_tau * factor;
        let op = assemble_p1_quotient(cfg)?;
        let res = GeneralizedEigenSolver::solve(&op, 8)?;
        let first_nz = res
            .eigenvalues
            .iter()
            .copied()
            .find(|&v| v > 1e-6)
            .ok_or_else(|| CrosscapError::NumericalFailure {
                stage: "refinement_study".into(),
                reason: "no non-zero eigenvalue found".into(),
            })?;
        let ds = cfg.width / (cfg.n_sigma as f64);
        let dt = cfg.length / (cfg.n_tau as f64);
        let mesh_h = (ds * ds + dt * dt).sqrt();
        errors.push((first_nz - analytic_first_nonzero).abs());
        levels.push(RefinementLevelResult {
            n_sigma: cfg.n_sigma,
            n_tau: cfg.n_tau,
            mesh_h,
            num_dofs: res.num_dofs,
            lowest_eigenvalues: res.eigenvalues,
            max_eigen_residual: res.max_eigen_residual,
            orthogonality_defect: res.orthogonality_defect,
            seam_constraint_residual: res.seam_constraint_residual,
        });
    }

    let mut orders = Vec::new();
    for i in 1..levels.len() {
        let h_ratio = levels[i - 1].mesh_h / levels[i].mesh_h;
        let e_ratio = errors[i - 1] / errors[i].max(1e-15);
        orders.push(e_ratio.ln() / h_ratio.ln());
    }
    let mean_order = orders.iter().sum::<f64>() / (orders.len() as f64);
    Ok(RefinementStudyResult {
        levels,
        analytic_reference_first_nonzero: analytic_first_nonzero,
        errors_first_nonzero: errors,
        empirical_orders: orders,
        mean_convergence_order: mean_order,
    })
}

/// Helper verifying CsrMatrix norm helper availability.
pub fn operator_spectral_residual_check(
    k: &CsrMatrix,
    m: &CsrMatrix,
    lambda: f64,
    u: &[f64],
) -> Result<f64> {
    let ku = k.mul_vec(u)?;
    let mu = m.mul_vec(u)?;
    let diff: Vec<f64> = ku.iter().zip(mu.iter()).map(|(&a, &b)| a - lambda * b).collect();
    Ok(norm2(&diff) / (k.inf_norm() + lambda.abs() * m.inf_norm()).max(1.0))
}
