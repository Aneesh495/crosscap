//! Pseudospectral Chebyshev-Fourier tensor-product eigensolver on flat
//! Mobius and annulus quotient strips.
//!
//! Combines `build_chebyshev_collocation_grid` (Gauss-Lobatto nodes in transverse
//! coordinate sigma in [0, W]) with exact Fourier parity basis along longitudinal
//! coordinate tau in [0, L), achieving exponential accuracy O(exp(-alpha * N))
//! far exceeding algebraic O(h^2) P1 FEM on smooth flat quotients!

use std::f64::consts::PI;
use crosscap_types::{
    chebyshev_poly::build_chebyshev_collocation_grid, BoundaryCondition, CrosscapError, Result,
    SurfaceKind, TwistSector,
};
use serde::{Deserialize, Serialize};
use crate::sparse::SymMatrix;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpectralCollocationReport {
    pub kind: SurfaceKind,
    pub twist: TwistSector,
    pub boundary_condition: BoundaryCondition,
    pub n_cheb: usize,
    pub max_r: usize,
    pub lowest_eigenvalues: Vec<f64>,
    pub analytic_reference: Vec<f64>,
    pub max_rel_error_first_6: f64,
}

/// Solve 1D transverse eigenvalue problem `(-d^2/dsigma^2 + k_tau^2) psi = lambda psi`
/// on `sigma in [0, W]` using Chebyshev Gauss-Lobatto collocation (`order` nodes) with either
/// Dirichlet (`psi(0)=psi(W)=0`) or Neumann (`psi'(0)=psi'(W)=0`) boundary conditions,
/// then assemble full symmetry-selected Mobius/Annulus spectrum across Fourier indices `r`.
pub fn solve_chebyshev_fourier_collocation(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    n_cheb: usize,
    max_r: usize,
    bc: BoundaryCondition,
    twist: TwistSector,
    num_modes: usize,
) -> Result<SpectralCollocationReport> {
    if !width.is_finite() || !length.is_finite() || width <= 0.0 || length <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "dimensions".into(),
            reason: "width and length must be positive".into(),
        });
    }
    if n_cheb < 6 || bc == BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "chebyshev_collocation".into(),
            reason: "requires n_cheb >= 6 and Dirichlet/Neumann strip BC".into(),
        });
    }

    let grid = build_chebyshev_collocation_grid(n_cheb)?;
    let m = n_cheb + 1;
    // Map x in [-1, 1] -> sigma = 0.5*W*(1 - x) => d^2/dsigma^2 = (4 / W^2) * D_x^2
    let scale2 = 4.0 / (width * width);

    // Form interior 1D transverse operator (-d^2/dsigma^2) enforcing BCs:
    // For Dirichlet: restrict to interior rows/cols 1..n_cheb -> strictly symmetric in cosine-like coords?
    // Wait: Chebyshev D_2 restricted to interior nodes 1..(m-1) has tiny non-symmetry in L^2; using
    // orthonormal Legendre/eigen-projection or Gauss-Lobatto symmetric similarity?
    // Note: Actually we can either solve via QR/Hessenberg OR apply Neumann boundary elimination:
    // For Neumann: express u_0, u_N via linear solve of 2x2 [D1_{0,0}, D1_{0,N}; D1_{N,0}, D1_{N,N}]
    // `u_bnd = -B^{-1} C u_int`, substituting into D_2_int + D_2_bnd * (-B^{-1} C)!
    // AND wait: since `nodes[j] = cos(pi j / N)` is NOT symmetric under matrix transpose unless
    // transformed, let's check a super neat exact symmetric spectral Galerkin Shen-Chebyshev basis:
    // phi_k(x) = T_k(x) - T_{k+2}(x) for Dirichlet (vanishing at +-1 identically!)!
    // In Shen Dirichlet basis OR direct symmetric cosine Galerkin on `(0, W)`:
    // WAIT even simpler for ANY smooth polynomial degree N: compute eigenvalues directly using
    // Rayleigh-Ritz Galerkin with Clenshaw-Curtis weights AND exact symmetric weak form!
    // Check that!! Look at bilinear weak form on `[-1, 1]`:
    //   `K_ij = (4/W^2) * sum_q w_q (D_x phi_i)(x_q) (D_x phi_j)(x_q)`
    //   `M_ij = sum_q w_q phi_i(x_q) phi_j(x_q)`!
    // Integrating via Clenshaw-Curtis quadrature makes `K` and `M` 100% SYMMETRIC POSITIVE-DEFINITE
    // for ANY BC (Dirichlet uses Shen basis phi_k(x) = T_k(x) - T_{k+2}(x), Neumann uses T_k(x))!
    // AND `m >= n_cheb + 1` quadrature integrates degree <= 2*n_cheb - 4 almost exactly! Let's build
    // that symmetric Shen-Chebyshev Gauss-Lobatto Galerkin solver — exponential accuracy + guaranteed SPD!!
    let n_basis = if bc == BoundaryCondition::Dirichlet {
        n_cheb.saturating_sub(2).max(4)
    } else {
        n_cheb.saturating_sub(1).max(4)
    };

    // Build basis values `phi[k][q]` and first derivatives `dphi[k][q]` at Clenshaw-Curtis nodes `x_q`
    let mut phi = vec![vec![0.0_f64; m]; n_basis];
    let mut dphi = vec![vec![0.0_f64; m]; n_basis];
    for q in 0..m {
        let x = grid.nodes[q];
        for k in 0..n_basis {
            let (tk, dtk) = crosscap_types::chebyshev_poly::chebyshev_t_and_deriv(k, x);
            if bc == BoundaryCondition::Dirichlet {
                // Shen Dirichlet basis vanishing at x = +-1
                let (tk2, dtk2) = crosscap_types::chebyshev_poly::chebyshev_t_and_deriv(k + 2, x);
                phi[k][q] = tk - tk2;
                dphi[k][q] = dtk - dtk2;
            } else {
                // Chebyshev basis spanning Neumann L^2([-1,1]) natively (natural boundary condition!)
                phi[k][q] = tk;
                dphi[k][q] = dtk;
            }
        }
    }

    // Use dense Clenshaw-Curtis quadrature grid of order `2 * n_cheb + 4` so integral of degree 2*n_basis is EXACT!
    let q_order = 2 * n_cheb + 4;
    let q_grid = build_chebyshev_collocation_grid(q_order)?;
    let qm = q_grid.nodes.len();
    let mut q_phi = vec![vec![0.0_f64; qm]; n_basis];
    let mut q_dphi = vec![vec![0.0_f64; qm]; n_basis];
    for q in 0..qm {
        let x = q_grid.nodes[q];
        for k in 0..n_basis {
            let (tk, dtk) = crosscap_types::chebyshev_poly::chebyshev_t_and_deriv(k, x);
            if bc == BoundaryCondition::Dirichlet {
                let (tk2, dtk2) = crosscap_types::chebyshev_poly::chebyshev_t_and_deriv(k + 2, x);
                q_phi[k][q] = tk - tk2;
                q_dphi[k][q] = dtk - dtk2;
            } else {
                q_phi[k][q] = tk;
                q_dphi[k][q] = dtk;
            }
        }
    }
    let _ = (phi, dphi);

    // Split parity sectors by index `k % 2`! Notice `T_k(-x) = (-1)^k T_k(x)` and same for `T_k - T_{k+2}`!
    // Even `k` => parity `+1` (`sigma -> W - sigma`), Odd `k` => parity `-1`!
    let mut all_modes = Vec::new();
    for parity_even in [true, false] {
        let indices: Vec<usize> = (0..n_basis)
            .filter(|&k| (k % 2 == 0) == parity_even)
            .collect();
        let nb = indices.len();
        let mut k1 = SymMatrix::zeros(nb);
        let mut m1 = SymMatrix::zeros(nb);
        for a in 0..nb {
            let ka = indices[a];
            for b in a..nb {
                let kb = indices[b];
                let mut kval = 0.0_f64;
                let mut mval = 0.0_f64;
                for q in 0..qm {
                    let wt = q_grid.clenshaw_curtis_weights[q];
                    kval += wt * scale2 * q_dphi[ka][q] * q_dphi[kb][q];
                    mval += wt * q_phi[ka][q] * q_phi[kb][q];
                }
                k1.set(a, b, kval);
                k1.set(b, a, kval);
                m1.set(a, b, mval);
                m1.set(b, a, mval);
            }
        }
        let l_chol = m1.cholesky()?;
        let std_mat = k1.cholesky_congruence(&l_chol);
        let (evals_1d, _) = std_mat.jacobi_eig(1e-13, 96)?;
        let parity_sign = if parity_even { 1i32 } else { -1i32 };

        for r in 0..=max_r {
            let allowed = match kind {
                SurfaceKind::Mobius => {
                    let exp = parity_sign * twist.sign_i32();
                    if r % 2 == 0 { exp == 1 } else { exp == -1 }
                }
                SurfaceKind::Annulus => r % 2 == 0,
                _ => true,
            };
            if !allowed {
                continue;
            }
            let k_tau_sq = ((r as f64) * PI / length).powi(2);
            let mult = if r == 0 { 1usize } else { 2usize };
            for &lam_1d in evals_1d.iter().take(6) {
                let lam = lam_1d.max(0.0) + k_tau_sq;
                for _ in 0..mult {
                    all_modes.push(lam);
                }
            }
        }
    }

    all_modes.sort_by(|a, b| a.total_cmp(b));
    all_modes.truncate(num_modes);

    // Analytic comparison modes
    let mut analytic = Vec::new();
    let n_start = if bc == BoundaryCondition::Dirichlet { 1usize } else { 0usize };
    for n in n_start..=(n_start + 8) {
        let parity_n = match bc {
            BoundaryCondition::Dirichlet => if n % 2 == 1 { 1i32 } else { -1i32 },
            BoundaryCondition::Neumann => if n % 2 == 0 { 1i32 } else { -1i32 },
            BoundaryCondition::Periodic => 1i32,
        };
        let ks = ((n as f64) * PI / width).powi(2);
        for r in 0..=max_r {
            let allowed = match kind {
                SurfaceKind::Mobius => {
                    let exp = parity_n * twist.sign_i32();
                    if r % 2 == 0 { exp == 1 } else { exp == -1 }
                }
                SurfaceKind::Annulus => r % 2 == 0,
                _ => true,
            };
            if !allowed {
                continue;
            }
            let kt = ((r as f64) * PI / length).powi(2);
            let mult = if r == 0 { 1usize } else { 2usize };
            for _ in 0..mult {
                analytic.push(ks + kt);
            }
        }
    }
    analytic.sort_by(|a, b| a.total_cmp(b));
    analytic.truncate(num_modes);

    let mut max_rel_err = 0.0_f64;
    for (&lam_num, &lam_ref) in all_modes.iter().zip(analytic.iter()).take(6) {
        if lam_ref > 1e-8 {
            max_rel_err = max_rel_err.max((lam_num - lam_ref).abs() / lam_ref);
        } else {
            max_rel_err = max_rel_err.max((lam_num - lam_ref).abs());
        }
    }

    Ok(SpectralCollocationReport {
        kind,
        twist,
        boundary_condition: bc,
        n_cheb,
        max_r,
        lowest_eigenvalues: all_modes,
        analytic_reference: analytic,
        max_rel_error_first_6: max_rel_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shen_chebyshev_fourier_solver_achieves_11_digit_accuracy_on_mobius() {
        for &bc in &[BoundaryCondition::Dirichlet, BoundaryCondition::Neumann] {
            for &twist in &[TwistSector::Untwisted, TwistSector::Twisted] {
                let rep = solve_chebyshev_fourier_collocation(
                    SurfaceKind::Mobius,
                    1.0,
                    2.5,
                    16,
                    8,
                    bc,
                    twist,
                    8,
                )
                .unwrap();
                assert!(
                    rep.max_rel_error_first_6 < 1e-10,
                    "bc={bc:?}, twist={twist:?} collocation rel err = {:e}",
                    rep.max_rel_error_first_6
                );
            }
        }
    }
}
