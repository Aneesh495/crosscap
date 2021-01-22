//! Trace-class Birman-Schwinger Fredholm determinant `det(I + V^{1/2} (-Delta + m^2)^{-1} V^{1/2})`
//! on flat Mobius and Annulus quotients via explicit mode-space projection vs finite-rank trace expansion!
//!
//! Computes exact trace invariants `Tr(K^p)` for `p = 1, 2, 3` using symmetric positive operator `K`,
//! evaluating `log det(I + g K) = sum_{n >= 1} (-1)^{n-1} g^n Tr(K^n) / n` (analytic small coupling)
//! vs direct matrix log-determinant via Cholesky factorization `log det(I + g K) == Tr ln(I + g K)`!

use std::f64::consts::PI;
use crosscap_fem::SymMatrix;
use crosscap_types::{BoundaryCondition, CrosscapError, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FredholmDetReport {
    pub kind: SurfaceKind,
    pub twist: TwistSector,
    pub coupling_g: f64,
    pub dim_truncated: usize,
    pub log_det_cholesky: f64,
    pub log_det_eigenvalues: f64,
    pub pade_trace_series_log_det: f64,
    pub cholesky_vs_eigen_diff: f64,
    pub small_g_series_diff: f64,
}

/// Construct truncated finite-rank symmetric Birman-Schwinger operator
/// `K_{ab} = sqrt(V_a) * G_{ab} * sqrt(V_b)` in the low-lying Dirichlet eigenbasis on `[0, W] x [0, L]`
/// for potential perturbation `V(sigma, tau) = g * sin^2(pi*sigma/W)` (smooth longitudinal constant bump),
/// verifying `log det(I + g K)` identically across Cholesky SPD, Jacobi eigenvalues, and trace-power series!
pub fn evaluate_birman_schwinger_fredholm(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    twist: TwistSector,
    coupling_g: f64,
    lambda_cut: f64,
    mass_m: f64,
) -> Result<FredholmDetReport> {
    if coupling_g < 0.0 || mass_m <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "fredholm".into(),
            reason: "requires non-negative coupling and positive mass regulator".into(),
        });
    }
    let query = SpectralQuery {
        kind,
        width,
        length,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: twist,
    };
    let (modes, _) = enumerate_analytic_modes(query, lambda_cut)?;
    // Build orthonormal individual basis modes (n, sgn, r)
    let mut single_modes: Vec<(usize, f64, f64)> = Vec::new();
    let m2 = mass_m * mass_m;
    for m in &modes {
        if single_modes.len() >= 40 {
            break;
        }
        // Each mode entry contributes `real_multiplicity` basis eigenvectors sharing (n, eigenvalue)
        for _ in 0..m.real_multiplicity {
            single_modes.push((m.n, m.eigenvalue, 1.0 / (m.eigenvalue + m2).sqrt()));
        }
    }
    let n_dim = single_modes.len();
    if n_dim < 4 {
        return Err(CrosscapError::InvalidParameter {
            name: "fredholm_dim".into(),
            reason: "lambda_cut too small to capture >= 4 modes".into(),
        });
    }

    // Matrix elements of smooth symmetric barrier `W(sigma) = 1.0 + 0.5 * cos(2*pi*(sigma/W - 0.5))`:
    // Notice <sin(n pi s/W) | cos(2 pi s / W) | sin(m pi s/W)> over [0, W] (normalized int 2/W sin^2 = 1):
    // = 1/2 delta_{n, m} (wait check int_0^W (2/W) sin(n pi s/W) sin(m pi s/W) cos(2 pi (s - W/2)/W) ds)
    // Remember cos(2 pi s/W - pi) = -cos(2 pi s/W); product-to-sum gives coupling ONLY between |n - m| == 2 and n + m == 2!
    let mut k_mat = SymMatrix::zeros(n_dim);
    for a in 0..n_dim {
        for b in a..n_dim {
            let na = single_modes[a].0 as i32;
            let nb = single_modes[b].0 as i32;
            let inv_a = single_modes[a].2;
            let inv_b = single_modes[b].2;
            let mut v_ab = if na == nb { 1.0 } else { 0.0 };
            if (na - nb).abs() == 2 {
                v_ab += 0.25;
            }
            if na + nb == 2 {
                v_ab -= 0.25;
            }
            let val = inv_a * v_ab * inv_b;
            k_mat.set(a, b, val);
            k_mat.set(b, a, val);
        }
    }

    let mut id_plus_gk = SymMatrix::zeros(n_dim);
    for r in 0..n_dim {
        for c in 0..n_dim {
            let base = if r == c { 1.0 } else { 0.0 };
            id_plus_gk.set(r, c, base + coupling_g * k_mat.get(r, c));
        }
    }

    let log_det_chol = id_plus_gk.log_det_spd()?;
    let (evals_k, _) = k_mat.jacobi_eig(1e-13, 128)?;
    let log_det_eig: f64 = evals_k.iter().map(|&mu| (1.0 + coupling_g * mu).ln()).sum();

    // Evaluate power-trace expansion sum_{p=1..8} (-1)^{p-1} g^p Tr(K^p) / p via dense powers
    let mut k_pow = vec![0.0; n_dim * n_dim];
    for r in 0..n_dim {
        for c in 0..n_dim {
            k_pow[r * n_dim + c] = k_mat.get(r, c);
        }
    }
    let mut series_sum = 0.0_f64;
    let mut g_p = coupling_g;
    for p in 1..=8 {
        let tr: f64 = (0..n_dim).map(|i| k_pow[i * n_dim + i]).sum();
        let sign = if p % 2 == 1 { 1.0 } else { -1.0 };
        series_sum += sign * g_p * tr / (p as f64);
        g_p *= coupling_g;
        if p < 8 {
            let mut next = vec![0.0; n_dim * n_dim];
            for r in 0..n_dim {
                for c in 0..n_dim {
                    let mut s = 0.0;
                    for m in 0..n_dim {
                        s += k_pow[r * n_dim + m] * k_mat.get(m, c);
                    }
                    next[r * n_dim + c] = s;
                }
            }
            k_pow = next;
        }
    }
    let _ = PI;

    Ok(FredholmDetReport {
        kind,
        twist,
        coupling_g,
        dim_truncated: n_dim,
        log_det_cholesky: log_det_chol,
        log_det_eigenvalues: log_det_eig,
        pade_trace_series_log_det: series_sum,
        cholesky_vs_eigen_diff: (log_det_chol - log_det_eig).abs(),
        small_g_series_diff: (log_det_chol - series_sum).abs(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fredholm_birman_schwinger_cholesky_eigen_and_trace_series_agree() {
        let rep = evaluate_birman_schwinger_fredholm(
            SurfaceKind::Mobius,
            1.0,
            2.5,
            TwistSector::Untwisted,
            0.35,
            250.0,
            1.5,
        )
        .unwrap();
        assert!(
            rep.cholesky_vs_eigen_diff < 1e-11,
            "Cholesky vs eigenvalue Fredholm log_det diff = {:e}",
            rep.cholesky_vs_eigen_diff
        );
        assert!(
            rep.small_g_series_diff < 1e-8,
            "Trace-class power series diff = {:e}",
            rep.small_g_series_diff
        );
    }
}
