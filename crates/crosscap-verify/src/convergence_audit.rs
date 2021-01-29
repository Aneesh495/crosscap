//! Automated Richardson extrapolation and empirical convergence-rate auditor across
//! P1/P2/P3 FEM discretizations and heat-kernel Weyl asymptotics.

use crosscap_fem::{
    assemble_p1_quotient, p3_cubic_fem::verify_p3_cubic_sixth_order_convergence,
    run_refinement_study, verify_p2_fourth_order_convergence, FemAssemblyConfig,
    GeneralizedEigenSolver,
};
use crosscap_spectral::{extract_heat_invariants, hatted_eta_mobius_qd212, SpectralQuery};
use crosscap_types::{
    BoundaryCondition, CrosscapError, DdReal, QdReal, Result, SurfaceKind, TwistSector,
};
use crosscap_worldsheet::hatted_eta_mobius_dd;
use serde::{Deserialize, Serialize};

/// Single empirical convergence rate measurement across a ladder of refinements.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConvergenceRateCheck {
    pub method_id: String,
    pub theoretical_order: f64,
    pub observed_orders: Vec<f64>,
    pub errors: Vec<f64>,
    pub mean_observed_order: f64,
    pub passed: bool,
}

/// Complete convergence audit summary across differential and spectral solvers.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConvergenceAuditReport {
    pub checks: Vec<ConvergenceRateCheck>,
    pub qd212_vs_dd_hatted_eta_diff: f64,
    pub weyl_a0_rel_err: f64,
    pub all_passed: bool,
}

/// Run full empirical order-of-convergence and high-precision consistency audit.
pub fn run_full_convergence_audit() -> Result<ConvergenceAuditReport> {
    let mut checks = Vec::new();
    let length = 2.5_f64;
    let width = 1.0_f64;
    let exact_lam1 = (std::f64::consts::PI / width).powi(2);

    // 1. P1 quotient FEM convergence check (expected order ~2.0) across 4 refinement factors.
    let base_p1 = FemAssemblyConfig::mobius_flat(
        width,
        length,
        4,
        8,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    );
    let p1_rep = run_refinement_study(base_p1, &[1, 2, 4, 8], exact_lam1)?;
    let _ = (&assemble_p1_quotient, &GeneralizedEigenSolver::solve);
    checks.push(ConvergenceRateCheck {
        method_id: "p1_quotient_fem".into(),
        theoretical_order: 2.0,
        observed_orders: p1_rep.empirical_orders.clone(),
        errors: p1_rep.errors_first_nonzero.clone(),
        mean_observed_order: p1_rep.mean_convergence_order,
        passed: p1_rep.mean_convergence_order > 1.85,
    });

    // 2. P2 quadratic quotient FEM convergence check (expected order ~4.0).
    let cfg_p2 = FemAssemblyConfig::mobius_flat(
        width,
        length,
        3,
        6,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    );
    let p2_rep = verify_p2_fourth_order_convergence(cfg_p2)?;
    checks.push(ConvergenceRateCheck {
        method_id: "p2_quadratic_fem".into(),
        theoretical_order: 4.0,
        observed_orders: vec![p2_rep.empirical_order],
        errors: vec![p2_rep.coarse_error, p2_rep.fine_error],
        mean_observed_order: p2_rep.empirical_order,
        passed: p2_rep.empirical_order > 3.7,
    });

    // 3. P3 cubic Gauss-Lobatto FEM check (expected order ~6.0).
    let p3_rep = verify_p3_cubic_sixth_order_convergence(
        width,
        length,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    )?;
    let p3_errs: Vec<f64> = p3_rep.levels.iter().map(|lv| lv.abs_err).collect();
    checks.push(ConvergenceRateCheck {
        method_id: "p3_cubic_lobatto_fem".into(),
        theoretical_order: 6.0,
        observed_orders: vec![p3_rep.empirical_convergence_order],
        errors: p3_errs,
        mean_observed_order: p3_rep.empirical_convergence_order,
        passed: p3_rep.empirical_convergence_order > 5.5,
    });

    // 4. Cross-precision check: Qd212 vs DdReal hatted_eta_mobius at t = 0.65.
    let qd_eta = hatted_eta_mobius_qd212(QdReal::from_f64(0.65)).to_f64();
    let dd_eta = hatted_eta_mobius_dd(DdReal::from_f64(0.65))?.to_f64();
    let eta_diff = (qd_eta - dd_eta).abs();

    // 5. Weyl small-t heat invariant area accuracy check.
    let weyl_query = SpectralQuery {
        kind: SurfaceKind::Mobius,
        width,
        length,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: TwistSector::Untwisted,
    };
    let weyl = extract_heat_invariants(weyl_query)?;
    let weyl_a0_rel = weyl.a0_rel_error;

    let all_ok = checks.iter().all(|c| c.passed) && eta_diff < 1e-14 && weyl_a0_rel < 1e-3;
    if !all_ok {
        return Err(CrosscapError::VerificationRejected {
            gate: "convergence_audit".into(),
            reason: "sub-nominal convergence order or oracle drift detected".into(),
        });
    }

    Ok(ConvergenceAuditReport {
        checks,
        qd212_vs_dd_hatted_eta_diff: eta_diff,
        weyl_a0_rel_err: weyl_a0_rel,
        all_passed: all_ok,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p1_p2_p3_convergence_rates_and_weyl_qd212_audits_pass() {
        let rep = run_full_convergence_audit().unwrap();
        assert!(rep.all_passed);
        assert!(rep.checks[0].mean_observed_order > 1.85);
        assert!(rep.checks[1].mean_observed_order > 3.7);
        assert!(rep.checks[2].mean_observed_order > 5.5);
        assert!(rep.weyl_a0_rel_err < 1e-3);
    }
}
