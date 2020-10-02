//! Extended independent semantic replay oracles for P2 convergence, Hodge Betti,
//! Stiefel-Whitney w1, Casimir split invariance, and Fock-space crosscap overlap.

use crosscap_fem::{
    solve_hodge_1_laplacian, verify_p2_fourth_order_convergence, FemAssemblyConfig,
};
use crosscap_spectral::{compute_casimir_energy_dd, SpectralQuery};
use crosscap_topology::{
    build_quotient_mesh, compute_stiefel_whitney_w1, MeshSpec,
};
use crosscap_types::{BoundaryCondition, Result, SurfaceKind, TwistSector};
use crosscap_worldsheet::verify_fock_crosscap_overlap;
use serde::{Deserialize, Serialize};

/// Result of running extended independent physical/topological consistency replays.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExtendedReplaySummary {
    pub p2_empirical_order: f64,
    pub hodge_mobius_betti1: usize,
    pub stiefel_whitney_nontrivial: bool,
    pub casimir_split_diff: f64,
    pub fock_overlap_rel_diff: f64,
    pub all_passed: bool,
}

/// Independently execute and verify extended physics/topology checks.
pub fn run_extended_replay_checks() -> Result<ExtendedReplaySummary> {
    let p2 = verify_p2_fourth_order_convergence(FemAssemblyConfig::mobius_flat(
        1.0,
        2.5,
        3,
        6,
        BoundaryCondition::Dirichlet,
        TwistSector::Untwisted,
    ))?;

    let mesh = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 3, 5))?;
    let hodge = solve_hodge_1_laplacian(&mesh, false)?;
    let sw = compute_stiefel_whitney_w1(&mesh)?;

    let q = SpectralQuery {
        kind: SurfaceKind::Mobius,
        width: 1.0,
        length: 2.0,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: TwistSector::Untwisted,
    };
    let (c1, _) = compute_casimir_energy_dd(q, 0.2)?;
    let (c2, _) = compute_casimir_energy_dd(q, 0.45)?;
    let cas_diff = (c1 - c2).abs().to_f64();

    let fock = verify_fock_crosscap_overlap(1.2, 24)?;

    let ok = p2.empirical_order > 3.7
        && hodge.num_harmonic_one_forms == 1
        && sw.is_cocycle
        && !sw.is_coboundary_trivial
        && cas_diff < 1e-10
        && fock.rel_diff < 1e-13;

    Ok(ExtendedReplaySummary {
        p2_empirical_order: p2.empirical_order,
        hodge_mobius_betti1: hodge.num_harmonic_one_forms,
        stiefel_whitney_nontrivial: !sw.is_coboundary_trivial,
        casimir_split_diff: cas_diff,
        fock_overlap_rel_diff: fock.rel_diff,
        all_passed: ok,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extended_replay_checks_all_pass() {
        let rep = run_extended_replay_checks().unwrap();
        assert!(rep.all_passed, "{rep:?}");
    }
}
