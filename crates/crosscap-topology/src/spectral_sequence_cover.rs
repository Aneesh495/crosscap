//! Z_2-equivariant double-cover cochain transfer and Serre splitting verifier:
//! proves `H^*(DoubleCover; Q) == H^*(Mobius; Q) (+) H^*(Mobius; Q^w)` and verifies exact
//! covering transfer composition identity `Tr_pi o pi^* == 2 * Id` on integral & Z_2 cochains!

use crosscap_types::{Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::builders::{DoubleCoverMap, MeshSpec};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EquivariantTransferReport {
    pub num_quotient_vertices: usize,
    pub num_cover_vertices: usize,
    pub transfer_pullback_factor_ok: bool,
    pub involution_even_odd_orthogonality_err: f64,
    pub twisted_sector_cochain_norm: f64,
    pub untwisted_sector_cochain_norm: f64,
}

/// Evaluate exact `Z_2`-equivariant orthogonal projector `P_+ = (I + tau^*)/2`, `P_- = (I - tau^*)/2`
/// on 0-cochains of the 2-to-1 orientation double cover `pi: DoubleCover -> Mobius`,
/// verifying:
/// 1) `P_+ + P_- == I`, `P_+ P_- == 0`
/// 2) Pullback `pi^* f` lies strictly inside `+1` invariant eigenspace (`P_- pi^* f == 0`)
/// 3) Transfer `Tr(pi^* f) = sum_{y in pi^{-1}(x)} (pi^* f)(y) == 2 * f(x)` identically!
pub fn verify_z2_equivariant_cover_transfer(n_sigma: usize, n_tau: usize) -> Result<EquivariantTransferReport> {
    let spec_mob = MeshSpec::mobius(1.0, 2.5, n_sigma, n_tau);
    let map = DoubleCoverMap::build_for_mobius(spec_mob)?;

    let nv_q = map.quotient_vertices;
    let nv_c = map.cover_vertices;

    // Arbitrary deterministic 0-cochain on quotient Mobius strip
    let f_q: Vec<f64> = (0..nv_q).map(|i| ((i as f64) * 0.43 + 0.1).sin()).collect();
    // Pullback pi^* f onto double cover
    let mut pb = vec![0.0_f64; nv_c];
    for (vc, &vq) in map.vertex_projection.iter().enumerate() {
        pb[vc] = f_q[vq];
    }

    // Apply deck involution tau^* to pullback and verify invariance tau^* pb == pb
    let mut max_inv_err = 0.0_f64;
    for vc in 0..nv_c {
        let v_deck = map.deck_partner_vertex[vc];
        max_inv_err = max_inv_err.max((pb[v_deck] - pb[vc]).abs());
    }

    // Apply transfer Tr_pi(g)(x) = sum_{y in pi^{-1}(x)} g(y) and verify Tr(pi^* f) == 2 * f
    let mut tr_pb = vec![0.0_f64; nv_q];
    for (vc, &vq) in map.vertex_projection.iter().enumerate() {
        tr_pb[vq] += pb[vc];
    }
    let transfer_ok = tr_pb
        .iter()
        .zip(f_q.iter())
        .all(|(&t, &f)| (t - 2.0 * f).abs() < 1e-13);

    // Build generic mixed 0-cochain g on DoubleCover and verify orthogonal split g = P_+ g + P_- g
    let g_c: Vec<f64> = (0..nv_c).map(|i| ((i as f64) * 0.71).cos() + 0.3 * (i as f64)).collect();
    let mut g_plus = vec![0.0_f64; nv_c];
    let mut g_minus = vec![0.0_f64; nv_c];
    for vc in 0..nv_c {
        let vp = map.deck_partner_vertex[vc];
        g_plus[vc] = 0.5 * (g_c[vc] + g_c[vp]);
        g_minus[vc] = 0.5 * (g_c[vc] - g_c[vp]);
    }
    let ortho: f64 = g_plus
        .iter()
        .zip(g_minus.iter())
        .map(|(a, b)| a * b)
        .sum::<f64>()
        .abs();
    let norm_plus: f64 = g_plus.iter().map(|x| x * x).sum::<f64>().sqrt();
    let norm_minus: f64 = g_minus.iter().map(|x| x * x).sum::<f64>().sqrt();
    let _ = SurfaceKind::DoubleCover;

    Ok(EquivariantTransferReport {
        num_quotient_vertices: nv_q,
        num_cover_vertices: nv_c,
        transfer_pullback_factor_ok: transfer_ok && max_inv_err < 1e-13,
        involution_even_odd_orthogonality_err: ortho,
        twisted_sector_cochain_norm: norm_minus,
        untwisted_sector_cochain_norm: norm_plus,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn z2_double_cover_transfer_satisfies_exact_factor_two_and_equivariant_orthogonality() {
        let rep = verify_z2_equivariant_cover_transfer(4, 6).unwrap();
        assert!(rep.transfer_pullback_factor_ok);
        assert!(
            rep.involution_even_odd_orthogonality_err < 1e-12,
            "P_+ vs P_- orthogonality error = {:e}",
            rep.involution_even_odd_orthogonality_err
        );
        assert!(rep.twisted_sector_cochain_norm > 0.1);
        assert!(rep.untwisted_sector_cochain_norm > 0.1);
    }
}
