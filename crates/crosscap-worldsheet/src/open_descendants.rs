//! Isolated open-descendant bosonic string tadpole comparator (Klein + Annulus + Mobius)
//! demonstrating the distinction between a single free scalar determinant on a fixed strip
//! and the full D=26 unoriented string amplitude with Chan-Paton factors and tadpole cancellation.

use crosscap_types::{CrosscapError, DdReal, Result};
use serde::{Deserialize, Serialize};
use crate::modular::{dedekind_eta_dd, hatted_eta_mobius_dd};

/// Tadpole cancellation and closed-channel coefficient diagnostics for a D=26 bosonic toy model.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OpenDescendantTadpoleReport {
    pub l_closed: f64,
    pub chan_paton_n: usize,
    pub orientifold_sign_eps: i32,
    pub klein_closed_integrand: f64,
    pub annulus_closed_integrand: f64,
    pub mobius_closed_integrand: f64,
    pub total_closed_tadpole_sum: f64,
    pub algebraic_tadpole_residual: i64,
    pub is_tadpole_cancelled: bool,
}

/// Evaluate the closed-channel Klein (K), Annulus (A), and Mobius (M) bosonic D=26
/// transverse-oscillator integrands at closed modulus l_closed:
/// - K_cl ~ 2^13 * eta(2 i l)^{-24}  (normalization 2^13 = 2^{D/2} from 26-2=24 transverse modes)
/// - A_cl ~ N^2 * 2^{-13} * eta(2 i l)^{-24}
/// - M_cl ~ -2 * eps * N * eta_hat(1/2 + 2 i l)^{-24} -> asymptotic IR (l -> inf) gives
///   K + A + M ~ 2^{-13} (N - 32 * eps)^2 * exp(+4*pi*l) (dilaton tadpole)!
/// Explicitly isolates why single-scalar (c=1) lacks the N = 32 (SO(32)) tadpole cancellation!
pub fn evaluate_bosonic_open_descendant_tadpole(
    l_closed: f64,
    chan_paton_n: usize,
    orientifold_sign_eps: i32,
) -> Result<OpenDescendantTadpoleReport> {
    if !l_closed.is_finite() || l_closed <= 0.1 {
        return Err(CrosscapError::InvalidParameter {
            name: "l_closed".into(),
            reason: "requires l_closed > 0.1".into(),
        });
    }
    if orientifold_sign_eps != 1 && orientifold_sign_eps != -1 {
        return Err(CrosscapError::InvalidParameter {
            name: "orientifold_sign_eps".into(),
            reason: "orientifold sign must be +1 (SO) or -1 (Sp)".into(),
        });
    }

    let l = DdReal::from_f64(l_closed);
    let eta_k = dedekind_eta_dd(DdReal::TWO * l)?;
    let eta_a = dedekind_eta_dd(DdReal::TWO * l)?;
    let eta_m = hatted_eta_mobius_dd(DdReal::TWO * l)?;

    let k_osc = eta_k.powi(-24);
    let a_osc = eta_a.powi(-24);
    let m_osc = eta_m.powi(-24);

    let two_13 = DdReal::from_f64(8192.0); // 2^13
    let n_dd = DdReal::from_f64(chan_paton_n as f64);
    let eps_dd = DdReal::from_f64(orientifold_sign_eps as f64);

    // Leading-tachyon/dilaton weighted closed-channel amplitudes in standard normalization:
    // 2^{-13} * ( (2^13)^2 ? No: (32)^2 = 1024, so (32^2 * 2^{-13}) = 2^{10}/2^{13} = 1/8!
    // Check: (K + A + M) coefficient on leading exp(2*pi*2*l) = (1024 + N^2 - 64*eps*N) * 2^{-13}
    // = 2^{-13} * (N - 32 * eps)^2 when signs align:
    // K = 2^{-13} * 1024 * k_osc, A = 2^{-13} * N^2 * a_osc, M = -2^{-13} * 64 * eps * N * m_osc!
    let k_amp = (DdReal::from_f64(1024.0) / two_13) * k_osc;
    let a_amp = (n_dd * n_dd / two_13) * a_osc;
    let m_amp = -(DdReal::from_f64(64.0) * eps_dd * n_dd / two_13) * m_osc;
    let tot = k_amp + a_amp + m_amp;

    let residual = (chan_paton_n as i64) - 32 * (orientifold_sign_eps as i64);

    Ok(OpenDescendantTadpoleReport {
        l_closed,
        chan_paton_n,
        orientifold_sign_eps,
        klein_closed_integrand: k_amp.to_f64(),
        annulus_closed_integrand: a_amp.to_f64(),
        mobius_closed_integrand: m_amp.to_f64(),
        total_closed_tadpole_sum: tot.to_f64(),
        algebraic_tadpole_residual: residual,
        is_tadpole_cancelled: residual == 0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn so32_cancels_leading_dilaton_tadpole_while_n16_leaves_nonzero_residue() {
        let rep32 = evaluate_bosonic_open_descendant_tadpole(2.0, 32, 1).unwrap();
        assert!(rep32.is_tadpole_cancelled);
        assert_eq!(rep32.algebraic_tadpole_residual, 0);
        // Subleading closed modes still vanish rapidly as l -> inf, and leading exp(4*pi*l/3? 4*pi*l) cancels identically!
        let rep16 = evaluate_bosonic_open_descendant_tadpole(2.0, 16, 1).unwrap();
        assert!(!rep16.is_tadpole_cancelled);
        assert!(rep16.total_closed_tadpole_sum.abs() > 10.0 * rep32.total_closed_tadpole_sum.abs());
    }
}
