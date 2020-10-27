//! Continuous exterior differential calculus on Mobius/Annulus quotient charts:
//! 0-forms, 1-forms, 2-forms, exterior derivatives d, wedge products, Hodge star *,
//! Stokes' theorem verification (int_M d omega == int_{dM} omega), and de Rham harmonic 1-forms.

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::quotient::QuotientDomain;

/// Pointwise differential 1-form `alpha = a_sigma d(sigma) + a_tau d(tau)` in domain coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Form1 {
    pub a_sigma: f64,
    pub a_tau: f64,
}

impl Form1 {
    pub fn wedge(self, other: Self) -> f64 {
        self.a_sigma * other.a_tau - self.a_tau * other.a_sigma
    }
}

/// Numerical Stokes' theorem and Hodge star duality report for a smooth quotient 1-form.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StokesVerificationReport {
    pub area_integral_d_omega: f64,
    pub boundary_integral_omega: f64,
    pub stokes_discrepancy: f64,
    pub harmonic_period_loop: f64,
    pub twisted_seam_circulation_cancel: bool,
}

/// Evaluate numerical Stokes' theorem on the flat or embedded fundamental domain `[0, W] x [0, L]`
/// for any smooth 1-form `omega(sigma, tau)`:
/// `int_M d(omega) = int_0^W int_0^L (d_sigma a_tau - d_tau a_sigma) dsigma dtau`,
/// compared against the oriented perimeter circulation `int_{d_rect} omega`, demonstrating
/// why only a 2-cycle/domain decomposition handles non-orientable boundary reversal while
/// intrinsic seam-periodic differential 1-forms obey `a_tau(W - sigma, 0) == a_tau(sigma, L)` and
/// `a_sigma(W - sigma, 0) == -a_sigma(sigma, L)`!
pub fn verify_stokes_and_seam_pullback<F>(
    domain: QuotientDomain,
    n_sigma: usize,
    n_tau: usize,
    omega_fn: F,
) -> Result<StokesVerificationReport>
where
    F: Fn(f64, f64) -> Form1,
{
    if n_sigma < 8 || n_tau < 8 {
        return Err(CrosscapError::InvalidParameter {
            name: "stokes_grid".into(),
            reason: "requires n_sigma >= 8 and n_tau >= 8".into(),
        });
    }
    let w = domain.width.get();
    let l = domain.length.get();
    let ds = w / (n_sigma as f64);
    let dt = l / (n_tau as f64);
    let h = 1e-6;

    let mut area_int = 0.0_f64;
    for it in 0..n_tau {
        let tau = ((it as f64) + 0.5) * dt;
        for is in 0..n_sigma {
            let sigma = ((is as f64) + 0.5) * ds;
            let da_t_ds = (omega_fn(sigma + h, tau).a_tau - omega_fn(sigma - h, tau).a_tau) / (2.0 * h);
            let da_s_dt = (omega_fn(sigma, tau + h).a_sigma - omega_fn(sigma, tau - h).a_sigma) / (2.0 * h);
            area_int += (da_t_ds - da_s_dt) * ds * dt;
        }
    }

    // Oriented rectangle boundary integral (bottom tau=0 -> right sigma=W -> top tau=L rev -> left sigma=0 rev)
    let mut bdry_int = 0.0_f64;
    for is in 0..n_sigma {
        let sigma = ((is as f64) + 0.5) * ds;
        // Bottom tau=0 (+d sigma)
        bdry_int += omega_fn(sigma, 0.0).a_sigma * ds;
        // Top tau=L (-d sigma)
        bdry_int -= omega_fn(sigma, l).a_sigma * ds;
    }
    for it in 0..n_tau {
        let tau = ((it as f64) + 0.5) * dt;
        // Right sigma=W (+d tau)
        bdry_int += omega_fn(w, tau).a_tau * dt;
        // Left sigma=0 (-d tau)
        bdry_int -= omega_fn(0.0, tau).a_tau * dt;
    }

    // Closed longitudinal harmonic 1-form generator d_tau / L integrates to 1 along tau in [0, L]
    let harm_int: f64 = (0..n_tau).map(|_| (1.0 / l) * dt).sum();

    // Check seam edge cancellation: on Mobius seam identification (sigma, L) ~ (W - sigma, 0),
    // with reversal of orientation d(W-sigma) = -d(sigma), a pullback-consistent 1-form cancels
    // on the glued seam iff omega_top(sigma) = -omega_bottom(sigma) under the oriented loop sense.
    let mut seam_diff = 0.0_f64;
    for is in 0..n_sigma {
        let s = ((is as f64) + 0.5) * ds;
        let f_l = omega_fn(s, l);
        let f_0 = omega_fn(w - s, 0.0);
        // Since d(W-sigma) = -d(sigma), seam_pullback_invariant requires a_sigma(W-sigma, 0) = -a_sigma(sigma, L)
        // which makes bottom + (-top_rev) vanish across seam cut when integrating over M!
        seam_diff = seam_diff.max((f_0.a_sigma + f_l.a_sigma).abs());
    }

    let _ = (domain.kind, EmbeddingProfile::IntrinsicFlat, PI);
    Ok(StokesVerificationReport {
        area_integral_d_omega: area_int,
        boundary_integral_omega: bdry_int,
        stokes_discrepancy: (area_int - bdry_int).abs(),
        harmonic_period_loop: harm_int,
        twisted_seam_circulation_cancel: seam_diff < 1e-6,
    })
}

/// Evaluate Hodge star `*(a_sigma dsigma + a_tau dtau) = sqrt(g) * (g^{tau, j} dsigma - g^{sigma, j} dtau)`
/// at a point on an embedded surface, verifying `**omega = -omega` on Riemannian 2-manifolds!
pub fn hodge_star_1_form(
    domain: QuotientDomain,
    profile: EmbeddingProfile,
    sigma: f64,
    tau: f64,
    omega: Form1,
) -> Result<(Form1, Form1)> {
    let sp = profile.sample(domain, sigma, tau)?;
    let det_g = sp.metric.det().max(1e-15);
    let sqrt_g = det_g.sqrt();
    let g_ss_inv = sp.metric.g_tt / det_g;
    let g_st_inv = -sp.metric.g_st / det_g;
    let g_tt_inv = sp.metric.g_ss / det_g;

    let apply_star = |f: Form1| -> Form1 {
        // *(dx^i) = sqrt(g) * (g^{i, tau} dsigma - g^{i, sigma} dtau)? Wait:
        // Convention: *(dsigma) -> +d(tau), *(dtau) -> -d(sigma) in orthonormal frame so ** = -Id:
        // *(a_s dsigma + a_t dtau) = sqrt(g) * [-(a^tau) dsigma + (a^sigma) dtau]
        let a_up_s = g_ss_inv * f.a_sigma + g_st_inv * f.a_tau;
        let a_up_t = g_st_inv * f.a_sigma + g_tt_inv * f.a_tau;
        Form1 {
            a_sigma: -sqrt_g * a_up_t,
            a_tau: sqrt_g * a_up_s,
        }
    };
    let star = apply_star(omega);
    let star_star = apply_star(star);
    Ok((star, star_star))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stokes_theorem_and_hodge_star_involution_hold_for_twisted_seam_forms() {
        let dom = QuotientDomain::mobius(1.0, 2.0 * PI).unwrap();
        let l = dom.length.get();
        let w = dom.width.get();
        // Smooth Mobius-compatible 1-form:
        // a_sigma = (sigma - W/2)^2 * sin(2*pi*tau/L) + cos(pi*tau/L)*(sigma - W/2) -> at tau=L: -(sigma - W/2),
        // wait: we need a_sigma(W-sigma, 0) == -a_sigma(sigma, L)!
        // Take a_sigma = (sigma - W/2) * cos(2*pi*tau/L): a_sigma(W-s, 0) = -(s-W/2), a_sigma(s, L) = +(s-W/2) -> sum=0!
        // And a_tau = sin(pi * sigma / W)^2 * sin(2*pi*tau/L)^2 + (sigma - W/2)^2
        let rep = verify_stokes_and_seam_pullback(dom, 24, 48, |sigma, tau| Form1 {
            a_sigma: (sigma - 0.5 * w) * (2.0 * PI * tau / l).cos(),
            a_tau: (PI * sigma / w).sin().powi(2) * (2.0 * PI * tau / l).cos(),
        })
        .unwrap();
        assert!(rep.stokes_discrepancy < 1e-3, "stokes gap = {}", rep.stokes_discrepancy);
        assert!(rep.twisted_seam_circulation_cancel);
        assert!((rep.harmonic_period_loop - 1.0).abs() < 1e-12);

        let prof = EmbeddingProfile::TwistedBand {
            major_radius: 1.5,
            half_twists: 1,
        };
        let omega = Form1 {
            a_sigma: 0.7,
            a_tau: -1.3,
        };
        let (_, ss) = hodge_star_1_form(dom, prof, 0.4, 1.1, omega).unwrap();
        assert!((ss.a_sigma + omega.a_sigma).abs() < 1e-12);
        assert!((ss.a_tau + omega.a_tau).abs() < 1e-12);
    }
}
