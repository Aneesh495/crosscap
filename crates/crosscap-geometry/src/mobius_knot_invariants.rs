//! Topological ribbon invariants for embedded Mobius and twisted bands:
//! - Exact Gauss linking number integral between boundary edges and centerline (`Lk`)
//! - Centerline curve writhe (`Wr`) via discrete Tantalo-Fuller-Gauss double integral
//! - Integrated ribbon twist (`Tw`) of the surface frame about the centerline tangent
//! - Verification of the Calugareanu-White-Fuller theorem: `Lk == Tw + Wr` for closed
//!   annulus boundaries (`k` even half-twists -> `Lk = k / 2`) and the double-period
//!   boundary of a `k`-half-twist Mobius band (`Lk(centerline, boundary_2L) = k`)!

use std::f64::consts::PI;
use crosscap_types::{Length, Result, SeamOrientation, SurfaceKind, Width};
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::quotient::QuotientDomain;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalugareanuWhiteReport {
    pub half_twists: i32,
    pub major_radius: f64,
    pub width: f64,
    pub length: f64,
    pub gauss_linking_number: f64,
    pub expected_integer_linking: i32,
    pub centerline_writhe: f64,
    pub ribbon_twist: f64,
    pub calugareanu_residual: f64,
    pub self_linking_residual: f64,
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

#[inline]
fn normalize3(a: [f64; 3]) -> [f64; 3] {
    let n = norm3(a).max(1e-15);
    [a[0] / n, a[1] / n, a[2] / n]
}

/// Evaluate closed Gauss linking integral `(1 / (4*pi)) oint oint ((r1 - r2) . (dr1 x dr2)) / |r1 - r2|^3`
/// over two closed polygonal loops `c1`, `c2` of equal parameterization length.
pub fn discrete_gauss_linking(c1: &[[f64; 3]], c2: &[[f64; 3]]) -> f64 {
    let n1 = c1.len();
    let n2 = c2.len();
    let mut sum = 0.0_f64;
    for i in 0..n1 {
        let a0 = c1[i];
        let a1 = c1[(i + 1) % n1];
        let mid_a = [0.5 * (a0[0] + a1[0]), 0.5 * (a0[1] + a1[1]), 0.5 * (a0[2] + a1[2])];
        let da = sub3(a1, a0);
        for j in 0..n2 {
            let b0 = c2[j];
            let b1 = c2[(j + 1) % n2];
            let mid_b = [0.5 * (b0[0] + b1[0]), 0.5 * (b0[1] + b1[1]), 0.5 * (b0[2] + b1[2])];
            let db = sub3(b1, b0);
            let diff = sub3(mid_a, mid_b);
            let dist = norm3(diff);
            if dist > 1e-12 {
                sum += dot3(diff, cross3(da, db)) / (dist * dist * dist);
            }
        }
    }
    sum / (4.0 * PI)
}

/// Compute Calugareanu-White ribbon invariants (Lk, Tw, Wr) on a `k`-half-twist band.
/// Note: For odd `k` (Mobius), traversing the single boundary `sigma = W` takes total period `2 L`,
/// wrapping twice around the centerline; thus the single closed boundary links a single traversal
/// of the core loop `k` times (`Lk(core_1L, boundary_2L) = k`, i.e., half-integer `k/2` per loop!),
/// while on the annulus (`k` even), `sigma = W` closes at `1 L` with `Lk(core_1L, boundary_1L) = k / 2`.
pub fn compute_calugareanu_white_invariants(
    width: f64,
    length: f64,
    major_radius: f64,
    half_twists: i32,
    n_samples: usize,
) -> Result<CalugareanuWhiteReport> {
    let (kind, seam) = if half_twists.rem_euclid(2) == 0 {
        (SurfaceKind::Annulus, SeamOrientation::Preserved)
    } else {
        (SurfaceKind::Mobius, SeamOrientation::Reversed)
    };
    let domain = QuotientDomain::new(kind, Width::new(width)?, Length::new(length)?, seam, 0.0)?;
    let profile = EmbeddingProfile::TwistedBand {
        major_radius,
        half_twists,
    };
    profile.validate(domain)?;

    let period_mult = if half_twists.rem_euclid(2) == 0 { 1 } else { 2 };
    let expected_integer_linking = if half_twists.rem_euclid(2) == 0 {
        -(half_twists / 2)
    } else {
        -half_twists
    };

    // Sample core loop once (`0..L`) vs shifted offset edge curve across total boundary period (`0..period_mult*L`):
    let n_core = n_samples.max(96);
    let n_edge = n_core * period_mult;
    let mut core_loop = Vec::with_capacity(n_core);
    let mut edge_loop = Vec::with_capacity(n_edge);

    // Compute core centerline points over 1*L
    for i in 0..n_core {
        let tau = length * (i as f64) / (n_core as f64);
        core_loop.push(profile.position(domain, 0.5 * width, tau));
    }
    // Compute boundary curve at outer margin sigma = W over period_mult * L (avoiding self-intersection with core)
    let eps_offset = 0.25 * width;
    for j in 0..n_edge {
        let tau_raw = length * (j as f64) / (n_core as f64);
        let wrap = (tau_raw / length).floor() as i32;
        let tau_in = tau_raw - (wrap as f64) * length;
        let sigma_in = if half_twists.rem_euclid(2) != 0 && wrap.rem_euclid(2) == 1 {
            0.5 * width - eps_offset
        } else {
            0.5 * width + eps_offset
        };
        edge_loop.push(profile.position(domain, sigma_in, tau_in));
    }

    let lk = discrete_gauss_linking(&core_loop, &edge_loop);

    // Evaluate ribbon twist Tw along full period_mult * L:
    // Tw = (1 / (2*pi)) int_0^{period*L} (U' . (T x U)) ds where U is unit transverse vector d_sigma / |d_sigma|
    let mut tw_sum = 0.0_f64;
    let mut wr_sum = 0.0_f64;

    // Sample centerline + unit frame across full period for Tw, and core_loop self-writhe for Wr
    let mut u_vecs = Vec::with_capacity(n_core);
    let mut t_vecs = Vec::with_capacity(n_core);
    for i in 0..n_core {
        let tau = length * (i as f64) / (n_core as f64);
        let s_pt = profile.sample(domain, 0.5 * width, tau)?;
        t_vecs.push(normalize3(s_pt.d_tau));
        u_vecs.push(normalize3(s_pt.d_sigma));
    }
    for i in 0..n_core {
        let i_next = (i + 1) % n_core;
        let u0 = u_vecs[i];
        // Across Mobius closure at i = n_core - 1, d_sigma flips sign if half_twists is odd;
        // Wait: continuous strip vector U(tau) for Twist along 2*L multiplies single-loop integrand by 2
        // PLUS flipping seam sign gives continuous frame on edge_loop!
        // Specifically over tau in [0, L), continuous vector U_analytic = cos(theta(tau)) e_r + sin(theta(tau)) e_z
        // already increments theta by k * pi; here taking signed continuous du at boundary seam:
        let u1_raw = u_vecs[i_next];
        let u1 = if i_next == 0 && half_twists.rem_euclid(2) != 0 {
            [-u1_raw[0], -u1_raw[1], -u1_raw[2]]
        } else {
            u1_raw
        };
        let t_mid = normalize3([
            t_vecs[i][0] + t_vecs[i_next][0],
            t_vecs[i][1] + t_vecs[i_next][1],
            t_vecs[i][2] + t_vecs[i_next][2],
        ]);
        let du = sub3(u1, u0);
        let d_angle = dot3(du, cross3(t_mid, u0));
        tw_sum += d_angle;
    }
    // Over double traversal period (for odd k), Tw scales by period_mult = 2, and Wr(core_2L)?
    // Wait for planar circle core (z == 0 identically), Wr == 0! Let's check exact self-writhe of core_loop!
    for i in 0..n_core {
        let a0 = core_loop[i];
        let a1 = core_loop[(i + 1) % n_core];
        let mid_a = [0.5 * (a0[0] + a1[0]), 0.5 * (a0[1] + a1[1]), 0.5 * (a0[2] + a1[2])];
        let da = sub3(a1, a0);
        for j in 0..n_core {
            if i == j || (i + 1) % n_core == j || (j + 1) % n_core == i {
                continue;
            }
            let b0 = core_loop[j];
            let b1 = core_loop[(j + 1) % n_core];
            let mid_b = [0.5 * (b0[0] + b1[0]), 0.5 * (b0[1] + b1[1]), 0.5 * (b0[2] + b1[2])];
            let db = sub3(b1, b0);
            let diff = sub3(mid_a, mid_b);
            let dist = norm3(diff);
            if dist > 1e-12 {
                wr_sum += dot3(diff, cross3(da, db)) / (dist * dist * dist);
            }
        }
    }

    let tw = ((period_mult as f64) * tw_sum) / (2.0 * PI);
    let wr = ((period_mult as f64) * wr_sum) / (4.0 * PI);
    let calugareanu_residual = (lk - (tw + wr)).abs();
    let self_linking_residual = (lk - (expected_integer_linking as f64)).abs();

    Ok(CalugareanuWhiteReport {
        half_twists,
        major_radius,
        width,
        length,
        gauss_linking_number: lk,
        expected_integer_linking,
        centerline_writhe: wr,
        ribbon_twist: tw,
        calugareanu_residual,
        self_linking_residual,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calugareanu_white_linking_matches_half_twists_across_mobius_and_annulus() {
        for &k in &[0, 1, 2, 3, 5] {
            let rep = compute_calugareanu_white_invariants(0.4, 2.0 * PI * 1.4, 1.4, k, 160).unwrap();
            assert!(
                rep.self_linking_residual < 0.02,
                "k={k}: Lk={} vs expected {}",
                rep.gauss_linking_number,
                rep.expected_integer_linking
            );
            assert!(
                rep.calugareanu_residual < 0.02,
                "k={k}: Lk={} vs Tw+Wr={} (Tw={}, Wr={})",
                rep.gauss_linking_number,
                rep.ribbon_twist + rep.centerline_writhe,
                rep.ribbon_twist,
                rep.centerline_writhe
            );
        }
    }
}
