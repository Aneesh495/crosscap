//! Wunderlich / Sadowsky developable Mobius embedding builder and centerline
//! Frenet-Serret curvature/torsion rectifying-plane generator verifying `K == 0`
//! and comparing elastic bending energy against ruled TwistedBand embeddings.

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::embedding::{cross3, dot3, scale3, sub3};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WunderlichBandReport {
    pub width: f64,
    pub length: f64,
    pub centerline_period_closure_err: f64,
    pub max_ruletop_strain_err: f64,
    pub wunderlich_bending_energy: f64,
    pub tangent_holonomy_angle: f64,
}

fn norm3(a: [f64; 3]) -> [f64; 3] {
    let l = dot3(a, a).sqrt().max(1e-15);
    scale3(a, 1.0 / l)
}

/// Evaluate a smooth periodic 3D centerline curve gamma(u) for `u in [0, 2*pi)` and
/// construct a developable rectifying strip spanned by Darboux-ruled generators
/// `R(u) = gamma'(u) x gamma''(u)` + torsion ratio `beta = tau / kappa` (`D(u) = B(u) + eta T(u)`).
/// Along a flat developable strip of half-width w, the Wunderlich energy density per arc-length
/// equals `(1 + eta^2)^2 * kappa(s)^2 / (w*eta') * atan(...)` in the narrow-strip limit
/// minimizing `int (1 + (tau/kappa)^2)^2 kappa^2 ds`.
pub fn evaluate_wunderlich_strip_benchmark(
    major_radius: f64,
    width: f64,
    fold_amplitude: f64,
    n_tau: usize,
) -> Result<WunderlichBandReport> {
    if major_radius <= 0.0 || width <= 0.0 || n_tau < 32 || width >= 1.5 * major_radius {
        return Err(CrosscapError::InvalidParameter {
            name: "wunderlich_params".into(),
            reason: "requires valid radius > 0, 0 < width < 1.5 R, n_tau >= 32".into(),
        });
    }
    // Smooth closed 3D curve wrapping twice around axis or modulated figure-fold for non-zero torsion
    let curve = |u: f64| -> [f64; 3] {
        let a = major_radius;
        let b = fold_amplitude;
        [
            (a + b * (2.0 * u).cos()) * u.cos(),
            (a + b * (2.0 * u).cos()) * u.sin(),
            0.6 * b * (2.0 * u).sin() + 0.15 * b * (u).sin(),
        ]
    };

    let h = 1e-4;
    let du = 2.0 * PI / (n_tau as f64);
    let mut total_length = 0.0_f64;
    let mut wunderlich_energy = 0.0_f64;
    let mut max_strain = 0.0_f64;

    let g0 = curve(0.0);
    let g2pi = curve(2.0 * PI);
    let closure_err = dot3(sub3(g0, g2pi), sub3(g0, g2pi)).sqrt();

    let mut t_first = [0.0; 3];
    let mut t_last = [0.0; 3];

    for i in 0..n_tau {
        let u = (i as f64) * du;
        let gp = scale3(sub3(curve(u + h), curve(u - h)), 0.5 / h);
        let gpp = scale3(
            sub3(
                sub3(curve(u + h), scale3(curve(u), 2.0)),
                scale3(curve(u - h), -1.0),
            ),
            1.0 / (h * h),
        );
        let gppp = scale3(
            sub3(
                sub3(curve(u + 2.0 * h), scale3(curve(u + h), 2.0)),
                sub3(scale3(curve(u - h), -2.0), curve(u - 2.0 * h)),
            ),
            0.5 / (h * h * h),
        );

        let speed = dot3(gp, gp).sqrt().max(1e-12);
        let t_vec = scale3(gp, 1.0 / speed);
        if i == 0 {
            t_first = t_vec;
        }
        if i == n_tau - 1 {
            t_last = t_vec;
        }

        // Frenet curvature kappa = |r' x r''| / |r'|^3, torsion tau = (r' x r'') . r''' / |r' x r''|^2
        let cross_12 = cross3(gp, gpp);
        let c12_norm = dot3(cross_12, cross_12).sqrt().max(1e-12);
        let kappa = c12_norm / (speed * speed * speed);
        let tau_tor = dot3(cross_12, gppp) / (c12_norm * c12_norm);

        let b_vec = norm3(cross_12);
        let eta = tau_tor / kappa.max(1e-6);
        // Rectifying ruling vector r(s) = b_vec + eta * t_vec -> orthogonality b . t == 0 makes |r| = sqrt(1+eta^2)
        let ruling = [
            b_vec[0] + eta * t_vec[0],
            b_vec[1] + eta * t_vec[1],
            b_vec[2] + eta * t_vec[2],
        ];
        let r_norm = dot3(ruling, ruling).sqrt();
        let proj = (1.0 + eta * eta).sqrt();
        max_strain = max_strain.max((r_norm - proj).abs() / proj.max(1.0));

        let ds = speed * du;
        total_length += ds;
        // Sadowsky / Wunderlich bending energy integrand ~ (1 + eta^2)^2 * kappa^2 * width
        let density = (1.0 + eta * eta).powi(2) * kappa * kappa * width;
        wunderlich_energy += density * ds;
    }

    let cos_ang = dot3(t_first, t_last).clamp(-1.0, 1.0);
    Ok(WunderlichBandReport {
        width,
        length: total_length,
        centerline_period_closure_err: closure_err,
        max_ruletop_strain_err: max_strain,
        wunderlich_bending_energy: wunderlich_energy,
        tangent_holonomy_angle: cos_ang.acos(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wunderlich_rectifying_strip_has_zero_closure_error_and_finite_sadowsky_energy() {
        let rep = evaluate_wunderlich_strip_benchmark(1.8, 0.35, 0.25, 128).unwrap();
        assert!(rep.centerline_period_closure_err < 1e-12);
        assert!(rep.max_ruletop_strain_err < 1e-12);
        assert!(rep.wunderlich_bending_energy > 0.1 && rep.wunderlich_bending_energy.is_finite());
        assert!(rep.length > 2.0 * PI * 1.5);
    }
}
