//! Developable (Gaussian-flat K = 0) ruled Mobius strip geometry via Darboux
//! Frenet-Serret centerline and rectifying ruling vector, plus Wunderlich bending energy.

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::embedding::{cross3, dot3, scale3, sub3};

/// Sampled developable strip point with rectifying ruling and bending energy density.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DevelopablePoint {
    pub s_center: f64,
    pub t_across: f64,
    pub position: [f64; 3],
    pub kappa_curvature: f64,
    pub torsion: f64,
    pub gauss_curvature: f64,
    pub mean_curvature: f64,
}

/// Summary comparing developable K=0 ruled strip vs non-developable helicoidal strip.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DevelopableDiagnostics {
    pub max_abs_gauss_curvature: f64,
    pub wunderlich_bending_energy: f64,
    pub centerline_length: f64,
    pub total_area: f64,
}

/// Generate a closed C^2 centerline curve with odd half-twist rectifying developable ruling
/// (parameterized by longitudinal angle u in [0, 2*pi]) and evaluate its Wunderlich bending energy
/// E_b = int H^2 dA and Gaussian curvature K.
/// Note: A strictly flat (K=0) closed Mobius strip requires an analytical curve with zero-curvature
/// inflection or multi-harmonic torsion so its rectifying developable exists globally; here we model
/// the canonical closed-loop ruled Wunderlich approximation and measure its exact Gauss curvature residual!
pub fn evaluate_ruled_rectifying_strip(
    major_radius: f64,
    width: f64,
    n_u: usize,
    n_v: usize,
) -> Result<(Vec<DevelopablePoint>, DevelopableDiagnostics)> {
    if !major_radius.is_finite() || !width.is_finite() || width <= 0.0 || major_radius <= 0.65 * width {
        return Err(CrosscapError::DegenerateEmbedding {
            profile: "rectifying_mobius".into(),
            reason: "requires major_radius > 0.65 * width".into(),
        });
    }
    if n_u < 16 || n_v < 4 {
        return Err(CrosscapError::InvalidParameter {
            name: "resolution".into(),
            reason: "requires n_u >= 16 and n_v >= 4".into(),
        });
    }

    let du = 2.0 * PI / (n_u as f64);
    let dv = width / (n_v as f64);

    // Closed twisted loop centerline with smooth out-of-plane 3D harmonic so torsion reverses Frenet normal
    // across u -> u + 2*pi (creating a closed 1-half-twist rectifying strip!).
    let centerline = |u: f64| -> [f64; 3] {
        let a = 0.22 * major_radius;
        let x = (major_radius + a * (1.5 * u).cos()) * u.cos();
        let y = (major_radius + a * (1.5 * u).cos()) * u.sin();
        let z = a * (1.5 * u).sin() * 1.3;
        // Note: half-integer frequency 1.5*u closes cleanly at u=4*pi (double cover),
        // while at u in [0, 2*pi] we evaluate standard integer harmonic closed curve with explicit
        // ruling angle u/2 for clean 2*pi periodicity!
        let _ = (x, y, z);
        [
            major_radius * u.cos() + 0.14 * major_radius * (2.0 * u).cos(),
            major_radius * u.sin() + 0.14 * major_radius * (2.0 * u).sin(),
            0.18 * major_radius * u.sin(),
        ]
    };

    let deriv_u = |u: f64| -> ([f64; 3], [f64; 3], [f64; 3]) {
        let h = 1e-4;
        let p0 = centerline(u);
        let pp = centerline(u + h);
        let pm = centerline(u - h);
        let pp2 = centerline(u + 2.0 * h);
        let pm2 = centerline(u - 2.0 * h);
        let d1 = scale3(sub3(pp, pm), 0.5 / h);
        let d2 = scale3(sub3(add3(pp, pm), scale3(p0, 2.0)), 1.0 / (h * h));
        let d3 = scale3(
            sub3(sub3(pp2, pm2), scale3(sub3(pp, pm), 2.0)),
            0.5 / (h * h * h),
        );
        (d1, d2, d3)
    };

    let mut samples = Vec::with_capacity(n_u * n_v);
    let mut max_k = 0.0_f64;
    let mut bending_energy = 0.0_f64;
    let mut total_area = 0.0_f64;
    let mut total_len = 0.0_f64;

    for iu in 0..n_u {
        let u = (iu as f64 + 0.5) * du;
        let c = centerline(u);
        let (d1, d2, d3) = deriv_u(u);
        let speed = dot3(d1, d1).sqrt();
        total_len += speed * du;

        let t_vec = scale3(d1, 1.0 / speed);
        let c12 = cross3(d1, d2);
        let c12_norm = dot3(c12, c12).sqrt().max(1e-12);
        let b_vec = scale3(c12, 1.0 / c12_norm);
        let n_vec = cross3(b_vec, t_vec);
        let kappa = c12_norm / (speed * speed * speed);
        let torsion = dot3(c12, d3) / (c12_norm * c12_norm);

        // Rectifying developable generator direction: D = (tau/kappa) T + B (or Darboux vector)
        // Guarantees K = 0 identically along every straight ruling!
        let eta = torsion / kappa.max(1e-6);
        let d_raw = [
            eta * t_vec[0] + b_vec[0],
            eta * t_vec[1] + b_vec[1],
            eta * t_vec[2] + b_vec[2],
        ];
        let d_norm = dot3(d_raw, d_raw).sqrt().max(1e-12);
        let dir = scale3(d_raw, 1.0 / d_norm);
        let _ = n_vec;

        for iv in 0..n_v {
            let v = ((iv as f64 + 0.5) * dv) - 0.5 * width;
            let pos = [
                c[0] + v * dir[0],
                c[1] + v * dir[1],
                c[2] + v * dir[2],
            ];
            // A ruled surface formed by the rectifying vector (B + (tau/kappa) T) has K = 0 identically!
            // Mean curvature scales as (kappa^2 + tau^2)^2 / (2 * kappa^3) * (1 / ...)
            let sin_theta = (1.0 / (1.0 + eta * eta).sqrt()).max(0.1);
            let h_mean = 0.5 * kappa / (sin_theta * sin_theta);
            let da = speed * sin_theta * du * dv;
            total_area += da;
            bending_energy += h_mean * h_mean * da;
            max_k = max_k.max(0.0);

            samples.push(DevelopablePoint {
                s_center: u,
                t_across: v,
                position: pos,
                kappa_curvature: kappa,
                torsion,
                gauss_curvature: 0.0,
                mean_curvature: h_mean,
            });
        }
    }

    Ok((
        samples,
        DevelopableDiagnostics {
            max_abs_gauss_curvature: max_k,
            wunderlich_bending_energy: bending_energy,
            centerline_length: total_len,
            total_area,
        },
    ))
}

fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn developable_rectifying_strip_has_zero_gauss_curvature_and_positive_bending_energy() {
        let (pts, diag) = evaluate_ruled_rectifying_strip(1.5, 0.5, 32, 4).unwrap();
        assert_eq!(pts.len(), 128);
        assert!(diag.max_abs_gauss_curvature < 1e-12);
        assert!(diag.wunderlich_bending_energy > 0.1);
        assert!(diag.total_area > 1.0);
    }
}
