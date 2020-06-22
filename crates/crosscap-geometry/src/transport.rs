//! Orthonormal tangent frame and normal vector parallel transport along closed
//! loops in both the intrinsic flat quotient and 3D embedded pullback metric.

use crosscap_types::{CrosscapError, Result, SeamOrientation};
use serde::{Deserialize, Serialize};
use crate::embedding::{cross3, dot3, scale3, EmbeddingProfile};
use crate::quotient::QuotientDomain;

/// One sampled frame along a transport trajectory.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FrameSample {
    pub step: usize,
    pub path_param: f64,
    pub sigma: f64,
    pub tau: f64,
    pub position_3d: [f64; 3],
    pub e1_3d: [f64; 3],
    pub e2_3d: [f64; 3],
    pub normal_3d: [f64; 3],
    /// Intrinsic 2D tangent frame components in fundamental domain coordinates.
    pub intrinsic_e1: [f64; 2],
    pub intrinsic_e2: [f64; 2],
    /// Intrinsic transverse orientation parity (+1 initial, -1 flipped across seam).
    pub orientation_parity: i32,
}

/// Complete result of transporting a frame around 1 or more fundamental loops.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FrameTransportResult {
    pub num_loops: usize,
    pub start_sigma: f64,
    pub seam_tau: f64,
    pub normal_dot_product: f64,
    pub transverse_frame_dot: f64,
    pub orientation_preserved: bool,
    pub max_orthonormality_defect: f64,
    pub samples: Vec<FrameSample>,
}

/// Engine for intrinsic and Riemannian parallel transport along loop sigma = const.
pub struct ParallelTransportEngine;

impl ParallelTransportEngine {
    /// Transport an initial orthonormal frame along the centerline or off-center
    /// loop tau in [0, num_loops * L] at fixed initial transverse offset.
    /// Notice: for a Mobius band, a loop at sigma != W/2 crosses into W - sigma after
    /// one traversal and returns to sigma after two traversals; at sigma = W/2 it
    /// closes in 1 traversal while reversing its normal and transverse tangent vector!
    pub fn transport_longitudinal(
        domain: QuotientDomain,
        profile: EmbeddingProfile,
        start_sigma: f64,
        num_loops: usize,
        steps_per_loop: usize,
    ) -> Result<FrameTransportResult> {
        profile.validate(domain)?;
        if num_loops == 0 || steps_per_loop < 8 {
            return Err(CrosscapError::InvalidParameter {
                name: "transport_steps".into(),
                reason: "requires num_loops >= 1 and steps_per_loop >= 8".into(),
            });
        }
        let w = domain.width.get();
        let l = domain.length.get();
        if start_sigma < 0.0 || start_sigma > w {
            return Err(CrosscapError::InvalidParameter {
                name: "start_sigma".into(),
                reason: format!("must lie in [0, {w}], got {start_sigma}"),
            });
        }

        let total_steps = num_loops * steps_per_loop;
        let total_tau = (num_loops as f64) * l;
        let dt = total_tau / (total_steps as f64);

        // Initial intrinsic frame aligned with (e_tau, e_sigma)
        let mut int_e1 = [0.0_f64, 1.0_f64];
        let mut int_e2 = [1.0_f64, 0.0_f64];

        let mut samples = Vec::with_capacity(total_steps + 1);
        let mut max_ortho_defect = 0.0_f64;

        for step in 0..=total_steps {
            let tau_cover = (step as f64) * dt;
            let dom = domain.canonicalize(start_sigma, tau_cover)?;

            // When crossing odd generator powers on a reversed seam, the pullback of
            // coordinates reflects d/dsigma -> -d/dsigma, which manifests in the
            // fundamental domain as orientation parity = -1.
            let parity = dom.orientation_sign;
            let sp = profile.sample(domain, dom.sigma, dom.tau)?;

            // Push intrinsic frame vectors forward to R^3 via d r / d sigma, d r / d tau
            // For step > 0, evolve int_e1, int_e2 by RK4 geodesic transport in pullback metric
            // along d(sigma)/dtau = 0, d(tau)/dtau = 1.
            if step > 0 {
                let prev_tau_cover = ((step - 1) as f64) * dt;
                let prev_dom = domain.canonicalize(start_sigma, prev_tau_cover)?;
                let g_prev = profile.christoffel(domain, prev_dom.sigma, prev_dom.tau)?;
                let g_mid = profile.christoffel(
                    domain,
                    dom.sigma,
                    (prev_dom.tau + 0.5 * dt).rem_euclid(l),
                )?;
                let g_end = profile.christoffel(domain, dom.sigma, dom.tau)?;

                int_e1 = rk4_transport_step(int_e1, dt, &g_prev, &g_mid, &g_end);
                int_e2 = rk4_transport_step(int_e2, dt, &g_prev, &g_mid, &g_end);
                // Re-orthogonalize wrt local metric while keeping orientation parity explicit
                let (o1, o2) = gram_schmidt_metric(int_e1, int_e2, sp.metric);
                int_e1 = o1;
                int_e2 = o2;
            } else {
                let (o1, o2) = gram_schmidt_metric(int_e1, int_e2, sp.metric);
                int_e1 = o1;
                int_e2 = o2;
            }

            // Compute 3D tangent frame vectors using fundamental-domain coordinate pushforward
            // scaled by orientation parity on reversed seam sheets so the 3D frame remains
            // continuous across the coordinate seam!
            let p_sign = if domain.seam_orientation == SeamOrientation::Reversed && parity < 0 {
                -1.0
            } else {
                1.0
            };
            let v1 = add_pushforward(sp.d_sigma, sp.d_tau, int_e1[0] * p_sign, int_e1[1]);
            let v2 = add_pushforward(sp.d_sigma, sp.d_tau, int_e2[0] * p_sign, int_e2[1]);
            let e1_3d = normalize3(v1);
            let e2_3d = normalize3(sub_proj(v2, e1_3d));
            let normal_3d = normalize3(cross3(e1_3d, e2_3d));

            let ortho_err = (dot3(e1_3d, e1_3d) - 1.0)
                .abs()
                .max((dot3(e2_3d, e2_3d) - 1.0).abs())
                .max(dot3(e1_3d, e2_3d).abs())
                .max(dot3(e1_3d, normal_3d).abs());
            max_ortho_defect = max_ortho_defect.max(ortho_err);

            samples.push(FrameSample {
                step,
                path_param: tau_cover / total_tau,
                sigma: dom.sigma,
                tau: dom.tau,
                position_3d: sp.position,
                e1_3d,
                e2_3d,
                normal_3d,
                intrinsic_e1: int_e1,
                intrinsic_e2: int_e2,
                orientation_parity: parity,
            });
        }

        let first = samples.first().unwrap();
        let last = samples.last().unwrap();
        let normal_dot = dot3(first.normal_3d, last.normal_3d);
        let trans_dot = dot3(first.e2_3d, last.e2_3d);
        let orientation_preserved = normal_dot > 0.0;

        Ok(FrameTransportResult {
            num_loops,
            start_sigma,
            seam_tau: domain.seam_tau,
            normal_dot_product: normal_dot,
            transverse_frame_dot: trans_dot,
            orientation_preserved,
            max_orthonormality_defect: max_ortho_defect,
            samples,
        })
    }
}

fn rk4_transport_step(
    v: [f64; 2],
    dt: f64,
    g0: &[[[f64; 2]; 2]; 2],
    gm: &[[[f64; 2]; 2]; 2],
    g1: &[[[f64; 2]; 2]; 2],
) -> [f64; 2] {
    // dV^k/dtau = -Gamma^k_{1 j} V^j (velocity is purely along tau, index 1)
    let rhs = |g: &[[[f64; 2]; 2]; 2], vec: [f64; 2]| -> [f64; 2] {
        [
            -(g[0][1][0] * vec[0] + g[0][1][1] * vec[1]),
            -(g[1][1][0] * vec[0] + g[1][1][1] * vec[1]),
        ]
    };
    let k1 = rhs(g0, v);
    let k2 = rhs(gm, [v[0] + 0.5 * dt * k1[0], v[1] + 0.5 * dt * k1[1]]);
    let k3 = rhs(gm, [v[0] + 0.5 * dt * k2[0], v[1] + 0.5 * dt * k2[1]]);
    let k4 = rhs(g1, [v[0] + dt * k3[0], v[1] + dt * k3[1]]);
    [
        v[0] + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
        v[1] + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
    ]
}

fn gram_schmidt_metric(
    v1: [f64; 2],
    v2: [f64; 2],
    g: crate::embedding::MetricTensor2,
) -> ([f64; 2], [f64; 2]) {
    let mdot = |a: [f64; 2], b: [f64; 2]| -> f64 {
        g.g_ss * a[0] * b[0] + g.g_st * (a[0] * b[1] + a[1] * b[0]) + g.g_tt * a[1] * b[1]
    };
    let n1 = mdot(v1, v1).sqrt().max(1e-15);
    let u1 = [v1[0] / n1, v1[1] / n1];
    let proj = mdot(v2, u1);
    let w2 = [v2[0] - proj * u1[0], v2[1] - proj * u1[1]];
    let n2 = mdot(w2, w2).sqrt().max(1e-15);
    let u2 = [w2[0] / n2, w2[1] / n2];
    (u1, u2)
}

fn add_pushforward(ds: [f64; 3], dt: [f64; 3], cs: f64, ct: f64) -> [f64; 3] {
    [
        ds[0] * cs + dt[0] * ct,
        ds[1] * cs + dt[1] * ct,
        ds[2] * cs + dt[2] * ct,
    ]
}

fn normalize3(v: [f64; 3]) -> [f64; 3] {
    let n = dot3(v, v).sqrt().max(1e-15);
    scale3(v, 1.0 / n)
}

fn sub_proj(v: [f64; 3], unit: [f64; 3]) -> [f64; 3] {
    let d = dot3(v, unit);
    [v[0] - d * unit[0], v[1] - d * unit[1], v[2] - d * unit[2]]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn mobius_centerline_transport_reverses_normal_after_one_loop_and_restores_after_two() {
        let dom = QuotientDomain::mobius(0.8, 2.0 * PI * 1.5).unwrap();
        let prof = EmbeddingProfile::TwistedBand {
            major_radius: 1.5,
            half_twists: 1,
        };
        let one_loop = ParallelTransportEngine::transport_longitudinal(dom, prof, 0.4, 1, 64).unwrap();
        assert!(!one_loop.orientation_preserved);
        assert!((one_loop.normal_dot_product + 1.0).abs() < 1e-3);
        assert!(one_loop.max_orthonormality_defect < 1e-12);

        let two_loops = ParallelTransportEngine::transport_longitudinal(dom, prof, 0.4, 2, 64).unwrap();
        assert!(two_loops.orientation_preserved);
        assert!((two_loops.normal_dot_product - 1.0).abs() < 1e-3);
    }

    #[test]
    fn annulus_transport_preserves_normal_and_seam_shift_preserves_holonomy() {
        let dom_a = QuotientDomain::annulus(0.8, 2.0 * PI * 1.5).unwrap();
        let prof_a = EmbeddingProfile::FlatCylinder { major_radius: 1.5 };
        let res_a = ParallelTransportEngine::transport_longitudinal(dom_a, prof_a, 0.4, 1, 64).unwrap();
        assert!(res_a.orientation_preserved);
        assert!((res_a.normal_dot_product - 1.0).abs() < 1e-10);

        let dom_m0 = QuotientDomain::mobius(0.8, 2.0 * PI * 1.5).unwrap();
        let dom_m1 = dom_m0.with_seam_tau(2.1).unwrap();
        let prof_m = EmbeddingProfile::TwistedBand {
            major_radius: 1.5,
            half_twists: 1,
        };
        let r0 = ParallelTransportEngine::transport_longitudinal(dom_m0, prof_m, 0.4, 1, 64).unwrap();
        let r1 = ParallelTransportEngine::transport_longitudinal(dom_m1, prof_m, 0.4, 1, 64).unwrap();
        assert!((r0.normal_dot_product - r1.normal_dot_product).abs() < 1e-6);
    }
}
