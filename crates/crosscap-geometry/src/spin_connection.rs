//! Cartan moving-frame structure equations on curved 3D embeddings:
//! - Construct orthonormal intrinsic frame `(e_1, e_2)` from first fundamental form `g`
//! - Compute Levi-Civita spin connection 1-form `omega^1_2 = (de_1 . e_2)` via finite differences
//! - Verify first Cartan equation `de^a + omega^a_b ^ e^b = 0` (zero torsion)
//! - Verify Gauss curvature Theorema Egregium `d(omega^1_2) = K sqrt(g) dsigma ^ dtau` against shape operator!

use crosscap_types::{Length, Result, SeamOrientation, SurfaceKind, Width};
use serde::{Deserialize, Serialize};
use crate::embedding::EmbeddingProfile;
use crate::quotient::QuotientDomain;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CartanCurvatureReport {
    pub profile_name: String,
    pub sample_count: usize,
    pub max_connection_torsion_residual: f64,
    pub max_theorema_egregium_gauss_diff: f64,
    pub mean_abs_connection_norm: f64,
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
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

/// Evaluate local Gram-Schmidt orthonormal tangent frame `(e1, e2)` and dual coframe
/// `theta^1 = c11 dsigma + c12 dtau`, `theta^2 = c22 dtau` on an embedded surface.
fn local_frame_and_coframe(
    profile: EmbeddingProfile,
    domain: QuotientDomain,
    sigma: f64,
    tau: f64,
    h: f64,
) -> ([f64; 3], [f64; 3], [[f64; 2]; 2], f64) {
    let ps_p = profile.position(domain, sigma + h, tau);
    let ps_m = profile.position(domain, sigma - h, tau);
    let pt_p = profile.position(domain, sigma, tau + h);
    let pt_m = profile.position(domain, sigma, tau - h);

    let rs = [
        (ps_p[0] - ps_m[0]) / (2.0 * h),
        (ps_p[1] - ps_m[1]) / (2.0 * h),
        (ps_p[2] - ps_m[2]) / (2.0 * h),
    ];
    let rt = [
        (pt_p[0] - pt_m[0]) / (2.0 * h),
        (pt_p[1] - pt_m[1]) / (2.0 * h),
        (pt_p[2] - pt_m[2]) / (2.0 * h),
    ];

    let r11 = norm3(rs);
    let e1 = normalize3(rs);
    let proj = dot3(rt, e1);
    let orth = [rt[0] - proj * e1[0], rt[1] - proj * e1[1], rt[2] - proj * e1[2]];
    let r22 = norm3(orth);
    let e2 = [orth[0] / r22, orth[1] / r22, orth[2] / r22];
    // Coframe matrix converting [dsigma, dtau] -> [theta^1, theta^2]:
    // d r = rs ds + rt dt = (r11 ds + proj dt) e1 + (r22 dt) e2!
    let coframe = [[r11, proj], [0.0, r22]];
    let sqrt_g = r11 * r22;
    (e1, e2, coframe, sqrt_g)
}

/// Evaluate Cartan spin connection `omega^1_2 = omega_sigma ds + omega_tau dt` and verify
/// BOTH Cartan torsion-free equation (`d theta^a + omega^a_b ^ theta^b == 0`) AND
/// Gauss Theorema Egregium (`(d_sigma omega_tau - d_tau omega_sigma) / sqrt(g) == K_extrinsic`).
pub fn verify_cartan_structure_equations(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    profile: EmbeddingProfile,
    n_s: usize,
    n_t: usize,
) -> Result<CartanCurvatureReport> {
    let seam = match kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let domain = QuotientDomain::new(kind, Width::new(width)?, Length::new(length)?, seam, 0.0)?;
    profile.validate(domain)?;

    let h = 1e-4 * width.min(length);
    let mut max_tor = 0.0_f64;
    let mut max_k_diff = 0.0_f64;
    let mut sum_w = 0.0_f64;
    let mut count = 0usize;

    let omega_at = |s: f64, t: f64| -> (f64, f64) {
        let (e1_sp, _, _, _) = local_frame_and_coframe(profile, domain, s + h, t, 0.5 * h);
        let (e1_sm, _, _, _) = local_frame_and_coframe(profile, domain, s - h, t, 0.5 * h);
        let (e1_tp, _, _, _) = local_frame_and_coframe(profile, domain, s, t + h, 0.5 * h);
        let (e1_tm, _, _, _) = local_frame_and_coframe(profile, domain, s, t - h, 0.5 * h);
        let (_, e2, _, _) = local_frame_and_coframe(profile, domain, s, t, 0.5 * h);

        let de1_ds = [
            (e1_sp[0] - e1_sm[0]) / (2.0 * h),
            (e1_sp[1] - e1_sm[1]) / (2.0 * h),
            (e1_sp[2] - e1_sm[2]) / (2.0 * h),
        ];
        let de1_dt = [
            (e1_tp[0] - e1_tm[0]) / (2.0 * h),
            (e1_tp[1] - e1_tm[1]) / (2.0 * h),
            (e1_tp[2] - e1_tm[2]) / (2.0 * h),
        ];
        // Spin connection convention: d e1 = +omega^2_1 e2 = -omega^1_2 e2 => omega^1_2 = -(de1 . e2)
        //Wait let's check sign: d(e1 . e2) = 0 => de1 . e2 = -de2 . e1.
        // With de1 = omega_21 e2 and omega^1_2 = -omega_21: d theta^1 + omega^1_2 ^ theta^2 = 0:
        // Specifically: omega^1_2 = e1 . d e2 = -(de1 . e2)!
        (-dot3(de1_ds, e2), -dot3(de1_dt, e2))
    };

    for is in 1..n_s {
        let s = width * (is as f64) / (n_s as f64);
        for it in 0..n_t {
            let t = length * (it as f64) / (n_t as f64);
            let (_, _, cf_c, sqrt_g) = local_frame_and_coframe(profile, domain, s, t, 0.5 * h);
            let (_, _, cf_sp, _) = local_frame_and_coframe(profile, domain, s + h, t, 0.5 * h);
            let (_, _, cf_sm, _) = local_frame_and_coframe(profile, domain, s - h, t, 0.5 * h);
            let (_, _, cf_tp, _) = local_frame_and_coframe(profile, domain, s, t + h, 0.5 * h);
            let (_, _, cf_tm, _) = local_frame_and_coframe(profile, domain, s, t - h, 0.5 * h);

            let (ws, wt) = omega_at(s, t);
            sum_w += (ws * ws + wt * wt).sqrt();

            // Check Cartan 1st structure equation: d theta^1 + omega^1_2 ^ theta^2 == 0
            // theta^1 = c00 ds + c01 dt => d theta^1 = (d_s c01 - d_t c00) ds ^ dt
            // omega^1_2 ^ theta^2 = (ws ds + wt dt) ^ (0*ds + c11 dt) = ws * c11 ds ^ dt!
            let dtheta1 = (cf_sp[0][1] - cf_sm[0][1]) / (2.0 * h) - (cf_tp[0][0] - cf_tm[0][0]) / (2.0 * h);
            let torsion1 = dtheta1 + ws * cf_c[1][1];
            // Check 2nd equation: d theta^2 + omega^2_1 ^ theta^1 == 0 where omega^2_1 = -omega^1_2
            let dtheta2 = (cf_sp[1][1] - cf_sm[1][1]) / (2.0 * h);
            let torsion2 = dtheta2 - (ws * cf_c[0][1] - wt * cf_c[0][0]);
            max_tor = max_tor.max(torsion1.abs()).max(torsion2.abs());

            // Check Gauss equation: d omega^1_2 = (d_s wt - d_t ws) ds ^ dt == K * sqrt_g ds ^ dt!
            let (_, wt_sp) = omega_at(s + h, t);
            let (_, wt_sm) = omega_at(s - h, t);
            let (ws_tp, _) = omega_at(s, t + h);
            let (ws_tm, _) = omega_at(s, t - h);
            let k_cartan = ((wt_sp - wt_sm) / (2.0 * h) - (ws_tp - ws_tm) / (2.0 * h)) / sqrt_g;
            let k_extrinsic = profile.sample(domain, s, t)?.gauss_curvature;
            max_k_diff = max_k_diff.max((k_cartan - k_extrinsic).abs());
            count += 1;
        }
    }
    let _ = sub3;

    Ok(CartanCurvatureReport {
        profile_name: profile.name().to_string(),
        sample_count: count,
        max_connection_torsion_residual: max_tor,
        max_theorema_egregium_gauss_diff: max_k_diff,
        mean_abs_connection_norm: sum_w / (count.max(1) as f64),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn cartan_structure_equations_and_theorema_egregium_hold_on_curved_mobius() {
        let rep = verify_cartan_structure_equations(
            SurfaceKind::Mobius,
            0.8,
            2.0 * PI * 1.4,
            EmbeddingProfile::TwistedBand {
                major_radius: 1.4,
                half_twists: 1,
            },
            6,
            18,
        )
        .unwrap();
        assert!(
            rep.max_connection_torsion_residual < 1e-4,
            "Cartan torsion residual = {:e}",
            rep.max_connection_torsion_residual
        );
        assert!(
            rep.max_theorema_egregium_gauss_diff < 2e-3,
            "Cartan vs extrinsic K diff = {:e}",
            rep.max_theorema_egregium_gauss_diff
        );
    }
}
