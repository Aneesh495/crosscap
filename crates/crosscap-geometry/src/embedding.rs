//! 3D surface embeddings, first and second fundamental forms, Gaussian/mean
//! curvatures, pullback metric comparison, and singularity/self-intersection guards.

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::quotient::QuotientDomain;

/// 2x2 symmetric metric tensor in (sigma, tau) coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MetricTensor2 {
    pub g_ss: f64,
    pub g_st: f64,
    pub g_tt: f64,
}

impl MetricTensor2 {
    #[inline]
    pub fn det(self) -> f64 {
        self.g_ss * self.g_tt - self.g_st * self.g_st
    }

    #[inline]
    pub fn area_factor(self) -> f64 {
        self.det().max(0.0).sqrt()
    }

    /// Inverse metric g^{alpha beta} with singularity guard.
    pub fn inverse(self) -> Result<Self> {
        let d = self.det();
        if !d.is_finite() || d <= 1e-12 {
            return Err(CrosscapError::DegenerateEmbedding {
                profile: "metric_inverse".into(),
                reason: format!("degenerate metric determinant {d}"),
            });
        }
        Ok(Self {
            g_ss: self.g_tt / d,
            g_st: -self.g_st / d,
            g_tt: self.g_ss / d,
        })
    }

    /// Frobenius deviation from flat identity metric ds^2 = dsigma^2 + dtau^2.
    pub fn flatness_deviation(self) -> f64 {
        let ds = self.g_ss - 1.0;
        let dt = self.g_tt - 1.0;
        let dst = self.g_st;
        (ds * ds + 2.0 * dst * dst + dt * dt).sqrt()
    }
}

/// Complete differential-geometric sample at (sigma, tau).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SurfacePoint3 {
    pub sigma: f64,
    pub tau: f64,
    pub position: [f64; 3],
    pub d_sigma: [f64; 3],
    pub d_tau: [f64; 3],
    pub normal: [f64; 3],
    pub metric: MetricTensor2,
    pub gauss_curvature: f64,
    pub mean_curvature: f64,
}

/// Supported 3D embedding and comparison profiles.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum EmbeddingProfile {
    /// Intrinsic flat planar strip in z = 0 (exact ds^2 = dsigma^2 + dtau^2).
    IntrinsicFlat,
    /// Standard ruled Mobius or twisted band with major radius R and half-twists k.
    TwistedBand {
        major_radius: f64,
        half_twists: i32,
    },
    /// Sinusoidally modulated Sadowsky-like Mobius band (non-zero Gaussian curvature).
    CurvedMobius {
        major_radius: f64,
        wave_amplitude: f64,
    },
    /// Upright circular cylinder / annulus of radius R = L / (2*pi) (intrinsic K = 0).
    FlatCylinder {
        major_radius: f64,
    },
    /// Figure-8 Klein bottle immersion comparator in R^3 (explicitly marked immersed).
    KleinFigure8Immersion {
        major_radius: f64,
        minor_radius: f64,
        allow_immersion_self_intersection: bool,
    },
}

/// Summary diagnostics across a sampled surface embedding.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EmbeddingDiagnostics {
    pub profile_name: String,
    pub is_intrinsic_flat: bool,
    pub min_metric_det: f64,
    pub max_metric_det: f64,
    pub max_flatness_deviation: f64,
    pub min_gauss_curvature: f64,
    pub max_gauss_curvature: f64,
    pub max_abs_mean_curvature: f64,
    pub embedded_area: f64,
    pub intrinsic_flat_area: f64,
    pub self_intersection_detected: bool,
    pub min_nonadjacent_clearance: f64,
}

impl EmbeddingProfile {
    pub fn default_for(domain: QuotientDomain) -> Self {
        let r = domain.length.get() / (2.0 * PI);
        let safe_r = r.max(domain.width.get() * 1.15);
        match domain.kind {
            SurfaceKind::Mobius => EmbeddingProfile::TwistedBand {
                major_radius: safe_r,
                half_twists: 1,
            },
            SurfaceKind::Annulus | SurfaceKind::DoubleCover => EmbeddingProfile::FlatCylinder {
                major_radius: safe_r,
            },
            SurfaceKind::KleinBottle => EmbeddingProfile::KleinFigure8Immersion {
                major_radius: safe_r,
                minor_radius: domain.width.get() / (2.0 * PI) * 0.45,
                allow_immersion_self_intersection: true,
            },
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            EmbeddingProfile::IntrinsicFlat => "intrinsic_flat",
            EmbeddingProfile::TwistedBand { .. } => "twisted_band",
            EmbeddingProfile::CurvedMobius { .. } => "curved_mobius",
            EmbeddingProfile::FlatCylinder { .. } => "flat_cylinder",
            EmbeddingProfile::KleinFigure8Immersion { .. } => "klein_figure8_immersion",
        }
    }

    /// Validate parametric regularity constraints before sampling.
    pub fn validate(self, domain: QuotientDomain) -> Result<()> {
        let w = domain.width.get();
        match self {
            EmbeddingProfile::IntrinsicFlat => Ok(()),
            EmbeddingProfile::TwistedBand {
                major_radius,
                half_twists,
            } => {
                if !major_radius.is_finite() || major_radius <= 0.5 * w {
                    return Err(CrosscapError::DegenerateEmbedding {
                        profile: "twisted_band".into(),
                        reason: format!(
                            "major_radius ({major_radius}) must exceed W/2 ({}) to prevent cusp/centerline pinch",
                            0.5 * w
                        ),
                    });
                }
                if domain.kind == SurfaceKind::Mobius && half_twists.rem_euclid(2) == 0 {
                    return Err(CrosscapError::InvalidParameter {
                        name: "half_twists".into(),
                        reason: format!("Mobius surface requires odd half_twists, got {half_twists}"),
                    });
                }
                if domain.kind == SurfaceKind::Annulus && half_twists.rem_euclid(2) != 0 {
                    return Err(CrosscapError::InvalidParameter {
                        name: "half_twists".into(),
                        reason: format!("Annulus surface requires even half_twists, got {half_twists}"),
                    });
                }
                Ok(())
            }
            EmbeddingProfile::CurvedMobius {
                major_radius,
                wave_amplitude,
            } => {
                if !major_radius.is_finite() || major_radius <= 0.6 * w {
                    return Err(CrosscapError::DegenerateEmbedding {
                        profile: "curved_mobius".into(),
                        reason: format!("major_radius ({major_radius}) too small for width {w}"),
                    });
                }
                if !wave_amplitude.is_finite() || wave_amplitude.abs() >= 0.4 * major_radius {
                    return Err(CrosscapError::DegenerateEmbedding {
                        profile: "curved_mobius".into(),
                        reason: "wave_amplitude exceeds safe non-overlapping bound".into(),
                    });
                }
                Ok(())
            }
            EmbeddingProfile::FlatCylinder { major_radius } => {
                if !major_radius.is_finite() || major_radius <= 0.0 {
                    return Err(CrosscapError::InvalidParameter {
                        name: "major_radius".into(),
                        reason: "must be positive".into(),
                    });
                }
                Ok(())
            }
            EmbeddingProfile::KleinFigure8Immersion {
                major_radius,
                minor_radius,
                allow_immersion_self_intersection,
            } => {
                if !allow_immersion_self_intersection {
                    return Err(CrosscapError::DegenerateEmbedding {
                        profile: "klein_figure8_immersion".into(),
                        reason: "a Klein bottle cannot be embedded in R^3 without self-intersection; enable immersion comparator explicitly".into(),
                    });
                }
                if !major_radius.is_finite()
                    || !minor_radius.is_finite()
                    || minor_radius <= 0.0
                    || major_radius <= minor_radius
                {
                    return Err(CrosscapError::DegenerateEmbedding {
                        profile: "klein_figure8_immersion".into(),
                        reason: "requires major_radius > minor_radius > 0".into(),
                    });
                }
                Ok(())
            }
        }
    }

    /// Evaluate 3D position r(sigma, tau).
    pub fn position(self, domain: QuotientDomain, sigma: f64, tau: f64) -> [f64; 3] {
        let w = domain.width.get();
        let l = domain.length.get();
        let s = sigma - 0.5 * w;
        match self {
            EmbeddingProfile::IntrinsicFlat => [tau, s, 0.0],
            EmbeddingProfile::TwistedBand {
                major_radius,
                half_twists,
            } => {
                let u = 2.0 * PI * tau / l;
                let twist = 0.5 * (half_twists as f64) * u;
                let scale = l / (2.0 * PI * major_radius);
                let rho = major_radius + s * twist.cos();
                let x = rho * u.cos();
                let y = rho * u.sin();
                let z = s * twist.sin();
                // Keep longitudinal scale transparent without distorting twist geometry:
                let _ = scale;
                [x, y, z]
            }
            EmbeddingProfile::CurvedMobius {
                major_radius,
                wave_amplitude,
            } => {
                let u = 2.0 * PI * tau / l;
                let twist = 0.5 * u;
                let radial_mod = wave_amplitude * (2.0 * u).cos();
                let rho = major_radius + radial_mod + s * twist.cos();
                let x = rho * u.cos();
                let y = rho * u.sin();
                let z = s * twist.sin() + 0.5 * wave_amplitude * (2.0 * u).sin();
                [x, y, z]
            }
            EmbeddingProfile::FlatCylinder { major_radius } => {
                let period = if domain.kind == crosscap_types::SurfaceKind::DoubleCover {
                    2.0 * l
                } else {
                    l
                };
                let u = 2.0 * PI * tau / period;
                [major_radius * u.cos(), major_radius * u.sin(), s]
            }
            EmbeddingProfile::KleinFigure8Immersion {
                major_radius,
                minor_radius,
                ..
            } => {
                let u = 2.0 * PI * tau / l;
                let v = 2.0 * PI * sigma / w;
                let half_u = 0.5 * u;
                let r_eff = major_radius
                    + minor_radius * (half_u.cos() * v.sin() - half_u.sin() * (2.0 * v).sin());
                let x = r_eff * u.cos();
                let y = r_eff * u.sin();
                let z = minor_radius * (half_u.sin() * v.sin() + half_u.cos() * (2.0 * v).sin());
                [x, y, z]
            }
        }
    }

    /// Evaluate first/second derivatives, metric tensor, and principal curvatures at (sigma, tau).
    pub fn sample(self, domain: QuotientDomain, sigma: f64, tau: f64) -> Result<SurfacePoint3> {
        if matches!(self, EmbeddingProfile::IntrinsicFlat) {
            return Ok(SurfacePoint3 {
                sigma,
                tau,
                position: self.position(domain, sigma, tau),
                d_sigma: [0.0, 1.0, 0.0],
                d_tau: [1.0, 0.0, 0.0],
                normal: [0.0, 0.0, -1.0],
                metric: MetricTensor2 {
                    g_ss: 1.0,
                    g_st: 0.0,
                    g_tt: 1.0,
                },
                gauss_curvature: 0.0,
                mean_curvature: 0.0,
            });
        }
        let h = 1e-5 * domain.width.get().min(domain.length.get()).max(1e-3);
        let p = self.position(domain, sigma, tau);
        let ps_p = self.position(domain, sigma + h, tau);
        let ps_m = self.position(domain, sigma - h, tau);
        let pt_p = self.position(domain, sigma, tau + h);
        let pt_m = self.position(domain, sigma, tau - h);

        let d_sigma = scale3(sub3(ps_p, ps_m), 0.5 / h);
        let d_tau = scale3(sub3(pt_p, pt_m), 0.5 / h);

        let d_ss = scale3(sub3(add3(ps_p, ps_m), scale3(p, 2.0)), 1.0 / (h * h));
        let d_tt = scale3(sub3(add3(pt_p, pt_m), scale3(p, 2.0)), 1.0 / (h * h));
        let pst_pp = self.position(domain, sigma + h, tau + h);
        let pst_pm = self.position(domain, sigma + h, tau - h);
        let pst_mp = self.position(domain, sigma - h, tau + h);
        let pst_mm = self.position(domain, sigma - h, tau - h);
        let d_st = scale3(sub3(add3(pst_pp, pst_mm), add3(pst_pm, pst_mp)), 0.25 / (h * h));

        let metric = MetricTensor2 {
            g_ss: dot3(d_sigma, d_sigma),
            g_st: dot3(d_sigma, d_tau),
            g_tt: dot3(d_tau, d_tau),
        };
        let det = metric.det();
        if !det.is_finite() || det <= 1e-12 {
            return Err(CrosscapError::DegenerateEmbedding {
                profile: self.name().into(),
                reason: format!("metric became singular at ({sigma}, {tau}): det={det}"),
            });
        }
        let cross = cross3(d_sigma, d_tau);
        let norm_len = dot3(cross, cross).sqrt();
        let normal = scale3(cross, 1.0 / norm_len);

        // Second fundamental form coefficients L_II, M_II, N_II
        let l2 = dot3(d_ss, normal);
        let m2 = dot3(d_st, normal);
        let n2 = dot3(d_tt, normal);

        let gauss_curvature = (l2 * n2 - m2 * m2) / det;
        let mean_curvature =
            0.5 * (metric.g_ss * n2 - 2.0 * metric.g_st * m2 + metric.g_tt * l2) / det;

        Ok(SurfacePoint3 {
            sigma,
            tau,
            position: p,
            d_sigma,
            d_tau,
            normal,
            metric,
            gauss_curvature,
            mean_curvature,
        })
    }

    /// Compute Christoffel symbols Gamma^gamma_{alpha beta} (0 = sigma, 1 = tau) from pullback metric.
    pub fn christoffel(
        self,
        domain: QuotientDomain,
        sigma: f64,
        tau: f64,
    ) -> Result<[[[f64; 2]; 2]; 2]> {
        let h = 1e-5 * domain.width.get().min(domain.length.get()).max(1e-3);
        let center = self.sample(domain, sigma, tau)?;
        let ginv = center.metric.inverse()?;
        let gs_p = self.sample(domain, sigma + h, tau)?.metric;
        let gs_m = self.sample(domain, sigma - h, tau)?.metric;
        let gt_p = self.sample(domain, sigma, tau + h)?.metric;
        let gt_m = self.sample(domain, sigma, tau - h)?.metric;

        let dg_ds = [
            [(gs_p.g_ss - gs_m.g_ss) / (2.0 * h), (gs_p.g_st - gs_m.g_st) / (2.0 * h)],
            [(gs_p.g_st - gs_m.g_st) / (2.0 * h), (gs_p.g_tt - gs_m.g_tt) / (2.0 * h)],
        ];
        let dg_dt = [
            [(gt_p.g_ss - gt_m.g_ss) / (2.0 * h), (gt_p.g_st - gt_m.g_st) / (2.0 * h)],
            [(gt_p.g_st - gt_m.g_st) / (2.0 * h), (gt_p.g_tt - gt_m.g_tt) / (2.0 * h)],
        ];
        let dg = [dg_ds, dg_dt];
        let inv = [
            [ginv.g_ss, ginv.g_st],
            [ginv.g_st, ginv.g_tt],
        ];

        let mut gamma = [[[0.0; 2]; 2]; 2];
        for k in 0..2 {
            for i in 0..2 {
                for j in 0..2 {
                    let mut sum = 0.0;
                    for m in 0..2 {
                        sum += inv[k][m] * (dg[i][j][m] + dg[j][i][m] - dg[m][i][j]);
                    }
                    gamma[k][i][j] = 0.5 * sum;
                }
            }
        }
        Ok(gamma)
    }

    /// Run full sampling diagnostics and non-adjacent self-intersection clearance check.
    pub fn diagnose(
        self,
        domain: QuotientDomain,
        n_sigma: usize,
        n_tau: usize,
    ) -> Result<EmbeddingDiagnostics> {
        self.validate(domain)?;
        let ns = n_sigma.max(4);
        let nt = n_tau.max(8);
        let w = domain.width.get();
        let l = domain.length.get();
        let period = if domain.kind == SurfaceKind::DoubleCover {
            2.0 * l
        } else {
            l
        };
        let ds = w / (ns as f64);
        let dt = period / (nt as f64);

        let mut min_det = f64::INFINITY;
        let mut max_det = 0.0_f64;
        let mut max_flat_dev = 0.0_f64;
        let mut min_k = f64::INFINITY;
        let mut max_k = f64::NEG_INFINITY;
        let mut max_h = 0.0_f64;
        let mut area_sum = 0.0_f64;
        let mut pts = Vec::with_capacity(ns * nt);

        for it in 0..nt {
            let tau = ((it as f64) + 0.5) * dt;
            for is in 0..ns {
                let sigma = ((is as f64) + 0.5) * ds;
                let sp = self.sample(domain, sigma, tau)?;
                let det = sp.metric.det();
                min_det = min_det.min(det);
                max_det = max_det.max(det);
                max_flat_dev = max_flat_dev.max(sp.metric.flatness_deviation());
                min_k = min_k.min(sp.gauss_curvature);
                max_k = max_k.max(sp.gauss_curvature);
                max_h = max_h.max(sp.mean_curvature.abs());
                area_sum += sp.metric.area_factor() * ds * dt;
                pts.push((is, it, sp.position));
            }
        }

        // Check minimum distance between non-adjacent sample cells (excluding immediate neighbors).
        let mut min_clearance = f64::INFINITY;
        let mut self_intersection = false;
        let local_step = (ds * ds + dt * dt).sqrt();
        for i in 0..pts.len() {
            let (is1, it1, p1) = pts[i];
            for &(is2, it2, p2) in &pts[(i + 1)..] {
                let ds_idx = (is1 as isize - is2 as isize).abs();
                let dt_raw = (it1 as isize - it2 as isize).abs();
                let dt_idx = dt_raw.min((nt as isize) - dt_raw);
                if ds_idx <= 2 && dt_idx <= 2 {
                    continue;
                }
                let d = dist3(p1, p2);
                if d < min_clearance {
                    min_clearance = d;
                }
            }
        }
        if !matches!(self, EmbeddingProfile::IntrinsicFlat) && min_clearance < 0.05 * local_step {
            self_intersection = true;
            if !matches!(self, EmbeddingProfile::KleinFigure8Immersion { .. }) {
                return Err(CrosscapError::DegenerateEmbedding {
                    profile: self.name().into(),
                    reason: format!(
                        "self-intersection detected: non-adjacent clearance {min_clearance:.4e} < threshold"
                    ),
                });
            }
        }

        Ok(EmbeddingDiagnostics {
            profile_name: self.name().into(),
            is_intrinsic_flat: matches!(self, EmbeddingProfile::IntrinsicFlat),
            min_metric_det: min_det,
            max_metric_det: max_det,
            max_flatness_deviation: max_flat_dev,
            min_gauss_curvature: min_k,
            max_gauss_curvature: max_k,
            max_abs_mean_curvature: max_h,
            embedded_area: area_sum,
            intrinsic_flat_area: domain.area(),
            self_intersection_detected: self_intersection,
            min_nonadjacent_clearance: min_clearance,
        })
    }
}

#[inline]
pub fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
pub fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
pub fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub3(a, b);
    dot3(d, d).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_cylinder_has_zero_gauss_curvature_and_nonzero_mean_curvature() {
        let dom = QuotientDomain::annulus(1.0, 2.0 * PI * 1.5).unwrap();
        let prof = EmbeddingProfile::FlatCylinder { major_radius: 1.5 };
        let diag = prof.diagnose(dom, 8, 24).unwrap();
        assert!(diag.max_gauss_curvature.abs() < 1e-6);
        assert!(diag.min_gauss_curvature.abs() < 1e-6);
        // Mean curvature of cylinder radius 1.5 is 1 / (2R) = 1/3
        assert!((diag.max_abs_mean_curvature - 1.0 / 3.0).abs() < 1e-4);
        assert!(diag.max_flatness_deviation < 1e-8);
    }

    #[test]
    fn rejects_singular_wide_mobius_strip() {
        let dom = QuotientDomain::mobius(2.5, 6.0).unwrap();
        let prof = EmbeddingProfile::TwistedBand {
            major_radius: 1.0,
            half_twists: 1,
        };
        assert!(prof.validate(dom).is_err());
    }

    #[test]
    fn mobius_ruled_band_has_negative_gauss_curvature_distinct_from_flat_quotient() {
        let dom = QuotientDomain::mobius(0.8, 2.0 * PI * 1.5).unwrap();
        let prof = EmbeddingProfile::TwistedBand {
            major_radius: 1.5,
            half_twists: 1,
        };
        let diag = prof.diagnose(dom, 8, 24).unwrap();
        assert!(diag.min_gauss_curvature < -0.01);
        assert!(diag.max_flatness_deviation > 0.01);
        assert!(!diag.self_intersection_detected);
    }
}
