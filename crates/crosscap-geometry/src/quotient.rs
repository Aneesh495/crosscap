//! Quotient coordinate parametrizations, double-cover maps, seam offsets,
//! and intrinsic flat geodesic distance on Mobius, Annulus, and Klein domains.

use crosscap_types::{
    AspectRatio, CrosscapError, Length, Result, SeamOrientation, SurfaceKind, Width,
};
use serde::{Deserialize, Serialize};

/// Canonicalized point inside the fundamental domain [0, W] x [tau_seam, tau_seam + L).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DomainPoint {
    pub sigma: f64,
    pub tau: f64,
    /// Number of quotient generator steps k applied so original = gamma^k(domain_pt).
    pub generator_power: i64,
    /// +1 if local orientation matches fundamental sheet, -1 if reversed.
    pub orientation_sign: i32,
}

/// Lift of a quotient point into the orientation double cover [0, W] x [0, 2L).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CoverLift {
    pub sheet_plus: (f64, f64),
    pub sheet_minus: (f64, f64),
}

/// Description of one connected boundary cycle on the quotient surface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BoundaryLoopDesc {
    pub loop_index: usize,
    pub total_length: f64,
    pub segments: Vec<String>,
}

/// Intrinsic flat quotient geometry specification.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct QuotientDomain {
    pub kind: SurfaceKind,
    pub width: Width,
    pub length: Length,
    pub seam_orientation: SeamOrientation,
    /// Coordinate position of the cut seam in [0, L).
    pub seam_tau: f64,
}

impl QuotientDomain {
    pub fn new(
        kind: SurfaceKind,
        width: Width,
        length: Length,
        seam_orientation: SeamOrientation,
        seam_tau: f64,
    ) -> Result<Self> {
        let l = length.get();
        if !seam_tau.is_finite() || seam_tau < 0.0 || seam_tau >= l {
            return Err(CrosscapError::InvalidParameter {
                name: "seam_tau".into(),
                reason: format!("must satisfy 0 <= seam_tau < L ({l}), got {seam_tau}"),
            });
        }
        // Validate consistency between SurfaceKind and SeamOrientation.
        match (kind, seam_orientation) {
            (SurfaceKind::Mobius | SurfaceKind::KleinBottle, SeamOrientation::Preserved) => {
                return Err(CrosscapError::InvalidParameter {
                    name: "seam_orientation".into(),
                    reason: format!("{kind:?} requires Reversed seam orientation"),
                });
            }
            (SurfaceKind::Annulus | SurfaceKind::DoubleCover, SeamOrientation::Reversed) => {
                return Err(CrosscapError::InvalidParameter {
                    name: "seam_orientation".into(),
                    reason: format!("{kind:?} requires Preserved seam orientation"),
                });
            }
            _ => {}
        }
        Ok(Self {
            kind,
            width,
            length,
            seam_orientation,
            seam_tau,
        })
    }

    pub fn mobius(width: f64, length: f64) -> Result<Self> {
        Self::new(
            SurfaceKind::Mobius,
            Width::new(width)?,
            Length::new(length)?,
            SeamOrientation::Reversed,
            0.0,
        )
    }

    pub fn annulus(width: f64, length: f64) -> Result<Self> {
        Self::new(
            SurfaceKind::Annulus,
            Width::new(width)?,
            Length::new(length)?,
            SeamOrientation::Preserved,
            0.0,
        )
    }

    pub fn klein(width: f64, length: f64) -> Result<Self> {
        Self::new(
            SurfaceKind::KleinBottle,
            Width::new(width)?,
            Length::new(length)?,
            SeamOrientation::Reversed,
            0.0,
        )
    }

    pub fn with_seam_tau(mut self, seam_tau: f64) -> Result<Self> {
        let l = self.length.get();
        if !seam_tau.is_finite() || seam_tau < 0.0 || seam_tau >= l {
            return Err(CrosscapError::InvalidParameter {
                name: "seam_tau".into(),
                reason: format!("must satisfy 0 <= seam_tau < {l}, got {seam_tau}"),
            });
        }
        self.seam_tau = seam_tau;
        Ok(self)
    }

    pub fn aspect_ratio(self) -> AspectRatio {
        AspectRatio::from_dimensions(self.width, self.length)
    }

    /// Flat intrinsic area W * L (DoubleCover has period 2L if constructed as standalone cover).
    pub fn area(self) -> f64 {
        let mult = if self.kind == SurfaceKind::DoubleCover {
            2.0
        } else {
            1.0
        };
        mult * self.width.get() * self.length.get()
    }

    /// Apply the longitudinal quotient generator gamma^k to a cover coordinate (sigma, tau).
    pub fn apply_generator(self, sigma: f64, tau: f64, power: i64) -> (f64, f64) {
        let w = self.width.get();
        let l = self.length.get();
        let period = if self.kind == SurfaceKind::DoubleCover {
            2.0 * l
        } else {
            l
        };
        let new_tau = tau + (power as f64) * period;
        let new_sigma = match self.seam_orientation {
            SeamOrientation::Reversed if power.rem_euclid(2) != 0 => w - sigma,
            _ => sigma,
        };
        (new_sigma, new_tau)
    }

    /// Canonicalize any cover point (sigma, tau) into the fundamental domain
    /// [0, W] x [seam_tau, seam_tau + period).
    pub fn canonicalize(self, mut sigma: f64, tau: f64) -> Result<DomainPoint> {
        let w = self.width.get();
        let l = self.length.get();
        if !sigma.is_finite() || !tau.is_finite() {
            return Err(CrosscapError::InvalidParameter {
                name: "coordinates".into(),
                reason: "sigma and tau must be finite".into(),
            });
        }
        let period = if self.kind == SurfaceKind::DoubleCover {
            2.0 * l
        } else {
            l
        };

        // For Klein bottle, wrap sigma modulo W first (recording transverse orientation-preserving wrap).
        if self.kind == SurfaceKind::KleinBottle {
            sigma = sigma.rem_euclid(w);
        } else if sigma < -1e-12 || sigma > w + 1e-12 {
            return Err(CrosscapError::InvalidParameter {
                name: "sigma".into(),
                reason: format!("must lie in [0, {w}] for strip quotients, got {sigma}"),
            });
        } else {
            sigma = sigma.clamp(0.0, w);
        }

        let shifted = tau - self.seam_tau;
        let k = (shifted / period).floor() as i64;
        let dom_tau = self.seam_tau + (shifted - (k as f64) * period);
        let (dom_sigma, orientation_sign) = match self.seam_orientation {
            SeamOrientation::Reversed if k.rem_euclid(2) != 0 => (w - sigma, -1),
            _ => (sigma, 1),
        };
        Ok(DomainPoint {
            sigma: dom_sigma,
            tau: dom_tau,
            generator_power: k,
            orientation_sign,
        })
    }

    /// Lift a fundamental-domain point (sigma, tau) into both preimages on the
    /// orientation double cover [0, W] x [0, 2L).
    pub fn lift_to_double_cover(self, sigma: f64, tau: f64) -> Result<CoverLift> {
        let dom = self.canonicalize(sigma, tau)?;
        let w = self.width.get();
        let l = self.length.get();
        let two_l = 2.0 * l;
        let t0 = dom.tau.rem_euclid(two_l);
        let t1 = (dom.tau + l).rem_euclid(two_l);
        let s1 = match self.seam_orientation {
            SeamOrientation::Reversed => w - dom.sigma,
            SeamOrientation::Preserved => dom.sigma,
        };
        Ok(CoverLift {
            sheet_plus: (dom.sigma, t0),
            sheet_minus: (s1, t1),
        })
    }

    /// Project a double-cover point in [0, W] x [0, 2L) down to the quotient fundamental domain.
    pub fn project_from_double_cover(self, sigma: f64, tau: f64) -> Result<DomainPoint> {
        self.canonicalize(sigma, tau)
    }

    /// Orientation-reversing deck involution iota(sigma, tau) = (W - sigma, (tau + L) mod 2L)
    /// on the double cover.
    pub fn deck_involution(self, sigma: f64, tau: f64) -> (f64, f64) {
        let w = self.width.get();
        let l = self.length.get();
        let two_l = 2.0 * l;
        let next_sigma = match self.seam_orientation {
            SeamOrientation::Reversed => w - sigma,
            SeamOrientation::Preserved => sigma,
        };
        (next_sigma, (tau + l).rem_euclid(two_l))
    }

    /// Analytic boundary loop decomposition.
    pub fn boundary_loops(self) -> Vec<BoundaryLoopDesc> {
        let l = self.length.get();
        match self.kind {
            SurfaceKind::Mobius => vec![BoundaryLoopDesc {
                loop_index: 0,
                total_length: 2.0 * l,
                segments: vec![
                    format!("sigma=0, tau in [0, {l:.4}]"),
                    format!("sigma=W, tau in [0, {l:.4}]"),
                ],
            }],
            SurfaceKind::Annulus => vec![
                BoundaryLoopDesc {
                    loop_index: 0,
                    total_length: l,
                    segments: vec![format!("sigma=0, tau in [0, {l:.4}]")],
                },
                BoundaryLoopDesc {
                    loop_index: 1,
                    total_length: l,
                    segments: vec![format!("sigma=W, tau in [0, {l:.4}]")],
                },
            ],
            SurfaceKind::DoubleCover => vec![
                BoundaryLoopDesc {
                    loop_index: 0,
                    total_length: 2.0 * l,
                    segments: vec![format!("sigma=0, tau in [0, {:.4}]", 2.0 * l)],
                },
                BoundaryLoopDesc {
                    loop_index: 1,
                    total_length: 2.0 * l,
                    segments: vec![format!("sigma=W, tau in [0, {:.4}]", 2.0 * l)],
                },
            ],
            SurfaceKind::KleinBottle => Vec::new(),
        }
    }

    /// Exact intrinsic Euclidean distance between two points on the flat quotient,
    /// minimized over image shifts k in [-image_shells, image_shells].
    pub fn flat_quotient_distance(
        self,
        p: (f64, f64),
        q: (f64, f64),
        image_shells: i64,
    ) -> f64 {
        let mut best_sq = f64::INFINITY;
        let w = self.width.get();
        let transverse_shifts: &[i64] = if self.kind == SurfaceKind::KleinBottle {
            &[-1, 0, 1]
        } else {
            &[0]
        };
        for k in -image_shells..=image_shells {
            let (ps, pt) = self.apply_generator(p.0, p.1, k);
            for &m in transverse_shifts {
                let ds = (ps + (m as f64) * w) - q.0;
                let dt = pt - q.1;
                let d2 = ds * ds + dt * dt;
                if d2 < best_sq {
                    best_sq = d2;
                }
            }
        }
        best_sq.sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_generator_square_translates_by_2l_with_positive_orientation() {
        let dom = QuotientDomain::mobius(1.0, 3.0).unwrap();
        let (s2, t2) = dom.apply_generator(0.25, 0.7, 2);
        assert!((s2 - 0.25).abs() < 1e-14);
        assert!((t2 - 6.7).abs() < 1e-14);

        let c1 = dom.canonicalize(0.25, 3.7).unwrap();
        assert!((c1.sigma - 0.75).abs() < 1e-12);
        assert!((c1.tau - 0.7).abs() < 1e-12);
        assert_eq!(c1.orientation_sign, -1);

        let c2 = dom.canonicalize(0.25, 6.7).unwrap();
        assert!((c2.sigma - 0.25).abs() < 1e-12);
        assert!((c2.tau - 0.7).abs() < 1e-12);
        assert_eq!(c2.orientation_sign, 1);
    }

    #[test]
    fn double_cover_projection_is_involution_invariant() {
        let dom = QuotientDomain::mobius(1.2, 4.0).unwrap();
        let lift = dom.lift_to_double_cover(0.3, 1.5).unwrap();
        let p_plus = dom.project_from_double_cover(lift.sheet_plus.0, lift.sheet_plus.1).unwrap();
        let p_minus = dom.project_from_double_cover(lift.sheet_minus.0, lift.sheet_minus.1).unwrap();
        assert!((p_plus.sigma - p_minus.sigma).abs() < 1e-12);
        assert!((p_plus.tau - p_minus.tau).abs() < 1e-12);

        let (inv_s, inv_t) = dom.deck_involution(lift.sheet_plus.0, lift.sheet_plus.1);
        assert!((inv_s - lift.sheet_minus.0).abs() < 1e-12);
        assert!((inv_t - lift.sheet_minus.1).abs() < 1e-12);
    }

    #[test]
    fn boundary_loop_counts_match_surface_topology() {
        assert_eq!(QuotientDomain::mobius(1.0, 2.5).unwrap().boundary_loops().len(), 1);
        assert!((QuotientDomain::mobius(1.0, 2.5).unwrap().boundary_loops()[0].total_length - 5.0).abs() < 1e-12);
        assert_eq!(QuotientDomain::annulus(1.0, 2.5).unwrap().boundary_loops().len(), 2);
        assert_eq!(QuotientDomain::klein(1.0, 2.5).unwrap().boundary_loops().len(), 0);
    }
}
