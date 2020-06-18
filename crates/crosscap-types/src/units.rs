//! Strongly typed physical/geometric quantities and frozen convention enums.

use serde::{Deserialize, Serialize};
use crate::error::{CrosscapError, Result};

/// Transverse width W > 0 of the strip fundamental domain [0, W].
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct Width(f64);

impl Width {
    /// Construct a validated strip width W > 0.
    pub fn new(value: f64) -> Result<Self> {
        if !value.is_finite() || value <= 0.0 {
            return Err(CrosscapError::InvalidParameter {
                name: "width".into(),
                reason: format!("must be finite and strictly positive, got {value}"),
            });
        }
        Ok(Self(value))
    }

    #[inline]
    pub fn get(self) -> f64 {
        self.0
    }
}

/// Longitudinal fundamental-domain length L > 0 (cover period is 2L on Mobius).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct Length(f64);

impl Length {
    /// Construct a validated longitudinal length L > 0.
    pub fn new(value: f64) -> Result<Self> {
        if !value.is_finite() || value <= 0.0 {
            return Err(CrosscapError::InvalidParameter {
                name: "length".into(),
                reason: format!("must be finite and strictly positive, got {value}"),
            });
        }
        Ok(Self(value))
    }

    #[inline]
    pub fn get(self) -> f64 {
        self.0
    }
}

/// Dimensionless aspect ratio rho = L / W > 0.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct AspectRatio(f64);

impl AspectRatio {
    pub fn from_dimensions(width: Width, length: Length) -> Self {
        Self(length.get() / width.get())
    }

    pub fn new(value: f64) -> Result<Self> {
        if !value.is_finite() || value <= 0.0 {
            return Err(CrosscapError::InvalidParameter {
                name: "aspect_ratio".into(),
                reason: format!("must be finite and strictly positive, got {value}"),
            });
        }
        Ok(Self(value))
    }

    #[inline]
    pub fn get(self) -> f64 {
        self.0
    }
}

/// Euclidean mass regulator m >= 0 in units of inverse length.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct MassRegulator(f64);

impl MassRegulator {
    pub fn new(value: f64) -> Result<Self> {
        if !value.is_finite() || value < 0.0 {
            return Err(CrosscapError::InvalidParameter {
                name: "mass".into(),
                reason: format!("must be finite and non-negative, got {value}"),
            });
        }
        Ok(Self(value))
    }

    #[inline]
    pub fn get(self) -> f64 {
        self.0
    }

    #[inline]
    pub fn m_sq(self) -> f64 {
        self.0 * self.0
    }
}

/// UV cutoff scale Lambda > 0 (or heat-kernel lower cutoff t_min > 0).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct CutoffScale(f64);

impl CutoffScale {
    pub fn new(value: f64) -> Result<Self> {
        if !value.is_finite() || value <= 0.0 {
            return Err(CrosscapError::InvalidParameter {
                name: "cutoff".into(),
                reason: format!("must be finite and strictly positive, got {value}"),
            });
        }
        Ok(Self(value))
    }

    #[inline]
    pub fn get(self) -> f64 {
        self.0
    }
}

/// Quotient surface topology kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SurfaceKind {
    /// Non-orientable Mobius strip: (sigma, tau) ~ (W - sigma, tau + L).
    Mobius,
    /// Orientable annulus / finite cylinder: (sigma, tau) ~ (sigma, tau + L).
    Annulus,
    /// Orientable double cover of Mobius: (sigma, tau) ~ (sigma, tau + 2L).
    DoubleCover,
    /// Non-orientable closed Klein bottle: (sigma, tau) ~ (W - sigma, tau + L) and (sigma + W, tau).
    KleinBottle,
}

impl SurfaceKind {
    pub fn is_orientable(self) -> bool {
        matches!(self, SurfaceKind::Annulus | SurfaceKind::DoubleCover)
    }

    pub fn expected_boundary_components(self) -> usize {
        match self {
            SurfaceKind::Mobius => 1,
            SurfaceKind::Annulus | SurfaceKind::DoubleCover => 2,
            SurfaceKind::KleinBottle => 0,
        }
    }

    pub fn expected_euler_characteristic(self) -> i64 {
        0
    }
}

/// Scalar field boundary condition along transverse boundaries sigma = 0, W.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BoundaryCondition {
    /// Homogeneous Dirichlet: phi(0, tau) = phi(W, tau) = 0.
    Dirichlet,
    /// Homogeneous Neumann: d_sigma phi(0, tau) = d_sigma phi(W, tau) = 0.
    Neumann,
    /// Periodic transverse identification (only valid for KleinBottle or Torus).
    Periodic,
}

/// Field equivariance twist eta in {+1, -1} under the quotient generator gamma.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum TwistSector {
    /// Untwisted ordinary scalar: phi(gamma(x)) = +phi(x).
    Untwisted,
    /// Orientation-bundle twisted scalar: phi(gamma(x)) = -phi(x).
    Twisted,
}

impl TwistSector {
    #[inline]
    pub fn sign_i32(self) -> i32 {
        match self {
            TwistSector::Untwisted => 1,
            TwistSector::Twisted => -1,
        }
    }

    #[inline]
    pub fn sign_f64(self) -> f64 {
        self.sign_i32() as f64
    }
}

/// Seam gluing orientation parity (canonical Mobius reversal vs untwisted comparator).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SeamOrientation {
    /// Reversed transverse gluing: (sigma, L) ~ (W - sigma, 0).
    Reversed,
    /// Preserved transverse gluing: (sigma, L) ~ (sigma, 0).
    Preserved,
}

/// Numerical arithmetic precision profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PrecisionProfile {
    /// Standard IEEE-754 binary64.
    F64,
    /// Compensated IEEE-754 summation (Neumaier/Kahan).
    F64Compensated,
    /// Native double-double (~106-bit significand, ~31 decimal digits).
    DoubleDouble106,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_nonpositive_dimensions() {
        assert!(Width::new(0.0).is_err());
        assert!(Width::new(-1.0).is_err());
        assert!(Width::new(f64::NAN).is_err());
        assert!(Length::new(-0.5).is_err());
        assert!(CutoffScale::new(0.0).is_err());
        assert!(MassRegulator::new(0.0).is_ok());
        assert!(MassRegulator::new(-1e-9).is_err());
    }

    #[test]
    fn surface_topological_expectations_match_contract() {
        assert!(!SurfaceKind::Mobius.is_orientable());
        assert_eq!(SurfaceKind::Mobius.expected_boundary_components(), 1);
        assert!(SurfaceKind::Annulus.is_orientable());
        assert_eq!(SurfaceKind::Annulus.expected_boundary_components(), 2);
        assert!(!SurfaceKind::KleinBottle.is_orientable());
        assert_eq!(SurfaceKind::KleinBottle.expected_boundary_components(), 0);
    }
}
