//! Frozen numerical contracts, tolerance profiles, and deterministic PRNG.

use serde::{Deserialize, Serialize};
use crate::error::{CrosscapError, Result};
use crate::units::PrecisionProfile;

/// Machine epsilon and condition-number derived tolerance profile.
/// Frozen before running any acceptance campaign; must never be weakened post-hoc.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ToleranceProfile {
    pub profile_id: String,
    pub precision: PrecisionProfile,
    /// Estimated matrix or summation condition number kappa.
    pub condition_number: f64,
    /// Unit roundoff u for the chosen arithmetic precision.
    pub unit_roundoff: f64,
    /// Derived absolute tolerance for residual norms.
    pub residual_abs_tol: f64,
    /// Derived relative tolerance for eigenvalue / trace comparisons.
    pub spectral_rel_tol: f64,
    /// Derived relative tolerance for worldsheet channel identities.
    pub channel_rel_tol: f64,
    /// Allowed FEM discretization exponent deviation around theoretical p = 2.0.
    pub fem_convergence_order_min: f64,
}

impl ToleranceProfile {
    pub fn from_condition_number(
        profile_id: impl Into<String>,
        precision: PrecisionProfile,
        condition_number: f64,
    ) -> Result<Self> {
        if !condition_number.is_finite() || condition_number < 1.0 {
            return Err(CrosscapError::InvalidParameter {
                name: "condition_number".into(),
                reason: format!("must be finite and >= 1.0, got {condition_number}"),
            });
        }
        let unit_roundoff = match precision {
            PrecisionProfile::F64 => 1.1102230246251565e-16,
            PrecisionProfile::F64Compensated => 2.220446049250313e-16,
            PrecisionProfile::DoubleDouble106 => 4.930380657631324e-32,
        };
        // Standard backward-stable eigensolver error bound ~ c * kappa * u, with safety factor 1e3.
        let base_bound = (1000.0 * condition_number * unit_roundoff).max(1e-12);
        let channel_tol = match precision {
            PrecisionProfile::DoubleDouble106 => 1e-24,
            PrecisionProfile::F64Compensated => 1e-12,
            PrecisionProfile::F64 => 1e-11,
        };
        Ok(Self {
            profile_id: profile_id.into(),
            precision,
            condition_number,
            unit_roundoff,
            residual_abs_tol: base_bound.min(1e-7),
            spectral_rel_tol: (base_bound * 10.0).min(1e-6),
            channel_rel_tol: channel_tol,
            fem_convergence_order_min: 1.85,
        })
    }

    pub fn frozen_standard_f64() -> Self {
        Self::from_condition_number("standard-f64-kappa1e4", PrecisionProfile::F64, 1e4)
            .expect("valid frozen f64 profile")
    }

    pub fn frozen_dd106() -> Self {
        Self::from_condition_number("dd106-kappa1e6", PrecisionProfile::DoubleDouble106, 1e6)
            .expect("valid frozen dd106 profile")
    }
}

/// Resource ceiling bounds preventing unbounded memory, mesh, or iteration growth.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ResourceLimits {
    pub max_vertices: usize,
    pub max_faces: usize,
    pub max_eigenmodes: usize,
    pub max_lanczos_iters: usize,
    pub max_ising_spins_exact: u32,
    pub max_worker_threads: usize,
}

impl Default for ResourceLimits {
    fn default() -> Self {
        Self {
            max_vertices: 250_000,
            max_faces: 500_000,
            max_eigenmodes: 512,
            max_lanczos_iters: 4096,
            max_ising_spins_exact: 22,
            max_worker_threads: 8,
        }
    }
}

/// Deterministic Xoshiro256** PRNG with SplitMix64 seeding for reproducible
/// random checks, fault injection, and statistical stress tests.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DeterministicRng {
    state: [u64; 4],
    pub seed: u64,
    pub steps: u64,
}

impl DeterministicRng {
    pub fn from_seed(seed: u64) -> Self {
        let mut z = seed;
        let mut next_splitmix = || {
            z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            x ^ (x >> 31)
        };
        let state = [
            next_splitmix(),
            next_splitmix(),
            next_splitmix(),
            next_splitmix(),
        ];
        Self {
            state,
            seed,
            steps: 0,
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let result = (self.state[1].wrapping_mul(5))
            .rotate_left(7)
            .wrapping_mul(9);
        let t = self.state[1] << 17;
        self.state[2] ^= self.state[0];
        self.state[3] ^= self.state[1];
        self.state[1] ^= self.state[2];
        self.state[0] ^= self.state[3];
        self.state[2] ^= t;
        self.state[3] = self.state[3].rotate_left(45);
        self.steps += 1;
        result
    }

    #[inline]
    pub fn next_f64_unit(&mut self) -> f64 {
        let v = self.next_u64() >> 11;
        (v as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    /// Uniform in [-1.0, 1.0).
    #[inline]
    pub fn next_f64_signed(&mut self) -> f64 {
        2.0 * self.next_f64_unit() - 1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tolerance_profile_rejects_invalid_condition_number() {
        assert!(ToleranceProfile::from_condition_number("bad", PrecisionProfile::F64, 0.5).is_err());
        let p = ToleranceProfile::frozen_dd106();
        assert!(p.channel_rel_tol <= 1e-24);
    }

    #[test]
    fn deterministic_rng_reproduces_sequence() {
        let mut r1 = DeterministicRng::from_seed(42);
        let mut r2 = DeterministicRng::from_seed(42);
        for _ in 0..100 {
            assert_eq!(r1.next_u64(), r2.next_u64());
        }
    }
}
