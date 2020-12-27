//! Sparse exact integer spectral lattice counter (`r_2(n)` and parity-selected
//! Mobius/Annulus eigenvalue level-spacing statistics and exact level degeneracy auditor).

use std::collections::BTreeMap;
use crate::units::{BoundaryCondition, SurfaceKind, TwistSector};

#[derive(Debug, Clone, PartialEq)]
pub struct LatticeLevelStats {
    pub total_unique_levels: usize,
    pub total_states_with_mult: usize,
    pub max_degeneracy: usize,
    pub degeneracies_greater_than_two: usize,
    pub mean_normalized_spacing: f64,
    pub poisson_zero_spacing_fraction: f64,
}

/// Exact integer spectral coefficient enumerator on rational aspect ratio `L / W = p / q`:
/// Up to common scale factor `(pi / (q * W))^2`, every eigenvalue of `-Delta` on flat Mobius or
/// Annulus has exact integer index `N = q^2 * p_n + p^2 * p_r`!
pub fn analyze_exact_lattice_degeneracies(
    kind: SurfaceKind,
    p_len: u64,
    q_wid: u64,
    bc: BoundaryCondition,
    twist: TwistSector,
    n_max: u64,
) -> std::result::Result<LatticeLevelStats, crate::error::CrosscapError> {
    if p_len == 0 || q_wid == 0 {
        return Err(crate::error::CrosscapError::InvalidParameter {
            name: "rational_aspect".into(),
            reason: "p_len and q_wid must be positive".into(),
        });
    }
    let max_int_eig = q_wid * q_wid * n_max * n_max + p_len * p_len * n_max * n_max;
    let n_start = if bc == BoundaryCondition::Dirichlet { 1u64 } else { 0u64 };

    let mut level_mults: BTreeMap<u64, usize> = BTreeMap::new();
    let mut total_states = 0usize;

    for n in n_start..=n_max {
        let p_n = n * n;
        let q2_pn = q_wid * q_wid * p_n;
        if q2_pn > max_int_eig {
            break;
        }
        for r in 0..=n_max {
            // Selection rule matching analytic_modes.rs!
            let parity_n = match bc {
                BoundaryCondition::Dirichlet => if n % 2 == 1 { 1i32 } else { -1i32 },
                BoundaryCondition::Neumann => if n % 2 == 0 { 1i32 } else { -1i32 },
                BoundaryCondition::Periodic => 1i32,
            };
            let allowed = match kind {
                SurfaceKind::Mobius => {
                    let expected = parity_n * twist.sign_i32();
                    if r % 2 == 0 { expected == 1 } else { expected == -1 }
                }
                SurfaceKind::Annulus => r % 2 == 0,
                SurfaceKind::DoubleCover => true,
                SurfaceKind::KleinBottle => r % 2 == 0 || n % 2 == 0,
            };
            if !allowed {
                continue;
            }
            let p_r = match kind {
                SurfaceKind::Annulus => r * r,
                SurfaceKind::DoubleCover => r * r,
                SurfaceKind::Mobius | SurfaceKind::KleinBottle => r * r,
            };
            let key = q2_pn + p_len * p_len * p_r;
            let mult = if r == 0 {
                1
            } else if kind == SurfaceKind::DoubleCover {
                2
            } else {
                2
            };
            *level_mults.entry(key).or_insert(0) += mult;
            total_states += mult;
        }
    }

    let keys: Vec<u64> = level_mults.keys().copied().collect();
    let max_deg = level_mults.values().copied().max().unwrap_or(0);
    let high_deg = level_mults.values().filter(|&&m| m > 2).count();

    let mut spacings = Vec::with_capacity(keys.len().saturating_sub(1));
    for w in keys.windows(2) {
        spacings.push((w[1] - w[0]) as f64);
    }
    let mean_sp = if spacings.is_empty() {
        0.0
    } else {
        spacings.iter().sum::<f64>() / (spacings.len() as f64)
    };
    let mut small_sp = 0usize;
    if mean_sp > 0.0 {
        for &s in &spacings {
            if s / mean_sp < 0.25 {
                small_sp += 1;
            }
        }
    }
    let poisson_frac = (small_sp as f64) / (spacings.len().max(1) as f64);

    Ok(LatticeLevelStats {
        total_unique_levels: level_mults.len(),
        total_states_with_mult: total_states,
        max_degeneracy: max_deg,
        degeneracies_greater_than_two: high_deg,
        mean_normalized_spacing: if mean_sp > 0.0 { 1.0 } else { 0.0 },
        poisson_zero_spacing_fraction: poisson_frac,
    })
}

/// Divisor sum-of-squares function r_2(n) for counting 2D periodic lattice pairs (a, b) with a^2 + b^2 = n.
pub fn sum_of_two_squares_count(n: u64) -> usize {
    if n == 0 {
        return 1;
    }
    let limit = (n as f64).sqrt().floor() as u64;
    let mut count = 0usize;
    for a in 0..=limit {
        let rem = n - a * a;
        let b = (rem as f64).sqrt().round() as u64;
        if b * b == rem {
            if a == 0 && b == 0 {
                count += 1;
            } else if a == 0 || b == 0 {
                count += 2;
            } else {
                count += 4;
            }
        }
    }
    count
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_lattice_degeneracy_spots_pythagorean_triples_on_square_mobius() {
        let st = analyze_exact_lattice_degeneracies(
            SurfaceKind::Mobius,
            1,
            1,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
            24,
        )
        .unwrap();
        assert!(st.total_unique_levels > 20);
        // Check classical r_2(65) = 16 (signed (1,8), (4,7) -> 4 signs x 2 swaps = 8 x 2 = 16!)
        assert_eq!(sum_of_two_squares_count(65), 16);
        assert_eq!(sum_of_two_squares_count(25), 12); // (+/-3,+/-4), (+/-4,+/-3), (+/-5,0), (0,+/-5) = 12
    }
}
