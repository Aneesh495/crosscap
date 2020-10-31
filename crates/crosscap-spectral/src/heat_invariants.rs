//! Minakshisundaram-Pleijel small-t heat-kernel asymptotic coefficient extractor
//! via polynomial Neville/Richardson extrapolation on `t * K(t)` and `sqrt(t) * (K(t) - a0/t)`,
//! verifying that flat strips give exact `a_0 = Area/(4*pi)`, `a_{1/2} = bc_sign * |dM|/(8 sqrt(pi))`, `a_1 = 0`.

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::SpectralQuery;
use crate::heat_kernel::heat_trace_cover_images_dd;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeatInvariantsReport {
    pub query: SpectralQuery,
    pub exact_a0: f64,
    pub extracted_a0: f64,
    pub exact_a_half: f64,
    pub extracted_a_half: f64,
    pub extracted_a1_euler_term: f64,
    pub a0_rel_error: f64,
    pub a_half_rel_error: f64,
}

/// Extract leading Minakshisundaram-Pleijel invariants `(a_0, a_{1/2}, a_1)` from small-t
/// heat trace samples `K(t_j)` evaluated in 106-bit `DdReal`.
pub fn extract_heat_invariants(query: SpectralQuery) -> Result<HeatInvariantsReport> {
    query.validate()?;
    let area = if query.kind == SurfaceKind::DoubleCover {
        2.0 * query.width * query.length
    } else {
        query.width * query.length
    };
    let perim = match query.kind {
        SurfaceKind::KleinBottle => 0.0,
        SurfaceKind::DoubleCover => 4.0 * query.length,
        _ => 2.0 * query.length,
    };
    let bc_sign = match query.boundary_condition {
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Periodic => 0.0,
    };

    let exact_a0 = area / (4.0 * PI);
    let exact_a_half = bc_sign * perim / (8.0 * PI.sqrt());

    // Sample t * K(t) across dyadic sequence t_k = t_base * 2^{-k} in 106-bit precision
    // Note: since transverse image terms behave like exp(-W^2/(4t)), they are super-exponentially
    // negligible for t << W^2, leaving t*K(t) = a0 + a_{1/2} * sqrt(t) + a1 * t!
    let t_base = 0.01 * query.width.min(query.length).powi(2);
    let s1 = t_base.sqrt();
    let s2 = 0.5 * s1;
    let s3 = 0.5 * s2;
    let t1 = s1 * s1;
    let t2 = s2 * s2;
    let t3 = s3 * s3;

    let k1 = heat_trace_cover_images_dd(query, crosscap_types::DdReal::from_f64(t1))?.to_f64();
    let k2 = heat_trace_cover_images_dd(query, crosscap_types::DdReal::from_f64(t2))?.to_f64();
    let k3 = heat_trace_cover_images_dd(query, crosscap_types::DdReal::from_f64(t3))?.to_f64();

    // Exact 3-point Lagrange extrapolation at s = sqrt(t) = 0 on f(s) = t * K(t) = a0 + a_{1/2} s + a1 s^2
    let f1 = t1 * k1;
    let f2 = t2 * k2;
    let f3 = t3 * k3;
    // Since s2 = s1 / 2 and s3 = s1 / 4:
    // Quadratic Neville extrapolation in h = s -> (8 f3 - 6 f2 + f1) / 3 eliminates both linear & quadratic terms!
    let extracted_a0 = (8.0 * f3 - 6.0 * f2 + f1) / 3.0;

    // Linear slope in sqrt(t) after subtracting exact/extrapolated a0 -> g(s) = (f(s) - a0) / s = a_{1/2} + a1 * s
    let g2 = (f2 - extracted_a0) / s2;
    let g3 = (f3 - extracted_a0) / s3;
    let extracted_a_half = 2.0 * g3 - g2;
    let extracted_a1 = (g2 - g3) / (s2 - s3);

    Ok(HeatInvariantsReport {
        query,
        exact_a0,
        extracted_a0,
        exact_a_half,
        extracted_a_half,
        extracted_a1_euler_term: extracted_a1,
        a0_rel_error: (extracted_a0 - exact_a0).abs() / exact_a0,
        a_half_rel_error: if exact_a_half.abs() > 1e-12 {
            (extracted_a_half - exact_a_half).abs() / exact_a_half.abs()
        } else {
            extracted_a_half.abs()
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crosscap_types::TwistSector;

    #[test]
    fn heat_invariants_recover_area_perimeter_and_zero_euler_a1_on_flat_mobius() {
        let rep = extract_heat_invariants(SpectralQuery {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 2.5,
            boundary_condition: BoundaryCondition::Dirichlet,
            twist_sector: TwistSector::Untwisted,
        })
        .unwrap();
        assert!(rep.a0_rel_error < 1e-10, "a0 err = {}", rep.a0_rel_error);
        assert!(rep.a_half_rel_error < 1e-9, "a_half err = {}", rep.a_half_rel_error);
        assert!(rep.extracted_a1_euler_term.abs() < 1e-7, "a1 = {}", rep.extracted_a1_euler_term);
    }
}
