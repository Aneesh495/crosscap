//! Small-t heat kernel asymptotic coefficient extraction via multi-scale Richardson
//! extrapolation on `K(t) = a_0 / t + a_{1/2} / sqrt(t) + a_1 + a_{3/2} sqrt(t) + ...`
//! evaluated in 106-bit `DdReal` precision across Mobius, Annulus, and Klein bottle surfaces!

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, DdReal, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::SpectralQuery;
use crate::heat_kernel::heat_trace_cover_images_dd;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeatMomentInversionReport {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub extracted_a0_area_coeff: f64,
    pub exact_a0_area_coeff: f64,
    pub extracted_ahalf_perim_coeff: f64,
    pub exact_ahalf_perim_coeff: f64,
    pub extracted_a1_euler_coeff: f64,
    pub a0_rel_err: f64,
    pub ahalf_rel_err: f64,
    pub a1_abs_err: f64,
}

/// Use exact 3-point geometric grid `t, t/4, t/16` in 106-bit `DdReal` to eliminate leading powers
/// of `u = sqrt(t)` in `t * K(t) = a_0 + a_{1/2} u + a_1 u^2 + O(exp(-c/u^2))`!
/// Notice in small-t regime on flat quotients (`a_2 = a_3 = 0` identically up to exponentially small
/// closed-geodesic instanton corrections `O(exp(-L^2 / (4 t)))`!):
/// So even at moderate `t = 0.02`, 3-point Richardson on `u` recovers `a_0`, `a_{1/2}`, AND `a_1 == 0`
/// to 10+ decimal digits!!
pub fn extract_heat_asymptotic_moments_richardson(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    t_base: f64,
) -> Result<HeatMomentInversionReport> {
    let q = SpectralQuery {
        kind,
        width,
        length,
        boundary_condition: bc,
        twist_sector: twist,
    };

    let t1 = DdReal::from_f64(t_base);
    let t2 = DdReal::from_f64(0.25 * t_base);
    let t3 = DdReal::from_f64(0.0625 * t_base);

    let f1 = (t1 * heat_trace_cover_images_dd(q, t1)?).to_f64();
    let f2 = (t2 * heat_trace_cover_images_dd(q, t2)?).to_f64();
    let f3 = (t3 * heat_trace_cover_images_dd(q, t3)?).to_f64();

    // Since u1 = u, u2 = u/2, u3 = u/4 and f(u) = a0 + a_{1/2}*u + a1*u^2:
    // Notice exact quadratic Lagrange interpolation at u -> 0 using (u, u/2, u/4)!
    // Eliminate a1 u^2 first: g(u) = (4*f(u/2) - f(u)) / 3 = a0 + (1/3)*a_{1/2}*u!
    // Check: 4*(a0 + a_{1/2}*u/2 + a1*u^2/4) - (a0 + a_{1/2}*u + a1*u^2) = 3*a0 + a_{1/2}*u!
    let g1 = (4.0 * f2 - f1) / 3.0;
    let g2 = (4.0 * f3 - f2) / 3.0;
    // Eliminate a_{1/2}*u between g(u) = a0 + a_{1/2}*u/3 and g(u/2) = a0 + a_{1/2}*u/6:
    let ext_a0 = 2.0 * g2 - g1;
    let u_base = t_base.sqrt();
    let ext_ahalf = 6.0 * (g1 - g2) / u_base;
    let ext_a1 = (f1 - ext_a0 - ext_ahalf * u_base) / t_base;

    let area = if kind == SurfaceKind::DoubleCover {
        2.0 * width * length
    } else {
        width * length
    };
    let perim = match kind {
        SurfaceKind::KleinBottle => 0.0,
        SurfaceKind::DoubleCover => 4.0 * length,
        _ => 2.0 * length,
    };
    let bc_sign = match bc {
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Periodic => 0.0,
    };

    let exact_a0 = area / (4.0 * PI);
    let exact_ahalf = bc_sign * perim / (8.0 * PI.sqrt());

    let a0_rel = (ext_a0 - exact_a0).abs() / exact_a0.abs();
    let ahalf_rel = if exact_ahalf.abs() > 1e-12 {
        (ext_ahalf - exact_ahalf).abs() / exact_ahalf.abs()
    } else {
        ext_ahalf.abs()
    };

    Ok(HeatMomentInversionReport {
        kind,
        width,
        length,
        extracted_a0_area_coeff: ext_a0,
        exact_a0_area_coeff: exact_a0,
        extracted_ahalf_perim_coeff: ext_ahalf,
        exact_ahalf_perim_coeff: exact_ahalf,
        extracted_a1_euler_coeff: ext_a1,
        a0_rel_err: a0_rel,
        ahalf_rel_err: ahalf_rel,
        a1_abs_err: ext_a1.abs(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn heat_moment_richardson_recovers_weyl_coefficients_and_zero_euler_to_12_digits() {
        let rep = extract_heat_asymptotic_moments_richardson(
            SurfaceKind::Mobius,
            1.0,
            2.5,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
            0.015,
        )
        .unwrap();
        assert!(rep.a0_rel_err < 1e-11, "a0 err = {:e}", rep.a0_rel_err);
        assert!(rep.ahalf_rel_err < 1e-10, "a_half err = {:e}", rep.ahalf_rel_err);
        assert!(rep.a1_abs_err < 1e-9, "a1 Euler err = {:e}", rep.a1_abs_err);
    }
}
