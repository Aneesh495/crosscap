//! Modified Bessel K_0(m r) / Ewald-split lattice image Green's function evaluator
//! on Mobius and Annulus strips, cross-checking direct Bessel image summation
//! against Mellin-split Schwinger heat-kernel integration G(x, y; m) = int_0^inf e^{-m^2 t} K(t; x, y) dt!

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, CrosscapError, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BesselImageGreensReport {
    pub kind: SurfaceKind,
    pub mass: f64,
    pub green_schwinger_heat_integral: f64,
    pub green_bessel_k0_image_sum: f64,
    pub rel_diff: f64,
}

/// High-accuracy `K_0(x)` modified Bessel function of the second kind (`x > 0`) via
/// polynomial asymptotic / integral representation `K_0(x) = int_0^inf exp(-x cosh(u)) du`!
pub fn bessel_k0(x: f64) -> Result<f64> {
    if !x.is_finite() || x <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "bessel_k0_x".into(),
            reason: "argument x must be strictly positive".into(),
        });
    }
    // Truncate integral when x * cosh(u) > 40 => u_max = acosh(min(50, max(2, 42/x))) + 1
    let arg_max = (44.0 / x).max(1.5).min(1.0e5);
    let u_max = arg_max.acosh().min(12.0).max(2.0);
    let n = 96usize;
    let du = u_max / (n as f64);
    let mut sum = 0.0_f64;
    for i in 0..n {
        let u = ((i as f64) + 0.5) * du;
        let expo = -x * u.cosh();
        if expo > -70.0 {
            sum += expo.exp() * du;
        }
    }
    Ok(sum)
}

/// Evaluate the free massive 2D plane Green's function `1/(2*pi) * K_0(m * |x - y|)` summed over
/// planar cover images of Mobius strip (`(sigma, tau) -> (W - sigma, tau + L)` twisted reflection + boundary wall images)
/// and compare against exact proper-time heat-kernel integral `int_0^inf e^{-m^2 t} K(t; x, y) dt`!
pub fn compare_bessel_images_vs_schwinger(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    mass: f64,
    x: [f64; 2],
    y: [f64; 2],
) -> Result<BesselImageGreensReport> {
    if !matches!(kind, SurfaceKind::Mobius | SurfaceKind::Annulus) || mass <= 0.2 || width <= 0.0 || length <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "bessel_greens".into(),
            reason: "requires Mobius or Annulus with m > 0.2 and positive strip sizes".into(),
        });
    }
    let eta = twist.sign_f64();
    let bc_sign = match bc {
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Periodic => 1.0,
    };

    // Method 1: Image sum over R^2 cover translates `(n_w, k_l)` via K_0(m * d) / (2*pi)
    let mut bessel_sum = 0.0_f64;
    for k in -12i32..=12i32 {
        let is_odd = k.rem_euclid(2) == 1;
        let use_mob_flip = (kind == SurfaceKind::Mobius) && is_odd;
        let y_s_base = if use_mob_flip { width - y[0] } else { y[0] };
        let k_sign = if use_mob_flip { eta } else { 1.0 };
        let y_t = y[1] + (k as f64) * length;

        for m_w in -10i32..=10i32 {
            // Two wall reflections inside period 2W: +y_s_base + 2 m W (sign +1) and -y_s_base + 2 m W (sign bc_sign)
            let s_plus = y_s_base + (2 * m_w) as f64 * width;
            let d_plus = ((x[0] - s_plus).powi(2) + (x[1] - y_t).powi(2)).sqrt();
            if mass * d_plus < 38.0 && d_plus > 1e-12 {
                bessel_sum += k_sign * bessel_k0(mass * d_plus)? / (2.0 * PI);
            }

            let s_refl = -y_s_base + (2 * m_w) as f64 * width;
            let d_refl = ((x[0] - s_refl).powi(2) + (x[1] - y_t).powi(2)).sqrt();
            if mass * d_refl < 38.0 && d_refl > 1e-12 {
                bessel_sum += k_sign * bc_sign * bessel_k0(mass * d_refl)? / (2.0 * PI);
            }
        }
    }

    // Method 2: Schwinger heat-kernel image integral:
    // int_0^inf dt e^{-m^2 t} / (4 * pi * t) * sum_images sgn * exp(-d_img^2 / (4 t))
    // Use logarithmic t = exp(u) quadrature over u in [-16, ln(40 / m^2)]
    let u_lo = -16.0_f64;
    let u_hi = (40.0 / (mass * mass)).ln().max(2.0);
    let panels = 160usize;
    let du = (u_hi - u_lo) / (panels as f64);
    let m2 = mass * mass;

    let mut schwinger_sum = 0.0_f64;
    for p in 0..panels {
        let u = u_lo + ((p as f64) + 0.5) * du;
        let t = u.exp();
        let pre = (-m2 * t).exp() / (4.0 * PI); // note dt/t = du cancels t in 1/(4*pi*t)!!
        let mut ker_t = 0.0_f64;

        for k in -12i32..=12i32 {
            let is_odd = k.rem_euclid(2) == 1;
            let use_mob_flip = (kind == SurfaceKind::Mobius) && is_odd;
            let y_s_base = if use_mob_flip { width - y[0] } else { y[0] };
            let k_sign = if use_mob_flip { eta } else { 1.0 };
            let y_t = y[1] + (k as f64) * length;

            for m_w in -10i32..=10i32 {
                let s_plus = y_s_base + (2 * m_w) as f64 * width;
                let d2p = (x[0] - s_plus).powi(2) + (x[1] - y_t).powi(2);
                if d2p / (4.0 * t) < 60.0 {
                    ker_t += k_sign * (-d2p / (4.0 * t)).exp();
                }

                let s_refl = -y_s_base + (2 * m_w) as f64 * width;
                let d2r = (x[0] - s_refl).powi(2) + (x[1] - y_t).powi(2);
                if d2r / (4.0 * t) < 60.0 {
                    ker_t += k_sign * bc_sign * (-d2r / (4.0 * t)).exp();
                }
            }
        }
        schwinger_sum += pre * ker_t * du;
    }

    let rel_diff = (bessel_sum - schwinger_sum).abs() / schwinger_sum.abs().max(1e-12);
    Ok(BesselImageGreensReport {
        kind,
        mass,
        green_schwinger_heat_integral: schwinger_sum,
        green_bessel_k0_image_sum: bessel_sum,
        rel_diff,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bessel_k0_image_sum_matches_schwinger_proper_time_heat_integral_on_mobius() {
        let rep = compare_bessel_images_vs_schwinger(
            SurfaceKind::Mobius,
            1.0,
            2.5,
            BoundaryCondition::Dirichlet,
            TwistSector::Twisted,
            1.5,
            [0.35, 0.7],
            [0.65, 1.5],
        )
        .unwrap();
        assert!(
            rep.rel_diff < 1e-6,
            "Bessel K0 vs Schwinger integral rel_diff = {}",
            rep.rel_diff
        );
    }
}
