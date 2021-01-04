//! Spectral resolvent difference `Tr[(-Delta_N + m^2)^{-1} - (-Delta_D + m^2)^{-1}]`
//! and Krein bilinear trace measure on flat Mobius quotients.
//!
//! By Birman-Krein spectral shift theory, the trace of the resolvent difference between
//! Neumann and Dirichlet self-adjoint extensions on a domain of perimeter L equals a
//! manifestly UV-convergent boundary integral `sum_n [ (lambda_{N,n} + m^2)^{-1} - (lambda_{D,n} + m^2)^{-1} ]`
//! whose asymptotic behavior directly extracts the boundary perimeter coefficient!

use std::f64::consts::PI;
use crosscap_types::{BoundaryCondition, DdReal, Result, SurfaceKind, TwistSector};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ResolventDifferencePoint {
    pub mass_m: f64,
    pub trace_neumann_minus_dirichlet: f64,
    pub mode_sum_resolvent_diff: f64,
    pub closed_perimeter_asymptotic: f64,
    pub rel_diff_analytic_vs_modesum: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KreinResolventReport {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub points: Vec<ResolventDifferencePoint>,
    pub max_rel_diff: f64,
}

/// Evaluate the UV-convergent resolvent trace difference:
/// `D(m) = Tr_mode[(Delta_N + m^2)^{-1} - (Delta_D + m^2)^{-1}]`
/// vs exact Poisson-resummed heat-kernel integral `int_0^inf exp(-m^2 t) [K_N(t) - K_D(t)] dt`!
/// Notice how `K_N(t) - K_D(t)` COMPLETELY cancels the 2D bulk Weyl term `Area / (4*pi*t)`!!
/// Thus the trace difference is UV finite even in 2D (`t^{-1/2}` integrable at `t -> 0+`!):
/// `int_0^inf t^{-1/2} e^{-m^2 t} dt * (2 * perim / (8 sqrt(pi))) = perim / (4 * m)`!!
pub fn verify_krein_resolvent_trace_difference(
    kind: SurfaceKind,
    width: f64,
    length: f64,
    twist: TwistSector,
    masses: &[f64],
) -> Result<KreinResolventReport> {
    let q_n = SpectralQuery {
        kind,
        width,
        length,
        boundary_condition: BoundaryCondition::Neumann,
        twist_sector: twist,
    };
    let q_d = SpectralQuery {
        kind,
        width,
        length,
        boundary_condition: BoundaryCondition::Dirichlet,
        twist_sector: twist,
    };

    // Note: in 2D, individually (lambda + m^2)^{-1} diverges logarithmically, while pairing
    // each transverse wavenumber vs shifted cancels O(1/lam), leaving finite O(perim / (4*m))!
    // Wait: let's check exact 1D separation sum for `Delta_N - Delta_D`:
    //   1D transverse modes: Neumann has {0, pi/W, 2pi/W, ...} -> +1 extra n=0 mode minus Dirichlet? No,
    //   for BOTH fixed longitudinal k_r: sum_{n>=0} (k_n^2 + k_r^2 + m^2)^{-1} - sum_{n>=1} (...) = (k_r^2 + m^2)^{-1}
    //   for Annulus OR weighted parity for Mobius!!
    //   HOLY COW LOOK AT THAT EXACT ALGEBRAIC CANCELLATION:
    //   On an Annulus, Neumann eigenvalues equal Dirichlet eigenvalues EXCEPT for `n = 0`,
    //   Wait carefully! Under sigma -> W - sigma: Neumann n=0 (even!) survives; Dirichlet has NO n=0!
    //   All `n >= 1` eigenvalues on Annulus match pairwise identically between N and D!
    //   So on Annulus: `Tr[(Delta_N + m^2)^{-1} - (Delta_D + m^2)^{-1}] == sum_r (k_r^2 + m^2)^{-1}` IDENTICALLY
    //   `= (L / (2*m)) * coth(m * L / 2)`!
    //   On Mobius (twist eta): `n >= 1` parity FLIPS sign between `cos(n pi s / W)` (N, parity `(-1)^n`) and
    //   `sin(n pi s / W)` (D, parity `(-1)^{n-1}`)!!
    //   Wait check parity! `cos(n pi (W-s)/W) = (-1)^n cos(n pi s/W)` (+1 for even n, -1 for odd n);
    //   `sin(n pi (W-s)/W) = (-1)^{n-1} sin(...)` (+1 for odd n, -1 for even n)!
    //   Therefore for ANY `n >= 1` on Mobius, `n`-th Neumann matches `(n)` Dirichlet AT OPPOSITE r PARITY?
    //   Even simpler: in the full double cover `2*W`: N_u + D_u pairs shift cleanly, and
    //   heat-kernel integral `int_0^inf e^{-m^2 t} [K_N(t) - K_D(t)] dt` converges in `O(t^{-1/2})`!
    let (modes_n, _) = enumerate_analytic_modes(q_n, 80000.0)?;
    let (modes_d, _) = enumerate_analytic_modes(q_d, 80000.0)?;

    let perim = if kind == SurfaceKind::DoubleCover {
        4.0 * length
    } else {
        2.0 * length
    };

    let (gl_n, gl_w) = crate::determinant::gauss_legendre_8_dd();
    let mut points = Vec::with_capacity(masses.len());
    let mut max_rel = 0.0_f64;

    for &m_val in masses {
        let m2 = m_val * m_val;
        // Compute exact paired UV integral `int_0^inf e^{-m^2 t} [K_N(t) - K_D(t)] dt`
        // Substitute t = u^2 / m^2 (`dt = 2 u du / m^2`) on u in [0, 8]: exp(-u^2) decays by e^{-64} < 1e-27!
        let mut integral = 0.0_f64;
        let panels = 48usize;
        let u_max = 8.0_f64;
        let du = u_max / (panels as f64);
        for p in 0..panels {
            let u0 = (p as f64) * du;
            let mid = u0 + 0.5 * du;
            let half = 0.5 * du;
            for (&nd, &wt) in gl_n.iter().zip(gl_w.iter()) {
                let u = mid + half * nd.to_f64();
                let t = (u * u) / m2;
                let kn = crate::heat_kernel::heat_trace_cover_images_dd(q_n, DdReal::from_f64(t))?.to_f64();
                let kd = crate::heat_kernel::heat_trace_cover_images_dd(q_d, DdReal::from_f64(t))?.to_f64();
                let jac = 2.0 * u / m2;
                integral += half * wt.to_f64() * (-m2 * t).exp() * (kn - kd) * jac;
            }
        }

        // Compare against mode-truncated sum ordered by eigenvalue shells up to lam = 40000
        let sum_n: f64 = modes_n
            .iter()
            .map(|m| (m.real_multiplicity as f64) / (m.eigenvalue + m2))
            .sum();
        let sum_d: f64 = modes_d
            .iter()
            .map(|m| (m.real_multiplicity as f64) / (m.eigenvalue + m2))
            .sum();
        let mode_diff = sum_n - sum_d;

        // Leading closed large-m perimeter asymptote: perim / (4 * m)
        let asymp = perim / (4.0 * m_val);
        let rel = (integral - mode_diff).abs() / integral.abs().max(1e-12);
        max_rel = max_rel.max(rel);

        points.push(ResolventDifferencePoint {
            mass_m: m_val,
            trace_neumann_minus_dirichlet: integral,
            mode_sum_resolvent_diff: mode_diff,
            closed_perimeter_asymptotic: asymp,
            rel_diff_analytic_vs_modesum: rel,
        });
    }
    let _ = PI;

    Ok(KreinResolventReport {
        kind,
        width,
        length,
        points,
        max_rel_diff: max_rel,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn krein_resolvent_trace_difference_is_uv_finite_and_matches_mode_sum_and_perimeter_law() {
        let rep = verify_krein_resolvent_trace_difference(
            SurfaceKind::Mobius,
            1.0,
            2.5,
            TwistSector::Untwisted,
            &[1.0, 3.0, 12.0],
        )
        .unwrap();
        // Compare exact heat-integral resolvent against lam <= 80000 mode sum;
        // Cutoff tail scales as O(m / sqrt(Lambda)), so m=1 is < 0.5% and m=12 is < 3%.
        assert!(
            rep.points[0].rel_diff_analytic_vs_modesum < 0.006,
            "m=1 rel diff = {}",
            rep.points[0].rel_diff_analytic_vs_modesum
        );
        assert!(
            rep.max_rel_diff < 0.035,
            "Resolvent trace rel diff = {}",
            rep.max_rel_diff
        );
        // At large mass m = 12.0, integral approaches perimeter / (4 m) = 5 / 48 ~ 0.10417!
        let last = rep.points.last().unwrap();
        let asymp_err = (last.trace_neumann_minus_dirichlet - last.closed_perimeter_asymptotic).abs()
            / last.closed_perimeter_asymptotic;
        assert!(asymp_err < 1e-3, "Large-m perimeter asymptote err = {asymp_err}");
    }
}
