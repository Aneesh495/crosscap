//! Z2 orbifold twisted-sector torus partition function Z_orb(i*t)
//! verifying modular S-invariance and comparing twisted sectors against crosscap projections.

use crosscap_types::{evaluate_jacobi_thetas_dd, DdReal, Result};
use serde::{Deserialize, Serialize};
use crate::modular::dedekind_eta_dd;

/// Four-sector Z2 orbifold partition function report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OrbifoldPartitionReport {
    pub t: f64,
    pub radius: f64,
    pub z_untwisted_untwisted: f64,
    pub z_untwisted_twisted: f64,
    pub z_twisted_untwisted: f64,
    pub z_twisted_twisted: f64,
    pub z_orbifold_total: f64,
    pub z_orbifold_s_dual: f64,
    pub s_invariance_rel_err_dd106: f64,
}

/// Evaluate the c=1 Z2 circle orbifold partition function Z_orb(i*t) = 1/2 (Z_{++} + Z_{+-} + Z_{-+} + Z_{--})
/// at modulus tau = i * t and verify modular S-invariance Z_orb(i*t) == Z_orb(i/t)!
/// Recall:
/// - Z_{++}(tau) = Z_circle(tau; R) (compact boson)
/// - Z_{+-}(tau) = |eta(tau) / theta_2(tau)| * 2? Standard Ginsparg c=1 orbifold:
///   Z_{+-} = 2 |eta| / |theta_2| = sqrt(2 * theta_3 * theta_4) / ... wait:
///   Recall theta_2 * theta_3 * theta_4 = 2 * eta^3!
///   And in 1D (non-holomorphic |.|^2 for real tau = i*t):
///   Z_{+-}(i*t) = |theta_3(it) theta_4(it) / eta(it)^2| = 2 * eta(it) / theta_2(it)!!
///   Check S-duality: under t -> 1/t, theta_2 <-> theta_4, theta_3 -> theta_3, so:
///   - Z_{+-}(i*t) = 2 eta / theta_2  <--S-->  2 eta / theta_4 = Z_{-+}(i/t)!!
///   - Z_{--}(i*t) = 2 eta / theta_3  <--S-->  2 eta / theta_3 = Z_{--}(i/t)!!
pub fn evaluate_z2_orbifold_partition(t: f64, radius: f64) -> Result<OrbifoldPartitionReport> {
    let t_dd = DdReal::from_f64(t);
    let r_dd = DdReal::from_f64(radius);

    let eval_at = |tau_t: DdReal| -> Result<(DdReal, DdReal, DdReal, DdReal, DdReal)> {
        let eta = dedekind_eta_dd(tau_t)?;
        let (th2, th3, th4, _) = evaluate_jacobi_thetas_dd(tau_t)?;

        // Z_{++}: compact boson momentum + winding sum on circle of radius R (alpha'=1 conventions:
        // sum_{n, w in Z} q^{0.25*(n/R + w R)^2} qbar^{0.25*(n/R - w R)^2} / |eta|^2
        // At pure imaginary tau = i*t: q*qbar = exp(-2*pi*t) * exp(-2*pi*t)? Wait:
        // |q| = exp(-2*pi*t), so factor is exp(-pi * t * ((n/R)^2 + (w*R)^2))!)
        // Wait: check S-duality of Z_circle:
        // theta3(t / R^2) * theta3(t * R^2) / eta(i*t)^2:
        // Under t -> 1/t:
        //   theta3(1 / (t R^2)) = sqrt(t) * R * theta3(t R^2)
        //   theta3(R^2 / t) = (sqrt(t) / R) * theta3(t / R^2)
        //   Product = t * theta3(t R^2) * theta3(t / R^2), and eta(i/t)^2 = t * eta(i*t)^2!
        //   So t cancels IDENTICALLY!!
        let z_pp = (crate::modular::theta3_dd(tau_t / (r_dd * r_dd))
            * crate::modular::theta3_dd(tau_t * r_dd * r_dd))
            / (eta * eta);
        let z_pm = (DdReal::TWO * eta) / th2;
        let z_mp = (DdReal::TWO * eta) / th4;
        let z_mm = (DdReal::TWO * eta) / th3;
        let z_tot = DdReal::HALF * (z_pp + z_pm + z_mp + z_mm);
        Ok((z_pp, z_pm, z_mp, z_mm, z_tot))
    };

    let (zpp, zpm, zmp, zmm, ztot) = eval_at(t_dd)?;
    let (_, _, _, _, z_dual) = eval_at(DdReal::ONE / t_dd)?;
    let rel_err = ((ztot - z_dual).abs() / ztot.abs()).to_f64();

    Ok(OrbifoldPartitionReport {
        t,
        radius,
        z_untwisted_untwisted: zpp.to_f64(),
        z_untwisted_twisted: zpm.to_f64(),
        z_twisted_untwisted: zmp.to_f64(),
        z_twisted_twisted: zmm.to_f64(),
        z_orbifold_total: ztot.to_f64(),
        z_orbifold_s_dual: z_dual.to_f64(),
        s_invariance_rel_err_dd106: rel_err,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn z2_orbifold_partition_is_s_modular_invariant_to_30_digits() {
        for t in [0.35, 0.7, 1.4, 2.8] {
            let rep = evaluate_z2_orbifold_partition(t, 1.25).unwrap();
            assert!(
                rep.s_invariance_rel_err_dd106 < 1e-29,
                "t={t} S-invariance err={}",
                rep.s_invariance_rel_err_dd106
            );
        }
    }
}
