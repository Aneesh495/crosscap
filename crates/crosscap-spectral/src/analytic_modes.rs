//! Independent separation-of-variables analytic spectrum for flat quotient strips
//! (Mobius, Annulus, DoubleCover, KleinBottle) across Dirichlet, Neumann, and Periodic BCs
//! and untwisted/twisted parity sectors.

use std::collections::BTreeMap;
use std::f64::consts::PI;
use crosscap_types::{
    BoundaryCondition, CrosscapError, DdReal, Result, SurfaceKind, TwistSector,
};
use serde::{Deserialize, Serialize};

/// Exact separation-of-variables transverse basis family.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ModeFamily {
    NeumannCosine,
    DirichletSine,
    PeriodicCosine,
    PeriodicSine,
}

/// One analytic eigenmode family (or degenerate pair +/-r) on the flat quotient.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AnalyticMode {
    pub n: usize,
    pub r_abs: usize,
    pub family: ModeFamily,
    /// Exact integer numerator p_n such that k_sigma^2 = p_n * (pi / W)^2.
    pub transverse_coeff_num: u64,
    /// Exact integer numerator p_r such that k_tau^2 = p_r * (pi / L)^2.
    pub longitudinal_coeff_num: u64,
    /// Multiplicity in the real scalar Hilbert space (1 for r=0, 2 for r>0).
    pub real_multiplicity: usize,
    /// Eigenvalue in f64.
    pub eigenvalue: f64,
    /// Eigenvalue in 106-bit DdReal (hi, lo).
    pub eigenvalue_dd: (f64, f64),
    /// Reflection sign under sigma -> W - sigma.
    pub reflection_parity: i32,
}

impl AnalyticMode {
    /// Evaluate a normalized real spatial mode at (sigma, tau) (branch_sin = false -> cos, true -> sin).
    pub fn eval_at(
        &self,
        sigma: f64,
        tau: f64,
        width: f64,
        length: f64,
        branch_sin: bool,
    ) -> f64 {
        let trans = match self.family {
            ModeFamily::NeumannCosine => ((self.n as f64) * PI * sigma / width).cos(),
            ModeFamily::DirichletSine => ((self.n as f64) * PI * sigma / width).sin(),
            ModeFamily::PeriodicCosine => (2.0 * (self.n as f64) * PI * sigma / width).cos(),
            ModeFamily::PeriodicSine => (2.0 * (self.n as f64) * PI * sigma / width).sin(),
        };
        let k_tau = (self.longitudinal_coeff_num as f64).sqrt() * PI / length;
        let long = if self.longitudinal_coeff_num == 0 {
            1.0
        } else if branch_sin {
            (k_tau * tau).sin()
        } else {
            (k_tau * tau).cos()
        };
        trans * long
    }
}

/// Query parameters for analytic mode enumeration.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SpectralQuery {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub boundary_condition: BoundaryCondition,
    pub twist_sector: TwistSector,
}

impl SpectralQuery {
    pub fn validate(self) -> Result<()> {
        if !self.width.is_finite() || self.width <= 0.0 || !self.length.is_finite() || self.length <= 0.0 {
            return Err(CrosscapError::InvalidParameter {
                name: "dimensions".into(),
                reason: "width and length must be finite and positive".into(),
            });
        }
        if self.kind == SurfaceKind::KleinBottle && self.boundary_condition != BoundaryCondition::Periodic {
            return Err(CrosscapError::InvalidParameter {
                name: "boundary_condition".into(),
                reason: "KleinBottle requires Periodic boundary condition".into(),
            });
        }
        if self.kind != SurfaceKind::KleinBottle && self.boundary_condition == BoundaryCondition::Periodic {
            return Err(CrosscapError::InvalidParameter {
                name: "boundary_condition".into(),
                reason: "Periodic BC only valid on KleinBottle".into(),
            });
        }
        Ok(())
    }
}

/// Enumerate all analytic modes up to eigenvalue cutoff `lambda_max`, sorted by eigenvalue,
/// and return both individual mode-family entries and expanded flat eigenvalues (with multiplicity).
pub fn enumerate_analytic_modes(
    query: SpectralQuery,
    lambda_max: f64,
) -> Result<(Vec<AnalyticMode>, Vec<f64>)> {
    query.validate()?;
    if !lambda_max.is_finite() || lambda_max < 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "lambda_max".into(),
            reason: "must be finite and non-negative".into(),
        });
    }

    let w_dd = DdReal::from_f64(query.width);
    let l_dd = DdReal::from_f64(query.length);
    let pi_sq_w2 = (DdReal::PI / w_dd) * (DdReal::PI / w_dd);
    let pi_sq_l2 = (DdReal::PI / l_dd) * (DdReal::PI / l_dd);

    let max_n = ((lambda_max.sqrt() * query.width / PI).ceil() as usize) + 2;
    let max_r = ((lambda_max.sqrt() * query.length / PI).ceil() as usize) + 2;
    let eta = query.twist_sector.sign_i32();

    let mut modes = Vec::new();

    match query.kind {
        SurfaceKind::Mobius => {
            let (n_start, family, base_shift) = match query.boundary_condition {
                BoundaryCondition::Neumann => (0usize, ModeFamily::NeumannCosine, 0usize),
                BoundaryCondition::Dirichlet => (1usize, ModeFamily::DirichletSine, 1usize),
                BoundaryCondition::Periodic => unreachable!(),
            };
            for n in n_start..=max_n {
                let refl_parity = if (n + base_shift) % 2 == 0 { 1 } else { -1 };
                for r in 0..=max_r {
                    let tau_parity = if r % 2 == 0 { 1 } else { -1 };
                    if refl_parity * tau_parity != eta {
                        continue;
                    }
                    let pn = (n as u64) * (n as u64);
                    let pr = (r as u64) * (r as u64);
                    let lam_dd =
                        DdReal::from_f64(pn as f64) * pi_sq_w2 + DdReal::from_f64(pr as f64) * pi_sq_l2;
                    if lam_dd.to_f64() > lambda_max + 1e-12 {
                        break;
                    }
                    let mult = if r == 0 { 1 } else { 2 };
                    modes.push(AnalyticMode {
                        n,
                        r_abs: r,
                        family,
                        transverse_coeff_num: pn,
                        longitudinal_coeff_num: pr,
                        real_multiplicity: mult,
                        eigenvalue: lam_dd.to_f64(),
                        eigenvalue_dd: (lam_dd.hi, lam_dd.lo),
                        reflection_parity: refl_parity,
                    });
                }
            }
        }
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => {
            let (n_start, family, base_shift) = match query.boundary_condition {
                BoundaryCondition::Neumann => (0usize, ModeFamily::NeumannCosine, 0usize),
                BoundaryCondition::Dirichlet => (1usize, ModeFamily::DirichletSine, 1usize),
                BoundaryCondition::Periodic => unreachable!(),
            };
            // On DoubleCover, effective longitudinal length is 2L and sector is untwisted.
            let (l_eff_dd, antiperiodic) = if query.kind == SurfaceKind::DoubleCover {
                (DdReal::TWO * l_dd, false)
            } else {
                (l_dd, eta < 0)
            };
            let pi_sq_leff2 = (DdReal::PI / l_eff_dd) * (DdReal::PI / l_eff_dd);
            let max_m = ((lambda_max.sqrt() * l_eff_dd.to_f64() / (2.0 * PI)).ceil() as usize) + 2;

            for n in n_start..=max_n {
                let refl_parity = if (n + base_shift) % 2 == 0 { 1 } else { -1 };
                for m in 0..=max_m {
                    // k_tau = 2*m * pi / L_eff (periodic) or (2*m + 1) * pi / L_eff (antiperiodic)
                    let r_int = if antiperiodic { 2 * m + 1 } else { 2 * m };
                    let pn = (n as u64) * (n as u64);
                    let pr = (r_int as u64) * (r_int as u64);
                    let lam_dd =
                        DdReal::from_f64(pn as f64) * pi_sq_w2 + DdReal::from_f64(pr as f64) * pi_sq_leff2;
                    if lam_dd.to_f64() > lambda_max + 1e-12 {
                        break;
                    }
                    let mult = if r_int == 0 { 1 } else { 2 };
                    modes.push(AnalyticMode {
                        n,
                        r_abs: r_int,
                        family,
                        transverse_coeff_num: pn,
                        longitudinal_coeff_num: pr,
                        real_multiplicity: mult,
                        eigenvalue: lam_dd.to_f64(),
                        eigenvalue_dd: (lam_dd.hi, lam_dd.lo),
                        reflection_parity: refl_parity,
                    });
                }
            }
        }
        SurfaceKind::KleinBottle => {
            for n in 0..=max_n {
                let families: &[(ModeFamily, i32)] = if n == 0 {
                    &[(ModeFamily::PeriodicCosine, 1)]
                } else {
                    &[
                        (ModeFamily::PeriodicCosine, 1),
                        (ModeFamily::PeriodicSine, -1),
                    ]
                };
                for &(family, refl_parity) in families {
                    for r in 0..=max_r {
                        let tau_parity = if r % 2 == 0 { 1 } else { -1 };
                        if refl_parity * tau_parity != eta {
                            continue;
                        }
                        let pn = (2 * n as u64) * (2 * n as u64);
                        let pr = (r as u64) * (r as u64);
                        let lam_dd = DdReal::from_f64(pn as f64) * pi_sq_w2
                            + DdReal::from_f64(pr as f64) * pi_sq_l2;
                        if lam_dd.to_f64() > lambda_max + 1e-12 {
                            break;
                        }
                        let mult = if r == 0 { 1 } else { 2 };
                        modes.push(AnalyticMode {
                            n,
                            r_abs: r,
                            family,
                            transverse_coeff_num: pn,
                            longitudinal_coeff_num: pr,
                            real_multiplicity: mult,
                            eigenvalue: lam_dd.to_f64(),
                            eigenvalue_dd: (lam_dd.hi, lam_dd.lo),
                            reflection_parity: refl_parity,
                        });
                    }
                }
            }
        }
    }

    modes.sort_by(|a, b| a.eigenvalue.total_cmp(&b.eigenvalue));
    let mut expanded = Vec::new();
    for m in &modes {
        for _ in 0..m.real_multiplicity {
            expanded.push(m.eigenvalue);
        }
    }
    Ok((modes, expanded))
}

/// Group exact rational frequency degeneracies when W^2 / L^2 allows accidental collisions.
pub fn exact_degeneracy_histogram(
    modes: &[AnalyticMode],
    width: f64,
    length: f64,
) -> BTreeMap<u64, usize> {
    let mut hist: BTreeMap<u64, usize> = BTreeMap::new();
    let inv_w2 = 1.0 / (width * width);
    let inv_l2 = 1.0 / (length * length);
    for m in modes {
        let freq_key =
            (((m.transverse_coeff_num as f64) * inv_w2 + (m.longitudinal_coeff_num as f64) * inv_l2)
                * 1e9)
                .round() as u64;
        *hist.entry(freq_key).or_insert(0) += m.real_multiplicity;
    }
    hist
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_mode_sum_equals_half_sum_of_untwisted_and_twisted_on_double_cover() {
        let w = 1.0;
        let l = 2.3;
        let cutoff = 120.0;
        for bc in [BoundaryCondition::Dirichlet, BoundaryCondition::Neumann] {
            let (_, e_plus) = enumerate_analytic_modes(
                SpectralQuery {
                    kind: SurfaceKind::Mobius,
                    width: w,
                    length: l,
                    boundary_condition: bc,
                    twist_sector: TwistSector::Untwisted,
                },
                cutoff,
            )
            .unwrap();
            let (_, e_minus) = enumerate_analytic_modes(
                SpectralQuery {
                    kind: SurfaceKind::Mobius,
                    width: w,
                    length: l,
                    boundary_condition: bc,
                    twist_sector: TwistSector::Twisted,
                },
                cutoff,
            )
            .unwrap();
            let (_, mut e_cov) = enumerate_analytic_modes(
                SpectralQuery {
                    kind: SurfaceKind::DoubleCover,
                    width: w,
                    length: l,
                    boundary_condition: bc,
                    twist_sector: TwistSector::Untwisted,
                },
                cutoff,
            )
            .unwrap();

            let mut union = e_plus;
            union.extend(e_minus);
            union.sort_by(|a, b| a.total_cmp(b));
            e_cov.sort_by(|a, b| a.total_cmp(b));

            assert_eq!(union.len(), e_cov.len());
            for (a, b) in union.iter().zip(e_cov.iter()) {
                assert!((a - b).abs() < 1e-12);
            }
        }
    }
}
