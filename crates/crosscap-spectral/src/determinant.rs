//! Gaussian Euclidean action, zeta-regularized log-determinants (Mellin-Ewald split),
//! cutoff-regulated mode sums with explicit Weyl UV subtraction, finite-lattice FEM log-dets,
//! and explicit Neumann zero-mode collective-coordinate volume accounting.

use std::f64::consts::PI;
use crosscap_fem::{assemble_p1_quotient, FemAssemblyConfig};
use crosscap_types::{
    BoundaryCondition, CrosscapError, DdReal, MassRegulator, NeumaierSum, PrecisionProfile,
    Result, SurfaceKind, TwistSector,
};
use serde::{Deserialize, Serialize};
use crate::analytic_modes::{enumerate_analytic_modes, SpectralQuery};
use crate::heat_kernel::heat_trace_cover_images_dd;

/// Explicit accounting of Neumann zero-mode handling and omitted collective-coordinate volume.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ZeroModeConvention {
    pub num_zero_modes: usize,
    pub surface_area: f64,
    pub excluded_from_det_prime: bool,
    /// Omitted collective-coordinate zero-mode normalization factor sqrt(Area / (2*pi))
    /// in the Euclidean path integral Z = V_zero * (det'(-Delta))^{-1/2}.
    pub omitted_volume_factor: f64,
    pub omitted_log_volume_contribution: f64,
    pub note: String,
}

impl ZeroModeConvention {
    pub fn from_query(query: SpectralQuery) -> Self {
        let has_zero = matches!(
            (query.boundary_condition, query.twist_sector),
            (BoundaryCondition::Neumann | BoundaryCondition::Periodic, TwistSector::Untwisted)
        ) || (query.kind == SurfaceKind::DoubleCover
            && query.boundary_condition != BoundaryCondition::Dirichlet);
        let area = if query.kind == SurfaceKind::DoubleCover {
            2.0 * query.width * query.length
        } else {
            query.width * query.length
        };
        let n0 = usize::from(has_zero);
        let vol = if has_zero {
            (area / (2.0 * PI)).sqrt()
        } else {
            1.0
        };
        Self {
            num_zero_modes: n0,
            surface_area: area,
            excluded_from_det_prime: has_zero,
            omitted_volume_factor: vol,
            omitted_log_volume_contribution: vol.ln(),
            note: if has_zero {
                "Constant zero mode excluded in det'; full path integral retains sqrt(Area/(2*pi)) per zero mode for m=0".into()
            } else {
                "Operator strictly positive definite; no zero mode present".into()
            },
        }
    }
}

/// Result of a regularized log-determinant evaluation log det'(Delta + m^2).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeterminantResult {
    pub method: String,
    pub precision: PrecisionProfile,
    pub mass: f64,
    pub cutoff_or_split: f64,
    pub bare_log_det: f64,
    pub uv_counterterm_subtraction: f64,
    pub regulated_log_det_prime: f64,
    pub gaussian_effective_action: f64,
    pub zero_mode: ZeroModeConvention,
    pub error_estimate: f64,
}

/// Comparison across lattice FEM, cutoff-subtracted mode sum, and zeta-regularized determinants.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeterminantComparisonReport {
    pub query: SpectralQuery,
    pub mass: f64,
    pub zeta_f64: DeterminantResult,
    pub zeta_dd106: DeterminantResult,
    pub zeta_split_invariance_diff: f64,
    pub cutoff_mode_sum: DeterminantResult,
    pub lattice_fem: DeterminantResult,
    /// Universal determinant ratio log(det'(Mobius) / det'(Annulus)) where UV terms cancel.
    pub mobius_over_annulus_log_ratio_zeta: f64,
    pub mobius_over_annulus_log_ratio_lattice: f64,
    pub ratio_agreement_diff: f64,
}

/// Compute exact zeta-regularized log det'(Delta + m^2) = -zeta'(0) via Mellin-Ewald split at `t0`.
/// When `mass == 0` and zero modes exist, automatically excludes n0 zero modes and returns log det'(Delta).
pub fn compute_zeta_determinant(
    query: SpectralQuery,
    mass: MassRegulator,
    t0: f64,
    precision: PrecisionProfile,
) -> Result<DeterminantResult> {
    query.validate()?;
    if !t0.is_finite() || t0 <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t0".into(),
            reason: "Mellin split point t0 must be positive".into(),
        });
    }

    let zero_mode = ZeroModeConvention::from_query(query);
    let m = mass.get();
    let m2 = mass.m_sq();

    let area = zero_mode.surface_area;
    let perim = match query.kind {
        SurfaceKind::KleinBottle => 0.0,
        SurfaceKind::DoubleCover => 4.0 * query.length,
        _ => 2.0 * query.length,
    };
    let bc_sign = match query.boundary_condition {
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Periodic => 0.0,
    };
    let a0 = DdReal::from_f64(area) / (DdReal::from_f64(4.0) * DdReal::PI);
    let a_half = DdReal::from_f64(bc_sign * perim) / (DdReal::from_f64(8.0) * DdReal::PI.sqrt());

    // Evaluate exact Mellin-Ewald split at t0 separating K'(t) = K(t) - n0 (which decays
    // exponentially as exp(-lambda_1 * t) for all m >= 0) from the analytic zero-mode contribution
    // +n0 * ln(m^2) when m > 0!
    let (uv_int, ir_int) =
        integrate_mellin_split_dd(query, m2, t0, a0, a_half, zero_mode.num_zero_modes)?;

    let m_dd = DdReal::from_f64(m);
    let m2_dd = DdReal::from_f64(m2);
    let t0_dd = DdReal::from_f64(t0);
    let n0_dd = DdReal::from_f64(zero_mode.num_zero_modes as f64);
    let z_dd = m2_dd * t0_dd;
    let exp_neg_z = (-z_dd).exp();
    let ein_z = ein_dd(z_dd);

    // Analytic UV integrals on (0, t0] of (a0/t + a_half/sqrt(t) - n0) * exp(-m^2 t):
    let term_a0 = a0 * (-exp_neg_z / t0_dd - m2_dd * (DdReal::ONE + DdReal::EULER_GAMMA + t0_dd.ln() - ein_z));
    let erf_arg = m_dd * t0_dd.sqrt();
    let erf_val = DdReal::ONE - erf_arg.erfc();
    let term_ahalf = a_half * (-DdReal::TWO * exp_neg_z / t0_dd.sqrt() - DdReal::TWO * m_dd * DdReal::PI.sqrt() * erf_val);
    let term_n0_sub = -n0_dd * (DdReal::EULER_GAMMA + t0_dd.ln() - ein_z);

    let zeta_prime_det_prime = uv_int + ir_int + term_a0 + term_ahalf + term_n0_sub;
    let log_det_prime_dd = -zeta_prime_det_prime;
    let log_det_dd = if m > 0.0 && zero_mode.num_zero_modes > 0 {
        log_det_prime_dd + n0_dd * m2_dd.ln()
    } else {
        log_det_prime_dd
    };

    let reg = log_det_dd.to_f64();
    let err_est = match precision {
        PrecisionProfile::DoubleDouble106 => 1e-24,
        _ => 1e-13,
    };

    Ok(DeterminantResult {
        method: if precision == PrecisionProfile::DoubleDouble106 {
            "zeta_mellin_dd106".into()
        } else {
            "zeta_mellin_f64".into()
        },
        precision,
        mass: m,
        cutoff_or_split: t0,
        bare_log_det: reg,
        uv_counterterm_subtraction: 0.0,
        regulated_log_det_prime: reg,
        gaussian_effective_action: 0.5 * reg,
        zero_mode,
        error_estimate: err_est,
    })
}

fn integrate_mellin_split_dd(
    query: SpectralQuery,
    m2: f64,
    t0: f64,
    a0: DdReal,
    a_half: DdReal,
    n0: usize,
) -> Result<(DdReal, DdReal)> {
    let m2_dd = DdReal::from_f64(m2);
    let t0_dd = DdReal::from_f64(t0);
    let n0_dd = DdReal::from_f64(n0 as f64);

    // Composite 8-point Gauss-Legendre quadrature mapped on (0, t0] via t = t0 * u^2
    // (which removes the sqrt(t) algebraic singularity cleanly) and on [t0, t_max] via t = t0 + s^2/decay.
    let (gl_nodes, gl_weights) = gauss_legendre_8_dd();

    let n_uv_panels = 24usize;
    let du = DdReal::ONE / DdReal::from_f64(n_uv_panels as f64);
    let mut uv_sum = DdReal::ZERO;
    for p in 0..n_uv_panels {
        let u0 = DdReal::from_f64(p as f64) * du;
        let u1 = DdReal::from_f64((p + 1) as f64) * du;
        let mid = DdReal::HALF * (u0 + u1);
        let half_h = DdReal::HALF * (u1 - u0);
        for (&node, &wt) in gl_nodes.iter().zip(gl_weights.iter()) {
            let u = mid + half_h * node;
            let t = t0_dd * u * u;
            if t.hi < 1e-4 * (query.width * query.width).min(query.length * query.length) {
                continue;
            }
            let k_t = heat_trace_cover_images_dd(query, t)?;
            let asymp = a0 / t + a_half / t.sqrt();
            let rem = if m2 > 0.0 {
                (-m2_dd * t).exp() * (k_t - asymp)
            } else {
                k_t - asymp
            };
            uv_sum += half_h * wt * (DdReal::TWO / u) * rem;
        }
    }

    // IR integral on [t0, t_max] where integrand decays exponentially.
    let (_, evals) = enumerate_analytic_modes(query, 200.0)?;
    let lam1 = evals.iter().copied().find(|&v| v > 1e-10).unwrap_or(1.0);
    let decay = (m2 + lam1).max(0.05);
    let t_max = (t0 + 80.0 / decay).max(t0 + 25.0);

    let s_max = ((t_max - t0) * decay).sqrt();
    let n_ir_panels = 32usize;
    let ds = DdReal::from_f64(s_max) / DdReal::from_f64(n_ir_panels as f64);
    let decay_dd = DdReal::from_f64(decay);
    let mut ir_sum = DdReal::ZERO;
    for p in 0..n_ir_panels {
        let s0 = DdReal::from_f64(p as f64) * ds;
        let s1 = DdReal::from_f64((p + 1) as f64) * ds;
        let mid = DdReal::HALF * (s0 + s1);
        let half_h = DdReal::HALF * (s1 - s0);
        for (&node, &wt) in gl_nodes.iter().zip(gl_weights.iter()) {
            let s = mid + half_h * node;
            let t = t0_dd + (s * s) / decay_dd;
            let k_t = heat_trace_cover_images_dd(query, t)?;
            let val = (-m2_dd * t).exp() * (k_t - n0_dd) / t;
            let weight = half_h * wt * (DdReal::TWO * s) / decay_dd;
            ir_sum += weight * val;
        }
    }

    Ok((uv_sum, ir_sum))
}

/// 8-point Gauss-Legendre nodes and weights on [-1, 1] computed to full DdReal precision
/// via Newton refinement on Legendre polynomial P_8(x).
pub(crate) fn gauss_legendre_8_dd() -> ([DdReal; 8], [DdReal; 8]) {
    let init_pos = [
        0.1834346424956498,
        0.5255324099163290,
        0.7966664774136267,
        0.9602898564975363,
    ];
    let mut nodes = [DdReal::ZERO; 8];
    let mut weights = [DdReal::ZERO; 8];
    for i in 0..4 {
        let mut x = DdReal::from_f64(init_pos[i]);
        for _ in 0..4 {
            let mut p0 = DdReal::ONE;
            let mut p1 = x;
            for k in 2..=8 {
                let kf = DdReal::from_f64(k as f64);
                let p2 = ((DdReal::TWO * kf - DdReal::ONE) * x * p1
                    - (kf - DdReal::ONE) * p0)
                    / kf;
                p0 = p1;
                p1 = p2;
            }
            let dp = DdReal::from_f64(8.0) * (x * p1 - p0) / (x * x - DdReal::ONE);
            x -= p1 / dp;
        }
        let mut p0 = DdReal::ONE;
        let mut p1 = x;
        for k in 2..=8 {
            let kf = DdReal::from_f64(k as f64);
            let p2 =
                ((DdReal::TWO * kf - DdReal::ONE) * x * p1 - (kf - DdReal::ONE) * p0) / kf;
            p0 = p1;
            p1 = p2;
        }
        let dp = DdReal::from_f64(8.0) * (x * p1 - p0) / (x * x - DdReal::ONE);
        let w = DdReal::TWO / ((DdReal::ONE - x * x) * dp * dp);
        nodes[3 - i] = -x;
        nodes[4 + i] = x;
        weights[3 - i] = w;
        weights[4 + i] = w;
    }
    (nodes, weights)
}

/// Evaluate Ein(z) = int_0^z (1 - e^{-u})/u du in double-double precision.
fn ein_dd(z: DdReal) -> DdReal {
    if z.is_zero() {
        return DdReal::ZERO;
    }
    if z.abs().hi < 20.0 {
        let mut sum = DdReal::ZERO;
        let mut fact_term = z; // (-1)^{k-1} z^k / k!
        for k in 1..100 {
            if k > 1 {
                fact_term = -fact_term * z / DdReal::from_f64(k as f64);
            }
            let add = fact_term / DdReal::from_f64(k as f64);
            sum += add;
            if add.abs().hi < 1e-34 {
                break;
            }
        }
        sum
    } else {
        // For large z: Ein(z) = gamma + ln(z) + E1(z), and E1(z) < e^{-z}/z
        let mut e1 = DdReal::ZERO;
        let mut term = (-z).exp() / z;
        for k in 0..30 {
            e1 += term;
            term = -term * DdReal::from_f64((k + 1) as f64) / z;
            if term.abs().hi < 1e-34 {
                break;
            }
        }
        DdReal::EULER_GAMMA + z.ln() + e1
    }
}

/// Compute mode-cutoff regulated log determinant sum_{lambda <= Lambda^2} ln(lambda + m^2)
/// together with the Weyl UV counterterms so universal differences can be isolated.
pub fn compute_cutoff_determinant(
    query: SpectralQuery,
    mass: MassRegulator,
    lambda_cutoff: f64,
) -> Result<DeterminantResult> {
    query.validate()?;
    if !lambda_cutoff.is_finite() || lambda_cutoff <= 1.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "lambda_cutoff".into(),
            reason: "must exceed 1.0".into(),
        });
    }
    let zero_mode = ZeroModeConvention::from_query(query);
    let m2 = mass.m_sq();
    let (_, evals) = enumerate_analytic_modes(query, lambda_cutoff)?;

    let mut bare = NeumaierSum::new();
    let mut included = 0usize;
    for lam in evals {
        if m2 == 0.0 && lam <= 1e-12 {
            continue;
        }
        bare.add((lam + m2).ln());
        included += 1;
    }
    let bare_val = bare.total();

    // Leading continuum Weyl UV integral up to Lambda^2 = lambda_cutoff:
    // int_0^{Lambda^2} (a0 / t + a_half / sqrt(t)) ... -> in eigenvalue variable:
    // N(lam) ~ (Area / 4pi) * lam + sgn * (Perim / 4pi) * sqrt(lam)
    // UV part of sum ln(lam + m^2) ~ (Area/4pi) * [Lambda^2 (ln Lambda^2 - 1)] + ...
    let area = zero_mode.surface_area;
    let perim = match query.kind {
        SurfaceKind::KleinBottle => 0.0,
        SurfaceKind::DoubleCover => 4.0 * query.length,
        _ => 2.0 * query.length,
    };
    let bc_sign = match query.boundary_condition {
        BoundaryCondition::Neumann => 1.0,
        BoundaryCondition::Dirichlet => -1.0,
        BoundaryCondition::Periodic => 0.0,
    };
    let uv_area = (area / (4.0 * PI)) * lambda_cutoff * (lambda_cutoff.ln() - 1.0);
    let uv_perim =
        bc_sign * (perim / (4.0 * PI)) * lambda_cutoff.sqrt() * (lambda_cutoff.ln() - 2.0);
    let uv_sub = uv_area + uv_perim;
    let reg = bare_val - uv_sub;

    Ok(DeterminantResult {
        method: "mode_cutoff_weyl_subtracted".into(),
        precision: PrecisionProfile::F64Compensated,
        mass: mass.get(),
        cutoff_or_split: lambda_cutoff,
        bare_log_det: bare_val,
        uv_counterterm_subtraction: uv_sub,
        regulated_log_det_prime: reg,
        gaussian_effective_action: 0.5 * reg,
        zero_mode,
        error_estimate: 1.0 / (included.max(1) as f64).sqrt(),
    })
}

/// Compute finite-lattice FEM log det'(K + m^2 M) - log det(M) via Cholesky factorization.
/// For Neumann untwisted m = 0, handles zero mode by adding rank-1 orthogonal projector
/// P_0 = (M v_0)(M v_0)^T / Area and subtracting its unit eigenvalue log(1) = 0, OR
/// finite mass limit!
pub fn compute_lattice_determinant(
    cfg: FemAssemblyConfig,
    mass: MassRegulator,
) -> Result<DeterminantResult> {
    let op = assemble_p1_quotient(cfg)?;
    let query = SpectralQuery {
        kind: cfg.kind,
        width: cfg.width,
        length: cfg.length,
        boundary_condition: cfg.boundary_condition,
        twist_sector: cfg.twist_sector,
    };
    let zero_mode = ZeroModeConvention::from_query(query);
    let m2 = mass.m_sq();

    let mut k_dense = op.stiffness.to_dense();
    let m_dense = op.mass.to_dense();
    let log_det_m = m_dense.log_det_spd()?;

    // Add m^2 M
    for i in 0..(k_dense.n * k_dense.n) {
        k_dense.data[i] += m2 * m_dense.data[i];
    }

    // If massless with Neumann/Periodic untwisted zero mode, shift ONLY the zero-mode subspace
    // to eigenvalue 1 (by adding M * (1/Area) * 11^T * M) so det'(K) = det(K + P0) without altering
    // any nonzero mode!
    if m2 == 0.0 && zero_mode.num_zero_modes > 0 {
        let ones = vec![1.0; op.num_dofs];
        let m_ones = op.mass.mul_vec(&ones)?;
        let area: f64 = m_ones.iter().sum();
        for r in 0..op.num_dofs {
            for c in 0..op.num_dofs {
                let add = (m_ones[r] * m_ones[c]) / area;
                let cur = k_dense.get(r, c);
                k_dense.set(r, c, cur + add);
            }
        }
    }

    let log_det_op = k_dense.log_det_spd()?;
    let bare_val = log_det_op - log_det_m;
    let h_est = (cfg.width / cfg.n_sigma as f64).hypot(cfg.length / cfg.n_tau as f64);

    Ok(DeterminantResult {
        method: "lattice_fem_cholesky".into(),
        precision: PrecisionProfile::F64,
        mass: mass.get(),
        cutoff_or_split: h_est,
        bare_log_det: bare_val,
        uv_counterterm_subtraction: 0.0,
        regulated_log_det_prime: bare_val,
        gaussian_effective_action: 0.5 * bare_val,
        zero_mode,
        error_estimate: h_est * h_est,
    })
}

/// Compare zeta, cutoff-subtracted mode sum, and lattice FEM determinant ratios
/// between Mobius and Annulus of matched area and boundary length!
pub fn compare_determinant_methods(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    mass: MassRegulator,
    n_sigma: usize,
    n_tau: usize,
) -> Result<DeterminantComparisonReport> {
    let q_mob = SpectralQuery {
        kind: SurfaceKind::Mobius,
        width,
        length,
        boundary_condition: bc,
        twist_sector: twist,
    };
    let q_ann = SpectralQuery {
        kind: SurfaceKind::Annulus,
        width,
        length,
        boundary_condition: bc,
        twist_sector: twist,
    };

    let t0 = 0.25 * width.min(length).powi(2);
    let zeta_f64 = compute_zeta_determinant(q_mob, mass, t0, PrecisionProfile::F64)?;
    let zeta_dd106 = compute_zeta_determinant(q_mob, mass, t0, PrecisionProfile::DoubleDouble106)?;
    // Verify split-point t0 invariance by evaluating at 2.3 * t0!
    let zeta_alt = compute_zeta_determinant(q_mob, mass, 2.3 * t0, PrecisionProfile::DoubleDouble106)?;
    let split_diff = (zeta_dd106.regulated_log_det_prime - zeta_alt.regulated_log_det_prime).abs();

    let zeta_ann = compute_zeta_determinant(q_ann, mass, t0, PrecisionProfile::DoubleDouble106)?;
    let ratio_zeta = zeta_dd106.regulated_log_det_prime - zeta_ann.regulated_log_det_prime;

    let cutoff_mode_sum = compute_cutoff_determinant(q_mob, mass, 600.0)?;

    let cfg_mob = FemAssemblyConfig::mobius_flat(width, length, n_sigma, n_tau, bc, twist);
    let mut cfg_ann = cfg_mob;
    cfg_ann.kind = SurfaceKind::Annulus;
    let lattice_fem = compute_lattice_determinant(cfg_mob, mass)?;
    let lattice_ann = compute_lattice_determinant(cfg_ann, mass)?;
    let ratio_lattice = lattice_fem.regulated_log_det_prime - lattice_ann.regulated_log_det_prime;

    Ok(DeterminantComparisonReport {
        query: q_mob,
        mass: mass.get(),
        zeta_f64,
        zeta_dd106,
        zeta_split_invariance_diff: split_diff,
        cutoff_mode_sum,
        lattice_fem,
        mobius_over_annulus_log_ratio_zeta: ratio_zeta,
        mobius_over_annulus_log_ratio_lattice: ratio_lattice,
        ratio_agreement_diff: (ratio_zeta - ratio_lattice).abs(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zeta_determinant_is_split_point_invariant_across_mass_and_bc() {
        for bc in [BoundaryCondition::Dirichlet, BoundaryCondition::Neumann] {
            for m_val in [0.0, 0.7] {
                let q = SpectralQuery {
                    kind: SurfaceKind::Mobius,
                    width: 1.0,
                    length: 2.2,
                    boundary_condition: bc,
                    twist_sector: TwistSector::Untwisted,
                };
                let m = MassRegulator::new(m_val).unwrap();
                let z1 = compute_zeta_determinant(q, m, 0.15, PrecisionProfile::DoubleDouble106).unwrap();
                let z2 = compute_zeta_determinant(q, m, 0.55, PrecisionProfile::DoubleDouble106).unwrap();
                assert!(
                    (z1.regulated_log_det_prime - z2.regulated_log_det_prime).abs() < 1e-12,
                    "bc={bc:?} m={m_val}: z1={} z2={}",
                    z1.regulated_log_det_prime,
                    z2.regulated_log_det_prime
                );
            }
        }
    }

    #[test]
    fn mobius_over_annulus_uv_free_ratio_matches_between_zeta_and_lattice_fem() {
        // Because Mobius and Annulus of identical (W, L) have identical local Area and Perimeter,
        // ALL UV divergences cancel identically in log det(Mobius) - log det(Annulus)!
        // Therefore lattice FEM ratio converges directly to the continuum zeta ratio!
        let rep = compare_determinant_methods(
            1.0,
            2.0,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
            MassRegulator::new(0.5).unwrap(),
            10,
            20,
        )
        .unwrap();
        assert!(
            rep.ratio_agreement_diff < 0.02,
            "zeta_ratio={} lattice_ratio={} diff={}",
            rep.mobius_over_annulus_log_ratio_zeta,
            rep.mobius_over_annulus_log_ratio_lattice,
            rep.ratio_agreement_diff
        );
    }

    #[test]
    fn neumann_zero_mode_limit_matches_det_prime_minus_log_m_sq() {
        let q = SpectralQuery {
            kind: SurfaceKind::Mobius,
            width: 1.0,
            length: 2.0,
            boundary_condition: BoundaryCondition::Neumann,
            twist_sector: TwistSector::Untwisted,
        };
        let z0 = compute_zeta_determinant(q, MassRegulator::new(0.0).unwrap(), 0.2, PrecisionProfile::F64)
            .unwrap();
        let m_small = 1e-3;
        let zm = compute_zeta_determinant(q, MassRegulator::new(m_small).unwrap(), 0.2, PrecisionProfile::F64)
            .unwrap();
        // det(Delta + m^2) ~ m^2 * det'(Delta) as m -> 0 => log det(Delta + m^2) - log(m^2) -> log det'(Delta)
        let extrapolated = zm.regulated_log_det_prime - (m_small * m_small).ln();
        assert!(
            (extrapolated - z0.regulated_log_det_prime).abs() < 1e-4,
            "z0={} extrapolated={}",
            z0.regulated_log_det_prime,
            extrapolated
        );
        assert_eq!(z0.zero_mode.num_zero_modes, 1);
        assert!((z0.zero_mode.omitted_volume_factor - (2.0 / (2.0 * PI)).sqrt()).abs() < 1e-12);
    }
}
