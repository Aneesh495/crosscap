//! Crosscap 2-point Green's function G_M(x, y; m) via cover method-of-images
//! cross-checked against finite-element Helmholtz solve (K + m^2 M) u = delta_y.

use std::f64::consts::PI;
use crosscap_fem::{assemble_p1_quotient, FemAssemblyConfig};
use crosscap_geometry::QuotientDomain;
use crosscap_types::{
    BoundaryCondition, CrosscapError, MassRegulator, NeumaierSum, Result, SurfaceKind, TwistSector,
};
use serde::{Deserialize, Serialize};

/// Sampled comparison between exact cover-image Green's function and discrete FEM Poisson/Helmholtz solve.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CorrelatorComparison {
    pub source_sigma: f64,
    pub source_tau: f64,
    pub mass: f64,
    pub twist_sector: TwistSector,
    pub sample_distances: Vec<f64>,
    pub green_analytic_images: Vec<f64>,
    pub green_fem_values: Vec<f64>,
    pub max_abs_diff_away_from_source: f64,
    pub mean_rel_diff_away_from_source: f64,
}

/// Evaluate the continuum flat-strip Green's function on [0, W] x R for (-Delta + m^2) G = delta
/// by transverse eigenmode expansion and exact 1D exponential kernel exp(-omega_n |dtau|) / (2*omega_n),
/// summed over cover images k in [-image_shells, image_shells] with twist eta^k!
pub fn greens_function_images(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    mass: MassRegulator,
    x: (f64, f64),
    y: (f64, f64),
    n_modes: usize,
    image_shells: i64,
) -> Result<f64> {
    if bc == BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "bc".into(),
            reason: "strip image kernel expects Dirichlet or Neumann".into(),
        });
    }
    let m2 = mass.m_sq();
    let eta = twist.sign_f64();
    let domain = QuotientDomain::mobius(width, length)?;

    let mut total = NeumaierSum::new();
    for k in -image_shells..=image_shells {
        let (xs, xt) = domain.apply_generator(x.0, x.1, k);
        let weight = if k.rem_euclid(2) == 0 { 1.0 } else { eta };
        let dt = (xt - y.1).abs();

        let n_start = if bc == BoundaryCondition::Neumann { 0 } else { 1 };
        let mut strip_val = NeumaierSum::new();
        for n in n_start..=n_modes {
            let norm_factor = if n == 0 { 1.0 / width } else { 2.0 / width };
            let phi = match bc {
                BoundaryCondition::Neumann => {
                    ((n as f64) * PI * xs / width).cos() * ((n as f64) * PI * y.0 / width).cos()
                }
                BoundaryCondition::Dirichlet => {
                    ((n as f64) * PI * xs / width).sin() * ((n as f64) * PI * y.0 / width).sin()
                }
                BoundaryCondition::Periodic => unreachable!(),
            };
            let kn = (n as f64) * PI / width;
            let omega = (kn * kn + m2).sqrt();
            if omega < 1e-12 {
                // Massless Neumann n=0 1D Green kernel -|dt|/(2W) requires mass m > 0 for convergent sum
                continue;
            }
            let term = norm_factor * phi * (-omega * dt).exp() / (2.0 * omega);
            strip_val.add(term);
        }
        total.add(weight * strip_val.total());
    }
    Ok(total.total())
}

/// Compare analytic cover-image Green's function against discrete FEM solve (K + m^2 M) u = e_source.
pub fn compare_correlator_images_vs_fem(
    width: f64,
    length: f64,
    bc: BoundaryCondition,
    twist: TwistSector,
    mass: MassRegulator,
    n_sigma: usize,
    n_tau: usize,
) -> Result<CorrelatorComparison> {
    if mass.get() <= 0.0 && bc == BoundaryCondition::Neumann && twist == TwistSector::Untwisted {
        return Err(CrosscapError::InvalidParameter {
            name: "mass".into(),
            reason: "massive regulator m > 0 required for invertible Neumann untwisted Green's function".into(),
        });
    }
    let cfg = FemAssemblyConfig {
        kind: SurfaceKind::Mobius,
        width,
        length,
        n_sigma,
        n_tau,
        boundary_condition: bc,
        twist_sector: twist,
        seam_tau: 0.0,
        use_lumped_mass: false,
        embedding: crosscap_geometry::EmbeddingProfile::IntrinsicFlat,
    };
    let op = assemble_p1_quotient(cfg)?;
    let sys = op.stiffness.add_scaled(1.0, &op.mass, mass.m_sq())?;

    // Pick interior source vertex near (W/3, L/2)
    let target_s = width / 3.0;
    let target_t = length / 2.0;
    let mut src_dof = 0usize;
    let mut best_d = f64::INFINITY;
    for (idx, &(s, t)) in op.dof_coords.iter().enumerate() {
        let d = (s - target_s).hypot(t - target_t);
        if d < best_d {
            best_d = d;
            src_dof = idx;
        }
    }
    let (src_s, src_t) = op.dof_coords[src_dof];

    let mut rhs = vec![0.0; op.num_dofs];
    rhs[src_dof] = 1.0;
    let (u_fem, _) = sys.solve_pcg(&rhs, 1e-12, 4000)?;

    let dom = QuotientDomain::mobius(width, length)?;
    let mut dists = Vec::new();
    let mut g_img = Vec::new();
    let mut g_fem = Vec::new();
    let mut max_abs = 0.0_f64;
    let mut rel_sum = 0.0_f64;
    let mut count = 0usize;

    let min_dist = 2.5 * (width / n_sigma as f64).hypot(length / n_tau as f64);

    for (idx, &(s, t)) in op.dof_coords.iter().enumerate() {
        let dist = dom.flat_quotient_distance((s, t), (src_s, src_t), 2);
        if dist < min_dist {
            continue;
        }
        let g_exact = greens_function_images(
            width,
            length,
            bc,
            twist,
            mass,
            (s, t),
            (src_s, src_t),
            120,
            6,
        )?;
        let g_num = u_fem[idx];
        let diff = (g_exact - g_num).abs();
        max_abs = max_abs.max(diff);
        if g_exact.abs() > 1e-4 {
            rel_sum += diff / g_exact.abs();
            count += 1;
        }
        if dists.len() < 32 {
            dists.push(dist);
            g_img.push(g_exact);
            g_fem.push(g_num);
        }
    }

    Ok(CorrelatorComparison {
        source_sigma: src_s,
        source_tau: src_t,
        mass: mass.get(),
        twist_sector: twist,
        sample_distances: dists,
        green_analytic_images: g_img,
        green_fem_values: g_fem,
        max_abs_diff_away_from_source: max_abs,
        mean_rel_diff_away_from_source: if count > 0 { rel_sum / (count as f64) } else { 0.0 },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crosscap_cover_image_green_function_matches_fem_away_from_source() {
        let cmp = compare_correlator_images_vs_fem(
            1.0,
            2.4,
            BoundaryCondition::Dirichlet,
            TwistSector::Untwisted,
            MassRegulator::new(1.5).unwrap(),
            12,
            24,
        )
        .unwrap();
        assert!(
            cmp.mean_rel_diff_away_from_source < 0.05,
            "mean rel diff={}",
            cmp.mean_rel_diff_away_from_source
        );
    }

    #[test]
    fn image_correlator_obeys_twisted_seam_equivariance() {
        let m = MassRegulator::new(1.2).unwrap();
        let g0 = greens_function_images(
            1.0,
            2.5,
            BoundaryCondition::Neumann,
            TwistSector::Twisted,
            m,
            (0.2, 2.49),
            (0.4, 1.1),
            80,
            8,
        )
        .unwrap();
        let g1 = greens_function_images(
            1.0,
            2.5,
            BoundaryCondition::Neumann,
            TwistSector::Twisted,
            m,
            (0.8, -0.01),
            (0.4, 1.1),
            80,
            8,
        )
        .unwrap();
        assert!((g0 + g1).abs() < 1e-9, "g0={g0} g1={g1}");
    }
}
