//! Matched P1 triangular finite-element and 5-point finite-difference operators
//! with quotient seam projection P^T A_raw P and pullback-metric comparison.

use crosscap_geometry::{EmbeddingProfile, QuotientDomain};
use crosscap_types::{
    BoundaryCondition, CrosscapError, Length, Result, SeamOrientation, SurfaceKind, TwistSector,
    Width,
};
use serde::{Deserialize, Serialize};
use crate::sparse::{CooMatrix, CsrMatrix};

/// Configuration for assembling scalar Laplacian operators on a quotient surface.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FemAssemblyConfig {
    pub kind: SurfaceKind,
    pub width: f64,
    pub length: f64,
    pub n_sigma: usize,
    pub n_tau: usize,
    pub boundary_condition: BoundaryCondition,
    pub twist_sector: TwistSector,
    pub seam_tau: f64,
    pub use_lumped_mass: bool,
    pub embedding: EmbeddingProfile,
}

impl FemAssemblyConfig {
    pub fn mobius_flat(
        width: f64,
        length: f64,
        n_sigma: usize,
        n_tau: usize,
        bc: BoundaryCondition,
        twist: TwistSector,
    ) -> Self {
        Self {
            kind: SurfaceKind::Mobius,
            width,
            length,
            n_sigma,
            n_tau,
            boundary_condition: bc,
            twist_sector: twist,
            seam_tau: 0.0,
            use_lumped_mass: false,
            embedding: EmbeddingProfile::IntrinsicFlat,
        }
    }
}

/// Assembled stiffness K and mass M matrices plus quotient DOF map and seam pairs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssembledOperator {
    pub config: FemAssemblyConfig,
    pub method_label: String,
    pub num_raw_dofs: usize,
    pub num_dofs: usize,
    pub stiffness: CsrMatrix,
    pub mass: CsrMatrix,
    pub projection_p: CsrMatrix,
    /// Coordinates (sigma, tau) of each quotient DOF.
    pub dof_coords: Vec<(f64, f64)>,
    /// Pairs of raw indices (left_col0, right_col_nt) and expected twist sign for seam residual checks.
    pub seam_pairs: Vec<(usize, usize, f64)>,
}

/// Assemble P1 FEM stiffness and mass operators using quotient projection K = P^T K_raw P.
pub fn assemble_p1_quotient(cfg: FemAssemblyConfig) -> Result<AssembledOperator> {
    let seam_ori = match cfg.kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    assemble_p1_with_seam_override(cfg, seam_ori, "p1_fem_quotient")
}

/// Deliberately assemble Mobius using naive untwisted gluing (for hypothesis testing and negative checks).
pub fn assemble_naive_untwisted_faulty(cfg: FemAssemblyConfig) -> Result<AssembledOperator> {
    assemble_p1_with_seam_override(cfg, SeamOrientation::Preserved, "naive_untwisted_faulty")
}

fn assemble_p1_with_seam_override(
    cfg: FemAssemblyConfig,
    seam_ori: SeamOrientation,
    label: &str,
) -> Result<AssembledOperator> {
    validate_fem_config(cfg)?;
    let ns = cfg.n_sigma;
    let nt = cfg.n_tau;
    let period = if cfg.kind == SurfaceKind::DoubleCover {
        2.0 * cfg.length
    } else {
        cfg.length
    };
    let ds = cfg.width / (ns as f64);
    let dt = period / (nt as f64);
    let canonical_ori = match cfg.kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let domain = QuotientDomain::new(
        cfg.kind,
        Width::new(cfg.width)?,
        Length::new(cfg.length)?,
        canonical_ori,
        cfg.seam_tau,
    )?;

    let raw_rows = ns + 1;
    let raw_cols = nt + 1;
    let num_raw_dofs = raw_rows * raw_cols;
    let raw_idx = |c: usize, r: usize| -> usize { c * raw_rows + r };

    let mut k_raw = CooMatrix::new(num_raw_dofs, num_raw_dofs);
    let mut m_raw = CooMatrix::new(num_raw_dofs, num_raw_dofs);

    let is_flat = matches!(cfg.embedding, EmbeddingProfile::IntrinsicFlat);

    for c in 0..nt {
        let tau0 = cfg.seam_tau + (c as f64) * dt;
        let tau1 = cfg.seam_tau + ((c + 1) as f64) * dt;
        for r in 0..ns {
            let s0 = (r as f64) * ds;
            let s1 = ((r + 1) as f64) * ds;

            let n00 = raw_idx(c, r);
            let n10 = raw_idx(c + 1, r);
            let n01 = raw_idx(c, r + 1);
            let n11 = raw_idx(c + 1, r + 1);

            // Mirror diagonal on the second sheet of DoubleCover so deck involution iota
            // (sigma, tau) -> (W - sigma, tau + L) is an exact discrete mesh automorphism.
            let mirror_second_sheet = cfg.kind == SurfaceKind::DoubleCover && c >= nt / 2;
            let coords_tris = if !mirror_second_sheet {
                [
                    ([n00, n10, n11], [(s0, tau0), (s0, tau1), (s1, tau1)]),
                    ([n00, n11, n01], [(s0, tau0), (s1, tau1), (s1, tau0)]),
                ]
            } else {
                [
                    ([n00, n10, n01], [(s0, tau0), (s0, tau1), (s1, tau0)]),
                    ([n10, n11, n01], [(s0, tau1), (s1, tau1), (s1, tau0)]),
                ]
            };

            for (nodes, pts) in coords_tris {
                let (ke, me) = element_p1_matrices(domain, cfg.embedding, is_flat, pts, cfg.use_lumped_mass)?;
                for a in 0..3 {
                    for b in 0..3 {
                        k_raw.push(nodes[a], nodes[b], ke[a][b]);
                        m_raw.push(nodes[a], nodes[b], me[a][b]);
                    }
                }
            }
        }
    }

    let k_raw_csr = k_raw.to_csr();
    let m_raw_csr = m_raw.to_csr();

    let (projection_p, dof_coords, seam_pairs) =
        build_quotient_projection(cfg, seam_ori, period, ds, dt)?;

    let stiffness = k_raw_csr.congruent_project(&projection_p)?;
    let mass = m_raw_csr.congruent_project(&projection_p)?;

    Ok(AssembledOperator {
        config: cfg,
        method_label: label.into(),
        num_raw_dofs,
        num_dofs: projection_p.cols,
        stiffness,
        mass,
        projection_p,
        dof_coords,
        seam_pairs,
    })
}

/// Assemble 5-point Finite Difference operator on the same quotient grid for cross-check.
pub fn assemble_fd_quotient(cfg: FemAssemblyConfig) -> Result<AssembledOperator> {
    validate_fem_config(cfg)?;
    if !matches!(cfg.embedding, EmbeddingProfile::IntrinsicFlat) {
        return Err(CrosscapError::InvalidParameter {
            name: "embedding".into(),
            reason: "5-point FD comparator is defined only for IntrinsicFlat metric".into(),
        });
    }
    let seam_ori = match cfg.kind {
        SurfaceKind::Mobius | SurfaceKind::KleinBottle => SeamOrientation::Reversed,
        SurfaceKind::Annulus | SurfaceKind::DoubleCover => SeamOrientation::Preserved,
    };
    let ns = cfg.n_sigma;
    let nt = cfg.n_tau;
    let period = if cfg.kind == SurfaceKind::DoubleCover {
        2.0 * cfg.length
    } else {
        cfg.length
    };
    let ds = cfg.width / (ns as f64);
    let dt = period / (nt as f64);
    let inv_ds2 = 1.0 / (ds * ds);
    let inv_dt2 = 1.0 / (dt * dt);
    let eta = cfg.twist_sector.sign_f64();

    let (projection_p, dof_coords, seam_pairs) =
        build_quotient_projection(cfg, seam_ori, period, ds, dt)?;

    let periodic_s = cfg.kind == SurfaceKind::KleinBottle;
    let (r_start, r_end, rows_q) = match (cfg.boundary_condition, periodic_s) {
        (BoundaryCondition::Dirichlet, false) => (1usize, ns, ns - 1),
        (BoundaryCondition::Neumann, false) => (0usize, ns + 1, ns + 1),
        (_, true) => (0usize, ns, ns),
        _ => {
            return Err(CrosscapError::InvalidParameter {
                name: "boundary_condition".into(),
                reason: "unsupported BC for surface kind".into(),
            })
        }
    };
    let num_dofs = nt * rows_q;
    let q_idx = |c: usize, r_rel: usize| -> usize { c * rows_q + r_rel };

    let mut k_coo = CooMatrix::new(num_dofs, num_dofs);
    let mut m_coo = CooMatrix::new(num_dofs, num_dofs);

    for c in 0..nt {
        for r in r_start..r_end {
            let r_rel = r - r_start;
            let row = q_idx(c, r_rel);
            let mut diag = 2.0 * inv_dt2;
            let mut w_cell = ds * dt;

            // Transverse stencil with exact Neumann reflection or Dirichlet zeroing
            if periodic_s {
                diag += 2.0 * inv_ds2;
                let r_up = (r + 1) % ns;
                let r_dn = (r + ns - 1) % ns;
                k_coo.push(row, q_idx(c, r_up), -inv_ds2);
                k_coo.push(row, q_idx(c, r_dn), -inv_ds2);
            } else {
                // Half-cell mass weight on Neumann boundaries so operator is symmetric
                if cfg.boundary_condition == BoundaryCondition::Neumann && (r == 0 || r == ns) {
                    w_cell *= 0.5;
                    diag *= 0.5;
                    if r == 0 {
                        diag += inv_ds2;
                        k_coo.push(row, q_idx(c, 1), -inv_ds2);
                    } else {
                        diag += inv_ds2;
                        k_coo.push(row, q_idx(c, ns - 1), -inv_ds2);
                    }
                } else {
                    diag += 2.0 * inv_ds2;
                    if r + 1 < r_end {
                        k_coo.push(row, q_idx(c, r_rel + 1), -inv_ds2);
                    }
                    if r > r_start {
                        k_coo.push(row, q_idx(c, r_rel - 1), -inv_ds2);
                    }
                }
            }

            let weight_factor = if cfg.boundary_condition == BoundaryCondition::Neumann
                && !periodic_s
                && (r == 0 || r == ns)
            {
                0.5
            } else {
                1.0
            };

            // Longitudinal neighbors with quotient seam sign eta and transverse flip
            if c + 1 < nt {
                k_coo.push(row, q_idx(c + 1, r_rel), -inv_dt2 * weight_factor);
            } else {
                let r_mapped = map_across_seam(r, ns, periodic_s, seam_ori);
                if r_mapped >= r_start && r_mapped < r_end {
                    k_coo.push(row, q_idx(0, r_mapped - r_start), -eta * inv_dt2 * weight_factor);
                }
            }

            if c > 0 {
                k_coo.push(row, q_idx(c - 1, r_rel), -inv_dt2 * weight_factor);
            } else {
                let r_mapped = map_across_seam(r, ns, periodic_s, seam_ori);
                if r_mapped >= r_start && r_mapped < r_end {
                    k_coo.push(row, q_idx(nt - 1, r_mapped - r_start), -eta * inv_dt2 * weight_factor);
                }
            }

            // Scale K by w_cell (or divide by 1 so M = diag(w_cell) and K = w_cell * L)
            // Keep weak-form symmetry: multiply K entries by ds*dt (already weighted by weight_factor!).
            k_coo.push(row, row, diag);
            m_coo.push(row, row, w_cell);
        }
    }

    // Scale all K triplets by ds*dt so K is symmetric in the L^2 inner product with M.
    for t in &mut k_coo.triplets {
        t.2 *= ds * dt;
    }

    Ok(AssembledOperator {
        config: cfg,
        method_label: "fd_5pt_quotient".into(),
        num_raw_dofs: (ns + 1) * (nt + 1),
        num_dofs,
        stiffness: k_coo.to_csr(),
        mass: m_coo.to_csr(),
        projection_p,
        dof_coords,
        seam_pairs,
    })
}

fn validate_fem_config(cfg: FemAssemblyConfig) -> Result<()> {
    if cfg.n_sigma < 2 || cfg.n_tau < 3 {
        return Err(CrosscapError::InvalidParameter {
            name: "mesh_resolution".into(),
            reason: "requires n_sigma >= 2 and n_tau >= 3".into(),
        });
    }
    if cfg.n_sigma > 160 || cfg.n_tau > 320 {
        return Err(CrosscapError::BudgetExceeded {
            resource: "fem_grid_dim".into(),
            requested: cfg.n_sigma * cfg.n_tau,
            limit: 51_200,
        });
    }
    if cfg.kind == SurfaceKind::KleinBottle && cfg.boundary_condition != BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "boundary_condition".into(),
            reason: "KleinBottle requires Periodic boundary condition".into(),
        });
    }
    if cfg.kind != SurfaceKind::KleinBottle && cfg.boundary_condition == BoundaryCondition::Periodic {
        return Err(CrosscapError::InvalidParameter {
            name: "boundary_condition".into(),
            reason: "Periodic transverse BC is only valid on KleinBottle".into(),
        });
    }
    Ok(())
}

fn map_across_seam(
    r: usize,
    ns: usize,
    periodic_s: bool,
    seam_ori: SeamOrientation,
) -> usize {
    match seam_ori {
        SeamOrientation::Preserved => {
            if periodic_s {
                r % ns
            } else {
                r
            }
        }
        SeamOrientation::Reversed => {
            if periodic_s {
                (ns - (r % ns)) % ns
            } else {
                ns - r
            }
        }
    }
}

fn build_quotient_projection(
    cfg: FemAssemblyConfig,
    seam_ori: SeamOrientation,
    period: f64,
    ds: f64,
    dt: f64,
) -> Result<(CsrMatrix, Vec<(f64, f64)>, Vec<(usize, usize, f64)>)> {
    let ns = cfg.n_sigma;
    let nt = cfg.n_tau;
    let raw_rows = ns + 1;
    let raw_cols = nt + 1;
    let num_raw = raw_rows * raw_cols;
    let eta = cfg.twist_sector.sign_f64();
    let periodic_s = cfg.kind == SurfaceKind::KleinBottle;

    let (r_start, r_end, rows_q) = match (cfg.boundary_condition, periodic_s) {
        (BoundaryCondition::Dirichlet, false) => (1usize, ns, ns - 1),
        (BoundaryCondition::Neumann, false) => (0usize, ns + 1, ns + 1),
        (_, true) => (0usize, ns, ns),
        _ => unreachable!("validated above"),
    };
    let num_q = nt * rows_q;
    let q_idx = |c: usize, r_rel: usize| -> usize { c * rows_q + r_rel };

    let mut dof_coords = vec![(0.0, 0.0); num_q];
    for c in 0..nt {
        let tau = (cfg.seam_tau + (c as f64) * dt).rem_euclid(period);
        for r in r_start..r_end {
            dof_coords[q_idx(c, r - r_start)] = ((r as f64) * ds, tau);
        }
    }

    let mut p_coo = CooMatrix::new(num_raw, num_q);
    for c in 0..=nt {
        for r in 0..=ns {
            let raw_id = c * raw_rows + r;
            let (target_c, target_r, weight) = if c < nt {
                let rr = if periodic_s && r == ns { 0 } else { r };
                (c, rr, 1.0)
            } else {
                let r_mapped = map_across_seam(r, ns, periodic_s, seam_ori);
                (0usize, r_mapped, eta)
            };
            if target_r >= r_start && target_r < r_end {
                p_coo.push(raw_id, q_idx(target_c, target_r - r_start), weight);
            }
        }
    }

    let mut seam_pairs = Vec::new();
    for r in r_start..r_end {
        let r_mapped = map_across_seam(r, ns, periodic_s, seam_ori);
        if r_mapped >= r_start && r_mapped < r_end {
            seam_pairs.push((q_idx(0, r_mapped - r_start), q_idx(nt - 1, r - r_start), eta));
        }
    }

    Ok((p_coo.to_csr(), dof_coords, seam_pairs))
}

fn element_p1_matrices(
    domain: QuotientDomain,
    embedding: EmbeddingProfile,
    is_flat: bool,
    pts: [(f64, f64); 3],
    lumped_mass: bool,
) -> Result<([[f64; 3]; 3], [[f64; 3]; 3])> {
    let (s0, t0) = pts[0];
    let (s1, t1) = pts[1];
    let (s2, t2) = pts[2];

    let det_j = (s1 - s0) * (t2 - t0) - (s2 - s0) * (t1 - t0);
    let area_param = 0.5 * det_j.abs();

    // P1 gradient vectors in (sigma, tau) coordinates: grad phi_a = (b_a, c_a) / (2 * A)
    let grads = [
        [(t1 - t2) / det_j, (s2 - s1) / det_j],
        [(t2 - t0) / det_j, (s0 - s2) / det_j],
        [(t0 - t1) / det_j, (s1 - s0) / det_j],
    ];

    let (g_inv_ss, g_inv_st, g_inv_tt, sqrt_det_g) = if is_flat {
        (1.0, 0.0, 1.0, 1.0)
    } else {
        let sc = (s0 + s1 + s2) / 3.0;
        let tc = (t0 + t1 + t2) / 3.0;
        let sp = embedding.sample(domain, sc, tc)?;
        let ginv = sp.metric.inverse()?;
        (ginv.g_ss, ginv.g_st, ginv.g_tt, sp.metric.area_factor())
    };

    let elem_area = area_param * sqrt_det_g;
    let mut ke = [[0.0_f64; 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            let ga = grads[a];
            let gb = grads[b];
            let ip = g_inv_ss * ga[0] * gb[0]
                + g_inv_st * (ga[0] * gb[1] + ga[1] * gb[0])
                + g_inv_tt * ga[1] * gb[1];
            ke[a][b] = elem_area * ip;
        }
    }

    let me = if lumped_mass {
        let d = elem_area / 3.0;
        [[d, 0.0, 0.0], [0.0, d, 0.0], [0.0, 0.0, d]]
    } else {
        let c_diag = elem_area / 6.0;
        let c_off = elem_area / 12.0;
        [
            [c_diag, c_off, c_off],
            [c_off, c_diag, c_off],
            [c_off, c_off, c_diag],
        ]
    };

    Ok((ke, me))
}
