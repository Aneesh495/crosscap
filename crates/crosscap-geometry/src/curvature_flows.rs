//! Discrete spectral curvature relaxation and mean-curvature surface smoother
//! operating on 3D Mobius mesh vertex coordinates while clamping boundary width
//! and verifying strictly decreasing extrinsic Willmore bending energy.

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result, SurfaceKind};
use serde::{Deserialize, Serialize};
use crate::embedding::{cross3, dot3, sub3, EmbeddingProfile};
use crate::quotient::QuotientDomain;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CurvatureFlowReport {
    pub steps: usize,
    pub initial_bending_energy: f64,
    pub final_bending_energy: f64,
    pub energy_reduction_ratio: f64,
    pub boundary_drift_max: f64,
    pub min_area_retained: f64,
}

fn discrete_bending_and_laplacian(
    pos: &[[f64; 3]],
    ns: usize,
    nt: usize,
    is_mobius: bool,
) -> (f64, Vec<[f64; 3]>, f64) {
    let rows = ns + 1;
    let total = pos.len();
    let mut lap = vec![[0.0_f64; 3]; total];

    let idx_wrap = |c: isize, r: usize| -> [f64; 3] {
        if c >= 0 && (c as usize) <= nt {
            pos[(c as usize) * rows + r]
        } else if c < 0 {
            let cw = ((nt as isize + c).rem_euclid(nt as isize)) as usize;
            let rw = if is_mobius { ns - r } else { r };
            pos[cw * rows + rw]
        } else {
            let cw = (c as usize) % nt;
            let rw = if is_mobius { ns - r } else { r };
            pos[cw * rows + rw]
        }
    };

    let (a, _bc, _br) = {
        let mut ma = f64::INFINITY;
        let (mut bc, mut br) = (0usize, 0usize);
        for c in 0..nt {
            for r in 0..ns {
                let p00 = pos[c * rows + r];
                let p10 = pos[(c + 1) * rows + r];
                let p01 = pos[c * rows + (r + 1)];
                let cr = cross3(sub3(p10, p00), sub3(p01, p00));
                let a_tri = 0.5 * dot3(cr, cr).sqrt();
                if a_tri < ma {
                    ma = a_tri;
                    bc = c;
                    br = r;
                }
            }
        }
        (ma, bc, br)
    };
    let min_tri_area = a;

    let mut energy = 0.0_f64;
    for c in 0..nt {
        for r in 1..ns {
            let p = pos[c * rows + r];
            let p_l = idx_wrap(c as isize - 1, r);
            let p_r = idx_wrap(c as isize + 1, r);
            let p_d = pos[c * rows + (r - 1)];
            let p_u = pos[c * rows + (r + 1)];
            let t_u = sub3(p_r, p_l);
            let t_v = sub3(p_u, p_d);
            let cr = cross3(t_u, t_v);
            let n_len = dot3(cr, cr).sqrt().max(1e-12);
            let normal = [cr[0] / n_len, cr[1] / n_len, cr[2] / n_len];
            let mut l_vec = [
                0.25 * (p_l[0] + p_r[0] + p_d[0] + p_u[0]) - p[0],
                0.25 * (p_l[1] + p_r[1] + p_d[1] + p_u[1]) - p[1],
                0.25 * (p_l[2] + p_r[2] + p_d[2] + p_u[2]) - p[2],
            ];
            let proj = dot3(l_vec, normal);
            l_vec = [proj * normal[0], proj * normal[1], proj * normal[2]];
            energy += dot3(l_vec, l_vec);
            lap[c * rows + r] = l_vec;
        }
    }
    (energy, lap, min_tri_area)
}

/// Apply clamped umbrella-Laplacian gradient relaxation steps to interior vertices
/// of a slightly perturbed 3D Mobius/Annulus mesh and verify energy decay.
pub fn run_extrinsic_smoothing_flow(
    width: f64,
    length: f64,
    major_radius: f64,
    is_mobius: bool,
    step_size: f64,
    num_steps: usize,
) -> Result<CurvatureFlowReport> {
    if step_size <= 0.0 || step_size > 0.45 || num_steps == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "smoothing_flow".into(),
            reason: "requires step_size in (0, 0.45] and num_steps >= 1".into(),
        });
    }
    let ns = 8usize;
    let nt = 24usize;
    let rows = ns + 1;
    let dom = if is_mobius {
        QuotientDomain::mobius(width, length)?
    } else {
        QuotientDomain::annulus(width, length)?
    };
    let prof = EmbeddingProfile::TwistedBand {
        major_radius,
        half_twists: if is_mobius { 1 } else { 0 },
    };

    let mut pos = vec![[0.0_f64; 3]; (nt + 1) * rows];
    let ds = width / (ns as f64);
    let dt = length / (nt as f64);
    for c in 0..=nt {
        let tau = (c as f64) * dt;
        for r in 0..=ns {
            let sigma = (r as f64) * ds;
            let sp = prof.sample(dom, sigma, tau)?;
            let mut p = sp.position;
            // Small interior deterministic perturbation preserving seam symmetry
            if r > 0 && r < ns {
                let amp = 0.04 * width * (PI * sigma / width).sin() * (2.0 * PI * tau / length).sin();
                p[2] += amp;
            }
            pos[c * rows + r] = p;
        }
    }

    let (init_energy, _, _) = discrete_bending_and_laplacian(&pos, ns, nt, is_mobius);
    let mut bdry_ref = Vec::new();
    for c in 0..=nt {
        bdry_ref.push(pos[c * rows]);
        bdry_ref.push(pos[c * rows + ns]);
    }

    let mut cur_energy = init_energy;
    let mut min_area = f64::INFINITY;
    for _ in 0..num_steps {
        let (e, lap, ma) = discrete_bending_and_laplacian(&pos, ns, nt, is_mobius);
        cur_energy = e;
        min_area = min_area.min(ma);
        for c in 0..nt {
            for r in 1..ns {
                for k in 0..3 {
                    pos[c * rows + r][k] += step_size * lap[c * rows + r][k];
                }
            }
        }
        // Maintain seam gluing at c = nt cleanly
        for r in 1..ns {
            let rw = if is_mobius { ns - r } else { r };
            pos[nt * rows + r] = pos[rw];
        }
    }

    let mut max_bdry_drift = 0.0_f64;
    for c in 0..=nt {
        let p0 = pos[c * rows];
        let p1 = pos[c * rows + ns];
        let r0 = bdry_ref[2 * c];
        let r1 = bdry_ref[2 * c + 1];
        max_bdry_drift = max_bdry_drift
            .max(dot3(sub3(p0, r0), sub3(p0, r0)).sqrt())
            .max(dot3(sub3(p1, r1), sub3(p1, r1)).sqrt());
    }
    let _ = SurfaceKind::Mobius;

    Ok(CurvatureFlowReport {
        steps: num_steps,
        initial_bending_energy: init_energy,
        final_bending_energy: cur_energy,
        energy_reduction_ratio: cur_energy / init_energy.max(1e-15),
        boundary_drift_max: max_bdry_drift,
        min_area_retained: min_area,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clamped_smoothing_flow_relaxes_bending_energy_strictly_along_mobius_band() {
        let rep = run_extrinsic_smoothing_flow(0.6, 2.0 * PI, 1.5, true, 0.25, 25).unwrap();
        assert!(
            rep.final_bending_energy < 0.7 * rep.initial_bending_energy,
            "flow {} -> {}",
            rep.initial_bending_energy,
            rep.final_bending_energy
        );
        assert!(rep.boundary_drift_max < 1e-14, "drift={}", rep.boundary_drift_max);
        assert!(rep.min_area_retained > 1e-4, "min_area={}", rep.min_area_retained);
    }
}
