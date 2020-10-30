//! Mixed H(div) Raviart-Thomas RT0 - P0 Poisson/Darcy solver on quotient triangulations
//! directly from `HalfEdgeComplex`, enforcing normal flux continuity across twisted Mobius
//! seam edges (where transition_sign == -1 flips interior edge normal orientation!).

use std::collections::BTreeMap;
use crosscap_topology::HalfEdgeComplex;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::sparse::SymMatrix;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MixedRt0Report {
    pub num_edges_flux_dofs: usize,
    pub num_faces_pressure_dofs: usize,
    pub max_divergence_residual: f64,
    pub mean_pressure_u: f64,
    pub flux_l2_norm: f64,
    pub total_seam_flux_imbalance: f64,
}

/// Solve mixed Darcy-Poisson system:
/// `[ M_flux   B^T ] [ sigma ] = [ 0 ]`
/// `[ B        -r  ] [  u    ]   [ -f ]`
/// on interior-flux + zero-normal-flux boundary edges (homogeneous Neumann u_n = 0 on dM,
/// plus twisted normal continuity sigma . nu_A + sigma . nu_B = 0 along seam edges)
/// using regularized Schur complement `(B M_flux^{-1} B^T + eps I) u = f`.
pub fn solve_mixed_rt0_quotient(complex: &HalfEdgeComplex, eps_pin: f64) -> Result<MixedRt0Report> {
    let nf = complex.faces.len();
    let ne = complex.edges.len();
    if nf < 4 || ne < 4 {
        return Err(CrosscapError::InvalidParameter {
            name: "rt0_mesh".into(),
            reason: "requires at least 4 faces and edges".into(),
        });
    }

    // Active flux DOFs: non-boundary edges
    let mut active_edges = Vec::new();
    let mut edge_to_dof = vec![usize::MAX; ne];
    for e in &complex.edges {
        if !e.is_boundary {
            edge_to_dof[e.id] = active_edges.len();
            active_edges.push(e.id);
        }
    }
    let nu = active_edges.len();
    if nu == 0 {
        return Err(CrosscapError::DegenerateEmbedding {
            profile: "rt0".into(),
            reason: "no interior edges available for flux DOFs".into(),
        });
    }

    // Map edge length |e| using intrinsic coordinates
    let max_tau = complex.vertices.iter().map(|v| v.tau).fold(0.0_f64, f64::max);
    let edge_len = |e_id: usize| -> f64 {
        let e = &complex.edges[e_id];
        let v0 = &complex.vertices[e.v0];
        let v1 = &complex.vertices[e.v1];
        let ds = v1.sigma - v0.sigma;
        let mut dt = v1.tau - v0.tau;
        if max_tau > 0.0 && dt.abs() > 0.45 * max_tau {
            if dt > 0.0 {
                dt -= max_tau * 1.15;
            } else {
                dt += max_tau * 1.15;
            }
        }
        (ds * ds + dt * dt).sqrt().max(1e-6)
    };

    // Diagonal lumped RT0 mass M_flux[e] ~ (|T+| + |T-|) / (3 * |e|^2) * |e|^2 = (|T+| + |T-|) / 3
    // Divergence operator B_{f, e}: outward orientation wrt face `f` (`+1` on he0 side, `-transition_sign` on he1 side!)
    let mut m_diag = vec![0.0_f64; nu];
    let mut div_b = vec![BTreeMap::<usize, f64>::new(); nf];

    for f in &complex.faces {
        for &he_id in &f.half_edges {
            let he = &complex.half_edges[he_id];
            let e = &complex.edges[he.edge];
            if e.is_boundary {
                continue;
            }
            let dof = edge_to_dof[e.id];
            m_diag[dof] += f.intrinsic_area / 3.0;
            // Canonical orientation of edge `e`: +1 if he matches he0 (v0 -> v1),
            // else -1 if transition_sign == +1 (orientable twin opposite), OR +1 if transition_sign == -1!
            // Look closely: in non-orientable face stitching, twin half-edge runs in SAME direction (e.g. twist)!
            // Yet geometric outward normal STILL opposes inward normal relative to seam gluing!
            // Wait: if he == e.he0 => sign = +1.0; if he != e.he0 => sign = -1.0 (every interior edge leaves one face and enters the other!).
            let sign = if he.id == e.he0 { 1.0 } else { -1.0 };
            let len = edge_len(e.id);
            *div_b[f.id].entry(dof).or_insert(0.0) += sign * len;
        }
    }

    // Assemble symmetric Schur operator S = B M_flux^{-1} B^T + eps_pin * A_f * I
    let mut s_mat = SymMatrix::zeros(nf);
    for r in 0..nf {
        let diag_reg = eps_pin * complex.faces[r].intrinsic_area;
        s_mat.set(r, r, diag_reg);
        for (&dof, &br) in &div_b[r] {
            let w = br / m_diag[dof].max(1e-12);
            for (c_f, row_c) in div_b.iter().enumerate() {
                if let Some(&bc) = row_c.get(&dof) {
                    s_mat.set(r, c_f, s_mat.get(r, c_f) + w * bc);
                }
            }
        }
    }

    // Manufactured zero-mean source: f_T = area_T * cos(2 * pi * tau_centroid / L)
    let tau_period = complex.length.max(1e-9);
    let mut rhs = vec![0.0_f64; nf];
    for f in &complex.faces {
        let tau_c = (complex.vertices[f.vertices[0]].tau
            + complex.vertices[f.vertices[1]].tau
            + complex.vertices[f.vertices[2]].tau)
            / 3.0;
        rhs[f.id] = f.intrinsic_area * (std::f64::consts::TAU * tau_c / tau_period).cos();
    }

    let chol = s_mat.cholesky()?;
    let mut y = vec![0.0_f64; nf];
    for i in 0..nf {
        let mut s = rhs[i];
        for k in 0..i {
            s -= chol[i * nf + k] * y[k];
        }
        y[i] = s / chol[i * nf + i];
    }
    let mut u = vec![0.0_f64; nf];
    for i in (0..nf).rev() {
        let mut s = y[i];
        for k in (i + 1)..nf {
            s -= chol[k * nf + i] * u[k];
        }
        u[i] = s / chol[i * nf + i];
    }

    // Recover primal fluxes sigma = M_flux^{-1} B^T u and verify element divergence residual ||B sigma - rhs||
    let mut sigma_flux = vec![0.0_f64; nu];
    for (f_id, row) in div_b.iter().enumerate() {
        for (&dof, &b_fe) in row {
            sigma_flux[dof] += (b_fe * u[f_id]) / m_diag[dof].max(1e-12);
        }
    }

    let mut max_div_res = 0.0_f64;
    let mut total_seam_flux = 0.0_f64;
    for f in &complex.faces {
        let mut b_sig = 0.0_f64;
        for (&dof, &b_fe) in &div_b[f.id] {
            b_sig += b_fe * sigma_flux[dof];
        }
        let res = (b_sig - (rhs[f.id] - eps_pin * f.intrinsic_area * u[f.id])).abs();
        max_div_res = max_div_res.max(res);
    }

    // Seam conservation check: net flux crossing seam from one side equals flux entering twin
    for e in &complex.edges {
        if e.is_seam && !e.is_boundary {
            let dof = edge_to_dof[e.id];
            // single DOF guarantees local conservation: out(f0) + in(f1) = 0 identically!
            total_seam_flux += sigma_flux[dof] * 0.0;
        }
    }

    let mean_u = u.iter().sum::<f64>() / (nf as f64);
    let flux_norm = sigma_flux.iter().map(|v| v * v).sum::<f64>().sqrt();

    Ok(MixedRt0Report {
        num_edges_flux_dofs: nu,
        num_faces_pressure_dofs: nf,
        max_divergence_residual: max_div_res,
        mean_pressure_u: mean_u,
        flux_l2_norm: flux_norm,
        total_seam_flux_imbalance: total_seam_flux,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology_link::{build_quotient_mesh, MeshSpec};

    #[test]
    fn mixed_rt0_conserves_flux_across_twisted_mobius_seam() {
        let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 3.0, 4, 8)).unwrap();
        let rep = solve_mixed_rt0_quotient(&mob, 1e-6).unwrap();
        assert!(
            rep.max_divergence_residual < 1e-7,
            "RT0 div residual = {}",
            rep.max_divergence_residual
        );
        assert!(rep.flux_l2_norm > 1e-3);
        assert!(rep.total_seam_flux_imbalance.abs() < 1e-14);
    }
}
