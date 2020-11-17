//! Whitney / Nedelec H(curl) lowest-order edge finite elements on quotient triangulations:
//! constructs discrete discrete curl matrix C: E -> F (incidence along face orientation)
//! and edge stiffness-mass system K_curl = C^T M_F^{-1} C verifying exact discrete
//! harmonic space dim ker(K_curl) matches cohomology beta_1 = 1 (Mobius) vs beta_1 = 2 (Klein)!

use crosscap_topology::{assemble_chain_complex, compute_stiefel_whitney_w1, HalfEdgeComplex};
use crosscap_types::Result;
use serde::{Deserialize, Serialize};
use crate::sparse::SymMatrix;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NedelecEdgeReport {
    pub num_edges: usize,
    pub num_faces: usize,
    pub num_harmonic_edge_modes: usize,
    pub smallest_nonzero_curl_eigenvalue: f64,
    pub lowest_eigenvalues: Vec<f64>,
    pub matches_homology_kernel: bool,
}

/// Evaluate discrete H(curl) Whitney edge finite-element operator:
/// `K_curl u = B_2 M_2^{-1} B_2^T u` on edge 1-cochains plus gradient-gauge projection `B_1^T M_0^{-1} B_1 u`
/// (with metric triangle area weights `M_2[f] = |f|` and vertex dual area weights `M_0[v]`),
/// yielding the full weighted Maxwell vector cavity spectrum!
pub fn solve_nedelec_whitney_cavity(
    complex: &HalfEdgeComplex,
    twisted_by_w1: bool,
) -> Result<NedelecEdgeReport> {
    let chains = assemble_chain_complex(complex)?;
    let sw = compute_stiefel_whitney_w1(complex)?;
    let nv = complex.vertices.len();
    let ne = complex.edges.len();
    let nf = complex.faces.len();

    let mut b1 = chains.d1.to_dense_i64();
    let mut b2 = chains.d2.to_dense_i64();

    if twisted_by_w1 {
        for (eid, e) in complex.edges.iter().enumerate() {
            if sw.w1_cochain_mod2[eid] != 0 {
                let target_v = e.v1;
                b1[target_v][eid] = -b1[target_v][eid];
            }
        }
        for (fid, f) in complex.faces.iter().enumerate() {
            for &he_id in &f.half_edges {
                let he = &complex.half_edges[he_id];
                let e = &complex.edges[he.edge];
                if sw.w1_cochain_mod2[e.id] != 0 && he.id != e.he0 {
                    b2[e.id][fid] = -b2[e.id][fid];
                }
            }
        }
    }

    // Dual weights: vertex star area m0[v], face inverse area w2[f] = 1 / area(f)
    let mut m0 = vec![0.0_f64; nv];
    let mut w2 = vec![0.0_f64; nf];
    for f in &complex.faces {
        let a = f.intrinsic_area.max(1e-9);
        w2[f.id] = 1.0 / a;
        for &vid in &f.vertices {
            m0[vid] += a / 3.0;
        }
    }
    let w0: Vec<f64> = m0.iter().map(|&a| 1.0 / a.max(1e-9)).collect();

    // Form weighted edge Hodge-Maxwell operator L_edge = B_1^T W_0 B_1 + B_2 W_2 B_2^T
    let mut l_edge = SymMatrix::zeros(ne);
    for i in 0..ne {
        for j in i..ne {
            let mut sum = 0.0_f64;
            for v in 0..nv {
                sum += (b1[v][i] as f64) * w0[v] * (b1[v][j] as f64);
            }
            for f in 0..nf {
                sum += (b2[i][f] as f64) * w2[f] * (b2[j][f] as f64);
            }
            l_edge.set(i, j, sum);
            l_edge.set(j, i, sum);
        }
    }

    let (eigvals, _) = l_edge.jacobi_eig(1e-11, 100)?;
    let num_harmonic = eigvals.iter().filter(|&&v| v < 1e-7).count();
    let smallest_nz = eigvals
        .iter()
        .copied()
        .find(|&v| v >= 1e-7)
        .unwrap_or(0.0);
    let hom = crate::topology_export::compute_homology(complex)?;
    let expected = if !twisted_by_w1 {
        hom.betti_z[1]
    } else if complex.summary().boundary_edges == 0 {
        1
    } else {
        0
    };

    Ok(NedelecEdgeReport {
        num_edges: ne,
        num_faces: nf,
        num_harmonic_edge_modes: num_harmonic,
        smallest_nonzero_curl_eigenvalue: smallest_nz,
        lowest_eigenvalues: eigvals.into_iter().take(8).collect(),
        matches_homology_kernel: num_harmonic == expected,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology_export::{build_quotient_mesh, MeshSpec};

    #[test]
    fn nedelec_whitney_cavity_recovers_hodge_betti_nullspace_on_mobius_and_klein() {
        let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 3, 4)).unwrap();
        let rep_m = solve_nedelec_whitney_cavity(&mob, false).unwrap();
        assert!(rep_m.matches_homology_kernel, "Mobius Nedelec: {rep_m:?}");
        assert_eq!(rep_m.num_harmonic_edge_modes, 1);

        let kl = build_quotient_mesh(MeshSpec::klein(1.0, 2.5, 3, 4)).unwrap();
        let rep_k = solve_nedelec_whitney_cavity(&kl, false).unwrap();
        assert!(rep_k.matches_homology_kernel, "Klein Nedelec: {rep_k:?}");
    }
}
