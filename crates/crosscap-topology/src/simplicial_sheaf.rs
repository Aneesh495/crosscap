//! Cellular sheaf 0-form Laplacian L_0(F) = delta^T delta over O(2) orthogonal
//! edge restriction maps on quotient complexes, verifying:
//! - trivial identity sheaf: dim ker L_0 = 2 (on connected space),
//! - orientation-twisted pinwheel sheaf (diag(1, -1) across seam): dim ker L_0 = 1
//!   (single longitudinal constant mode survives, reflection-odd mode is obstructed!).

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::halfedge::HalfEdgeComplex;

/// 2x2 orthogonal restriction map along oriented half-edges.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Mat2(pub [[f64; 2]; 2]);

impl Mat2 {
    pub fn identity() -> Self {
        Self([[1.0, 0.0], [0.0, 1.0]])
    }
    pub fn reflection_x() -> Self {
        Self([[1.0, 0.0], [0.0, -1.0]])
    }
    pub fn rotation(theta: f64) -> Self {
        let (s, c) = theta.sin_cos();
        Self([[c, -s], [s, c]])
    }
    pub fn mul_vec(&self, v: [f64; 2]) -> [f64; 2] {
        [
            self.0[0][0] * v[0] + self.0[0][1] * v[1],
            self.0[1][0] * v[0] + self.0[1][1] * v[1],
        ]
    }
    pub fn transpose(&self) -> Self {
        Self([[self.0[0][0], self.0[1][0]], [self.0[0][1], self.0[1][1]]])
    }
    pub fn mul(&self, other: &Self) -> Self {
        let mut out = [[0.0_f64; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                out[i][j] = self.0[i][0] * other.0[0][j] + self.0[i][1] * other.0[1][j];
            }
        }
        Self(out)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CellularSheafReport {
    pub num_vertices: usize,
    pub total_stalk_dofs: usize,
    pub num_global_sections_dim_h0: usize,
    pub smallest_nonzero_sheaf_eigenvalue: f64,
    pub lowest_eigenvalues: Vec<f64>,
}

/// Jacobi eigenvalue solver for dense symmetric matrix `a` (n x n).
fn symmetric_jacobi_small(mut a: Vec<f64>, n: usize) -> Vec<f64> {
    for _ in 0..80 {
        let mut max_off = 0.0_f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                max_off = max_off.max(apq.abs());
                if apq.abs() <= 1e-12 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let rho = s / (1.0 + c);

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for r in 0..n {
                    if r == p || r == q {
                        continue;
                    }
                    let arp = a[r * n + p];
                    let arq = a[r * n + q];
                    let nrp = arp - s * (arq + rho * arp);
                    let nrq = arq + s * (arp - rho * arq);
                    a[r * n + p] = nrp;
                    a[p * n + r] = nrp;
                    a[r * n + q] = nrq;
                    a[q * n + r] = nrq;
                }
            }
        }
        if max_off < 1e-12 {
            break;
        }
    }
    let mut evals: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    evals.sort_by(|x, y| x.partial_cmp(y).unwrap());
    evals
}

/// Assemble rank-2 cellular sheaf 0-Laplacian `L_0(F)` over edge transport `F_{e<-v0}, F_{e<-v1}`
/// and compute global sections `dim H^0(M; F) = dim ker(L_0)`.
/// When `twist_holonomy_angle == 0.0` with seam reflection enabled, edges with `transition_sign < 0`
/// act by `diag(1, -1)` so the antisymmetric component cannot survive a non-orientable loop (`dim H^0 = 1`)!
/// Non-zero `twist_holonomy_angle` applies continuous SO(2) gauge holonomy lifting ALL global sections (`dim H^0 = 0`)!
pub fn analyze_rank2_cellular_sheaf(
    complex: &HalfEdgeComplex,
    apply_seam_reflection: bool,
    extra_seam_rotation: f64,
) -> Result<CellularSheafReport> {
    let nv = complex.vertices.len();
    if nv < 3 {
        return Err(CrosscapError::InvalidParameter {
            name: "sheaf_mesh".into(),
            reason: "mesh must have at least 3 vertices".into(),
        });
    }
    let dim = 2 * nv;
    let mut l_mat = vec![0.0_f64; dim * dim];

    for e in &complex.edges {
        let u = e.v0;
        let v = e.v1;
        // Restriction maps F_{e<-u} = I, F_{e<-v} = R_e:
        // Energy term: || F_{e<-u} x_u - F_{e<-v} x_v ||^2 = || x_u - R_e x_v ||^2
        let mut r_e = Mat2::identity();
        if e.is_seam && e.transition_sign < 0 {
            if apply_seam_reflection {
                r_e = Mat2::reflection_x().mul(&r_e);
            }
            if extra_seam_rotation.abs() > 0.0 {
                r_e = Mat2::rotation(extra_seam_rotation).mul(&r_e);
            }
        }
        let rt = r_e.transpose();
        let rt_r = rt.mul(&r_e);

        // Diagonal blocks: (u,u) += I, (v,v) += R^T R
        for a in 0..2 {
            for b in 0..2 {
                l_mat[(2 * u + a) * dim + (2 * u + b)] += if a == b { 1.0 } else { 0.0 };
                l_mat[(2 * v + a) * dim + (2 * v + b)] += rt_r.0[a][b];
                // Off-diagonal blocks: (u,v) -= R_e, (v,u) -= R_e^T
                l_mat[(2 * u + a) * dim + (2 * v + b)] -= r_e.0[a][b];
                l_mat[(2 * v + a) * dim + (2 * u + b)] -= rt.0[a][b];
            }
        }
    }

    let evals = symmetric_jacobi_small(l_mat, dim);
    let h0 = evals.iter().filter(|&&v| v < 1e-8).count();
    let gap = evals.iter().copied().find(|&v| v >= 1e-8).unwrap_or(0.0);

    Ok(CellularSheafReport {
        num_vertices: nv,
        total_stalk_dofs: dim,
        num_global_sections_dim_h0: h0,
        smallest_nonzero_sheaf_eigenvalue: gap,
        lowest_eigenvalues: evals.into_iter().take(6).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{build_quotient_mesh, MeshSpec};

    #[test]
    fn sheaf_cohomology_obstructs_odd_section_on_mobius_and_lifts_under_holonomy() {
        let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 2.5, 3, 4)).unwrap();
        let triv = analyze_rank2_cellular_sheaf(&mob, false, 0.0).unwrap();
        assert_eq!(triv.num_global_sections_dim_h0, 2);

        let refl = analyze_rank2_cellular_sheaf(&mob, true, 0.0).unwrap();
        assert_eq!(refl.num_global_sections_dim_h0, 1);

        let gapped = analyze_rank2_cellular_sheaf(&mob, false, 0.4).unwrap();
        assert_eq!(gapped.num_global_sections_dim_h0, 0);
        assert!(gapped.smallest_nonzero_sheaf_eigenvalue > 1e-4);
    }
}
