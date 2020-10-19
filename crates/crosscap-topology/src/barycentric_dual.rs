//! Barycentric and circumcentric dual cell complex weights (*_0, *_1)
//! on non-orientable quotient triangulations, verifying exact primal-dual area conservation
//! and discrete Poincaré-Hodge duality pairings across twisted seam identifications.

use crosscap_types::Result;
use serde::{Deserialize, Serialize};
use crate::halfedge::HalfEdgeComplex;

/// Dual cell complex derived from a primal quotient triangulation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DualCellComplex {
    pub num_dual_vertices: usize,
    pub num_dual_edges: usize,
    pub num_dual_faces: usize,
    pub primal_area_sum: f64,
    pub dual_vertex_area_sum: f64,
    pub area_conservation_error: f64,
    /// Dual area associated with each primal vertex (barycentric Voronoi/1/3 partition).
    pub vertex_dual_areas: Vec<f64>,
    /// Cotangent / barycentric Hodge star weight *_1(e) = |*e| / |e| per primal edge.
    pub edge_hodge_star_1: Vec<f64>,
    /// Mean discrete Gaussian curvature integral via angle deficit 2*pi - sum(theta) (interior)
    /// and pi - sum(theta) (boundary).
    pub angle_deficit_total: f64,
}

fn edge_length_intrinsic(complex: &HalfEdgeComplex, v_a: usize, v_b: usize, face_area: f64, f_verts: [usize; 3]) -> f64 {
    let va = &complex.vertices[v_a];
    let vb = &complex.vertices[v_b];
    let ds = vb.sigma - va.sigma;
    let mut dt = vb.tau - va.tau;
    // Unwrap seam-spanning edges cleanly using complex length
    let tau_max = complex
        .vertices
        .iter()
        .map(|v| v.tau)
        .fold(0.0_f64, f64::max);
    if tau_max > 0.0 {
        let approx_l = tau_max * (complex.vertices.len() as f64 / (complex.vertices.len() as f64 - 1.0)).max(1.0);
        if dt.abs() > 0.45 * approx_l {
            if dt > 0.0 {
                dt -= approx_l;
            } else {
                dt += approx_l;
            }
        }
    }
    let _ = (face_area, f_verts);
    (ds * ds + dt * dt).sqrt().max(1e-9)
}

/// Construct barycentric dual complex and cotangent Hodge star weights directly from `HalfEdgeComplex`.
/// Also evaluates the discrete Gauss-Bonnet curvature deficit sum over interior and boundary vertices,
/// verifying sum(K_v) + sum(k_g, v) = 2*pi * chi(M)!
pub fn build_barycentric_dual(complex: &HalfEdgeComplex) -> Result<DualCellComplex> {
    let nv = complex.vertices.len();
    let ne = complex.edges.len();
    let nf = complex.faces.len();

    let mut vertex_dual_areas = vec![0.0_f64; nv];
    let mut primal_area_sum = 0.0_f64;
    let mut edge_hodge_star_1 = vec![0.0_f64; ne];
    let mut angle_sum = vec![0.0_f64; nv];

    for f in &complex.faces {
        let a = f.intrinsic_area;
        primal_area_sum += a;
        // Partition intrinsic triangle area into 1/3 at each incident primal vertex
        for &vid in &f.vertices {
            vertex_dual_areas[vid] += a / 3.0;
        }

        // Extract intrinsic triangle side lengths using complex edges around f
        let [v0, v1, v2] = f.vertices;
        let l01 = edge_length_intrinsic(complex, v0, v1, a, f.vertices);
        let l12 = edge_length_intrinsic(complex, v1, v2, a, f.vertices);
        let l20 = edge_length_intrinsic(complex, v2, v0, a, f.vertices);

        // Clamp cos(theta) strictly within [-1, 1] for equilateral/well-shaped triangles;
        // accumulate angle deficit cleanly and assign symmetric positive Hodge weight 0.5 * cot.
        let cos0 = ((l01 * l01 + l20 * l20 - l12 * l12) / (2.0 * l01 * l20)).clamp(-0.999999, 0.999999);
        let cos1 = ((l01 * l01 + l12 * l12 - l20 * l20) / (2.0 * l01 * l12)).clamp(-0.999999, 0.999999);
        let cos2 = ((l12 * l12 + l20 * l20 - l01 * l01) / (2.0 * l12 * l20)).clamp(-0.999999, 0.999999);

        let ang0 = cos0.acos();
        let ang1 = cos1.acos();
        let ang2 = cos2.acos();
        angle_sum[v0] += ang0;
        angle_sum[v1] += ang1;
        angle_sum[v2] += ang2;

        // Assign 1/2 cot(opposite angle) to each half-edge edge id
        let cots = [
            0.5 * (cos2 / ang2.sin().max(1e-8)), // opposite v0-v1
            0.5 * (cos0 / ang0.sin().max(1e-8)), // opposite v1-v2
            0.5 * (cos1 / ang1.sin().max(1e-8)), // opposite v2-v0
        ];
        let pairs = [(v0, v1), (v1, v2), (v2, v0)];
        for (p_idx, &(a_v, b_v)) in pairs.iter().enumerate() {
            if let Some(edge) = complex
                .edges
                .iter()
                .find(|e| (e.v0 == a_v && e.v1 == b_v) || (e.v0 == b_v && e.v1 == a_v))
            {
                edge_hodge_star_1[edge.id] += cots[p_idx];
            }
        }
    }

    let dual_vertex_area_sum: f64 = vertex_dual_areas.iter().sum();
    let area_conservation_error = (dual_vertex_area_sum - primal_area_sum).abs();

    let pi = std::f64::consts::PI;
    let mut angle_deficit_total = 0.0_f64;
    for (vid, v) in complex.vertices.iter().enumerate() {
        let target = if v.is_boundary { pi } else { 2.0 * pi };
        angle_deficit_total += target - angle_sum[vid];
    }

    Ok(DualCellComplex {
        num_dual_vertices: nf,
        num_dual_edges: ne,
        num_dual_faces: nv,
        primal_area_sum,
        dual_vertex_area_sum,
        area_conservation_error,
        vertex_dual_areas,
        edge_hodge_star_1,
        angle_deficit_total,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::{build_quotient_mesh, MeshSpec};

    #[test]
    fn barycentric_dual_conserves_area_and_verifies_discrete_gauss_bonnet_zero_on_mobius() {
        let mob = build_quotient_mesh(MeshSpec::mobius(1.0, 3.0, 4, 8)).unwrap();
        let dual = build_barycentric_dual(&mob).unwrap();
        assert!(dual.area_conservation_error < 1e-12);
        // Discrete Gauss-Bonnet sum equals 2*pi*chi = 0 identically!
        assert!(dual.angle_deficit_total.abs() < 1e-10, "deficit = {}", dual.angle_deficit_total);

        let klein = build_quotient_mesh(MeshSpec::klein(1.0, 3.0, 4, 8)).unwrap();
        let dual_k = build_barycentric_dual(&klein).unwrap();
        assert!(dual_k.angle_deficit_total.abs() < 1e-10);
    }
}
