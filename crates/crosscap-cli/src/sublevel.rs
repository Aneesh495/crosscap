//! Caller-defined lower-star filtration on a bounded combinatorial quotient.
use std::{fs::File, io::Read, path::Path};
use crosscap_topology::{build_quotient_mesh, compute_lower_star_betti_curve, MeshSpec};
use crosscap_types::{CrosscapError, Result};

const MAX_FIELD_BYTES: u64 = 1 << 20;

fn invalid(name: &str, reason: &str) -> CrosscapError {
    CrosscapError::InvalidParameter { name: name.into(), reason: reason.into() }
}

pub fn run(surface: &str, ns: usize, nt: usize, path: &Path,
           alternating: bool, flip_gauge: bool) -> Result<()> {
    if !(3..=64).contains(&ns) || !(3..=64).contains(&nt) {
        return Err(invalid("mesh_resolution", "both dimensions must be in 3..=64 for the sublevel CLI"));
    }
    let (label, mut spec) = match surface {
        "mobius" => ("mobius", MeshSpec::mobius(1.0, 2.5, ns, nt)),
        "annulus" => ("annulus", MeshSpec::annulus(1.0, 2.5, ns, nt)),
        "double-cover" => ("double_cover", MeshSpec::double_cover(1.0, 2.5, ns, nt)),
        "klein" => ("klein", MeshSpec::klein(1.0, 2.5, ns, nt)),
        _ => return Err(invalid("surface", "expected mobius, annulus, double-cover or klein")),
    };
    // Bound input allocation before parsing and reject partial output on error.
    let mut data = Vec::new();
    File::open(path)?.take(MAX_FIELD_BYTES + 1).read_to_end(&mut data)?;
    if data.len() as u64 > MAX_FIELD_BYTES {
        return Err(invalid("field", "JSON field exceeds one MiB"));
    }
    let values: Vec<f64> = serde_json::from_slice(&data)?;
    let rows = if surface == "klein" { ns } else { ns + 1 };
    if values.len() != rows * nt || values.iter().any(|v| !v.is_finite()) {
        return Err(invalid("field", "one finite number per canonical vertex is required"));
    }
    spec.alternating_diagonals = alternating;
    spec.flip_odd_column_gauge = flip_gauge;
    let mesh = build_quotient_mesh(spec)?;
    let curve = compute_lower_star_betti_curve(&mesh, &values)?;
    let report = serde_json::json!({
        "schema": "crosscap-custom-sublevel-v1",
        "coefficients": "F2",
        "filtration": "max_vertex",
        "surface": label,
        "n_sigma": ns,
        "n_tau": nt,
        "alternating_diagonals": alternating,
        "flip_odd_column_gauge": flip_gauge,
        "vertex_values": values,
        "curve": curve,
    });
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}
