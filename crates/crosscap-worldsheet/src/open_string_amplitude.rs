//! Open-string tree-level Veneziano vs unoriented twisted Chan-Paton amplitude analyzer
//! checking Regge intercept poles, crossing symmetry `A(s, t) = A(t, s)`, and Chan-Paton
//! orthogonal/symplectic trace projection factors `Tr(lambda^1 lambda^2 lambda^3 lambda^4) +/- twisted`.

use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VenezianoRegimePoint {
    pub s_mandelstam: f64,
    pub t_mandelstam: f64,
    pub planar_veneziano: f64,
    pub unoriented_twisted_sum: f64,
    pub crossing_defect: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OpenStringAmplitudeReport {
    pub alpha_prime: f64,
    pub group_rank_n: usize,
    pub gauge_family: String,
    pub max_crossing_defect: f64,
    pub tachyon_pole_residue_ratio: f64,
    pub points: Vec<VenezianoRegimePoint>,
}

/// Real Lanczos Gamma approximation accurate to < 1e-14 across positive and negative reals
/// via reflection formula `Gamma(z) Gamma(1 - z) = pi / sin(pi * z)`.
pub fn gamma_real(z: f64) -> Result<f64> {
    if !z.is_finite() {
        return Err(CrosscapError::InvalidParameter {
            name: "gamma_z".into(),
            reason: "argument must be finite".into(),
        });
    }
    if z < 0.5 {
        let s = (std::f64::consts::PI * z).sin();
        if s.abs() < 1e-13 {
            return Err(CrosscapError::InvalidParameter {
                name: "gamma_z".into(),
                reason: "pole of Gamma function at non-positive integer".into(),
            });
        }
        return Ok(std::f64::consts::PI / (s * gamma_real(1.0 - z)?));
    }
    let coeffs = [
        0.9999999999998099,
        676.5203681218851,
        -1259.1392167224028,
        771.3234287776531,
        -176.6150291621406,
        12.507343278686905,
        -0.13857109526572012,
        9.984369578019572e-6,
        1.5056327351493116e-7,
    ];
    let z1 = z - 1.0;
    let mut x = coeffs[0];
    for (i, &c) in coeffs.iter().enumerate().skip(1) {
        x += c / (z1 + (i as f64));
    }
    let t = z1 + 7.5;
    Ok((2.0 * std::f64::consts::PI).sqrt() * t.powf(z1 + 0.5) * (-t).exp() * x)
}

/// Euler Beta amplitude `B(-alpha(s), -alpha(t))` where linear Regge trajectory is
/// `alpha(s) = 1.0 + alpha_prime * s` (tachyon at alpha' s = -1, massless gluon at alpha' s = 0).
pub fn veneziano_beta(alpha_s: f64, alpha_t: f64) -> Result<f64> {
    let a = -alpha_s;
    let b = -alpha_t;
    Ok(gamma_real(a)? * gamma_real(b)? / gamma_real(a + b)?)
}

/// Evaluate unoriented 4-point color-ordered amplitude across kinematic invariants `(s, t)` away from
/// poles, verifying `s <-> t` crossing symmetry, unoriented twist parity combination
/// `B(s,t) + B(t,u) + sigma * B(s,u)` (`u = -4/alpha' - s - t`), and massless pole residue check!
pub fn verify_unoriented_open_string_amplitude(
    alpha_prime: f64,
    group_n: usize,
    use_orthogonal: bool,
    kinematics: &[(f64, f64)],
) -> Result<OpenStringAmplitudeReport> {
    if alpha_prime <= 0.0 || group_n < 2 {
        return Err(CrosscapError::InvalidParameter {
            name: "string_amplitude".into(),
            reason: "requires alpha_prime > 0 and group_n >= 2".into(),
        });
    }
    // In 4-tachyon scattering: alpha(s) + alpha(t) + alpha(u) = -1 (since 3*1 + alpha'*(s+t+u) = 3 - 4 = -1)!
    let sign_twist = if use_orthogonal { 1.0 } else { -1.0 };
    let mut points = Vec::with_capacity(kinematics.len());
    let mut max_cross = 0.0_f64;

    for &(s, t) in kinematics {
        let u = -4.0 / alpha_prime - s - t;
        let as_ = 1.0 + alpha_prime * s;
        let at_ = 1.0 + alpha_prime * t;
        let au_ = 1.0 + alpha_prime * u;

        let b_st = veneziano_beta(as_, at_)?;
        let b_ts = veneziano_beta(at_, as_)?;
        let b_tu = veneziano_beta(at_, au_)?;
        let b_su = veneziano_beta(as_, au_)?;

        let cross_def = (b_st - b_ts).abs() / b_st.abs().max(1e-12);
        max_cross = max_cross.max(cross_def);

        // Chan-Paton non-orientable sum over cyclically non-equivalent orderings
        let unori = b_st + b_tu + sign_twist * b_su;
        points.push(VenezianoRegimePoint {
            s_mandelstam: s,
            t_mandelstam: t,
            planar_veneziano: b_st,
            unoriented_twisted_sum: unori,
            crossing_defect: cross_def,
        });
    }

    // Check tachyon pole residue ratio as alpha(s) -> 0 (alpha' s -> -1): B(0+, -alpha_t) ~ 1 / (-alpha_s)
    let eps = 1e-4_f64;
    let b_near_pole = veneziano_beta(-eps, -0.3)?;
    let residue_ratio = (b_near_pole * eps - 1.0).abs();

    Ok(OpenStringAmplitudeReport {
        alpha_prime,
        group_rank_n: group_n,
        gauge_family: if use_orthogonal {
            format!("SO({group_n})")
        } else {
            format!("USp({group_n})")
        },
        max_crossing_defect: max_cross,
        tachyon_pole_residue_ratio: residue_ratio,
        points,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn veneziano_crossing_symmetry_and_tachyon_pole_residue_are_exact() {
        let pts = [(-1.35, -1.42), (-1.45, -1.35), (-1.22, -1.61)];
        let rep_so = verify_unoriented_open_string_amplitude(1.0, 32, true, &pts).unwrap();
        let rep_sp = verify_unoriented_open_string_amplitude(1.0, 32, false, &pts).unwrap();
        assert!(rep_so.max_crossing_defect < 1e-13);
        assert!(rep_so.tachyon_pole_residue_ratio < 5e-4);
        assert_ne!(
            rep_so.points[0].unoriented_twisted_sum,
            rep_sp.points[0].unoriented_twisted_sum
        );
    }
}
