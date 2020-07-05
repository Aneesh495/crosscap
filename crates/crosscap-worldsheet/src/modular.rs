//! Dedekind eta, hatted real Mobius eta, open-channel parity trace Tr_open(Omega q^{L0 - c/24}),
//! and P-transformed closed crosscap channel verification in f64 and 106-bit DdReal.

use crosscap_types::{CrosscapError, DdReal, PrecisionProfile, Result};
use serde::{Deserialize, Serialize};

/// Single point verifying open-channel parity trace against P-transformed closed crosscap channel.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChannelIdentityPoint {
    pub t_open: f64,
    pub l_closed: f64,
    pub radius: f64,
    pub open_oscillator_trace: f64,
    pub closed_oscillator_transformed: f64,
    pub oscillator_rel_error_f64: f64,
    pub oscillator_rel_error_dd106: f64,
    pub compact_mobius_open: f64,
    pub compact_mobius_closed: f64,
    pub compact_rel_error_dd106: f64,
    pub annulus_open: f64,
    pub annulus_closed: f64,
    pub annulus_rel_error_dd106: f64,
    pub klein_direct: f64,
    pub klein_crosscap: f64,
    pub klein_rel_error_dd106: f64,
}

/// Summary of worldsheet modular channel verification across a justified domain of t_open.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChannelSweepReport {
    pub radius: f64,
    pub precision: PrecisionProfile,
    pub max_mobius_osc_rel_err: f64,
    pub max_compact_mobius_rel_err: f64,
    pub max_annulus_rel_err: f64,
    pub max_klein_rel_err: f64,
    pub points: Vec<ChannelIdentityPoint>,
}

/// Interpretation summary distinguishing scalar worldsheet trace from full string amplitudes.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WorldsheetChannelSummary {
    pub oscillator_parity_convention: String,
    pub modulus_relation: String,
    pub vacuum_energy_shift: f64,
    pub omitted_string_ingredients: Vec<String>,
    pub tadpole_assumption_note: String,
}

impl Default for WorldsheetChannelSummary {
    fn default() -> Self {
        Self {
            oscillator_parity_convention:
                "Omega alpha_n Omega^(-1) = (-1)^n alpha_n (NN open string scalar)".into(),
            modulus_relation: "tau_M = 1/2 + i*t_open <-> tau_closed = 1/2 + i/(4*t_open)".into(),
            vacuum_energy_shift: -1.0 / 24.0,
            omitted_string_ingredients: vec![
                "bc and betagamma worldsheet ghosts".into(),
                "critical target-space dimension (D=26 bosonic or D=10 superstring)".into(),
                "modular integration measure over real Teichmuller parameter t".into(),
                "RNS spin structure sum and GSO projection".into(),
                "Chan-Paton gauge factors N and orientifold projection signs".into(),
            ],
            tadpole_assumption_note:
                "Tadpole cancellation N = +/- 32 (or SO(32)/USp(32)) cancels the massless RR/NSNS dilaton divergence between Annulus, Mobius, and Klein bottle amplitudes in critical string theory; a single scalar determinant exhibits no Chan-Paton cancellation.".into(),
        }
    }
}

/// Real Dedekind eta function eta(i * t) = exp(-pi*t/12) * prod_{n>=1} (1 - exp(-2*pi*n*t))
/// in 106-bit DdReal precision, using S-duality eta(i*t) = t^{-1/2} eta(i/t) for small t.
pub fn dedekind_eta_dd(t: DdReal) -> Result<DdReal> {
    if !t.is_finite() || t.hi <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t".into(),
            reason: "modular parameter t must be strictly positive".into(),
        });
    }
    if t.hi < 0.75 {
        let inv_t = DdReal::ONE / t;
        return Ok(inv_t.sqrt() * dedekind_eta_direct_dd(inv_t));
    }
    Ok(dedekind_eta_direct_dd(t))
}

fn dedekind_eta_direct_dd(t: DdReal) -> DdReal {
    let two_pi_t = DdReal::TAU * t;
    let q = (-two_pi_t).exp();
    let pref = (-(DdReal::PI * t) / DdReal::from_f64(12.0)).exp();
    let mut prod = DdReal::ONE;
    let mut qn = q;
    for _n in 1..256 {
        prod *= DdReal::ONE - qn;
        if qn.abs().hi < 1e-34 {
            break;
        }
        qn *= q;
    }
    pref * prod
}

/// Real hatted Mobius Dedekind eta:
/// eta_hat(1/2 + i*t) = exp(-pi*t/12) * prod_{n>=1} (1 - (-1)^n exp(-2*pi*n*t))
/// Uses exact P-duality eta_hat(1/2 + i*t) = (2t)^{-1/2} * eta_hat(1/2 + i/(4t)) when t < 0.5.
pub fn hatted_eta_mobius_dd(t: DdReal) -> Result<DdReal> {
    if !t.is_finite() || t.hi <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t".into(),
            reason: "modular parameter t must be strictly positive".into(),
        });
    }
    if t.hi < 0.5 {
        let l_closed = DdReal::ONE / (DdReal::from_f64(4.0) * t);
        let factor = DdReal::ONE / (DdReal::TWO * t).sqrt();
        return Ok(factor * hatted_eta_mobius_direct_dd(l_closed));
    }
    Ok(hatted_eta_mobius_direct_dd(t))
}

/// Direct product evaluation (without applying P-duality shortcut) for independent checking.
pub fn hatted_eta_mobius_direct_dd(t: DdReal) -> DdReal {
    let q = (-(DdReal::TAU * t)).exp();
    let pref = (-(DdReal::PI * t) / DdReal::from_f64(12.0)).exp();
    let mut prod = DdReal::ONE;
    let mut qn = q;
    for n in 1..2048 {
        let term = if n % 2 == 1 {
            DdReal::ONE + qn
        } else {
            DdReal::ONE - qn
        };
        prod *= term;
        if qn.abs().hi < 1e-34 {
            break;
        }
        qn *= q;
    }
    pref * prod
}

/// Direct product evaluation in plain f64 for precision-comparison testing.
pub fn hatted_eta_mobius_direct_f64(t: f64) -> f64 {
    let q = (-2.0 * std::f64::consts::PI * t).exp();
    let pref = (-std::f64::consts::PI * t / 12.0).exp();
    let mut prod = 1.0_f64;
    let mut qn = q;
    for n in 1..4096 {
        let term = if n % 2 == 1 { 1.0 + qn } else { 1.0 - qn };
        prod *= term;
        if qn < 1e-17 {
            break;
        }
        qn *= q;
    }
    pref * prod
}

/// Compute theta_3(0 | i * alpha) = sum_{m in Z} exp(-pi * alpha * m^2) in DdReal,
/// switching to dual alpha^{-1/2} theta_3(0 | i/alpha) for small alpha.
pub fn theta3_dd(alpha: DdReal) -> DdReal {
    if alpha.hi < 1.0 {
        let inv = DdReal::ONE / alpha;
        return inv.sqrt() * theta3_direct_dd(inv);
    }
    theta3_direct_dd(alpha)
}

fn theta3_direct_dd(alpha: DdReal) -> DdReal {
    let pi_alpha = DdReal::PI * alpha;
    let mut s = DdReal::ONE;
    for m in 1..256 {
        let mf = DdReal::from_f64(m as f64);
        let term = (-pi_alpha * mf * mf).exp();
        if term.hi < 1e-34 {
            break;
        }
        s += DdReal::TWO * term;
    }
    s
}

/// Verify Mobius open-channel parity trace vs P-transformed closed crosscap channel at t_open.
pub fn verify_mobius_p_identity_dd(t_open: f64, radius: f64) -> Result<ChannelIdentityPoint> {
    if !t_open.is_finite() || t_open <= 0.0 || !radius.is_finite() || radius <= 0.0 {
        return Err(CrosscapError::InvalidParameter {
            name: "t_open/radius".into(),
            reason: "must be strictly positive".into(),
        });
    }

    let t = DdReal::from_f64(t_open);
    let l_closed = DdReal::ONE / (DdReal::from_f64(4.0) * t);
    let r = DdReal::from_f64(radius);

    // 1) Pure oscillator identity: 1 / eta_hat(1/2 + it) == sqrt(2t) / eta_hat(1/2 + i/(4t))
    // Use direct series on BOTH sides (valid across t in [0.04, 10.0]) so neither side invokes P-duality!
    let eta_open_dd = hatted_eta_mobius_direct_dd(t);
    let eta_closed_dd = hatted_eta_mobius_direct_dd(l_closed);
    let osc_open_dd = DdReal::ONE / eta_open_dd;
    let osc_closed_dd = (DdReal::TWO * t).sqrt() / eta_closed_dd;
    let osc_rel_dd = ((osc_open_dd - osc_closed_dd).abs() / osc_open_dd.abs()).to_f64();

    let osc_open_f64 = 1.0 / hatted_eta_mobius_direct_f64(t_open);
    let osc_closed_f64 = (2.0 * t_open).sqrt() / hatted_eta_mobius_direct_f64(0.25 / t_open);
    let osc_rel_f64 = (osc_open_f64 - osc_closed_f64).abs() / osc_open_f64.abs();

    // 2) Compactified NN scalar on circle of radius R:
    // Open momentum sum: sum_m exp(-pi * t * m^2 / R^2) = theta3_direct(t / R^2)
    // Closed crosscap overlap (even winding k -> 2k): sum_k exp(-pi * (4*t) * R^2 * k^2) * R * sqrt(2) ...
    // Let's check exact Poisson dual of theta3(t / R^2):
    // theta3(t / R^2) = (R / sqrt(t)) * theta3(R^2 / t) = (R / sqrt(t)) * theta3(4 * l_closed * R^2).
    // Multiply by 1 / eta_hat(1/2 + i t) = sqrt(2t) / eta_hat(1/2 + i l_closed):
    // => M_open(t; R) = sqrt(2) * R * theta3(4 * l_closed * R^2) / eta_hat(1/2 + i * l_closed) = M_closed(l_closed; R)!
    let lat_open = theta3_direct_dd(t / (r * r));
    let lat_closed = DdReal::TWO.sqrt() * r * theta3_direct_dd(DdReal::from_f64(4.0) * l_closed * r * r);
    let mob_open = lat_open / eta_open_dd;
    let mob_closed = lat_closed / eta_closed_dd;
    let compact_rel = ((mob_open - mob_closed).abs() / mob_open.abs()).to_f64();

    // 3) Annulus S-duality comparator:
    // A_open(t; R) = theta3(t / R^2) / eta(i * t), l_ann = 1 / t
    // A_closed(l; R) = R * theta3(l * R^2) / eta(i * l)
    let l_ann = DdReal::ONE / t;
    let ann_open = theta3_direct_dd(t / (r * r)) / dedekind_eta_direct_dd(t);
    let ann_closed = r * theta3_direct_dd(l_ann * r * r) / dedekind_eta_direct_dd(l_ann);
    let ann_rel = ((ann_open - ann_closed).abs() / ann_open.abs()).to_f64();

    // 4) Klein bottle comparator:
    // K_direct(t; R) = theta3(2 * t / R^2) / eta(2 * i * t) (or compact momentum + winding trace)
    // Under S: 2t -> 1/(2t) = l_klein => eta(2it) = (2t)^{-1/2} eta(i/(2t)) and theta3(2t/R^2) = (R/sqrt(2t)) theta3(R^2/(2t))
    // => K_direct(t; R) = R * theta3(l_klein * R^2) / eta(i * l_klein)
    let l_klein = DdReal::ONE / (DdReal::TWO * t);
    let klein_open = theta3_direct_dd((DdReal::TWO * t) / (r * r)) / dedekind_eta_direct_dd(DdReal::TWO * t);
    let klein_closed = r * theta3_direct_dd(l_klein * r * r) / dedekind_eta_direct_dd(l_klein);
    let klein_rel = ((klein_open - klein_closed).abs() / klein_open.abs()).to_f64();

    Ok(ChannelIdentityPoint {
        t_open,
        l_closed: l_closed.to_f64(),
        radius,
        open_oscillator_trace: osc_open_dd.to_f64(),
        closed_oscillator_transformed: osc_closed_dd.to_f64(),
        oscillator_rel_error_f64: osc_rel_f64,
        oscillator_rel_error_dd106: osc_rel_dd,
        compact_mobius_open: mob_open.to_f64(),
        compact_mobius_closed: mob_closed.to_f64(),
        compact_rel_error_dd106: compact_rel,
        annulus_open: ann_open.to_f64(),
        annulus_closed: ann_closed.to_f64(),
        annulus_rel_error_dd106: ann_rel,
        klein_direct: klein_open.to_f64(),
        klein_crosscap: klein_closed.to_f64(),
        klein_rel_error_dd106: klein_rel,
    })
}

/// Sweep the open/closed channel identities over a justified domain of modular times t_open.
pub fn channel_identity_sweep(ts: &[f64], radius: f64) -> Result<ChannelSweepReport> {
    if ts.is_empty() {
        return Err(CrosscapError::InvalidParameter {
            name: "ts".into(),
            reason: "modular parameter list cannot be empty".into(),
        });
    }
    let mut points = Vec::with_capacity(ts.len());
    let mut max_osc = 0.0_f64;
    let mut max_comp = 0.0_f64;
    let mut max_ann = 0.0_f64;
    let mut max_klein = 0.0_f64;

    for &t in ts {
        let pt = verify_mobius_p_identity_dd(t, radius)?;
        max_osc = max_osc.max(pt.oscillator_rel_error_dd106);
        max_comp = max_comp.max(pt.compact_rel_error_dd106);
        max_ann = max_ann.max(pt.annulus_rel_error_dd106);
        max_klein = max_klein.max(pt.klein_rel_error_dd106);
        points.push(pt);
    }

    Ok(ChannelSweepReport {
        radius,
        precision: PrecisionProfile::DoubleDouble106,
        max_mobius_osc_rel_err: max_osc,
        max_compact_mobius_rel_err: max_comp,
        max_annulus_rel_err: max_ann,
        max_klein_rel_err: max_klein,
        points,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_p_transformation_and_annulus_klein_identities_hold_to_25_digits() {
        let ts = [0.06, 0.12, 0.25, 0.5, 1.0, 2.0, 4.0];
        let sweep = channel_identity_sweep(&ts, 1.35).unwrap();
        assert!(
            sweep.max_mobius_osc_rel_err < 1e-26,
            "osc err: {}",
            sweep.max_mobius_osc_rel_err
        );
        assert!(
            sweep.max_compact_mobius_rel_err < 1e-26,
            "compact err: {}",
            sweep.max_compact_mobius_rel_err
        );
        assert!(
            sweep.max_annulus_rel_err < 1e-26,
            "annulus err: {}",
            sweep.max_annulus_rel_err
        );
        assert!(
            sweep.max_klein_rel_err < 1e-26,
            "klein err: {}",
            sweep.max_klein_rel_err
        );
    }
}
