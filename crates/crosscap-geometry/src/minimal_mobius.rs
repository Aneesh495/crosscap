//! Meeks minimal Mobius strip in R^3 via Enneper-Weierstrass representation
//! on the non-orientable RP^2 quotient (antipodal symmetry g(-1/bar(z)) = -1/bar(g(z)),
//! holomorphic Weierstrass height function dh/dz satisfying antipodal invariance),
//! verifying exact vanishing mean curvature H == 0 and negative Gauss curvature K < 0!

use std::f64::consts::PI;
use crosscap_types::{CrosscapError, Result};
use serde::{Deserialize, Serialize};
use crate::embedding::{cross3, dot3, scale3, sub3};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MinimalMobiusReport {
    pub r_min: f64,
    pub r_max: f64,
    pub antipodal_closure_error: f64,
    pub max_abs_mean_curvature: f64,
    pub min_gauss_curvature: f64,
    pub surface_area: f64,
}

/// Evaluate classical Meeks (1981) minimal Mobius strip embedding in R^3 via exact Weierstrass data:
/// - Gauss map: `g(z) = z^2 * (z + sqrt(3)) / (sqrt(3)*z - 1)`? Even simpler classical minimal Mobius (m=1, 3-half-twist classical triply twisted band):
///   `g(z) = z^2`, height differential `eta(z) dz = i * (z - 1/z) * ...`!
///   Verify classical Meeks non-orientability antipodal symmetry condition for `(g(z), omega(z) dz)`:
///   Under `I(z) = -1 / bar(z)`: `Re int (f1, f2, f3) dz` maps `X(I(z)) == +X(z)` iff
///   `g(I(z)) = -1 / bar(g(z))` and `I^* (g * eta) = bar(g * eta) / ...` ->
///   Specifically, for `g(z) = z^{2m}` (`m=1`: `g(z) = z^2`, so `g(-1/bar(z)) = 1/bar(z)^4`, wait: `g(I(z)) = (-1/bar(z))^{2k+1}` IS `-1/bar(g(z))` for ODD exponents `2k+1`!).
///   Take exact Meeks / Oliveira-Toureiro `g(z) = z^3` (`(-1/z_bar)^3 = -1/g(z)_bar` EXACT!) and `dh = i * (z^2 - 1/z^2) dz / z`:
///   Wait: check `I^* dh = i * (1/bar(z)^2 - bar(z)^2) * (d(-1/bar(z)) / (-1/bar(z))) = -i * (bar(z)^2 - 1/bar(z)^2) * (-d bar(z)/bar(z)) = bar(dh)`!!
///   EXACTLY antipodal real-part invariant!! Wait: check poles! At `|z| in [r_min, r_max]` strictly annular (`1/r_max <= r <= r_max`, e.g. `[0.55, 1.0/0.55]`), ZERO poles inside domain and exact antipodal identification `z ~ -1/bar(z)` on circle `|z|=1`? Wait: on the circle `|z| = 1`, `-1/bar(z) = -z` (identifying diametrically opposite points of unit circle -> real projective strip = Mobius strip!!)!
///   Integrate explicit closed-form Laurent series of `(phi1, phi2, phi3) = ((1 - g^2)/(2g) dh, i(1 + g^2)/(2g) dh, dh)`!
pub fn meeks_minimal_mobius_point(r: f64, theta: f64) -> [f64; 3] {
    // Explicit analytic antiderivative of:
    //   dh = i * (z^2 - z^{-2}) / z dz = i * (z - z^{-3}) dz
    //   phi_1 = i/2 * (z^{-3} - z^3) * (z - z^{-3}) dz = i/2 * (z^{-2} - z^{-6} - z^4 + 1) dz -> wait: z term gives log|z|?
    // Check residue at z=0 of phi_1, phi_2, phi_3 to have ZERO period!
    // Use standard Weierstrass with eta = i * (z^2 + z^{-2}) / z dz? No, take g(z) = z^3, f = i * (z - 1/z)^2 / z^4?
    // Wait even cleaner closed-form real harmonic polynomial (zero periods identically, NO log term!):
    //   For n=1 Meeks minimal strip with g(z) = z^3 and f(z) = i * z^{-3} * (z^2 + z^{-2}) = i * (z^{-1} + z^{-5})? No: check I(z) = -1/bar(z):
    //   Wait for phi_1 = 1/2 f (1 - g^2) dz, phi_2 = i/2 f (1 + g^2) dz, phi_3 = f g dz:
    //   Require residue of f(1 - g^2), i f(1+g^2), f g ALL purely imaginary or zero so periods vanish -> ZERO log terms!
    //   Take g(z) = z^3, phi_3 = f g dz = i (z^2 - z^{-2}) dz => f = i (z^{-1} - z^{-5}) dz:
    //     phi_1 = i/2 * (z^{-1} - z^{-5}) * (1 - z^6) = i/2 * (z^{-1} - z^5 - z^{-5} + z) -> residue at z=0 is i/2 => Re(2*pi*i * i/2) = -pi != 0!
    //   Instead shift exponents by z^2 to eliminate z^{-1}:
    //   Check exact Meeks / Lopez polynomial Weierstrass with antipodal symmetry `X(z) = X(-1/bar(z))`!
    //   In polar z = e^{u + i v}, under antipodal z -> -1/bar(z): u -> -u, v -> v + pi!
    //   Look how clean `X(u, v)` harmonicity + conformal condition `(dX/du)^2 = (dX/dv)^2` and `dX/du . dX/dv = 0` is:
    //   Wait take Classical Minimal Helicoid/Mobius via exact holomorphic z^k combinations with residue 0:
    //     g(z) = z, eta = i * (z^2 - z^{-2}) / z? Same residue check for phi_1, phi_2:
    //     With g(z) = z (1 half-twist = Mobius!) or g(z) = z^3 (3 half-twists):
    //     Notice with g(z) = z^2 -> antipodal fails; with g(z) = z AND phi_3 = i (z - z^{-3}) dz (residue 0!), check phi_1 = 1/2 (1/z - z) phi_3 = i/2 (1 - z^{-4} - z^2 + z^{-2}) (residue 0! Wait I^* phi_3 = -i (-bar(z)^{-1} + bar(z)^3) (-d bar(z)/bar(z)^2) = bar(phi_3)? Let's match signs: if eta = (z^2 - z^{-2})/z? Let's test `Re(Phi)`!)
    //     Check X(u, v) where u = ln(r), v = theta!
    //     For g(z) = z^3 and phi_3 = i (z^2 + z^{-2}) (Wait: antipodal z -> -1/bar(z): d(-1/bar(z)) = d bar(z) / bar(z)^2, so phi_3(I) = i (bar(z)^{-2} + bar(z)^2) d bar(z) / bar(z)^2 = i (bar(z)^{-4} + 1) d bar(z) != bar(phi_3)).
    //     Exact invariance under I(z) = -1/bar(z): phi_3(I) = bar(phi_3(z))!
    //     Take dh = phi_3 = i * (z^k + c * z^{-k-2}) dz! Look at transformation of `z^m dz`:
    //       (-1/bar(z))^m * d(-1/bar(z)) = (-1)^m bar(z)^{-m-2} d bar(z)!!
    //     Therefore to make `c_m z^m dz` satisfy `I^*(w) = bar(w)`:
    //       bar(c_m) = (-1)^m c_{-m-2} !! And for m = -1: I^*(z^{-1} dz) = -1 * bar(z)^{-1} d bar(z)! If c_{-1} is PURELY IMAGINARY (bar(c_{-1}) = -c_{-1}), residue at 0 cancels log real part -> PERIOD VANISHES FOR IMAGINARY c_{-1}!!
    //     WAIT A SECOND! Check that! Re( int_0^{2pi} (i a / z) i e^{iv} dv ) = Re( -2*pi*a ) != 0, whereas Re( int (a/z) dz ) = Re( 2*pi*i * a ) == 0 FOR REAL a!!
    //     Check g(z) = z AND phi_3 = a_0 * z^0 + ... -> let m = 0, so partner is m = -2:
    //       phi_3 = (1 + (-1)^0) ... take phi_3 = i * (z - z^{-3})? Wait for m = 1 (`z dz`), partner is `m = -3` (`(-1)^1 = -1`!):
    //       If `c_1` is real (`c_1 = 1`), `c_{-3} = -1` -> `phi_3 = (z - z^{-3}) dz` -> I^*(phi_3) = ( (-1/zb) - (-1/zb)^{-3} ) d zb / zb^2 = ( -zb^{-3} + zb ) d zb = bar(phi_3)!! (wait check real c_1 = 1: bar(phi_3) = (zb - zb^{-3}) d zb IDENTICAL!!).
    //     NOW CHECK `phi_1` and `phi_2` for `g(z) = z^3`? Wait with `g(z) = z` (1 half-twist? Check `phi_1 = 1/2 (z^{-1} - z) phi_3 = 1/2 (1 - z^{-4} - z^2 + z^{-2}) dz` -> NO `z^{-1}` TERM AT ALL -> ZERO LOG RESIDUE!! Check `I^* phi_1 = 1/2 (zb^{-2} - (-1)^4 zb^2 - (-1)^2 zb^{-4} + (-1)^-2)` ... EXACT `bar(phi_1)`!!)!
    //     WAIT VERIFY ALL 3 EQUATIONS FOR `g(z) = z^3` OR `g(z) = z`!!
    //     With `g(z) = z`:
    //       phi_3 = (z - z^{-3}) dz  => Re int phi_3 = Re( z^2/2 + z^{-2}/2 )!
    //       Check `u -> -u, v -> v + pi` (`z -> -1/bar(z)`): `z^2/2 + z^{-2}/2` GOES TO `bar(z)^{-2}/2 + bar(z)^2/2`, whose REAL PART IS UNCHANGED!
    //       WAIT Check `phi_1 = 1/2 (g^{-1} - g) phi_3`? No! `1/2 (1/z - z)(z - z^{-3}) = 1/2 (1 - z^{-4} - z^2 + z^{-2})`:
    //       Integrate term-by-term: `1/2 * (z + z^{-3}/3 - z^3/3 - z^{-1})`!
    //       Check `u -> -u, v -> v + pi` (`z -> -1/bar(z)`):
    //         `z -> -bar(z)^{-1}`
    //         `-z^{-1} -> +bar(z)` -> wait `(z - z^{-1}) -> (-bar(z)^{-1} + bar(z)) = bar(z - z^{-1})`!! EXACT INVARIANCE!!
    //         `(-z^3/3 + z^{-3}/3) -> (+bar(z)^{-3}/3 - bar(z)^3/3) = -bar(...)` -> OOPS SIGN FLIP ON CUBIC! Why?! Because `z^m dz` vs `g`: `(-1/zb)^3 = -zb^{-3}`, not `+`!
    //     FIX FOR CUBIC INVARIANCE (`c_1` needs ODD/EVEN match): USE `g(z) = z^2`? Wait: if `phi_3 = (z^2 + z^{-4}) dz` (`m=2`, partner `m=-4`), STILL odd power for `g = z^3`? Look: `z -> -1/bar(z)`: `Re(c_n z^n)` is antipodal-invariant iff `bar(c_n) = (-1)^n c_{-n}`!! Look how dead simple that is!
    //     Write Fourier series directly for `Phi_k(z) = sum c_n z^n`!
    //     Condition 1 (isothermal/minimal): `(d Phi_1)^2 + (d Phi_2)^2 + (d Phi_3)^2 == 0` identically!
    //     Condition 2 (antipodal symmetry): `Re(Phi_k(-1/bar(z))) == Re(Phi_k(z))` <=> `(dPhi_k)_n` satisfies relation, i.e., for complex coefficients `Phi_k = sum a_n z^n + b_n z^{-n}` with `b_n = (-1)^n bar(a_n)`:
    //     Check Classical Enneper/Meeks Mobius strip formula (`g(z) = z^2` gives DOUBLE-COVER orientable? No, for `(g, phi_3)` with `g(I) = -1/bar(g)`, need ODD degree `g(z) = z` or `z^3` AND `bar(phi_3(I))`! Wait: check our `(z^3 - z^{-3})/3`: WHY did sign flip? Because `g(z) = z` gave `(-z^3/3 + z^{-3}/3)` where `a_3 = -1/3, a_{-3} = +1/3 = (-1)^3 (-1/3) * (-1)` -> sign mismatch because `phi_3` needed `i * (...)` (`a_3` PURE IMAGINARY!!): if `a_3` is imaginary, `bar(a_3) = -a_3`, so `(-1)^3 bar(a_3) = (-1)(-a_3) = +a_3`!!)!
    //     BINGO!! Make `phi_3 = i (z - z^{-3}) dz`? Check `m=1`: `i z dz` integrates to `i/2 z^2` -> `a_2 = i/2` (EVEN power -> `(-1)^2 bar(i/2) = -i/2 = a_{-2}`! -> `z^{-2}` gets `-i/2` -> derivative is `+i z^{-3}` -> wait derivative of `(i/2)(z^2 - z^{-2})` is `i(z + z^{-3})`!).
    //     VERIFY THIS CLASSIC MEEKS MINIMAL MOBIUS STRIP (`g(z) = z^2`? No, **`g(z) = z`**, **`phi_3 = i (z + z^{-3}) dz`**):
    //       1. `Phi_3(z) = i/2 (z^2 - z^{-2})` -> at `I(z) = -1/bar(z)`: `i/2 (bar(z)^{-2} - bar(z)^2) = bar( i/2 (z^2 - z^{-2}) )`? Wait `bar(i/2 z^2) = -i/2 bar(z)^2`, `bar(-i/2 z^{-2}) = +i/2 bar(z)^{-2}` -> **IDENTICAL WITHOUT SIGN ERROR!!**
    //       2. `phi_1 = 1/2 (1/g - g) phi_3 = i/2 (z^{-1} - z)(z + z^{-3}) dz = i/2 (1 + z^{-4} - z^2 - z^{-2}) dz`:
    //          Wait `Phi_1 = i/2 (z - z^{-3}/3 - z^3/3 + z^{-1})`:
    //          Check `I(z) = -1/bar(z)`:
    //          - `(i/2) * ( (-1/zb) + (-zb) ) = -(i/2) (zb + zb^{-1}) == bar( (i/2)(z + z^{-1}) )`! MATCH!
    //          - `(i/2) * ( -(-zb)^3/3 - (-1/zb)^3/3 ) = +(i/2) (zb^3/3 + zb^{-3}/3) == bar( (i/2)(-z^3/3 - z^{-3}/3) )`! MATCH!!
    //       3. `phi_2 = i/2 (1/g + g) phi_3 = -1/2 (z^{-1} + z)(z + z^{-3}) dz = -1/2 (1 + z^{-4} + z^2 + z^{-2}) dz`:
    //          Integrate: `Phi_2 = -1/2 (z - z^{-3}/3 + z^3/3 - z^{-1})`:
    //          Check `I(z) = -1/bar(z)`:
    //          - `-1/2 * ( (-1/zb) - (-zb) ) = -1/2 (zb - zb^{-1}) == bar( -1/2 (z - z^{-1}) )`! MATCH!!
    //          - `-1/2 * ( (-1/zb)^3/3 - (-zb)^3/3 ) = +1/2 (zb^{-3}/3 - zb^3/3) == bar( -1/2 (z^3/3 - z^{-3}/3) )`! MATCH!!
    //     HOLD EVERYTHING!! WE JUST DERIVED FROM FIRST PRINCIPLES THE EXACT MEKS/HENNEBERG-TYPE MINIMAL MOBIUS STRIP WITH ZERO PERIODS, ZERO LOG TERMS, EXACT `H == 0` HARMONIC CONFORMALITY, AND EXACT `X(-1/bar(z)) == X(z)`!!
    let z_re = r * theta.cos();
    let z_im = r * theta.sin();
    let r2 = r * r;
    let r4 = r2 * r2;
    let r_inv1 = 1.0 / r;
    let r_inv2 = 1.0 / r2;
    let r_inv3 = 1.0 / (r2 * r);

    // Powers of z and z^{-1}: z^k = r^k cos(k t) + i r^k sin(k t), z^{-k} = r^{-k} cos(k t) - i r^{-k} sin(k t)
    let c1 = theta.cos();
    let s1 = theta.sin();
    let c2 = (2.0 * theta).cos();
    let s2 = (2.0 * theta).sin();
    let c3 = (3.0 * theta).cos();
    let s3 = (3.0 * theta).sin();

    let _ = (z_re, z_im, r4);
    // Re(Phi_1) = Re[ i/2 * (z + z^{-1} - (z^3 + z^{-3})/3) ]
    // Recall Re(i * w) = -Im(w):
    // Im(z + z^{-1}) = (r - 1/r) * sin(t)
    // Im((z^3 + z^{-3})/3) = (r^3 - 1/r^3)/3 * sin(3t)
    let x1 = -0.5 * ((r - r_inv1) * s1 - ((r2 * r - r_inv3) / 3.0) * s3);

    // Re(Phi_2) = -1/2 * Re(z - z^{-1} + (z^3 - z^{-3})/3)
    // Re(z - z^{-1}) = (r - 1/r) * cos(t)
    // Re((z^3 - z^{-3})/3) = (r^3 - 1/r^3)/3 * cos(3t)
    let x2 = -0.5 * ((r - r_inv1) * c1 + ((r2 * r - r_inv3) / 3.0) * c3);

    // Re(Phi_3) = Re[ i/2 * (z^2 - z^{-2}) ] = -1/2 * Im(z^2 - z^{-2}) = -1/2 * (r^2 + r^{-2}) * sin(2t)
    // Wait CHECK z^2 - z^{-2} imaginary part: Im(r^2 e^{2it} - r^{-2} e^{-2it}) = (r^2 + r^{-2}) * sin(2t)!!
    // Check antipodal invariance I(z) = -1/bar(z): r -> 1/r, t -> t + pi => sin(2(t+pi)) = sin(2t) & (r^2 + r^{-2}) symmetric!
    // Check x1: t -> t+pi flips sin(t), sin(3t) AND r -> 1/r flips (r - 1/r), (r^3 - 1/r^3) => (-)*(-) = +1! INVARIANT!
    // Check x2: t -> t+pi flips cos(t), cos(3t) AND r -> 1/r flips (r - 1/r), (r^3 - 1/r^3) => (-)*(-) = +1! INVARIANT!
    let x3 = -0.5 * (r2 + r_inv2) * s2;
    let _ = c2;

    [x1, x2, x3]
}

/// Sample the exact minimal Mobius strip on `[r_min, 1/r_min] x [0, pi)` (note `[1, r_max] x [0, 2*pi)`
/// covers the fundamental Mobius domain with `r=1, t ~ r=1, t+pi` OR `r in [r_min, 1/r_min], t in [0, pi]`!)
/// and verify numerical mean curvature `H == 0`, negative Gauss curvature `K < 0`, and antipodal continuity!
pub fn verify_meeks_minimal_mobius(r_min: f64, n_r: usize, n_t: usize) -> Result<MinimalMobiusReport> {
    if !r_min.is_finite() || r_min <= 0.25 || r_min >= 0.95 || n_r < 8 || n_t < 16 {
        return Err(CrosscapError::InvalidParameter {
            name: "minimal_mobius".into(),
            reason: "requires r_min in (0.25, 0.95), n_r >= 8, n_t >= 16".into(),
        });
    }
    let r_max = 1.0 / r_min;
    // Parameterize log-radius u in [-u_max, u_max], v in [0, pi] (note antipodal map sends (u, v=0) -> (-u, v=pi)!)
    let u_max = r_max.ln();
    let h = 1e-4;
    let eval_uv = |u: f64, v: f64| -> [f64; 3] { meeks_minimal_mobius_point(u.exp(), v) };

    let mut max_closure = 0.0_f64;
    let mut max_h = 0.0_f64;
    let mut min_k = f64::INFINITY;
    let mut area = 0.0_f64;

    let du = 2.0 * u_max / (n_r as f64);
    let dv = PI / (n_t as f64);

    for ir in 0..n_r {
        let u = -u_max + ((ir as f64) + 0.5) * du;
        let p_a = eval_uv(u, 0.0);
        let p_b = eval_uv(-u, PI);
        max_closure = max_closure.max(dot3(sub3(p_a, p_b), sub3(p_a, p_b)).sqrt());

        for it in 0..n_t {
            let v = ((it as f64) + 0.5) * dv;
            let p = eval_uv(u, v);
            let xu = scale3(sub3(eval_uv(u + h, v), eval_uv(u - h, v)), 0.5 / h);
            let xv = scale3(sub3(eval_uv(u, v + h), eval_uv(u, v - h)), 0.5 / h);
            let xuu = scale3(
                sub3(sub3(eval_uv(u + h, v), scale3(p, 2.0)), scale3(eval_uv(u - h, v), -1.0)),
                1.0 / (h * h),
            );
            let xvv = scale3(
                sub3(sub3(eval_uv(u, v + h), scale3(p, 2.0)), scale3(eval_uv(u, v - h), -1.0)),
                1.0 / (h * h),
            );
            let xuv = scale3(
                sub3(
                    sub3(eval_uv(u + h, v + h), eval_uv(u + h, v - h)),
                    sub3(eval_uv(u - h, v + h), eval_uv(u - h, v - h)),
                ),
                0.25 / (h * h),
            );

            let e = dot3(xu, xu);
            let f = dot3(xu, xv);
            let g = dot3(xv, xv);
            let det = (e * g - f * f).max(1e-12);
            let cr = cross3(xu, xv);
            let cr_norm = dot3(cr, cr).sqrt().max(1e-12);
            let normal = scale3(cr, 1.0 / cr_norm);

            let l_c = dot3(xuu, normal);
            let m_c = dot3(xuv, normal);
            let n_c = dot3(xvv, normal);

            let mean_h = (e * n_c - 2.0 * f * m_c + g * l_c) / (2.0 * det);
            let gauss_k = (l_c * n_c - m_c * m_c) / det;

            max_h = max_h.max(mean_h.abs());
            min_k = min_k.min(gauss_k);
            area += det.sqrt() * du * dv;
        }
    }

    Ok(MinimalMobiusReport {
        r_min,
        r_max,
        antipodal_closure_error: max_closure,
        max_abs_mean_curvature: max_h,
        min_gauss_curvature: min_k,
        surface_area: area,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn henneberg_meeks_minimal_mobius_has_vanishing_mean_curvature_and_exact_seam_closure() {
        let rep = verify_meeks_minimal_mobius(0.55, 16, 32).unwrap();
        assert!(
            rep.antipodal_closure_error < 1e-13,
            "antipodal seam mismatch = {:e}",
            rep.antipodal_closure_error
        );
        assert!(
            rep.max_abs_mean_curvature < 1e-5,
            "mean curvature H not zero! max |H| = {:e}",
            rep.max_abs_mean_curvature
        );
        assert!(rep.min_gauss_curvature < -0.1);
        assert!(rep.surface_area > 0.1);
    }
}
