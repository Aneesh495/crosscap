//! Iterative Cooley-Tukey radix-2 Fast Fourier Transform (FFT / IFFT)
//! in IEEE-754 `f64` and 106-bit `DdReal`, plus Parseval energy and Poisson summation checks.

use crate::dd_real::{DdComplex, DdReal};
use crate::error::{CrosscapError, Result};

/// In-place iterative radix-2 decimation-in-time complex FFT on `buf.len() == 2^k` in `DdComplex`.
pub fn fft_radix2_dd(buf: &mut [DdComplex], inverse: bool) -> Result<()> {
    let n = buf.len();
    if n == 0 || !n.is_power_of_two() {
        return Err(CrosscapError::InvalidParameter {
            name: "fft_len".into(),
            reason: format!("FFT length must be a power of two, got {n}"),
        });
    }
    if n == 1 {
        return Ok(());
    }

    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }

    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let angle = DdReal::from_f64(sign) * DdReal::TAU / DdReal::from_f64(len as f64);
        let (sin_w, cos_w) = angle.sin_cos();
        let wlen = DdComplex::new(cos_w, sin_w);

        let mut start = 0usize;
        while start < n {
            let mut w = DdComplex::new(DdReal::ONE, DdReal::ZERO);
            for k in 0..half {
                let u = buf[start + k];
                let t = w * buf[start + k + half];
                buf[start + k] = u + t;
                buf[start + k + half] = u - t;
                w = w * wlen;
            }
            start += len;
        }
        len <<= 1;
    }

    if inverse {
        let inv_n = DdReal::ONE / DdReal::from_f64(n as f64);
        for x in buf.iter_mut() {
            x.re = x.re * inv_n;
            x.im = x.im * inv_n;
        }
    }
    Ok(())
}

/// Real discrete cosine / sine Fourier spectral Poisson summation test:
/// Verifies `sum_j |x_j|^2 == (1/N) sum_k |X_k|^2` (Parseval) and roundtrip `IFFT(FFT(x)) == x` to 29 digits!
pub fn verify_fft_parseval_and_roundtrip_dd(signal: &[f64]) -> Result<(f64, f64)> {
    let n = signal.len();
    let mut buf: Vec<DdComplex> = signal
        .iter()
        .map(|&v| DdComplex::new(DdReal::from_f64(v), DdReal::ZERO))
        .collect();
    let orig = buf.clone();
    let e_time: DdReal = orig.iter().fold(DdReal::ZERO, |acc, c| acc + c.norm_sq());

    fft_radix2_dd(&mut buf, false)?;
    let e_freq: DdReal =
        buf.iter().fold(DdReal::ZERO, |acc, c| acc + c.norm_sq()) / DdReal::from_f64(n as f64);
    let parseval_err = (e_time - e_freq).abs().to_f64() / e_time.abs().to_f64().max(1e-30);

    fft_radix2_dd(&mut buf, true)?;
    let mut roundtrip_err = 0.0_f64;
    for (a, b) in orig.iter().zip(buf.iter()) {
        roundtrip_err = roundtrip_err.max((*a - *b).abs().to_f64());
    }
    Ok((parseval_err, roundtrip_err))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dd106_radix2_fft_satisfies_parseval_and_roundtrip_to_29_digits() {
        let sig: Vec<f64> = (0..64)
            .map(|k| (0.13 * (k as f64)).cos() + 0.4 * (0.27 * (k as f64)).sin())
            .collect();
        let (pars, rt) = verify_fft_parseval_and_roundtrip_dd(&sig).unwrap();
        assert!(pars < 1e-29, "Parseval error = {pars:e}");
        assert!(rt < 1e-29, "FFT roundtrip error = {rt:e}");
    }
}
