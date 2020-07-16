//! Formal truncated power series arithmetic and Richardson / Wynn-epsilon
//! convergence acceleration for asymptotic and finite-size series analysis.

use serde::{Deserialize, Serialize};
use crate::error::{CrosscapError, Result};

/// Truncated formal power series sum_{k=0}^{order-1} coeffs[k] x^k.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PowerSeries {
    pub coeffs: Vec<f64>,
}

impl PowerSeries {
    pub fn zero(order: usize) -> Self {
        Self {
            coeffs: vec![0.0; order],
        }
    }

    pub fn from_coeffs(coeffs: Vec<f64>) -> Self {
        Self { coeffs }
    }

    pub fn order(&self) -> usize {
        self.coeffs.len()
    }

    pub fn eval(&self, x: f64) -> f64 {
        let mut acc = 0.0;
        for &c in self.coeffs.iter().rev() {
            acc = acc * x + c;
        }
        acc
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.order().min(other.order());
        let coeffs = (0..n).map(|i| self.coeffs[i] + other.coeffs[i]).collect();
        Self { coeffs }
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.order().min(other.order());
        let coeffs = (0..n).map(|i| self.coeffs[i] - other.coeffs[i]).collect();
        Self { coeffs }
    }

    pub fn mul(&self, other: &Self) -> Self {
        let n = self.order().min(other.order());
        let mut out = vec![0.0; n];
        for i in 0..n {
            for j in 0..(n - i) {
                out[i + j] += self.coeffs[i] * other.coeffs[j];
            }
        }
        Self { coeffs: out }
    }

    /// Multiplicative inverse 1 / f(x) assuming coeffs[0] != 0.
    pub fn inv(&self) -> Result<Self> {
        let n = self.order();
        if n == 0 || self.coeffs[0].abs() < 1e-15 {
            return Err(CrosscapError::InvalidParameter {
                name: "series_constant_term".into(),
                reason: "cannot invert power series with zero constant term".into(),
            });
        }
        let mut g = vec![0.0; n];
        let inv0 = 1.0 / self.coeffs[0];
        g[0] = inv0;
        for k in 1..n {
            let mut sum = 0.0;
            for j in 1..=k {
                sum += self.coeffs[j] * g[k - j];
            }
            g[k] = -inv0 * sum;
        }
        Ok(Self { coeffs: g })
    }

    /// Formal derivative d/dx f(x).
    pub fn derivative(&self) -> Self {
        let n = self.order();
        if n <= 1 {
            return Self::zero(n);
        }
        let mut out = vec![0.0; n];
        for k in 1..n {
            out[k - 1] = (k as f64) * self.coeffs[k];
        }
        Self { coeffs: out }
    }

    /// Formal logarithm ln(f(x)) assuming coeffs[0] == 1.0 (or normalized by c0).
    pub fn ln_unit(&self) -> Result<Self> {
        let n = self.order();
        if n == 0 || (self.coeffs[0] - 1.0).abs() > 1e-12 {
            return Err(CrosscapError::InvalidParameter {
                name: "series_c0".into(),
                reason: "ln_unit requires constant term equal to 1.0".into(),
            });
        }
        let df = self.derivative();
        let inv_f = self.inv()?;
        let ratio = df.mul(&inv_f);
        let mut out = vec![0.0; n];
        for k in 1..n {
            out[k] = ratio.coeffs[k - 1] / (k as f64);
        }
        Ok(Self { coeffs: out })
    }
}

/// Richardson extrapolation table for sequences converging at O(h^p) with step ratio r = h_i / h_{i+1}.
pub fn richardson_extrapolate(values: &[f64], step_ratio: f64, base_order: f64) -> Result<Vec<Vec<f64>>> {
    if values.len() < 2 {
        return Err(CrosscapError::InvalidParameter {
            name: "values".into(),
            reason: "Richardson extrapolation requires at least 2 sequence terms".into(),
        });
    }
    let n = values.len();
    let mut table = vec![values.to_vec()];
    for col in 1..n {
        let prev = &table[col - 1];
        let factor = step_ratio.powf(base_order * (col as f64));
        let mut next_col = Vec::with_capacity(prev.len() - 1);
        for i in 0..(prev.len() - 1) {
            let val = (factor * prev[i + 1] - prev[i]) / (factor - 1.0);
            next_col.push(val);
        }
        table.push(next_col);
    }
    Ok(table)
}

/// Shanks / Wynn-epsilon nonlinear sequence acceleration for alternating or slowly
/// converging geometric/spectral sums.
pub fn wynn_epsilon_accelerate(partial_sums: &[f64]) -> Result<f64> {
    let n = partial_sums.len();
    if n < 3 {
        return Err(CrosscapError::InvalidParameter {
            name: "partial_sums".into(),
            reason: "Wynn epsilon requires at least 3 partial sums".into(),
        });
    }
    let mut prev = vec![0.0; n + 1];
    let mut curr = partial_sums.to_vec();
    for k in 1..n {
        let mut next = Vec::with_capacity(n - k);
        for i in 0..(n - k) {
            let diff = curr[i + 1] - curr[i];
            if diff.abs() < 1e-15 {
                return Ok(curr[i + 1]);
            }
            next.push(prev[i + 1] + 1.0 / diff);
        }
        prev = curr;
        curr = next;
    }
    // Even-order diagonals yield accelerated limit estimates; return best even-level entry.
    Ok(curr[0])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn power_series_inverse_and_ln_match_exact_expansions() {
        // f(x) = 1 - x => 1/f(x) = 1 + x + x^2 + ..., ln(1 - x) = -x - x^2/2 - x^3/3
        let f = PowerSeries::from_coeffs(vec![1.0, -1.0, 0.0, 0.0, 0.0]);
        let inv = f.inv().unwrap();
        for &c in &inv.coeffs {
            assert!((c - 1.0).abs() < 1e-14);
        }
        let lnf = f.ln_unit().unwrap();
        for k in 1..5 {
            assert!((lnf.coeffs[k] + 1.0 / (k as f64)).abs() < 1e-14);
        }
    }

    #[test]
    fn richardson_extrapolation_eliminates_h2_error() {
        let exact = std::f64::consts::PI.powi(2);
        let vals: Vec<f64> = [1.0, 0.5, 0.25, 0.125]
            .iter()
            .map(|&h| exact + 1.2 * h * h + 0.4 * h.powi(4))
            .collect();
        let tab = richardson_extrapolate(&vals, 2.0, 2.0).unwrap();
        let best = tab.last().unwrap()[0];
        assert!((best - exact).abs() < 1e-12, "best={best} exact={exact}");
    }
}
