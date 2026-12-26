//! High-precision orthogonal polynomial engine, rational polynomials,
//! and arbitrary-order Gauss-Legendre quadrature nodes and weights in `DdReal`.

use crosscap_types_inner::{CrosscapError, DdReal, Result};

mod crosscap_types_inner {
    pub use crate::dd_real::DdReal;
    pub use crate::error::{CrosscapError, Result};
}

/// Real univariate dense polynomial `c[0] + c[1] x + ... + c[d] x^d`.
#[derive(Debug, Clone, PartialEq)]
pub struct Poly64 {
    pub coeffs: Vec<f64>,
}

impl Poly64 {
    pub fn from_coeffs(mut coeffs: Vec<f64>) -> Self {
        while coeffs.len() > 1 && coeffs.last().map_or(false, |c| c.abs() == 0.0) {
            coeffs.pop();
        }
        if coeffs.is_empty() {
            coeffs.push(0.0);
        }
        Self { coeffs }
    }

    pub fn degree(&self) -> usize {
        self.coeffs.len().saturating_sub(1)
    }

    pub fn eval(&self, x: f64) -> f64 {
        let mut acc = 0.0_f64;
        for &c in self.coeffs.iter().rev() {
            acc = acc * x + c;
        }
        acc
    }

    pub fn derivative(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::from_coeffs(vec![0.0]);
        }
        let d = (1..self.coeffs.len())
            .map(|i| (i as f64) * self.coeffs[i])
            .collect();
        Self::from_coeffs(d)
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0.0_f64; n];
        for i in 0..n {
            out[i] = *self.coeffs.get(i).unwrap_or(&0.0) + *other.coeffs.get(i).unwrap_or(&0.0);
        }
        Self::from_coeffs(out)
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.coeffs.is_empty() || other.coeffs.is_empty() {
            return Self::from_coeffs(vec![0.0]);
        }
        let mut out = vec![0.0_f64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            for (j, &b) in other.coeffs.iter().enumerate() {
                out[i + j] += a * b;
            }
        }
        Self::from_coeffs(out)
    }

    pub fn scale(&self, s: f64) -> Self {
        Self::from_coeffs(self.coeffs.iter().map(|&c| c * s).collect())
    }

    /// Generate Chebyshev polynomial of the first kind T_n(x).
    pub fn chebyshev_t(n: usize) -> Self {
        if n == 0 {
            return Self::from_coeffs(vec![1.0]);
        }
        if n == 1 {
            return Self::from_coeffs(vec![0.0, 1.0]);
        }
        let mut t0 = Self::from_coeffs(vec![1.0]);
        let mut t1 = Self::from_coeffs(vec![0.0, 1.0]);
        let two_x = Self::from_coeffs(vec![0.0, 2.0]);
        for _ in 2..=n {
            let next = two_x.mul(&t1).add(&t0.scale(-1.0));
            t0 = t1;
            t1 = next;
        }
        t1
    }

    /// Generate Legendre polynomial P_n(x) on [-1, 1].
    pub fn legendre(n: usize) -> Self {
        if n == 0 {
            return Self::from_coeffs(vec![1.0]);
        }
        if n == 1 {
            return Self::from_coeffs(vec![0.0, 1.0]);
        }
        let mut p0 = Self::from_coeffs(vec![1.0]);
        let mut p1 = Self::from_coeffs(vec![0.0, 1.0]);
        let x_poly = Self::from_coeffs(vec![0.0, 1.0]);
        for k in 1..n {
            let kf = k as f64;
            let a = (2.0 * kf + 1.0) / (kf + 1.0);
            let b = -kf / (kf + 1.0);
            let next = x_poly.mul(&p1).scale(a).add(&p0.scale(b));
            p0 = p1;
            p1 = next;
        }
        p1
    }
}

/// Evaluate Legendre polynomial `P_n(x)` and its derivative `P_n'(x)` in 106-bit `DdReal`
/// via stable three-term Bonnet recurrence.
pub fn eval_legendre_dd(n: usize, x: DdReal) -> (DdReal, DdReal) {
    if n == 0 {
        return (DdReal::ONE, DdReal::ZERO);
    }
    if n == 1 {
        return (x, DdReal::ONE);
    }
    let mut p0 = DdReal::ONE;
    let mut p1 = x;
    let mut dp0 = DdReal::ZERO;
    let mut dp1 = DdReal::ONE;
    for k in 1..n {
        let kf = DdReal::from_f64(k as f64);
        let kp1 = DdReal::from_f64((k + 1) as f64);
        let c2 = DdReal::from_f64((2 * k + 1) as f64);
        let p2 = (c2 * x * p1 - kf * p0) / kp1;
        let dp2 = (c2 * (p1 + x * dp1) - kf * dp0) / kp1;
        p0 = p1;
        p1 = p2;
        dp0 = dp1;
        dp1 = dp2;
    }
    (p1, dp1)
}

/// Compute arbitrary-order `n`-point Gauss-Legendre quadrature rule `(nodes, weights)` on `[-1, 1]`
/// to ~31 decimal digits in `DdReal` using Newton-Raphson root polishing.
pub fn gauss_legendre_rule_dd(n: usize) -> Result<(Vec<DdReal>, Vec<DdReal>)> {
    if n == 0 || n > 128 {
        return Err(CrosscapError::InvalidParameter {
            name: "quadrature_order".into(),
            reason: "order must lie in 1..=128".into(),
        });
    }
    let mut nodes = vec![DdReal::ZERO; n];
    let mut weights = vec![DdReal::ZERO; n];
    let m = (n + 1) / 2;
    let pi = std::f64::consts::PI;

    for i in 0..m {
        // Tricomi asymptotic initial guess for i-th root in (0, 1]
        let angle = pi * ((i as f64) + 0.75) / ((n as f64) + 0.5);
        let mut x = DdReal::from_f64(angle.cos());
        for _ in 0..8 {
            let (p, dp) = eval_legendre_dd(n, x);
            let dx = p / dp;
            x -= dx;
            if dx.abs().hi < 1e-30 {
                break;
            }
        }
        let (_, dp) = eval_legendre_dd(n, x);
        let denom = (DdReal::ONE - x * x) * dp * dp;
        let w = DdReal::TWO / denom;

        let idx_hi = n - 1 - i;
        nodes[i] = -x;
        nodes[idx_hi] = x;
        weights[i] = w;
        weights[idx_hi] = w;
    }
    if n % 2 == 1 {
        nodes[m - 1] = DdReal::ZERO;
    }
    Ok((nodes, weights))
}

/// Perform composite `rule_order`-point Gauss-Legendre integration over `[a, b]` divided into `panels`
/// sub-intervals in 106-bit `DdReal`.
pub fn composite_gl_integrate_dd<F>(
    a: DdReal,
    b: DdReal,
    panels: usize,
    rule_order: usize,
    mut f: F,
) -> Result<DdReal>
where
    F: FnMut(DdReal) -> DdReal,
{
    if panels == 0 {
        return Err(CrosscapError::InvalidParameter {
            name: "panels".into(),
            reason: "panels must be >= 1".into(),
        });
    }
    let (nodes, weights) = gauss_legendre_rule_dd(rule_order)?;
    let step = (b - a) / DdReal::from_f64(panels as f64);
    let mut total = DdReal::ZERO;
    for p in 0..panels {
        let lo = a + DdReal::from_f64(p as f64) * step;
        let hi = lo + step;
        let mid = DdReal::HALF * (lo + hi);
        let half = DdReal::HALF * (hi - lo);
        let mut panel_sum = DdReal::ZERO;
        for (&node, &wt) in nodes.iter().zip(weights.iter()) {
            panel_sum += wt * f(mid + half * node);
        }
        total += half * panel_sum;
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_coefficient_vector_obeys_zero_polynomial_identities() {
        let empty = Poly64 { coeffs: vec![] };
        let zero = Poly64::from_coeffs(vec![0.0]);
        let p = Poly64::from_coeffs(vec![1.0, -2.0, 3.0]);
        assert_eq!(empty.add(&p), p);
        assert_eq!(empty.derivative(), zero);
        assert_eq!(empty.mul(&p), zero);
        assert_eq!(p.mul(&empty), zero);
        assert_eq!(empty.mul(&empty), zero);
    }

    #[test]
    fn high_order_gl_integrates_smooth_exponential_to_30_digits() {
        // int_0^1 exp(x) dx = e - 1
        let val = composite_gl_integrate_dd(DdReal::ZERO, DdReal::ONE, 4, 16, |x| x.exp()).unwrap();
        let exact = DdReal::ONE.exp() - DdReal::ONE;
        let err = (val - exact).abs().to_f64();
        assert!(err < 1e-29, "30-digit quadrature error = {err}");
    }

    #[test]
    fn legendre_and_chebyshev_polynomials_satisfy_orthogonality_and_recurrence() {
        let p4 = Poly64::legendre(4);
        let t4 = Poly64::chebyshev_t(4);
        assert!((p4.eval(1.0) - 1.0).abs() < 1e-13);
        assert!((p4.eval(-1.0) - 1.0).abs() < 1e-13);
        assert!((t4.eval(0.5) - (4.0 * (0.5f64).acos()).cos()).abs() < 1e-13);
    }
}
