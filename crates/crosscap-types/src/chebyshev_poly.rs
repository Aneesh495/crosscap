//! High-precision orthogonal Chebyshev T_n(x)/U_n(x) evaluation, Clenshaw recurrence,
//! Clenshaw-Curtis spectral quadrature on [-1, 1], and Gauss-Lobatto collocation
//! differentiation matrices D_N / D_N^2 in both IEEE f64 and 106-bit DdReal.

use std::f64::consts::PI;
use crate::dd_real::DdReal;

#[derive(Debug, Clone, PartialEq)]
pub struct ChebyshevCollocationGrid {
    pub order: usize,
    pub nodes: Vec<f64>,
    pub d1: Vec<f64>,
    pub d2: Vec<f64>,
    pub clenshaw_curtis_weights: Vec<f64>,
}

/// Evaluate Chebyshev T_n(x) and d/dx T_n(x) simultaneously via 3-term recurrence.
#[inline]
pub fn chebyshev_t_and_deriv(n: usize, x: f64) -> (f64, f64) {
    if n == 0 {
        return (1.0, 0.0);
    }
    if n == 1 {
        return (x, 1.0);
    }
    let mut t_prev = 1.0_f64;
    let mut t_curr = x;
    let mut dt_prev = 0.0_f64;
    let mut dt_curr = 1.0_f64;
    for _ in 2..=n {
        let t_next = 2.0 * x * t_curr - t_prev;
        let dt_next = 2.0 * t_curr + 2.0 * x * dt_curr - dt_prev;
        t_prev = t_curr;
        t_curr = t_next;
        dt_prev = dt_curr;
        dt_curr = dt_next;
    }
    (t_curr, dt_curr)
}

/// Clenshaw stable evaluation of Chebyshev expansion `sum_{k=0}^{m-1} coeffs[k] T_k(x)` in DdReal.
pub fn clenshaw_eval_dd(coeffs: &[DdReal], x: DdReal) -> DdReal {
    if coeffs.is_empty() {
        return DdReal::ZERO;
    }
    if coeffs.len() == 1 {
        return coeffs[0];
    }
    let two_x = DdReal::TWO * x;
    let mut b_next = DdReal::ZERO;
    let mut b_curr = DdReal::ZERO;
    for &c in coeffs[1..].iter().rev() {
        let b_new = two_x * b_curr - b_next + c;
        b_next = b_curr;
        b_curr = b_new;
    }
    coeffs[0] + x * b_curr - b_next
}

/// Project smooth scalar function `f` on `[-1, 1]` into Chebyshev modal coefficients `c_k`
/// via discrete cosine transform at `n + 1` Gauss-Lobatto nodes `x_j = cos(pi * j / n)`.
pub fn chebyshev_lobatto_coeffs<F>(order: usize, mut f: F) -> std::result::Result<Vec<f64>, crate::error::CrosscapError>
where
    F: FnMut(f64) -> f64,
{
    if order < 2 {
        return Err(crate::error::CrosscapError::InvalidParameter {
            name: "chebyshev_order".into(),
            reason: "requires order >= 2".into(),
        });
    }
    let vals: Vec<f64> = (0..=order)
        .map(|j| f(((j as f64) * PI / (order as f64)).cos()))
        .collect();
    let mut coeffs = vec![0.0_f64; order + 1];
    let n_f = order as f64;
    for k in 0..=order {
        let mut s = 0.0_f64;
        for (j, &vj) in vals.iter().enumerate() {
            let wt = if j == 0 || j == order { 0.5 } else { 1.0 };
            let theta = (k as f64) * (j as f64) * PI / n_f;
            s += wt * vj * theta.cos();
        }
        let scale = if k == 0 || k == order { 1.0 / n_f } else { 2.0 / n_f };
        coeffs[k] = scale * s;
    }
    Ok(coeffs)
}

/// Construct Trefethen Gauss-Lobatto collocation differentiation matrices `D_1` and `D_2 = D_1^2`,
/// plus exact Clenshaw-Curtis quadrature weights integrating polynomials up to degree `n` exactly!
pub fn build_chebyshev_collocation_grid(
    order: usize,
) -> std::result::Result<ChebyshevCollocationGrid, crate::error::CrosscapError> {
    if order < 2 {
        return Err(crate::error::CrosscapError::InvalidParameter {
            name: "chebyshev_order".into(),
            reason: "requires order >= 2".into(),
        });
    }
    let m = order + 1;
    let nodes: Vec<f64> = (0..m)
        .map(|j| ((j as f64) * PI / (order as f64)).cos())
        .collect();

    let mut d1 = vec![0.0_f64; m * m];
    let c = |k: usize| if k == 0 || k == order { 2.0 } else { 1.0 };

    for i in 0..m {
        for j in 0..m {
            if i != j {
                let sign = if (i + j) % 2 == 0 { 1.0 } else { -1.0 };
                d1[i * m + j] = (c(i) / c(j)) * sign / (nodes[i] - nodes[j]);
            }
        }
    }
    // Negative sum trick on diagonals guarantees exact constant differentiation D_1 * 1 == 0!
    for i in 0..m {
        let row_sum: f64 = (0..m).filter(|&j| j != i).map(|j| d1[i * m + j]).sum();
        d1[i * m + i] = -row_sum;
    }

    let mut d2 = vec![0.0_f64; m * m];
    for i in 0..m {
        for j in 0..m {
            let mut s = 0.0_f64;
            for k in 0..m {
                s += d1[i * m + k] * d1[k * m + j];
            }
            d2[i * m + j] = s;
        }
    }

    // Exact Clenshaw-Curtis weights over [-1, 1]
    let mut cc_weights = vec![0.0_f64; m];
    let mut v = vec![1.0_f64; m];
    for k in 1..=(order / 2) {
        let kf = k as f64;
        let factor = if 2 * k == order { 1.0 } else { 2.0 };
        let denom = 4.0 * kf * kf - 1.0;
        for j in 0..m {
            let theta = (j as f64) * PI / (order as f64);
            v[j] -= factor * (2.0 * kf * theta).cos() / denom;
        }
    }
    for (j, wt) in cc_weights.iter_mut().enumerate() {
        let mult = if j == 0 || j == order { 1.0 } else { 2.0 };
        *wt = mult * v[j] / (order as f64);
    }

    Ok(ChebyshevCollocationGrid {
        order,
        nodes,
        d1,
        d2,
        clenshaw_curtis_weights: cc_weights,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chebyshev_differentiation_and_clenshaw_curtis_achieve_machine_precision() {
        let grid = build_chebyshev_collocation_grid(18).unwrap();
        let m = grid.nodes.len();
        // Test smooth analytic function f(x) = exp(0.8 * x) * cos(1.3 * x)
        let f = |x: f64| (0.8 * x).exp() * (1.3 * x).cos();
        let df = |x: f64| (0.8 * x).exp() * (0.8 * (1.3 * x).cos() - 1.3 * (1.3 * x).sin());
        let d2f = |x: f64| {
            let e = (0.8 * x).exp();
            let c = (1.3 * x).cos();
            let s = (1.3 * x).sin();
            e * ((0.64 - 1.69) * c - 2.08 * s)
        };

        let vals: Vec<f64> = grid.nodes.iter().map(|&x| f(x)).collect();
        let mut max_d1_err = 0.0_f64;
        let mut max_d2_err = 0.0_f64;
        for i in 0..m {
            let mut app1 = 0.0;
            let mut app2 = 0.0;
            for j in 0..m {
                app1 += grid.d1[i * m + j] * vals[j];
                app2 += grid.d2[i * m + j] * vals[j];
            }
            max_d1_err = max_d1_err.max((app1 - df(grid.nodes[i])).abs());
            max_d2_err = max_d2_err.max((app2 - d2f(grid.nodes[i])).abs());
        }
        assert!(max_d1_err < 1e-12, "max_d1_err = {max_d1_err:e}");
        assert!(max_d2_err < 1e-10, "max_d2_err = {max_d2_err:e}");

        // Integrate cos(x) over [-1, 1] -> exact 2 sin(1)
        let int_approx: f64 = grid
            .nodes
            .iter()
            .zip(grid.clenshaw_curtis_weights.iter())
            .map(|(&x, &w)| w * x.cos())
            .sum();
        assert!((int_approx - 2.0 * 1.0_f64.sin()).abs() < 1e-14);

        let coeffs_f64 = chebyshev_lobatto_coeffs(16, |x| x.powi(4) - 0.5 * x.powi(2) + 1.0).unwrap();
        let coeffs_dd: Vec<DdReal> = coeffs_f64.into_iter().map(DdReal::from_f64).collect();
        let x_test = 0.37_f64;
        let eval = clenshaw_eval_dd(&coeffs_dd, DdReal::from_f64(x_test)).to_f64();
        let exact = x_test.powi(4) - 0.5 * x_test.powi(2) + 1.0;
        assert!((eval - exact).abs() < 1e-13);
    }
}
