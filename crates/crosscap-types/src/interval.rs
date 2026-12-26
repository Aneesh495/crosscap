//! Validated IEEE-754 outward-rounded interval arithmetic (`Interval64`).
//! Provides rigorous numerical enclosures for transcendental constants,
//! heat-kernel tail bounds, and verification tolerances without `unsafe`.

use serde::{Deserialize, Serialize};
use std::ops::{Add, Div, Mul, Neg, Sub};

/// Step downward by 1 ULP toward -infinity (faithful for finite IEEE-754 f64).
#[inline]
pub fn next_down_f64(x: f64) -> f64 {
    if x.is_nan() || x == f64::NEG_INFINITY {
        return x;
    }
    if x == 0.0 {
        return -f64::from_bits(1);
    }
    let bits = x.to_bits();
    let adjusted = if x > 0.0 { bits - 1 } else { bits + 1 };
    f64::from_bits(adjusted)
}

/// Step upward by 1 ULP toward +infinity (faithful for finite IEEE-754 f64).
#[inline]
pub fn next_up_f64(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let bits = x.to_bits();
    let adjusted = if x > 0.0 { bits + 1 } else { bits - 1 };
    f64::from_bits(adjusted)
}

/// Closed real interval `[lo, hi]` with outward ULP rounding guarantees.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Interval64 {
    pub lo: f64,
    pub hi: f64,
}

impl Interval64 {
    /// Construct a validated closed interval `[lo, hi]`.
    pub fn new(lo: f64, hi: f64) -> Self {
        assert!(lo <= hi || (lo.is_nan() && hi.is_nan()), "invalid interval ordering");
        Self { lo, hi }
    }

    /// Point interval `[x, x]` (exact if `x` is binary representable).
    pub fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }

    /// Outward-rounded enclosure from an arbitrary computed scalar with 2-ULP margin.
    pub fn from_approx(x: f64) -> Self {
        Self {
            lo: next_down_f64(next_down_f64(x)),
            hi: next_up_f64(next_up_f64(x)),
        }
    }

    /// Validated enclosure of pi.
    pub fn pi() -> Self {
        Self::new(
            next_down_f64(std::f64::consts::PI),
            next_up_f64(std::f64::consts::PI),
        )
    }

    /// Midpoint and radius representation.
    pub fn mid(&self) -> f64 {
        let sum = self.lo + self.hi;
        if sum.is_infinite() && self.lo.is_finite() && self.hi.is_finite() {
            0.5 * self.lo + 0.5 * self.hi
        } else {
            0.5 * sum
        }
    }

    pub fn radius(&self) -> f64 {
        let width = self.hi - self.lo;
        let half_width = if width.is_infinite() && self.lo.is_finite() && self.hi.is_finite() {
            0.5 * self.hi - 0.5 * self.lo
        } else {
            0.5 * width
        };
        next_up_f64(half_width)
    }

    pub fn width(&self) -> f64 {
        next_up_f64(self.hi - self.lo)
    }

    pub fn contains(&self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }

    pub fn contains_zero(&self) -> bool {
        self.lo <= 0.0 && 0.0 <= self.hi
    }

    pub fn intersects(&self, other: Self) -> bool {
        self.lo <= other.hi && other.lo <= self.hi
    }

    pub fn hull(self, other: Self) -> Self {
        Self::new(self.lo.min(other.lo), self.hi.max(other.hi))
    }

    /// Interval absolute value bounds `{ |x| : x in self }`.
    pub fn abs(self) -> Self {
        if self.lo >= 0.0 {
            self
        } else if self.hi <= 0.0 {
            Self::new(-self.hi, -self.lo)
        } else {
            Self::new(0.0, (-self.lo).max(self.hi))
        }
    }

    /// Tight interval square `x^2` (handles zero-straddling without overestimation).
    pub fn sqr(self) -> Self {
        if self.lo >= 0.0 {
            Self::new(next_down_f64(self.lo * self.lo), next_up_f64(self.hi * self.hi))
        } else if self.hi <= 0.0 {
            Self::new(next_down_f64(self.hi * self.hi), next_up_f64(self.lo * self.lo))
        } else {
            let m = (-self.lo).max(self.hi);
            Self::new(0.0, next_up_f64(m * m))
        }
    }

    /// Monotone interval square root on `lo >= 0`.
    pub fn sqrt(self) -> Self {
        assert!(self.lo >= 0.0, "interval sqrt domain error");
        Self::new(
            next_down_f64(self.lo.sqrt()).max(0.0),
            next_up_f64(self.hi.sqrt()),
        )
    }

    /// Monotone interval exponential with rigorous remainder enclosure.
    pub fn exp(self) -> Self {
        let e_lo = next_down_f64(self.lo.exp()).max(0.0);
        let e_hi = next_up_f64(self.hi.exp());
        Self::new(next_down_f64(e_lo), next_up_f64(e_hi))
    }

    /// Monotone interval natural logarithm on `lo > 0`.
    pub fn ln(self) -> Self {
        assert!(self.lo > 0.0, "interval ln domain error");
        Self::new(
            next_down_f64(next_down_f64(self.lo.ln())),
            next_up_f64(next_up_f64(self.hi.ln())),
        )
    }

    /// Cosine enclosure on arbitrary bounded intervals using monotonicity on `[0, pi]` segments.
    pub fn cos(self) -> Self {
        if self.width() >= 2.0 * std::f64::consts::PI {
            return Self::new(-1.0, 1.0);
        }
        let two_pi = 2.0 * std::f64::consts::PI;
        let k0 = (self.lo / two_pi).floor();
        let a = self.lo - k0 * two_pi;
        let b = self.hi - k0 * two_pi;
        let mut min_v = a.cos().min(b.cos());
        let mut max_v = a.cos().max(b.cos());
        // Extrema at integer multiples of pi inside [a, b]
        let pi = std::f64::consts::PI;
        for m in 0..=4 {
            let crit = (m as f64) * pi;
            if a - 1e-12 <= crit && crit <= b + 1e-12 {
                if m % 2 == 0 {
                    max_v = 1.0;
                } else {
                    min_v = -1.0;
                }
            }
        }
        Self::new(
            next_down_f64(next_down_f64(min_v)).max(-1.0),
            next_up_f64(next_up_f64(max_v)).min(1.0),
        )
    }

    /// Sine enclosure via `cos(x - pi/2)`.
    pub fn sin(self) -> Self {
        let half_pi = Self::pi() * Self::point(0.5);
        (self - half_pi).cos()
    }

    /// Raise interval to nonnegative integer power using binary exponentiation.
    pub fn powi(self, mut n: u32) -> Self {
        let mut base = self;
        let mut acc = Self::point(1.0);
        while n > 0 {
            if n & 1 == 1 {
                acc = acc * base;
            }
            n >>= 1;
            if n > 0 {
                base = base.sqr();
            }
        }
        acc
    }

    /// Compute geometric series tail enclosure `sum_{k=k0..inf} exp(-rate * k)`
    /// for validated truncation bounds of worldsheet q-series and theta sums.
    pub fn geometric_tail_bound(rate_interval: Self, k0: usize) -> Self {
        assert!(rate_interval.lo > 0.0, "decay rate must be strictly positive");
        let r = Self::point(-(k0 as f64)) * rate_interval;
        let num = r.exp();
        let denom = Self::point(1.0) - (Self::point(-1.0) * rate_interval).exp();
        let bound = num / denom;
        Self::new(0.0, bound.hi)
    }

    /// Validate that two scalar computations agree within the propagated interval width.
    pub fn check_agreement(a: Self, b: Self, extra_margin: f64) -> bool {
        let lo = a.lo.min(b.lo) - extra_margin;
        let hi = a.hi.max(b.hi) + extra_margin;
        a.intersects(Self::new(b.lo - extra_margin, b.hi + extra_margin)) && (hi - lo).is_finite()
    }
}

/// Outward enclosure of the measure of a finite closed interval union.
/// Unlike summing individual widths, overlaps and repeated components count
/// only once. Isolated points have zero measure. Only finite ordered inputs
/// are accepted; an overflowing true width has an infinite upper enclosure.
pub fn interval_union_measure(intervals: &[Interval64]) -> Option<Interval64> {
    if intervals.iter().any(|v| !v.lo.is_finite() || !v.hi.is_finite() || v.lo > v.hi) {
        return None;
    }
    let mut ordered = intervals.to_vec();
    ordered.sort_by(|a,b| a.lo.total_cmp(&b.lo).then(a.hi.total_cmp(&b.hi)));
    let mut total = Interval64::point(0.0);
    let mut active: Option<Interval64> = None;
    let add_width = |sum: Interval64, iv: Interval64| {
        if iv.lo == iv.hi { return sum; }
        let width = iv.hi - iv.lo;
        let lo = next_down_f64(width).max(0.0);
        let hi = next_up_f64(width);
        Interval64::new(next_down_f64(sum.lo + lo).max(0.0), next_up_f64(sum.hi + hi))
    };
    for v in ordered {
        match active {
            Some(curr) if v.lo <= curr.hi => active = Some(curr.hull(v)),
            Some(curr) => { total = add_width(total, curr); active = Some(v); }
            None => active = Some(v),
        }
    }
    if let Some(last) = active { total = add_width(total, last); }
    Some(total)
}

impl Add for Interval64 {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self::new(next_down_f64(self.lo + rhs.lo), next_up_f64(self.hi + rhs.hi))
    }
}

impl Sub for Interval64 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self::new(next_down_f64(self.lo - rhs.hi), next_up_f64(self.hi - rhs.lo))
    }
}

impl Neg for Interval64 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self::new(-self.hi, -self.lo)
    }
}

impl Mul for Interval64 {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: Self) -> Self {
        let p0 = self.lo * rhs.lo;
        let p1 = self.lo * rhs.hi;
        let p2 = self.hi * rhs.lo;
        let p3 = self.hi * rhs.hi;
        let min_p = p0.min(p1).min(p2).min(p3);
        let max_p = p0.max(p1).max(p2).max(p3);
        Self::new(next_down_f64(min_p), next_up_f64(max_p))
    }
}

impl Div for Interval64 {
    type Output = Self;
    #[inline]
    fn div(self, rhs: Self) -> Self {
        assert!(!rhs.contains_zero(), "interval division by interval containing zero");
        let inv = Self::new(next_down_f64(1.0 / rhs.hi), next_up_f64(1.0 / rhs.lo));
        self * inv
    }
}

/// Complex interval box `[re_lo, re_hi] + i [im_lo, im_hi]`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct IntervalComplex {
    pub re: Interval64,
    pub im: Interval64,
}

impl IntervalComplex {
    pub fn new(re: Interval64, im: Interval64) -> Self {
        Self { re, im }
    }

    pub fn norm_sqr(self) -> Interval64 {
        self.re.sqr() + self.im.sqr()
    }

    pub fn abs(self) -> Interval64 {
        self.norm_sqr().sqrt()
    }
}

impl Add for IntervalComplex {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for IntervalComplex {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Mul for IntervalComplex {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

/// Validated interval Newton contraction step for 1D smooth equations `f(x) = 0`.
pub fn interval_newton_step<F, DF>(x: Interval64, f: F, df: DF) -> Option<Interval64>
where
    F: Fn(f64) -> Interval64,
    DF: Fn(Interval64) -> Interval64,
{
    let mid = x.mid();
    let f_mid = f(mid);
    let df_x = df(x);
    if df_x.contains_zero() {
        return None;
    }
    let candidate = Interval64::point(mid) - (f_mid / df_x);
    if !x.intersects(candidate) {
        return None;
    }
    Some(Interval64::new(x.lo.max(candidate.lo), x.hi.min(candidate.hi)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn midpoint_and_radius_preserve_large_finite_interval_parts() {
        let max = f64::MAX;
        let a = Interval64::new(max / 2.0, max);
        let midpoint = a.mid();
        assert!(midpoint.is_finite() && a.contains(midpoint));
        assert!((midpoint / max - 0.75).abs() < 1e-15);
        let b = Interval64::new(-max, max / 2.0);
        let radius = b.radius();
        assert!(radius.is_finite());
        assert!(radius / max >= 0.75 && radius / max < 0.750000000000001);
        let min = f64::from_bits(1);
        assert_eq!(Interval64::point(min).mid(), min);
        assert_eq!(Interval64::point(-min).mid(), -min);
    }

    #[test]
    fn interval_encloses_pi_and_trig_identities() {
        let theta = Interval64::new(0.7, 0.700001);
        let sum = theta.sin().sqr() + theta.cos().sqr();
        assert!(sum.contains(1.0), "sin^2+cos^2 must enclose 1: {:?}", sum);

        let e1 = Interval64::point(1.0).exp();
        assert!(e1.contains(std::f64::consts::E));

        let tail = Interval64::geometric_tail_bound(Interval64::point(0.5), 20);
        assert!(tail.lo == 0.0 && tail.hi < 2e-4 && tail.hi > 0.0);
    }

    #[test]
    fn interval_newton_contracts_sqrt2_root() {
        let mut x = Interval64::new(1.0, 2.0);
        for _ in 0..8 {
            x = interval_newton_step(
                x,
                |m| Interval64::point(m).sqr() - Interval64::point(2.0),
                |iv| Interval64::point(2.0) * iv,
            )
            .expect("Newton step must remain valid");
        }
        assert!(x.contains(std::f64::consts::SQRT_2));
        assert!(x.width() < 1e-14);
    }
}

#[cfg(test)]
mod union_measure_tests {
    use super::*;
    #[test]
    fn finite_union_measure_matches_integer_cell_oracle() {
        let ranges: Vec<_> = (0..5).flat_map(|a| (a..5).map(move |b| Interval64::new(a as f64,b as f64))).collect();
        for &a in &ranges {
            for &b in &ranges {
                for &c in &ranges {
                    let input=[a,b,c];
                    let expected=(0..4).filter(|i| input.iter().any(|r| r.contains(*i as f64+0.5))).count() as f64;
                    let got=interval_union_measure(&input).unwrap();
                    assert!(got.contains(expected));
                    assert!(got.lo>=0.0 && got.hi-got.lo < 1e-12);
                    assert_eq!(got, interval_union_measure(&[c,b,a]).unwrap());
                }
            }
        }
        assert_eq!(interval_union_measure(&[]),Some(Interval64::point(0.0)));
        assert_eq!(interval_union_measure(&[Interval64::point(1.0)]),Some(Interval64::point(0.0)));
        assert!(interval_union_measure(&[Interval64::point(f64::NAN)]).is_none());
        let huge=interval_union_measure(&[Interval64::new(-f64::MAX,f64::MAX)]).unwrap();
        assert!(huge.lo.is_finite());
        assert_eq!(huge.hi,f64::INFINITY);
    }
}
