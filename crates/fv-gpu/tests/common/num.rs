//! The number type of the twin: plain f64, or a value that tracks its rounding error.
#![allow(dead_code)]

use std::ops::{Add, Div, Mul, Sub};

/// A number the twin computes with: f64, or a value with its rounding error tracked.
pub trait Num: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> {
    /// An exactly known value (an input, a table entry).
    fn leaf(v: f64) -> Self;
    fn value(self) -> f64;
    /// Times ±2ⁿ: exact.
    fn scale2(self, k: f64) -> Self;
    /// Σ of the terms.
    fn sum(terms: &[Self]) -> Self;
}

/// A value `v`, a magnitude `m ≥ |v|` that no order of evaluation exceeds, and an error bound `e` in units of the
/// unit round-off (first order). Higham 2002, §3.1 and Lemma 3.3.
#[derive(Debug, Clone, Copy)]
pub struct Tracked {
    pub v: f64,
    pub m: f64,
    pub e: f64,
}

/// Rounding units of a WGSL division: 2.5 ULP is five unit round-offs (W3C WGSL, floating point accuracy).
const DIVISION_UNITS: f64 = 5.0;

impl Num for f64 {
    fn leaf(v: f64) -> f64 {
        v
    }
    fn value(self) -> f64 {
        self
    }
    fn scale2(self, k: f64) -> f64 {
        self * k
    }
    fn sum(terms: &[f64]) -> f64 {
        let mut it = terms.iter();
        let first = it.next().copied().unwrap_or(0.0);
        it.fold(first, |a, &b| a + b)
    }
}

impl Add for Tracked {
    type Output = Tracked;
    fn add(self, o: Tracked) -> Tracked {
        let v = self.v + o.v;
        let m = self.m + o.m;
        Tracked { v, m, e: self.e + o.e + m }
    }
}

impl Sub for Tracked {
    type Output = Tracked;
    fn sub(self, o: Tracked) -> Tracked {
        let v = self.v - o.v;
        let m = self.m + o.m;
        Tracked { v, m, e: self.e + o.e + m }
    }
}

impl Mul for Tracked {
    type Output = Tracked;
    fn mul(self, o: Tracked) -> Tracked {
        let m = self.m * o.m;
        Tracked { v: self.v * o.v, m, e: self.e * o.m + self.m * o.e + m }
    }
}

impl Div for Tracked {
    type Output = Tracked;
    fn div(self, o: Tracked) -> Tracked {
        let v = self.v / o.v;
        let m = self.m / o.v.abs();
        Tracked { v, m, e: self.e / o.v.abs() + self.m * o.e / (o.v * o.v) + DIVISION_UNITS * m }
    }
}

impl Num for Tracked {
    fn leaf(v: f64) -> Tracked {
        Tracked { v, m: v.abs(), e: 0.0 }
    }
    fn value(self) -> f64 {
        self.v
    }
    fn scale2(self, k: f64) -> Tracked {
        Tracked { v: k * self.v, m: k.abs() * self.m, e: k.abs() * self.e }
    }
    fn sum(terms: &[Tracked]) -> Tracked {
        let n = terms.len();
        let v = terms.iter().map(|t| t.v).sum();
        let m: f64 = terms.iter().map(|t| t.m).sum();
        let e: f64 = terms.iter().map(|t| t.e).sum();
        Tracked { v, m, e: e + n.saturating_sub(1) as f64 * m }
    }
}

pub fn add3<T: Num>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub fn sub3<T: Num>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Each component times the scalar `s`.
pub fn scale3<T: Num>(v: [T; 3], s: T) -> [T; 3] {
    [v[0] * s, v[1] * s, v[2] * s]
}

pub fn dot3<T: Num>(a: [T; 3], b: [T; 3]) -> T {
    T::sum(&[a[0] * b[0], a[1] * b[1], a[2] * b[2]])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cancelling_sum_carries_the_error_of_its_magnitudes() {
        let s = Tracked::sum(&[Tracked::leaf(1.0), Tracked::leaf(1e-8), Tracked::leaf(-1.0)]);
        assert!(s.e >= 2.0 * (2.0 + 1e-8), "e = {}", s.e);
    }

    #[test]
    fn a_product_of_leaves_has_one_rounding() {
        let p = Tracked::leaf(3.0) * Tracked::leaf(0.5);
        assert_eq!(p.e, 1.5);
        assert_eq!(p.v, 1.5);
    }

    fn expression<T: Num>(x: f64) -> f64 {
        let mut a = T::leaf(x);
        let b = T::leaf(0.75);
        for i in 0..20 {
            a = match i % 5 {
                0 => a + b,
                1 => a * b,
                2 => a - T::leaf(0.125),
                3 => (a / T::leaf(1.5)).scale2(2.0),
                _ => T::sum(&[a, b, T::leaf(0.25)]),
            };
        }
        a.value()
    }

    #[test]
    fn f64_and_tracked_values_agree() {
        assert_eq!(expression::<f64>(1.3), expression::<Tracked>(1.3));
    }
}
