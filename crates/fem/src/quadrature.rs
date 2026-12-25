//! Numerical integration rules on the reference elements.
//!
//! - Gauss–Legendre rules on [−1, 1] with 1 to 4 points (exact for polynomials of degree
//!   2n − 1), and their tensor products on the reference hexahedron [−1, 1]³; with any number
//!   up to [`MAX_LEGENDRE`] from [`legendre`], for integrands whose degree is set at run time
//!   (an oscillating wave's Taylor polynomial): the nodes, the roots of Pₙ, by Newton's method
//!   from F. G. Tricomi's estimate cos(π(i − ¼)/(n + ½)) (Abramowitz and Stegun, *Handbook of
//!   Mathematical Functions*, 1964, eq. 22.16.6), Pₙ and P′ₙ by the recurrence
//!   (k + 1)P_{k+1} = (2k + 1)x P_k − k P_{k−1} and (x² − 1)P′ₙ = n(x Pₙ − P_{n−1}) (eqs. 22.7.10
//!   and 22.8.5), the weights 2/((1 − x²)P′ₙ(x)²) (eq. 25.4.29).
//! - On the reference tetrahedron {ξ, η, ζ ≥ 0, ξ + η + ζ ≤ 1} (volume 1/6): the centroid rule
//!   (degree 1), the symmetric four-point rule (degree 2), and the conical product rule of Stroud
//!   (A. H. Stroud, *Approximate Calculation of Multiple Integrals*, Prentice-Hall 1971, §2.7):
//!   the collapsed map ξ = u, η = v(1 − u), ζ = w(1 − u)(1 − v) from the unit cube, with
//!   Jacobian (1 − u)²(1 − v), integrated by Gauss–Legendre in u, v and w. With n points per
//!   direction it is exact for polynomials of degree 2n − 3 on the tetrahedron, with positive
//!   weights only ([`Rule::TetConical`] to 4 points, [`tet_conical`] to [`MAX_LEGENDRE`]).
//! - On the reference triangle {ξ, η ≥ 0, ξ + η ≤ 1}: the same collapsed product in two
//!   dimensions (Jacobian 1 − u), exact for degree 2n − 2.
//!   Also the centroid rule (degree 1), the symmetric three-point rule (degree 2) and the symmetric
//!   seven-point rule (degree 5; J. Radon, *Zur mechanischen Kubatur*, Monatshefte für Mathematik
//!   52:286–300, 1948).
//! - On the reference square [−1, 1]²: tensor Gauss–Legendre.
//! - On the reference wedge (triangle × [−1, 1]): the symmetric three-point triangle rule
//!   (points at area coordinates (⅔, ⅙, ⅙) and permutations, degree 2; Zienkiewicz, Taylor &
//!   Zhu 2013, table 6.3) times two-point Gauss–Legendre in ζ (degree 3).

use crate::{Error, Result};

/// A quadrature point: natural coordinates and weight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    pub xi: [f64; 3],
    pub weight: f64,
}

/// The two-point Gauss–Legendre rule on [−1, 1]: ξ = ∓1/√3, weights 1.
pub const GAUSS2: [(f64, f64); 2] = [(-0.577_350_269_189_625_8, 1.0), (0.577_350_269_189_625_8, 1.0)];

/// Gauss–Legendre abscissae and weights on [−1, 1], `n` in 1..=4 (clamped).
pub fn gauss_legendre(n: usize) -> &'static [(f64, f64)] {
    const G1: [(f64, f64); 1] = [(0.0, 2.0)];
    const G3: [(f64, f64); 3] = [(-0.774_596_669_241_483_4, 5.0 / 9.0), (0.0, 8.0 / 9.0), (0.774_596_669_241_483_4, 5.0 / 9.0)];
    const G4: [(f64, f64); 4] = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    match n {
        0 | 1 => &G1,
        2 => &GAUSS2,
        3 => &G3,
        _ => &G4,
    }
}

/// The most points [`legendre`] builds.
pub const MAX_LEGENDRE: usize = 64;

/// Newton steps per node: from Tricomi's estimate, within O(n⁻⁴) of the root, quadratic
/// convergence reaches rounding (a step within 4ε, the nodes lying in [−1, 1]) in a few; this
/// only bounds the loop.
const NEWTON_STEPS: usize = 100;

/// Gauss–Legendre abscissae (ascending) and weights on [−1, 1] with `n` points, 1 ≤ n ≤
/// [`MAX_LEGENDRE`], exact for polynomials of degree 2n − 1 (module notes). The rule is
/// symmetric bit for bit: the positive nodes are computed and mirrored.
pub fn legendre(n: usize) -> Result<Vec<(f64, f64)>> {
    if !(1..=MAX_LEGENDRE).contains(&n) {
        return Err(Error::Invalid(format!("a Gauss–Legendre rule has 1 to {MAX_LEGENDRE} points (asked for {n})")));
    }
    let f = n as f64;
    // Pₙ(x) and P_{n−1}(x).
    let legendre_pair = |x: f64| {
        let (mut p0, mut p1) = (1.0, x);
        for k in 1..n {
            let k = k as f64;
            (p0, p1) = (p1, ((2.0 * k + 1.0) * x * p1 - k * p0) / (k + 1.0));
        }
        (p1, p0)
    };
    let mut half = Vec::with_capacity(n.div_ceil(2));
    // Node i = 1 … ⌈n/2⌉, descending from the largest; the middle one of an odd n is 0.
    for i in 1..=n.div_ceil(2) {
        if 2 * i == n + 1 {
            let (_, p) = legendre_pair(0.0);
            half.push((0.0, 2.0 / (f * p).powi(2)));
            continue;
        }
        let mut x = libm::cos(std::f64::consts::PI * (i as f64 - 0.25) / (f + 0.5));
        // P′ₙ = n(x Pₙ − P_{n−1})/(x² − 1).
        let derivative = |x: f64| {
            let (p, q) = legendre_pair(x);
            (p, f * (x * p - q) / (x * x - 1.0))
        };
        let mut converged = false;
        for _ in 0..NEWTON_STEPS {
            let (p, dp) = derivative(x);
            let dx = p / dp;
            x -= dx;
            if dx.abs() <= 4.0 * f64::EPSILON {
                converged = true;
                break;
            }
        }
        // The weight takes P′ₙ at the converged node, not at the last step's start: P′ₙ's error
        // there is of the order of that step, which the weight would keep.
        let (_, dp) = derivative(x);
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        if !(converged && w.is_finite() && w > 0.0) {
            return Err(Error::Invalid(format!("the {n}-point Gauss–Legendre node {i} did not converge")));
        }
        half.push((x, w));
    }
    let negative = half.iter().filter(|(x, _)| *x > 0.0).map(|&(x, w)| (-x, w));
    Ok(negative.chain(half.iter().rev().copied()).collect())
}

/// Stroud's conical product on the reference tetrahedron with `n` points per direction (module
/// notes), 2 ≤ n ≤ [`MAX_LEGENDRE`]: exact to degree 2n − 3. One point per direction is exact
/// for nothing, not even a constant, and is refused.
pub fn tet_conical(n: usize) -> Result<Vec<Point>> {
    if n < 2 {
        return Err(Error::Invalid(format!("a conical product of {n} point(s) per direction integrates no polynomial exactly; at least 2")));
    }
    Ok(conical(&legendre(n)?))
}

/// The conical product of a Gauss–Legendre rule on [−1, 1].
fn conical(g: &[(f64, f64)]) -> Vec<Point> {
    let g: Vec<(f64, f64)> = g.iter().map(|&(x, w)| ((x + 1.0) / 2.0, w / 2.0)).collect();
    let mut out = Vec::with_capacity(g.len().pow(3));
    for &(u, wu) in &g {
        for &(v, wv) in &g {
            for &(w, ww) in &g {
                let xi = [u, v * (1.0 - u), w * (1.0 - u) * (1.0 - v)];
                out.push(Point { xi, weight: wu * wv * ww * (1.0 - u) * (1.0 - u) * (1.0 - v) });
            }
        }
    }
    out
}

/// An integration rule on a reference element.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Rule {
    /// n × n × n Gauss–Legendre on the reference hexahedron.
    Hex(u8),
    /// The tetrahedron's centroid, weight 1/6 (degree 1).
    TetCentroid,
    /// Four symmetric points on the tetrahedron, weight 1/24 each (degree 2).
    Tet4,
    /// Stroud's conical product on the tetrahedron, n points per direction.
    TetConical(u8),
    /// n × n Gauss–Legendre on the reference square (z = 0).
    Quad(u8),
    /// The collapsed product on the reference triangle, n points per direction (z = 0).
    TriConical(u8),
    /// The triangle's centroid, weight 1/2 (degree 1).
    TriCentroid,
    /// Three symmetric points on the triangle at area coordinates (⅔, ⅙, ⅙) and permutations,
    /// weight 1/6 each (degree 2); point k sits near corner k.
    Tri3,
    /// Seven symmetric points on the triangle (degree 5).
    Tri7,
    /// Three triangle points times two Gauss points in ζ on the reference wedge: point k of each
    /// layer sits near corner k, the lower layer first.
    Wedge,
    /// The collapsed (Duffy) product on the reference pyramid, n points per direction: Gauss–Legendre
    /// in u, v ∈ [−1, 1] and w ∈ [0, 1], mapped by ξ = u(1 − w), η = v(1 − w), ζ = w with the
    /// weight times (1 − w)², which makes the pyramid's rational functions polynomials in (u, v, w).
    Pyramid(u8),
}

impl Rule {
    pub fn points(self) -> Vec<Point> {
        match self {
            Rule::Hex(n) => {
                let g = gauss_legendre(usize::from(n));
                let mut out = Vec::with_capacity(g.len().pow(3));
                // ξ fastest, then η, then ζ: the corner order of the reference hexahedron for 2 × 2 × 2.
                for &(z, wz) in g {
                    for &(y, wy) in g {
                        for &(x, wx) in g {
                            out.push(Point { xi: [x, y, z], weight: wx * wy * wz });
                        }
                    }
                }
                out
            }
            Rule::TetCentroid => vec![Point { xi: [0.25; 3], weight: 1.0 / 6.0 }],
            Rule::Tet4 => {
                // (5 ∓ √5)/20: the barycentric coordinates of the degree-2 rule.
                let a = 0.585_410_196_624_968_5;
                let b = 0.138_196_601_125_010_5;
                // Point k sits near corner k (barycentric a there, b elsewhere).
                [[b, b, b], [a, b, b], [b, a, b], [b, b, a]].into_iter().map(|xi| Point { xi, weight: 1.0 / 24.0 }).collect()
            }
            Rule::TetConical(n) => conical(gauss_legendre(usize::from(n))),
            Rule::Quad(n) => {
                let g = gauss_legendre(usize::from(n));
                g.iter().flat_map(|&(y, wy)| g.iter().map(move |&(x, wx)| Point { xi: [x, y, 0.0], weight: wx * wy })).collect()
            }
            Rule::TriConical(n) => {
                let g: Vec<(f64, f64)> = gauss_legendre(usize::from(n)).iter().map(|&(x, w)| ((x + 1.0) / 2.0, w / 2.0)).collect();
                g.iter()
                    .flat_map(|&(u, wu)| g.iter().map(move |&(v, wv)| Point { xi: [u, v * (1.0 - u), 0.0], weight: wu * wv * (1.0 - u) }))
                    .collect()
            }
            Rule::TriCentroid => vec![Point { xi: [1.0 / 3.0, 1.0 / 3.0, 0.0], weight: 0.5 }],
            Rule::Tri3 => {
                let (a, b) = (2.0 / 3.0, 1.0 / 6.0);
                [[b, b, 0.0], [a, b, 0.0], [b, a, 0.0]].into_iter().map(|xi| Point { xi, weight: 1.0 / 6.0 }).collect()
            }
            Rule::Tri7 => {
                // The seven-point rule of degree 5: the centroid, and three points each at (6 ∓ √15)/21.
                let mut out = vec![Point { xi: [1.0 / 3.0, 1.0 / 3.0, 0.0], weight: 9.0 / 80.0 }];
                let near = [(0.101_286_507_323_456_34, 0.062_969_590_272_413_58), (0.470_142_064_105_115_1, 0.066_197_076_394_253_1)];
                for (a, weight) in near {
                    let b = 1.0 - 2.0 * a;
                    out.extend([[a, a, 0.0], [b, a, 0.0], [a, b, 0.0]].map(|xi| Point { xi, weight }));
                }
                out
            }
            Rule::Wedge => {
                let (a, b) = (2.0 / 3.0, 1.0 / 6.0);
                let tri = [[b, b], [a, b], [b, a]];
                gauss_legendre(2).iter().flat_map(|&(z, wz)| tri.iter().map(move |t| Point { xi: [t[0], t[1], z], weight: wz / 6.0 })).collect()
            }
            Rule::Pyramid(n) => {
                let g = gauss_legendre(usize::from(n));
                let mut out = Vec::with_capacity(g.len().pow(3));
                for &(z, wz) in g {
                    let (w, ww) = ((z + 1.0) / 2.0, wz / 2.0);
                    for &(v, wv) in g {
                        for &(u, wu) in g {
                            out.push(Point { xi: [u * (1.0 - w), v * (1.0 - w), w], weight: wu * wv * ww * (1.0 - w) * (1.0 - w) });
                        }
                    }
                }
                out
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn legendre_rules_of_any_order() {
        // The tabulated rules, and every rule's exactness to degree 2n − 1: ∫ x^{2k} = 2/(2k + 1)
        // (the odd powers vanish by the mirrored nodes). The sums have n terms of one sign, each
        // within a few roundings of its own size (Higham, *Accuracy and Stability of Numerical
        // Algorithms*, 2nd ed., SIAM 2002, §4.2), and the nodes are good to rounding.
        for n in 1..=4 {
            for (&(x, w), &(gx, gw)) in legendre(n).unwrap().iter().zip(gauss_legendre(n)) {
                assert!((x - gx).abs() <= 4.0 * f64::EPSILON && (w - gw).abs() <= 4.0 * f64::EPSILON, "{n}: {x} {w} vs {gx} {gw}");
            }
        }
        for n in 1..=MAX_LEGENDRE {
            let g = legendre(n).unwrap();
            assert_eq!(g.len(), n);
            assert!(g.windows(2).all(|p| p[0].0 < p[1].0) && g.iter().zip(g.iter().rev()).all(|(a, b)| a.0 == -b.0 && a.1 == b.1));
            let tol = 16.0 * n as f64 * f64::EPSILON;
            for k in 0..n {
                let got: f64 = g.iter().map(|&(x, w)| w * x.powi(2 * k as i32)).sum();
                let exact = 2.0 / (2 * k + 1) as f64;
                assert!((got - exact).abs() <= tol * 2.0, "{n} x^{}: {got} vs {exact}", 2 * k);
            }
        }
        assert!(legendre(0).is_err() && legendre(MAX_LEGENDRE + 1).is_err());
        assert!(tet_conical(0).is_err() && tet_conical(1).is_err() && tet_conical(MAX_LEGENDRE + 1).is_err());
        // Two points per direction: exact for degree 1, the volume 1/6 among it.
        let two = tet_conical(2).unwrap();
        assert!((two.iter().map(|p| p.weight).sum::<f64>() * 6.0 - 1.0).abs() < 8.0 * f64::EPSILON);
        // The conical product to 12 points: degree 21, a sum of 12³ positive terms.
        let rule = tet_conical(12).unwrap();
        let tol = 16.0 * rule.len() as f64 * f64::EPSILON;
        for (a, b, c) in [(21, 0, 0), (0, 21, 0), (0, 0, 21), (7, 7, 7), (10, 5, 6)] {
            let got: f64 = rule.iter().map(|p| p.weight * p.xi[0].powi(a) * p.xi[1].powi(b) * p.xi[2].powi(c)).sum();
            let exact = tet_monomial(a as u32, b as u32, c as u32);
            assert!((got / exact - 1.0).abs() < tol, "ξ^{a} η^{b} ζ^{c}: {got} vs {exact}");
        }
    }

    /// ∫ ξ^a η^b ζ^c over the reference tetrahedron = a! b! c! / (a + b + c + 3)!.
    fn tet_monomial(a: u32, b: u32, c: u32) -> f64 {
        let f = |n: u32| (1..=n).map(f64::from).product::<f64>();
        f(a) * f(b) * f(c) / f(a + b + c + 3)
    }

    fn integrate(rule: Rule, a: i32, b: i32, c: i32) -> f64 {
        rule.points().iter().map(|p| p.weight * p.xi[0].powi(a) * p.xi[1].powi(b) * p.xi[2].powi(c)).sum()
    }

    #[test]
    fn tetrahedron_rules_are_exact_to_their_degree() {
        for (rule, degree) in [(Rule::TetCentroid, 1), (Rule::Tet4, 2), (Rule::TetConical(3), 3), (Rule::TetConical(4), 5)] {
            for a in 0..=degree {
                for b in 0..=degree - a {
                    for c in 0..=degree - a - b {
                        let exact = tet_monomial(a, b, c);
                        let got = integrate(rule, a as i32, b as i32, c as i32);
                        assert!((got - exact).abs() < 1e-14, "{rule:?} ξ^{a} η^{b} ζ^{c}: {got} vs {exact}");
                    }
                }
            }
        }
    }

    #[test]
    fn hexahedron_and_face_rules() {
        for n in 1..=4u8 {
            let d = 2 * i32::from(n) - 1;
            for a in 0..=d {
                // ∫_{-1}^{1} x^a dx.
                let exact_1d = if a % 2 == 1 { 0.0 } else { 2.0 / f64::from(a + 1) };
                let got = integrate(Rule::Hex(n), a, 0, 0);
                assert!((got - exact_1d * 4.0).abs() < 1e-14, "hex {n} x^{a}");
                let got = integrate(Rule::Quad(n), 0, a, 0);
                assert!((got - exact_1d * 2.0).abs() < 1e-14, "quad {n} y^{a}");
            }
        }
        // Wedge: ∫ ξ^a η^b ζ^c = a! b! / (a + b + 2)! · ∫ ζ^c, for a + b ≤ 2 and c ≤ 3.
        let f = |n: i32| (1..=n).map(f64::from).product::<f64>();
        for a in 0..=2 {
            for b in 0..=2 - a {
                for c in 0..=3 {
                    let line = if c % 2 == 1 { 0.0 } else { 2.0 / f64::from(c + 1) };
                    let got = integrate(Rule::Wedge, a, b, c);
                    assert!((got - f(a) * f(b) / f(a + b + 2) * line).abs() < 1e-15, "wedge ξ^{a} η^{b} ζ^{c}");
                }
            }
        }
        // Pyramid: ∫ ξ^a η^b ζ^c over the pyramid of base [−1, 1]² at ζ = 0 and apex (0, 0, 1)
        // = ∫_0^1 ζ^c ∫ ξ^a ∫ η^b over the square of half-width 1 − ζ: for even a, b,
        // 4/((a+1)(b+1)) ∫_0^1 ζ^c (1 − ζ)^(a+b+2) = 4/((a+1)(b+1)) · B(c + 1, a + b + 3).
        let beta = |p: i32, q: i32| f(p - 1) * f(q - 1) / f(p + q - 1);
        // Three points per direction are exact to degree 5 in w, i.e. a + b + c ≤ 3.
        for a in 0..=3 {
            for b in 0..=3 - a {
                for c in 0..=3 - a - b {
                    let exact = if a % 2 == 1 || b % 2 == 1 { 0.0 } else { 4.0 / f64::from((a + 1) * (b + 1)) * beta(c + 1, a + b + 3) };
                    let got = integrate(Rule::Pyramid(3), a, b, c);
                    assert!((got - exact).abs() < 1e-14, "pyramid ξ^{a} η^{b} ζ^{c}: {got} vs {exact}");
                }
            }
        }
        assert!((integrate(Rule::Pyramid(2), 0, 0, 0) - 4.0 / 3.0).abs() < 1e-15);
        // Triangle: ∫ ξ^a η^b = a! b! / (a + b + 2)!.
        for (rule, degree) in [(Rule::TriConical(3), 4), (Rule::TriConical(4), 6), (Rule::TriCentroid, 1), (Rule::Tri3, 2), (Rule::Tri7, 5)] {
            for a in 0..=degree {
                for b in 0..=degree - a {
                    let got = integrate(rule, a, b, 0);
                    assert!((got - f(a) * f(b) / f(a + b + 2)).abs() < 1e-14, "{rule:?} ξ^{a} η^{b}");
                }
            }
        }
    }
}
