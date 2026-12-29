//! Fatigue crack growth by Paris's law: the cycles a crack of a given shape takes from a first size
//! to fracture, under a constant stress range, by linear elastic fracture mechanics.
//!
//! The stress intensity range ΔK = Δσ g(crack) drives the growth per cycle
//!
//! ```text
//! da/dN = v₀ (ΔK / K₀)^m
//! ```
//!
//! (P. C. Paris, F. Erdogan, *A critical analysis of crack propagation laws*, J. Basic Eng. 85(4)
//! (1963) 528–533), written as the growth v₀ at one range K₀ because the usual coefficient
//! C = v₀ / K₀^m has a unit that depends on m. Below a threshold range nothing grows.
//!
//! **Load ratio** R = σ_min/σ_max. The crack is shut under compression, so of a cycle with R < 0
//! only the tensile part Δσ/(1 − R) counts (ASTM E647, *Standard Test Method for Measurement of
//! Fatigue Crack Growth Rates*). For R > 0 the law is read at ΔK/(1 − R)^(1−γ) (K. Walker, *The effect
//! of stress ratio during crack propagation and fatigue for 2024-T3 and 7075-T6 aluminum*, ASTM STP
//! 462 (1970) 1–14); γ = 1 is no effect. The threshold is compared with ΔK itself.
//!
//! **Shapes**, with the remote tension σ across the crack:
//! - *Centre*: a through crack of length 2a in a strip of width W,
//!   K = σ√(πa) (1 − 0.025α² + 0.06α⁴) √sec(πα/2), α = 2a/W; *edge*: a crack of depth a from one edge
//!   of a strip free to bend, K = σ√(πa) √(2W/(πa) tan θ) (0.752 + 2.02 a/W + 0.37 (1 − sin θ)³) / cos θ,
//!   θ = πa/(2W) (H. Tada, P. C. Paris, G. R. Irwin, *The Stress Analysis of Cracks Handbook*, 3rd ed.,
//!   ASME 2000, §2.1 and §2.11: within 0.1 % and 0.5 %).
//! - *Embedded*: a circle of radius a inside a large body, K = 2σ√(a/π) (I. N. Sneddon, Proc. R. Soc. A
//!   187 (1946) 229–260).
//! - *Surface*: a half ellipse of depth a and half length c in a plate of thickness t and width W, by
//!   the equations of J. C. Newman, I. S. Raju (*An empirical stress-intensity factor equation for the
//!   surface crack*, Eng. Fract. Mech. 15 (1981) 185–192; for a > c, *Stress-intensity factor equations
//!   for cracks in three-dimensional finite bodies*, ASTM STP 791 (1983) I-238–I-265). It grows at its
//!   deepest point and at the surface, each with its own ΔK, so its shape changes.
//!
//! The growth is integrated by the classical Runge–Kutta method in s, ds = d ln a + d ln c, in which
//! every state is of the same order however fast the crack runs, and stops at the first of: the
//! toughness reached by K_max, the size asked for, the far face, or the end of the equation's range.

use std::f64::consts::PI;

use crate::{Error, Result};

/// The largest exponent m: metals have 2 to 4, brittle solids up to a few tens.
pub const MAX_EXPONENT: f64 = 100.0;
/// The step of s: the crack grows by a hundredth.
const STEP: f64 = 0.01;
/// Steps taken at most: the crack would have grown by e⁵⁰ along both axes.
const MAX_STEPS: usize = 10_000;
/// Largest crack over the width (of the strip, or half of it) the strip equations are read at.
const MAX_WIDTH_SHARE: f64 = 0.95;
/// Newman and Raju's range: the length over the plate's width, and the depth over the half length.
const MAX_LENGTH_SHARE: f64 = 0.5;
const MAX_ASPECT: f64 = 2.0;

/// The crack's shape and the body it is in; a body without a width is unbounded.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Shape {
    Centre { width: Option<f64> },
    Edge { width: Option<f64> },
    Embedded,
    Surface { half_length: f64, thickness: f64, width: Option<f64> },
}

/// The material's growth law.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Law {
    /// Growth per cycle v₀ at the range `reference` K₀.
    pub rate: f64,
    pub reference: f64,
    pub exponent: f64,
    /// The range at and below which nothing grows.
    pub threshold: Option<f64>,
    /// Walker's γ, 0 to 1.
    pub walker: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Input {
    pub shape: Shape,
    /// The first size a: the depth of an edge or surface crack, half the length of a centre crack,
    /// the radius of an embedded one.
    pub size: f64,
    /// The stress range Δσ and ratio R = σ_min/σ_max.
    pub range: f64,
    pub ratio: f64,
    pub law: Law,
    /// The fracture toughness K_c.
    pub toughness: Option<f64>,
    /// The size to stop at.
    pub until: Option<f64>,
}

/// Why the growth ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum End {
    /// K_max reached the toughness.
    Fracture,
    /// The size asked for.
    Size,
    /// A surface crack reached the far face.
    Through,
    /// The stress intensity equation ends here.
    Range,
    /// Both ranges are at or below the threshold: the crack does not grow.
    Arrested,
}

/// The crack after `cycles`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    pub cycles: f64,
    pub size: f64,
    /// Half the length of a surface crack along the surface.
    pub half_length: Option<f64>,
    /// ΔK of the tensile part of the cycle, at the deepest point (the tip of the other shapes).
    pub range: f64,
    /// ΔK where a surface crack meets the surface.
    pub surface_range: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Life {
    /// From the first size to the last.
    pub points: Vec<Point>,
    pub end: End,
}

/// K/(σ√(πa)) of a centre crack at α = 2a/W.
fn centre(alpha: f64) -> f64 {
    let a2 = alpha * alpha;
    (1.0 - 0.025 * a2 + 0.06 * a2 * a2) / libm::cos(0.5 * PI * alpha).sqrt()
}

/// K/(σ√(πa)) of an edge crack at α = a/W.
fn edge(alpha: f64) -> f64 {
    let theta = 0.5 * PI * alpha;
    let (sin, cos) = (libm::sin(theta), libm::cos(theta));
    let short = if theta > 0.0 { (sin / (cos * theta)).sqrt() } else { 1.0 };
    let s = 1.0 - sin;
    short * (0.752 + 2.02 * alpha + 0.37 * s * s * s) / cos
}

/// K/(σ√(πa)) of a surface crack at its deepest point and at the surface: a/c, a/t and c/b, b half
/// the plate's width.
fn surface(aspect: f64, depth: f64, length: f64) -> [f64; 2] {
    let d2 = depth * depth;
    let fw = 1.0 / libm::cos(0.5 * PI * length * depth.sqrt()).sqrt();
    let (q, m, g, [deep, side]) = if aspect <= 1.0 {
        let q = 1.0 + 1.464 * libm::pow(aspect, 1.65);
        let m3 = 0.5 - 1.0 / (0.65 + aspect) + 14.0 * libm::pow(1.0 - aspect, 24.0);
        let m = 1.13 - 0.09 * aspect + (0.89 / (0.2 + aspect) - 0.54) * d2 + m3 * d2 * d2;
        (q, m, 1.1 + 0.35 * d2, [1.0, aspect.sqrt()])
    } else {
        let r = 1.0 / aspect;
        let r4 = r * r * r * r;
        let q = 1.0 + 1.464 * libm::pow(r, 1.65);
        let m = r.sqrt() * (1.0 + 0.04 * r) + 0.2 * r4 * d2 - 0.11 * r4 * d2 * d2;
        (q, m, 1.1 + 0.35 * r * d2, [r.sqrt(), 1.0])
    };
    let f = m * fw / q.sqrt();
    [f * deep, f * side * g]
}

/// ln a, ln c and the cycles.
type State = [f64; 3];

impl Input {
    /// K/σ at the deepest point (or the tip) and at the surface.
    fn intensity(&self, a: f64, c: f64) -> [f64; 2] {
        let root = (PI * a).sqrt();
        match self.shape {
            Shape::Centre { width } => [root * width.map_or(1.0, |w| centre(2.0 * a / w)); 2],
            Shape::Edge { width } => [root * edge(width.map_or(0.0, |w| a / w)); 2],
            Shape::Embedded => [2.0 * (a / PI).sqrt(); 2],
            Shape::Surface { thickness, width, .. } => surface(a / c, a / thickness, width.map_or(0.0, |w| 2.0 * c / w)).map(|f| f * root),
        }
    }

    /// The tensile part of the stress range, which is what opens the crack.
    fn tensile(&self) -> f64 {
        if self.ratio < 0.0 { self.range / (1.0 - self.ratio) } else { self.range }
    }

    fn rate(&self, range: f64) -> Result<f64> {
        let law = &self.law;
        if law.threshold.is_some_and(|k| range <= k) {
            return Ok(0.0);
        }
        let ratio = self.ratio.max(0.0);
        let read = range / libm::pow(1.0 - ratio, 1.0 - law.walker);
        if read <= 0.0 {
            return Ok(0.0);
        }
        // In logarithms: a power of a small ratio underflows before the rate multiplies it back.
        let log = libm::log(law.rate) + law.exponent * libm::log(read / law.reference);
        let grown = libm::exp(log);
        if grown == 0.0 && log.is_finite() {
            return Err(Error::Invalid("the growth rate is below the range of numbers: the crack does not grow in any way it can be counted".into()));
        }
        Ok(grown)
    }

    /// d(ln a, ln c, N)/ds; `None` when nothing grows.
    fn slope(&self, [la, lc, _]: State) -> Result<Option<State>> {
        let (a, c) = (libm::exp(la), libm::exp(lc));
        let [g_deep, g_side] = self.intensity(a, c);
        let (deep, side) = (self.rate(g_deep * self.tensile())?, self.rate(g_side * self.tensile())?);
        let (va, vc) = (deep / a, if matches!(self.shape, Shape::Surface { .. }) { side / c } else { deep / a });
        let sum = va + vc;
        if !sum.is_finite() || (sum > 0.0 && !(1.0 / sum).is_finite()) {
            return Err(Error::Invalid(
                "the growth per cycle is out of the range of numbers: check the growth law's reference range and exponent".into(),
            ));
        }
        Ok((sum > 0.0).then(|| [va / sum, vc / sum, 1.0 / sum]))
    }

    /// One Runge–Kutta step of length h.
    fn advance(&self, y: State, h: f64) -> Result<Option<State>> {
        let along = |k: &State, t: f64| -> State { std::array::from_fn(|i| y[i] + t * k[i]) };
        let Some(k1) = self.slope(y)? else { return Ok(None) };
        let Some(k2) = self.slope(along(&k1, 0.5 * h))? else { return Ok(None) };
        let Some(k3) = self.slope(along(&k2, 0.5 * h))? else { return Ok(None) };
        let Some(k4) = self.slope(along(&k3, h))? else { return Ok(None) };
        // Each weighted slope first, so that the sum cannot overflow where the weights do not.
        let (w, d) = (h / 6.0, h / 3.0);
        let next: State = std::array::from_fn(|i| y[i] + w * k1[i] + d * k2[i] + d * k3[i] + w * k4[i]);
        if next.iter().any(|x| !x.is_finite()) {
            return Err(Error::Invalid("the crack's size or cycles leave the range of numbers: check the growth law and the step".into()));
        }
        Ok(Some(next))
    }

    /// What ends the growth at this size, if anything does.
    fn end(&self, [la, lc, _]: State) -> Option<End> {
        let (a, c) = (libm::exp(la), libm::exp(lc));
        let highest = self.range / (1.0 - self.ratio);
        if self.toughness.is_some_and(|k| self.intensity(a, c).iter().any(|g| g * highest >= k)) {
            return Some(End::Fracture);
        }
        if self.until.is_some_and(|u| a >= u) {
            return Some(End::Size);
        }
        let past = match self.shape {
            Shape::Centre { width } => width.is_some_and(|w| 2.0 * a >= MAX_WIDTH_SHARE * w),
            Shape::Edge { width } => width.is_some_and(|w| a >= MAX_WIDTH_SHARE * w),
            Shape::Embedded => false,
            Shape::Surface { thickness, width, .. } => {
                if a >= thickness {
                    return Some(End::Through);
                }
                // Newman and Raju's depth limit for long cracks.
                let deepest = if a < 0.2 * c { 1.25 * (a / c + 0.6) } else { 1.0 };
                a >= deepest * thickness || a > MAX_ASPECT * c || width.is_some_and(|w| 2.0 * c >= MAX_LENGTH_SHARE * w)
            }
        };
        past.then_some(End::Range)
    }

    fn point(&self, [la, lc, cycles]: State) -> Point {
        let (a, c) = (libm::exp(la), libm::exp(lc));
        let [deep, side] = self.intensity(a, c).map(|g| g * self.tensile());
        let on_surface = matches!(self.shape, Shape::Surface { .. });
        Point { cycles, size: a, half_length: on_surface.then_some(c), range: deep, surface_range: on_surface.then_some(side) }
    }

    fn validate(&self) -> Result<()> {
        let law = &self.law;
        let (half_length, thickness, width) = match self.shape {
            Shape::Centre { width } | Shape::Edge { width } => (None, None, width),
            Shape::Embedded => (None, None, None),
            Shape::Surface { half_length, thickness, width } => (Some(half_length), Some(thickness), width),
        };
        for (what, v) in [
            ("crack's size", Some(self.size)),
            ("surface crack's half length", half_length),
            ("plate's thickness", thickness),
            ("width", width),
            ("stress range", Some(self.range)),
            ("growth per cycle", Some(law.rate)),
            ("reference range", Some(law.reference)),
            ("threshold", law.threshold),
            ("toughness", self.toughness),
            ("size to stop at", self.until),
        ] {
            if let Some(v) = v
                && !(v > 0.0 && v.is_finite())
            {
                return Err(Error::Invalid(format!("the {what} must be above zero, got {v}")));
            }
        }
        if !(law.exponent > 0.0 && law.exponent <= MAX_EXPONENT) {
            return Err(Error::Invalid(format!("the growth law's exponent must be above 0 and at most {MAX_EXPONENT}, got {}", law.exponent)));
        }
        if !(0.0..=1.0).contains(&law.walker) {
            return Err(Error::Invalid(format!("Walker's exponent γ is a number from 0 to 1, got {}", law.walker)));
        }
        if !(self.ratio < 1.0 && self.ratio.is_finite()) {
            return Err(Error::Invalid(format!("the stress ratio R = σmin/σmax must be below 1, got {}", self.ratio)));
        }
        Ok(())
    }
}

/// Grow the crack until something ends it.
pub fn grow(input: &Input) -> Result<Life> {
    input.validate()?;
    let c = if let Shape::Surface { half_length, .. } = input.shape { half_length } else { input.size };
    let mut y: State = [libm::log(input.size), libm::log(c), 0.0];
    if let Some(end) = input.end(y) {
        return Err(Error::Invalid(
            match end {
                End::Fracture => "the first crack already fractures: K at the top of the cycle is at or above the toughness",
                End::Size => "the crack starts at or past the size to stop at",
                End::Through => "the crack starts as deep as the plate is thick",
                End::Range | End::Arrested => {
                    "the first crack is outside the stress intensity equation: too long for the width, or too deep for its length or the thickness"
                }
            }
            .into(),
        ));
    }
    let mut points = vec![input.point(y)];
    for _ in 0..MAX_STEPS {
        let Some(next) = input.advance(y, STEP)? else { return Ok(Life { points, end: End::Arrested }) };
        let Some(mut end) = input.end(next) else {
            y = next;
            points.push(input.point(y));
            continue;
        };
        // The part of the step that just reaches the end.
        let (mut lo, mut hi, mut last) = (0.0, STEP, next);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            let Some(at) = input.advance(y, mid)? else { break };
            match input.end(at) {
                Some(e) => (hi, last, end) = (mid, at, e),
                None => lo = mid,
            }
        }
        points.push(input.point(last));
        return Ok(Life { points, end });
    }
    Err(Error::Invalid("nothing ends the growth: give the toughness, a size to stop at, or the body's width".into()))
}

#[cfg(test)]
mod tests {
    use super::*;

    const MPA: f64 = 1e6;

    fn law(exponent: f64) -> Law {
        // 1e-8 m per cycle at 10 MPa√m.
        Law { rate: 1e-8, reference: 10.0 * MPA, exponent, threshold: None, walker: 1.0 }
    }

    fn input(shape: Shape, size: f64, exponent: f64) -> Input {
        Input { shape, size, range: 100.0 * MPA, ratio: 0.0, law: law(exponent), toughness: None, until: None }
    }

    /// Paris's law integrated for ΔK = YΔσ√(πa): N = (a₀^(1−m/2) − a₁^(1−m/2)) / ((m/2 − 1) v₀ (YΔσ√π/K₀)^m),
    /// and ln(a₁/a₀) / (v₀ (YΔσ√π/K₀)²) for m = 2.
    #[test]
    fn a_constant_geometry_factor_has_a_closed_form() {
        let (from, to) = (1e-3_f64, 2e-2_f64);
        for (shape, y) in [(Shape::Centre { width: None }, 1.0), (Shape::Edge { width: None }, 1.122), (Shape::Embedded, 2.0 / PI)] {
            for m in [2.0, 3.0, 4.0, 12.5] {
                let life = grow(&Input { until: Some(to), ..input(shape, from, m) }).unwrap();
                let speed = 1e-8 * (y * 10.0 * PI.sqrt()).powf(m);
                let p = 1.0 - 0.5 * m;
                let want = if m == 2.0 { (to / from).ln() / speed } else { (to.powf(p) - from.powf(p)) / (p * speed) };
                let last = life.points.last().unwrap();
                assert!((last.cycles / want - 1.0).abs() < 1e-8, "{shape:?} {m}: {} vs {want}", last.cycles);
                assert!((last.size / to - 1.0).abs() < 1e-12 && life.end == End::Size);
                assert!(life.points.windows(2).all(|w| w[0].size < w[1].size && w[0].cycles < w[1].cycles));
            }
        }
    }

    /// Fracture at the size where σ_max√(πa) is the toughness; no growth at or below the threshold.
    #[test]
    fn the_toughness_and_the_threshold_bound_the_growth() {
        let base = input(Shape::Centre { width: None }, 1e-3, 3.0);
        // σ_max = 200 MPa at R = 0.5.
        let life = grow(&Input { ratio: 0.5, toughness: Some(50.0 * MPA), ..base }).unwrap();
        let size = (50.0_f64 / 200.0).powi(2) / PI;
        assert!((life.points.last().unwrap().size / size - 1.0).abs() < 1e-12 && life.end == End::Fracture);
        let first = 100.0 * MPA * (PI * 1e-3).sqrt();
        let still = grow(&Input { law: Law { threshold: Some(1.0001 * first), ..law(3.0) }, ..base }).unwrap();
        assert_eq!((still.end, still.points.len()), (End::Arrested, 1));
        let moves = Input { law: Law { threshold: Some(0.9999 * first), ..law(3.0) }, until: Some(2e-3), ..base };
        assert_eq!(grow(&moves).unwrap().end, End::Size);
    }

    /// R < 0 counts the tensile part of the range alone; R > 0 speeds the growth by (1 − R)^(−(1−γ)m).
    #[test]
    fn the_stress_ratio_shuts_the_crack_or_speeds_it() {
        let cycles = |ratio: f64, walker: f64| {
            let i = Input { ratio, until: Some(5e-3), law: Law { walker, ..law(3.0) }, ..input(Shape::Embedded, 1e-3, 3.0) };
            grow(&i).unwrap().points.last().unwrap().cycles
        };
        assert!((cycles(-1.0, 0.5) / cycles(0.0, 0.5) - 8.0).abs() < 1e-9);
        assert!((cycles(0.0, 0.5) / cycles(0.5, 0.5) - 2f64.powf(1.5)).abs() < 1e-9);
        assert!((cycles(0.5, 1.0) / cycles(0.0, 1.0) - 1.0).abs() < 1e-12);
    }

    /// The strip equations against other published ones: an edge crack against the polynomial of W. F.
    /// Brown, J. E. Srawley (ASTM STP 410, 1966, for a/W ≤ 0.6; it is 1.3 % off at 0.05), a centre crack against the secant
    /// of C. E. Feddersen (ASTM STP 410, 1966, discussion).
    #[test]
    fn strip_factors_agree_with_other_published_equations() {
        for i in 0..=12 {
            let x = 0.05 * f64::from(i);
            let polynomial = 1.12 - 0.231 * x + 10.55 * x * x - 21.72 * x.powi(3) + 30.39 * x.powi(4);
            assert!((edge(x) / polynomial - 1.0).abs() < 0.015, "{x}: {} vs {polynomial}", edge(x));
            let secant = (1.0 / (0.5 * PI * x).cos()).sqrt();
            assert!((centre(x) / secant - 1.0).abs() < 0.005, "{x}: {}", centre(x));
        }
        assert!((edge(0.0) - 1.122).abs() < 1e-12 && centre(0.0) == 1.0);
    }

    /// A long shallow surface crack is an edge crack (1.13 against 1.12), a half circle has 1.04 × 2/π at
    /// its deepest point and 1.1 times that at the surface, and the two branches meet at a = c.
    #[test]
    fn surface_factors_have_their_limits() {
        assert!((surface(1e-9, 0.0, 0.0)[0] / 1.13 - 1.0).abs() < 1e-6);
        let [deep, side] = surface(1.0, 0.0, 0.0);
        assert!((deep / (1.04 * 2.0 / PI) - 1.0).abs() < 2e-3 && (side / deep - 1.1).abs() < 1e-12, "{deep} {side}");
        for depth in [0.0, 0.3, 0.8] {
            let (below, above) = (surface(1.0, depth, 0.2), surface(1.0 + 1e-9, depth, 0.2));
            assert!(below.iter().zip(above).all(|(a, b)| (a / b - 1.0).abs() < 0.02), "{below:?} {above:?}");
        }
    }

    /// In a thick plate a surface crack settles to the shape that keeps itself, dc/da = c/a, from a
    /// scratch as from a deep start; then the plate's far face ends it.
    #[test]
    fn a_surface_crack_finds_its_shape_and_breaks_through() {
        let start = |c: f64, t: f64| input(Shape::Surface { half_length: c, thickness: t, width: None }, 1e-3, 3.0);
        let mut settled = Vec::new();
        for c in [6e-4, 1e-3, 1e-2] {
            let life = grow(&Input { until: Some(1.0), ..start(c, 1e4) }).unwrap();
            let p = life.points.last().unwrap();
            let own = p.size / p.half_length.unwrap();
            let grown = (p.range / p.surface_range.unwrap()).powi(3);
            assert!((grown / own - 1.0).abs() < 0.02, "{c}: {own} {grown}");
            settled.push(own);
        }
        assert!(settled.iter().all(|a| (a / settled[0] - 1.0).abs() < 0.02), "{settled:?}");
        let life = grow(&start(2e-3, 0.01)).unwrap();
        assert_eq!(life.end, End::Through);
        assert!((life.points.last().unwrap().size / 0.01 - 1.0).abs() < 1e-12);
        let narrow = Input { shape: Shape::Surface { half_length: 2e-3, thickness: 0.01, width: Some(0.01) }, ..start(2e-3, 0.01) };
        assert_eq!(grow(&narrow).unwrap().end, End::Range);
    }

    #[test]
    fn hostile_inputs_are_errors() {
        let base = Input { until: Some(1e-2), ..input(Shape::Centre { width: Some(0.1) }, 1e-3, 3.0) };
        let surface = |half_length: f64, thickness: f64| Shape::Surface { half_length, thickness, width: None };
        for bad in [
            Input { size: 0.0, ..base },
            Input { size: f64::NAN, ..base },
            Input { size: 0.05, ..base },
            Input { size: 0.02, ..base },
            Input { range: -1.0, ..base },
            Input { ratio: 1.0, ..base },
            Input { ratio: f64::NEG_INFINITY, ..base },
            Input { toughness: Some(1.0), ..base },
            Input { law: law(0.0), ..base },
            Input { law: law(1e3), ..base },
            Input { law: Law { walker: 1.5, ..law(3.0) }, ..base },
            Input { law: Law { reference: 1e-300, ..law(100.0) }, ..base },
            Input { law: Law { reference: 1e300, ..law(100.0) }, ..base },
            Input { shape: surface(1e-3, 1e-3), ..base },
            Input { shape: surface(1e-4, 1.0), ..base },
            Input { shape: Shape::Embedded, until: None, ..base },
        ] {
            let r = grow(&bad);
            assert!(r.is_err() || r.as_ref().is_ok_and(|l| l.end == End::Arrested), "{bad:?}: {r:?}");
        }
    }
}
