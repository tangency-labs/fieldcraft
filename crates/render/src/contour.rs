//! Banded contour plots: a range of nodal values cut into equal bands, each drawn in one colour.
//!
//! A triangle with values at its corners is split exactly along the band boundaries (the
//! values vary linearly across it), so every piece lies in one band and the band edges are
//! sharp iso-lines on any renderer, with no shader support: the GPU viewport and the CPU
//! rasterizer draw the same flat-coloured pieces.

use crate::{Rgb, SceneTri, Vec3};

/// Equal bands from `min` to `max`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bands {
    pub min: f64,
    pub max: f64,
    pub count: u32,
    /// Values above `max` go to an extra band, [`Bands::count`] (drawn in the "over" colour), not
    /// to the top band: the range was clamped below the field's maximum.
    pub over: bool,
    /// The field is signed (see [`Bands::centred`]): [`bands_color`] draws it with the diverging map.
    pub diverging: bool,
    /// The field extends below `min` (a clamped legend): a diverging map then gives those values an "under" band,
    /// [`Bands::under_band`], drawn in [`diverging_beyond`]. A sequential map keeps them in the bottom band.
    pub clipped_below: bool,
    /// The colours run into each other ([`Bands::smoothed`]) over a legend of this many intervals; `None` draws each
    /// band in one colour.
    pub intervals: Option<u32>,
}

/// Steps of a smooth colour scale: the colours at their middles are mixed in between, so only the scale's bends are
/// rounded, by half a step. Odd, for a signed field's zero to keep its colour.
const SMOOTH_STEPS: u32 = 33;

impl Bands {
    /// `count` bands over `[min, max]`; a range of one value (or none) is one band around it.
    pub fn new(min: f64, max: f64, count: u32) -> Bands {
        let count = count.max(1);
        if !(min.is_finite() && max.is_finite()) {
            return Bands { min: 0.0, max: 0.0, count, over: false, diverging: false, clipped_below: false, intervals: None };
        }
        Bands { min: min.min(max), max: max.max(min), count, over: false, diverging: false, clipped_below: false, intervals: None }
    }

    /// The bands of a field ranging over `[min, max]` drawn over `[lo, hi]` where given (a
    /// clamped legend): values below `lo` go to the bottom band, values above `hi` to the "over"
    /// band. A clamp that leaves no range (lo ≥ hi) is ignored.
    pub fn clamped(min: f64, max: f64, lo: Option<f64>, hi: Option<f64>, count: u32) -> Bands {
        let (a, b) = (lo.filter(|v| v.is_finite()).unwrap_or(min), hi.filter(|v| v.is_finite()).unwrap_or(max));
        if !(a < b) {
            return Bands::new(min, max, count);
        }
        Bands { over: max > b, clipped_below: min < a, ..Bands::new(a, b, count) }
    }

    /// These bands for a signed field, drawn with the diverging map: an odd count when the range is symmetric about
    /// zero (one more when the count is even), so zero lies mid-band and a field at rest is one colour, not two.
    pub fn centred(self) -> Bands {
        let symmetric = self.max > 0.0 && self.min == -self.max;
        let count = if symmetric && self.count.is_multiple_of(2) { self.count + 1 } else { self.count };
        Bands { count, diverging: true, ..self }
    }

    /// These bands with the colours running into each other: only how values are drawn changes, and the legend keeps
    /// its intervals ([`Bands::legend`]).
    pub fn smoothed(self) -> Bands {
        Bands { count: SMOOTH_STEPS, intervals: Some(self.intervals.unwrap_or(self.count)), ..self }
    }

    /// The bands as the legend divides them: a smooth scale's intervals.
    pub fn legend(&self) -> Bands {
        Bands { count: self.intervals.unwrap_or(self.count), intervals: None, ..*self }
    }

    /// The colour of a value, `color` giving a band's: the band's own, or on a smooth scale the mix of the two bands
    /// whose middles it lies between.
    pub fn color_at(&self, v: f64, color: &impl Fn(Option<u32>) -> Rgb) -> Rgb {
        let own = self.band(v);
        let beyond = own.is_none_or(|k| self.is_over(k) || self.is_under(k));
        if self.intervals.is_none() || beyond || !(self.max > self.min) {
            return color(own);
        }
        // Halved, for a range wider than the largest number.
        let share = (v * 0.5 - self.min * 0.5) / (self.max * 0.5 - self.min * 0.5);
        let last = self.count.saturating_sub(1);
        let x = (share * f64::from(self.count) - 0.5).clamp(0.0, f64::from(last));
        let k = (x.floor() as u32).min(last);
        color(Some(k)).mix(color(Some((k + 1).min(last))), x - f64::from(k))
    }

    /// The value at the middle of band `k`.
    fn middle(&self, k: u32) -> f64 {
        0.5 * self.level(k) + 0.5 * self.level(k + 1)
    }

    /// Whether band `k` is the "over" band (values above a clamped maximum).
    pub fn is_over(&self, k: u32) -> bool {
        self.over && k == self.count
    }

    /// The "under" band, after the "over" one when both exist: values below a clamped minimum of a diverging map.
    pub fn under_band(&self) -> Option<u32> {
        (self.diverging && self.clipped_below).then(|| self.count + u32::from(self.over))
    }

    /// Whether band `k` is the "under" band.
    pub fn is_under(&self, k: u32) -> bool {
        self.under_band() == Some(k)
    }

    /// The band a value lies in (values outside the range go to the end bands); `None` for a
    /// value that is not a number.
    pub fn band(&self, v: f64) -> Option<u32> {
        if v.is_nan() {
            return None;
        }
        if self.over && v > self.max {
            return Some(self.count);
        }
        if v < self.min
            && self.max > self.min
            && let Some(under) = self.under_band()
        {
            return Some(under);
        }
        if self.max <= self.min {
            return Some(self.count / 2);
        }
        if v <= self.min {
            return Some(0);
        }
        Some(self.crossed_cuts(v, true).min(self.count.saturating_sub(1)))
    }

    /// The first and last bands occupied by the interpolated interior of a line or triangle.
    /// A cut at the highest sample touches the boundary only. A constant field keeps its
    /// point color, including at a clamped maximum.
    pub fn interior_bands(&self, values: &[f64]) -> Option<(u32, u32)> {
        let &first = values.first()?;
        if values.iter().any(|v| v.is_nan()) {
            return None;
        }
        let (low, high) = values.iter().fold((first, first), |(low, high), &v| (low.min(v), high.max(v)));
        if low == high || self.min == self.max {
            let band = self.band(low)?;
            return Some((band, band));
        }
        Some((self.crossed_cuts(low, true), self.crossed_cuts(high, false)))
    }

    fn crossed_cuts(&self, value: f64, inclusive: bool) -> u32 {
        let mut low = 0;
        let mut high = if self.over { self.count } else { self.count.saturating_sub(1) };
        while low < high {
            let k = low + (high - low).div_ceil(2);
            let cut = self.level(k);
            if cut < value || (inclusive && cut == value) {
                low = k;
            } else {
                high = k - 1;
            }
        }
        low
    }

    /// The value between band `k − 1` and band `k` (`level(0)` is `min`, `level(count)` `max`).
    pub fn level(&self, k: u32) -> f64 {
        if k == 0 {
            return self.min;
        }
        if k == self.count {
            return self.max;
        }
        let scaled = (self.max - self.min) * f64::from(k);
        if scaled.is_finite() {
            self.min + scaled / f64::from(self.count)
        } else {
            let fraction = f64::from(k) / f64::from(self.count);
            self.min * (1.0 - fraction) + self.max * fraction
        }
    }
}

/// The smallest and largest finite value; `None` with no finite value.
pub fn min_max(values: impl IntoIterator<Item = f64>) -> Option<(f64, f64)> {
    values.into_iter().filter(|v| v.is_finite()).fold(None, |r, v| Some(r.map_or((v, v), |(lo, hi): (f64, f64)| (lo.min(v), hi.max(v)))))
}

/// A field's automatic colour range with some nodes left out (a wall layer whose values would flatten the rest).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayerRange {
    /// The range of the nodes kept: symmetric about zero for a signed field; `(0, 0)` with no finite value.
    pub range: (f64, f64),
    /// The extremes of the nodes left out, whether or not they lie in the range.
    pub left_out: Option<(f64, f64)>,
}

impl LayerRange {
    /// The left-out extremes when they lie beyond `[lo, hi]` (the end bands hold them).
    pub fn beyond(&self, lo: f64, hi: f64) -> Option<(f64, f64)> {
        self.left_out.filter(|&(a, b)| a < lo || b > hi)
    }

    /// The left-out extremes beyond the range itself.
    pub fn wall(&self) -> Option<(f64, f64)> {
        self.beyond(self.range.0, self.range.1)
    }
}

/// The colour range of `values` (one per `labels`) over the nodes not in `left_out` (sorted labels). Every node sets it
/// when there is no other finite value (or, for a `signed` field, no other nonzero one).
pub fn layer_range(labels: &[u32], values: &[f64], left_out: &[u32], signed: bool) -> LayerRange {
    let split = |out: bool| labels.iter().zip(values).filter(move |(l, _)| left_out.binary_search(l).is_ok() == out).map(|(_, v)| *v);
    let kept = min_max(split(false)).filter(|(lo, hi)| !signed || lo.abs().max(hi.abs()) > 0.0).or_else(|| min_max(values.iter().copied()));
    let range = kept.map_or((0.0, 0.0), |(lo, hi)| if signed { (-lo.abs().max(hi.abs()), lo.abs().max(hi.abs())) } else { (lo, hi) });
    LayerRange { range, left_out: min_max(split(true)) }
}

/// Split a triangle (corners `p`, values `v`) into pieces that each lie in one band, and hand
/// each piece (a convex polygon of 3 to 5 corners) to `out` with its band. A triangle with a
/// value that is not a number is handed whole, with no band.
pub fn split_triangle(p: [Vec3; 3], v: [f64; 3], bands: &Bands, out: &mut impl FnMut(&[Vec3], Option<u32>)) {
    let Some((lo, hi)) = bands.interior_bands(&v) else {
        out(&p, None);
        return;
    };
    // One band, unless a value lies below a clipped minimum: that part goes to the under band, as the over side's does.
    let under = bands.under_band().is_some() && v.iter().any(|x| *x < bands.min);
    if lo == hi && !under {
        out(&p, Some(lo));
        return;
    }
    let poly: Vec<(Vec3, f64)> = p.into_iter().zip(v).collect();
    for k in lo..=hi {
        // The end bands also hold the values beyond the range, but for the "over" band above a
        // clamped maximum.
        let below = if k == 0 && bands.under_band().is_none() { f64::NEG_INFINITY } else { bands.level(k.min(bands.count)) };
        let above = if k >= bands.count || (k + 1 == bands.count && !bands.over) { f64::INFINITY } else { bands.level(k + 1) };
        if below >= above {
            continue;
        }
        let piece = clip(&clip(&poly, below, true), above, false);
        if piece.len() >= 3 {
            let pts: Vec<Vec3> = piece.iter().map(|(q, _)| *q).collect();
            out(&pts, Some(k));
        }
    }
    if let Some(under) = bands.under_band() {
        let piece = clip(&poly, bands.min, false);
        if piece.len() >= 3 && poly.iter().any(|(_, v)| *v < bands.min) {
            let pts: Vec<Vec3> = piece.iter().map(|(q, _)| *q).collect();
            out(&pts, Some(under));
        }
    }
}

/// [`split_triangle`] with each piece fanned into scene triangles of `normal`, coloured by `color`
/// of its band, or on a smooth scale ([`Bands::smoothed`]) by its corners' values (`None`: a value that is not a number, whose piece carries
/// no result and is lit like the model).
pub fn banded(p: [Vec3; 3], v: [f64; 3], normal: Vec3, bands: &Bands, color: &impl Fn(Option<u32>) -> Rgb, out: &mut Vec<SceneTri>) {
    if bands.intervals.is_some() && bands.max > bands.min && !v.iter().any(|v| v.is_nan()) {
        return blended(p, v, normal, bands, color, out);
    }
    split_triangle(p, v, bands, &mut |piece, band| {
        let (color, plain) = (color(band), band.is_none());
        for k in 1..piece.len().saturating_sub(1) {
            if let (Some(&a), Some(&b), Some(&c)) = (piece.first(), piece.get(k), piece.get(k + 1)) {
                out.push(SceneTri { plain, ..SceneTri::flat([a, b, c], normal, color) });
            }
        }
    });
}

/// [`banded`] on a smooth scale: cut where the colour's slope changes (the bands' middles) and at a clamped end, each
/// piece with its corners' colours.
fn blended(p: [Vec3; 3], v: [f64; 3], normal: Vec3, bands: &Bands, color: &impl Fn(Option<u32>) -> Rgb, out: &mut Vec<SceneTri>) {
    let (low, high) = v.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    if low == high {
        out.push(SceneTri::flat(p, normal, bands.color_at(low, color)));
        return;
    }
    let poly: Vec<(Vec3, f64)> = p.into_iter().zip(v).collect();
    let mut fan = |piece: &[(Vec3, f64)], flat: Option<Rgb>| {
        for k in 1..piece.len().saturating_sub(1) {
            if let (Some(&(a, va)), Some(&(b, vb)), Some(&(c, vc))) = (piece.first(), piece.get(k), piece.get(k + 1)) {
                let own = flat.unwrap_or_else(|| bands.color_at((va + vb + vc) / 3.0, color));
                let colors = flat.is_none().then(|| [va, vb, vc].map(|v| bands.color_at(v, color)));
                out.push(SceneTri { colors, ..SceneTri::flat([a, b, c], normal, own) });
            }
        }
    };
    let under = bands.under_band();
    if let Some(k) = under.filter(|_| low < bands.min) {
        fan(&clip(&poly, bands.min, false), Some(color(Some(k))));
    }
    // Between the middles of bands k - 1 and k; before the first and after the last the colour stays.
    let within = |v: f64| bands.band(v.clamp(bands.min, bands.max)).unwrap_or(0);
    for k in within(low)..=(within(high) + 1).min(bands.count) {
        let from = if k > 0 { bands.middle(k - 1) } else { under.map_or(f64::NEG_INFINITY, |_| bands.min) };
        let to = if k < bands.count {
            bands.middle(k)
        } else if bands.over {
            bands.max
        } else {
            f64::INFINITY
        };
        let end = if k == 0 { Some(color(Some(0))) } else { (k == bands.count).then(|| color(Some(k - 1))) };
        fan(&clip(&clip(&poly, from, true), to, false), end);
    }
    if bands.over && high > bands.max {
        fan(&clip(&poly, bands.max, true), Some(color(Some(bands.count))));
    }
}

/// The part of a convex polygon where the value is at least (`keep_above`) or at most `level`
/// (Sutherland–Hodgman against one level).
pub fn clip(poly: &[(Vec3, f64)], level: f64, keep_above: bool) -> Vec<(Vec3, f64)> {
    if level.is_infinite() {
        return poly.to_vec();
    }
    let inside = |v: f64| if keep_above { v >= level } else { v <= level };
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (i, &(a, va)) in poly.iter().enumerate() {
        let Some(&(b, vb)) = poly.get((i + 1) % poly.len()) else { continue };
        if inside(va) {
            out.push((a, va));
        }
        if va != level && vb != level && inside(va) != inside(vb) {
            let span = vb - va;
            let t = if span.is_finite() { (level - va) / span } else { (level * 0.5 - va * 0.5) / (vb * 0.5 - va * 0.5) };
            out.push((a + (b - a) * t, level));
        }
    }
    out
}

/// The colour of band `k` of `bands`: [`band_color`], or `over` for the band above a clamped maximum. A diverging
/// (signed) field takes the diverging map and [`diverging_beyond`] instead; `stops` and `over` are then unused.
pub fn bands_color(stops: &[Rgb], over: Rgb, bands: &Bands, k: u32) -> Rgb {
    if bands.diverging {
        let count = bands.count.max(1);
        return if bands.is_over(k) {
            diverging_beyond(true)
        } else if bands.is_under(k) {
            diverging_beyond(false)
        } else {
            diverging_color((f64::from(k.min(count - 1)) + 0.5) / f64::from(count))
        };
    }
    if bands.is_over(k) { over } else { band_color(stops, k, bands.count) }
}

/// The colour of band `k` of `count`: the colour scale `stops` (low to high) sampled at the
/// band's middle.
pub fn band_color(stops: &[Rgb], k: u32, count: u32) -> Rgb {
    let (Some(first), Some(last)) = (stops.first(), stops.last()) else { return Rgb(128, 128, 128) };
    if stops.len() == 1 {
        return *first;
    }
    let count = count.max(1);
    let t = (f64::from(k.min(count - 1)) + 0.5) / f64::from(count) * (stops.len() - 1) as f64;
    let i = (t.floor() as usize).min(stops.len() - 2);
    let f = t - i as f64;
    let (Some(a), Some(b)) = (stops.get(i), stops.get(i + 1)) else { return *last };
    let mix = |x: u8, y: u8| (f64::from(x) + (f64::from(y) - f64::from(x)) * f).round().clamp(0.0, 255.0) as u8;
    Rgb(mix(a.0, b.0), mix(a.1, b.1), mix(a.2, b.2))
}

// The diverging map: K. Moreland, "Diverging Color Maps for Scientific Visualization", ISVC 2009
// (LNCS 5876, pp. 92-103), the cool-to-warm map. Colours are interpolated in Msh space, the polar form of
// CIELAB (M = |Lab|, s = acos(L/M) the saturation angle, h = atan2(b, a) the hue).

/// The cool end of the map, sRGB (the paper's blue).
const COOL: Rgb = Rgb(59, 76, 192);
/// The warm end of the map, sRGB (the paper's red).
const WARM: Rgb = Rgb(180, 4, 38);
/// The white point's `M` (L* = 100, a = b = 0): the midpoint of the map is white, so zero draws 255,255,255. Moreland
/// (2009) puts the paper's midpoint at a near-white `M`; the owner chose the white point for readability. An end
/// brighter than white keeps its own `M` as the floor.
const WHITE_M: f64 = 100.0;
/// Hue difference beyond which an interpolation between saturated colours is routed through the white midpoint (pi/3):
/// Moreland (2009), the interpolation of section 5 and its sample code.
const HUE_LIMIT: f64 = std::f64::consts::FRAC_PI_3;
/// Saturation angle below which a colour counts as unsaturated and takes its hue from the other end: Moreland (2009),
/// the same sample code.
const UNSATURATED: f64 = 0.05;
/// `M` margin within which a colour is as saturated as the reference when spinning the hue: Moreland (2009), the hue
/// adjustment of the same sample code (`AdjustHue`).
const SPIN_MARGIN: f64 = 0.1;
/// D65 reference white (XYZ, Y = 1) of sRGB, the white point of the Lab conversion.
const WHITE: [f64; 3] = [0.9505, 1.0, 1.089];
/// The fraction of `M` kept by the colour beyond the range: the end colours darkened in Msh (our own choice,
/// the paper has none) so they read as past the ends.
const BEYOND_M: f64 = 0.6;

#[derive(Clone, Copy)]
struct Msh {
    m: f64,
    s: f64,
    h: f64,
}

fn srgb_to_linear(c: u8) -> f64 {
    let v = f64::from(c) / 255.0;
    if v <= 0.04045 { v / 12.92 } else { ((v + 0.055) / 1.055).powf(2.4) }
}

fn linear_to_srgb(v: f64) -> u8 {
    let v = v.clamp(0.0, 1.0);
    let c = if v <= 0.003_130_8 { 12.92 * v } else { 1.055 * v.powf(1.0 / 2.4) - 0.055 };
    (c * 255.0).round().clamp(0.0, 255.0) as u8
}

const DELTA: f64 = 6.0 / 29.0;

fn lab_f(t: f64) -> f64 {
    if t > DELTA * DELTA * DELTA { t.cbrt() } else { t / (3.0 * DELTA * DELTA) + 4.0 / 29.0 }
}

fn lab_f_inv(t: f64) -> f64 {
    if t > DELTA { t * t * t } else { 3.0 * DELTA * DELTA * (t - 4.0 / 29.0) }
}

fn rgb_to_msh(c: Rgb) -> Msh {
    let (r, g, b) = (srgb_to_linear(c.0), srgb_to_linear(c.1), srgb_to_linear(c.2));
    let x = 0.4124564 * r + 0.3575761 * g + 0.1804375 * b;
    let y = 0.2126729 * r + 0.7151522 * g + 0.0721750 * b;
    let z = 0.0193339 * r + 0.119_192 * g + 0.9503041 * b;
    let (fx, fy, fz) = (lab_f(x / WHITE[0]), lab_f(y / WHITE[1]), lab_f(z / WHITE[2]));
    let (l, a, bb) = (116.0 * fy - 16.0, 500.0 * (fx - fy), 200.0 * (fy - fz));
    let m = (l * l + a * a + bb * bb).sqrt();
    Msh { m, s: if m > 0.0 { (l / m).clamp(-1.0, 1.0).acos() } else { 0.0 }, h: bb.atan2(a) }
}

fn msh_to_rgb(c: Msh) -> Rgb {
    let (l, a, b) = (c.m * c.s.cos(), c.m * c.s.sin() * c.h.cos(), c.m * c.s.sin() * c.h.sin());
    let fy = (l + 16.0) / 116.0;
    let (x, y, z) = (WHITE[0] * lab_f_inv(fy + a / 500.0), WHITE[1] * lab_f_inv(fy), WHITE[2] * lab_f_inv(fy - b / 200.0));
    let r = 3.2404542 * x - 1.5371385 * y - 0.4985314 * z;
    let g = -0.969_266 * x + 1.8760108 * y + 0.0415560 * z;
    let bl = 0.0556434 * x - 0.2040259 * y + 1.0572252 * z;
    Rgb(linear_to_srgb(r), linear_to_srgb(g), linear_to_srgb(bl))
}

/// The hue of an unsaturated colour of magnitude `unsat_m`, spun from the saturated colour `c` (the paper's AdjustHue).
fn adjust_hue(c: Msh, unsat_m: f64) -> f64 {
    if c.m >= unsat_m - SPIN_MARGIN {
        return c.h;
    }
    let spin = c.s * (unsat_m * unsat_m - c.m * c.m).max(0.0).sqrt() / (c.m * c.s.sin());
    if c.h > -HUE_LIMIT { c.h + spin } else { c.h - spin }
}

/// Moreland's cool-to-warm map at `t` in [0, 1] (0 cool, 0.5 white, 1 warm; outside is clamped).
pub fn diverging_color(t: f64) -> Rgb {
    let t = if t.is_finite() { t.clamp(0.0, 1.0) } else { 0.5 };
    msh_to_rgb(diverging_msh(rgb_to_msh(COOL), rgb_to_msh(WARM), t))
}

fn diverging_msh(mut a: Msh, mut b: Msh, mut t: f64) -> Msh {
    if a.s > UNSATURATED && b.s > UNSATURATED && (a.h - b.h).abs() > HUE_LIMIT {
        let mid = Msh { m: WHITE_M.max(a.m).max(b.m), s: 0.0, h: 0.0 };
        if t < 0.5 {
            b = mid;
            t *= 2.0;
        } else {
            a = mid;
            t = 2.0 * t - 1.0;
        }
    }
    if a.s < UNSATURATED && b.s > UNSATURATED {
        a.h = adjust_hue(b, a.m);
    } else if b.s < UNSATURATED && a.s > UNSATURATED {
        b.h = adjust_hue(a, b.m);
    }
    let mix = |x: f64, y: f64| (1.0 - t) * x + t * y;
    Msh { m: mix(a.m, b.m), s: mix(a.s, b.s), h: mix(a.h, b.h) }
}

/// The colour of values beyond the map's warm (`high`) or cool end: that end with its `M` lowered by [`BEYOND_M`].
pub fn diverging_beyond(high: bool) -> Rgb {
    let mut c = rgb_to_msh(if high { WARM } else { COOL });
    c.m *= BEYOND_M;
    msh_to_rgb(c)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn area(p: &[Vec3]) -> f64 {
        let mut n = Vec3::ZERO;
        for i in 1..p.len() - 1 {
            n = n + (p[i] - p[0]).cross(p[i + 1] - p[0]);
        }
        n.len() * 0.5
    }

    /// Moreland's cool-to-warm map at s = 0, 0.5, 1: the paper's ends within one 8-bit step, the white point between.
    #[test]
    fn the_diverging_map_matches_the_paper() {
        let near = |a: Rgb, b: Rgb| a.0.abs_diff(b.0) <= 1 && a.1.abs_diff(b.1) <= 1 && a.2.abs_diff(b.2) <= 1;
        assert!(near(diverging_color(0.0), Rgb(59, 76, 192)), "{:?}", diverging_color(0.0));
        assert_eq!(diverging_color(0.5), Rgb(255, 255, 255), "zero is the white point");
        assert!(near(diverging_color(1.0), Rgb(180, 4, 38)), "{:?}", diverging_color(1.0));
    }

    /// A signed field's bands are symmetric about the white middle band; a one-sided field keeps its stops; the over
    /// colour differs from both ends.
    #[test]
    fn signed_bands_use_the_diverging_map() {
        let stops = [Rgb(0, 0, 255), Rgb(255, 0, 0)];
        let b = Bands::new(-1.0, 1.0, 4).centred();
        assert_eq!(b.count, 5);
        let c = |k| bands_color(&stops, Rgb(1, 2, 3), &b, k);
        assert_eq!(c(2), diverging_color(0.5));
        assert!(c(2).0 > 200 && c(2).1 > 200 && c(2).2 > 200);
        for k in 0..2 {
            let (lo, hi) = (c(k), c(4 - k));
            assert!(lo.2 > lo.0 && hi.0 > hi.2, "{lo:?} {hi:?}");
        }
        let one = Bands::new(0.0, 1.0, 4);
        assert_eq!(bands_color(&stops, Rgb(1, 2, 3), &one, 1), band_color(&stops, 1, 4));
        let over = Bands { over: true, ..b };
        let beyond = bands_color(&stops, Rgb(1, 2, 3), &over, 5);
        assert!(beyond != c(4) && beyond != c(0) && beyond != Rgb(1, 2, 3));
        assert!(diverging_beyond(false) != c(0) && diverging_beyond(true) != c(4));
    }

    /// A triangle reaching below a clipped minimum draws that part in the under band, as one above a clipped maximum
    /// draws in the over band.
    #[test]
    fn a_triangle_below_the_range_draws_the_under_band() {
        let bands = Bands { clipped_below: true, ..Bands::new(-1.0, 1.0, 4).centred() };
        let under = bands.under_band().expect("a signed range clipped below has an under band");
        let p = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        let mut drawn = Vec::new();
        split_triangle(p, [-5.0, -0.9, -0.9], &bands, &mut |_, band| drawn.push(band));
        assert!(drawn.contains(&Some(under)), "{drawn:?}");
        assert!(drawn.contains(&Some(0)), "the in-range part keeps band 0: {drawn:?}");
    }

    /// A range symmetric about zero gets an odd band count whose middle band holds zero; other ranges keep theirs.
    #[test]
    fn centred_bands_put_zero_mid_band() {
        let b = Bands::new(-45.2, 45.2, 12).centred();
        assert_eq!(b.count, 13);
        assert_eq!(b.band(0.0), Some(6));
        assert_eq!(b.band(1e-9), b.band(-1e-9));
        assert_eq!(Bands::new(-1.0, 2.0, 12).centred().count, 12);
        assert_eq!(Bands::new(-1.0, 1.0, 11).centred().count, 11);
    }

    /// The range leaves out the wall layer, symmetric about zero when signed; the layer's extremes beyond it are named.
    #[test]
    fn the_layer_range_leaves_out_the_wall_nodes() {
        let (nodes, values) = ([1, 2, 3, 4], [0.5, -0.4, 5.0, -6.0]);
        let unsigned = layer_range(&nodes, &values, &[3, 4], false);
        assert_eq!((unsigned.range, unsigned.wall()), ((-0.4, 0.5), Some((-6.0, 5.0))));
        assert_eq!(unsigned.beyond(-6.0, 5.0), None);
        let signed = layer_range(&nodes, &values, &[3, 4], true);
        assert_eq!((signed.range, signed.wall()), ((-0.5, 0.5), Some((-6.0, 5.0))));
        for left_out in [&[][..], &[1, 2, 3, 4]] {
            let all = layer_range(&nodes, &values, left_out, true);
            assert_eq!((all.range, all.wall()), ((-6.0, 6.0), None));
        }
        assert_eq!(layer_range(&nodes, &values, &[], false).range, (-6.0, 5.0));
        assert_eq!(layer_range(&[1, 2], &[f64::NAN, f64::NAN], &[], true).range, (0.0, 0.0));
        assert_eq!(layer_range(&nodes, &[0.0, 0.0, 3.0, -2.0], &[3, 4], true).range, (-3.0, 3.0));
    }

    #[test]
    fn bands_and_levels() {
        let b = Bands::new(0.0, 10.0, 5);
        assert_eq!(
            (b.band(0.0), b.band(1.99), b.band(2.0), b.band(10.0), b.band(-5.0), b.band(99.0)),
            (Some(0), Some(0), Some(1), Some(4), Some(0), Some(4))
        );
        assert_eq!((b.level(0), b.level(5)), (0.0, 10.0));
        assert_eq!(b.band(f64::NAN), None);
        // One value: one band in the middle; reversed and non-finite ranges are made safe.
        assert_eq!(Bands::new(3.0, 3.0, 6).band(3.0), Some(3));
        assert_eq!(Bands::new(5.0, 1.0, 4), Bands::new(1.0, 5.0, 4));
        assert_eq!(Bands::new(f64::NAN, 1.0, 0).count, 1);
        // Rounded cuts can coincide with the legend endpoints; constant samples keep their endpoint colors.
        let adjacent = Bands::new(1., 1.0_f64.next_up(), 12);
        assert_eq!(adjacent.level(6), adjacent.min);
        assert_eq!(adjacent.interior_bands(&[adjacent.min; 3]), Some((0, 0)));
        assert_eq!(adjacent.interior_bands(&[adjacent.max; 3]), Some((11, 11)));
        assert_eq!(adjacent.interior_bands(&[adjacent.min, adjacent.max]), Some((6, 6)));
    }

    #[test]
    fn a_triangle_splits_along_the_levels_and_keeps_its_area() {
        let p = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(10.0, 0.0, 0.0), Vec3::new(0.0, 10.0, 0.0)];
        // The value is x: pieces are strips between x = 0, 2, 4, …
        let b = Bands::new(0.0, 10.0, 5);
        let mut pieces = Vec::new();
        split_triangle(p, [0.0, 10.0, 0.0], &b, &mut |q, k| pieces.push((q.to_vec(), k)));
        assert_eq!(pieces.iter().map(|(_, k)| k.unwrap()).collect::<Vec<_>>(), vec![0, 1, 2, 3, 4]);
        let total: f64 = pieces.iter().map(|(q, _)| area(q)).sum();
        assert!((total - 50.0).abs() < 1e-9, "{total}");
        for (q, k) in &pieces {
            let k = k.unwrap() as f64;
            assert!(q.iter().all(|c| c.x >= 2.0 * k - 1e-9 && c.x <= 2.0 * k + 2.0 + 1e-9), "{q:?} in band {k}");
        }
        // A band-uniform triangle stays whole; a NaN value hands it over with no band.
        let mut n = 0;
        split_triangle(p, [0.5, 1.0, 1.5], &b, &mut |q, k| {
            n += 1;
            assert_eq!((q.len(), k), (3, Some(0)));
        });
        split_triangle(p, [0.5, f64::NAN, 1.5], &b, &mut |_, k| {
            n += 1;
            assert_eq!(k, None);
        });
        assert_eq!(n, 2);
        // Fanned into scene triangles, keeping the area and the bands.
        let mut tris = Vec::new();
        banded(p, [0.0, 10.0, 0.0], Vec3::Z, &b, &|k| Rgb(k.map_or(0, |k| k as u8), 0, 0), &mut tris);
        assert!(tris.iter().all(|t| !t.plain));
        // A corner without a value: the whole face carries no result.
        let mut none = Vec::new();
        banded(p, [0.0, f64::NAN, 0.0], Vec3::Z, &b, &|k| Rgb(k.map_or(0, |k| k as u8), 0, 0), &mut none);
        assert!(none.len() == 1 && none.iter().all(|t| t.plain), "{none:?}");
        assert!((tris.iter().map(|t| area(&t.p)).sum::<f64>() - 50.0).abs() < 1e-9);
        assert_eq!(tris.iter().map(|t| t.color.0).max(), Some(4));
        assert!(tris.iter().all(|t| t.normal == Vec3::Z));
    }

    #[test]
    fn adjacent_samples_at_a_cut_color_only_the_area_in_each_band() {
        let bands = Bands::new(0., 1., 12);
        let cut = bands.level(5);
        let low = cut.next_down();
        let high = cut.next_up();
        assert_eq!(bands.band(low), Some(4));
        for (values, expected) in [([low, cut, cut], [0.5, 0.]), ([high, cut, cut], [0., 0.5]), ([low, high, high], [0.125, 0.375])] {
            let mut triangles = Vec::new();
            banded([Vec3::ZERO, Vec3::X, Vec3::Y], values, Vec3::Z, &bands, &|k| Rgb(k.unwrap() as u8, 0, 0), &mut triangles);
            let mut areas = [0.; 2];
            for tri in triangles {
                assert!((4..=5).contains(&tri.color.0));
                areas[usize::from(tri.color.0 - 4)] += area(&tri.p);
            }
            assert_eq!(areas, expected);
        }
    }

    /// A clamped range puts the values above it in the "over" band, split exactly at the
    /// clamp; one below it in the bottom band; a clamp leaving no range is ignored.
    #[test]
    fn a_clamped_range_has_an_over_band() {
        let b = Bands::clamped(0.0, 100.0, None, Some(10.0), 5);
        assert_eq!((b.min, b.max, b.over), (0.0, 10.0, true));
        assert_eq!((b.band(9.9), b.band(10.0), b.band(10.1), b.band(1e9)), (Some(4), Some(4), Some(5), Some(5)));
        assert!(b.is_over(5) && !b.is_over(4));
        let p = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(20.0, 0.0, 0.0), Vec3::new(0.0, 20.0, 0.0)];
        let mut pieces = Vec::new();
        split_triangle(p, [0.0, 20.0, 0.0], &b, &mut |q, k| pieces.push((q.to_vec(), k.unwrap())));
        assert_eq!(pieces.iter().map(|(_, k)| *k).collect::<Vec<_>>(), vec![0, 1, 2, 3, 4, 5]);
        let (over, _) = pieces.last().unwrap();
        assert!(over.iter().all(|c| c.x >= 10.0 - 1e-9), "{over:?}");
        assert!((pieces.iter().map(|(q, _)| area(q)).sum::<f64>() - 200.0).abs() < 1e-9);
        let lo = Bands::clamped(0.0, 100.0, Some(50.0), None, 5);
        assert_eq!((lo.min, lo.max, lo.over, lo.band(3.0)), (50.0, 100.0, false, Some(0)));
        assert_eq!(Bands::clamped(0.0, 100.0, Some(50.0), Some(40.0), 5), Bands::new(0.0, 100.0, 5));
        assert!(!Bands::clamped(0.0, 5.0, None, Some(10.0), 5).over, "a clamp above the maximum clamps nothing");
        let stops = [Rgb(0, 0, 255), Rgb(255, 0, 0)];
        assert_eq!(bands_color(&stops, Rgb(1, 2, 3), &b, 5), Rgb(1, 2, 3));
        assert_eq!(bands_color(&stops, Rgb(1, 2, 3), &b, 4), band_color(&stops, 4, 5));
    }

    #[test]
    fn band_colours_run_through_the_stops() {
        let stops = [Rgb(0, 0, 255), Rgb(0, 255, 0), Rgb(255, 0, 0)];
        assert_eq!(band_color(&stops, 0, 2), Rgb(0, 128, 128));
        assert_eq!(band_color(&stops, 1, 2), Rgb(128, 128, 0));
        let first = band_color(&stops, 0, 12);
        let last = band_color(&stops, 11, 12);
        assert!(first.2 > 200 && last.0 > 200, "{first:?} {last:?}");
        assert_eq!(band_color(&[], 0, 3), Rgb(128, 128, 128));
        assert_eq!(band_color(&stops, 99, 3), band_color(&stops, 2, 3));
    }

    /// A smooth scale draws the same triangle: its corners keep their values' colours, neighbours meet in one colour,
    /// the clamped ends stay marked and the area is whole. In bands nothing changes.
    #[test]
    fn a_smooth_scale_blends_between_the_bands() {
        let stops = [Rgb(0, 0, 255), Rgb(0, 255, 0), Rgb(255, 0, 0)];
        let over = Rgb(255, 0, 255);
        let p = [Vec3::ZERO, Vec3::X * 3.0, Vec3::new(1.0, 2.0, 0.0)];
        let area = |t: &SceneTri| (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]).len() / 2.0;
        // The value the corners' values give at a point of the triangle.
        let at = |v: [f64; 3], q: Vec3| {
            let y = q.y / 2.0;
            let x = (q.x - y) / 3.0;
            v[0] + (v[1] - v[0]) * x + (v[2] - v[0]) * y
        };
        for (bands, v) in [
            (Bands::new(0.0, 10.0, 12), [0.0, 10.0, 4.0]),
            (Bands::new(0.0, 10.0, 12), [5.0, 5.1, 5.05]),
            (Bands::new(0.0, 10.0, 12), [2.0, 2.0, 2.0]),
            (Bands::clamped(0.0, 20.0, None, Some(10.0), 4), [0.0, 20.0, 15.0]),
            (Bands::clamped(-20.0, 20.0, Some(-5.0), Some(5.0), 5).centred(), [-20.0, 20.0, 0.0]),
        ] {
            let smooth = bands.smoothed();
            assert_eq!((smooth.legend(), smooth.smoothed()), (bands, smooth));
            let color = |k: Option<u32>| k.map_or(Rgb(1, 1, 1), |k| bands_color(&stops, over, &smooth, k));
            let mut tris = Vec::new();
            banded(p, v, Vec3::Z, &smooth, &color, &mut tris);
            assert!((tris.iter().map(area).sum::<f64>() - 3.0).abs() < 1e-9, "{v:?}");
            for t in &tris {
                let centre = (t.p[0] + t.p[1] + t.p[2]) * (1.0 / 3.0);
                let (drawn, want) = (t.color_at(centre), smooth.color_at(at(v, centre), &color));
                let off = [(drawn.0, want.0), (drawn.1, want.1), (drawn.2, want.2)].map(|(a, b)| a.abs_diff(b)).into_iter().max();
                assert!(off <= Some(2), "{v:?}: {drawn:?}, not {want:?}");
            }
        }
        // The ends keep their bands' colours, a signed field's zero its own, and there are no steps between.
        let b = Bands::new(0.0, 10.0, 2).smoothed();
        let color = |k: Option<u32>| k.map_or(Rgb(1, 1, 1), |k| bands_color(&stops, over, &b, k));
        assert_eq!((b.color_at(0.0, &color), b.color_at(99.0, &color)), (color(Some(0)), color(Some(SMOOTH_STEPS - 1))));
        assert_eq!(b.color_at(f64::NAN, &color), Rgb(1, 1, 1));
        let ramp: Vec<Rgb> = (0..=1000).map(|k| b.color_at(f64::from(k) * 0.01, &color)).collect();
        assert!(ramp.windows(2).all(|w| w[0].0.abs_diff(w[1].0) <= 2 && w[0].1.abs_diff(w[1].1) <= 2 && w[0].2.abs_diff(w[1].2) <= 2));
        let signed = Bands::new(-1.0, 1.0, 12).centred().smoothed();
        assert_eq!(signed.color_at(0.0, &|k| bands_color(&stops, over, &signed, k.unwrap())), Rgb(255, 255, 255));
        // Hostile values draw something finite, or nothing.
        for v in [[f64::NAN, 1.0, 2.0], [f64::NEG_INFINITY, 1.0, 2.0], [-f64::MAX, f64::MAX, 0.0]] {
            let mut tris = Vec::new();
            banded(p, v, Vec3::Z, &Bands::new(-f64::MAX, f64::MAX, 3).smoothed(), &color, &mut tris);
            assert!(tris.len() < 500);
        }
    }
}
