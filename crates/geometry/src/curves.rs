//! The curves of a design's sketches as paths for line elements (#1543): every line, arc, circle
//! and free-form curve drawn on a sketch plane, and every curve of a 3D sketch, placed in the
//! world, with an evaluator that puts points on the exact curve by arc length.
//!
//! [`crate::features`] exports only the closed profiles a feature uses; a frame is drawn as open
//! line work that no feature uses, and often in 3D, so this reads the solved sketches themselves.
//! Construction geometry (construction and centre lines, infinite lines, spline guides) and
//! brush strokes are left out. A curve SolidCraft knows only as samples (a 3D curve drawn through
//! points, a spline above the record's Bézier degree) is kept as its polyline and marked
//! `exact: false`, so a caller can say its nodes follow the samples, not the curve.
//!
//! Lines and circular arcs are evaluated here in closed form; every other curve is SolidCraft's
//! record curve, measured and evaluated by its kernel (`solidcraft_kernel::curves`) under
//! [`guard`]. Trigonometry goes through `libm`, so the same design gives the same points on every
//! platform. A sketch placed more than once in an assembly gives its curves where it is drawn
//! (the design's own coordinates), not on each copy.
//!
//! Lengths are millimetres, as the rest of this crate.

use serde::Serialize;
use solidcore_record::brep::Curve as RecordCurve;
use solidcore_record::{Plane, Seg2, Vec2, Vec3};
use solidcraft_doc::SolvedSketch;
use solidcraft_doc::sketch::Wire;
use solidcraft_kernel::{KernelError, guard};

use crate::{Design, Error, Result};

/// Most curves taken from one design (a frame of a few thousand members is far below it).
pub const MAX_SKETCH_CURVES: usize = 100_000;
/// Most divisions [`SketchCurve::points`] makes of one curve.
pub const MAX_DIVISIONS: usize = 1_000_000;
/// A curve shorter than this, relative to the sketch's largest curve, has no length.
const ZERO_LENGTH: f64 = 1e-12; // unit-factors: relative to the sketch's size
/// A curve's length agrees with its pieces' to this, relative to the longer (the pieces' lengths
/// summed in another order round differently).
const LENGTH_AGREES: f64 = 1e-9; // unit-factors: relative to the curve's length
/// A record edge is behind a tessellated edge when their ends agree this closely, relative to the
/// body's size: the tessellation's ends are the edge's vertices.
const EDGE_ENDS: f64 = 1e-7;
/// The least of that reach, in millimetres, for a body of no size.
const EDGE_ENDS_MIN: f64 = 1e-9; // unit-factors: a floor in millimetres, not a conversion
/// The ends of a curve this close, relative to its length, close it.
const CLOSES: f64 = 1e-9; // unit-factors: relative to the curve's length
/// How far an arc's axes may be from unit length and from square to each other: rounding of
/// directions computed from a plane or a record, not a different arc.
const ORTHONORMAL: f64 = 1e-9; // unit-factors: a dot product of directions, not a conversion
/// The kernel's closest-point solve tolerance, relative to the curve's length.
const CLOSEST: f64 = 1e-12; // unit-factors: relative to the curve's length
/// Samples along a free-form piece its closest point is first looked for among, and the most
/// golden-section steps refining it (each shrinks the bracket by 0.618: past 100 it is below the
/// parameter's rounding).
const FREEFORM_SAMPLES: usize = 32;
const GOLDEN_STEPS: usize = 100;

/// The curves of one sketch.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SketchCurves {
    /// The sketch feature's id (`F<id>` in persistent names).
    pub sketch: u64,
    pub name: String,
    /// The sketch plane in the world: its origin (mm) and its unit x and y axes.
    pub origin: [f64; 3],
    pub x_axis: [f64; 3],
    pub y_axis: [f64; 3],
    pub curves: Vec<SketchCurve>,
    /// Curves left out, each with why (a point, no length, a curve the kernel refuses).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub skipped: Vec<Skipped>,
}

/// A curve left out of [`SketchCurves::curves`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Skipped {
    pub curve: String,
    pub why: String,
}

/// One sketch curve in the world, as pieces end to end in its direction of travel.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SketchCurve {
    /// The sketch's id of the curve (`l3`, `a1`, `c2` on the plane; a 3D curve's own id).
    pub id: String,
    /// A curve of a 3D sketch (not on the sketch plane).
    pub three_d: bool,
    /// `false` when the curve is known only as samples, which the points then follow.
    pub exact: bool,
    /// Ends where it starts (a circle, a closed spline or a loop drawn as one curve).
    pub closed: bool,
    /// Arc length, mm.
    pub length: f64,
    pub pieces: Vec<Piece>,
}

/// A piece of a [`SketchCurve`], in world coordinates (mm).
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Piece {
    Line {
        a: [f64; 3],
        b: [f64; 3],
    },
    /// `center + radius (cos t x_axis + sin t y_axis)` for t from 0 to `sweep` (radians, > 0).
    Arc {
        center: [f64; 3],
        x_axis: [f64; 3],
        y_axis: [f64; 3],
        radius: f64,
        sweep: f64,
    },
    /// A free-form curve (spline, conic, ellipse), measured and evaluated by the kernel.
    FreeForm {
        kind: String,
        length: f64,
        #[serde(skip)]
        exact: Exact,
    },
    /// Straight segments through samples of a curve known only as them.
    Polyline {
        points: Vec<[f64; 3]>,
    },
}

/// The kernel's curve behind a [`Piece::FreeForm`], kept opaque: no SolidCraft type is in this
/// crate's API.
#[derive(Debug, Clone, PartialEq)]
pub struct Exact {
    curve: RecordCurve,
    interval: Option<[f64; 2]>,
    /// Walked from the curve's end (a curve drawn the other way round from how it is stored).
    from_end: bool,
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: [f64; 3]) -> f64 {
    libm::sqrt(dot(a, a))
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    (n.is_finite() && n > 0.0).then(|| scale(a, 1.0 / n))
}

fn xyz(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn finite(p: [f64; 3]) -> bool {
    p.iter().all(|c| c.is_finite())
}

/// A point of the sketch plane in the world.
fn on_plane(plane: &Plane, p: Vec2) -> [f64; 3] {
    add(xyz(plane.origin), add(scale(xyz(plane.x), p.x), scale(xyz(plane.y), p.y)))
}

/// A direction of the sketch plane in the world.
fn along_plane(plane: &Plane, d: [f64; 2]) -> [f64; 3] {
    add(scale(xyz(plane.x), d[0]), scale(xyz(plane.y), d[1]))
}

fn kernel(e: impl std::fmt::Display) -> KernelError {
    KernelError::Failed(e.to_string())
}

impl Piece {
    /// Its numbers are finite and evaluate to points: an arc has a radius and a sweep above zero
    /// and axes of unit length square to each other (so its length is its radius times its
    /// sweep), a free-form piece a length that is not negative, a polyline two points or more. A
    /// line may have no length.
    fn sound(&self) -> bool {
        match self {
            Piece::Line { a, b } => finite(*a) && finite(*b),
            Piece::Arc { center, x_axis, y_axis, radius, sweep } => {
                let orthonormal = (dot(*x_axis, *x_axis) - 1.0).abs() <= ORTHONORMAL
                    && (dot(*y_axis, *y_axis) - 1.0).abs() <= ORTHONORMAL
                    && dot(*x_axis, *y_axis).abs() <= ORTHONORMAL;
                finite(*center)
                    && finite(*x_axis)
                    && finite(*y_axis)
                    && orthonormal
                    && radius.is_finite()
                    && *radius > 0.0
                    && sweep.is_finite()
                    && *sweep > 0.0
            }
            Piece::FreeForm { length, .. } => length.is_finite() && *length >= 0.0,
            Piece::Polyline { points } => points.len() >= 2 && points.iter().all(|p| finite(*p)),
        }
    }

    fn length(&self) -> f64 {
        match self {
            Piece::Line { a, b } => norm(sub(*b, *a)),
            Piece::Arc { radius, sweep, .. } => radius * sweep,
            Piece::FreeForm { length, .. } => *length,
            Piece::Polyline { points } => points.windows(2).map(|w| norm(sub(w[1], w[0]))).sum(),
        }
    }

    /// The point `s` along the piece from its start, `s` in `[0, length]`.
    fn point_at(&self, s: f64) -> std::result::Result<[f64; 3], KernelError> {
        match self {
            Piece::Line { a, b } => {
                let l = norm(sub(*b, *a));
                Ok(if l > 0.0 { add(*a, scale(sub(*b, *a), s / l)) } else { *a })
            }
            Piece::Arc { center, x_axis, y_axis, radius, .. } => {
                let t = s / radius;
                Ok(add(*center, add(scale(*x_axis, radius * libm::cos(t)), scale(*y_axis, radius * libm::sin(t)))))
            }
            Piece::FreeForm { exact, .. } => {
                solidcraft_kernel::curves::point_at_arc_length(&exact.curve, exact.interval, exact.from_end, s).map(|at| at.point).map_err(kernel)
            }
            Piece::Polyline { points } => {
                let mut left = s;
                for w in points.windows(2) {
                    let l = norm(sub(w[1], w[0]));
                    if left <= l && l > 0.0 {
                        return Ok(add(w[0], scale(sub(w[1], w[0]), left / l)));
                    }
                    left -= l;
                }
                points.last().copied().ok_or_else(|| KernelError::Invalid("a polyline with no points".into()))
            }
        }
    }

    /// The same piece walked from its end to its start.
    fn reversed(self) -> Piece {
        match self {
            Piece::Line { a, b } => Piece::Line { a: b, b: a },
            // p(sweep - u) = center + radius (cos u x' + sin u y'), with x' = p's end direction.
            Piece::Arc { center, x_axis, y_axis, radius, sweep } => {
                let (c, s) = (libm::cos(sweep), libm::sin(sweep));
                Piece::Arc { center, x_axis: add(scale(x_axis, c), scale(y_axis, s)), y_axis: sub(scale(x_axis, s), scale(y_axis, c)), radius, sweep }
            }
            Piece::FreeForm { kind, length, exact } => Piece::FreeForm { kind, length, exact: Exact { from_end: !exact.from_end, ..exact } },
            Piece::Polyline { mut points } => {
                points.reverse();
                Piece::Polyline { points }
            }
        }
    }

    fn start(&self) -> std::result::Result<[f64; 3], KernelError> {
        match self {
            Piece::Line { a, .. } => Ok(*a),
            Piece::Polyline { points } => points.first().copied().ok_or_else(|| KernelError::Invalid("a polyline with no points".into())),
            _ => self.point_at(0.0),
        }
    }

    fn end(&self) -> std::result::Result<[f64; 3], KernelError> {
        match self {
            Piece::Line { b, .. } => Ok(*b),
            Piece::Polyline { points } => points.last().copied().ok_or_else(|| KernelError::Invalid("a polyline with no points".into())),
            _ => self.point_at(self.length()),
        }
    }
}

/// A span of a curve walked by [`SketchCurve::points_at`]: one segment of a sampled piece, or a
/// whole piece.
enum Span<'a> {
    Segment([f64; 3], [f64; 3]),
    Piece(&'a Piece),
}

impl Span<'_> {
    /// The point `s` along the span, `l` long, from its start.
    fn point_at(&self, s: f64, l: f64) -> std::result::Result<[f64; 3], KernelError> {
        match self {
            Span::Segment(a, b) => Ok(if l > 0.0 { add(*a, scale(sub(*b, *a), s / l)) } else { *a }),
            Span::Piece(piece) => piece.point_at(s),
        }
    }
}

impl SketchCurve {
    /// A curve whose pieces can be evaluated: at least one piece, every piece
    /// [sound](Piece::sound) with a finite length, and a finite length that is not negative and
    /// is the pieces' (a public `SketchCurve` can be built with any numbers).
    fn check(&self) -> Result<()> {
        if !(self.length.is_finite() && self.length >= 0.0) {
            return Err(Error::Invalid(format!("curve `{}`: its length must be finite and not negative", self.id)));
        }
        if self.pieces.is_empty() {
            return Err(Error::Invalid(format!("curve `{}` has no pieces", self.id)));
        }
        if let Some(i) = self.pieces.iter().position(|p| !(p.sound() && p.length().is_finite())) {
            return Err(Error::Invalid(format!(
                "curve `{}`: piece {i} is not a curve (a number not finite, or an arc of no radius or sweep)",
                self.id
            )));
        }
        let pieces: f64 = self.pieces.iter().map(Piece::length).sum();
        if !(pieces.is_finite() && (pieces - self.length).abs() <= LENGTH_AGREES * pieces.max(self.length)) {
            return Err(Error::Invalid(format!("curve `{}`: its length {} is not its pieces' {pieces}", self.id, self.length)));
        }
        Ok(())
    }

    /// The point `s` mm along the curve from its start, on the exact curve (on the samples when
    /// it is not [`exact`](Self::exact)). `s` is clamped to `[0, length]`.
    pub fn point_at(&self, s: f64) -> Result<[f64; 3]> {
        self.points_at(&[s])?.pop().ok_or_else(|| Error::Invalid(format!("curve `{}` has no pieces", self.id)))
    }

    /// The points at the distances `at` along the curve (each clamped to `[0, length]`, in order:
    /// each at least the one before it), in one walk along it: each piece, and each segment of a
    /// sampled one, is measured once whatever the number of points.
    pub fn points_at(&self, at: &[f64]) -> Result<Vec<[f64; 3]>> {
        self.check()?;
        if at.len() > MAX_DIVISIONS + 1 {
            return Err(Error::Invalid(format!("curve `{}`: at most {} points at once", self.id, MAX_DIVISIONS + 1)));
        }
        if !at.iter().all(|s| s.is_finite()) {
            return Err(Error::Invalid(format!("curve `{}`: the distance along it must be finite", self.id)));
        }
        if at.windows(2).any(|w| w[1] < w[0]) {
            return Err(Error::Invalid(format!("curve `{}`: the distances along it must be in order", self.id)));
        }
        guard("points on a sketch curve", || {
            // The curve as spans end to end, each with its length: a sampled piece's segments,
            // every other piece whole.
            let mut spans: Vec<(Span<'_>, f64)> = Vec::new();
            for piece in &self.pieces {
                match piece {
                    Piece::Polyline { points } => {
                        spans.extend(points.windows(2).filter_map(|w| match w {
                            [a, b] => Some((Span::Segment(*a, *b), norm(sub(*b, *a)))),
                            _ => None,
                        }));
                    }
                    other => spans.push((Span::Piece(other), other.length())),
                }
            }
            if spans.is_empty() {
                return Err(KernelError::Invalid(format!("curve `{}` has no pieces", self.id)));
            }
            let mut out = Vec::with_capacity(at.len());
            let (mut i, mut start) = (0usize, 0.0f64);
            for &s in at {
                let s = s.clamp(0.0, self.length);
                // Past the spans that end before `s`; the last span takes what rounding leaves.
                while let Some((_, l)) = spans.get(i)
                    && s > start + l
                    && i + 1 < spans.len()
                {
                    start += l;
                    i += 1;
                }
                let Some((span, l)) = spans.get(i) else { break };
                let point = span.point_at((s - start).clamp(0.0, *l), *l)?;
                if !finite(point) {
                    return Err(KernelError::Invalid(format!("curve `{}`: a point on it is not finite", self.id)));
                }
                out.push(point);
            }
            Ok(out)
        })
        .map_err(Error::from)
    }

    /// Points from the curve's start to its end whose chords stay within about `tolerance` mm of
    /// it: a line's two ends, an arc divided evenly (the sagitta r (1 − cos(Δ/2)) of each part),
    /// a sampled curve's own samples, and a free-form curve halved until the middle of every part
    /// lies that close to its chord.
    pub fn flattened(&self, tolerance: f64) -> Result<Vec<[f64; 3]>> {
        if !(tolerance > 0.0 && tolerance.is_finite()) {
            return Err(Error::Invalid(format!("curve `{}`: the chord tolerance must be a positive number", self.id)));
        }
        let mut at = vec![0.0];
        let mut start = 0.0;
        for piece in &self.pieces {
            let length = piece.length();
            let mut even = |n: usize| at.extend((1..=n).map(|k| start + length * k as f64 / n as f64));
            match piece {
                Piece::Line { .. } => even(1),
                Piece::Arc { radius, sweep, .. } => {
                    let part = 2.0 * libm::acos((1.0 - tolerance / radius).clamp(0.0, 1.0));
                    even(divisions_for(sweep / part));
                }
                Piece::Polyline { points } => {
                    let mut s = start;
                    for w in points.windows(2) {
                        if let [a, b] = w {
                            s += norm(sub(*b, *a));
                            at.push(s);
                        }
                    }
                }
                Piece::FreeForm { .. } => {
                    let mut n = 8;
                    while n < MAX_FLAT && !self.parts_within(start, length, n, tolerance)? {
                        n *= 2;
                    }
                    even(n);
                }
            }
            start += length;
            if at.len() > MAX_DIVISIONS {
                return Err(Error::Invalid(format!("curve `{}`: more than {MAX_DIVISIONS} points at this chord tolerance", self.id)));
            }
        }
        self.points_at(&at)
    }

    /// Whether the middle of each of `n` even parts of the stretch from `start` lies within
    /// `tolerance` of its chord.
    fn parts_within(&self, start: f64, length: f64, n: usize, tolerance: f64) -> Result<bool> {
        let halves: Vec<f64> = (0..=2 * n).map(|k| start + length * k as f64 / (2 * n) as f64).collect();
        let points = self.points_at(&halves)?;
        Ok(points.windows(3).step_by(2).all(|w| match w {
            [a, m, b] => norm(sub(*m, scale(add(*a, *b), 0.5))) <= tolerance,
            _ => true,
        }))
    }

    /// The curve divided into `divisions` pieces of equal arc length: `divisions + 1` points from
    /// its start to its end (a closed curve's last point is its first). The ends are the curve's
    /// own end points, not evaluated again.
    pub fn points(&self, divisions: usize) -> Result<Vec<[f64; 3]>> {
        if !(1..=MAX_DIVISIONS).contains(&divisions) {
            return Err(Error::Invalid(format!("curve `{}`: divisions must be 1 to {MAX_DIVISIONS}, not {divisions}", self.id)));
        }
        self.check()?;
        let (first, last) = guard("ends of a sketch curve", || {
            let first = self.pieces.first().ok_or_else(|| KernelError::Invalid(format!("curve `{}` has no pieces", self.id)))?;
            let last = self.pieces.last().ok_or_else(|| KernelError::Invalid(format!("curve `{}` has no pieces", self.id)))?;
            let (start, end) = (first.start()?, last.end()?);
            // An end whose numbers are finite may still not be a point (an arc far out).
            if !(finite(start) && finite(end)) {
                return Err(KernelError::Invalid(format!("curve `{}`: an end is not a finite point", self.id)));
            }
            Ok((start, end))
        })?;
        let inner: Vec<f64> = (1..divisions).map(|k| self.length * (k as f64 / divisions as f64)).collect();
        let mut out = Vec::with_capacity(divisions + 1);
        out.push(first);
        out.extend(self.points_at(&inner)?);
        out.push(if self.closed { first } else { last });
        Ok(out)
    }
}

/// Most parts one free-form piece is halved into, and most parts of one arc.
const MAX_FLAT: usize = 4096;

/// At least `parts` whole divisions, within 1 to [`MAX_FLAT`] (an arc of no tolerance takes the most).
fn divisions_for(parts: f64) -> usize {
    if parts.is_finite() { (libm::ceil(parts) as usize).clamp(1, MAX_FLAT) } else { MAX_FLAT }
}

impl Design {
    /// The curves of every sketch of the design, in timeline order ([`SketchCurves`]), in the
    /// world as the bodies are: a component's sketch at the component's first placement.
    pub fn sketch_curves(&self) -> Result<Vec<SketchCurves>> {
        let history = self.history.as_deref().ok_or_else(|| Error::Invalid("the design has no feature timeline".into()))?;
        let total: usize = history.state.sketches.iter().map(|s| s.sketch.curves.len() + s.sketch.wires.len()).sum();
        if total > MAX_SKETCH_CURVES {
            return Err(Error::Invalid(format!("the design's sketches have {total} curves; at most {MAX_SKETCH_CURVES} are read")));
        }
        // In timeline order; a component placed nowhere keeps its sketch where it is drawn.
        history
            .state
            .sketches
            .iter()
            .map(|ss| history.placed_sketches.get(&ss.feature).unwrap_or(ss))
            .map(|ss| guard("sketch curves", || Ok(sketch_curves(ss))).map_err(Error::from))
            .collect()
    }
}

impl Design {
    /// The design's sketches that have a drawn curve, in timeline order, as a form offers them to
    /// mesh, without measuring any curve: each by its name, or by its feature id `F<id>` where
    /// the name is another sketch's id (which `mesh.line.generate` reads first). A sketch the
    /// command refuses is not offered: one whose name another sketch or a body shares (its members
    /// would share their tags; renaming it makes it meshable).
    pub fn sketch_names(&self) -> Vec<String> {
        let Some(history) = self.history.as_deref() else { return Vec::new() };
        let sketches = &history.state.sketches;
        let mut uses: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
        for ss in sketches {
            *uses.entry(ss.name.as_str()).or_default() += 1;
        }
        let ids: std::collections::BTreeSet<String> = sketches.iter().map(|ss| format!("F{}", ss.feature)).collect();
        sketches
            .iter()
            .filter(|ss| ss.sketch.curves.iter().any(drawn) || ss.sketch.wires.iter().any(|w| w.ink_diameter.is_none()))
            .filter(|ss| uses.get(ss.name.as_str()).copied().unwrap_or(0) == 1 && self.body(&ss.name).is_none())
            .map(|ss| {
                let own_id = format!("F{}", ss.feature);
                if ss.name == own_id || !ids.contains(&ss.name) { ss.name.clone() } else { own_id }
            })
            .collect()
    }
}

/// A curve on the plane that is drawn geometry, not construction.
fn drawn(c: &solidcraft_doc::sketch::Curve) -> bool {
    !(c.construction || c.centerline || c.infinite || c.spline_guide_owner().is_some())
}

fn sketch_curves(ss: &SolvedSketch) -> SketchCurves {
    curves_of(ss.feature, &ss.name, &ss.sketch, &ss.plane)
}

/// The curves of `sketch` on `plane`, as sketch `feature` called `name`.
pub(crate) fn curves_of(feature: u64, name: &str, sketch: &solidcraft_doc::sketch::Sketch, plane: &Plane) -> SketchCurves {
    let mut out = SketchCurves {
        sketch: feature,
        name: name.to_string(),
        origin: xyz(plane.origin),
        x_axis: xyz(plane.x),
        y_axis: xyz(plane.y),
        curves: Vec::new(),
        skipped: Vec::new(),
    };
    let mut found: Vec<(String, std::result::Result<(Vec<Piece>, bool, bool), String>)> = Vec::new();
    for (ci, c) in sketch.curves.iter().enumerate() {
        if !drawn(c) {
            continue;
        }
        // A free-form curve with no exact pieces comes back as its polyline's lines.
        let exact = !c.kind.is_freeform() || sketch.exact_segs(ci).is_some();
        let closed = c.kind.ends().is_none();
        let mut pieces = sketch.exact_pieces(ci).iter().map(|seg| plane_piece(seg, plane)).collect::<std::result::Result<Vec<_>, _>>();
        // An arc drawn clockwise is stored counter-clockwise, its start and end swapped
        // (`Curve::reversed`): walk it the way it was drawn.
        if c.reversed
            && let Ok(p) = &mut pieces
        {
            *p = std::mem::take(p).into_iter().rev().map(Piece::reversed).collect();
        }
        found.push((c.id.clone(), pieces.map(|p| (p, exact, closed))));
    }
    let planar = found.len();
    for w in &sketch.wires {
        if w.ink_diameter.is_some() {
            continue;
        }
        found.push((w.id.clone(), wire_pieces(w)));
    }
    // A length is zero against the sketch's largest curve.
    let lengths: Vec<f64> = found.iter().map(|(_, r)| r.as_ref().map_or(0.0, |(p, _, _)| p.iter().map(Piece::length).sum())).collect();
    let largest = lengths.iter().copied().filter(|l| l.is_finite()).fold(0.0, f64::max);
    for (k, ((id, result), length)) in found.into_iter().zip(lengths).enumerate() {
        match result {
            Err(why) => out.skipped.push(Skipped { curve: id, why }),
            Ok(_) if !length.is_finite() => out.skipped.push(Skipped { curve: id, why: "its length is not finite".into() }),
            Ok(_) if length <= ZERO_LENGTH * largest || length <= 0.0 => out.skipped.push(Skipped { curve: id, why: "it has no length".into() }),
            Ok((pieces, exact, closed)) => {
                let mut curve = SketchCurve { id, three_d: k >= planar, exact, closed, length, pieces };
                if !curve.closed {
                    curve.closed = matches!(curve.points(1).as_deref(), Ok([a, b]) if norm(sub(*b, *a)) <= CLOSES * length);
                }
                out.curves.push(curve);
            }
        }
    }
    out
}

/// A segment of the sketch plane in the world.
fn plane_piece(seg: &Seg2, plane: &Plane) -> std::result::Result<Piece, String> {
    let piece = match *seg {
        Seg2::Line { a, b } => Piece::Line { a: on_plane(plane, a), b: on_plane(plane, b) },
        Seg2::Arc { center, radius, start, sweep } => {
            let (c, s) = (libm::cos(start), libm::sin(start));
            let x_axis = along_plane(plane, [c, s]);
            let y_axis = along_plane(plane, [-s, c]);
            // Turning clockwise is turning counter-clockwise about the other side's normal.
            let (y_axis, sweep) = if sweep < 0.0 { (scale(y_axis, -1.0), -sweep) } else { (y_axis, sweep) };
            Piece::Arc { center: on_plane(plane, center), x_axis, y_axis, radius, sweep }
        }
        Seg2::Cubic { .. } | Seg2::Conic { .. } | Seg2::Bezier { .. } => {
            let kind = match seg {
                Seg2::Cubic { .. } => "cubic",
                Seg2::Conic { .. } => "conic",
                _ => "bezier",
            };
            let curve = solidcraft_kernel::curves::seg_curve(seg, plane)
                .map_err(|e| format!("the kernel refuses its {kind} piece: {e}"))?
                .ok_or_else(|| format!("its {kind} piece has no curve in the record"))?;
            free_form(kind, curve, None)?
        }
    };
    checked(piece)
}

/// A piece the kernel measures.
fn free_form(kind: &str, curve: RecordCurve, interval: Option<[f64; 2]>) -> std::result::Result<Piece, String> {
    let length = solidcraft_kernel::curves::arc_length(&curve, interval).map_err(|e| format!("the kernel cannot measure its {kind} piece: {e}"))?;
    Ok(Piece::FreeForm { kind: kind.into(), length, exact: Exact { curve, interval, from_end: false } })
}

/// The piece, when it is [sound](Piece::sound).
fn checked(piece: Piece) -> std::result::Result<Piece, String> {
    if piece.sound() { Ok(piece) } else { Err("its geometry is not finite, or it is an arc of no radius or sweep".into()) }
}

/// The pieces of a 3D sketch curve, whether they are exact, and whether it is closed (its ends
/// are compared once it is measured).
fn wire_pieces(w: &Wire) -> std::result::Result<(Vec<Piece>, bool, bool), String> {
    let record_kind = |c: &RecordCurve| match c {
        RecordCurve::Line { .. } => "line",
        RecordCurve::Circle { .. } => "circle",
        RecordCurve::Ellipse { .. } => "ellipse",
        RecordCurve::Polyline { .. } => "polyline",
        RecordCurve::Spline { .. } => "spline",
        RecordCurve::RationalSpline { .. } => "rational spline",
        RecordCurve::SurfaceIntersection { .. } => "intersection curve",
    };
    // A linked curve's exact geometry, end to end.
    if !w.exact.is_empty() {
        let pieces = w
            .exact
            .iter()
            .map(|c| free_form(record_kind(&c.curve), c.curve.clone(), Some(c.interval)).and_then(checked))
            .collect::<std::result::Result<_, _>>()?;
        return Ok((pieces, true, false));
    }
    if let Some(arc) = &w.arc {
        let (center, start, end) = (xyz(arc.center), xyz(arc.start), xyz(arc.end));
        let normal = unit(xyz(arc.normal)).ok_or("its arc has no plane")?;
        let radius = norm(sub(start, center));
        let x_axis = unit(sub(start, center)).ok_or("its arc has no radius")?;
        let y_axis = cross(normal, x_axis);
        let to_end = sub(end, center);
        let mut sweep = libm::atan2(dot(cross(sub(start, center), to_end), normal), dot(sub(start, center), to_end));
        if sweep <= 0.0 {
            sweep += std::f64::consts::TAU;
        }
        return Ok((vec![checked(Piece::Arc { center, x_axis, y_axis, radius, sweep })?], true, false));
    }
    if let Some(c) = w.control_curve() {
        return Ok((vec![checked(free_form("control spline", c.curve, Some(c.interval))?)?], true, false));
    }
    match w.fit.as_slice() {
        [a, b] => Ok((vec![checked(Piece::Line { a: xyz(*a), b: xyz(*b) })?], true, false)),
        [_] => Err("it is a point".into()),
        // Drawn through points (a smooth spline) or projected onto a face: known as its samples.
        _ if w.pts.len() >= 2 => Ok((vec![checked(Piece::Polyline { points: w.pts.iter().map(|p| xyz(*p)).collect() })?], false, false)),
        _ => Err("it has fewer than two points".into()),
    }
}

/// The length of `a` without squaring it: finite whenever the length is (a point 1e200 from the
/// curve is 1e200 away, not infinitely).
fn distance_of(a: [f64; 3]) -> f64 {
    libm::hypot(libm::hypot(a[0], a[1]), a[2])
}

/// The arc length along `piece` of its closest point to `p`, and the distance there.
fn piece_closest(piece: &Piece, p: [f64; 3]) -> std::result::Result<(f64, f64), KernelError> {
    // Projected on the segment's unit direction, not on the segment itself: a point far off
    // projects to a finite length, where its terms with the segment's would overflow and cancel.
    let along_segment = |a: [f64; 3], b: [f64; 3]| {
        let ab = sub(b, a);
        let l = distance_of(ab);
        let s = if l > 0.0 { dot(sub(p, a), ab.map(|c| c / l)).clamp(0.0, l) } else { 0.0 };
        let t = if l > 0.0 { s / l } else { 0.0 };
        (s, distance_of(sub(add(a, scale(ab, t)), p)))
    };
    match piece {
        Piece::Line { a, b } => Ok(along_segment(*a, *b)),
        Piece::Arc { center, x_axis, y_axis, radius, sweep } => {
            let q = sub(p, *center);
            let mut t = libm::atan2(dot(q, *y_axis), dot(q, *x_axis));
            if t < 0.0 {
                t += std::f64::consts::TAU;
            }
            let at = |t: f64| add(*center, add(scale(*x_axis, radius * libm::cos(t)), scale(*y_axis, radius * libm::sin(t))));
            let mut best = (0.0, distance_of(sub(at(0.0), p)));
            for t in [*sweep, t] {
                let d = distance_of(sub(at(t), p));
                if t <= *sweep && d < best.1 {
                    best = (radius * t, d);
                }
            }
            Ok(best)
        }
        Piece::Polyline { points } => {
            let mut best = (0.0, f64::INFINITY);
            let mut before = 0.0;
            for w in points.windows(2) {
                let (s, d) = along_segment(w[0], w[1]);
                if d < best.1 {
                    best = (before + s, d);
                }
                before += norm(sub(w[1], w[0]));
            }
            Ok(best)
        }
        Piece::FreeForm { length, exact, .. } => {
            use solidcraft_kernel::curves::{arc_length, closest_point, curve_point, point_at_arc_length};
            let (start, end) = (
                point_at_arc_length(&exact.curve, exact.interval, exact.from_end, 0.0).map_err(kernel)?,
                point_at_arc_length(&exact.curve, exact.interval, !exact.from_end, 0.0).map_err(kernel)?,
            );
            let (t0, t1) = (start.parameter.min(end.parameter), start.parameter.max(end.parameter));
            let mut best = (0.0, distance_of(sub(start.point, p)));
            let d = distance_of(sub(end.point, p));
            if d < best.1 {
                best = (*length, d);
            }
            // The closest point on the piece: SolidCraft's closest point on the whole curve when it
            // falls in the piece's interval, and the best of samples along the interval refined by
            // golden-section search (Kiefer 1953) between its neighbours, as the curve's closest
            // point may lie off the piece (or a period away) while a nearer point is on it. A
            // refusal of the whole curve's closest point leaves the samples to answer.
            let gap = |t: f64| curve_point(&exact.curve, t).map(|q| distance_of(sub(xyz(q), p)));
            let mut near: Option<(f64, f64)> = None;
            let mut keep = |t: f64, d: Option<f64>| {
                if let Some(d) = d.filter(|d| d.is_finite())
                    && near.is_none_or(|(_, b)| d < b)
                {
                    near = Some((t, d));
                }
            };
            let solve = (CLOSEST * length).max(f64::MIN_POSITIVE);
            if let Ok(Some(c)) = closest_point(&exact.curve, p, solve)
                && (t0..=t1).contains(&c.parameter)
            {
                keep(c.parameter, gap(c.parameter));
            }
            let at = |k: usize| t0 + (t1 - t0) * k as f64 / FREEFORM_SAMPLES as f64;
            let sampled = (0..=FREEFORM_SAMPLES).filter_map(|k| gap(at(k)).map(|d| (k, d))).min_by(|a, b| a.1.total_cmp(&b.1));
            if let Some((k, _)) = sampled {
                let (mut lo, mut hi) = (at(k.saturating_sub(1)), at((k + 1).min(FREEFORM_SAMPLES)));
                let ratio = (5f64.sqrt() - 1.0) / 2.0;
                for _ in 0..GOLDEN_STEPS {
                    let (a, b) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
                    if a.is_nan() || b.is_nan() || a >= b {
                        break;
                    }
                    match (gap(a), gap(b)) {
                        (Some(da), Some(db)) if da <= db => hi = b,
                        (Some(_), Some(_)) => lo = a,
                        _ => break,
                    }
                }
                let t = 0.5 * (lo + hi);
                keep(t, gap(t));
                keep(at(k), gap(at(k)));
            }
            if let Some((t, d)) = near
                && d < best.1
            {
                let from = if start.parameter <= end.parameter { [start.parameter, t] } else { [t, start.parameter] };
                let s = if from[1] > from[0] { arc_length(&exact.curve, Some(from)).map_err(kernel)? } else { 0.0 };
                best = (s.clamp(0.0, *length), d);
            }
            Ok(best)
        }
    }
}

impl SketchCurve {
    /// The point of the curve halfway along it: every point of the curve is within half its
    /// length of it, a bound for searches.
    pub fn middle(&self) -> Result<[f64; 3]> {
        self.point_at(0.5 * self.length)
    }

    /// The arc length along the curve of its closest point to `p`, and the distance there (on the
    /// samples for a curve that is not [`exact`](Self::exact)).
    pub fn closest(&self, p: [f64; 3]) -> Result<(f64, f64)> {
        if !finite(p) {
            return Err(Error::Invalid(format!("curve `{}`: the point must be finite", self.id)));
        }
        self.check()?;
        guard("closest point on a curve", || {
            let mut best = (0.0, f64::INFINITY);
            let mut before = 0.0;
            for piece in &self.pieces {
                let (s, d) = piece_closest(piece, p)?;
                if d < best.1 {
                    best = (before + s, d);
                }
                before += piece.length();
            }
            // No piece gave a finite distance: no point is nearest, never the starting guess.
            if !best.1.is_finite() {
                return Err(KernelError::Invalid(format!("curve `{}` has no point nearest the point", self.id)));
            }
            Ok(best)
        })
        .map_err(Error::from)
    }
}

impl crate::Shape {
    /// The B-rep edges `names` of the body (persistent names, [`crate::Shape::edges`]) as curves
    /// with the edge's exact geometry, each named after its edge. An edge with no one B-rep edge
    /// behind it (edges joined across merged faces, a mesh body's) is refused: its nodes would
    /// follow the display polyline, never the edge. A name the body does not have is an error
    /// naming the first few it has.
    pub fn edge_curves(&self, names: &[String]) -> Result<Vec<SketchCurve>> {
        if names.len() > MAX_SKETCH_CURVES {
            return Err(Error::Invalid(format!("{} edges named; at most {MAX_SKETCH_CURVES} are read", names.len())));
        }
        let edges = self.edges()?;
        let size = self.size()?;
        let chord = (size * crate::EDGE_TOLERANCE).max(1e-4);
        // The ends of a tessellated edge are its vertices, evaluated: a record edge whose ends
        // agree only to the chord tolerance ends elsewhere (an edge clipped by a face split).
        let end_reach = (size * EDGE_ENDS).max(EDGE_ENDS_MIN);
        let record = self.body.record();
        guard("edge curves", || {
            // Every record edge evaluated once, indexed by the cells of its ends: an edge's
            // candidates are those with an end near its first point, whatever the number of
            // edges named. Face indices are not compared: after a face merge or split the
            // tessellation's faces are numbered apart from the record's.
            struct Placed {
                curve: RecordCurve,
                interval: [f64; 2],
                loop_edge: bool,
                a: [f64; 3],
                b: [f64; 3],
                m: [f64; 3],
            }
            let cell = end_reach.max(chord);
            let key = |p: [f64; 3]| p.map(|c| libm::floor(c / cell) as i64);
            let mut placed: Vec<Placed> = Vec::with_capacity(record.edges.len());
            let mut by_end: std::collections::BTreeMap<[i64; 3], Vec<usize>> = std::collections::BTreeMap::new();
            for be in &record.edges {
                let curve = be.nurbs.clone().unwrap_or_else(|| be.curve.clone());
                let [t0, t1] = be.interval;
                let (Some(a), Some(b), Some(m)) = (
                    solidcraft_kernel::curves::curve_point(&curve, t0),
                    solidcraft_kernel::curves::curve_point(&curve, t1),
                    solidcraft_kernel::curves::curve_point(&curve, 0.5 * (t0 + t1)),
                ) else {
                    continue;
                };
                let (a, b, m) = (xyz(a), xyz(b), xyz(m));
                if !(finite(a) && finite(b) && finite(m)) {
                    continue;
                }
                let i = placed.len();
                for k in [key(a), key(b)] {
                    let list = by_end.entry(k).or_default();
                    if list.last() != Some(&i) {
                        list.push(i);
                    }
                }
                placed.push(Placed { curve, interval: be.interval, loop_edge: be.vertices[0] == be.vertices[1], a, b, m });
            }
            let mut out = Vec::with_capacity(names.len());
            for name in names {
                let Some(e) = edges.iter().find(|e| &e.name == name) else {
                    let known: Vec<&str> = edges.iter().map(|e| e.name.as_str()).take(12).collect();
                    let shown: String = name.chars().take(96).collect();
                    return Err(KernelError::Invalid(format!("body `{}` has no edge `{shown}`; it has {}", self.name, known.join(", "))));
                };
                let (Some(first), Some(last)) = (e.points.first().copied(), e.points.last().copied()) else {
                    return Err(KernelError::Invalid(format!("edge `{name}` of body `{}` has no points", self.name)));
                };
                let reach = 2.0 * chord;
                let poly = Piece::Polyline { points: e.points.clone() };
                // The B-rep edge behind it: one whose ends are the polyline's (to `end_reach`) and
                // whose middle lies on it. None, or two that fit, refuse the edge: its nodes
                // would follow the display polyline's chords, not the edge.
                let k = key(first);
                let mut candidates: Vec<usize> = Vec::new();
                for dx in -1..=1i64 {
                    for dy in -1..=1i64 {
                        for dz in -1..=1i64 {
                            let cell = [k[0].saturating_add(dx), k[1].saturating_add(dy), k[2].saturating_add(dz)];
                            candidates.extend(by_end.get(&cell).into_iter().flatten().copied());
                        }
                    }
                }
                candidates.sort_unstable();
                candidates.dedup();
                let mut found = Vec::new();
                for i in candidates {
                    let Some(pl) = placed.get(i) else { continue };
                    let near = |p: [f64; 3], q: [f64; 3]| norm(sub(p, q)) <= end_reach;
                    let ends = if pl.loop_edge {
                        near(pl.a, first) && near(pl.a, last)
                    } else {
                        (near(pl.a, first) && near(pl.b, last)) || (near(pl.a, last) && near(pl.b, first))
                    };
                    if ends && piece_closest(&poly, pl.m)?.1 <= reach {
                        found.push((pl.curve.clone(), pl.interval, pl.loop_edge));
                        if found.len() > 1 {
                            break;
                        }
                    }
                }
                // Closed by the edge's topology (one vertex at both ends).
                let (piece, closed) = match found.as_slice() {
                    [(curve, interval, loop_edge)] => {
                        (free_form("edge", curve.clone(), Some(*interval)).and_then(checked).map_err(KernelError::Failed)?, *loop_edge)
                    }
                    [] => {
                        return Err(KernelError::Invalid(format!(
                            "not supported yet: edge `{name}` of body `{}` has no single B-rep edge behind it (edges merged into one); \
                             mesh the edges it joins, or a sketch drawn on it",
                            self.name
                        )));
                    }
                    _ => {
                        return Err(KernelError::Invalid(format!(
                            "edge `{name}` of body `{}` fits more than one B-rep edge, so its exact curve is not known",
                            self.name
                        )));
                    }
                };
                let is_exact = matches!(piece, Piece::FreeForm { .. });
                let length = piece.length();
                if !(length.is_finite() && length > 0.0) {
                    return Err(KernelError::Invalid(format!("edge `{name}` of body `{}` has no length", self.name)));
                }
                out.push(SketchCurve { id: name.clone(), three_d: true, exact: is_exact, closed, length, pieces: vec![piece] });
            }
            Ok(out)
        })
        .map_err(Error::from)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidcraft_doc::sketch::{Sketch, WireSpace};
    use solidcraft_doc::{Document, FeatureKind, PlaneRef};

    const PI: f64 = std::f64::consts::PI;

    fn design(plane: &str, sk: Sketch) -> Design {
        let mut doc = Document::new("Frame");
        doc.add_feature(FeatureKind::Sketch { plane: PlaneRef::Origin { name: plane.into() }, sketch: sk }, Some("Frame")).unwrap();
        crate::design::rebuild(&doc).unwrap()
    }

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1.0)
    }

    /// A portal of three lines, an arc and a circle; a construction line is left out.
    fn portal() -> Sketch {
        let mut sk = Sketch::new();
        let p = [Vec2::new(0.0, 0.0), Vec2::new(0.0, 40.0), Vec2::new(30.0, 40.0), Vec2::new(30.0, 0.0)].map(|q| sk.add_point(q, None).unwrap());
        for w in p.windows(2) {
            sk.add_line_pts(w[0], w[1], None).unwrap();
        }
        sk.add_arc(Vec2::new(100.0, 0.0), Vec2::new(110.0, 0.0), Vec2::new(100.0, 10.0), [None, None, None], None).unwrap();
        sk.add_circle(Vec2::new(200.0, 0.0), 5.0, None, None).unwrap();
        let guide = sk.add_line_pts(p[0], p[2], None).unwrap();
        sk.curves[guide].construction = true;
        sk
    }

    #[test]
    fn a_sketch_gives_its_drawn_curves_in_the_world() {
        let d = design("XY", portal());
        let all = d.sketch_curves().unwrap();
        assert_eq!(all.len(), 1);
        let s = &all[0];
        assert!(s.skipped.is_empty(), "{:?}", s.skipped);
        let lengths: Vec<f64> = s.curves.iter().map(|c| c.length).collect();
        assert_eq!(s.curves.len(), 5, "{lengths:?}");
        assert!(close(lengths[0], 40.0, 1e-12) && close(lengths[1], 30.0, 1e-12) && close(lengths[2], 40.0, 1e-12), "{lengths:?}");
        assert!(close(lengths[3], 10.0 * PI / 2.0, 1e-12), "{lengths:?}");
        let circle = &s.curves[4];
        assert!(circle.closed && close(circle.length, 2.0 * PI * 5.0, 1e-12), "{circle:?}");
        assert!(s.curves.iter().all(|c| c.exact && !c.three_d));
        assert!(s.curves[..4].iter().all(|c| !c.closed));
    }

    #[test]
    fn sketches_with_drawn_curves_are_named() {
        let d = design("XY", portal());
        assert_eq!(d.sketch_names(), ["Frame"]);
        let mut only_construction = Sketch::new();
        let a = only_construction.add_point(Vec2::new(0.0, 0.0), None).unwrap();
        let b = only_construction.add_point(Vec2::new(1.0, 0.0), None).unwrap();
        let l = only_construction.add_line_pts(a, b, None).unwrap();
        only_construction.curves[l].construction = true;
        assert!(design("XY", only_construction).sketch_names().is_empty());
    }

    /// Two sketches of one name are not offered: the command refuses both.
    #[test]
    fn sketches_sharing_a_name_are_not_offered() {
        let mut doc = Document::new("Two");
        doc.add_feature(FeatureKind::Sketch { plane: PlaneRef::Origin { name: "XY".into() }, sketch: portal() }, Some("Rail")).unwrap();
        // SolidCraft keeps names apart only within a component (sketches of two components may
        // share one): the second takes the first's name after it is added.
        let second =
            doc.add_feature(FeatureKind::Sketch { plane: PlaneRef::Origin { name: "XZ".into() }, sketch: portal() }, Some("Rail 2")).unwrap();
        doc.feature_mut(second).unwrap().name = "Rail".into();
        let d = crate::design::rebuild(&doc).unwrap();
        let all = d.sketch_curves().unwrap();
        assert_eq!((all[0].name.as_str(), all[1].name.as_str()), ("Rail", "Rail"));
        assert!(d.sketch_names().is_empty());
    }

    /// A sketch named after another sketch's feature id is offered by its own id, which names it
    /// alone; the other keeps its name.
    #[test]
    fn a_name_that_is_another_sketchs_id_is_offered_as_an_id() {
        let mut doc = Document::new("Two");
        doc.add_feature(FeatureKind::Sketch { plane: PlaneRef::Origin { name: "XY".into() }, sketch: portal() }, Some("Alpha")).unwrap();
        let first = crate::design::rebuild(&doc).unwrap().sketch_curves().unwrap()[0].sketch;
        let posing = format!("F{first}");
        doc.add_feature(FeatureKind::Sketch { plane: PlaneRef::Origin { name: "XZ".into() }, sketch: portal() }, Some(&posing)).unwrap();
        let d = crate::design::rebuild(&doc).unwrap();
        let second = d.sketch_curves().unwrap()[1].sketch;
        assert_ne!(first, second);
        assert_eq!(d.sketch_names(), ["Alpha".to_string(), format!("F{second}")]);
    }

    #[test]
    fn points_divide_a_curve_by_arc_length_on_the_curve() {
        let d = design("XY", portal());
        let s = &d.sketch_curves().unwrap()[0];
        let top = s.curves[1].points(3).unwrap();
        assert_eq!(top.len(), 4);
        for (k, p) in top.iter().enumerate() {
            assert!(close(p[0], 10.0 * k as f64, 1e-12) && close(p[1], 40.0, 1e-12) && p[2] == 0.0, "{top:?}");
        }
        let arc = s.curves[3].points(8).unwrap();
        for w in arc.windows(2) {
            // Equal chords on a circle are equal arcs.
            assert!(close(norm(sub(w[1], w[0])), 2.0 * 10.0 * libm::sin(PI / 32.0), 1e-12), "{arc:?}");
        }
        for p in &arc {
            assert!(close(norm(sub(*p, [100.0, 0.0, 0.0])), 10.0, 1e-12), "{p:?}");
        }
        let ring = s.curves[4].points(4).unwrap();
        assert_eq!(ring.first(), ring.last());
    }

    /// An arc drawn clockwise, from (10, 0) to (0, -10), is walked the way it was drawn, though
    /// SolidCraft stores it counter-clockwise (`Curve::reversed`).
    #[test]
    fn an_arc_drawn_clockwise_runs_from_where_it_was_drawn() {
        let mut sk = Sketch::new();
        let arc = sk.add_arc(Vec2::new(0.0, 0.0), Vec2::new(0.0, -10.0), Vec2::new(10.0, 0.0), [None, None, None], None).unwrap();
        sk.curves[arc].reversed = true;
        let d = design("XY", sk);
        let all = d.sketch_curves().unwrap();
        let c = &all[0].curves[0];
        assert!(close(c.length, 10.0 * PI / 2.0, 1e-12), "{}", c.length);
        let near = |p: [f64; 3], q: [f64; 3]| norm(sub(p, q)) <= 1e-9;
        let (start, mid, end) = (c.point_at(0.0).unwrap(), c.point_at(c.length / 2.0).unwrap(), c.point_at(c.length).unwrap());
        let h = 10.0 * std::f64::consts::FRAC_1_SQRT_2;
        assert!(near(start, [10.0, 0.0, 0.0]), "{start:?}");
        assert!(near(mid, [h, -h, 0.0]), "{mid:?}");
        assert!(near(end, [0.0, -10.0, 0.0]), "{end:?}");
        assert_eq!(c.points(1).unwrap().len(), 2);
        assert!(near(c.points(1).unwrap()[0], [10.0, 0.0, 0.0]));
    }

    #[test]
    fn a_sketch_on_another_plane_is_placed_on_it() {
        let d = design("XZ", portal());
        let s = &d.sketch_curves().unwrap()[0];
        for c in &s.curves {
            for p in c.points(4).unwrap() {
                assert!(p[1].abs() < 1e-12, "{}: {p:?}", c.id);
            }
        }
        assert!(close(s.curves[3].length, 10.0 * PI / 2.0, 1e-12));
    }

    #[test]
    fn a_3d_arc_and_line_are_exact() {
        let mut sk = Sketch::new();
        let arc = sk.add_drawn_arc_in(&[Vec3::new(10.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 10.0), Vec3::new(-10.0, 0.0, 0.0)], WireSpace::World).unwrap();
        let line = sk.add_drawn_wire_in(&[Vec3::new(0.0, 0.0, 0.0), Vec3::new(3.0, 4.0, 12.0)], WireSpace::World).unwrap();
        let d = design("XY", sk);
        let s = &d.sketch_curves().unwrap()[0];
        let a = s.curves.iter().find(|c| c.id == arc).unwrap();
        assert!(a.three_d && a.exact && !a.closed);
        assert!(close(a.length, 10.0 * PI, 1e-12), "{a:?}");
        let pts = a.points(6).unwrap();
        for p in &pts {
            assert!(close(norm(*p), 10.0, 1e-12) && p[1].abs() < 1e-12, "{pts:?}");
        }
        // Through the middle point it was drawn through.
        assert!(close(pts[3][2], 10.0, 1e-12), "{pts:?}");
        let l = s.curves.iter().find(|c| c.id == line).unwrap();
        assert!(l.three_d && close(l.length, 13.0, 1e-12));
    }

    #[test]
    fn hostile_divisions_and_distances_are_refused() {
        let d = design("XY", portal());
        let c = &d.sketch_curves().unwrap()[0].curves[0];
        assert!(c.points(0).is_err());
        assert!(c.points(MAX_DIVISIONS + 1).is_err());
        assert!(c.point_at(f64::NAN).is_err());
        assert!(c.point_at(f64::INFINITY).is_err());
        // Past either end is the end.
        assert_eq!(c.point_at(-5.0).unwrap(), [0.0, 0.0, 0.0]);
        assert!(close(c.point_at(1e9).unwrap()[1], 40.0, 1e-12));
    }

    /// A line, a sampled zigzag of `n` segments and a line, end to end.
    fn sampled(n: usize) -> SketchCurve {
        let zigzag: Vec<[f64; 3]> = (0..=n).map(|i| [1.0 + i as f64, if i % 2 == 0 { 0.0 } else { 1.0 }, 0.0]).collect();
        let end = *zigzag.last().unwrap();
        let pieces = vec![
            Piece::Line { a: [0.0, 0.0, 0.0], b: [1.0, 0.0, 0.0] },
            Piece::Polyline { points: zigzag },
            Piece::Line { a: end, b: add(end, [2.0, 0.0, 0.0]) },
        ];
        let length = pieces.iter().map(Piece::length).sum();
        SketchCurve { id: "w1".into(), three_d: true, exact: false, closed: false, length, pieces }
    }

    #[test]
    fn points_walk_the_curve_once_and_agree_with_point_at() {
        let c = sampled(1000);
        assert!(close(c.length, 1.0 + 1000.0 * 2f64.sqrt() + 2.0, 1e-12));
        let pts = c.points(777).unwrap();
        assert_eq!(pts.len(), 778);
        for (k, p) in pts.iter().enumerate() {
            let one = c.point_at(c.length * k as f64 / 777.0).unwrap();
            assert!(norm(sub(*p, one)) < 1e-9 * c.length, "{k}: {p:?} {one:?}");
        }
        // On a piece's end, the piece before it; past the end, the curve's end.
        let ends = c.points_at(&[1.0, c.length + 5.0]).unwrap();
        assert_eq!(ends[0], [1.0, 0.0, 0.0]);
        assert!(norm(sub(ends[1], *pts.last().unwrap())) < 1e-9 * c.length, "{ends:?}");
        assert!(c.points_at(&[2.0, 1.0]).is_err(), "out of order");
        assert!(c.points_at(&[]).unwrap().is_empty());
    }

    #[test]
    fn a_curve_of_no_proper_length_is_refused_not_a_panic() {
        for length in [-1.0, f64::NAN, f64::INFINITY] {
            let c = SketchCurve { length, ..sampled(3) };
            assert!(c.point_at(1.0).is_err(), "{length}");
            assert!(c.points(4).is_err(), "{length}");
        }
        // A length that is not its pieces': `point_at` would clamp to one, `points` end at the other.
        let c = sampled(3);
        let short = SketchCurve { length: c.length / 2.0, ..c.clone() };
        assert!(short.point_at(1.0).is_err() && short.points(1).is_err());
        // Numbers each finite whose point is not: refused, not infinity.
        let far = Piece::Arc { center: [1e308, 0.0, 0.0], x_axis: [1.0, 0.0, 0.0], y_axis: [0.0, 1.0, 0.0], radius: 1e308, sweep: 1.0 };
        let far = SketchCurve { id: "a1".into(), three_d: false, exact: true, closed: false, length: far.length(), pieces: vec![far] };
        assert!(far.point_at(0.0).is_err());
        // Its ends too, which `points` takes as they are.
        assert!(far.points(1).is_err());
        // An arc whose axes are not a unit basis: its length is not its radius times its sweep.
        for (x_axis, y_axis) in [([0.0; 3], [0.0; 3]), ([2.0, 0.0, 0.0], [0.0, 2.0, 0.0]), ([1.0, 0.0, 0.0], [1.0, 0.0, 0.0])] {
            let arc = Piece::Arc { center: [0.0; 3], x_axis, y_axis, radius: 1.0, sweep: 1.0 };
            let c = SketchCurve { id: "a1".into(), three_d: false, exact: true, closed: false, length: 1.0, pieces: vec![arc] };
            assert!(c.point_at(0.5).is_err() && c.points(2).is_err(), "{x_axis:?} {y_axis:?}");
        }
    }

    #[test]
    fn an_arc_of_no_radius_is_refused_not_nan() {
        let arc = Piece::Arc { center: [0.0; 3], x_axis: [1.0, 0.0, 0.0], y_axis: [0.0, 1.0, 0.0], radius: 0.0, sweep: 1.0 };
        let c = SketchCurve { id: "a1".into(), three_d: false, exact: true, closed: false, length: 0.0, pieces: vec![arc] };
        assert!(c.point_at(0.0).is_err());
        assert!(c.points(1).is_err());
        assert!(c.closest([1.0, 0.0, 0.0]).is_err());
        // A line of no length is still a curve: its one point.
        let dot = SketchCurve { pieces: vec![Piece::Line { a: [1.0, 2.0, 3.0], b: [1.0, 2.0, 3.0] }], ..c };
        assert_eq!(dot.point_at(0.0).unwrap(), [1.0, 2.0, 3.0]);
        assert_eq!(dot.points(1).unwrap(), vec![[1.0, 2.0, 3.0]; 2]);
    }

    #[test]
    fn the_sketches_a_feature_uses_are_listed_too() {
        let d = crate::open_design(&crate::sample::plate_design(&crate::sample::Plate::default()).unwrap()).unwrap();
        let all = d.sketch_curves().unwrap();
        let outline = all.iter().find(|s| s.name == "Outline").unwrap();
        assert_eq!(outline.curves.len(), 4);
        assert!(close(outline.curves.iter().map(|c| c.length).sum(), 2.0 * (40.0 + 30.0), 1e-12));
        let hole = all.iter().find(|s| s.name == "Hole sketch").unwrap();
        assert!(hole.curves.len() == 1 && hole.curves[0].closed && close(hole.curves[0].length, PI * 10.0, 1e-12), "{hole:?}");
    }

    /// A point far away is that far, not infinitely: the distance is not found by squaring it.
    #[test]
    fn a_far_point_has_a_finite_distance() {
        let line = SketchCurve {
            id: "l1".into(),
            three_d: false,
            exact: true,
            closed: false,
            length: 1.0,
            pieces: vec![Piece::Line { a: [0.0; 3], b: [1.0, 0.0, 0.0] }],
        };
        let (s, d) = line.closest([0.0, 1e200, 0.0]).unwrap();
        assert!(s == 0.0 && (d / 1e200 - 1.0).abs() < 1e-12, "{s} {d}");
        // Across a diagonal, the projection's terms are each past the largest finite number and
        // cancel: projected on the unit direction it is 0, the distance finite.
        let diagonal = SketchCurve { length: 8f64.sqrt(), pieces: vec![Piece::Line { a: [0.0; 3], b: [2.0, 2.0, 0.0] }], ..line };
        let (s, d) = diagonal.closest([1e308, -1e308, 0.0]).unwrap();
        assert!(s.abs() < 1e-9 && (d / (2f64.sqrt() * 1e308) - 1.0).abs() < 1e-12, "{s} {d}");
    }

    #[test]
    fn closest_points_on_lines_arcs_and_3d_arcs() {
        let d = design("XY", portal());
        let s = &d.sketch_curves().unwrap()[0];
        // The top line from (0, 40) to (30, 40): its closest point to (12, 47) is 12 along it, 7 off.
        let (along, off) = s.curves[1].closest([12.0, 47.0, 0.0]).unwrap();
        assert!(close(along, 12.0, 1e-12) && close(off, 7.0, 1e-12), "{along} {off}");
        // The quarter arc about (100, 0), radius 10, from (110, 0): (100 + 20 cos 30°, 20 sin 30°)
        // is a third of the way round it, 10 off.
        let a = PI / 6.0;
        let (along, off) = s.curves[3].closest([100.0 + 20.0 * libm::cos(a), 20.0 * libm::sin(a), 0.0]).unwrap();
        assert!(close(along, 10.0 * a, 1e-12) && close(off, 10.0, 1e-12), "{along} {off}");
        // Beyond the arc's end its end is the closest point.
        let (along, _) = s.curves[3].closest([90.0, 5.0, 0.0]).unwrap();
        assert!(close(along, s.curves[3].length, 1e-12));
        assert!(s.curves[0].closest([f64::NAN, 0.0, 0.0]).is_err());
        // The middle bounds the curve: every point within half its length of it.
        for c in &s.curves {
            let m = c.middle().unwrap();
            for q in c.points(16).unwrap() {
                assert!(norm(sub(q, m)) <= 0.5 * c.length + 1e-9, "{}", c.id);
            }
        }
    }

    /// On half an ellipse 200 × 20 about the origin (from just past its +x end over +y to just
    /// before its -x end), the nearest point to (0, -1) is its top, 11 off, though the whole
    /// ellipse's nearest point is its bottom, 9 off and not on the piece.
    #[test]
    fn a_free_form_piece_finds_its_own_closest_point_not_the_curves() {
        let frame = solidcore_record::brep::Frame { origin: [0.0; 3], x_axis: [1.0, 0.0, 0.0], y_axis: [0.0, 1.0, 0.0] };
        let curve = RecordCurve::Ellipse { frame, radii: [100.0, 10.0] };
        let piece = free_form("ellipse", curve.clone(), Some([0.3, PI - 0.3])).unwrap();
        let (along, off) = piece_closest(&piece, [0.0, -1.0, 0.0]).unwrap();
        let top = solidcraft_kernel::curves::arc_length(&curve, Some([0.3, PI / 2.0])).unwrap();
        assert!(close(off, 11.0, 1e-9) && close(along, top, 1e-4), "{along} {off} (top at {top})");
    }

    /// A point far off a free-form piece (1e200 above the half ellipse's plane, whose squared
    /// distance overflows) is at a finite distance, as on a line.
    #[test]
    fn a_far_point_has_a_finite_distance_from_a_free_form_piece() {
        let frame = solidcore_record::brep::Frame { origin: [0.0; 3], x_axis: [1.0, 0.0, 0.0], y_axis: [0.0, 1.0, 0.0] };
        let piece = free_form("ellipse", RecordCurve::Ellipse { frame, radii: [100.0, 10.0] }, Some([0.3, PI - 0.3])).unwrap();
        let (along, off) = piece_closest(&piece, [0.0, 0.0, 1e200]).unwrap();
        assert!((off / 1e200 - 1.0).abs() < 1e-12 && (0.0..=piece.length()).contains(&along), "{along} {off}");
    }

    #[test]
    fn a_plates_edges_have_their_exact_curves() {
        let d = crate::open_design(&crate::sample::plate_design(&crate::sample::Plate::default()).unwrap()).unwrap();
        let body = &d.bodies[0];
        let edges = body.edges().unwrap();
        let names: Vec<String> = edges.iter().map(|e| e.name.clone()).collect();
        let curves = body.edge_curves(&names).unwrap();
        assert_eq!(curves.len(), 15);
        assert!(curves.iter().all(|c| c.exact), "{:?}", curves.iter().filter(|c| !c.exact).map(|c| &c.id).collect::<Vec<_>>());
        // The two rims of the 10 mm hole are circles of 10π; the through-thickness edges 10 long.
        let rims = curves.iter().filter(|c| close(c.length, 10.0 * PI, 1e-9)).count();
        assert_eq!(rims, 2, "{:?}", curves.iter().map(|c| c.length).collect::<Vec<_>>());
        for c in curves.iter().filter(|c| close(c.length, 10.0 * PI, 1e-9)) {
            assert!(c.closed);
            for q in c.points(12).unwrap() {
                assert!(close(norm(sub([q[0], q[1], 0.0], [15.0, 15.0, 0.0])), 5.0, 1e-9), "{q:?}");
            }
        }
        assert!(body.edge_curves(&["nope".to_string()]).is_err());
    }

    /// On a plate 1000 wide and 1 thick, the thickness edges are shorter than the tessellation's
    /// reach but stay open, and each long edge takes its own exact curve, not the one 1 below it.
    #[test]
    fn a_thin_plates_short_edges_stay_open_and_long_edges_keep_their_own_curve() {
        let plate = crate::sample::Plate { width: 1000.0, depth: 1000.0, thickness: 1.0, ..crate::sample::Plate::default() };
        let d = crate::open_design(&crate::sample::plate_design(&plate).unwrap()).unwrap();
        let body = &d.bodies[0];
        let edges = body.edges().unwrap();
        let names: Vec<String> = edges.iter().map(|e| e.name.clone()).collect();
        let curves = body.edge_curves(&names).unwrap();
        for (e, c) in edges.iter().zip(&curves) {
            if close(c.length, 1.0, 1e-9) {
                assert!(!c.closed, "{}", c.id);
                let [a, b] = [c.point_at(0.0).unwrap(), c.point_at(c.length).unwrap()];
                assert!(close(norm(sub(a, b)), 1.0, 1e-9), "{}: {a:?} {b:?}", c.id);
            }
            if c.length > 900.0 {
                assert!(c.exact, "{}", c.id);
                let z = e.points[0][2];
                assert!((c.point_at(0.5 * c.length).unwrap()[2] - z).abs() < 1e-9, "{}", c.id);
            }
        }
    }

    /// A line keeps its two ends; an arc's chords stray no farther than the tolerance, and not
    /// needlessly less.
    #[test]
    fn a_flattened_curve_stays_within_its_chord_tolerance() {
        let arc = Piece::Arc { center: [0.0; 3], x_axis: [1.0, 0.0, 0.0], y_axis: [0.0, 1.0, 0.0], radius: 10.0, sweep: PI };
        let line = Piece::Line { a: [-10.0, 0.0, 0.0], b: [-10.0, -5.0, 0.0] };
        let length = 10.0 * PI + 5.0;
        let curve = SketchCurve { id: "a1".into(), three_d: false, exact: true, closed: false, length, pieces: vec![arc, line] };
        let points = curve.flattened(0.01).unwrap();
        // 2 acos(1 − 0.01/10) = 0.08945 rad a part: 36 over the half turn.
        assert_eq!(points.len(), 1 + 36 + 1);
        for w in points[..37].windows(2) {
            let middle = scale(add(w[0], w[1]), 0.5);
            assert!((0.0..=0.01).contains(&(10.0 - norm(middle))), "{middle:?}");
        }
        assert!(close(norm(sub(points[37], [-10.0, -5.0, 0.0])), 0.0, 1e-9));
        assert!(curve.flattened(0.0).is_err() && curve.flattened(f64::NAN).is_err());
    }
}
