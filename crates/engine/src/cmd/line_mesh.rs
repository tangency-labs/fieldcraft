//! `mesh.line.generate` (#1543): the curves of a SolidCraft sketch, on its plane or in 3D, meshed
//! into beam or truss elements.
//!
//! Each curve comes from [`fieldcraft_geometry::Design::sketch_curves`], so nodes lie on the exact
//! curve, spaced evenly by arc length (a quadratic element's middle node at the arc-length middle
//! of its span, on the curve). Curves whose ends meet share one node there; an end that lies on
//! another curve's interior (a T-junction) splits that curve, so the members are joined there
//! too. Curves that cross with no shared point, a curve meshed now and a member kept from before
//! too, are not joined: they are reported, so the sketch can be given the point.
//!
//! The elements are tagged with their curve as an edge of a body named after the sketch
//! (`{"body": "Frame", "edge": "l3"}`), and the end nodes with a vertex named after the first
//! curve end there (`l3.start`, `l3.end`), so sets, sections and boundary conditions given on the
//! curves follow a re-mesh. Meshing curves again replaces their elements; the sketch's other
//! curves keep theirs, and an end that meets one of their nodes uses it.
//!
//! The command works in the geometry's millimetres ([`crate::units::Frame::Geometry`]).
//!
//! The closest points of two segments, for the crossing check, follow Ericson, *Real-Time
//! Collision Detection* (Morgan Kaufmann, 2005), §5.1.9. How far a curve can stray from a chord
//! is bounded by its arc length alone ([`stray`]), so a crossing is never ruled out by a sample
//! that happens to lie on the chord.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::{Piece, SketchCurve, SketchCurves};
use fieldcraft_model::{ElementKind, Entity, GeometryRef, MAX_ELEMENTS, MAX_NODES};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const LINE_GENERATE: CommandSpec = CommandSpec {
    id: "mesh.line.generate",
    label: "Line Mesh",
    params: r#"{"sketch": "Frame" (a sketch of the open design, by name, or `F<id>` as geometry.features names it), "curves"?: ["l1", "a2", …] (the sketch's curve ids; default every drawn curve: construction geometry is never meshed), "kind"?: "beam2" (default) | "beam3" | "rod2" | "rod3", "size"?: 50 (element length; default the global size, mesh.size.global, else 1/25 of the curves' bounding-box diagonal), "divisions"?: 4 (elements per curve, or per piece of a curve between joints, in place of `size`), "max_elements"?: 1000000 (1..=50000000)} — meshes the curves of a SolidCraft sketch, drawn on its plane or in 3D, into line elements: nodes on the exact curve, evenly spaced by arc length (a quadratic element's middle node at the middle of its span, on the curve); a closed curve takes at least three elements across the pieces its joints divide it into. Curves whose ends meet share the node there; an end on another curve's interior (a T-junction) splits that curve so both share the node. Curves that cross with no shared point (a member kept from before too) are not joined and are listed in `crossings`, each confirmed on the curves themselves (give the sketch a point there). The elements are tagged with their curve as an edge of a body named after the sketch ({"body": "Frame", "edge": "l3"}) and end nodes with a vertex (`l3.start`, `l3.end`, after the first curve end there in the sketch's order, or the vertex a replaced node there stood for), so sets on the curves carry sections, loads and boundary conditions and follow a re-mesh. Meshing curves again replaces their elements (a whole sketch with no drawn curve left removes the members it had, `removed`); the sketch's other curves keep theirs, and an end on one of their nodes uses it (an end on one of them between its nodes is listed in `unjoined`: mesh that curve too to join it). Two sketches of one name are refused: their members would share tags. Replies `sketch`, `kind`, `size`, `elements`, `nodes`, `curves` (meshed), `joints` (shared ends), `splits` (T-junctions), the `shortest` and `longest` element, `approximate` (curves SolidCraft knows only as samples, which the nodes follow), `skipped` (the sketch's curves not meshed, with why), `crossings` ({count, listed: [{curves, at}]}, at most 100 listed), `unjoined` ({count, listed: [{curve, at}]}) and `checked` (false when the joint or crossing search hit its work cap and was cut short). One undo step"#,
    form: Some(super::forms::LINE_GENERATE),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: line_generate,
};

/// Most curves one run names.
pub(crate) const MAX_LINE_CURVES: usize = fieldcraft_geometry::curves::MAX_SKETCH_CURVES;
/// Most elements per curve, or per piece of a curve.
pub(crate) const MAX_LINE_DIVISIONS: usize = fieldcraft_geometry::curves::MAX_DIVISIONS;
/// The default cap on the elements one run makes.
const DEFAULT_MAX_ELEMENTS: u64 = 1_000_000;
/// Points this close, relative to the curves' bounding-box diagonal, are one: a solved sketch's
/// coincident points agree far closer.
const JOIN: f64 = 1e-8; // relative to the curves' diagonal
/// Fewest elements of a closed curve: one or two would join a node to itself or fold back.
const CLOSED_MIN: usize = 3;
/// Most pairs, segments and points the joint and crossing searches each measure before they stop.
const CHECK_WORK: u64 = 50_000_000;
/// Samples of a free-form piece for the closest-point search, before it refines between the
/// closest sample's neighbours.
const FREEFORM_SAMPLES: usize = 32;
/// Most golden-section steps of one refinement: each keeps 0.618 of the bracket, so 100 shrink it
/// by 1e-21, past the precision of f64 (about 77 steps).
const MAX_REFINE: usize = 100;
/// Most pairs of parts of two curves followed while a crossing is confirmed.
const MAX_CROSSING_PAIRS: usize = 64;
/// Most halvings of a chord while a crossing is confirmed (to 2⁻⁶⁴ of its length).
const MAX_HALVINGS: usize = 64;
/// Most crossings listed in the reply.
const MAX_LISTED: usize = 100;
/// The default size: about 25 elements across the curves.
const DEFAULT_RELATIVE_SIZE: f64 = super::sizes::DEFAULT_RELATIVE_SIZE;

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    libm::sqrt(dot(sub(a, b), sub(a, b)))
}

/// The work of one evaluation of points on `curve`: [`SketchCurve::points_at`] lays out every
/// piece, and every segment of a sampled one, before it walks them.
fn cost(curve: &SketchCurve) -> u64 {
    curve.pieces.iter().map(|p| if let Piece::Polyline { points } = p { points.len() as u64 } else { 1 }).fold(0u64, u64::saturating_add)
}

/// The farthest a curve of arc length `length` from `a` to `b` can lie from its chord `a b`.
/// Each point `x` of the curve has `|x − a| + |x − b| ≤ length`, so it lies in the ellipsoid with
/// foci `a` and `b` and major axis `length`, whose semi-minor axis is `½ √(length² − |ab|²)`: a
/// bound for every curve, whatever its shape (where the curve's middle point bounds only a
/// convex arc). It is 0 for a straight piece and shrinks four times with each halving of a
/// smooth one.
fn stray(length: f64, a: [f64; 3], b: [f64; 3]) -> f64 {
    let c = dist(a, b);
    let l = length.max(c);
    0.5 * libm::sqrt((l - c) * (l + c))
}

/// The element kind a `kind` names.
fn kind_of(p: &Value) -> Result<ElementKind> {
    match p.get("kind") {
        None | Some(Value::Null) => Ok(ElementKind::Beam2),
        Some(v) => match v.as_str() {
            Some("beam2") => Ok(ElementKind::Beam2),
            Some("beam3") => Ok(ElementKind::Beam3),
            Some("rod2") => Ok(ElementKind::Rod2),
            Some("rod3") => Ok(ElementKind::Rod3),
            _ => Err(EngineError::param("kind", ProblemKind::NotAChoice)),
        },
    }
}

/// The sketch `name` names: its name, or `F<id>`.
fn find_sketch<'a>(all: &'a [SketchCurves], name: &str) -> Result<&'a SketchCurves> {
    let by_id: Vec<&SketchCurves> = all.iter().filter(|s| format!("F{}", s.sketch) == name).collect();
    if let [one] = by_id.as_slice() {
        return Ok(*one);
    }
    let by_name: Vec<&SketchCurves> = all.iter().filter(|s| s.name == name).collect();
    let shown: String = name.chars().take(64).collect();
    match by_name.as_slice() {
        [one] => Ok(*one),
        [] => {
            let known: Vec<&str> = all.iter().map(|s| s.name.as_str()).take(20).collect();
            Err(EngineError::Params(format!(
                "the design has no sketch `{shown}`; it has: {}",
                if known.is_empty() { "none".into() } else { known.join(", ") }
            )))
        }
        many => Err(EngineError::Params(format!(
            "{} sketches are named `{shown}`; name one by its feature id: {}",
            many.len(),
            many.iter().map(|s| format!("F{}", s.sketch)).collect::<Vec<_>>().join(", ")
        ))),
    }
}

/// The curves `curves` names (each once), or every curve of the sketch, in the sketch's order:
/// the order they are given in changes nothing.
fn chosen<'a>(sketch: &'a SketchCurves, p: &Value) -> Result<Vec<&'a SketchCurve>> {
    let Some(list) = p.get("curves").filter(|v| !v.is_null()) else {
        return Ok(sketch.curves.iter().collect());
    };
    let ids = list
        .as_array()
        .filter(|a| (1..=MAX_LINE_CURVES).contains(&a.len()))
        .ok_or_else(|| EngineError::Params(format!("`curves` must list 1 to {MAX_LINE_CURVES} curve ids")))?;
    let place: BTreeMap<&str, usize> = sketch.curves.iter().enumerate().map(|(i, c)| (c.id.as_str(), i)).collect();
    let mut picked: BTreeSet<usize> = BTreeSet::new();
    for id in ids {
        let id = id.as_str().ok_or_else(|| EngineError::Params("`curves` must list curve ids (text such as \"l3\")".into()))?;
        let shown: String = id.chars().take(64).collect();
        match place.get(id) {
            Some(&i) => {
                picked.insert(i);
            }
            None => {
                let why = sketch.skipped.iter().find(|k| k.curve == id).map(|k| k.why.as_str());
                return Err(EngineError::Params(match why {
                    Some(why) => format!("curve `{shown}` of sketch `{}` cannot be meshed: {why}", sketch.name),
                    None => format!("sketch `{}` has no drawn curve `{shown}` (construction geometry is not meshed)", sketch.name),
                }));
            }
        }
    }
    Ok(picked.into_iter().filter_map(|i| sketch.curves.get(i)).collect())
}

/// Points of one cell of a grid of `cell`-sized cubes, by their cell, for finding points within
/// `cell` of each other in order (no hash order reaches the output).
struct Grid {
    cell: f64,
    cells: BTreeMap<[i64; 3], Vec<usize>>,
}

impl Grid {
    fn new(cell: f64) -> Grid {
        Grid { cell, cells: BTreeMap::new() }
    }

    fn key(&self, p: [f64; 3]) -> [i64; 3] {
        p.map(|c| libm::floor(c / self.cell) as i64)
    }

    fn insert(&mut self, p: [f64; 3], i: usize) {
        self.cells.entry(self.key(p)).or_default().push(i);
    }

    /// The first point (lowest index) within `cell` of `p`, of `points`.
    fn near(&self, p: [f64; 3], points: &[[f64; 3]]) -> Option<usize> {
        let k = self.key(p);
        let mut best: Option<usize> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(list) = self.cells.get(&[k[0].saturating_add(dx), k[1].saturating_add(dy), k[2].saturating_add(dz)]) else { continue };
                    for &i in list {
                        if points.get(i).is_some_and(|q| dist(*q, p) <= self.cell) && best.is_none_or(|b| i < b) {
                            best = Some(i);
                        }
                    }
                }
            }
        }
        best
    }
}

/// The arc length along `curve` of its closest point to `p`, and the distance: in closed form on
/// lines and arcs, over the segments of polylines, and on a free-form piece from
/// [`FREEFORM_SAMPLES`] samples, refined on the curve between the closest sample's neighbours by
/// golden-section search (Kiefer, *Sequential minimax search for a maximum*, Proc. AMS 4, 1953).
/// `work` counts the segments and points measured, and the layout of the curve each evaluation
/// on it makes ([`cost`]); past [`CHECK_WORK`] the search stops with what it has, and the caller
/// says the check was cut short.
fn closest(curve: &SketchCurve, p: [f64; 3], work: &mut u64) -> Result<Option<(f64, f64)>> {
    let mut best: Option<(f64, f64)> = None;
    let layout = cost(curve);
    let keep = |best: &mut Option<(f64, f64)>, s: f64, d: f64| {
        if best.is_none_or(|(_, b)| d < b) {
            *best = Some((s, d));
        }
    };
    let mut before = 0.0;
    for piece in &curve.pieces {
        if *work > CHECK_WORK {
            break;
        }
        *work = work.saturating_add(1);
        let length = match piece {
            Piece::Line { a, b } => {
                let ab = sub(*b, *a);
                let l2 = dot(ab, ab);
                let t = if l2 > 0.0 { (dot(sub(p, *a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
                let l = libm::sqrt(l2);
                keep(&mut best, before + t * l, dist(add(*a, scale(ab, t)), p));
                l
            }
            Piece::Arc { center, x_axis, y_axis, radius, sweep } => {
                let q = sub(p, *center);
                let mut t = libm::atan2(dot(q, *y_axis), dot(q, *x_axis));
                if t < 0.0 {
                    t += std::f64::consts::TAU;
                }
                let at = |t: f64| add(*center, add(scale(*x_axis, radius * libm::cos(t)), scale(*y_axis, radius * libm::sin(t))));
                if t <= *sweep {
                    keep(&mut best, before + radius * t, dist(at(t), p));
                }
                keep(&mut best, before, dist(at(0.0), p));
                keep(&mut best, before + radius * sweep, dist(at(*sweep), p));
                radius * sweep
            }
            Piece::Polyline { points } => {
                let mut along = before;
                for w in points.windows(2) {
                    let (a, b) = (w[0], w[1]);
                    let ab = sub(b, a);
                    let l2 = dot(ab, ab);
                    let t = if l2 > 0.0 { (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
                    let l = libm::sqrt(l2);
                    keep(&mut best, along + t * l, dist(add(a, scale(ab, t)), p));
                    along += l;
                }
                *work = work.saturating_add(points.len() as u64);
                along - before
            }
            Piece::FreeForm { length, .. } => {
                let length = *length;
                let at: Vec<f64> = (0..=FREEFORM_SAMPLES).map(|k| before + length * k as f64 / FREEFORM_SAMPLES as f64).collect();
                *work = work.saturating_add(at.len() as u64).saturating_add(layout);
                let samples = curve.points_at(&at)?;
                let mut nearest: Option<(usize, f64)> = None;
                for (k, q) in samples.iter().enumerate() {
                    let d = dist(*q, p);
                    if nearest.is_none_or(|(_, b)| d < b) {
                        nearest = Some((k, d));
                    }
                }
                if let Some((k, d)) = nearest {
                    let s_k = at.get(k).copied().unwrap_or(before);
                    keep(&mut best, s_k, d);
                    let lo = at.get(k.saturating_sub(1)).copied().unwrap_or(before);
                    let hi = at.get(k + 1).copied().unwrap_or(before + length);
                    let (s, d) = golden(curve, p, lo, hi, layout, work)?;
                    keep(&mut best, s, d);
                }
                length
            }
        };
        before += length;
    }
    Ok(best)
}

/// The closest point to `p` of `curve` between the arc lengths `lo` and `hi`, by golden-section
/// search until the bracket stops shrinking in floating point (at most [`MAX_REFINE`] steps, and
/// none past [`CHECK_WORK`]): its arc length and distance. Each evaluation is charged to `work`
/// with the curve's `layout` ([`cost`]).
fn golden(curve: &SketchCurve, p: [f64; 3], mut lo: f64, mut hi: f64, layout: u64, work: &mut u64) -> Result<(f64, f64)> {
    let ratio = (libm::sqrt(5.0) - 1.0) / 2.0;
    let each = layout.saturating_add(1);
    let d = |s: f64| curve.point_at(s).map(|q| dist(q, p));
    let (mut x1, mut x2) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
    *work = work.saturating_add(2 * each);
    let (mut f1, mut f2) = (d(x1)?, d(x2)?);
    let mut steps = 0usize;
    while hi - lo > f64::EPSILON * (lo.abs() + hi.abs()) && steps < MAX_REFINE && *work <= CHECK_WORK {
        *work = work.saturating_add(each);
        if f1 <= f2 {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = hi - ratio * (hi - lo);
            f1 = d(x1)?;
        } else {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = lo + ratio * (hi - lo);
            f2 = d(x2)?;
        }
        steps += 1;
    }
    Ok(if f1 <= f2 { (x1, f1) } else { (x2, f2) })
}

/// The points at the distances `at` along `curve` (in order), in walks of at most the geometry's
/// [`fieldcraft_geometry::curves::MAX_DIVISIONS`] + 1 points.
fn along(curve: &SketchCurve, at: &[f64]) -> Result<Vec<[f64; 3]>> {
    let mut out = Vec::with_capacity(at.len());
    for chunk in at.chunks(MAX_LINE_DIVISIONS + 1) {
        out.extend(curve.points_at(chunk)?);
    }
    Ok(out)
}

/// The closest points of segments `p1 q1` and `p2 q2` (Ericson 2005, §5.1.9): the distance and
/// the middle of the two points.
fn segments(p1: [f64; 3], q1: [f64; 3], p2: [f64; 3], q2: [f64; 3]) -> (f64, [f64; 3]) {
    let (d1, d2, r) = (sub(q1, p1), sub(q2, p2), sub(p1, p2));
    let (a, e, f) = (dot(d1, d1), dot(d2, d2), dot(d2, r));
    let (s, t) = if a <= 0.0 && e <= 0.0 {
        (0.0, 0.0)
    } else if a <= 0.0 {
        (0.0, (f / e).clamp(0.0, 1.0))
    } else {
        let c = dot(d1, r);
        if e <= 0.0 {
            ((-c / a).clamp(0.0, 1.0), 0.0)
        } else {
            let b = dot(d1, d2);
            let denom = a * e - b * b;
            let mut s = if denom > 0.0 { ((b * f - c * e) / denom).clamp(0.0, 1.0) } else { 0.0 };
            let mut t = (b * s + f) / e;
            if t < 0.0 {
                t = 0.0;
                s = (-c / a).clamp(0.0, 1.0);
            } else if t > 1.0 {
                t = 1.0;
                s = ((b - c) / a).clamp(0.0, 1.0);
            }
            (s, t)
        }
    };
    let (c1, c2) = (add(p1, scale(d1, s)), add(p2, scale(d2, t)));
    (dist(c1, c2), scale(add(c1, c2), 0.5))
}

/// A station of a curve: arc length and the joint there.
type Station = (f64, usize);

/// One element side for the crossing check: its ends, its curve, the nodes it joins, the arc
/// lengths of its ends, the curve's point at its middle, the farthest the curve can lie from
/// it ([`stray`]), and whether it is a side of a member kept from before.
struct Chord {
    a: [f64; 3],
    b: [f64; 3],
    curve: usize,
    nodes: [u32; 2],
    span: [f64; 2],
    middle: [f64; 3],
    off: f64,
    kept: bool,
}

/// A side of a member kept from before, from node `na` at `a` to node `nb` at `b`, as a chord of
/// its curve (`curve`, numbered `index` among the curves the crossing check knows): its ends'
/// arc lengths are found on the curve, so a crossing with it is confirmed on the curve, as
/// between the curves meshed now. A side with an end off the curve (the sketch changed since it
/// was meshed) is taken as the straight element it is.
fn kept_chord(curve: &SketchCurve, index: usize, [na, nb]: [u32; 2], [a, b]: [[f64; 3]; 2], tol: f64, work: &mut u64) -> Result<Chord> {
    let straight = Chord { a, b, curve: index, nodes: [na, nb], span: [0.0, 0.0], middle: scale(add(a, b), 0.5), off: 0.0, kept: true };
    let (Some((mut sa, da)), Some((mut sb, db))) = (closest(curve, a, work)?, closest(curve, b, work)?) else { return Ok(straight) };
    if da > tol || db > tol {
        return Ok(straight);
    }
    // A closed curve's seam is at 0 and at its length: an end there takes the one nearer the
    // other end.
    let seam = |x: f64| x <= tol || x >= curve.length - tol;
    if curve.closed && seam(sa) != seam(sb) {
        let half = 0.5 * curve.length;
        if seam(sa) {
            sa = if sb > half { curve.length } else { 0.0 };
        } else {
            sb = if sa > half { curve.length } else { 0.0 };
        }
    }
    let (s0, s1, a, b, nodes) = if sa <= sb { (sa, sb, a, b, [na, nb]) } else { (sb, sa, b, a, [nb, na]) };
    if s1 <= s0 {
        return Ok(straight);
    }
    *work = work.saturating_add(cost(curve));
    let middle = curve.point_at(0.5 * (s0 + s1))?;
    Ok(Chord { a, b, curve: index, nodes, span: [s0, s1], middle, off: stray(s1 - s0, a, b), kept: true })
}

/// A piece of a curve between two arc lengths, with its chord, the curve's point at its middle
/// and the farthest the curve can lie from the chord ([`stray`]), for confirming a crossing.
#[derive(Clone, Copy)]
struct Part {
    s0: f64,
    s1: f64,
    a: [f64; 3],
    b: [f64; 3],
    middle: [f64; 3],
    off: f64,
}

impl Part {
    fn of(c: &Chord) -> Part {
        Part { s0: c.span[0], s1: c.span[1], a: c.a, b: c.b, middle: c.middle, off: c.off }
    }

    /// The part's two halves, split at its middle on the curve, each with its own middle.
    fn halves(&self, curve: &SketchCurve, work: &mut u64) -> Result<[Part; 2]> {
        let mid = 0.5 * (self.s0 + self.s1);
        *work = work.saturating_add(2).saturating_add(cost(curve));
        let q = curve.points_at(&[0.5 * (self.s0 + mid), 0.5 * (mid + self.s1)])?;
        let (Some(&left), Some(&right)) = (q.first(), q.get(1)) else {
            return Err(EngineError::Params(format!("curve `{}` gave no points", curve.id)));
        };
        let part = |s0: f64, s1: f64, a: [f64; 3], b: [f64; 3], middle: [f64; 3]| Part { s0, s1, a, b, middle, off: stray(s1 - s0, a, b) };
        Ok([part(self.s0, mid, self.a, self.middle, left), part(mid, self.s1, self.middle, self.b, right)])
    }

    fn length(&self) -> f64 {
        dist(self.a, self.b)
    }
}

/// What confirming a candidate crossing on the curves found.
enum Confirmed {
    /// Where the curves meet: every place, those within `tol` of each other once.
    At(Vec<[f64; 3]>),
    Apart,
    /// The work cap or the pair cap stopped it first.
    Unsure,
}

/// Whether the curves of two candidate chords meet. The pairs of parts within reach of each other
/// (their chords no further apart than both strays and `tol`, [`stray`]) are kept, and while a
/// pair's two strays together pass `tol`, each part straying more than half of it is halved on
/// its curve. A pair whose strays together are within `tol` is decided by its chords: within
/// `tol` of each other the curves meet there; further apart they cannot meet, since each curve
/// lies within its stray of its chord. A meeting at `joint`, a node
/// both chords end at, is the joint, not a crossing. Every meeting is kept (two curves may cross
/// twice within one pair of chords), those within `tol` of one already kept once.
fn confirm(curves: &[&SketchCurve], first: &Chord, second: &Chord, joint: Option<[f64; 3]>, tol: f64, work: &mut u64) -> Result<Confirmed> {
    let (Some(c1), Some(c2)) = (curves.get(first.curve), curves.get(second.curve)) else { return Ok(Confirmed::Apart) };
    let mut pairs = vec![(Part::of(first), Part::of(second))];
    let mut found: Vec<[f64; 3]> = Vec::new();
    for _ in 0..MAX_HALVINGS {
        let mut next: Vec<(Part, Part)> = Vec::new();
        for (p, q) in pairs {
            let (d, at) = segments(p.a, p.b, q.a, q.b);
            if d > p.off + q.off + tol {
                continue;
            }
            if p.off + q.off <= tol {
                if d > tol {
                    continue;
                }
                let touches = |x: &Part, j: [f64; 3]| dist(x.a, j) <= tol || dist(x.b, j) <= tol;
                let at_joint = joint.is_some_and(|j| touches(&p, j) && touches(&q, j) && dist(at, j) <= p.length().min(q.length()) + tol);
                if !at_joint && !found.iter().any(|x| dist(*x, at) <= tol) {
                    found.push(at);
                }
                continue;
            }
            // The strays together pass `tol`, so at least one is more than half of it.
            let ps = if p.off > 0.5 * tol { p.halves(c1, work)?.to_vec() } else { vec![p] };
            let qs = if q.off > 0.5 * tol { q.halves(c2, work)?.to_vec() } else { vec![q] };
            for a in &ps {
                for b in &qs {
                    next.push((*a, *b));
                }
            }
        }
        if next.is_empty() {
            return Ok(if found.is_empty() { Confirmed::Apart } else { Confirmed::At(found) });
        }
        if next.len() > MAX_CROSSING_PAIRS || *work > CHECK_WORK {
            return Ok(Confirmed::Unsure);
        }
        pairs = next;
    }
    Ok(Confirmed::Unsure)
}

/// A whole sketch meshed again with no drawn curve left (its last one deleted since): the members
/// of the curves it had are removed, and the nodes only they used, so no set finds them. A sketch
/// with no members to retire has nothing to mesh.
fn retire_all(s: &mut Session, sketch: &SketchCurves, kind: ElementKind) -> Result<Value> {
    let old = s.model.body_elements(&sketch.name);
    if old.is_empty() {
        return Err(EngineError::Params(format!("sketch `{}` has no drawn curves to mesh", sketch.name)));
    }
    let mut freed: Vec<u32> = Vec::new();
    for l in &old {
        if let Some(e) = s.model.element(*l) {
            freed.extend(e.nodes.iter().copied());
        }
        s.model.remove_element(*l)?;
    }
    freed.sort_unstable();
    freed.dedup();
    s.model.remove_unused_nodes(&freed);
    let skipped: Vec<Value> = sketch.skipped.iter().map(|k| json!({"curve": k.curve, "why": k.why})).collect();
    Ok(json!({
        "sketch": sketch.name,
        "kind": kind.name(),
        "elements": 0,
        "nodes": 0,
        "curves": 0,
        "removed": old.len(),
        "skipped": skipped,
        "crossings": {"count": 0, "listed": []},
        "unjoined": {"count": 0, "listed": []},
        "checked": true,
    }))
}

fn line_generate(s: &mut Session, p: &Value) -> Result<Value> {
    let given = |k: &str| p.get(k).is_some_and(|v| !v.is_null());
    if given("size") && given("divisions") {
        return Err(EngineError::Params("give `size` or `divisions`, not both: divisions replace the size".into()));
    }
    let p = &super::sizes::sized(s, p);
    let design = s.design.clone().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let name = p.get("sketch").and_then(Value::as_str).ok_or_else(|| EngineError::param("sketch", ProblemKind::Required))?;
    let all = design.sketch_curves()?;
    let sketch = find_sketch(&all, name)?;
    // The members are tagged by the sketch's name: two sketches of one name would share them.
    let namesakes = all.iter().filter(|o| o.name == sketch.name).count();
    if namesakes > 1 {
        return Err(EngineError::Params(format!(
            "{namesakes} sketches are named `{}`; their members would share their tags: rename the sketch so its name is its own",
            sketch.name
        )));
    }
    if design.body(&sketch.name).is_some() {
        return Err(EngineError::Params(format!(
            "the design has a body named `{}` too; rename the sketch so its members are told apart from the body",
            sketch.name
        )));
    }
    let curves = chosen(sketch, p)?;
    // The parameters are checked before anything is done, a run that only retires members too.
    let kind = kind_of(p)?;
    let quadratic = matches!(kind, ElementKind::Beam3 | ElementKind::Rod3);
    let divisions = match p.get("divisions").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(
            v.as_u64()
                .and_then(|n| usize::try_from(n).ok())
                .filter(|n| (1..=MAX_LINE_DIVISIONS).contains(n))
                .ok_or_else(|| EngineError::Params(format!("`divisions` must be a whole number from 1 to {MAX_LINE_DIVISIONS}")))?,
        ),
    };
    let max_elements = super::mesh::optional_count(p, "max_elements", DEFAULT_MAX_ELEMENTS, 1..=MAX_ELEMENTS as u64)? as u64;
    let given_size = match p.get("size").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(v.as_f64().filter(|v| *v > 0.0 && v.is_finite()).ok_or_else(|| super::wrong(p, "size", ProblemKind::NotPositive))?),
    };
    // No drawn curve left: a run that only retires the members the sketch had, else an error there.
    if curves.is_empty() {
        return retire_all(s, sketch, kind);
    }

    // Ends, and the extent of the curves (eight spans each, so arcs and splines count).
    let mut ends: Vec<[[f64; 3]; 2]> = Vec::with_capacity(curves.len());
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for c in &curves {
        let pts = c.points(8)?;
        for q in &pts {
            for k in 0..3 {
                lo[k] = lo[k].min(q[k]);
                hi[k] = hi[k].max(q[k]);
            }
        }
        let (Some(a), Some(b)) = (pts.first(), pts.last()) else {
            return Err(EngineError::Params(format!("curve `{}` has no points", c.id)));
        };
        ends.push([*a, *b]);
    }
    let diagonal = dist(lo, hi);
    let longest_curve = curves.iter().map(|c| c.length).fold(0.0, f64::max);
    let extent = diagonal.max(longest_curve);
    if !(extent > 0.0 && extent.is_finite()) {
        return Err(EngineError::Params("the curves have no extent".into()));
    }
    let tol = (JOIN * extent).max(fieldcraft_model::units::min_geometry_length());
    // 1/25 of the bounding box's diagonal, as the parameter says; a curve with no box (a straight
    // line's box is the line) falls back to its length.
    let size = given_size.unwrap_or_else(|| DEFAULT_RELATIVE_SIZE * if diagonal > 0.0 && diagonal.is_finite() { diagonal } else { extent });

    // New labels go above every label the model has now: a node or element removed below is
    // never given to another place, so a set that named it does not move silently.
    let mut next_node = s.model.nodes().keys().next_back().copied().unwrap_or(0);
    let mut next_element = s.model.elements().keys().next_back().copied().unwrap_or(0);

    // The elements these curves had are replaced; the sketch's other curves keep theirs.
    let body = sketch.name.clone();
    let edge = |id: &str| GeometryRef::new(body.clone(), Entity::Edge(id.to_string())).map_err(EngineError::from);
    let mut old_tags: Vec<u32> = Vec::new();
    for c in &curves {
        old_tags.extend(s.model.classification().tags_selected_by(&edge(&c.id)?));
    }
    // A whole sketch meshed again also drops the members of curves it no longer has (deleted
    // since), so no set finds them; a run that lists its curves replaces those alone.
    if p.get("curves").is_none_or(Value::is_null) {
        let live: BTreeSet<&str> = sketch.curves.iter().map(|c| c.id.as_str()).collect();
        for l in s.model.body_elements(&body) {
            if let Some(r) = s.model.classification().elements().get(&l).and_then(|t| t.region)
                && !old_tags.contains(&r)
                && s.model.classification().entity(r).is_some_and(|g| matches!(&g.entity, Entity::Edge(id) if !live.contains(id.as_str())))
            {
                old_tags.push(r);
            }
        }
    }
    let old: Vec<u32> =
        s.model.classification().elements().iter().filter(|(_, t)| t.region.is_some_and(|r| old_tags.contains(&r))).map(|(l, _)| *l).collect();
    let mut freed: Vec<u32> = Vec::new();
    for l in &old {
        if let Some(e) = s.model.element(*l) {
            freed.extend(e.nodes.iter().copied());
        }
        s.model.remove_element(*l)?;
    }
    freed.sort_unstable();
    freed.dedup();
    // The vertices the freed nodes stood for, by place: a joint rebuilt there keeps its name,
    // whatever order the curves are given in.
    let mut old_vertices: Vec<([f64; 3], String)> = Vec::new();
    for n in &freed {
        let vertex = s.model.classification().nodes().get(n).and_then(|t| s.model.classification().entity(*t)).and_then(|g| match &g.entity {
            Entity::Vertex(name) if g.body == body && !name.is_empty() => Some(name.clone()),
            _ => None,
        });
        if let (Some(name), Some(node)) = (vertex, s.model.node(*n)) {
            old_vertices.push((node.xyz, name));
        }
    }
    s.model.remove_unused_nodes(&freed);
    // Freed nodes another member still uses: a branch meshed later that ended on one of these
    // curves took its node there, untagged. They stay joints, so the curve meshed again keeps
    // the branch joined.
    let survivors: BTreeSet<u32> = freed.iter().copied().filter(|n| s.model.node(*n).is_some()).collect();
    let old_vertex_xyz: Vec<[f64; 3]> = old_vertices.iter().map(|(x, _)| *x).collect();
    let mut old_vertex_grid = Grid::new(tol);
    for (i, x) in old_vertex_xyz.iter().enumerate() {
        old_vertex_grid.insert(*x, i);
    }

    // The nodes of the sketch's other members, which an end may meet, and the curves they are on.
    let kept_elements = s.model.body_elements(&body);
    let kept: Vec<(u32, [f64; 3])> = kept_elements
        .iter()
        .filter_map(|l| s.model.element(*l))
        .flat_map(|e| e.nodes.iter().copied())
        .collect::<BTreeSet<u32>>()
        .into_iter()
        .filter_map(|n| s.model.node(n).map(|node| (n, node.xyz)))
        .collect();
    let kept_xyz: Vec<[f64; 3]> = kept.iter().map(|(_, x)| *x).collect();
    let mut kept_grid = Grid::new(tol);
    for (i, x) in kept_xyz.iter().enumerate() {
        kept_grid.insert(*x, i);
    }
    let kept_ids: BTreeSet<&str> = kept_elements
        .iter()
        .filter_map(|l| s.model.classification().elements().get(l))
        .filter_map(|t| t.region)
        .filter_map(|r| s.model.classification().entity(r))
        .filter_map(|g| match &g.entity {
            Entity::Edge(id) => Some(id.as_str()),
            _ => None,
        })
        .collect();
    let chosen_ids: BTreeSet<&str> = curves.iter().map(|c| c.id.as_str()).collect();
    let kept_curves: Vec<&SketchCurve> =
        sketch.curves.iter().filter(|c| kept_ids.contains(c.id.as_str()) && !chosen_ids.contains(c.id.as_str())).collect();
    // The nodes and elements of each kept member, by its curve.
    let mut kept_curve_nodes: BTreeMap<String, BTreeSet<u32>> = BTreeMap::new();
    let mut kept_curve_elements: BTreeMap<String, Vec<u32>> = BTreeMap::new();
    for l in &kept_elements {
        let id =
            s.model.classification().elements().get(l).and_then(|t| t.region).and_then(|r| s.model.classification().entity(r)).and_then(|g| match &g
                .entity
            {
                Entity::Edge(id) => Some(id.clone()),
                _ => None,
            });
        if let (Some(id), Some(e)) = (id, s.model.element(*l)) {
            kept_curve_nodes.entry(id.clone()).or_default().extend(e.nodes.iter().copied());
            kept_curve_elements.entry(id).or_default().push(*l);
        }
    }

    // Joints: the curves' ends, one per place. Each is named after the vertex a freed node
    // there stood for, else the first curve end there in the sketch's order, and knows the
    // existing node it lies on, if any.
    let mut joints: Vec<[f64; 3]> = Vec::new();
    let mut joint_names: Vec<String> = Vec::new();
    let mut joint_nodes: Vec<Option<u32>> = Vec::new();
    let mut grid = Grid::new(tol);
    let mut curve_ends: Vec<[usize; 2]> = Vec::with_capacity(curves.len());
    let mut shared = 0usize;
    for (c, e) in curves.iter().zip(&ends) {
        let mut pair = [0usize; 2];
        for (k, (x, tag)) in [(e[0], "start"), (e[1], "end")].into_iter().enumerate() {
            let j = match grid.near(x, &joints) {
                Some(j) => {
                    if !(c.closed && k == 1) {
                        shared += 1;
                    }
                    j
                }
                None => {
                    let j = joints.len();
                    joints.push(x);
                    let was = old_vertex_grid.near(x, &old_vertex_xyz).and_then(|i| old_vertices.get(i)).map(|(_, name)| name.clone());
                    joint_names.push(was.unwrap_or_else(|| format!("{}.{tag}", c.id)));
                    joint_nodes.push(kept_grid.near(x, &kept_xyz).and_then(|i| kept.get(i)).map(|(n, _)| *n));
                    grid.insert(x, j);
                    j
                }
            };
            if let Some(slot) = pair.get_mut(k) {
                *slot = j;
            }
        }
        curve_ends.push(pair);
    }
    let end_joints = joints.len();

    // The ends of the sketch's other members are joints too: a curve meshed again is split where
    // one of them meets it, as when they were meshed together.
    for (n, x) in &kept {
        let at_vertex = s
            .model
            .classification()
            .nodes()
            .get(n)
            .and_then(|t| s.model.classification().entity(*t))
            .is_some_and(|g| g.body == body && matches!(g.entity, Entity::Vertex(_)));
        if (at_vertex || survivors.contains(n)) && !joint_nodes.contains(&Some(*n)) {
            let j = joints.len();
            joints.push(*x);
            joint_names.push(String::new());
            joint_nodes.push(Some(*n));
            grid.insert(*x, j);
        }
    }

    let mut checked = true;
    let mut work: u64 = 0;
    // An end of these curves on the interior of a member kept from before: sharing a node there
    // would need that member meshed again, so it is reported, not joined. Each kept member is
    // checked on its own: an end on one member's node may still lie between another's.
    let mut unjoined: Vec<Value> = Vec::new();
    let mut unjoined_count = 0usize;
    // Every unjoined end, by the kept curve it lies on: no crossing too.
    let mut unjoined_at: Vec<(usize, [f64; 3])> = Vec::new();
    'kept: for (j, x) in joints.iter().enumerate().take(end_joints) {
        let on = joint_nodes.get(j).copied().flatten();
        for (ki, k) in kept_curves.iter().enumerate() {
            if on.is_some_and(|n| kept_curve_nodes.get(&k.id).is_some_and(|nodes| nodes.contains(&n))) {
                continue;
            }
            if work > CHECK_WORK {
                checked = false;
                break 'kept;
            }
            if let Some((along, d)) = closest(k, *x, &mut work)?
                && d <= tol
                && along > tol
                && along < k.length - tol
            {
                unjoined_count += 1;
                unjoined_at.push((curves.len() + ki, *x));
                if unjoined.len() < MAX_LISTED {
                    unjoined.push(json!({"curve": k.id, "at": x}));
                }
            }
        }
    }

    // T-junctions: a joint on another curve's interior splits it there.
    let mut stations: Vec<Vec<Station>> = curve_ends.iter().zip(&curves).map(|(e, c)| vec![(0.0, e[0]), (c.length, e[1])]).collect();
    let mut splits = 0usize;
    'joints: for (j, x) in joints.iter().enumerate() {
        for (ci, c) in curves.iter().enumerate() {
            if curve_ends.get(ci).is_some_and(|e| e.contains(&j)) {
                continue;
            }
            if work > CHECK_WORK {
                checked = false;
                break 'joints;
            }
            if let Some((along, d)) = closest(c, *x, &mut work)?
                && d <= tol
                && along > tol
                && along < c.length - tol
                && let Some(st) = stations.get_mut(ci)
            {
                st.push((along, j));
                splits += 1;
                // Every piece takes an element: the pieces alone may pass the cap.
                if (splits as u64).saturating_add(curves.len() as u64) > max_elements {
                    return Err(EngineError::Params(format!(
                        "the curves would take more than {} elements, more than `max_elements` ({max_elements})",
                        splits.saturating_add(curves.len()).saturating_sub(1)
                    )));
                }
            }
        }
    }
    // A search cut short inside its last curve.
    if work > CHECK_WORK {
        checked = false;
    }
    for st in &mut stations {
        st.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    }

    // How many elements each piece between stations takes.
    let mut spans: Vec<Vec<(f64, f64, usize, usize, usize)>> = Vec::with_capacity(curves.len());
    let mut total: u64 = 0;
    for (ci, c) in curves.iter().enumerate() {
        let st = stations.get(ci).map(Vec::as_slice).unwrap_or_default();
        let mut out = Vec::with_capacity(st.len().saturating_sub(1));
        for w in st.windows(2) {
            let ((s0, j0), (s1, j1)) = (w[0], w[1]);
            let length = s1 - s0;
            let n = match divisions {
                Some(n) => n,
                None => {
                    let n = libm::ceil(length / size);
                    if !(n.is_finite() && n <= MAX_LINE_DIVISIONS as f64) {
                        return Err(EngineError::Params(format!(
                            "curve `{}` would take more than {MAX_LINE_DIVISIONS} elements at this size; give a larger `size`",
                            c.id
                        )));
                    }
                    (n as usize).max(1)
                }
            };
            out.push((s0, s1, j0, j1, n));
        }
        // A closed curve takes at least three elements across all its pieces: fewer would join a
        // node to itself or fold back onto one chord. The piece with the longest elements takes
        // each one more.
        if c.closed {
            let mut sum: usize = out.iter().map(|x| x.4).sum();
            while sum < CLOSED_MIN {
                let Some(piece) = out.iter_mut().max_by(|a, b| ((a.1 - a.0) / a.4 as f64).total_cmp(&((b.1 - b.0) / b.4 as f64))) else { break };
                piece.4 += 1;
                sum += 1;
            }
        }
        total = total.saturating_add(out.iter().map(|x| x.4 as u64).sum::<u64>());
        spans.push(out);
    }
    if total > max_elements {
        return Err(EngineError::Params(format!("the curves would take {total} elements, more than `max_elements` ({max_elements})")));
    }
    if total > MAX_ELEMENTS.saturating_sub(s.model.elements().len()) as u64 {
        return Err(EngineError::Params(format!("{total} more elements would pass the model's limit of {MAX_ELEMENTS}")));
    }
    let per: usize = if quadratic { 2 } else { 1 };
    // The nodes made: joints on no existing node, and each piece's inner nodes.
    let new_joints = joint_nodes.iter().filter(|n| n.is_none()).count() as u64;
    let inner: u64 = spans.iter().flatten().map(|x| x.4.saturating_mul(per).saturating_sub(1) as u64).sum();
    let new_nodes = new_joints.saturating_add(inner);
    if new_nodes > MAX_NODES.saturating_sub(s.model.nodes().len()) as u64 {
        return Err(EngineError::Params(format!("{new_nodes} more nodes would pass the model's limit of {MAX_NODES}")));
    }

    // A reference point's label is a node label too (a deck writes it as a node): skip them.
    let reserved: BTreeSet<u32> = s.model.reference_points().values().map(|r| r.label).collect();
    let mut new_node = |s: &mut Session, xyz: [f64; 3]| -> Result<u32> {
        next_node = next_node.checked_add(1).ok_or_else(|| EngineError::Params("node labels exhausted".into()))?;
        // At most one step per reserved label.
        while reserved.contains(&next_node) {
            next_node = next_node.checked_add(1).ok_or_else(|| EngineError::Params("node labels exhausted".into()))?;
        }
        s.model.set_node(next_node, xyz)?;
        Ok(next_node)
    };
    let mut nodes_made = 0usize;
    let mut joint_label: Vec<u32> = Vec::with_capacity(joints.len());
    for (j, x) in joints.iter().enumerate() {
        match joint_nodes.get(j).copied().flatten() {
            Some(n) => joint_label.push(n),
            None => {
                let n = new_node(s, *x)?;
                nodes_made += 1;
                let name = joint_names.get(j).cloned().unwrap_or_default();
                let tag = s.model.geometry_tag(&GeometryRef::new(body.clone(), Entity::Vertex(name))?)?;
                s.model.tag_node(n, tag)?;
                joint_label.push(n);
            }
        }
    }
    let joint = |j: usize| joint_label.get(j).copied().ok_or_else(|| EngineError::Params("internal: a joint has no node".into()));

    let mut elements: Vec<u32> = Vec::new();
    let mut chords: Vec<Chord> = Vec::new();
    let (mut shortest, mut longest) = (f64::INFINITY, 0.0f64);
    for (ci, (c, pieces)) in curves.iter().zip(&spans).enumerate() {
        let tag = s.model.geometry_tag(&edge(&c.id)?)?;
        for &(s0, s1, j0, j1, n) in pieces {
            let steps = n * per;
            // The piece's nodes (even points) and the middles between them (odd points), in one
            // walk along the curve.
            let halves: Vec<f64> = (0..=2 * steps).map(|k| s0 + (s1 - s0) * k as f64 / (2 * steps) as f64).collect();
            let points = along(c, &halves)?;
            // Stations of the piece: its ends are its joints' nodes.
            let mut labels: Vec<u32> = Vec::with_capacity(steps + 1);
            let mut at: Vec<[f64; 3]> = Vec::with_capacity(steps + 1);
            for k in 0..=steps {
                let label = if k == 0 {
                    joint(j0)?
                } else if k == steps {
                    joint(j1)?
                } else {
                    let x = points.get(2 * k).copied().ok_or_else(|| EngineError::Params(format!("curve `{}` gave too few points", c.id)))?;
                    if at.last().is_some_and(|q| *q == x) {
                        return Err(EngineError::Params(format!("curve `{}` is divided too finely for its coordinates", c.id)));
                    }
                    nodes_made += 1;
                    new_node(s, x)?
                };
                let x = s.model.node(label).map(|node| node.xyz).ok_or_else(|| EngineError::Params(format!("node {label} is missing")))?;
                labels.push(label);
                at.push(x);
            }
            for e in 0..n {
                let (a, b) = (e * per, (e + 1) * per);
                let (Some(&la), Some(&lb)) = (labels.get(a), labels.get(b)) else { continue };
                let mut element_nodes = vec![la, lb];
                if quadratic && let Some(&lm) = labels.get(a + 1) {
                    element_nodes.push(lm);
                }
                if la == lb {
                    return Err(EngineError::Params(format!("curve `{}` would join node {la} to itself: divide it into more elements", c.id)));
                }
                next_element = next_element.checked_add(1).ok_or_else(|| EngineError::Params("element labels exhausted".into()))?;
                s.model.set_element(next_element, kind, element_nodes)?;
                s.model.tag_element(next_element, tag)?;
                elements.push(next_element);
                if let (Some(xa), Some(xb)) = (at.get(a), at.get(b)) {
                    let l = dist(*xa, *xb);
                    shortest = shortest.min(l);
                    longest = longest.max(l);
                }
            }
            for k in 0..steps {
                let (Some(&a), Some(&b), Some(&la), Some(&lb)) = (at.get(k), at.get(k + 1), labels.get(k), labels.get(k + 1)) else { continue };
                let Some(&middle) = points.get(2 * k + 1) else { continue };
                let span = [halves.get(2 * k).copied().unwrap_or(s0), halves.get(2 * k + 2).copied().unwrap_or(s1)];
                chords.push(Chord { a, b, curve: ci, nodes: [la, lb], span, middle, off: stray(span[1] - span[0], a, b), kept: false });
            }
        }
    }

    // The sides of the members kept from before are chords too, after the curves meshed now
    // (numbered from `curves.len()`), so a curve meshed now that crosses one is reported as when
    // they are meshed together. Two kept members are not checked against each other.
    let mut tested: u64 = 0;
    let mut known_curves: Vec<&SketchCurve> = curves.clone();
    'kept_chords: for (ki, k) in kept_curves.iter().enumerate() {
        known_curves.push(*k);
        for l in kept_curve_elements.get(&k.id).map(Vec::as_slice).unwrap_or_default() {
            let Some(e) = s.model.element(*l) else { continue };
            // A quadratic member's sides run from its ends to its middle node.
            let sides = match e.nodes.as_slice() {
                [a, b] => vec![[*a, *b]],
                [a, b, m] => vec![[*a, *m], [*m, *b]],
                _ => Vec::new(),
            };
            for nodes in sides {
                if tested > CHECK_WORK {
                    checked = false;
                    break 'kept_chords;
                }
                let (Some(a), Some(b)) = (s.model.node(nodes[0]), s.model.node(nodes[1])) else { continue };
                let (a, b) = (a.xyz, b.xyz);
                chords.push(kept_chord(k, curves.len() + ki, nodes, [a, b], tol, &mut tested)?);
            }
        }
    }

    // Crossings: chords of the curves within their allowance of each other are candidates,
    // confirmed on the curves themselves (`confirm`). Chords that share a node are candidates
    // only when one is curved: two straight chords from one node meet only there. Two curves may
    // cross more than once, so every candidate pair is confirmed, and a place already found for
    // the two curves (from a neighbouring pair of chords) is counted once. An end listed in
    // `unjoined` is not a crossing too.
    let mut crossings: Vec<Value> = Vec::new();
    let mut crossing_count = 0usize;
    let mut seen: BTreeMap<(usize, usize), Vec<[f64; 3]>> = BTreeMap::new();
    let mut order: Vec<usize> = (0..chords.len()).collect();
    let reach = |i: usize| chords.get(i).map_or(0.0, |c| c.off) + tol;
    let low = |i: usize| chords.get(i).map_or(0.0, |c| c.a[0].min(c.b[0]) - reach(i));
    let high = |i: usize| chords.get(i).map_or(0.0, |c| c.a[0].max(c.b[0]) + reach(i));
    order.sort_by(|a, b| low(*a).total_cmp(&low(*b)).then(a.cmp(b)));
    let mut active: Vec<usize> = Vec::new();
    'sweep: for &i in &order {
        active.retain(|&k| high(k) >= low(i));
        let Some(first) = chords.get(i) else { continue };
        for &k in &active {
            tested += 1;
            if tested > CHECK_WORK {
                checked = false;
                break 'sweep;
            }
            let Some(second) = chords.get(k) else { continue };
            if first.curve == second.curve || (first.kept && second.kept) {
                continue;
            }
            let pair = (first.curve.min(second.curve), first.curve.max(second.curve));
            let common = first.nodes.iter().find(|n| second.nodes.contains(n)).copied();
            if common.is_some() && first.off <= tol && second.off <= tol {
                continue;
            }
            let (d, _) = segments(first.a, first.b, second.a, second.b);
            if d > first.off + second.off + tol {
                continue;
            }
            let joint_at = common.and_then(|n| s.model.node(n)).map(|node| node.xyz);
            match confirm(&known_curves, first, second, joint_at, tol, &mut tested)? {
                Confirmed::At(places) => {
                    let known = seen.entry(pair).or_default();
                    for at in places {
                        // Found already from a neighbouring pair of chords, or an unjoined end.
                        if known.iter().any(|x| dist(*x, at) <= tol) || unjoined_at.iter().any(|(k, x)| *k == pair.1 && dist(*x, at) <= tol) {
                            continue;
                        }
                        known.push(at);
                        crossing_count += 1;
                        if crossings.len() < MAX_LISTED {
                            let id = |i: usize| known_curves.get(i).map_or("", |c| c.id.as_str());
                            crossings.push(json!({"curves": [id(pair.0), id(pair.1)], "at": at}));
                        }
                    }
                }
                Confirmed::Apart => {}
                Confirmed::Unsure => checked = false,
            }
        }
        active.push(i);
    }

    let approximate: Vec<&str> = curves.iter().filter(|c| !c.exact).map(|c| c.id.as_str()).collect();
    let skipped: Vec<Value> = sketch.skipped.iter().map(|k| json!({"curve": k.curve, "why": k.why})).collect();
    Ok(json!({
        "sketch": sketch.name,
        "kind": kind.name(),
        "size": size,
        "elements": elements.len(),
        "nodes": nodes_made,
        "curves": curves.len(),
        "joints": shared,
        "splits": splits,
        "shortest": if shortest.is_finite() { shortest } else { 0.0 },
        "longest": longest,
        "approximate": approximate,
        "skipped": skipped,
        "crossings": {"count": crossing_count, "listed": crossings},
        "unjoined": {"count": unjoined_count, "listed": unjoined},
        "checked": checked,
        "replaced": old.len(),
    }))
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use crate::Session;

    /// The design SolidCraft's `commands` build, opened.
    fn design(commands: serde_json::Value) -> (crate::tests::TempDir, Session) {
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, s)
    }

    /// A portal frame 3000 wide and 4000 tall, its beam meeting each column at a shared corner,
    /// and a brace from the left foot to the middle of the beam (a T-junction there).
    fn portal() -> (crate::tests::TempDir, Session) {
        design(json!([
            {"command": "sketch.create", "params": {"plane": "XZ", "name": "Frame"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [0, 4000], [3000, 4000], [3000, 0]]}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [1500, 4000]]}},
            {"command": "sketch.finish", "params": {}},
        ]))
    }

    fn mesh(s: &mut Session, params: serde_json::Value) -> serde_json::Value {
        s.execute("mesh.line.generate", &params).unwrap()
    }

    #[test]
    fn a_portal_frame_is_meshed_joined_at_its_corners_and_the_brace() {
        let (_dir, mut s) = portal();
        // The default display system is millimetres: 1 m elements.
        let r = mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        assert_eq!(r["curves"], 4, "{r}");
        assert_eq!(r["kind"], "beam2");
        // Columns 4 + 4, the beam split by the brace into 2 + 2, the brace √(1.5² + 4²) = 4.27 m: 5.
        assert_eq!(r["elements"], 4 + 4 + 2 + 2 + 5, "{r}");
        assert_eq!(r["splits"], 1, "{r}");
        assert_eq!(r["crossings"]["count"], 0, "{r}");
        assert_eq!(r["checked"], true);
        // Nodes: 3 + 3 inside the columns, 1 + 1 inside the beam's halves, 4 inside the brace,
        // and the five joints (two feet, two corners, the brace's top).
        assert_eq!(r["nodes"], 3 + 3 + 1 + 1 + 4 + 5, "{r}");
        assert_eq!(s.model.elements().len(), 17);
        // One connected frame: every element reaches every other through shared nodes.
        let mut reached = std::collections::BTreeSet::from([*s.model.elements().keys().next().unwrap()]);
        loop {
            let nodes: std::collections::BTreeSet<u32> = reached.iter().flat_map(|l| s.model.element(*l).unwrap().nodes.clone()).collect();
            let more: Vec<u32> = s
                .model
                .elements()
                .iter()
                .filter(|(l, e)| !reached.contains(l) && e.nodes.iter().any(|n| nodes.contains(n)))
                .map(|(l, _)| *l)
                .collect();
            if more.is_empty() {
                break;
            }
            reached.extend(more);
        }
        assert_eq!(reached.len(), 17);
        // On the XZ plane.
        assert!(s.model.nodes().values().all(|n| n.xyz[1].abs() < 1e-12));
    }

    #[test]
    fn quadratic_members_put_their_middle_node_on_the_arc() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [-1000, 0], "through": [0, 1000], "end": [1000, 0]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let r = mesh(&mut s, json!({"sketch": "Arch", "kind": "beam3", "divisions": 6}));
        assert_eq!((r["elements"].as_u64(), r["nodes"].as_u64()), (Some(6), Some(13)), "{r}");
        for n in s.model.nodes().values() {
            let radius = (n.xyz[0] * n.xyz[0] + n.xyz[1] * n.xyz[1]).sqrt();
            assert!((radius - 1.0).abs() < 1e-12, "{n:?}");
        }
        // Each middle node halves its element's arc: equal distances to both ends.
        for e in s.model.elements().values() {
            let x = |i: usize| s.model.node(e.nodes[i]).unwrap().xyz;
            let d = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
            assert!((d(x(0), x(2)) - d(x(2), x(1))).abs() < 1e-12, "{e:?}");
        }
    }

    #[test]
    fn meshing_again_replaces_the_curves_elements_and_sets_follow() {
        let (_dir, mut s) = portal();
        mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        s.execute("model.set.create", &json!({"name": "beam", "geometry": [{"body": "Frame", "edge": "l2"}]})).unwrap();
        assert_eq!(s.model.resolve_set("beam").unwrap().elements.len(), 4);
        let r = mesh(&mut s, json!({"sketch": "Frame", "curves": ["l2"], "size": 500}));
        // The beam's two halves at 0.5 m: 3 + 3; the other curves keep their 13 elements.
        assert_eq!(r["elements"], 6, "{r}");
        assert_eq!(r["replaced"], 4, "{r}");
        assert_eq!(s.model.elements().len(), 13 + 6);
        // Split again at the brace's top, which the brace's own elements hold.
        assert_eq!(r["splits"], 1, "{r}");
        assert_eq!(s.model.resolve_set("beam").unwrap().elements.len(), 6);
        // No node was left behind, and the beam still meets both corners and the brace.
        let used: std::collections::BTreeSet<u32> = s.model.elements().values().flat_map(|e| e.nodes.clone()).collect();
        assert_eq!(used.len(), s.model.nodes().len());
    }

    #[test]
    fn crossing_curves_are_reported_not_joined() {
        let x = json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "X"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [1000, 1000]]}},
            {"command": "sketch.line", "params": {"points": [[0, 1000], [1000, 0]]}},
            {"command": "sketch.finish", "params": {}},
        ]);
        let (_dir, mut s) = design(x.clone());
        let r = mesh(&mut s, json!({"sketch": "X", "kind": "rod2", "divisions": 3}));
        assert_eq!(r["crossings"]["count"], 1, "{r}");
        let at = &r["crossings"]["listed"][0]["at"];
        assert!((at[0].as_f64().unwrap() - 500.0).abs() < 1e-6 && (at[1].as_f64().unwrap() - 500.0).abs() < 1e-6, "{r}");
        assert_eq!(r["joints"], 0, "{r}");
        // Meshed in two runs (#1580): the second curve's middle node falls on the first's, and is
        // still its own, the crossing with the member kept from the first run listed.
        let (_dir, mut s) = design(x);
        let first = mesh(&mut s, json!({"sketch": "X", "curves": ["l1"], "divisions": 2}));
        assert_eq!(first["crossings"]["count"], 0, "{first}");
        let second = mesh(&mut s, json!({"sketch": "X", "curves": ["l2"], "divisions": 2}));
        assert_eq!(second["crossings"]["count"], 1, "{second}");
        assert_eq!(second["crossings"]["listed"][0]["curves"], json!(["l2", "l1"]), "{second}");
        assert_eq!(s.model.nodes().len(), 6, "two curves of two elements: 3 nodes each, none shared");
    }

    /// Elements as sorted node lists, for finding two on the same nodes.
    fn distinct_elements(s: &Session) -> bool {
        let mut seen = std::collections::BTreeSet::new();
        s.model.elements().values().all(|e| {
            let mut n = e.nodes.clone();
            n.sort_unstable();
            seen.insert(n)
        })
    }

    /// The vertex names of the nodes, by place.
    fn vertices(s: &Session) -> std::collections::BTreeSet<String> {
        let c = s.model.classification();
        c.nodes()
            .values()
            .filter_map(|t| c.entity(*t))
            .filter_map(|g| match &g.entity {
                fieldcraft_model::Entity::Vertex(name) => Some(name.clone()),
                _ => None,
            })
            .collect()
    }

    /// A circle split by a joint away from its start still takes three elements, not two on one
    /// chord.
    #[test]
    fn a_closed_curve_split_at_a_joint_keeps_three_elements() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Ring"}},
            {"command": "sketch.circle.center", "params": {"center": [0, 0], "radius": 1000}},
            {"command": "sketch.line", "params": {"points": [[-2000, 0], [-1000, 0]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let r = mesh(&mut s, json!({"sketch": "Ring", "divisions": 1}));
        assert_eq!(r["elements"], 3 + 1, "{r}");
        assert!(distinct_elements(&s), "{r}");
    }

    /// An end on the interior of a free-form curve splits it, as on a line.
    #[test]
    fn a_joint_on_a_spline_splits_it() {
        let spline = json!({"command": "sketch.spline.control_point", "params": {"points": [[0, 0], [1000, 0], [2000, 1000], [3000, 3000]]}});
        let commands =
            json!([{"command": "sketch.create", "params": {"plane": "XY", "name": "S"}}, spline, {"command": "sketch.finish", "params": {}}]);
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let alone = fieldcraft_geometry::open_design(&bytes).unwrap();
        let curve = &alone.sketch_curves().unwrap()[0].curves[0];
        assert!(matches!(curve.pieces.as_slice(), [fieldcraft_geometry::Piece::FreeForm { .. }]), "{:?}", curve.pieces);
        let x = curve.point_at(curve.length / 3.0).unwrap();
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "S"}},
            spline,
            {"command": "sketch.line", "params": {"points": [[x[0], x[1] - 1000.0], [x[0], x[1]]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let r = mesh(&mut s, json!({"sketch": "S", "divisions": 2}));
        assert_eq!(r["splits"], 1, "{r}");
        assert_eq!(r["checked"], true, "{r}");
        assert_eq!(r["elements"], 2 + 2 + 2, "{r}");
    }

    /// A line whose chord passes near an arc's chord but not the arc is no crossing; a line that
    /// crosses an arc it shares an end with is one, at the true point.
    #[test]
    fn crossings_are_confirmed_on_the_curves() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [-1000, 0], "through": [0, 1000], "end": [1000, 0]}},
            {"command": "sketch.line", "params": {"points": [[-100, 100], [100, 100]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let r = mesh(&mut s, json!({"sketch": "Arch", "divisions": 1}));
        assert_eq!((r["crossings"]["count"].as_u64(), r["checked"].as_bool()), (Some(0), Some(true)), "{r}");

        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [-1000, 0], "through": [0, 1000], "end": [1000, 0]}},
            {"command": "sketch.line", "params": {"points": [[-1000, 0], [1000, 2000]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let r = mesh(&mut s, json!({"sketch": "Arch", "divisions": 1}));
        assert_eq!(r["crossings"]["count"], 1, "{r}");
        let at = &r["crossings"]["listed"][0]["at"];
        assert!(at[0].as_f64().unwrap().abs() < 1e-3 && (at[1].as_f64().unwrap() - 1000.0).abs() < 1e-3, "{r}");
    }

    /// Two curves that cross twice are two crossings, each listed where it is: from many pairs
    /// of chords, and from one pair whose chords each span a whole curve.
    #[test]
    fn curves_crossing_twice_list_both_crossings() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [-1000, 0], "through": [0, 1000], "end": [1000, 0]}},
            {"command": "sketch.line", "params": {"points": [[-2000, 500], [2000, 500]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        for divisions in [8, 1] {
            let r = mesh(&mut s, json!({"sketch": "Arch", "divisions": divisions}));
            assert_eq!(r["crossings"]["count"], 2, "{divisions}: {r}");
            // At x = ±√(1000² − 500²) ≈ ±866 on y = 500.
            let mut xs: Vec<f64> = (0..2).map(|i| r["crossings"]["listed"][i]["at"][0].as_f64().unwrap()).collect();
            xs.sort_by(f64::total_cmp);
            let x = (1000.0f64.powi(2) - 500.0f64.powi(2)).sqrt();
            assert!((xs[0] + x).abs() < 1.0 && (xs[1] - x).abs() < 1.0, "{divisions}: {r}");
        }
        // Two crossings close together, on two chords of the arc that both reach the first: the
        // arc in two elements meeting at (0, 1000), the line in one, crossing at x = ±173.7.
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [-1000, 0], "through": [0, 1000], "end": [1000, 0]}},
            {"command": "sketch.line", "params": {"points": [[-300, 984.8], [300, 984.8]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let r = mesh(&mut s, json!({"sketch": "Arch", "size": 1600}));
        assert_eq!(r["elements"], 3, "{r}");
        assert_eq!(r["crossings"]["count"], 2, "{r}");
        let mut xs: Vec<f64> = (0..2).map(|i| r["crossings"]["listed"][i]["at"][0].as_f64().unwrap()).collect();
        xs.sort_by(f64::total_cmp);
        let x = (1000.0f64.powi(2) - 984.8f64.powi(2)).sqrt();
        assert!((xs[0] + x).abs() < 1.0 && (xs[1] - x).abs() < 1.0, "{r}");
    }

    /// The curves' order changes no vertex name, and a remesh gives no removed label to a new
    /// node or element.
    #[test]
    fn names_and_labels_do_not_depend_on_order_or_reuse() {
        let (_dir, mut s) = portal();
        mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        let names = vertices(&s);
        let (_dir2, mut t) = portal();
        mesh(&mut t, json!({"sketch": "Frame", "curves": ["l4", "l3", "l2", "l1"], "size": 1000}));
        assert_eq!(vertices(&t), names);

        let (top_node, top_element) = (*s.model.nodes().keys().next_back().unwrap(), *s.model.elements().keys().next_back().unwrap());
        mesh(&mut s, json!({"sketch": "Frame", "curves": ["l2"], "size": 500}));
        s.execute("model.set.create", &json!({"name": "beam", "geometry": [{"body": "Frame", "edge": "l2"}]})).unwrap();
        let set = s.model.resolve_set("beam").unwrap();
        assert!(set.elements.iter().all(|e| *e > top_element), "{set:?}");
        let inner: Vec<u32> = s.model.nodes().keys().copied().filter(|n| *n > top_node).collect();
        assert_eq!(inner.len(), 4, "{inner:?}");
        assert_eq!(vertices(&s), names);
    }

    /// A new end on a member kept from before, between its nodes, is reported, not joined.
    #[test]
    fn an_end_on_a_kept_member_between_its_nodes_is_reported() {
        let (_dir, mut s) = portal();
        mesh(&mut s, json!({"sketch": "Frame", "curves": ["l2"], "size": 1000}));
        let r = mesh(&mut s, json!({"sketch": "Frame", "curves": ["l4"], "size": 1000}));
        assert_eq!(r["unjoined"]["count"], 1, "{r}");
        assert_eq!(r["unjoined"]["listed"][0]["curve"], "l2", "{r}");
        // The unjoined end is not a crossing too.
        assert_eq!(r["crossings"]["count"], 0, "{r}");
        // Meshing both again joins them.
        let r = mesh(&mut s, json!({"sketch": "Frame", "curves": ["l2", "l4"], "size": 1000}));
        assert_eq!((r["unjoined"]["count"].as_u64(), r["splits"].as_u64()), (Some(0), Some(1)), "{r}");
    }

    /// Whether the elements' nodes form one connected piece.
    fn connected(s: &Session) -> bool {
        let used: std::collections::BTreeSet<u32> = s.model.elements().values().flat_map(|e| e.nodes.clone()).collect();
        let mut reach: std::collections::BTreeSet<u32> = used.iter().take(1).copied().collect();
        for _ in 0..=s.model.elements().len() {
            let before = reach.len();
            for e in s.model.elements().values() {
                if e.nodes.iter().any(|n| reach.contains(n)) {
                    reach.extend(e.nodes.iter().copied());
                }
            }
            if reach.len() == before {
                break;
            }
        }
        reach == used
    }

    /// A branch meshed after the member it ends on took that member's node there; meshing the
    /// member again keeps the branch joined, though the node stands for no vertex.
    #[test]
    fn a_branch_on_a_member_meshed_again_stays_joined() {
        let (_dir, mut s) = portal();
        mesh(&mut s, json!({"sketch": "Frame", "curves": ["l2"], "divisions": 2}));
        let r = mesh(&mut s, json!({"sketch": "Frame", "curves": ["l4"], "size": 1000}));
        assert_eq!(r["unjoined"]["count"], 0, "{r}");
        assert!(connected(&s), "{r}");
        let r = mesh(&mut s, json!({"sketch": "Frame", "curves": ["l2"], "divisions": 2}));
        assert_eq!(r["splits"], 1, "{r}");
        assert!(connected(&s), "{r}");
    }

    /// An end on one kept member's node that lies between another kept member's nodes is
    /// reported for the other member.
    #[test]
    fn each_kept_member_is_checked_on_its_own() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "X"}},
            {"command": "sketch.line", "params": {"points": [[-1000, 0], [1000, 0]]}},
            {"command": "sketch.line", "params": {"points": [[0, -1000], [0, 1000]]}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [1000, 1000]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        // l1 has a node at the origin, l2 one element across it: a crossing with the kept l1.
        mesh(&mut s, json!({"sketch": "X", "curves": ["l1"], "divisions": 2}));
        let r = mesh(&mut s, json!({"sketch": "X", "curves": ["l2"], "divisions": 1}));
        assert_eq!(r["crossings"]["count"], 1, "{r}");
        let r = mesh(&mut s, json!({"sketch": "X", "curves": ["l3"], "divisions": 1}));
        assert_eq!(r["unjoined"]["count"], 1, "{r}");
        assert_eq!(r["unjoined"]["listed"][0]["curve"], "l2", "{r}");
        // On l1's node, between l2's: unjoined, not a crossing too.
        assert_eq!(r["crossings"]["count"], 0, "{r}");
    }

    /// A whole sketch meshed again with no drawn curve left removes the members it had; with none
    /// to remove there is nothing to mesh.
    #[test]
    fn a_sketch_with_no_curves_left_retires_its_members() {
        let (_dir, mut s) = portal();
        mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        assert!(!s.model.elements().is_empty());
        let empty = fieldcraft_geometry::SketchCurves { sketch: 0, name: "Frame".into(), curves: Vec::new(), skipped: Vec::new() };
        let r = super::retire_all(&mut s, &empty, fieldcraft_model::ElementKind::Beam2).unwrap();
        assert!(r["removed"].as_u64().unwrap() > 0 && s.model.elements().is_empty() && s.model.nodes().is_empty(), "{r}");
        assert!(super::retire_all(&mut s, &empty, fieldcraft_model::ElementKind::Beam2).is_err());
    }

    /// A node is never given a reference point's label: decks write both as nodes.
    #[test]
    fn new_nodes_skip_reference_point_labels() {
        let (_dir, mut s) = portal();
        s.model.add_reference_point("RP", fieldcraft_model::ReferencePoint { xyz: [0.0, 0.0, 9.0], label: 2 }).unwrap();
        mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        assert!(!s.model.nodes().contains_key(&2));
        assert!(s.model.nodes().contains_key(&1) && s.model.nodes().contains_key(&3));
    }

    /// Members are tagged on a body named after their sketch: opening the design again (after
    /// an edit of the sketch) finds that body and its curves, so nothing is stale and the model is
    /// of the same part. A set on a curve the sketch no longer has is stale.
    #[test]
    fn reopening_the_design_after_meshing_finds_the_sketchs_members() {
        let sketch = |brace_end: f64| {
            json!([
                {"command": "sketch.create", "params": {"plane": "XZ", "name": "Frame"}},
                {"command": "sketch.line", "params": {"points": [[0, 0], [0, 4000], [3000, 4000], [3000, 0]]}},
                {"command": "sketch.line", "params": {"points": [[0, 0], [brace_end, 4000]]}},
                {"command": "sketch.finish", "params": {}},
            ])
        };
        let bytes = fieldcraft_geometry::script_design(&sketch(1500.0).to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        for (name, geometry) in [
            ("beam", json!({"body": "Frame", "edge": "l2"})),
            ("foot", json!({"body": "Frame", "vertex": "l1.start"})),
            ("frame", json!({"body": "Frame"})),
        ] {
            s.execute("model.set.create", &json!({"name": name, "geometry": [geometry]})).unwrap();
        }
        // The brace moved along the beam, as after a sketch dimension change.
        std::fs::write(&path, fieldcraft_geometry::script_design(&sketch(1000.0).to_string()).unwrap()).unwrap();
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(r["related"], true, "{r}");
        let stale = &r["stale"];
        for k in ["mesh_bodies", "sets", "seeds", "references"] {
            assert_eq!(stale[k], json!([]), "{k}: {r}");
        }
        s.execute("model.set.create", &json!({"name": "ghost", "geometry": [{"body": "Frame", "edge": "l9"}]})).unwrap();
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(r["stale"]["sets"], json!(["ghost"]), "{r}");
    }

    /// Members of a curve the sketch no longer has go when the whole sketch is meshed again; a
    /// run that lists its curves leaves them.
    #[test]
    fn a_whole_sketch_meshed_again_drops_deleted_curves_members() {
        let (_dir, mut s) = portal();
        mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        // A member of a curve `l9` deleted from the sketch since.
        let top = *s.model.nodes().keys().next_back().unwrap();
        s.model.set_node(top + 1, [9.0, 0.0, 0.0]).unwrap();
        s.model.set_node(top + 2, [9.0, 0.0, 1.0]).unwrap();
        let stale = *s.model.elements().keys().next_back().unwrap() + 1;
        s.model.set_element(stale, fieldcraft_model::ElementKind::Beam2, vec![top + 1, top + 2]).unwrap();
        let tag = s.model.geometry_tag(&fieldcraft_model::GeometryRef::new("Frame", fieldcraft_model::Entity::Edge("l9".into())).unwrap()).unwrap();
        s.model.tag_element(stale, tag).unwrap();
        mesh(&mut s, json!({"sketch": "Frame", "curves": ["l1"], "size": 1000}));
        assert!(s.model.element(stale).is_some());
        mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        assert!(s.model.element(stale).is_none());
        assert!(s.model.node(top + 1).is_none());
    }

    /// The published schema says what the command refuses: an empty `curves`.
    #[test]
    fn the_schema_refuses_an_empty_curve_list() {
        let schema = crate::schema::json_schema(crate::cmd::forms::LINE_GENERATE);
        assert_eq!(schema["properties"]["curves"]["minItems"], 1, "{schema}");
    }

    #[test]
    fn hostile_params_never_panic() {
        let (_dir, mut s) = portal();
        for params in [
            json!({}),
            json!({"sketch": 3}),
            json!({"sketch": "Nope"}),
            json!({"sketch": "Frame", "curves": []}),
            json!({"sketch": "Frame", "curves": ["nope"]}),
            json!({"sketch": "Frame", "curves": [1]}),
            json!({"sketch": "Frame", "curves": "l1"}),
            json!({"sketch": "Frame", "kind": "hex8"}),
            json!({"sketch": "Frame", "size": 0}),
            json!({"sketch": "Frame", "size": -1}),
            json!({"sketch": "Frame", "size": "NaN"}),
            json!({"sketch": "Frame", "size": 1e-9}),
            json!({"sketch": "Frame", "divisions": 0}),
            json!({"sketch": "Frame", "divisions": 1e12}),
            json!({"sketch": "Frame", "divisions": -2}),
            json!({"sketch": "Frame", "max_elements": 0}),
            json!({"sketch": "Frame", "size": 1000, "max_elements": 3}),
            json!({"sketch": "Frame", "size": 1000, "divisions": 2}),
        ] {
            assert!(s.execute("mesh.line.generate", &params).is_err(), "{params}");
        }
        assert!(s.model.elements().is_empty() && s.model.nodes().is_empty());
        let mut none = Session::default();
        assert!(none.execute("mesh.line.generate", &json!({"sketch": "Frame"})).is_err());
    }
}
