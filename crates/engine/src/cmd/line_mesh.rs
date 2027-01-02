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
//! A body's B-rep edges are meshed the same way (`body` and `edges`), on their exact curves. Where
//! the body's shell or solid mesh already divides an edge, its nodes there are the members' nodes:
//! one member per element edge, so stiffeners share nodes with the plate they stiffen. An element
//! edge of a mesh whose edges carry no tags covers an edge only where the edge's sagitta over it
//! is within the chordal tolerance the meshers tessellate the body to by default. A closed edge
//! the mesh covers end to end starts at one of its nodes, not at the edge's CAD seam, so the
//! element edge across the seam is one member too.
//!
//! A SolidCraft frame's members (`frame`) are meshed along their sketch lines and arcs, each tagged
//! on its own body (`{"body": "Rail", "edge": "l2"}`), so a set of the body takes its elements and
//! members meshed apart still share nodes where they meet. With a `material` each member whose
//! profile is exactly a beam profile gets a set named after its body (as a model name:
//! `Round Tube 60x4.1` gives `Round_Tube_60x4_1`) and a beam section of that name, oriented as its
//! body shows it ([`fieldcraft_geometry::Design::frame_members`]).
//!
//! The command works in the geometry's millimetres ([`crate::units::Frame::Geometry`]).
//!
//! The closest points of two segments, for the crossing check, follow Ericson, *Real-Time
//! Collision Detection* (Morgan Kaufmann, 2005), §5.1.9. How far a curve can stray from a chord
//! is bounded by its arc length alone ([`stray`]), so a crossing is never ruled out by a sample
//! that happens to lie on the chord.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::{Design, FrameMember, MemberSection, Piece, SketchCurve, SketchCurves};
use fieldcraft_model::{ElementKind, Entity, GeometryRef, MAX_ELEMENTS, MAX_NODES};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const LINE_GENERATE: CommandSpec = CommandSpec {
    id: "mesh.line.generate",
    label: "Line Mesh",
    params: r#"{"sketch": "Frame" (a sketch of the open design, by name, or `F<id>` as geometry.features names it), "curves"?: ["l1", "a2", …] (the sketch's curve ids; default every drawn curve: construction geometry is never meshed); or "body": "Body1" with "edges": ["F2:top|F3:side", …] (B-rep edges by persistent name, geometry.bodies; an edge with no single B-rep edge behind it, as after a face merge, is refused); or "frame": "Frame Member 1" (a SolidCraft Frame Member feature, by `F<id>`, or by name when no other frame has it) with "members"?: ["Rail", …] (its member bodies; default all) and "material"?: "Steel" (default: the material of the sections an earlier run gave), "kind"?: "beam2" (default) | "beam3" | "rod2" | "rod3", "size"?: 50 (element length; default the global size, mesh.size.global, else 1/25 of the curves' bounding-box diagonal), "divisions"?: 4 (elements per curve, or per piece of a curve between joints, in place of `size`: not both), "max_elements"?: 1000000 (1..=50000000)} — meshes the curves of a SolidCraft sketch, drawn on its plane or in 3D, or edges of a body (stiffeners on a shell, a frame's wire edges), into line elements: nodes on the exact curve, evenly spaced by arc length (a quadratic element's middle node at the middle of its span, on the curve); a closed curve takes at least three elements across the pieces its joints divide it into. Curves whose ends meet share the node there; an end on another curve's interior (a T-junction) splits that curve so both share the node. Curves that cross with no shared point (a member kept from before too) are not joined and are listed in `crossings`, each confirmed on the curves themselves (give the sketch a point there). The elements are tagged with their curve as an edge of a body named after the sketch ({"body": "Frame", "edge": "l3"}) and end nodes with a vertex (`l3.start`, `l3.end`, after the first curve end there in the sketch's order, or the vertex a replaced node there stood for), so sets on the curves carry sections, loads and boundary conditions and follow a re-mesh. A body's edges are tagged on the body itself ({"body": "Body1", "edge": …}), their end nodes on its vertices (a node of the body's mesh there is given the vertex too); where the body's shell or solid mesh already divides an edge (element edges tagged with it, or else element edges whose ends lie on it and that it follows within the meshers' default chordal tolerance, 1e-3 of the body's size: a straight element edge across a curved edge is a chord, not a cover, so an untagged mesh made with a coarser chordal tolerance shares only its corner nodes there), the members take its nodes there, one member per element edge (a quadratic member its middle node too), so they share nodes with the mesh, and any stretch of the edge no element edge covers is divided by `size` or `divisions` (`conformed` counts the edges covered end to end; a closed edge covered end to end with no mesh node at its CAD seam starts at a node of the mesh instead, so the element edge across the seam is one member too, with no node at the seam); any other node that falls on a node of the body's mesh uses it. A frame's members are tagged each on its own body ({"body": "Rail", "edge": "l2"}) and join every member of the frame, meshed now or before. With beams and a material, each member whose profile is exactly a beam profile (a bar with square corners → rectangle, a round bar → circle, a round tube → pipe, a rectangular tube with square corners → box, an I beam with no root radius → i) gets a set named after its body (its line's elements; spaces and other characters a model name cannot hold become `_`, so `Round Tube 60x4.1` gives `Round_Tube_60x4_1`) and a beam section of that name, oriented as its body shows it (the profile's width along its x, read off the body SolidCraft built, so its rotations, groups and corner axes are kept); a set or section of that name the command did not make is refused. Rounded corners, angles, channels, sketch profiles, a body off its line or cut along it, and a profile that turns along a curved member, and two members whose bodies give the same set name, get no section, each with why (`members[].unsectioned`); a run with rods, or one that cannot section a member, removes the section an earlier run gave it. Meshing curves again replaces their elements (a whole sketch with no drawn curve left removes the members it had, `removed`); the sketch's other curves keep theirs, and an end on one of their nodes uses it (an end on one of them between its nodes is listed in `unjoined`: mesh that curve too to join it). Two sketches of one name are refused: their members would share tags. Replies `sketch` (null for edges and frames), `body` (null for a frame), `frame`, `members` ([{body, curve, profile, section (millimetres, null without one), sectioned (its section's name, or null), unsectioned (why it has none: its profile, rods, or no material), orientation}], at most 100 listed), `sections` (made or replaced), `sections_removed`, `unsectioned` (members without a section, all of them), `conformed`, `kind`, `size`, `elements`, `nodes`, `curves` (meshed), `joints` (shared ends), `splits` (T-junctions), the `shortest` and `longest` element, `approximate` (curves SolidCraft knows only as samples, which the nodes follow), `skipped` (the sketch's curves, or the frame's members, not meshed, with why: a curve no longer than the distance ends are joined within, 1e-8 of the curves' extent, is skipped, so its ends are not one node), `crossings` ({count, listed: [{curves, at}]}, at most 100 listed), `unjoined` ({count, listed: [{curve, at}]}), `checked` (false when the joint or crossing search hit its work cap and was cut short) and `warnings` (curves whose two-node elements each span more than 15° of them: too coarse to follow the curve). One undo step"#,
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
/// Most pairs of parts of two curves followed while a crossing is confirmed.
const MAX_CROSSING_PAIRS: usize = 64;
/// Most halvings of a chord while a crossing is confirmed (to 2⁻⁶⁴ of its length).
const MAX_HALVINGS: usize = 64;
/// Most crossings listed in the reply.
const MAX_LISTED: usize = 100;
/// Most curves a warning names.
const MAX_NAMED: usize = 5;
/// A joint this close to a body's vertex, relative to the curves' extent, takes the vertex's name,
/// and a node of the body's mesh this close to an edge lies on it (the vertices are found on a
/// tessellation and the mesh's nodes placed by its mesher, so neither is exact).
const VERTEX: f64 = 1e-6; // unit-factors: relative to the curves' extent
/// A two-node element that stands for more of a curve than this turn (radians) is called coarse in the reply: the turn to
/// which elements with no curve behind them are still taken for one, with a margin for round-off.
const COARSE: f64 = fieldcraft_model::beam_joints::MOST_TURN + 1e-6; // unit-factors: radians of round-off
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

/// How far a piece of a curve `ratio` times as long as its chord turns, as the arc of that length and chord does: half
/// its turn is the x with x / sin x = `ratio`. The length tells of a piece that turns both ways too, as an S whose middle
/// lies on its chord.
fn turn(ratio: f64) -> f64 {
    let (mut low, mut high) = (0.0, std::f64::consts::PI);
    for _ in 0..f64::MANTISSA_DIGITS {
        let x = 0.5 * (low + high);
        if x < ratio * libm::sin(x) { low = x } else { high = x }
    }
    2.0 * low
}

/// The warning for the curves (id, the most an element of it turns in radians) whose elements are too long to follow them.
fn coarse_warning(coarse: &[(String, f64)]) -> Option<String> {
    let most = coarse.iter().map(|(_, t)| *t).fold(0.0, f64::max);
    let degrees = |t: f64| fieldcraft_model::units::radians_to_degrees(t);
    let named: Vec<String> = coarse.iter().take(MAX_NAMED).map(|(id, _)| format!("`{id}`")).collect();
    let more = coarse.len().saturating_sub(named.len());
    let others = if more > 0 { format!(" and {more} more") } else { String::new() };
    (!named.is_empty()).then(|| {
        format!(
            "{}{others}: an element spans up to {:.0}° of the curve. Straight elements over {:.0}° cut inside it by 1% of its radius or more: \
             use a smaller size",
            named.join(", "),
            degrees(most),
            degrees(COARSE)
        )
    })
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

/// What one closest-point search on `curve` ([`SketchCurve::closest`]) measures, for the work
/// caps: a piece each, a sampled piece's every segment.
fn cost(curve: &SketchCurve) -> u64 {
    curve
        .pieces
        .iter()
        .map(|p| match p {
            Piece::Polyline { points } => points.len() as u64,
            _ => 1,
        })
        .sum()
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

/// The points at the distances `at` along `curve` (in order), as [`along`]; on a closed curve a
/// distance past its length goes on round from its start, for a piece across its seam.
fn along_round(curve: &SketchCurve, at: &[f64]) -> Result<Vec<[f64; 3]>> {
    if !curve.closed {
        return along(curve, at);
    }
    let (before, after) = at.split_at(at.partition_point(|s| *s <= curve.length));
    let mut out = along(curve, before)?;
    let after: Vec<f64> = after.iter().map(|s| s - curve.length).collect();
    out.extend(along(curve, &after)?);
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

/// Where the nodes of a kept curve's members lie on it: each node's arc length and its distance
/// from the curve, and, for a closed curve, the arc lengths of those on it in order, which tell
/// which way round a side between two of them goes.
struct Stops {
    at: BTreeMap<u32, (f64, f64)>,
    order: Vec<f64>,
}

impl Stops {
    /// The stops of `nodes` (labels and places) on `curve`, on it within `tol`. A closed curve's
    /// seam, at 0 and at its length, is at 0.
    fn of(curve: &SketchCurve, nodes: &BTreeMap<u32, [f64; 3]>, tol: f64, work: &mut u64) -> Result<Stops> {
        let mut at = BTreeMap::new();
        for (n, x) in nodes {
            fieldcraft_model::progress::check()?;
            if *work > CHECK_WORK {
                break;
            }
            *work = work.saturating_add(cost(curve));
            let (along, d) = curve.closest(*x)?;
            at.insert(*n, (if curve.closed && along >= curve.length - tol { 0.0 } else { along }, d));
        }
        let mut order: Vec<f64> = if curve.closed { at.values().filter(|(_, d)| *d <= tol).map(|(s, _)| *s).collect() } else { Vec::new() };
        order.sort_by(f64::total_cmp);
        Ok(Stops { at, order })
    }

    /// Whether the side of a closed `curve` between the stops `s0 < s1` goes the other way round,
    /// across the seam: no other stop lies between a side's ends, so it takes the way round that
    /// holds none. With no other stop on either way (or, on a mesh edited since, some on both),
    /// nothing tells, and the shorter way is taken.
    fn across(&self, curve: &SketchCurve, [s0, s1]: [f64; 2], tol: f64) -> bool {
        let below = |s: f64| self.order.partition_point(|x| *x < s);
        let past = |s: f64| self.order.partition_point(|x| *x <= s);
        let inside = below(s1 - tol) > past(s0 + tol);
        let outside = below(s0 - tol) > 0 || past(s1 + tol) < self.order.len();
        if inside == outside { s1 - s0 > 0.5 * curve.length } else { inside }
    }
}

/// A side of a member kept from before, from node `na` at `a` to node `nb` at `b`, as a chord of
/// its curve (`curve`, numbered `index` among the curves the crossing check knows, with its
/// members' nodes at `stops`): a crossing with it is confirmed on the curve, as between the
/// curves meshed now. A side with an end off the curve (the sketch changed since it was meshed)
/// is taken as the straight element it is.
fn kept_chord(
    curve: &SketchCurve,
    index: usize,
    stops: &Stops,
    [na, nb]: [u32; 2],
    [a, b]: [[f64; 3]; 2],
    tol: f64,
    work: &mut u64,
) -> Result<Chord> {
    let straight = Chord { a, b, curve: index, nodes: [na, nb], span: [0.0, 0.0], middle: scale(add(a, b), 0.5), off: 0.0, kept: true };
    let (Some(&(sa, da)), Some(&(sb, db))) = (stops.at.get(&na), stops.at.get(&nb)) else { return Ok(straight) };
    if da > tol || db > tol {
        return Ok(straight);
    }
    let (s0, s1, a, b, nodes) = if sa <= sb { (sa, sb, a, b, [na, nb]) } else { (sb, sa, b, a, [nb, na]) };
    if s1 <= s0 {
        return Ok(straight);
    }
    let (s0, s1, a, b, nodes) =
        if curve.closed && stops.across(curve, [s0, s1], tol) { (s1, s0 + curve.length, b, a, [nodes[1], nodes[0]]) } else { (s0, s1, a, b, nodes) };
    *work = work.saturating_add(cost(curve));
    let middle = along_round(curve, &[0.5 * (s0 + s1)])?
        .first()
        .copied()
        .ok_or_else(|| EngineError::Params(format!("curve `{}` gave no points", curve.id)))?;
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
        let q = along_round(curve, &[0.5 * (self.s0 + mid), 0.5 * (mid + self.s1)])?;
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

/// Whether the stretch of `curve` between the corners `a` and `b` of an element edge (with its
/// middle node `m`, 0 for none) follows the element edge within `reach` (#1613): no point of the
/// curve between the ends of a straight side is farther than `reach` from the side
/// ([`stays_within`]). A quadratic edge's middle node on the curve between its
/// corners splits it into two sides; one off the curve must lie within `reach` of the stretch,
/// between the corners, as a quadratic member reuses it. `on` holds the arc length along the
/// curve of each node on it and `xyz` each node's place; `across` takes the stretch from the later
/// corner on round a closed curve's seam.
fn follows(
    curve: &SketchCurve,
    on: &BTreeMap<u32, f64>,
    xyz: &impl Fn(u32) -> Option<[f64; 3]>,
    [a, b, m]: [u32; 3],
    across: bool,
    reach: f64,
    work: &mut u64,
) -> Result<bool> {
    let (Some(&sa), Some(&sb), Some(xa), Some(xb)) = (on.get(&a), on.get(&b), xyz(a), xyz(b)) else { return Ok(false) };
    let (first, last) = if sa <= sb { ((sa, xa), (sb, xb)) } else { ((sb, xb), (sa, xa)) };
    let (start, end) = if across { (last, (first.0 + curve.length, first.1)) } else { (first, last) };
    let middle = if m == 0 { None } else { on.get(&m).copied().zip(xyz(m)) }
        .map(|(sm, xm)| if across && sm < start.0 { (sm + curve.length, xm) } else { (sm, xm) })
        .filter(|(sm, _)| *sm > start.0 && *sm < end.0);
    // A quadratic edge's middle node not on the stretch (a straight-sided element's on its chord)
    // must still lie within `reach` of it, between the corners: a quadratic member reuses it.
    if m != 0 && middle.is_none() {
        let Some(xm) = xyz(m) else { return Ok(false) };
        *work = work.saturating_add(cost(curve));
        let (sm, d) = curve.closest(xm)?;
        let sm = if across && sm < start.0 { sm + curve.length } else { sm };
        if !(d <= reach && sm > start.0 && sm < end.0) {
            return Ok(false);
        }
    }
    let sides = match middle {
        Some(mid) => vec![(start, mid), (mid, end)],
        None => vec![(start, end)],
    };
    for ((u, xu), (v, xv)) in sides {
        if !stays_within(curve, [u, v], [xu, xv], reach, work)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether every point of `curve` between the arc lengths `span` lies within `reach` of the
/// segment `side`. A part of the curve lies within its stray ([`stray`]) of its chord, and the
/// chord no farther from the segment than the farther of its ends (the distance from a segment is
/// convex): a part is within `reach` when the two add up to it at most, outside when an end is
/// farther, and is halved on the curve until one of them holds. A part still undecided after
/// [`MAX_HALVINGS`], or when the work passes [`CHECK_WORK`] (which the reply tells of), counts as
/// outside.
fn stays_within(curve: &SketchCurve, span: [f64; 2], side: [[f64; 3]; 2], reach: f64, work: &mut u64) -> Result<bool> {
    let [s0, s1] = span;
    *work = work.saturating_add(3).saturating_add(cost(curve));
    let ends = along_round(curve, &[s0, 0.5 * (s0 + s1), s1])?;
    let &[a, middle, b] = ends.as_slice() else { return Ok(false) };
    let off_side = |x: [f64; 3]| segments(side[0], side[1], x, x).0;
    // Depth first: at most one part of each depth waits.
    let mut parts = vec![(Part { s0, s1, a, b, middle, off: stray(s1 - s0, a, b) }, 0usize)];
    while let Some((part, depth)) = parts.pop() {
        let ends = off_side(part.a).max(off_side(part.b));
        if ends + part.off <= reach {
            continue;
        }
        if !(ends <= reach) || depth >= MAX_HALVINGS || *work > CHECK_WORK {
            return Ok(false);
        }
        let [left, right] = part.halves(curve, work)?;
        parts.push((right, depth + 1));
        parts.push((left, depth + 1));
    }
    Ok(true)
}

/// The items of `items` (one per curve) whose curve is not `short`. A list with none per curve
/// (a run's frame members when it meshes no frame) stays empty.
fn keep_long<T>(items: Vec<T>, short: &[bool]) -> Vec<T> {
    items.into_iter().zip(short).filter(|(_, s)| !**s).map(|(x, _)| x).collect()
}

/// What a run meshes: curves of a sketch, or edges of a body.
struct Source {
    /// The body the elements are tagged on: the sketch's name, or the body's.
    body: String,
    sketch: Option<String>,
    curves: Vec<SketchCurve>,
    /// Every curve of the sketch, for finding the members kept from before (empty for edges).
    all: Vec<SketchCurve>,
    skipped: Vec<Value>,
    /// The body's vertices, which name the end nodes on them.
    vertices: Vec<(String, [f64; 3])>,
    /// Meshing a body's edges: its mesh's nodes on an edge are the members' nodes there.
    edges: bool,
    /// How far an edge may stray from an element edge of the body's mesh whose edges carry no
    /// tags and still be covered by it: the meshers' default chordal tolerance for the body
    /// ([`fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE`] of its size). 0 for curves of a sketch.
    chordal: f64,
    /// The body each curve's elements are tagged on: `body`, or each frame member's own.
    bodies: Vec<String>,
    /// The bodies whose members' nodes the curves join: `body`, or every member of the frame
    /// (those not meshed again too).
    joined: Vec<String>,
    /// The frame members, one per curve, when meshing a Frame Member feature.
    members: Vec<FrameMember>,
}

fn source_of(design: &Design, p: &Value) -> Result<Source> {
    let given = |k: &str| p.get(k).filter(|v| !v.is_null());
    if let Some(frame) = given("frame") {
        if ["sketch", "curves", "body", "edges"].into_iter().any(|k| given(k).is_some()) {
            return Err(EngineError::Params("give a `frame`, a `sketch` or a `body` with `edges`, one of them".into()));
        }
        let name = frame.as_str().ok_or_else(|| EngineError::param("frame", ProblemKind::NotText))?;
        return frame_source(design, name, given("members"));
    }
    if given("members").is_some() || given("material").is_some() {
        return Err(EngineError::Params("`members` and `material` are for a `frame`".into()));
    }
    match (given("sketch"), given("edges")) {
        (Some(_), Some(_)) => Err(EngineError::Params("give `sketch` (with `curves`) or `body` with `edges`, not both".into())),
        (Some(name), None) => {
            if given("body").is_some() {
                return Err(EngineError::Params("give `sketch` (with `curves`) or `body` with `edges`, not both".into()));
            }
            let name = name.as_str().ok_or_else(|| EngineError::param("sketch", ProblemKind::NotText))?;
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
            // No drawn curve left: a run that only retires the members the sketch had
            // ([`retire_all`]), else an error there.
            let curves: Vec<SketchCurve> = chosen(sketch, p)?.into_iter().cloned().collect();
            let skipped = sketch.skipped.iter().map(|k| json!({"curve": k.curve, "why": k.why})).collect();
            let bodies = vec![sketch.name.clone(); curves.len()];
            Ok(Source {
                body: sketch.name.clone(),
                sketch: Some(sketch.name.clone()),
                curves,
                all: sketch.curves.clone(),
                skipped,
                vertices: Vec::new(),
                edges: false,
                chordal: 0.0,
                bodies,
                joined: vec![sketch.name.clone()],
                members: Vec::new(),
            })
        }
        (None, Some(list)) => {
            if given("curves").is_some() {
                return Err(EngineError::Params("`curves` names a sketch's curves; a body's are given as `edges`".into()));
            }
            let body = given("body").and_then(Value::as_str).ok_or_else(|| EngineError::param("body", ProblemKind::Required))?;
            let shape = design.body(body).ok_or_else(|| {
                let shown: String = body.chars().take(64).collect();
                EngineError::Params(format!("the design has no body `{shown}`"))
            })?;
            let list = list
                .as_array()
                .filter(|a| (1..=MAX_LINE_CURVES).contains(&a.len()))
                .ok_or_else(|| EngineError::Params(format!("`edges` must list 1 to {MAX_LINE_CURVES} edge names")))?;
            // Each once, sorted, so the order given changes no name or label.
            let names: BTreeSet<String> = list
                .iter()
                .map(|v| v.as_str().map(str::to_string).ok_or_else(|| EngineError::Params("`edges` must list edge names (geometry.bodies)".into())))
                .collect::<Result<_>>()?;
            let names: Vec<String> = names.into_iter().collect();
            let curves = shape.edge_curves(&names)?;
            let vertices = shape.vertices()?.into_iter().map(|v| (v.name, v.point)).collect();
            let bodies = vec![body.to_string(); curves.len()];
            let chordal = fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * shape.size()?;
            Ok(Source {
                body: body.to_string(),
                sketch: None,
                curves,
                all: Vec::new(),
                skipped: Vec::new(),
                vertices,
                edges: true,
                chordal,
                bodies,
                joined: vec![body.to_string()],
                members: Vec::new(),
            })
        }
        (None, None) => Err(EngineError::Params("give the `sketch` whose curves to mesh, a `body` and its `edges`, or a `frame`".into())),
    }
}

/// The members of the Frame Member feature `name` (its `F<id>`, or its name), those `members` lists by
/// body when it lists some. Every member's body is joined, so a member meshed again meets the
/// others' nodes.
fn frame_source(design: &Design, name: &str, members: Option<&Value>) -> Result<Source> {
    let frame = design.frame_members(name)?;
    let wanted: Option<Vec<&str>> = match members {
        None => None,
        Some(v) => Some(
            v.as_array()
                .filter(|a| (1..=MAX_LINE_CURVES).contains(&a.len()))
                .and_then(|a| a.iter().map(Value::as_str).collect::<Option<Vec<_>>>())
                .ok_or_else(|| EngineError::Params(format!("`members` must list 1 to {MAX_LINE_CURVES} member bodies by name")))?,
        ),
    };
    if let Some(w) = &wanted
        && let Some(missing) = w.iter().find(|b| !frame.members.iter().any(|m| m.body == **b))
    {
        let missing: String = missing.chars().take(64).collect();
        return Err(EngineError::Params(format!("`{}` has no meshable member `{missing}`", frame.name)));
    }
    let mut joined: Vec<String> = frame.members.iter().map(|m| m.body.clone()).collect();
    joined.sort_unstable();
    joined.dedup();
    let all: Vec<SketchCurve> = frame.members.iter().map(|m| m.curve.clone()).collect();
    let members: Vec<FrameMember> = frame.members.into_iter().filter(|m| wanted.as_ref().is_none_or(|w| w.contains(&m.body.as_str()))).collect();
    if members.is_empty() {
        return Err(EngineError::Params(format!("`{}` has no members to mesh", frame.name)));
    }
    if members.len() > MAX_LINE_CURVES {
        return Err(EngineError::Params(format!("`{}` has {} members; at most {MAX_LINE_CURVES} are meshed at once", frame.name, members.len())));
    }
    Ok(Source {
        body: frame.name.clone(),
        sketch: None,
        curves: members.iter().map(|m| m.curve.clone()).collect(),
        all,
        skipped: frame.skipped.iter().map(|k| json!({"curve": k.curve, "why": k.why})).collect(),
        vertices: Vec::new(),
        edges: false,
        chordal: 0.0,
        bodies: members.iter().map(|m| m.body.clone()).collect(),
        joined,
        members,
    })
}

/// A frame member's section as a beam profile, in the geometry frame's millimetres (the model is
/// in them while the command runs).
fn beam_profile(section: MemberSection) -> fieldcraft_model::BeamProfile {
    use fieldcraft_model::BeamProfile as B;
    match section {
        MemberSection::Rectangle { width, height } => B::Rectangle { width, height },
        MemberSection::Circle { radius } => B::Circle { radius },
        MemberSection::Pipe { radius, thickness } => B::Pipe { radius, thickness },
        MemberSection::I { height, width, web, flange } => B::I { height, width, web, flange },
        MemberSection::Box { width, height, thickness } => B::Box { width, height, thickness },
    }
}

/// The name of the set and section each frame member's meshing makes: its body's name as a model
/// name (`Round Tube 60x4.1` → `Round_Tube_60x4_1`, [`fieldcraft_model::suggest_name`]), or why it
/// has none: nothing of the body's name is usable, or another member's body gives the same name.
fn section_names(members: &[FrameMember]) -> Vec<std::result::Result<String, String>> {
    let names: Vec<Option<String>> = members.iter().map(|m| fieldcraft_model::suggest_name(&m.body)).collect();
    let mut uses: BTreeMap<&str, usize> = BTreeMap::new();
    for n in names.iter().flatten() {
        *uses.entry(n.as_str()).or_default() += 1;
    }
    members
        .iter()
        .zip(&names)
        .map(|(m, n)| match n {
            None => Err(format!("its body's name `{}` gives no set name (it needs a letter or a digit)", m.body)),
            Some(n) if uses.get(n.as_str()).copied().unwrap_or(0) > 1 => Err(format!("another member's body also gives the set name `{n}`")),
            Some(n) => Ok(n.clone()),
        })
        .collect()
}

/// The set and section a frame member's meshing makes: both called `name` (its body's,
/// [`section_names`]), the set holding just the member's line elements (by its edge), the section
/// a beam on that set. With the set's geometry, the section on that set the model records as made
/// by the command ([`fieldcraft_model::Model::made_sections`]), which makes it its own to replace,
/// under the name it has now: the user may have renamed it.
fn generated(s: &Session, m: &FrameMember, name: &str) -> Result<(Vec<GeometryRef>, Option<String>)> {
    let geometry = vec![GeometryRef::new(m.body.clone(), Entity::Edge(m.curve.id.clone()))?];
    let set_ours = s.model.set(name).is_some_and(|set| set.geometry == geometry && set.nodes.is_empty() && set.elements.is_empty());
    let on_set =
        |n: &&String| s.model.section(n).is_some_and(|sec| sec.set == name && matches!(sec.kind, fieldcraft_model::SectionKind::Beam { .. }));
    let ours = if set_ours { s.model.made_sections().iter().find(on_set).cloned() } else { None };
    Ok((geometry, ours))
}

/// Refuses meshing a frame whose sections would land on a user's: a set or section of a member's
/// section name that is not the command's own ([`generated`]), or another section on that set.
fn check_frame_names(s: &Session, members: &[FrameMember]) -> Result<()> {
    for (m, name) in members.iter().zip(section_names(members)) {
        // A member with no name of its own gets no set or section.
        let Ok(name) = name else { continue };
        let (geometry, ours) = generated(s, m, &name)?;
        // Another section on the member's set, beside the command's own or alone, would act on
        // the new members too: refused either way.
        if let Some((other, _)) = s.model.sections().iter().find(|(n, sec)| sec.set == name && **n != *ours.as_ref().unwrap_or(&name)) {
            return Err(EngineError::Params(format!("section `{other}` is on set `{name}`; rename the set to mesh member `{}`", m.body)));
        }
        if ours.is_some() {
            continue;
        }
        if s.model.set(&name).is_some_and(|set| !(set.geometry == geometry && set.nodes.is_empty() && set.elements.is_empty())) {
            return Err(EngineError::Params(format!(
                "a set `{name}` already exists and holds more than the elements of member `{}`; rename it to mesh the member",
                m.body
            )));
        }
        if s.model.section(&name).is_some() {
            return Err(EngineError::Params(format!("a section `{name}` already exists; rename it to mesh member `{}`", m.body)));
        }
    }
    Ok(())
}

/// For each member: with a beam kind and a section, a set of its line elements and a beam section
/// of `material` on it, both named after its body ([`section_names`]; replaced when the command
/// made them before, so meshing the frame again keeps its sections in step; without `material`,
/// the one its earlier section had). Any other member loses the section the command gave it
/// before (rods carry no beam section, and a profile may no longer have one). Returns the
/// members' replies (at most [`MAX_LISTED`]), and how many sections were made, removed, and
/// members are left without one.
fn frame_sections(s: &mut Session, members: &[FrameMember], material: Option<&str>, beams: bool) -> Result<(Vec<Value>, usize, usize, usize)> {
    let mut replies = Vec::with_capacity(members.len().min(MAX_LISTED));
    let (mut made, mut removed, mut bare) = (0usize, 0usize, 0usize);
    for (m, name) in members.iter().zip(section_names(members)) {
        let (geometry, ours) = match &name {
            Ok(name) => generated(s, m, name)?,
            Err(_) => (Vec::new(), None),
        };
        let earlier = ours.as_ref().and_then(|own| s.model.section(own)).map(|sec| sec.material.clone());
        let material = material.map(str::to_string).or(earlier);
        let mut sectioned = None;
        // Why it has no section: its profile, else its name, else the run.
        let why = m.unsectioned.clone().or_else(|| name.as_ref().err().cloned()).or_else(|| match (beams, &material) {
            (false, _) => Some("a rod takes no beam section".to_string()),
            (true, None) => Some("no material: give `material` to section it".to_string()),
            (true, Some(_)) => None,
        });
        match (m.section, material, beams, &name) {
            (Some(section), Some(material), true, Ok(name)) => {
                if s.model.set(name).is_none() {
                    s.model.add_set(name, fieldcraft_model::Set::of_geometry(geometry))?;
                }
                let section = fieldcraft_model::Section {
                    set: name.clone(),
                    material,
                    kind: fieldcraft_model::SectionKind::Beam { profile: beam_profile(section), orientation: m.x_axis },
                    formulation: Default::default(),
                    reference_point: None,
                };
                if let Some(own) = &ours {
                    s.model.replace_section(own, section)?;
                } else {
                    s.model.add_section(name, section)?;
                    s.model.record_made_section(name)?;
                }
                made += 1;
                sectioned = Some(ours.unwrap_or_else(|| name.clone()));
            }
            _ => {
                if let Some(own) = &ours {
                    s.model.remove_section(own)?;
                    removed += 1;
                }
            }
        }
        if sectioned.is_none() {
            bare += 1;
        }
        if replies.len() < MAX_LISTED {
            replies.push(json!({
                "body": m.body,
                "curve": m.curve.id,
                "profile": m.profile,
                "section": m.section,
                "sectioned": sectioned,
                "unsectioned": if sectioned.is_some() { None } else { why },
                "orientation": m.x_axis,
            }));
        }
    }
    Ok((replies, made, removed, bare))
}

/// A whole sketch meshed again with no drawn curve left (its last one deleted since): the members
/// of the curves it had are removed, and the nodes only they used, so no set finds them. A sketch
/// with no members to retire has nothing to mesh.
fn retire_all(s: &mut Session, source: &Source, kind: ElementKind) -> Result<Value> {
    let name = source.sketch.as_deref().unwrap_or(source.body.as_str());
    let old = s.model.body_elements(&source.body);
    if old.is_empty() {
        return Err(EngineError::Params(format!("sketch `{name}` has no drawn curves to mesh")));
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
    Ok(json!({
        "sketch": source.sketch,
        "body": source.body,
        "frame": null,
        "kind": kind.name(),
        "elements": 0,
        "nodes": 0,
        "curves": 0,
        "removed": old.len(),
        "skipped": source.skipped,
        "crossings": {"count": 0, "listed": []},
        "unjoined": {"count": 0, "listed": []},
        "checked": true,
        "warnings": [],
    }))
}

fn line_generate(s: &mut Session, p: &Value) -> Result<Value> {
    let given = |k: &str| p.get(k).is_some_and(|v| !v.is_null());
    if given("size") && given("divisions") {
        return Err(EngineError::Params("give `size` or `divisions`, not both: divisions replace the size".into()));
    }
    let p = &super::sizes::sized(s, p);
    let design = s.design.clone().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let mut source = source_of(&design, p)?;
    // The parameters are checked before anything is done, a run that only retires members too.
    let kind = kind_of(p)?;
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
    if source.curves.is_empty() && source.sketch.is_some() {
        return retire_all(s, &source, kind);
    }
    let quadratic = matches!(kind, ElementKind::Beam3 | ElementKind::Rod3);

    // Ends, and the extent of the curves (eight spans each, so arcs and splines count).
    let mut ends: Vec<[[f64; 3]; 2]> = Vec::with_capacity(source.curves.len());
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for c in &source.curves {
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
    let longest_curve = source.curves.iter().map(|c| c.length).fold(0.0, f64::max);
    let extent = diagonal.max(longest_curve);
    if !(extent > 0.0 && extent.is_finite()) {
        return Err(EngineError::Params("the curves have no extent".into()));
    }
    let tol = (JOIN * extent).max(fieldcraft_model::units::min_geometry_length());
    // A curve no longer than the tolerance ends are joined within would have both its ends on one
    // joint, a member from a node to itself (#1612): it is skipped, with why, and the rest meshed.
    let short: Vec<bool> = source.curves.iter().map(|c| c.length <= tol).collect();
    if short.iter().any(|x| *x) {
        for (c, _) in source.curves.iter().zip(&short).filter(|(_, x)| **x) {
            source.skipped.push(json!({
                "curve": c.id,
                "why": "it is no longer than the distance within which curve ends are joined: both its ends would be one node",
            }));
        }
        source.curves = keep_long(std::mem::take(&mut source.curves), &short);
        source.bodies = keep_long(std::mem::take(&mut source.bodies), &short);
        source.members = keep_long(std::mem::take(&mut source.members), &short);
        ends = keep_long(ends, &short);
        if source.curves.is_empty() {
            return Err(EngineError::Params(
                "every curve to mesh is no longer than the distance within which curve ends are joined: nothing to mesh".into(),
            ));
        }
    }
    let curves: Vec<&SketchCurve> = source.curves.iter().collect();
    // 1/25 of the bounding box's diagonal, as the parameter says; a curve with no box (a straight
    // line's box is the line) falls back to its length.
    let size = given_size.unwrap_or_else(|| DEFAULT_RELATIVE_SIZE * if diagonal > 0.0 && diagonal.is_finite() { diagonal } else { extent });

    // New labels go above every label the model has now or a set still lists: a node or element
    // removed, here or before, is never given to another place, so a set that named it does not
    // move silently.
    let mut next_node = s.model.last_node_label();
    let mut next_element = s.model.last_element_label();

    // The elements these curves had are replaced; the sketch's other curves keep theirs.
    let body_of = |ci: usize| source.bodies.get(ci).cloned().unwrap_or_else(|| source.body.clone());
    let edge = |ci: usize, id: &str| GeometryRef::new(body_of(ci), Entity::Edge(id.to_string())).map_err(EngineError::from);
    let joined = &source.joined;
    // A frame's sections: their material, and the names they take, checked before anything is made.
    let material = p.get("material").filter(|v| !v.is_null());
    let material = material.map(|m| m.as_str().ok_or_else(|| EngineError::param("material", ProblemKind::NotText))).transpose()?;
    let beams = matches!(kind, ElementKind::Beam2 | ElementKind::Beam3);
    if material.is_some() && !beams {
        return Err(EngineError::Params("a frame's sections are beam sections: mesh it with beam2 or beam3 to give them a material".into()));
    }
    if let Some(m) = material
        && s.model.material(m).is_none()
    {
        let shown: String = m.chars().take(64).collect();
        return Err(EngineError::Params(format!("the model has no material `{shown}`")));
    }
    if !source.members.is_empty() {
        check_frame_names(s, &source.members)?;
    }
    // The tags of the chosen curves' edges (an edge `l3` and its pieces `l3~2`, as
    // `GeometryRef::selects` reads them), in one pass over the classification.
    let chosen_bodies: Vec<String> = (0..curves.len()).map(body_of).collect();
    let mut wanted: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    for (b, c) in chosen_bodies.iter().zip(&curves) {
        wanted.entry(b.as_str()).or_default().insert(c.id.as_str());
    }
    let mut old_tags: BTreeSet<u32> = BTreeSet::new();
    for (t, g) in s.model.classification().entities().iter().enumerate() {
        let (Entity::Edge(name), Some(ids)) = (&g.entity, wanted.get(g.body.as_str())) else { continue };
        let piece_of = name.rsplit_once('~').filter(|(_, k)| !k.is_empty() && k.bytes().all(|b| b.is_ascii_digit())).map(|(base, _)| base);
        if (ids.contains(name.as_str()) || piece_of.is_some_and(|base| ids.contains(base)))
            && let Ok(t) = u32::try_from(t)
        {
            old_tags.insert(t);
        }
    }
    // A whole sketch meshed again replaces every member on it, those of curves deleted since or
    // skipped now included, so no set finds them; a run that lists its curves replaces those alone.
    if source.sketch.is_some() && p.get("curves").is_none_or(Value::is_null) {
        for l in s.model.body_elements(&source.body) {
            if let Some(r) = s.model.classification().elements().get(&l).and_then(|t| t.region)
                && !old_tags.contains(&r)
                && s.model.classification().entity(r).is_some_and(|g| matches!(&g.entity, Entity::Edge(_)))
            {
                old_tags.insert(r);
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
            Entity::Vertex(name) if joined.contains(&g.body) && !name.is_empty() => Some(name.clone()),
            _ => None,
        });
        if let (Some(name), Some(node)) = (vertex, s.model.node(*n)) {
            old_vertices.push((node.xyz, name));
        }
    }
    s.model.remove_unused_nodes(&freed);
    // Freed nodes another member still uses: a branch meshed later that ended on one of these
    // curves took its node there, untagged. Those a line member uses stay joints, so the curve
    // meshed again keeps the branch joined. A node only the body's own shell or solid mesh still
    // uses (a corner or a quadratic element's middle node the members shared) is no joint: the
    // curve meshed again finds it on the mesh as the first run did, and a middle node made a
    // joint would split the element edge it is the middle of.
    let survivors: BTreeSet<u32> = freed.iter().copied().filter(|n| s.model.node(*n).is_some()).collect();
    let branch_ends: BTreeSet<u32> = s
        .model
        .elements()
        .values()
        .filter(|e| e.kind.dimension() == 1)
        .flat_map(|e| e.nodes.iter().copied())
        .filter(|n| survivors.contains(n))
        .collect();
    let old_vertex_xyz: Vec<[f64; 3]> = old_vertices.iter().map(|(x, _)| *x).collect();
    let mut old_vertex_grid = Grid::new(tol);
    for (i, x) in old_vertex_xyz.iter().enumerate() {
        old_vertex_grid.insert(*x, i);
    }

    // The nodes of the sketch's other members, which an end may meet, and the curves they are on.
    // In one pass over the classification: a frame may have many member bodies.
    let joined_bodies: BTreeSet<&str> = joined.iter().map(String::as_str).collect();
    let joined_tags: BTreeSet<u32> = s
        .model
        .classification()
        .entities()
        .iter()
        .enumerate()
        .filter(|(_, g)| joined_bodies.contains(g.body.as_str()))
        .filter_map(|(t, _)| u32::try_from(t).ok())
        .collect();
    let kept_elements: Vec<u32> =
        s.model.classification().elements().iter().filter(|(_, t)| t.region.is_some_and(|r| joined_tags.contains(&r))).map(|(l, _)| *l).collect();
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
    // The body's own shell or solid mesh's nodes, when meshing its edges: an inner node of a member
    // that falls on one uses it. Another member's node is never taken: members that cross are not
    // joined but listed in `crossings`, however many runs meshed them.
    let mesh_nodes: Vec<(u32, [f64; 3])> = if source.edges {
        kept_elements
            .iter()
            .filter_map(|l| s.model.element(*l))
            .filter(|e| e.kind.dimension() >= 2)
            .flat_map(|e| e.nodes.iter().copied())
            .collect::<BTreeSet<u32>>()
            .into_iter()
            .filter_map(|n| s.model.node(n).map(|node| (n, node.xyz)))
            .collect()
    } else {
        Vec::new()
    };
    let mesh_xyz: Vec<[f64; 3]> = mesh_nodes.iter().map(|(_, x)| *x).collect();
    let mut mesh_grid = Grid::new(tol);
    for (i, x) in mesh_xyz.iter().enumerate() {
        mesh_grid.insert(*x, i);
    }
    let kept_ids: BTreeSet<&str> = kept_elements
        .iter()
        .filter_map(|l| s.model.classification().elements().get(l))
        .filter_map(|t| t.region)
        .filter_map(|r| s.model.classification().entity(r))
        .filter(|g| joined.contains(&g.body))
        .filter_map(|g| match &g.entity {
            Entity::Edge(id) => Some(id.as_str()),
            _ => None,
        })
        .collect();
    let chosen_ids: BTreeSet<&str> = curves.iter().map(|c| c.id.as_str()).collect();
    let kept_curves: Vec<&SketchCurve> =
        source.all.iter().filter(|c| kept_ids.contains(c.id.as_str()) && !chosen_ids.contains(c.id.as_str())).collect();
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

    // Joints: the curves' ends, one per place. Each is named after the body's vertex there, else
    // the vertex a freed node there stood for, else the first curve end there in the order of
    // the curves, and knows the existing node it lies on, if any.
    let vertex_reach = VERTEX * extent;
    let mut joints: Vec<[f64; 3]> = Vec::new();
    let mut joint_names: Vec<String> = Vec::new();
    // Named after one of the body's vertices: an existing node there takes the vertex too.
    let mut joint_vertex: Vec<bool> = Vec::new();
    let mut joint_nodes: Vec<Option<u32>> = Vec::new();
    // Named after a vertex that was there before (by place, or by a curve end's own name).
    let mut joint_kept_name: Vec<bool> = Vec::new();
    // The vertex names the freed nodes had: a joint that moved (its point dragged in the sketch)
    // keeps the name of a curve end it had, so a set on that end follows it.
    let old_names: BTreeSet<&str> = old_vertices.iter().map(|(_, n)| n.as_str()).collect();
    // The old names a curve end being meshed again had: its joint takes them, wherever the end is
    // now, so no other joint takes them by place (a set on the name would find two nodes).
    let claimed: BTreeSet<String> =
        curves.iter().flat_map(|c| [format!("{}.start", c.id), format!("{}.end", c.id)]).filter(|own| old_names.contains(own.as_str())).collect();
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
                    let own = format!("{}.{tag}", c.id);
                    if !joint_kept_name.get(j).copied().unwrap_or(true)
                        && !joint_vertex.get(j).copied().unwrap_or(true)
                        && old_names.contains(own.as_str())
                        && let (Some(name), Some(kept_name)) = (joint_names.get_mut(j), joint_kept_name.get_mut(j))
                    {
                        *name = own;
                        *kept_name = true;
                    }
                    j
                }
                None => {
                    let j = joints.len();
                    joints.push(x);
                    let vertex = source.vertices.iter().find(|(_, v)| dist(*v, x) <= vertex_reach).map(|(n, _)| n.clone());
                    let own = format!("{}.{tag}", c.id);
                    let was = old_vertex_grid
                        .near(x, &old_vertex_xyz)
                        .and_then(|i| old_vertices.get(i))
                        .map(|(_, name)| name.clone())
                        .filter(|name| *name == own || !claimed.contains(name))
                        .or_else(|| old_names.contains(own.as_str()).then(|| own.clone()));
                    joint_vertex.push(vertex.is_some());
                    joint_kept_name.push(was.is_some());
                    joint_names.push(vertex.or(was).unwrap_or(own));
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
    // A name a joint of these curves takes is that joint's alone: a node they left that another
    // member keeps (an end dragged away from it) gives the name up, so a set on it finds one node.
    let taken: BTreeMap<&str, Option<u32>> = joint_names.iter().map(String::as_str).zip(joint_nodes.iter().copied()).collect();
    let left: Vec<u32> = survivors
        .iter()
        .copied()
        .filter(|n| {
            s.model.classification().nodes().get(n).and_then(|t| s.model.classification().entity(*t)).is_some_and(|g| {
                joined.contains(&g.body) && matches!(&g.entity, Entity::Vertex(name) if taken.get(name.as_str()).is_some_and(|at| *at != Some(*n)))
            })
        })
        .collect();
    for n in left {
        s.model.untag_node(n);
    }

    // The ends of the body's other members are joints too: a curve meshed again is split where
    // one of them meets it, as when they were meshed together.
    for (n, x) in &kept {
        let at_vertex = s
            .model
            .classification()
            .nodes()
            .get(n)
            .and_then(|t| s.model.classification().entity(*t))
            .is_some_and(|g| joined.contains(&g.body) && matches!(g.entity, Entity::Vertex(_)));
        if (at_vertex || branch_ends.contains(n)) && !joint_nodes.contains(&Some(*n)) {
            let j = joints.len();
            joints.push(*x);
            joint_names.push(String::new());
            joint_vertex.push(false);
            joint_nodes.push(Some(*n));
            grid.insert(*x, j);
        }
    }

    let mut checked = true;
    let mut work: u64 = 0;
    // Every point of a curve is within half its length of its middle: only joints that near are
    // looked at closely. Each visit is charged to the work cap before that test.
    let near = |c: &SketchCurve, m: [f64; 3], x: [f64; 3], reach: f64| dist(m, x) <= 0.5 * c.length + reach;

    // An end of these curves on the interior of a member kept from before: sharing a node there
    // would need that member meshed again, so it is reported, not joined. Each kept member is
    // checked on its own: an end on one member's node may still lie between another's.
    let kept_middles: Vec<[f64; 3]> = kept_curves.iter().map(|c| c.middle()).collect::<std::result::Result<_, _>>()?;
    let mut unjoined: Vec<Value> = Vec::new();
    let mut unjoined_count = 0usize;
    // Every unjoined end, by the kept curve it lies on: no crossing too.
    let mut unjoined_at: Vec<(usize, [f64; 3])> = Vec::new();
    'kept: for (j, x) in joints.iter().enumerate().take(end_joints) {
        let on = joint_nodes.get(j).copied().flatten();
        for (ki, (k, m)) in kept_curves.iter().zip(&kept_middles).enumerate() {
            if work > CHECK_WORK {
                checked = false;
                break 'kept;
            }
            work = work.saturating_add(1);
            if !near(k, *m, *x, tol) || on.is_some_and(|n| kept_curve_nodes.get(&k.id).is_some_and(|nodes| nodes.contains(&n))) {
                continue;
            }
            work = work.saturating_add(cost(k));
            let (along, d) = k.closest(*x)?;
            if d <= tol && along > tol && along < k.length - tol {
                unjoined_count += 1;
                unjoined_at.push((curves.len() + ki, *x));
                if unjoined.len() < MAX_LISTED {
                    unjoined.push(json!({"curve": k.id, "at": x}));
                }
            }
        }
    }

    let mut stations: Vec<Vec<Station>> = curve_ends.iter().zip(&curves).map(|(e, c)| vec![(0.0, e[0]), (c.length, e[1])]).collect();
    let middles: Vec<[f64; 3]> = curves.iter().map(|c| c.middle()).collect::<std::result::Result<_, _>>()?;

    // A body's edge its shell or solid mesh already divides is divided at the same nodes: each
    // element edge of that mesh along it becomes one member, its middle node shared too. The
    // element edges are those tagged with the edge, or, for a mesh whose edges carry no tags (a
    // solid mesh), those whose ends are both nodes on the edge with no other such node between.
    // By the curve: another edge of the body may join the same two corners.
    let mut covered: BTreeSet<(usize, u32, u32)> = BTreeSet::new();
    // The middle node of each element edge a curve lies on, by the curve and the edge's corners:
    // two edges of the body may join the same two corners.
    let mut mids: BTreeMap<(usize, u32, u32), u32> = BTreeMap::new();
    let mut joint_of: BTreeMap<u32, usize> = joint_nodes.iter().enumerate().filter_map(|(j, n)| n.map(|n| (n, j))).collect();
    let mut mesh_edged = vec![false; curves.len()];
    if source.edges {
        for (ci, c) in curves.iter().enumerate() {
            fieldcraft_model::progress::check()?;
            let tags = s.model.classification().tags_selected_by(&edge(ci, &c.id)?);
            let mut along_mesh: Vec<[u32; 3]> = Vec::new();
            for (label, t) in s.model.classification().elements() {
                let Some(e) = s.model.element(*label) else { continue };
                for (number, tag) in &t.edges {
                    if !tags.contains(tag) {
                        continue;
                    }
                    let local = e.kind.edges().get(usize::from(*number).saturating_sub(1)).copied().unwrap_or_default();
                    let at = |i: usize| local.get(i).and_then(|k| e.nodes.get(*k)).copied();
                    if let (Some(a), Some(b)) = (at(0), at(1)) {
                        along_mesh.push([a, b, at(2).unwrap_or(0)]);
                    }
                }
            }
            if along_mesh.is_empty() {
                // The body's mesh nodes on the edge, by arc length, then the element edges between
                // neighbours among them.
                let Some(m) = middles.get(ci).copied() else { continue };
                let mut on: BTreeMap<u32, f64> = BTreeMap::new();
                let mut cut = false;
                for (n, x) in &kept {
                    if work > CHECK_WORK {
                        cut = true;
                        break;
                    }
                    work = work.saturating_add(1);
                    if !near(c, m, *x, vertex_reach) {
                        continue;
                    }
                    work = work.saturating_add(cost(c));
                    let (along, d) = c.closest(*x)?;
                    if d <= vertex_reach {
                        on.insert(*n, along);
                    }
                }
                // Element edges with both corners on the edge; of those, the ones between
                // neighbouring corners (a quadratic edge's middle node is on the edge too, but
                // never a corner).
                let mut candidates: Vec<[u32; 3]> = Vec::new();
                for l in &kept_elements {
                    let Some(e) = s.model.element(*l) else { continue };
                    if e.kind.dimension() < 2 || !e.nodes.iter().any(|n| on.contains_key(n)) {
                        continue;
                    }
                    // An element edge tagged with an edge lies on that edge, not this one (the
                    // diameter of a D-shaped face has both its ends on the rim).
                    let tagged = s.model.classification().elements().get(l).map(|t| &t.edges);
                    for (number, local) in e.kind.edges().iter().enumerate() {
                        if tagged.is_some_and(|t| u8::try_from(number + 1).is_ok_and(|n| t.contains_key(&n))) {
                            continue;
                        }
                        let at = |i: usize| local.get(i).and_then(|k| e.nodes.get(*k)).copied();
                        if let (Some(a), Some(b)) = (at(0), at(1))
                            && a != b
                            && on.contains_key(&a)
                            && on.contains_key(&b)
                        {
                            candidates.push([a.min(b), a.max(b), at(2).unwrap_or(0)]);
                        }
                    }
                }
                // Element edges with the same corners but another middle node stay: one may cover
                // the stretch where another does not.
                candidates.sort_unstable();
                candidates.dedup();
                let corners: BTreeSet<u32> = candidates.iter().flat_map(|c| [c[0], c[1]]).collect();
                let mut order: Vec<(f64, u32)> = corners.iter().filter_map(|n| on.get(n).map(|a| (*a, *n))).collect();
                order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
                if cut {
                    // A partial scan could take a stretch for covered that is not: the edge is
                    // divided by the size, and the reply says the check was cut short.
                    checked = false;
                    continue;
                }
                // Two corners on a closed edge do not tell which way round an element edge
                // between them goes: neither side is taken as covered.
                if c.closed && order.len() < 3 {
                    continue;
                }
                let mut next_to: BTreeSet<(u32, u32)> = order.windows(2).map(|w| (w[0].1.min(w[1].1), w[0].1.max(w[1].1))).collect();
                // A closed edge's last corner is next to its first, across the seam.
                if c.closed
                    && order.len() > 2
                    && let (Some(first), Some(last)) = (order.first(), order.last())
                {
                    next_to.insert((first.1.min(last.1), first.1.max(last.1)));
                }
                // An untagged element edge covers the stretch of the edge between its corners
                // only where the edge follows it, within the chordal tolerance the meshers
                // tessellate the body to (#1613): a straight element edge across a curved edge
                // with nodes only at its corners is a chord of it, not a piece of it. A closed
                // edge's last and first corners are joined across its seam.
                let wrap = match (order.first(), order.last()) {
                    (Some(f), Some(l)) if c.closed => Some((f.1.min(l.1), f.1.max(l.1))),
                    _ => None,
                };
                let reach = source.chordal.max(vertex_reach);
                let xyz = |n: u32| s.model.node(n).map(|node| node.xyz);
                let mut taken: Option<(u32, u32)> = None;
                for candidate in candidates {
                    fieldcraft_model::progress::check()?;
                    let pair = (candidate[0], candidate[1]);
                    if taken == Some(pair) {
                        continue;
                    }
                    if next_to.contains(&pair) && follows(c, &on, &xyz, candidate, wrap == Some(pair), reach, &mut work)? {
                        along_mesh.push(candidate);
                        taken = Some(pair);
                    }
                }
            }
            if along_mesh.is_empty() {
                continue;
            }
            if let Some(flag) = mesh_edged.get_mut(ci) {
                *flag = true;
            }
            // The element edges' ends are stations; a quadratic edge's middle is no station (a
            // linear member spans the whole element edge) but a quadratic member's middle node.
            let mut ends_on: BTreeSet<u32> = BTreeSet::new();
            for [a, b, m] in along_mesh {
                covered.insert((ci, a.min(b), a.max(b)));
                if m != 0 {
                    mids.insert((ci, a.min(b), a.max(b)), m);
                }
                ends_on.extend([a, b]);
            }
            for n in ends_on {
                let Some(x) = s.model.node(n).map(|node| node.xyz) else { continue };
                let j = match joint_of.get(&n) {
                    Some(&j) => j,
                    None => {
                        let j = joints.len();
                        joints.push(x);
                        joint_names.push(String::new());
                        joint_vertex.push(false);
                        joint_nodes.push(Some(n));
                        joint_of.insert(n, j);
                        grid.insert(x, j);
                        j
                    }
                };
                work = work.saturating_add(cost(c));
                let (along, _) = c.closest(x)?;
                if let Some(st) = stations.get_mut(ci)
                    && !st.iter().any(|(_, k)| *k == j)
                {
                    st.push((along, j));
                }
            }
        }
    }

    // T-junctions: a joint on another curve's interior splits it there.
    let mut splits = 0usize;
    'joints: for (j, x) in joints.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        for (ci, c) in curves.iter().enumerate() {
            if work > CHECK_WORK {
                checked = false;
                break 'joints;
            }
            work = work.saturating_add(1);
            let close_by = middles.get(ci).is_some_and(|m| near(c, *m, *x, tol));
            if !close_by || curve_ends.get(ci).is_some_and(|e| e.contains(&j)) || stations.get(ci).is_some_and(|st| st.iter().any(|(_, k)| *k == j)) {
                continue;
            }
            work = work.saturating_add(cost(c));
            let (along, d) = c.closest(*x)?;
            if d <= tol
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
    // A closed edge the body's mesh covers end to end, with no mesh node at its CAD seam, starts
    // at a corner of the mesh instead (#1581): its stations run from the first corner round past
    // the curve's length back to it, so the element edge across the seam is one member, not two
    // pieces split at a new node. The seam's joint is then no node's, unless another curve
    // meets it.
    let mut unused = vec![false; joints.len()];
    if source.edges {
        let node_of = |j: usize| joint_nodes.get(j).copied().flatten();
        for (ci, c) in curves.iter().enumerate() {
            let Some(&[seam, other]) = curve_ends.get(ci) else { continue };
            if !c.closed || seam != other || node_of(seam).is_some() || !mesh_edged.get(ci).copied().unwrap_or(false) {
                continue;
            }
            let elsewhere = curve_ends.iter().enumerate().any(|(k, e)| k != ci && e.contains(&seam))
                || stations.iter().enumerate().any(|(k, st)| k != ci && st.iter().any(|(_, j)| *j == seam));
            if elsewhere {
                continue;
            }
            let corners: Vec<Station> = stations.get(ci).map(|st| st.iter().copied().filter(|(_, j)| *j != seam).collect()).unwrap_or_default();
            let on_edge = |x: usize, y: usize| match (node_of(x), node_of(y)) {
                (Some(a), Some(b)) => covered.contains(&(ci, a.min(b), a.max(b))),
                _ => false,
            };
            let (Some(&first), Some(&last)) = (corners.first(), corners.last()) else { continue };
            if corners.len() < CLOSED_MIN || !corners.windows(2).all(|w| on_edge(w[0].1, w[1].1)) || !on_edge(last.1, first.1) {
                continue;
            }
            let mut round = corners;
            round.push((first.0 + c.length, first.1));
            if let Some(st) = stations.get_mut(ci) {
                *st = round;
            }
            if let Some(u) = unused.get_mut(seam) {
                *u = true;
            }
        }
    }

    // How many elements each piece between stations takes: one on an element edge of the body's
    // mesh, else by `divisions` or `size`. An edge is conformed when element edges cover it end
    // to end.
    let on_mesh = |ci: usize, j0: usize, j1: usize| match (joint_nodes.get(j0).copied().flatten(), joint_nodes.get(j1).copied().flatten()) {
        (Some(a), Some(b)) => covered.contains(&(ci, a.min(b), a.max(b))),
        _ => false,
    };
    let mut conform = vec![false; curves.len()];
    let mut spans: Vec<Vec<(f64, f64, usize, usize, usize)>> = Vec::with_capacity(curves.len());
    let mut total: u64 = 0;
    for (ci, c) in curves.iter().enumerate() {
        let st = stations.get(ci).map(Vec::as_slice).unwrap_or_default();
        let mut out = Vec::with_capacity(st.len().saturating_sub(1));
        let mut fixed: Vec<bool> = Vec::with_capacity(st.len().saturating_sub(1));
        for w in st.windows(2) {
            let ((s0, j0), (s1, j1)) = (w[0], w[1]);
            let length = s1 - s0;
            let meshed = on_mesh(ci, j0, j1);
            let n = match divisions {
                _ if meshed => 1,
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
            fixed.push(meshed);
        }
        if let Some(flag) = conform.get_mut(ci) {
            *flag = mesh_edged.get(ci).copied().unwrap_or(false) && !fixed.is_empty() && fixed.iter().all(|f| *f);
        }
        // A closed curve takes at least three elements across all its pieces: fewer would join a
        // node to itself or fold back onto one chord. The piece not on the body's mesh with the
        // longest elements takes each one more.
        if c.closed {
            // Summed wide: many pieces of many divisions pass a 32-bit `usize`.
            let mut sum: u64 = out.iter().map(|x| x.4 as u64).fold(0, u64::saturating_add);
            while sum < CLOSED_MIN as u64 {
                let free = out.iter_mut().zip(&fixed).filter(|(_, f)| !**f).map(|(x, _)| x);
                let Some(piece) = free.max_by(|a, b| ((a.1 - a.0) / a.4 as f64).total_cmp(&((b.1 - b.0) / b.4 as f64))) else { break };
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
    // The nodes made, at most: joints on no existing node, and each piece's inner nodes but those
    // of the body's mesh (a member on an element edge takes its ends, and its middle node).
    let new_joints = joint_nodes.iter().zip(&unused).filter(|(n, u)| n.is_none() && !**u).count() as u64;
    let mesh_middle = |ci: usize, j0: usize, j1: usize| match (joint_nodes.get(j0).copied().flatten(), joint_nodes.get(j1).copied().flatten()) {
        (Some(a), Some(b)) => mids.contains_key(&(ci, a.min(b), a.max(b))),
        _ => false,
    };
    let inner: u64 = spans
        .iter()
        .enumerate()
        .flat_map(|(ci, pieces)| pieces.iter().map(move |p| (ci, p)))
        .map(
            |(ci, &(_, _, j0, j1, n))| {
                if on_mesh(ci, j0, j1) && (!quadratic || mesh_middle(ci, j0, j1)) { 0 } else { n.saturating_mul(per).saturating_sub(1) as u64 }
            },
        )
        .sum();
    let new_nodes = new_joints.saturating_add(inner);
    if new_nodes > MAX_NODES.saturating_sub(s.model.nodes().len()) as u64 {
        return Err(EngineError::Params(format!("{new_nodes} more nodes would pass the model's limit of {MAX_NODES}")));
    }

    // A reference point's label is a node label too (a deck writes it as a node): skip them.
    let reserved: BTreeSet<u32> = s.model.reference_points().values().map(|r| r.label).collect();
    let mut new_node = |s: &mut Session, xyz: [f64; 3]| -> Result<u32> {
        if s.model.nodes().len() >= MAX_NODES {
            return Err(EngineError::Params(format!("more nodes would pass the model's limit of {MAX_NODES}")));
        }
        next_node = next_node.checked_add(1).ok_or_else(|| EngineError::Params("node labels exhausted".into()))?;
        // At most one step per reserved label.
        while reserved.contains(&next_node) {
            next_node = next_node.checked_add(1).ok_or_else(|| EngineError::Params("node labels exhausted".into()))?;
        }
        s.model.set_node(next_node, xyz)?;
        Ok(next_node)
    };
    let mut nodes_made = 0usize;
    // A joint's node is tagged on the body of the first curve that ends there.
    let mut first_curve = vec![0usize; joints.len()];
    for (ci, e) in curve_ends.iter().enumerate().rev() {
        for j in e {
            if let Some(slot) = first_curve.get_mut(*j) {
                *slot = ci;
            }
        }
    }
    let joint_curve = |j: usize| first_curve.get(j).copied().unwrap_or(0);
    let mut joint_label: Vec<u32> = Vec::with_capacity(joints.len());
    for (j, x) in joints.iter().enumerate() {
        // A closed edge's seam it no longer starts at takes no node (no station refers to it).
        if unused.get(j).copied().unwrap_or(false) {
            joint_label.push(0);
            continue;
        }
        match joint_nodes.get(j).copied().flatten() {
            Some(n) => {
                // A node of the body's mesh at one of its vertices, or a node met by an end of
                // these curves (a branch ending on a member meshed before), takes the vertex when
                // it has none, so a set on the vertex finds it.
                let has_vertex = || {
                    s.model
                        .classification()
                        .nodes()
                        .get(&n)
                        .and_then(|t| s.model.classification().entity(*t))
                        .is_some_and(|g| matches!(g.entity, Entity::Vertex(_)))
                };
                if (j < end_joints || joint_vertex.get(j).copied().unwrap_or(false)) && !has_vertex() {
                    let name = joint_names.get(j).cloned().unwrap_or_default();
                    let tag = s.model.geometry_tag(&GeometryRef::new(body_of(joint_curve(j)), Entity::Vertex(name))?)?;
                    s.model.tag_node(n, tag)?;
                }
                joint_label.push(n);
            }
            None => {
                let n = new_node(s, *x)?;
                nodes_made += 1;
                let name = joint_names.get(j).cloned().unwrap_or_default();
                let tag = s.model.geometry_tag(&GeometryRef::new(body_of(joint_curve(j)), Entity::Vertex(name))?)?;
                s.model.tag_node(n, tag)?;
                joint_label.push(n);
            }
        }
    }
    let joint = |j: usize| joint_label.get(j).copied().ok_or_else(|| EngineError::Params("internal: a joint has no node".into()));

    let mut elements: Vec<u32> = Vec::new();
    let mut chords: Vec<Chord> = Vec::new();
    // The curves whose straight elements are too long to follow them.
    let mut coarse: Vec<(String, f64)> = Vec::new();
    let (mut shortest, mut longest) = (f64::INFINITY, 0.0f64);
    for (ci, (c, pieces)) in curves.iter().zip(&spans).enumerate() {
        let tag = s.model.geometry_tag(&edge(ci, &c.id)?)?;
        // The most a piece's length is of its chord.
        let mut longest_way = 1.0f64;
        for &(s0, s1, j0, j1, n) in pieces {
            // A run as a background job stops when it is cancelled.
            fieldcraft_model::progress::check()?;
            let steps = n * per;
            // The piece's nodes (even points) and the middles between them (odd points), in one
            // walk along the curve.
            let halves: Vec<f64> = (0..=2 * steps).map(|k| s0 + (s1 - s0) * k as f64 / (2 * steps) as f64).collect();
            let points = along_round(c, &halves)?;
            // Stations of the piece: its ends are its joints' nodes.
            let mut labels: Vec<u32> = Vec::with_capacity(steps + 1);
            let mut at: Vec<[f64; 3]> = Vec::with_capacity(steps + 1);
            for k in 0..=steps {
                let label = if k == 0 {
                    joint(j0)?
                } else if k == steps {
                    joint(j1)?
                } else if let Some(m) = (quadratic && steps == 2 && k == 1)
                    .then(|| joint(j0).ok().zip(joint(j1).ok()))
                    .flatten()
                    .and_then(|(a, b)| mids.get(&(ci, a.min(b), a.max(b))).copied())
                {
                    // The middle node of the mesh's element edge the member lies on.
                    m
                } else {
                    let x = points.get(2 * k).copied().ok_or_else(|| EngineError::Params(format!("curve `{}` gave too few points", c.id)))?;
                    if at.last().is_some_and(|q| *q == x) {
                        return Err(EngineError::Params(format!("curve `{}` is divided too finely for its coordinates", c.id)));
                    }
                    match mesh_grid.near(x, &mesh_xyz).and_then(|i| mesh_nodes.get(i)) {
                        Some((n, _)) => *n,
                        None => {
                            nodes_made += 1;
                            new_node(s, x)?
                        }
                    }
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
                longest_way = longest_way.max((span[1] - span[0]) / dist(a, b));
            }
        }
        let widest = turn(longest_way);
        if !quadratic && widest > COARSE {
            coarse.push((c.id.clone(), widest));
        }
    }

    // The sides of the members kept from before are chords too, after the curves meshed now
    // (numbered from `curves.len()`), so a curve meshed now that crosses one is reported as when
    // they are meshed together. Two kept members are not checked against each other.
    let mut tested: u64 = 0;
    let mut known_curves: Vec<&SketchCurve> = curves.clone();
    'kept_chords: for (ki, k) in kept_curves.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        known_curves.push(*k);
        let kept = kept_curve_elements.get(&k.id).map(Vec::as_slice).unwrap_or_default();
        let nodes: BTreeMap<u32, [f64; 3]> = kept
            .iter()
            .filter_map(|l| s.model.element(*l))
            .flat_map(|e| e.nodes.iter())
            .filter_map(|n| s.model.node(*n).map(|node| (*n, node.xyz)))
            .collect();
        let stops = Stops::of(k, &nodes, tol, &mut tested)?;
        for l in kept {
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
                chords.push(kept_chord(k, curves.len() + ki, &stops, nodes, [a, b], tol, &mut tested)?);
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
        // A cancelled run stops here too: the sweep and its confirmations are bounded only by
        // the work cap.
        fieldcraft_model::progress::check()?;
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
    let (members, sections, sections_removed, unsectioned) =
        if source.members.is_empty() { (Vec::new(), 0, 0, 0) } else { frame_sections(s, &source.members, material, beams)? };
    let frame = !source.members.is_empty();
    Ok(json!({
        "sketch": source.sketch,
        "body": if frame { None } else { Some(&source.body) },
        "frame": frame.then_some(&source.body),
        "members": members,
        "sections": sections,
        "sections_removed": sections_removed,
        // Every member without a section, though `members` lists at most 100.
        "unsectioned": unsectioned,
        "conformed": conform.iter().filter(|c| **c).count(),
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
        "skipped": source.skipped,
        "crossings": {"count": crossing_count, "listed": crossings},
        "unjoined": {"count": unjoined_count, "listed": unjoined},
        "checked": checked,
        "warnings": coarse_warning(&coarse).into_iter().collect::<Vec<_>>(),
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

    /// A semicircle in straight elements of more than 15° is called coarse, by its name; finer, straight or quadratic is not.
    #[test]
    fn a_coarse_curve_is_said() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [-1000, 0], "through": [0, 1000], "end": [1000, 0]}},
            {"command": "sketch.line", "params": {"points": [[1000, 0], [1000, -1000]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        for (divisions, kind, degrees) in [(1, "beam2", "180°"), (4, "beam2", "45°"), (12, "beam2", ""), (4, "beam3", "")] {
            let r = mesh(&mut s, json!({"sketch": "Arch", "divisions": divisions, "kind": kind}));
            let said = r["warnings"].as_array().unwrap();
            assert_eq!(said.len(), usize::from(!degrees.is_empty()), "{r}");
            if let Some(w) = said.first().and_then(serde_json::Value::as_str) {
                assert!(w.starts_with("`a") && w.contains(&format!("up to {degrees}")), "{w}");
            }
        }
    }

    /// A curve that turns one way and back is as coarse as one that only turns, though its middle lies on the chord.
    #[test]
    fn a_coarse_s_is_said() {
        for degrees in [0.0f64, 1.0, 15.0, 90.0, 180.0, 300.0] {
            let half = 0.5 * degrees.to_radians();
            let ratio = if half > 0.0 { half / half.sin() } else { 1.0 };
            assert!((super::turn(ratio) - 2.0 * half).abs() < 1e-6, "{degrees}");
        }
        assert_eq!(super::turn(f64::NAN), 0.0);
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "S"}},
            {"command": "sketch.spline.control_point", "params": {"points": [[0, 0], [1000, 1000], [2000, -1000], [3000, 0]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        for (divisions, said) in [(1, 1), (40, 0)] {
            let r = mesh(&mut s, json!({"sketch": "S", "divisions": divisions}));
            assert_eq!(r["warnings"].as_array().unwrap().len(), said, "{r}");
        }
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

    /// A curve shorter than the distance ends are joined within is skipped, not joined to itself,
    /// and the rest of the sketch is meshed (#1612).
    #[test]
    fn a_curve_shorter_than_the_join_tolerance_is_skipped() {
        // 10 m across: ends within 1e-8 of that, 0.0001 mm, are one joint.
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Tiny"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [10000, 0]]}},
            {"command": "sketch.line", "params": {"points": [[0, 1000], [0.00005, 1000]]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let r = mesh(&mut s, json!({"sketch": "Tiny", "divisions": 1}));
        assert_eq!((r["curves"].as_u64(), r["elements"].as_u64()), (Some(1), Some(1)), "{r}");
        let skipped = r["skipped"].as_array().unwrap();
        assert!(skipped.iter().any(|k| k["curve"] == "l2" && k["why"].as_str().unwrap().contains("joined")), "{r}");
        assert_eq!(s.model.nodes().len(), 2, "{r}");
    }

    /// A curve shortened below the tolerance after it was meshed loses its members when the whole sketch is meshed again.
    #[test]
    fn a_curve_too_short_now_loses_its_old_members() {
        let sketch = |end: f64| {
            json!([
                {"command": "sketch.create", "params": {"plane": "XY", "name": "Tiny"}},
                {"command": "sketch.line", "params": {"points": [[0, 0], [10000, 0]]}},
                {"command": "sketch.line", "params": {"points": [[0, 1000], [end, 1000]]}},
                {"command": "sketch.finish", "params": {}},
            ])
        };
        let (_dir, path) = crate::tests::design_file(&fieldcraft_geometry::script_design(&sketch(500.0).to_string()).unwrap());
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(mesh(&mut s, json!({"sketch": "Tiny", "divisions": 1}))["elements"], 2);
        std::fs::write(&path, fieldcraft_geometry::script_design(&sketch(0.00005).to_string()).unwrap()).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = mesh(&mut s, json!({"sketch": "Tiny", "divisions": 1}));
        assert_eq!((r["elements"].as_u64(), r["replaced"].as_u64()), (Some(1), Some(2)), "{r}");
        assert_eq!((s.model.elements().len(), s.model.nodes().len()), (1, 2), "{r}");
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

    /// A curve end that moved takes its name with it: the node it left, which another member
    /// keeps, gives the name up, so a set on the end finds one node.
    #[test]
    fn a_moved_end_takes_its_name_from_the_node_it_left() {
        let sketch = |top: f64| {
            json!([
                {"command": "sketch.create", "params": {"plane": "XY", "name": "L"}},
                {"command": "sketch.line", "params": {"points": [[0, 0], [0, top]]}},
                {"command": "sketch.line", "params": {"points": [[0, 4000], [3000, 4000]]}},
                {"command": "sketch.finish", "params": {}},
            ])
        };
        let (_dir, path) = crate::tests::design_file(&fieldcraft_geometry::script_design(&sketch(4000.0).to_string()).unwrap());
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        mesh(&mut s, json!({"sketch": "L", "size": 1000}));
        // l1's end dragged down from the corner l2 still starts at.
        std::fs::write(&path, fieldcraft_geometry::script_design(&sketch(3000.0).to_string()).unwrap()).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        mesh(&mut s, json!({"sketch": "L", "curves": ["l1"], "size": 1000}));
        let c = s.model.classification();
        let named: Vec<[f64; 3]> = c
            .nodes()
            .iter()
            .filter(|(_, t)| c.entity(**t).is_some_and(|g| matches!(&g.entity, fieldcraft_model::Entity::Vertex(n) if n == "l1.end")))
            .filter_map(|(n, _)| s.model.node(*n).map(|node| node.xyz))
            .collect();
        assert_eq!(named.len(), 1, "{named:?}");
        assert!((named[0][1] - 3.0).abs() < 1e-9, "{named:?}");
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
        // The brace's end took l2's middle node, and the node took the end's name.
        assert!(vertices(&s).contains("l4.end"), "{:?}", vertices(&s));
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

    /// A kept member that spans more than half a circle keeps to its own arc, whether it runs
    /// between two joints or from the circle's seam: a line meshed later through that arc
    /// crosses it, and one through the arc of its neighbour crosses the neighbour.
    #[test]
    fn a_kept_member_longer_than_half_a_circle_stays_on_its_arc() {
        // The circle's two joints and the later line, as parts of a turn from the seam.
        for (first, second, crossing) in [(0.05, 0.70, 0.375), (0.6, 0.8, 0.3), (0.05, 0.70, 0.85)] {
            let radial = |part: f64, from: f64, to: f64| {
                let (sin, cos) = (std::f64::consts::TAU * part).sin_cos();
                json!([[from * cos, from * sin], [to * cos, to * sin]])
            };
            let (_dir, mut s) = design(json!([
                {"command": "sketch.create", "params": {"plane": "XY", "name": "Ring"}},
                {"command": "sketch.circle.center", "params": {"center": [0, 0], "radius": 1000}},
                {"command": "sketch.line", "params": {"points": radial(first, 1000.0, 1500.0)}},
                {"command": "sketch.line", "params": {"points": radial(second, 1000.0, 1500.0)}},
                {"command": "sketch.line", "params": {"points": radial(crossing, 900.0, 1100.0)}},
                {"command": "sketch.finish", "params": {}},
            ]));
            let ring = mesh(&mut s, json!({"sketch": "Ring", "curves": ["c1", "l1", "l2"], "divisions": 1}));
            assert_eq!((ring["elements"].as_u64(), ring["splits"].as_u64()), (Some(5), Some(2)), "{ring}");
            let r = mesh(&mut s, json!({"sketch": "Ring", "curves": ["l3"], "divisions": 1}));
            assert_eq!(r["crossings"]["count"], 1, "a line at {crossing} of the turn: {r}");
        }
    }

    /// A whole sketch meshed again with no drawn curve left removes the members it had; with none
    /// to remove there is nothing to mesh.
    #[test]
    fn a_sketch_with_no_curves_left_retires_its_members() {
        let (_dir, mut s) = portal();
        mesh(&mut s, json!({"sketch": "Frame", "size": 1000}));
        assert!(!s.model.elements().is_empty());
        let empty = super::Source {
            body: "Frame".into(),
            sketch: Some("Frame".into()),
            curves: Vec::new(),
            all: Vec::new(),
            skipped: Vec::new(),
            vertices: Vec::new(),
            edges: false,
            chordal: 0.0,
            bodies: Vec::new(),
            joined: vec!["Frame".into()],
            members: Vec::new(),
        };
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

    /// A 100 × 50 × 10 box.
    fn block() -> (crate::tests::TempDir, Session) {
        design(json!([{"command": "solid.box", "params": {"length": 100, "width": 50, "height": 10}}]))
    }

    /// The box's longest edges' names, by length.
    fn long_edges(s: &Session) -> Vec<String> {
        let body = &s.design.as_deref().unwrap().bodies[0];
        body.edges().unwrap().into_iter().filter(|e| (e.length - 100.0).abs() < 1e-6).map(|e| e.name).collect()
    }

    #[test]
    fn a_bodys_edges_are_meshed_on_the_body() {
        let (_dir, mut s) = block();
        let edges = long_edges(&s);
        assert_eq!(edges.len(), 4, "{edges:?}");
        let body = s.design.as_deref().unwrap().bodies[0].name.clone();
        let r = mesh(&mut s, json!({"body": body, "edges": [edges[0]], "divisions": 4}));
        assert_eq!((r["elements"].as_u64(), r["nodes"].as_u64(), r["conformed"].as_u64()), (Some(4), Some(5), Some(0)), "{r}");
        assert!(r["sketch"].is_null());
        // Tagged on the body's edge: a set on it takes the members.
        s.execute("model.set.create", &json!({"name": "edge", "geometry": [{"body": body, "edge": edges[0]}]})).unwrap();
        assert_eq!(s.model.resolve_set("edge").unwrap().elements.len(), 4);
        for bad in [
            json!({"body": body, "edges": ["nope"]}),
            json!({"body": "Nope", "edges": [edges[0]]}),
            json!({"body": body, "edges": []}),
            json!({"sketch": "X", "edges": [edges[0]]}),
            json!({"body": body, "edges": [edges[0]], "curves": ["l1"]}),
        ] {
            assert!(s.execute("mesh.line.generate", &bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn stiffeners_take_the_nodes_of_the_shell_mesh_on_their_edge() {
        let (_dir, mut s) = block();
        let shell = s.execute("mesh.shell", &json!({"size": 10})).unwrap();
        assert!(shell["elements"].as_u64().unwrap() > 0, "{shell}");
        let before = s.model.nodes().len();
        let edges = long_edges(&s);
        let body = s.design.as_deref().unwrap().bodies[0].name.clone();
        let r = mesh(&mut s, json!({"body": body, "edges": [edges[0]], "size": 3}));
        assert_eq!(r["conformed"], 1, "{r}");
        // Every node of the members is a node of the shell mesh: none made, the size ignored.
        assert_eq!(r["nodes"], 0, "{r}");
        assert_eq!(s.model.nodes().len(), before);
        assert!(r["elements"].as_u64().unwrap() >= 10, "{r}");
        // Quadratic members put a new middle node on the edge between the shell's nodes.
        let q = mesh(&mut s, json!({"body": body, "edges": [edges[0]], "kind": "beam3"}));
        assert_eq!(q["nodes"], q["elements"], "{q}");
        assert_eq!(q["replaced"], r["elements"], "{q}");
    }

    /// The tag of the box's edge `name`, on `body`.
    fn edge_tags(s: &Session, body: &str, name: &str) -> Vec<u32> {
        let r = fieldcraft_model::GeometryRef::new(body.to_string(), fieldcraft_model::Entity::Edge(name.to_string())).unwrap();
        s.model.classification().tags_selected_by(&r)
    }

    /// A gap in the shell's element edges along an edge is divided at the size, not spanned by
    /// one member, and the edge is not counted as conformed.
    #[test]
    fn a_gap_in_the_shells_edges_is_divided_at_the_size() {
        let (_dir, mut s) = block();
        s.execute("mesh.shell", &json!({"size": 10})).unwrap();
        let edges = long_edges(&s);
        let body = s.design.as_deref().unwrap().bodies[0].name.clone();
        let tags = edge_tags(&s, &body, &edges[0]);
        // The corners of an element's edge on it, by node label.
        let pair_of = |s: &Session, l: u32| -> Option<(u32, u32)> {
            let t = s.model.classification().elements().get(&l)?;
            let (number, _) = t.edges.iter().find(|(_, g)| tags.contains(g))?;
            let e = s.model.element(l)?;
            let local = e.kind.edges().get(usize::from(*number) - 1).copied()?;
            let (a, b) = (*e.nodes.get(local[0])?, *e.nodes.get(local[1])?);
            Some((a.min(b), a.max(b)))
        };
        // An element edge on it, removed from every shell element that has it (the faces on
        // both sides of the edge), so that stretch is a gap.
        let first = *s.model.classification().elements().keys().find(|l| pair_of(&s, **l).is_some()).unwrap();
        let gap = pair_of(&s, first).unwrap();
        let (a, b) = (s.model.node(gap.0).unwrap().xyz, s.model.node(gap.1).unwrap().xyz);
        let gap_length = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
        let on_gap: Vec<u32> = s.model.elements().keys().copied().filter(|l| pair_of(&s, *l) == Some(gap)).collect();
        for l in on_gap {
            s.model.remove_element(l).unwrap();
        }
        // The model's coordinates are SI: the size says its unit.
        let r = mesh(&mut s, json!({"body": body, "edges": [edges[0]], "size": {"value": gap_length / 2.5, "unit": "m"}}));
        assert_eq!(r["conformed"], 0, "{r}");
        // The covered stretches keep one member per element edge; the gap takes three.
        let covered: std::collections::BTreeSet<(u32, u32)> = s
            .model
            .elements()
            .keys()
            .filter(|l| s.model.element(**l).is_some_and(|e| e.kind.dimension() >= 2))
            .filter_map(|l| pair_of(&s, *l))
            .collect();
        assert_eq!(r["elements"].as_u64().unwrap(), covered.len() as u64 + 3, "{r}");
    }

    /// A shell triangle of `body`'s mesh on nodes 1..=3 at `corners` (metres), tagged on the
    /// body's first face, so it is the body's own mesh.
    fn mesh_triangle(s: &mut Session, body: &str, corners: [[f64; 3]; 3]) {
        use fieldcraft_model::{ElementKind, Entity, GeometryRef};
        for (n, x) in (1u32..).zip(corners) {
            s.model.set_node(n, x).unwrap();
        }
        s.model.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        let face = s.design.as_deref().unwrap().body(body).unwrap().faces()[0].name.clone();
        let tag = s.model.geometry_tag(&GeometryRef::new(body.to_string(), Entity::Face(face)).unwrap()).unwrap();
        s.model.tag_element(1, tag).unwrap();
    }

    /// The edge of the design's first body that `pick` (its polyline, in millimetres) chooses.
    fn edge_named(s: &Session, pick: impl Fn(&fieldcraft_geometry::Edge) -> bool) -> (String, String) {
        let shape = &s.design.as_deref().unwrap().bodies[0];
        let edge = shape.edges().unwrap().into_iter().find(|e| pick(e)).unwrap();
        (shape.name.clone(), edge.name)
    }

    /// Two nodes of the body's mesh on a closed edge do not tell which way round it the element
    /// edge between them goes: the edge is divided by `divisions`, not taken as covered.
    #[test]
    fn two_mesh_nodes_on_a_closed_edge_do_not_cover_it() {
        let (_dir, mut s) = design(json!([{"command": "solid.cylinder", "params": {"diameter": 20, "height": 10, "base": [0, 0, 0], "axis": "Z"}}]));
        let circumference = 20.0 * std::f64::consts::PI;
        let (body, rim) = edge_named(&s, |e| (e.length - circumference).abs() < 0.5 && e.points.iter().all(|p| p[2].abs() < 1e-6));
        // A triangle across the rim, two corners at the ends of a diameter.
        mesh_triangle(&mut s, &body, [[0.01, 0.0, 0.0], [-0.01, 0.0, 0.0], [0.0, 0.0, 0.005]]);
        let r = mesh(&mut s, json!({"body": body, "edges": [rim], "divisions": 6}));
        assert_eq!((r["conformed"].as_u64(), r["elements"].as_u64()), (Some(0), Some(6)), "{r}");
    }

    /// A hole's rim that a shell mesh covers end to end, with no mesh node at its CAD seam, starts
    /// at a corner of the mesh: the element edge across the seam is one member and the rim is
    /// conformed, with no node made; a quadratic member across the seam has its middle node on
    /// the rim, halfway along its arc (#1581).
    #[test]
    fn a_covered_closed_edge_starts_at_a_mesh_corner_not_its_seam() {
        use fieldcraft_model::{ElementKind, Entity, GeometryRef};
        let (_dir, mut s) = design(json!([{"command": "solid.cylinder", "params": {"diameter": 20, "height": 10, "base": [0, 0, 0], "axis": "Z"}}]));
        let circumference = 20.0 * std::f64::consts::PI;
        let (body, rim) = edge_named(&s, |e| (e.length - circumference).abs() < 0.5 && e.points.iter().all(|p| p[2].abs() < 1e-6));
        let curve = s.design.as_deref().unwrap().body(&body).unwrap().edge_curves(std::slice::from_ref(&rim)).unwrap().remove(0);
        assert!(curve.closed, "{curve:?}");
        // Six triangles fanned from the centre to six rim nodes halfway between sixths of the
        // rim from its seam, so none lies on the seam; each rim side tagged with the rim.
        let at: Vec<f64> = (0..6).map(|i| (i as f64 + 0.5) * curve.length / 6.0).collect();
        let rim_points = curve.points_at(&at).unwrap();
        s.model.set_node(1, [0.0; 3]).unwrap();
        for (n, x) in (2u32..).zip(&rim_points) {
            s.model.set_node(n, fieldcraft_model::units::geometry_point(*x)).unwrap();
        }
        let face = s.design.as_deref().unwrap().body(&body).unwrap().faces()[0].name.clone();
        let face_tag = s.model.geometry_tag(&GeometryRef::new(body.clone(), Entity::Face(face)).unwrap()).unwrap();
        let rim_tag = s.model.geometry_tag(&GeometryRef::new(body.clone(), Entity::Edge(rim.clone())).unwrap()).unwrap();
        for i in 0..6u32 {
            let l = i + 1;
            s.model.set_element(l, ElementKind::Tri3, vec![1, 2 + i, 2 + (i + 1) % 6]).unwrap();
            s.model.tag_element(l, face_tag).unwrap();
            s.model.tag_element_edge(l, 2, rim_tag).unwrap();
        }
        let r = mesh(&mut s, json!({"body": body, "edges": [rim], "divisions": 4}));
        assert_eq!((r["conformed"].as_u64(), r["elements"].as_u64(), r["nodes"].as_u64()), (Some(1), Some(6), Some(0)), "{r}");
        assert_eq!(s.model.nodes().len(), 7, "{r}");
        assert!(distinct_elements(&s), "{r}");
        let q = mesh(&mut s, json!({"body": body, "edges": [rim], "kind": "beam3"}));
        assert_eq!((q["conformed"].as_u64(), q["elements"].as_u64(), q["nodes"].as_u64()), (Some(1), Some(6), Some(6)), "{q}");
        let radius = fieldcraft_model::units::geometry_length(10.0);
        let d = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
        for e in s.model.elements().values().filter(|e| e.kind == ElementKind::Beam3) {
            let x = |i: usize| s.model.node(e.nodes[i]).unwrap().xyz;
            assert!((d(x(2), [0.0, 0.0, x(2)[2]]) - radius).abs() < 1e-9 * radius.max(1.0) && x(2)[2].abs() < 1e-12, "{e:?}");
            assert!((d(x(0), x(2)) - d(x(2), x(1))).abs() < 1e-9, "{e:?}");
        }
    }

    /// An element edge tagged with one edge of the body is that edge's, not another's that joins
    /// the same two corners: the diameter of a D-shaped body is covered by it, its arc is not.
    #[test]
    fn an_element_edge_on_one_edge_does_not_cover_another_with_the_same_ends() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "D"}},
            {"command": "sketch.line", "params": {"points": [[-10, 0], [10, 0]]}},
            {"command": "sketch.arc.three_point", "params": {"start": [10, 0], "through": [0, 10], "end": [-10, 0]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 10, "body_name": "Half"}},
        ]));
        let flat = |e: &fieldcraft_geometry::Edge| e.points.iter().all(|p| p[2].abs() < 1e-6);
        let (body, diameter) = edge_named(&s, |e| flat(e) && (e.length - 20.0).abs() < 1e-6);
        let (_, arc) = edge_named(&s, |e| flat(e) && (e.length - 10.0 * std::f64::consts::PI).abs() < 0.5);
        mesh_triangle(&mut s, &body, [[-0.01, 0.0, 0.0], [0.01, 0.0, 0.0], [0.0, -0.005, 0.0]]);
        let tag = s
            .model
            .geometry_tag(&fieldcraft_model::GeometryRef::new(body.clone(), fieldcraft_model::Entity::Edge(diameter.clone())).unwrap())
            .unwrap();
        s.model.tag_element_edge(1, 1, tag).unwrap();
        let r = mesh(&mut s, json!({"body": body, "edges": [diameter, arc], "divisions": 4}));
        // The diameter is the triangle's edge, one member; the arc is divided in four.
        assert_eq!((r["conformed"].as_u64(), r["elements"].as_u64()), (Some(1), Some(5)), "{r}");
    }

    /// The D-shaped body (a 20 mm diameter and a half circle, 10 mm deep) with one untagged six-node
    /// triangle of its mesh on the diameter, the middle node of its edge on the diameter at `mid`
    /// (metres): the body and the diameter's name.
    fn d_with_a_tri6(mid: [f64; 3]) -> (crate::tests::TempDir, Session, String, String) {
        use fieldcraft_model::{ElementKind, Entity, GeometryRef};
        let (dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "D"}},
            {"command": "sketch.line", "params": {"points": [[-10, 0], [10, 0]]}},
            {"command": "sketch.arc.three_point", "params": {"start": [10, 0], "through": [0, 10], "end": [-10, 0]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 10, "body_name": "Half"}},
        ]));
        let flat = |e: &fieldcraft_geometry::Edge| e.points.iter().all(|p| p[2].abs() < 1e-6);
        let (body, diameter) = edge_named(&s, |e| flat(e) && (e.length - 20.0).abs() < 1e-6);
        let nodes = [[-0.01, 0.0, 0.0], [0.01, 0.0, 0.0], [0.0, -0.005, 0.0], mid, [0.005, -0.0025, 0.0], [-0.005, -0.0025, 0.0]];
        for (n, x) in (1u32..).zip(nodes) {
            s.model.set_node(n, x).unwrap();
        }
        s.model.set_element(1, ElementKind::Tri6, vec![1, 2, 3, 4, 5, 6]).unwrap();
        let face = s.design.as_deref().unwrap().body(&body).unwrap().faces()[0].name.clone();
        let tag = s.model.geometry_tag(&GeometryRef::new(body.clone(), Entity::Face(face)).unwrap()).unwrap();
        s.model.tag_element(1, tag).unwrap();
        (dir, s, body, diameter)
    }

    /// An untagged quadratic element edge whose middle node lies off the body's edge (2 mm into
    /// the face) does not cover it: a quadratic member would reuse that node, off the edge. The
    /// edge is divided along itself, every member's node on it.
    #[test]
    fn an_untagged_quadratic_edge_with_its_middle_off_the_edge_does_not_cover_it() {
        let (_dir, mut s, body, diameter) = d_with_a_tri6([0.0, -0.002, 0.0]);
        let r = mesh(&mut s, json!({"body": body, "edges": [diameter], "kind": "beam3", "divisions": 2}));
        assert_eq!((r["conformed"].as_u64(), r["elements"].as_u64()), (Some(0), Some(2)), "{r}");
        for e in s.model.elements().values().filter(|e| e.kind == fieldcraft_model::ElementKind::Beam3) {
            for n in &e.nodes {
                let x = s.model.node(*n).unwrap().xyz;
                assert!(x[1].abs() < 1e-12 && x[2].abs() < 1e-12, "{e:?}: node {n} at {x:?}");
            }
        }
    }

    /// Two untagged quadratic element edges between the same corners, one with its middle node 2 mm
    /// off the body's edge and one with it on the edge: the second covers the edge, whichever has
    /// the lower label.
    #[test]
    fn a_middle_on_the_edge_covers_it_beside_one_that_is_off() {
        for (off, on) in [(4u32, 8u32), (8, 4)] {
            let place = |n: u32| if n == off { [0.0, -0.002, 0.0] } else { [0.0; 3] };
            let (_dir, mut s, body, diameter) = d_with_a_tri6(place(4));
            s.model.set_node(7, [0.0, -0.005, 0.001]).unwrap();
            s.model.set_node(8, place(8)).unwrap();
            s.model.set_element(2, fieldcraft_model::ElementKind::Tri6, vec![1, 2, 7, 8, 5, 6]).unwrap();
            let tag = s.model.classification().elements()[&1].region.unwrap();
            s.model.tag_element(2, tag).unwrap();
            let r = mesh(&mut s, json!({"body": body, "edges": [diameter], "kind": "beam3", "divisions": 2}));
            assert_eq!((r["conformed"].as_u64(), r["elements"].as_u64()), (Some(1), Some(1)), "{r}");
            let member = s.model.elements().values().find(|e| e.kind == fieldcraft_model::ElementKind::Beam3).unwrap();
            assert_eq!(member.nodes[2], on, "{member:?}");
        }
    }

    /// A stretch is followed only where all of it stays within reach of the element edge: an S
    /// whose ends and middle lie on the chord leaves it by 0.5 between them, and a circle is
    /// measured across its seam, where its sagitta is 1 − cos 0.1 = 0.005.
    #[test]
    fn a_stretch_is_checked_all_along_not_at_its_middle() {
        use std::collections::BTreeMap;

        use super::{Piece, SketchCurve, follows};
        let points = vec![[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [3.0, -0.5, 0.0], [4.0, 0.0, 0.0]];
        let length = 2.0 * (1.25f64.sqrt() + 0.5 * 5f64.sqrt());
        let s_shape = SketchCurve { id: "s".into(), three_d: false, exact: false, closed: false, length, pieces: vec![Piece::Polyline { points }] };
        let on = BTreeMap::from([(1, 0.0), (2, length)]);
        let xyz = |n: u32| Some([if n == 1 { 0.0 } else { 4.0 }, 0.0, 0.0]);
        for (reach, follow) in [(0.4, false), (0.6, true)] {
            let mut work = 0;
            assert_eq!(follows(&s_shape, &on, &xyz, [1, 2, 0], false, reach, &mut work).unwrap(), follow, "{reach}");
            assert!(work > 0 && work < 10_000, "{work}");
        }
        let round = std::f64::consts::TAU;
        let circle = Piece::Arc { center: [0.0; 3], x_axis: [1.0, 0.0, 0.0], y_axis: [0.0, 1.0, 0.0], radius: 1.0, sweep: round };
        let circle = SketchCurve { id: "c".into(), three_d: false, exact: true, closed: true, length: round, pieces: vec![circle] };
        let on = BTreeMap::from([(1, 0.1), (2, round - 0.1)]);
        let xyz = |n: u32| Some([libm::cos(0.1), if n == 1 { libm::sin(0.1) } else { -libm::sin(0.1) }, 0.0]);
        for (reach, follow) in [(0.004, false), (0.006, true)] {
            assert_eq!(follows(&circle, &on, &xyz, [1, 2, 0], true, reach, &mut 0).unwrap(), follow, "{reach}");
        }
    }

    /// Meshing a body's edge again with quadratic members, over a quadratic mesh whose middle node
    /// the first run shared, gives the same single conformed member: the middle node the body's
    /// mesh still uses is no joint that would split its element edge.
    #[test]
    fn a_quadratic_remesh_over_a_quadratic_mesh_keeps_its_members() {
        let (_dir, mut s, body, diameter) = d_with_a_tri6([0.0; 3]);
        for _ in 0..2 {
            let r = mesh(&mut s, json!({"body": body, "edges": [diameter], "kind": "beam3", "divisions": 2}));
            assert_eq!((r["conformed"].as_u64(), r["elements"].as_u64(), r["nodes"].as_u64()), (Some(1), Some(1), Some(0)), "{r}");
            let members: Vec<&fieldcraft_model::Element> =
                s.model.elements().values().filter(|e| e.kind == fieldcraft_model::ElementKind::Beam3).collect();
            assert_eq!(members.len(), 1);
            assert_eq!(members[0].nodes[2], 4, "{:?}", members[0]);
        }
    }

    /// An untagged element edge across a curved edge, with nodes only at the edge's ends, is a
    /// chord of it, not a cover: the edge is divided along its own curve and not conformed, while
    /// the straight edge the element edge lies on is still covered by it (#1613).
    #[test]
    fn an_untagged_chord_across_a_curved_edge_does_not_cover_it() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "D"}},
            {"command": "sketch.line", "params": {"points": [[-10, 0], [10, 0]]}},
            {"command": "sketch.arc.three_point", "params": {"start": [10, 0], "through": [0, 10], "end": [-10, 0]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 10, "body_name": "Half"}},
        ]));
        let flat = |e: &fieldcraft_geometry::Edge| e.points.iter().all(|p| p[2].abs() < 1e-6);
        let (body, diameter) = edge_named(&s, |e| flat(e) && (e.length - 20.0).abs() < 1e-6);
        let (_, arc) = edge_named(&s, |e| flat(e) && (e.length - 10.0 * std::f64::consts::PI).abs() < 0.5);
        // One element of the body's mesh, its edges untagged as a solid mesh's are: one of them
        // spans the arc's two ends.
        mesh_triangle(&mut s, &body, [[-0.01, 0.0, 0.0], [0.01, 0.0, 0.0], [0.0, -0.005, 0.0]]);
        let r = mesh(&mut s, json!({"body": body, "edges": [arc], "divisions": 4}));
        assert_eq!((r["conformed"].as_u64(), r["elements"].as_u64()), (Some(0), Some(4)), "{r}");
        let r = mesh(&mut s, json!({"body": body, "edges": [diameter, arc], "divisions": 4}));
        assert_eq!((r["conformed"].as_u64(), r["elements"].as_u64()), (Some(1), Some(5)), "{r}");
    }

    /// A tet mesh tags no element edges: the members still take its nodes along the edge.
    #[test]
    fn members_take_the_nodes_of_a_tet_mesh_on_their_edge() {
        let (_dir, mut s) = block();
        let body = s.design.as_deref().unwrap().bodies[0].name.clone();
        s.execute("mesh.tet.generate", &json!({"body": body, "size": 10})).unwrap();
        let before = s.model.nodes().len();
        let edges = long_edges(&s);
        let r = mesh(&mut s, json!({"body": body, "edges": [edges[0]], "size": 3}));
        assert_eq!((r["conformed"].as_u64(), r["nodes"].as_u64()), (Some(1), Some(0)), "{r}");
        assert_eq!(s.model.nodes().len(), before);
        // Linear members on a quadratic mesh span its element edges, middle nodes and all.
        let (_dir, mut s) = block();
        s.execute("mesh.tet.generate", &json!({"body": body, "size": 10, "order": "quadratic"})).unwrap();
        let linear = mesh(&mut s, json!({"body": body, "edges": [edges[0]]}));
        let quadratic = mesh(&mut s, json!({"body": body, "edges": [edges[0]], "kind": "beam3"}));
        assert_eq!(linear["elements"], quadratic["elements"], "{linear} {quadratic}");
        assert_eq!((quadratic["nodes"].as_u64(), quadratic["conformed"].as_u64()), (Some(0), Some(1)), "{quadratic}");
    }

    /// A member that reuses the shell's node at a corner of the box gives the node the corner's
    /// vertex, so a set on the vertex finds it.
    #[test]
    fn a_reused_corner_node_takes_the_bodys_vertex() {
        let (_dir, mut s) = block();
        s.execute("mesh.shell", &json!({"size": 10})).unwrap();
        let edges = long_edges(&s);
        let body = s.design.as_deref().unwrap().bodies[0].name.clone();
        mesh(&mut s, json!({"body": body, "edges": [edges[0]]}));
        let vertices = s.design.as_deref().unwrap().bodies[0].vertices().unwrap();
        let c = s.model.classification();
        let tagged: Vec<String> = c
            .nodes()
            .values()
            .filter_map(|t| c.entity(*t))
            .filter_map(|g| match &g.entity {
                fieldcraft_model::Entity::Vertex(name) => Some(name.clone()),
                _ => None,
            })
            .collect();
        let named = vertices.iter().filter(|v| tagged.contains(&v.name)).count();
        assert!(named >= 2, "{tagged:?}");
    }

    /// The portal of [`portal`] without its brace, made of SolidCraft frame members of `profile`,
    /// and a steel to section them with; the feature's `F<id>`.
    fn frame(profile: serde_json::Value) -> (crate::tests::TempDir, Session, String) {
        frame_with(json!({"sketch": "Frame", "profile": profile}))
    }

    /// [`frame`] with the Frame Member feature's parameters given whole.
    fn frame_with(member: serde_json::Value) -> (crate::tests::TempDir, Session, String) {
        let (dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XZ", "name": "Frame"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [0, 4000], [3000, 4000], [3000, 0]]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "frame.member", "params": member},
        ]));
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}),
        )
        .unwrap();
        let id = s.design.as_deref().unwrap().frames()[0].0;
        (dir, s, format!("F{id}"))
    }

    #[test]
    fn a_frame_of_round_tube_becomes_beams_with_pipe_sections_as_drawn() {
        let (_dir, mut s, f) = frame(json!({"kind": "round_tube", "diameter": 60, "wall": 4}));
        let r = mesh(&mut s, json!({"frame": f, "size": 1000, "material": "Steel"}));
        // Columns of four elements and a beam of three, sharing the corners.
        assert_eq!((r["elements"].as_u64(), r["nodes"].as_u64(), r["sections"].as_u64()), (Some(11), Some(12), Some(3)), "{r}");
        let members = r["members"].as_array().unwrap();
        assert_eq!(members.len(), 3);
        for m in members {
            assert!(m["unsectioned"].is_null(), "{m}");
            // The reply is in the display system's millimetres.
            assert_eq!(m["section"], json!({"type": "pipe", "radius": 30.0, "thickness": 4.0}), "{m}");
            let body = m["sectioned"].as_str().unwrap();
            // Named after the member's body, as a model name.
            assert_eq!(Some(body.to_string()), fieldcraft_model::suggest_name(m["body"].as_str().unwrap()), "{m}");
            // A set of the member's elements, a pipe section in SI, the profile's width along its x.
            let set = s.model.resolve_set(body).unwrap();
            let expected = if m["curve"] == "l2" { 3 } else { 4 };
            assert_eq!(set.elements.len(), expected, "{m}");
            let section = s.model.section(body).unwrap();
            let fieldcraft_model::SectionKind::Beam { profile: fieldcraft_model::BeamProfile::Pipe { radius, thickness }, orientation } =
                section.kind
            else {
                panic!("{section:?}")
            };
            assert!((radius - 0.03).abs() < 1e-12 && (thickness - 0.004).abs() < 1e-12, "{section:?}");
            let o: Vec<f64> = m["orientation"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
            assert!(o.iter().zip(orientation).all(|(a, b)| (a - b).abs() < 1e-12), "{m}");
            if m["curve"] == "l2" {
                // The beam runs along x with its profile's y up: its width is across the frame.
                assert!(orientation[1].abs() > 1.0 - 1e-9, "{m}");
            }
        }
        // Meshed again: the elements and the sections are replaced, not added.
        let again = mesh(&mut s, json!({"frame": f, "size": 1000, "material": "Steel"}));
        assert_eq!((again["elements"].as_u64(), again["sections"].as_u64()), (Some(11), Some(3)), "{again}");
        assert_eq!(s.model.elements().len(), 11);
        assert_eq!(s.model.sections().len(), 3);
        // Without a material the sections keep the one they had; as rods they are removed (a rod
        // carries no beam section), and the sets stay.
        let kept = mesh(&mut s, json!({"frame": f, "size": 1000}));
        assert_eq!(kept["sections"], 3, "{kept}");
        assert!(s.model.sections().values().all(|sec| sec.material == "Steel"));
        let rods = mesh(&mut s, json!({"frame": f, "size": 1000, "kind": "rod2"}));
        assert_eq!((rods["sections"].as_u64(), rods["sections_removed"].as_u64()), (Some(0), Some(3)), "{rods}");
        assert!(s.model.sections().is_empty());
        assert!(rods["members"].as_array().unwrap().iter().all(|m| s.model.set(&section_name(m["body"].as_str().unwrap())).is_some()), "{rods}");
    }

    /// A frame member is tagged on its own body with the curve it follows, which the body does not
    /// name itself: opening the design again finds it, so the members and a set on one are not
    /// stale.
    #[test]
    fn reopening_the_design_after_meshing_a_frame_finds_its_members() {
        let commands = json!([
            {"command": "sketch.create", "params": {"plane": "XZ", "name": "Frame"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [0, 4000], [3000, 4000], [3000, 0]]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "frame.member", "params": {"sketch": "Frame", "profile": {"kind": "round_tube", "diameter": 60, "wall": 4}}},
        ]);
        let (_dir, path) = crate::tests::design_file(&fieldcraft_geometry::script_design(&commands.to_string()).unwrap());
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let f = format!("F{}", s.design.as_deref().unwrap().frames()[0].0);
        let r = mesh(&mut s, json!({"frame": f, "size": 1000}));
        let beam = r["members"].as_array().unwrap().iter().find(|m| m["curve"] == "l2").unwrap()["body"].as_str().unwrap().to_string();
        s.execute("model.set.create", &json!({"name": "beam", "geometry": [{"body": beam, "edge": "l2"}]})).unwrap();
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(r["related"], true, "{r}");
        assert_eq!(r["stale"], json!({"mesh_bodies": [], "sets": [], "seeds": [], "references": []}), "{r}");
        assert_eq!(s.model.resolve_set("beam").unwrap().elements.len(), 3);
    }

    #[test]
    fn a_frame_of_rounded_tube_is_meshed_without_sections() {
        let (_dir, mut s, f) = frame(json!({"kind": "rect_tube", "width": 40, "height": 40, "wall": 3}));
        let r = mesh(&mut s, json!({"frame": f, "divisions": 2, "material": "Steel"}));
        assert_eq!((r["elements"].as_u64(), r["sections"].as_u64()), (Some(6), Some(0)), "{r}");
        assert!(r["members"].as_array().unwrap().iter().all(|m| m["section"].is_null() && m["unsectioned"].is_string()), "{r}");
        assert!(s.model.sections().is_empty());
        // One member only, by its body.
        let body = r["members"][0]["body"].as_str().unwrap().to_string();
        let one = mesh(&mut s, json!({"frame": f, "members": [body], "divisions": 3}));
        assert_eq!(one["elements"], 3, "{one}");
        assert_eq!(one["replaced"], 2, "{one}");
        for bad in [
            json!({"frame": f, "sketch": "Frame"}),
            json!({"frame": f, "members": ["Nope"]}),
            json!({"frame": f, "material": "Nope"}),
            json!({"frame": f, "material": "Steel", "kind": "rod2"}),
            json!({"frame": "Nope"}),
            json!({"sketch": "Frame", "material": "Steel"}),
            json!({"frame": 3}),
        ] {
            assert!(s.execute("mesh.line.generate", &bad).is_err(), "{bad}");
        }
    }

    /// The members' bodies of a frame, by curve id.
    fn member_bodies(s: &Session, f: &str) -> std::collections::BTreeMap<String, String> {
        let frame = s.design.as_deref().unwrap().frame_members(f).unwrap();
        frame.members.into_iter().map(|m| (m.curve.id, m.body)).collect()
    }

    /// The name of the set and section a member's meshing makes, from its body's.
    fn section_name(body: &str) -> String {
        fieldcraft_model::suggest_name(body).unwrap()
    }

    /// The orientation of the section a member was given.
    fn orientation(s: &Session, body: &str) -> [f64; 3] {
        match s.model.section(&section_name(body)).map(|sec| &sec.kind) {
            Some(fieldcraft_model::SectionKind::Beam { orientation, .. }) => *orientation,
            other => panic!("{other:?}"),
        }
    }

    /// A member turned on its own (a Rotate step) is sectioned as its body lies, not as the
    /// feature's angle alone would place it.
    #[test]
    fn a_turned_member_takes_its_axes_from_its_body() {
        let bar = json!({"kind": "bar", "width": 40, "height": 20});
        let (_dir, mut s, f) = frame(bar.clone());
        mesh(&mut s, json!({"frame": f, "divisions": 1, "material": "Steel"}));
        let beam = member_bodies(&s, &f)["l2"].clone();
        let plain = orientation(&s, &beam);
        let (_dir, mut s, f) = frame_with(json!({"sketch": "Frame", "profile": bar, "turns": {"l2": 90}}));
        let r = mesh(&mut s, json!({"frame": f, "divisions": 1, "material": "Steel"}));
        assert_eq!(r["sections"], 3, "{r}");
        let beam = member_bodies(&s, &f)["l2"].clone();
        let turned = orientation(&s, &beam);
        // The width turns a quarter about the beam's line (x): square to where it was.
        let dot: f64 = plain.iter().zip(turned).map(|(a, b)| a * b).sum();
        assert!(dot.abs() < 1e-9 && turned[0].abs() < 1e-9, "{plain:?} {turned:?}");
    }

    /// `locate` is measured from the profile's own origin (its corner on a bar): the bar's middle
    /// on the line is centred and sectioned; its corner on the line is an offset, and is not.
    #[test]
    fn a_located_member_is_sectioned_only_on_its_centroid() {
        let bar = json!({"kind": "bar", "width": 40, "height": 20});
        let (_dir, mut s, f) = frame_with(json!({"sketch": "Frame", "profile": bar, "locate": [20, 10]}));
        let r = mesh(&mut s, json!({"frame": f, "divisions": 1, "material": "Steel"}));
        assert_eq!(r["sections"], 3, "{r}");
        let (_dir, mut s, f) = frame_with(json!({"sketch": "Frame", "profile": bar, "locate": [-20, -10]}));
        let r = mesh(&mut s, json!({"frame": f, "divisions": 1, "material": "Steel"}));
        assert_eq!(r["sections"], 0, "{r}");
        assert!(r["members"].as_array().unwrap().iter().all(|m| m["unsectioned"].as_str().is_some_and(|w| w.contains("off"))), "{r}");
    }

    /// A section or set of a member's name the command did not make is the user's: refused.
    #[test]
    fn a_users_section_of_a_members_name_is_not_replaced() {
        let (_dir, mut s, f) = frame(json!({"kind": "round_tube", "diameter": 60, "wall": 4}));
        let rail = member_bodies(&s, &f)["l2"].clone();
        let name = section_name(&rail);
        let edge = fieldcraft_model::GeometryRef::new(rail.clone(), fieldcraft_model::Entity::Edge("l1".into())).unwrap();
        s.model.add_set("Other", fieldcraft_model::Set::of_geometry(vec![edge])).unwrap();
        let section = fieldcraft_model::Section {
            set: "Other".into(),
            material: "Steel".into(),
            kind: fieldcraft_model::SectionKind::Beam {
                profile: fieldcraft_model::BeamProfile::Circle { radius: 0.01 },
                orientation: [0.0, 1.0, 0.0],
            },
            formulation: Default::default(),
            reference_point: None,
        };
        s.model.add_section(&name, section.clone()).unwrap();
        let err = s.execute("mesh.line.generate", &json!({"frame": f, "material": "Steel"})).unwrap_err().to_string();
        assert!(err.contains(&name) && err.contains(&rail), "{err}");
        assert_eq!(s.model.section(&name), Some(&section));
        assert!(s.model.elements().is_empty());
    }

    /// The same on the member's own set, before the member is meshed: a profile of the user's own is not taken for the
    /// command's. The command's section is still found after its mesh is cleared, and replaced.
    #[test]
    fn a_users_section_on_a_members_set_is_not_replaced() {
        let (_dir, mut s, f) = frame(json!({"kind": "round_tube", "diameter": 60, "wall": 4}));
        let rail = member_bodies(&s, &f)["l2"].clone();
        let name = section_name(&rail);
        let edge = fieldcraft_model::GeometryRef::new(rail.clone(), fieldcraft_model::Entity::Edge("l2".into())).unwrap();
        s.model.add_set(&name, fieldcraft_model::Set::of_geometry(vec![edge])).unwrap();
        let section = fieldcraft_model::Section {
            set: name.clone(),
            material: "Steel".into(),
            kind: fieldcraft_model::SectionKind::Beam {
                profile: fieldcraft_model::BeamProfile::Circle { radius: 0.01 },
                orientation: [0.0, 1.0, 0.0],
            },
            formulation: Default::default(),
            reference_point: None,
        };
        s.model.add_section(&name, section.clone()).unwrap();
        for p in [json!({"frame": f, "material": "Steel"}), json!({"frame": f, "kind": "rod2"})] {
            let err = s.execute("mesh.line.generate", &p).unwrap_err().to_string();
            assert!(err.contains(&name) && err.contains(&rail), "{err}");
        }
        assert_eq!(s.model.section(&name), Some(&section));
        s.model.remove_section(&name).unwrap();
        mesh(&mut s, json!({"frame": f, "divisions": 1, "material": "Steel"}));
        let bodies: Vec<String> = member_bodies(&s, &f).into_values().collect();
        s.execute("mesh.clear", &json!({"bodies": bodies})).unwrap();
        assert!(s.model.elements().is_empty());
        let r = mesh(&mut s, json!({"frame": f, "divisions": 1}));
        assert_eq!(r["sections"], 3, "{r}");
    }

    /// A user's set and beam section with a meshed member's name and edge, just as the command
    /// would make them, are still the user's (#1758): refused, and kept. The command's own section
    /// stays its own through a rename of the section and a saved model.
    #[test]
    fn a_users_section_on_a_meshed_member_is_not_taken_for_the_commands() {
        let (_dir, mut s, f) = frame(json!({"kind": "round_tube", "diameter": 60, "wall": 4}));
        let rail = member_bodies(&s, &f)["l2"].clone();
        let name = section_name(&rail);
        mesh(&mut s, json!({"frame": f, "divisions": 1, "material": "Steel"}));
        assert_eq!(s.model.made_sections().len(), 3);
        let section = s.model.section(&name).unwrap().clone();
        s.model.remove_section(&name).unwrap();
        assert!(!s.model.made_sections().contains(&name));
        s.model.add_section(&name, section.clone()).unwrap();
        for kind in ["rod2", "beam2"] {
            let err = s.execute("mesh.line.generate", &json!({"frame": f, "kind": kind, "divisions": 1})).unwrap_err().to_string();
            assert!(err.contains(&name) && err.contains(&rail), "{err}");
        }
        assert_eq!(s.model.section(&name), Some(&section));

        let own = s.model.made_sections().first().cloned().unwrap();
        let saved = serde_json::to_string(&s.model).unwrap();
        let mut back: fieldcraft_model::Model = serde_json::from_str(&saved).unwrap();
        assert_eq!(back.made_sections(), s.model.made_sections());
        back.rename(fieldcraft_model::rename::Kind::Section, &own, "Renamed").unwrap();
        assert!(back.made_sections().contains("Renamed") && !back.made_sections().contains(&own));

        // Meshed again, the renamed section is replaced under its new name, then removed by rods.
        s.model.remove_section(&name).unwrap();
        s.model.rename(fieldcraft_model::rename::Kind::Section, &own, "Renamed").unwrap();
        mesh(&mut s, json!({"frame": f, "kind": "beam2", "divisions": 2, "material": "Steel"}));
        assert!(s.model.section("Renamed").is_some() && s.model.section(&own).is_none());
        assert_eq!((s.model.sections().len(), s.model.made_sections().len()), (3, 3));
        mesh(&mut s, json!({"frame": f, "kind": "rod2", "divisions": 1}));
        assert!(s.model.sections().is_empty() && s.model.made_sections().is_empty());
    }

    /// The middle node of a quadratic beam, listed in a set and then meshed away, does not come
    /// back elsewhere under its label (#1758).
    #[test]
    fn a_label_a_set_still_lists_is_not_given_again() {
        let (_dir, mut s) = portal();
        mesh(&mut s, json!({"sketch": "Frame", "kind": "beam3", "divisions": 1}));
        let top = *s.model.nodes().keys().next_back().unwrap();
        s.execute("model.set.create", &json!({"name": "Middle", "nodes": [top]})).unwrap();
        mesh(&mut s, json!({"sketch": "Frame", "kind": "beam2", "divisions": 1}));
        assert!(!s.model.nodes().contains_key(&top), "the middle nodes are gone");
        mesh(&mut s, json!({"sketch": "Frame", "kind": "beam2", "divisions": 4}));
        assert!(!s.model.nodes().contains_key(&top), "node {top} is another node now");
        assert_eq!(s.model.last_node_label(), *s.model.nodes().keys().next_back().unwrap());
    }

    /// One member meshed again keeps meeting the members it was joined to.
    #[test]
    fn a_member_meshed_again_keeps_its_joints() {
        let (_dir, mut s, f) = frame(json!({"kind": "round_tube", "diameter": 60, "wall": 4}));
        mesh(&mut s, json!({"frame": f, "size": 1000}));
        assert_eq!(s.model.nodes().len(), 12);
        let beam = member_bodies(&s, &f)["l2"].clone();
        let r = mesh(&mut s, json!({"frame": f, "members": [beam], "divisions": 2}));
        // Three elements become two: one new middle node, the ends the columns' tops.
        assert_eq!((r["elements"].as_u64(), r["nodes"].as_u64(), r["replaced"].as_u64()), (Some(2), Some(1), Some(3)), "{r}");
        assert_eq!(s.model.nodes().len(), 11);
    }

    /// An arc member, which SolidCraft sweeps along its path with no member record, is found by
    /// its body and meshed on its arc.
    #[test]
    fn an_arc_member_is_found_by_its_body() {
        let (_dir, s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XZ", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [0, 0], "end": [2000, 0], "through": [1000, 1000]}},
            {"command": "sketch.finish", "params": {}},
        ]));
        let arc = s.design.as_deref().unwrap().sketch_curves().unwrap()[0].curves[0].id.clone();
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XZ", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [0, 0], "end": [2000, 0], "through": [1000, 1000]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "frame.member", "params": {"sketch": "Arch", "profile": {"kind": "round_tube", "diameter": 60, "wall": 4}, "lines": [arc.clone()]}},
        ]));
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}),
        )
        .unwrap();
        let f = format!("F{}", s.design.as_deref().unwrap().frames()[0].0);
        let r = mesh(&mut s, json!({"frame": f, "divisions": 8, "material": "Steel"}));
        assert_eq!((r["elements"].as_u64(), r["sections"].as_u64()), (Some(8), Some(1)), "{r}");
        assert_eq!(r["members"][0]["curve"], arc.as_str(), "{r}");
    }

    /// An arc member whose profile is no beam section (a tube with rounded corners) is still found
    /// by its body and meshed, without a section.
    #[test]
    fn an_unsectioned_arc_member_is_still_meshed() {
        let arch = json!([
            {"command": "sketch.create", "params": {"plane": "XZ", "name": "Arch"}},
            {"command": "sketch.arc.three_point", "params": {"start": [0, 0], "end": [2000, 0], "through": [1000, 1000]}},
            {"command": "sketch.finish", "params": {}},
        ]);
        let (_dir, s) = design(arch.clone());
        let arc = s.design.as_deref().unwrap().sketch_curves().unwrap()[0].curves[0].id.clone();
        let mut commands = arch.as_array().unwrap().clone();
        commands.push(json!({"command": "frame.member", "params": {"sketch": "Arch", "profile": {"kind": "rect_tube", "width": 40, "height": 40, "wall": 3}, "lines": [arc.clone()]}}));
        let (_dir, mut s) = design(serde_json::Value::Array(commands));
        let f = format!("F{}", s.design.as_deref().unwrap().frames()[0].0);
        let r = mesh(&mut s, json!({"frame": f, "divisions": 8}));
        assert_eq!((r["elements"].as_u64(), r["sections"].as_u64(), r["unsectioned"].as_u64()), (Some(8), Some(0), Some(1)), "{r}");
        assert_eq!(r["members"][0]["curve"], arc.as_str(), "{r}");
    }
}
