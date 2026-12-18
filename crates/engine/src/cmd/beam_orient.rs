//! Beam rotation and orientation rules (#1549): `model.beam.rotate` turns beam elements' profiles
//! about their own axes, and `model.beam.orient` sets their orientations from a rule. Both write
//! the per-element orientation vectors of `model.beam.orientation` (#1539), which the solver and
//! the decks read in place of the section's.
//!
//! A beam's local axes are its axis t (node 1 to node 2), local 1 (the orientation vector made
//! square to t: the profile's width) and local 2 = t × local 1 (its height). The rules:
//! - `up`: local 2 points as near to `up` as the element allows, so local 1 = up⊥ × t, where up⊥
//!   is `up` made square to t; an element along `up` takes `across` as its local 1 instead;
//! - `point`: local 1 points from the element's middle toward `point` (away from it with `away`),
//!   as a third node does;
//! - `path`: along each chain of the target's beam elements joined end to end, local 1 is carried
//!   from the chain's first element (oriented by `up`) by the double-reflection rotation
//!   minimising frame of W. Wang, B. Jüttler, D. Zheng, Y. Liu, "Computation of rotation
//!   minimizing frames", ACM Transactions on Graphics 27(1), 2008, art. 2, so the profile does not
//!   twist along a curved member: on a planar curve local 1 keeps the plane's normal, or keeps
//!   square to it.
//!
//! A turn by `angle` is right-handed about t (degrees): local 1 becomes local 1 cos θ +
//! local 2 sin θ. After `path` it is one turn along the whole chain, about its first element's
//! axis carried along, so an element drawn the other way does not twist the member.
//!
//! In a 2D model a beam's width is out of the plane, the only way the planar beam bends: the
//! rules' defaults there are `up` = Y and `across` = Z, which give it, and an orientation that
//! would lie in the plane is not stored. Nor is one along the axis of a curved element anywhere
//! ([`check_line_axis`]).

use std::collections::BTreeMap;

use fieldcraft_model::line_axis::check_line_axis;
use fieldcraft_model::{ElementKind, Model, SectionKind};
use serde_json::{Value, json};

use super::wrong;
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most elements one command orients.
pub const MAX_BEAMS: usize = 1_000_000;
/// Elements listed in a reply (the rest are counted).
const LISTED: usize = 100;
/// A direction made square to an element's axis is no direction when what is left of it is this
/// small a fraction of it (the rounding of unit vectors; nearer to the axis, its direction is
/// rounding, not the user's): an element along `up`, a `point` on the element's line.
const ALONG: f64 = 1e-9; // unit-factors: a fraction of a unit vector, unitless

pub const BEAM_ROTATE: CommandSpec = CommandSpec {
    id: "model.beam.rotate",
    label: "Rotate Beams",
    params: r#"{"elements": [1, 2, …] | "set": "Rails", "angle": 90 (degrees)} — turns the profile of each beam2 and beam3 element of the target about its own axis by `angle`, right-handed about node 1 → node 2, from its current orientation (its own, else its section's), and stores the result as the element's orientation (model.beam.orientation). Repeat to turn in steps. Elements that are not beams are left alone and counted (`not_beams`); a beam with no orientation yet (no beam section, no orientation of its own), or one that would run along it or lie in the plane of a 2D model (a planar beam's width is along Z), is left as it is and listed in `skipped` with why. Replies `changed`, `not_beams`, `skipped` ({count, listed: [{element, why}]}) and `orientations` ([{element, orientation}], at most 100 listed). One undo step"#,
    form: Some(super::forms::BEAM_ROTATE),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: beam_rotate,
};

pub const BEAM_ORIENT: CommandSpec = CommandSpec {
    id: "model.beam.orient",
    label: "Orient Beams",
    params: r#"{"elements": [1, 2, …] | "set": "Frame", "rule"?: "up" (default) | "point" | "path", "up"?: [0, 0, 1] (up and path; default Z, or Y in a 2D model), "across"?: [1, 0, 0] (local 1 of an element along `up`; default X, or Y when `up` is along X; Z in a 2D model), "point"?: [x, y, z] (point; a length), "away"?: false (point), "angle"?: 0 (degrees, turned after the rule)} — sets the orientation of each beam2 and beam3 element of the target from a rule. `up`: the profile's height (local 2) points as near to `up` as the element allows, its width (local 1) = up⊥ × the element's axis; an element along `up` takes `across`. `point`: the width points from the element's middle toward `point` (away with `away`), as a third node does. `path`: along each chain of the target's beams joined end to end the width is carried from the chain's first element (oriented by `up`) without twisting (the rotation minimising frame of Wang et al. 2008), so an arch keeps its width square to its plane and a ring keeps its height square to its plane. Then turned by `angle` about each element's axis (path: about the chain's, in the sense of its first element). Stored as each element's orientation (model.beam.orientation). Replies as model.beam.rotate, with `chains` for the path rule and `vertical` (elements that took `across`). One undo step"#,
    form: Some(super::forms::BEAM_ORIENT),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: beam_orient,
};

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// `a` as a unit vector; `None` for no direction.
fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    (n > 0.0 && n.is_finite()).then(|| scale(a, 1.0 / n))
}

/// `v` made square to the unit vector `t`, as a unit vector; `None` when what is left of it is
/// at most [`ALONG`] of `v`.
fn square_to(v: [f64; 3], t: [f64; 3]) -> Option<[f64; 3]> {
    let w = sub(v, scale(t, dot(v, t)));
    (norm(w) > ALONG * norm(v)).then(|| unit(w)).flatten()
}

/// The vector `e1` (square to the unit axis `t`) turned right-handed about `t` by `angle`
/// radians.
fn turned(e1: [f64; 3], t: [f64; 3], angle: f64) -> [f64; 3] {
    let e2 = cross(t, e1);
    add(scale(e1, libm::cos(angle)), scale(e2, libm::sin(angle)))
}

/// A beam of the target: its label, its ends, its nodes' places (ends, then a beam3's middle) and its axis (a unit
/// vector, node 1 to node 2; a beam3's tangent at its middle node).
struct Beam {
    label: u32,
    ends: [u32; 2],
    xyz: Vec<[f64; 3]>,
    t: [f64; 3],
}

impl Beam {
    /// The point halfway along: a beam3's own middle node, which a curved one has off its chord.
    fn middle(&self) -> [f64; 3] {
        middle(&self.xyz)
    }
}

fn middle(xyz: &[[f64; 3]]) -> [f64; 3] {
    match xyz {
        [a, b] => scale(add(*a, *b), 0.5),
        [_, _, m, ..] => *m,
        _ => [0.0; 3],
    }
}

/// Whether the model is 2D, as its check takes it: a 2D section has elements.
fn is_planar(model: &Model) -> bool {
    model.sections().values().filter(|s| s.kind.extent().is_some()).any(|s| model.resolve_set_partial(&s.set).is_some_and(|r| !r.elements.is_empty()))
}

/// What a run reports: the elements oriented, and those it could not orient with why.
#[derive(Default)]
struct Outcome {
    /// Whether the model is 2D ([`is_planar`]).
    planar: bool,
    set: Vec<(u32, [f64; 3])>,
    skipped: Vec<(u32, String)>,
    not_beams: usize,
}

impl Outcome {
    fn of(s: &Session) -> Outcome {
        Outcome { planar: is_planar(&s.model), ..Outcome::default() }
    }

    /// Orient `b` by `o` where the solver takes it, else say why not and leave the beam as it is.
    fn orient(&mut self, b: &Beam, o: [f64; 3]) {
        let o = if !self.planar {
            o
        } else if libm::hypot(o[0], o[1]) <= ALONG * o[2].abs() {
            // A half or a full turn: out of the plane but for the rounding of its sine.
            [0.0, 0.0, o[2]]
        } else {
            self.skipped.push((b.label, "its width would lie in the plane of a 2D model, where a beam's is along Z".into()));
            return;
        };
        match check_line_axis(&b.xyz, o) {
            Ok(()) => self.set.push((b.label, o)),
            Err(why) => self.skipped.push((b.label, why.to_string())),
        }
    }

    fn reply(self, s: &mut Session, extra: Value) -> Result<Value> {
        for (label, o) in &self.set {
            s.model.set_beam_orientation(*label, *o)?;
        }
        let mut r = json!({
            "changed": self.set.len(),
            "not_beams": self.not_beams,
            "skipped": {
                "count": self.skipped.len(),
                "listed": self.skipped.iter().take(LISTED).map(|(e, why)| json!({"element": e, "why": why})).collect::<Vec<_>>(),
            },
            "orientations": self.set.iter().take(LISTED).map(|(e, o)| json!({"element": e, "orientation": o})).collect::<Vec<_>>(),
        });
        if let (Value::Object(r), Value::Object(extra)) = (&mut r, extra) {
            r.extend(extra);
        }
        Ok(r)
    }
}

/// The target's elements (`elements` or `set`, one of them), its beams in label order, and how
/// many of the elements are not beams.
fn target(s: &Session, p: &Value, out: &mut Outcome) -> Result<Vec<Beam>> {
    let given = |k: &str| p.get(k).filter(|v| !v.is_null());
    let labels: Vec<u32> = match (given("elements"), given("set")) {
        (Some(_), Some(_)) => return Err(EngineError::Params("give `elements` or a `set`, not both".into())),
        (Some(_), None) => super::labels(p, "elements", MAX_BEAMS)?,
        (None, Some(set)) => {
            let name = set.as_str().ok_or_else(|| EngineError::param("set", ProblemKind::NotAName))?;
            s.model.resolve_set(name)?.elements
        }
        (None, None) => return Err(EngineError::Params("give the `elements` or the `set` to orient".into())),
    };
    if labels.is_empty() {
        return Err(EngineError::Params("the target has no elements".into()));
    }
    if labels.len() > MAX_BEAMS {
        return Err(EngineError::Params(format!("the target has {} elements; at most {MAX_BEAMS} are oriented at once", labels.len())));
    }
    let mut labels = labels;
    labels.sort_unstable();
    labels.dedup();
    let mut beams = Vec::with_capacity(labels.len());
    for label in labels {
        let e = s.model.element(label).ok_or_else(|| EngineError::Params(format!("the mesh has no element {label}")))?;
        if !matches!(e.kind, ElementKind::Beam2 | ElementKind::Beam3) {
            out.not_beams += 1;
            continue;
        }
        let nodes: Vec<(u32, [f64; 3])> = e.nodes.iter().filter_map(|n| s.model.node(*n).map(|node| (*n, node.xyz))).collect();
        let (&[(na, a), (nb, b), ..], true) = (nodes.as_slice(), nodes.len() == e.nodes.len()) else {
            out.skipped.push((label, "its nodes are missing".into()));
            continue;
        };
        match unit(sub(b, a)) {
            Some(t) => beams.push(Beam { label, ends: [na, nb], xyz: nodes.iter().map(|(_, x)| *x).collect(), t }),
            None => out.skipped.push((label, "its ends are at one place, so it has no axis".into())),
        }
    }
    Ok(beams)
}

/// The orientation each beam element has now: its own, else its beam section's.
fn current(model: &Model) -> BTreeMap<u32, [f64; 3]> {
    let mut out = BTreeMap::new();
    for section in model.sections().values() {
        let SectionKind::Beam { orientation, .. } = section.kind else { continue };
        let Some(set) = model.resolve_set_partial(&section.set) else { continue };
        for e in set.elements {
            out.entry(e).or_insert(orientation);
        }
    }
    for (label, e) in model.elements() {
        if let Some(own) = e.beam_orientation {
            out.insert(*label, own);
        }
    }
    out
}

/// A beam element's local axes as the solver takes them, for drawing: its middle, its length,
/// its axis t and its local 1 and local 2 (unit vectors).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeamAxes {
    pub element: u32,
    pub middle: [f64; 3],
    pub length: f64,
    pub t: [f64; 3],
    pub local1: [f64; 3],
    pub local2: [f64; 3],
}

/// The local axes of those of `elements` that are beams with an orientation (their own, else their
/// section's) not along them, in the order given; the first `most` of them.
pub fn beam_axes(model: &Model, elements: impl IntoIterator<Item = u32>, most: usize) -> Vec<BeamAxes> {
    let now = current(model);
    let mut out = Vec::new();
    for label in elements {
        if out.len() >= most {
            break;
        }
        let Some(e) = model.element(label).filter(|e| matches!(e.kind, ElementKind::Beam2 | ElementKind::Beam3)) else { continue };
        let xyz: Vec<[f64; 3]> = e.nodes.iter().filter_map(|n| model.node(*n)).map(|n| n.xyz).collect();
        let (&[a, b, ..], Some(v)) = (xyz.as_slice(), now.get(&label)) else { continue };
        let Some(t) = unit(sub(b, a)) else { continue };
        let Some(local1) = square_to(*v, t) else { continue };
        out.push(BeamAxes { element: label, middle: middle(&xyz), length: norm(sub(b, a)), t, local1, local2: cross(t, local1) });
    }
    out
}

/// An angle parameter in degrees, as radians (0 when absent); finite and at most a few turns.
fn angle(p: &Value, required: bool) -> Result<f64> {
    match p.get("angle").filter(|v| !v.is_null()) {
        None if required => Err(EngineError::param("angle", ProblemKind::Required)),
        None => Ok(0.0),
        Some(v) => v
            .as_f64()
            .filter(|a| a.is_finite() && a.abs() <= 36_000.0)
            .map(f64::to_radians)
            .ok_or_else(|| EngineError::invalid("angle", "must be a finite angle in degrees, at most 100 turns")),
    }
}

/// An optional direction parameter: a finite, non-zero `[x, y, z]`, as a unit vector.
fn direction(p: &Value, key: &str, default: [f64; 3]) -> Result<[f64; 3]> {
    match p.get(key).filter(|v| !v.is_null()) {
        None => Ok(default),
        Some(_) => {
            let v = super::xyz(p, key)?;
            v.iter()
                .all(|x| x.is_finite())
                .then(|| unit(v))
                .flatten()
                .ok_or_else(|| EngineError::invalid(key, "must be a finite, non-zero direction"))
        }
    }
}

fn beam_rotate(s: &mut Session, p: &Value) -> Result<Value> {
    let theta = angle(p, true)?;
    let mut out = Outcome::of(s);
    let beams = target(s, p, &mut out)?;
    let now = current(&s.model);
    for b in &beams {
        let Some(v) = now.get(&b.label) else {
            out.skipped.push((b.label, "it has no orientation to turn (no beam section and none of its own)".into()));
            continue;
        };
        match unit(*v).zip(square_to(*v, b.t)) {
            // The whole vector is turned, what it has along the axis too: a curved element takes it square to the
            // tangent at each point, which is not its chord's.
            Some((v, e1)) => {
                let along = scale(b.t, dot(v, b.t));
                out.orient(b, add(along, turned(scale(e1, norm(sub(v, along))), b.t, theta)));
            }
            None => out.skipped.push((b.label, "its orientation is along its axis".into())),
        }
    }
    out.reply(s, json!({}))
}

/// The local 1 of an element along `t` whose height points `up`; `across` (made square to `t`)
/// for an element along `up`, which then counts as vertical.
fn by_up(t: [f64; 3], up: [f64; 3], across: [f64; 3], vertical: &mut usize) -> Option<[f64; 3]> {
    match square_to(up, t) {
        Some(e2) => unit(cross(e2, t)),
        None => {
            *vertical += 1;
            square_to(across, t)
        }
    }
}

/// The target's beams in chains joined end to end (each a list of positions in `beams` and
/// whether it is walked from node 2 to node 1): a chain runs between nodes where other than two
/// of the target's beams end; what is left are closed rings.
fn chains(beams: &[Beam]) -> Vec<Vec<(usize, bool)>> {
    let mut at: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, b) in beams.iter().enumerate() {
        for n in b.ends {
            at.entry(n).or_default().push(i);
        }
    }
    let degree = |n: u32| at.get(&n).map_or(0, Vec::len);
    let mut used = vec![false; beams.len()];
    let mut out = Vec::new();
    let walk = |start: usize, from: u32, used: &mut Vec<bool>| -> Vec<(usize, bool)> {
        let mut chain = Vec::new();
        let (mut i, mut from) = (start, from);
        // Each step marks one beam used, so the walk ends within `beams.len()` steps.
        for _ in 0..beams.len() {
            let Some(b) = beams.get(i) else { break };
            if used.get(i).copied().unwrap_or(true) {
                break;
            }
            if let Some(u) = used.get_mut(i) {
                *u = true;
            }
            let reversed = b.ends[1] == from && b.ends[0] != from;
            chain.push((i, reversed));
            let to = if reversed { b.ends[0] } else { b.ends[1] };
            if degree(to) != 2 {
                break;
            }
            match at.get(&to).and_then(|l| l.iter().copied().find(|j| *j != i && !used.get(*j).copied().unwrap_or(true))) {
                Some(j) => (i, from) = (j, to),
                None => break,
            }
        }
        chain
    };
    // Chains from their open ends first, in label order; then the rings.
    for (i, b) in beams.iter().enumerate() {
        for n in b.ends {
            if degree(n) != 2 && !used.get(i).copied().unwrap_or(true) {
                out.push(walk(i, n, &mut used));
            }
        }
    }
    for (i, b) in beams.iter().enumerate() {
        if !used.get(i).copied().unwrap_or(true) {
            out.push(walk(i, b.ends[0], &mut used));
        }
    }
    out
}

/// The double reflection of Wang et al. (2008), §4: the reference vector `r` at position `x0`
/// with tangent `t0` carried to `x1` with tangent `t1`.
fn reflect(r: [f64; 3], x0: [f64; 3], t0: [f64; 3], x1: [f64; 3], t1: [f64; 3]) -> [f64; 3] {
    let v1 = sub(x1, x0);
    let c1 = dot(v1, v1);
    // A sum of squares: no reflection when it is zero (or not a number).
    if !c1.is_normal() {
        return r;
    }
    let r_l = sub(r, scale(v1, 2.0 / c1 * dot(v1, r)));
    let t_l = sub(t0, scale(v1, 2.0 / c1 * dot(v1, t0)));
    let v2 = sub(t1, t_l);
    let c2 = dot(v2, v2);
    if !c2.is_normal() {
        return r_l;
    }
    sub(r_l, scale(v2, 2.0 / c2 * dot(v2, r_l)))
}

fn beam_orient(s: &mut Session, p: &Value) -> Result<Value> {
    let theta = angle(p, false)?;
    let rule = match p.get("rule").filter(|v| !v.is_null()) {
        None => "up",
        Some(v) => v.as_str().ok_or_else(|| wrong(p, "rule", ProblemKind::NotText))?,
    };
    let mut out = Outcome::of(s);
    let up = direction(p, "up", if out.planar { [0.0, 1.0, 0.0] } else { [0.0, 0.0, 1.0] })?;
    let default_across = if out.planar {
        [0.0, 0.0, 1.0]
    } else if square_to([1.0, 0.0, 0.0], up).is_none() {
        [0.0, 1.0, 0.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let across = direction(p, "across", default_across)?;
    let mut vertical = 0usize;
    let mut extra = json!({"rule": rule});
    match rule {
        "up" => {
            for b in target(s, p, &mut out)? {
                match by_up(b.t, up, across, &mut vertical) {
                    Some(e1) => out.orient(&b, turned(e1, b.t, theta)),
                    None => out.skipped.push((b.label, "it runs along both `up` and `across`".into())),
                }
            }
        }
        "point" => {
            let point = super::xyz(p, "point")?;
            if !point.iter().all(|x| x.is_finite()) {
                return Err(EngineError::invalid("point", "must be a finite point"));
            }
            let away = match p.get("away").filter(|v| !v.is_null()) {
                None => false,
                Some(v) => v.as_bool().ok_or_else(|| EngineError::param("away", ProblemKind::NotABool))?,
            };
            for b in target(s, p, &mut out)? {
                let toward = sub(point, b.middle());
                match square_to(toward, b.t) {
                    Some(e1) => out.orient(&b, turned(if away { scale(e1, -1.0) } else { e1 }, b.t, theta)),
                    None => out.skipped.push((b.label, "`point` is on its line".into())),
                }
            }
        }
        "path" => {
            let beams = target(s, p, &mut out)?;
            let runs = chains(&beams);
            for chain in &runs {
                // The reference vector, carried from element to element at their middles along the
                // direction of travel.
                let mut carried: Option<([f64; 3], [f64; 3], [f64; 3])> = None;
                // The turn is about the first element's axis, carried along: one sense for the whole chain.
                let backwards = chain.first().is_some_and(|(_, reversed)| *reversed);
                for &(i, reversed) in chain {
                    let Some(b) = beams.get(i) else { continue };
                    let travel = if reversed { scale(b.t, -1.0) } else { b.t };
                    let r = match carried {
                        None => by_up(b.t, up, across, &mut vertical),
                        Some((r0, x0, t0)) => square_to(reflect(r0, x0, t0, b.middle(), travel), b.t),
                    };
                    match r {
                        Some(e1) => {
                            out.orient(b, turned(e1, if backwards { scale(travel, -1.0) } else { travel }, theta));
                            carried = Some((e1, b.middle(), travel));
                        }
                        None => {
                            out.skipped.push((b.label, "the carried orientation lies along it".into()));
                            carried = None;
                        }
                    }
                }
            }
            out.set.sort_unstable_by_key(|(e, _)| *e);
            extra = json!({"rule": rule, "chains": runs.len()});
        }
        other => {
            let shown: String = other.chars().take(32).collect();
            return Err(EngineError::invalid("rule", format!("must be `up`, `point` or `path`, not `{shown}`")));
        }
    }
    if let Value::Object(o) = &mut extra {
        o.insert("vertical".into(), json!(vertical));
    }
    out.reply(s, extra)
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::ElementKind;
    use serde_json::json;

    use crate::Session;

    /// A session in SI with the nodes `xyz` (labels from 1) and beam2 elements between `pairs`.
    fn beams(xyz: &[[f64; 3]], pairs: &[[u32; 2]]) -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        for (i, x) in xyz.iter().enumerate() {
            s.model.set_node(i as u32 + 1, *x).unwrap();
        }
        for (i, p) in pairs.iter().enumerate() {
            s.model.set_element(i as u32 + 1, ElementKind::Beam2, p.to_vec()).unwrap();
        }
        s
    }

    fn close(a: [f64; 3], b: [f64; 3]) -> bool {
        (0..3).all(|k| (a[k] - b[k]).abs() < 1e-12)
    }

    fn orientation(s: &Session, e: u32) -> [f64; 3] {
        s.model.beam_orientation(e).unwrap()
    }

    #[test]
    fn rotation_turns_right_handed_about_the_axis_and_composes() {
        let mut s = beams(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], &[[1, 2]]);
        s.model.set_beam_orientation(1, [0.0, 2.0, 0.0]).unwrap();
        s.execute("model.beam.rotate", &json!({"elements": [1], "angle": 90})).unwrap();
        assert!(close(orientation(&s, 1), [0.0, 0.0, 1.0]), "{:?}", orientation(&s, 1));
        for _ in 0..2 {
            s.execute("model.beam.rotate", &json!({"elements": [1], "angle": 45})).unwrap();
        }
        assert!(close(orientation(&s, 1), [0.0, -1.0, 0.0]), "{:?}", orientation(&s, 1));
        for _ in 0..4 {
            s.execute("model.beam.rotate", &json!({"elements": [1], "angle": 90})).unwrap();
        }
        assert!(close(orientation(&s, 1), [0.0, -1.0, 0.0]), "{:?}", orientation(&s, 1));
    }

    #[test]
    fn a_beam_without_an_orientation_or_a_beam_is_not_turned() {
        let mut s = beams(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], &[[1, 2]]);
        s.model.set_element(2, ElementKind::Rod2, vec![2, 3]).unwrap();
        let r = s.execute("model.beam.rotate", &json!({"elements": [1, 2], "angle": 90})).unwrap();
        assert_eq!((r["changed"].as_u64(), r["not_beams"].as_u64(), r["skipped"]["count"].as_u64()), (Some(0), Some(1), Some(1)), "{r}");
        assert!(s.model.elements().values().all(|e| e.beam_orientation.is_none()));
    }

    /// A cantilever of ten beam2 elements along X, 1 m long, 20 × 100 mm (width along local 1),
    /// fixed at x = 0 and loaded across at its tip in −Z: the tip's deflection.
    fn tip_deflection(turn: Option<f64>) -> f64 {
        let xyz: Vec<[f64; 3]> = (0..=10).map(|i| [f64::from(i) * 0.1, 0.0, 0.0]).collect();
        let pairs: Vec<[u32; 2]> = (1..=10).map(|i| [i, i + 1]).collect();
        let mut s = beams(&xyz, &pairs);
        s.execute("model.set.create", &json!({"name": "beam", "elements": (1..=10).collect::<Vec<u32>>()})).unwrap();
        s.execute("model.set.create", &json!({"name": "root", "nodes": [1]})).unwrap();
        s.execute("model.set.create", &json!({"name": "tip", "nodes": [11]})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}, "density": 7850.0}),
        )
        .unwrap();
        let kind = json!({"type": "beam", "profile": {"type": "rectangle", "width": 0.02, "height": 0.1}, "orientation": [0, 1, 0]});
        s.execute("model.section.create", &json!({"name": "B", "set": "beam", "material": "Steel", "kind": kind})).unwrap();
        if let Some(angle) = turn {
            s.execute("model.beam.rotate", &json!({"set": "beam", "angle": angle})).unwrap();
        }
        s.execute("model.boundary_condition.create", &json!({"name": "Fix", "target": {"set": "root"}, "type": "fixed"})).unwrap();
        s.execute("model.load.create", &json!({"name": "F", "target": {"set": "tip"}, "type": "force", "vector": [0, 0, -100]})).unwrap();
        s.execute("model.step.create", &json!({"name": "S", "procedure": {"type": "static"}, "loads": ["F"], "boundary_conditions": ["Fix"]}))
            .unwrap();
        s.execute("solve.static", &json!({"step": "S"})).unwrap();
        let probe = s.execute("solve.probe", &json!({"step": "S", "nodes": [11]})).unwrap();
        probe.pointer("/nodes/0/displacement/2").and_then(serde_json::Value::as_f64).unwrap()
    }

    /// Turned 90°, the profile bends about its weak axis: the tip deflection grows by the ratio
    /// of the second moments, (h / w)² = 25 (PL³/3EI, Euler–Bernoulli; the 100 mm deep beam's
    /// shear deflection adds under 1 % to the stiff case, Timoshenko and Goodier §5.6).
    #[test]
    fn a_quarter_turn_swaps_the_bending_stiffnesses_of_a_cantilever() {
        let (stiff, soft) = (tip_deflection(None), tip_deflection(Some(90.0)));
        let ratio = soft / stiff;
        assert!((ratio - 25.0).abs() < 0.03 * 25.0, "stiff {stiff}, soft {soft}, ratio {ratio}");
        // The weak axis alone: PL³/(3E w³h/12), shear deflection negligible at w/L = 0.02.
        let closed = 100.0 / (3.0 * 2.1e11 * 0.1 * 0.02f64.powi(3) / 12.0);
        assert!((soft.abs() - closed).abs() < 0.01 * closed, "soft {soft}, closed form {closed}");
    }

    #[test]
    fn the_up_rule_puts_the_height_up_and_takes_across_for_posts() {
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0]];
        let mut s = beams(&xyz, &[[1, 2], [2, 3], [3, 4], [4, 5]]);
        let r = s.execute("model.beam.orient", &json!({"elements": [1, 2, 3, 4]})).unwrap();
        assert_eq!((r["changed"].as_u64(), r["vertical"].as_u64()), (Some(4), Some(1)), "{r}");
        // Along X: width along Y (Z × X). Along Y: width along −X. A post: across (X).
        assert!(close(orientation(&s, 1), [0.0, 1.0, 0.0]) && close(orientation(&s, 2), [-1.0, 0.0, 0.0]));
        assert!(close(orientation(&s, 3), [1.0, 0.0, 0.0]), "{:?}", orientation(&s, 3));
        // A diagonal: the width is level and square to the element.
        let d = orientation(&s, 4);
        assert!(d[2].abs() < 1e-12 && (d[0] + d[1]).abs() < 1e-12, "{d:?}");
        // A turn after the rule.
        s.execute("model.beam.orient", &json!({"elements": [1], "angle": 90})).unwrap();
        assert!(close(orientation(&s, 1), [0.0, 0.0, 1.0]), "{:?}", orientation(&s, 1));
    }

    #[test]
    fn the_point_rule_points_the_width_at_a_point() {
        let mut s = beams(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], &[[1, 2]]);
        s.execute("model.beam.orient", &json!({"elements": [1], "rule": "point", "point": [0.5, 2.0, 0.0]})).unwrap();
        assert!(close(orientation(&s, 1), [0.0, 1.0, 0.0]));
        s.execute("model.beam.orient", &json!({"elements": [1], "rule": "point", "point": [3.0, 0.0, 5.0], "away": true})).unwrap();
        assert!(close(orientation(&s, 1), [0.0, 0.0, -1.0]));
        let r = s.execute("model.beam.orient", &json!({"elements": [1], "rule": "point", "point": [7.0, 0.0, 0.0]})).unwrap();
        assert_eq!((r["changed"].as_u64(), r["skipped"]["count"].as_u64()), (Some(0), Some(1)), "{r}");
    }

    /// `n` elements round a circle of radius 1 in the plane through the origin with unit normal
    /// `normal`, starting along `from`; closed when `closed`, else half the circle.
    fn circle(n: u32, from: [f64; 3], normal: [f64; 3], closed: bool) -> Session {
        let side = super::cross(normal, from);
        let sweep = if closed { std::f64::consts::TAU } else { std::f64::consts::PI };
        let points = if closed { n } else { n + 1 };
        let xyz: Vec<[f64; 3]> = (0..points)
            .map(|i| {
                let a = sweep * f64::from(i) / f64::from(n);
                super::add(super::scale(from, libm::cos(a)), super::scale(side, libm::sin(a)))
            })
            .collect();
        let pairs: Vec<[u32; 2]> = (1..=n).map(|i| [i, if closed && i == n { 1 } else { i + 1 }]).collect();
        beams(&xyz, &pairs)
    }

    #[test]
    fn the_path_rule_keeps_an_arch_square_to_its_plane() {
        // A half circle standing in XZ, its elements in order.
        let mut s = circle(8, [1.0, 0.0, 0.0], [0.0, -1.0, 0.0], false);
        let r = s.execute("model.beam.orient", &json!({"elements": (1..=8).collect::<Vec<u32>>(), "rule": "path"})).unwrap();
        assert_eq!((r["changed"].as_u64(), r["chains"].as_u64()), (Some(8), Some(1)), "{r}");
        let first = orientation(&s, 1);
        assert!(first[1].abs() > 1.0 - 1e-12, "{first:?}");
        for e in 2..=8 {
            assert!(close(orientation(&s, e), first), "element {e}: {:?}", orientation(&s, e));
        }
    }

    #[test]
    fn the_path_rule_keeps_a_rings_height_square_to_its_plane() {
        // A closed ring lying in XY, its last element reversed so a chain is walked against it.
        let mut s = circle(12, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], true);
        let last = s.model.element(12).unwrap().nodes.clone();
        s.model.set_element(12, ElementKind::Beam2, vec![last[1], last[0]]).unwrap();
        let r = s.execute("model.beam.orient", &json!({"elements": (1..=12).collect::<Vec<u32>>(), "rule": "path"})).unwrap();
        assert_eq!((r["changed"].as_u64(), r["chains"].as_u64()), (Some(12), Some(1)), "{r}");
        for e in 1..=12 {
            let o = orientation(&s, e);
            let el = s.model.element(e).unwrap();
            let (a, b) = (s.model.node(el.nodes[0]).unwrap().xyz, s.model.node(el.nodes[1]).unwrap().xyz);
            assert!(o[2].abs() < 1e-9, "element {e}: {o:?}");
            assert!(super::dot(o, super::sub(b, a)).abs() < 1e-9, "element {e}: {o:?}");
        }
        // Turned after the rule, every profile leans the same way, the reversed element's too.
        s.execute("model.beam.orient", &json!({"elements": (1..=12).collect::<Vec<u32>>(), "rule": "path", "angle": 30})).unwrap();
        for e in 1..=12 {
            assert!((orientation(&s, e)[2] - 0.5).abs() < 1e-9, "element {e}: {:?}", orientation(&s, e));
        }
    }

    #[test]
    fn beam_axes_follow_the_section_then_the_elements_own() {
        let mut s = beams(&[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 0.0, 1.0]], &[[1, 2]]);
        s.model.set_element(2, ElementKind::Rod2, vec![2, 3]).unwrap();
        assert!(super::beam_axes(&s.model, [1, 2], 9).is_empty(), "no orientation yet, and a rod");
        s.model.set_beam_orientation(1, [0.0, 0.0, 3.0]).unwrap();
        let axes = super::beam_axes(&s.model, [1, 2, 99], 9);
        assert_eq!(axes.len(), 1);
        let a = axes[0];
        assert!(close(a.middle, [1.0, 0.0, 0.0]) && (a.length - 2.0).abs() < 1e-12);
        assert!(close(a.local1, [0.0, 0.0, 1.0]) && close(a.local2, [0.0, -1.0, 0.0]), "{a:?}");
        // The elements with no axes to draw do not count.
        assert_eq!(super::beam_axes(&s.model, [2, 99, 1, 1], 1).len(), 1);
    }

    /// A session with one beam3 element: its ends, then its middle node.
    fn curved(xyz: [[f64; 3]; 3], orientation: [f64; 3]) -> Session {
        let mut s = beams(&xyz, &[]);
        s.model.set_element(1, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
        s.model.set_beam_orientation(1, orientation).unwrap();
        s
    }

    /// A curved element is oriented from its own middle node, and a turn keeps what its orientation has along the
    /// chord: no turn at all changes nothing.
    #[test]
    fn a_curved_beam_keeps_its_frames() {
        let arch = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let mut s = curved(arch, [1.0, 0.0, 1.0]);
        let r = std::f64::consts::FRAC_1_SQRT_2;
        s.execute("model.beam.rotate", &json!({"elements": [1], "angle": 0})).unwrap();
        assert!(close(orientation(&s, 1), [r, 0.0, r]), "{:?}", orientation(&s, 1));
        s.execute("model.beam.rotate", &json!({"elements": [1], "angle": 180})).unwrap();
        assert!(close(orientation(&s, 1), [r, 0.0, -r]), "{:?}", orientation(&s, 1));
        s.execute("model.beam.orient", &json!({"elements": [1], "rule": "point", "point": [0, 1, 1]})).unwrap();
        assert!(close(orientation(&s, 1), [0.0, 0.0, 1.0]), "{:?}", orientation(&s, 1));
        assert!(close(super::beam_axes(&s.model, [1], 1)[0].middle, arch[2]));
    }

    /// An orientation along a curved element's tangent somewhere is one the solver refuses: the beam keeps its own.
    #[test]
    fn an_orientation_along_a_curved_beam_is_not_stored() {
        let mut s = curved([[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1.0, 0.0]], [0.0, 0.0, 1.0]);
        let r = s.execute("model.beam.orient", &json!({"elements": [1]})).unwrap();
        assert_eq!((r["changed"].as_u64(), r["skipped"]["count"].as_u64()), (Some(0), Some(1)), "{r}");
        assert!(r["skipped"]["listed"][0]["why"].as_str().unwrap().contains("parallel"), "{r}");
        assert_eq!(orientation(&s, 1), [0.0, 0.0, 1.0]);
    }

    /// In a 2D model the default rule and half turns keep a beam's width exactly out of the plane, and what would
    /// turn it into the plane is refused, so the model still solves.
    #[test]
    fn a_planar_beam_keeps_its_width_out_of_the_plane() {
        // A plate held all round, with a beam along X and one along Y from its corner.
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [2.0, 1.0, 0.0], [1.0, 2.0, 0.0]];
        let mut s = beams(&xyz, &[[3, 5], [3, 6]]);
        s.model.set_element(3, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        for (name, members) in [
            ("plate", json!({"elements": [3]})),
            ("bars", json!({"elements": [1, 2]})),
            ("held", json!({"nodes": [1, 2, 3, 4]})),
            ("tip", json!({"nodes": [5, 6]})),
        ] {
            let mut p = members;
            p["name"] = json!(name);
            s.execute("model.set.create", &p).unwrap();
        }
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}})).unwrap();
        let bar = json!({"type": "beam", "profile": {"type": "rectangle", "width": 0.02, "height": 0.1}, "orientation": [0, 0, 1]});
        for (name, kind) in [("plate", json!({"type": "plane_stress", "thickness": 0.02})), ("bars", bar)] {
            s.execute("model.section.create", &json!({"name": name, "set": name, "material": "Steel", "kind": kind})).unwrap();
        }
        s.execute("model.boundary_condition.create", &json!({"name": "Fix", "target": {"set": "held"}, "type": "fixed"})).unwrap();
        s.execute("model.load.create", &json!({"name": "F", "target": {"set": "tip"}, "type": "force", "vector": [10, -10, 0]})).unwrap();
        s.execute("model.step.create", &json!({"name": "S", "procedure": {"type": "static"}, "loads": ["F"], "boundary_conditions": ["Fix"]}))
            .unwrap();
        for (id, p) in [
            ("model.beam.orient", json!({"set": "bars"})),
            ("model.beam.orient", json!({"set": "bars", "rule": "path"})),
            ("model.beam.rotate", json!({"set": "bars", "angle": 180})),
            ("model.beam.rotate", json!({"set": "bars", "angle": 360})),
        ] {
            let r = s.execute(id, &p).unwrap();
            assert_eq!(r["changed"], 2, "{id} {p}: {r}");
            for e in [1, 2] {
                let o = orientation(&s, e);
                assert!(o[0] == 0.0 && o[1] == 0.0 && (o[2].abs() - 1.0).abs() < 1e-12, "{id} {p}: {o:?}");
            }
            s.execute("solve.static", &json!({"step": "S"})).unwrap();
        }
        let before = [1, 2].map(|e| orientation(&s, e));
        for (id, p) in [
            ("model.beam.rotate", json!({"set": "bars", "angle": 90})),
            ("model.beam.orient", json!({"set": "bars", "rule": "point", "point": [5, 7, 0]})),
        ] {
            let r = s.execute(id, &p).unwrap();
            assert_eq!((r["changed"].as_u64(), r["skipped"]["count"].as_u64()), (Some(0), Some(2)), "{id} {p}: {r}");
            assert_eq!([1, 2].map(|e| orientation(&s, e)), before);
        }
    }

    #[test]
    fn hostile_params_never_panic() {
        let mut s = beams(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], &[[1, 2]]);
        for (id, p) in [
            ("model.beam.rotate", json!({"elements": [1]})),
            ("model.beam.rotate", json!({"elements": [1], "angle": "x"})),
            ("model.beam.rotate", json!({"elements": [1], "angle": 1e300})),
            ("model.beam.rotate", json!({"elements": [], "angle": 90})),
            ("model.beam.rotate", json!({"elements": [99], "angle": 90})),
            ("model.beam.rotate", json!({"set": "nope", "angle": 90})),
            ("model.beam.rotate", json!({"elements": [1], "set": "nope", "angle": 90})),
            ("model.beam.rotate", json!({"angle": 90})),
            ("model.beam.orient", json!({"elements": [1], "rule": "spin"})),
            ("model.beam.orient", json!({"elements": [1], "up": [0, 0, 0]})),
            ("model.beam.orient", json!({"elements": [1], "up": [1e308, 1e308, 1e308]})),
            ("model.beam.orient", json!({"elements": [1], "rule": "point"})),
            ("model.beam.orient", json!({"elements": [1], "rule": "point", "point": [0, 1, 0], "away": 3})),
            ("model.beam.orient", json!({"elements": [1], "rule": 7})),
            ("model.beam.orient", json!({"elements": "1"})),
        ] {
            // A panic is caught as an internal error: not the refusal asked for.
            let e = s.execute(id, &p).unwrap_err();
            assert!(!matches!(e, crate::EngineError::Internal { .. }), "{id} {p}: {e}");
        }
        assert!(s.model.elements().values().all(|e| e.beam_orientation.is_none()));
    }
}
