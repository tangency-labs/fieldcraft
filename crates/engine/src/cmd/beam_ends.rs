//! `model.beam.ends` (#2352): what the ends of beams pass on to their joints: everything (fixed, the default), no
//! bending moment (pinned), or any choice of the six section forces. An end is one of a beam *element*, and what a
//! person means by the end of a beam is the end of a member: the run of elements between two joints
//! ([`BeamMembers`]), which the window picks by halves.
//!
//! Releases stay with an element's end ([`fieldcraft_model::BeamReleases`]). Meshing the beams' curves again makes new
//! elements, so `mesh.line.generate` carries them over ([`carry`]): to the element of the same curve that leaves the
//! same vertex, or where a joint has none, the same place, the same way, whichever of its ends that is. The same way is
//! toward the same end of the curve, which holds when the sketch has been turned; where the curve's ends have no
//! vertices to tell them apart, in the same direction.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::{BeamReleases, ElementKind, Entity, GeometryRef, Model, SECTION_FORCES};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most ends one command names.
pub(crate) const MAX_ENDS: usize = 100_000;
/// Ends listed in a reply (the rest are counted).
const LISTED: usize = 100;
/// Two elements meeting alone at a node are one member unless their curves differ, or, for elements of no curve, unless
/// they turn by more than this there: a choice of what looks like a corner (an arc of twelve pieces to the turn does not).
const CORNER: f64 = 30.0; // degrees
/// Two places are one within this share of the model's extent, for joints no vertex names.
const SAME: f64 = 1e-6; // unit-factors: a share of the model's extent
/// Units in the last place of the largest coordinate that two readings of one place may differ by.
const ROUNDING: f64 = 64.0;

pub const BEAM_ENDS: CommandSpec = CommandSpec {
    id: "model.beam.ends",
    label: "Beam Ends",
    params: r#"{"ends": [{"element": 12, "end": 1}, …] (`end` 1 at the element's first node, 2 at its second) | "set": "Braces" (both ends of every member of the set's beams: a member is the run of beam elements between two joints), "release": "pinned" (the default: no bending moment about either axis of the section; torsion is still carried) | "fixed" (everything is carried, as every beam starts) | "custom" with "free": ["M_y", "M_z"] (the section forces that are not carried, of N, V_y, V_z, T, M_y, M_z, in the beam's own axes: x along it, y the profile's width, z its height)} — sets how beam2 elements are joined to the nodes at their ends: a released force or moment is zero there, and the beam's end moves apart from the joint in that direction. Refused where a beam could then move without straining (N or T released at both ends, or too much across it). A joint every beam is pinned to is no fault: the node's own rotation is held. In linear static, nonlinear static (with nonlinear geometry: a pinned end swings up to a third of a turn from its joint), frequency, harmonic and implicit dynamic steps; explicit steps refuse released ends. Nastran writes pin flags, Abaqus *RELEASE (moments only); LS-DYNA refuses them. Meshing the beams' curves again carries releases over. Replies `changed` (ends), `ends` ([{element, end, node, free}], at most 100 listed) and `released` (ends released in the model). One undo step"#,
    form: Some(super::forms::BEAM_ENDS),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: beam_ends,
};

/// One end of a beam element: 0 at its first node, 1 at its second.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BeamEnd {
    pub element: u32,
    pub end: usize,
}

/// A beam element along a member: whether the member runs from its second node to its first, and how far along the
/// member it starts and stops.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MemberPiece {
    pub element: u32,
    pub reversed: bool,
    pub from: f64,
    pub to: f64,
}

/// The two-node beams of a model as members, each the run of elements between two joints.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BeamMembers {
    pub members: Vec<Vec<MemberPiece>>,
    /// The member of each element and its place in it.
    of: BTreeMap<u32, (usize, usize)>,
}

impl BeamMembers {
    pub fn new(model: &Model) -> BeamMembers {
        let beams: BTreeMap<u32, [u32; 2]> = model
            .elements()
            .iter()
            .filter(|(_, e)| e.kind == ElementKind::Beam2)
            .filter_map(|(&l, e)| e.nodes.first_chunk::<2>().map(|n| (l, *n)))
            .collect();
        if beams.is_empty() {
            return BeamMembers::default();
        }
        // The beams at each node, and the nodes anything else uses: a joint.
        let mut at: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for (&label, nodes) in &beams {
            nodes.iter().for_each(|n| at.entry(*n).or_default().push(label));
        }
        let others: BTreeSet<u32> = model
            .elements()
            .values()
            .filter(|e| e.kind != ElementKind::Beam2)
            .flat_map(|e| e.nodes.iter().copied())
            .filter(|n| at.contains_key(n))
            .collect();
        let curve = |label: u32| model.classification().elements().get(&label).and_then(|t| t.region);
        let direction = |label: u32, from: u32| {
            let [a, b] = *beams.get(&label)?;
            let (p, q) = (model.node(from)?.xyz, model.node(if a == from { b } else { a })?.xyz);
            let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
            let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            (l > 0.0).then(|| (d.map(|x| x / l), l))
        };
        // The beam that goes on past `node`.
        let next = |label: u32, node: u32| -> Option<u32> {
            let [a, b] = at.get(&node)?.as_slice() else { return None };
            let other = if *a == label { *b } else { *a };
            if others.contains(&node) || other == label {
                return None;
            }
            let same = match (curve(label), curve(other)) {
                (Some(a), Some(b)) => a == b,
                (None, None) => {
                    let ((a, _), (b, _)) = (direction(label, node)?, direction(other, node)?);
                    // Both point away from the node: straight on is the opposite direction.
                    -(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) >= libm::cos(CORNER.to_radians())
                }
                _ => false,
            };
            same.then_some(other)
        };
        let far = |label: u32, node: u32| beams.get(&label).map(|[a, b]| if *a == node { *b } else { *a });
        let mut out = BeamMembers::default();
        for (&start, &[first, _]) in &beams {
            if out.of.contains_key(&start) {
                continue;
            }
            // Back to where the member starts, or once round a closed one.
            let (mut label, mut node) = (start, first);
            for _ in 0..beams.len() {
                let Some(before) = next(label, node).filter(|b| *b != start) else { break };
                let Some(n) = far(before, node) else { break };
                (label, node) = (before, n);
            }
            let (member, mut along) = (out.members.len(), 0.0);
            let mut pieces: Vec<MemberPiece> = Vec::new();
            for _ in 0..beams.len() {
                if out.of.contains_key(&label) {
                    break;
                }
                let length = direction(label, node).map_or(0.0, |(_, l)| l);
                let reversed = beams.get(&label).is_some_and(|[a, _]| *a != node);
                out.of.insert(label, (member, pieces.len()));
                pieces.push(MemberPiece { element: label, reversed, from: along, to: along + length });
                along += length;
                let Some(n) = far(label, node) else { break };
                node = n;
                let Some(after) = next(label, node) else { break };
                label = after;
            }
            // The way its first element was meant to run, as where its lowest label points.
            let lowest = pieces.iter().min_by_key(|p| p.element).is_some_and(|p| p.reversed);
            if lowest {
                pieces.reverse();
                for (i, p) in pieces.iter_mut().enumerate() {
                    *p = MemberPiece { element: p.element, reversed: !p.reversed, from: along - p.to, to: along - p.from };
                    out.of.insert(p.element, (member, i));
                }
            }
            out.members.push(pieces);
        }
        out
    }

    /// The member an element is in.
    pub fn member(&self, element: u32) -> Option<&[MemberPiece]> {
        let (member, _) = self.of.get(&element)?;
        self.members.get(*member).map(Vec::as_slice)
    }

    /// The end of the member nearest to the point at the share `t` of `element`'s length from its first node.
    pub fn nearest_end(&self, element: u32, t: f64) -> Option<BeamEnd> {
        let (member, place) = self.of.get(&element)?;
        let pieces = self.members.get(*member)?;
        let p = pieces.get(*place)?;
        let along = if p.reversed { p.to - t * (p.to - p.from) } else { p.from + t * (p.to - p.from) };
        let last = 2.0 * along > pieces.last()?.to;
        Self::ends(pieces).map(|[a, b]| if last { b } else { a })
    }

    /// The two ends of a member.
    pub fn ends(pieces: &[MemberPiece]) -> Option<[BeamEnd; 2]> {
        let (a, b) = (pieces.first()?, pieces.last()?);
        Some([BeamEnd { element: a.element, end: usize::from(a.reversed) }, BeamEnd { element: b.element, end: usize::from(!b.reversed) }])
    }

    /// The half of a member `end` is the end of: its elements, each with the shares of its length from its first node
    /// between which it belongs to the half. The element's own half where `end` is no member's end.
    pub fn half(&self, end: BeamEnd) -> Vec<(u32, [f64; 2])> {
        let own = || vec![(end.element, if end.end == 0 { [0.0, 0.5] } else { [0.5, 1.0] })];
        let Some(pieces) = self.member(end.element) else { return Vec::new() };
        let (Some(ends), Some(last)) = (Self::ends(pieces), pieces.last()) else { return own() };
        let Some(which) = ends.iter().position(|e| *e == end) else { return own() };
        let (from, to) = if which == 0 { (0.0, 0.5 * last.to) } else { (0.5 * last.to, last.to) };
        pieces
            .iter()
            .filter_map(|p| {
                let length = p.to - p.from;
                let share = |s: f64| ((s - p.from) / length).clamp(0.0, 1.0);
                let (a, b) = (share(from), share(to));
                (length > 0.0 && b > a).then_some((p.element, if p.reversed { [1.0 - b, 1.0 - a] } else { [a, b] }))
            })
            .collect()
    }
}

/// The section forces a `release` and its `free` list let go.
fn released(p: &Value) -> Result<[bool; 6]> {
    let free = super::opt::<Option<Vec<String>>>(p, "free")?.flatten();
    match super::opt::<String>(p, "release")?.as_deref() {
        Some("custom") => {
            let free =
                free.ok_or_else(|| EngineError::invalid("free", "names the section forces that are not carried, for example [\"M_y\", \"M_z\"]"))?;
            if let Some(unknown) = free.iter().find(|f| !SECTION_FORCES.contains(&f.as_str())) {
                return Err(EngineError::invalid("free", format!("must name {}, not `{unknown}`", SECTION_FORCES.join(", "))));
            }
            Ok(SECTION_FORCES.map(|n| free.iter().any(|f| f == n)))
        }
        _ if free.is_some_and(|f| !f.is_empty()) => Err(EngineError::invalid("free", "goes with \"release\": \"custom\"")),
        Some("fixed") => Ok([false; 6]),
        Some("pinned") | None => Ok(BeamReleases::PINNED),
        Some(other) => Err(EngineError::invalid("release", format!("must be fixed, pinned or custom, not `{other}`"))),
    }
}

/// The ends a command names.
fn chosen(s: &Session, p: &Value) -> Result<BTreeSet<BeamEnd>> {
    #[derive(serde::Deserialize)]
    #[serde(deny_unknown_fields)]
    struct End {
        element: u32,
        end: u8,
    }
    let ends = super::opt::<Option<Vec<End>>>(p, "ends")?.flatten().filter(|e| !e.is_empty());
    let set = super::opt::<Option<String>>(p, "set")?.flatten().filter(|s| !s.is_empty());
    let mut out = BTreeSet::new();
    match (ends, set) {
        (Some(_), Some(_)) => return Err(EngineError::invalid("set", "give `ends` or `set`, not both")),
        (None, None) => return Err(EngineError::Params("give one of `ends` and `set`: the beam ends to set".into())),
        (Some(ends), None) => {
            if ends.len() > MAX_ENDS {
                return Err(EngineError::invalid("ends", format!("holds at most {MAX_ENDS} ends")));
            }
            for End { element, end } in ends {
                if !(1..=2).contains(&end) {
                    return Err(EngineError::invalid("ends", format!("element {element}: `end` is 1 (its first node) or 2 (its second)")));
                }
                out.insert(BeamEnd { element, end: usize::from(end - 1) });
            }
        }
        (None, Some(set)) => {
            let elements = s.model.resolve_set(&set)?.elements;
            let members = BeamMembers::new(&s.model);
            let whole: BTreeSet<usize> = elements.iter().filter_map(|e| members.of.get(e)).map(|(m, _)| *m).collect();
            out.extend(whole.iter().filter_map(|m| members.members.get(*m)).filter_map(|m| BeamMembers::ends(m)).flatten());
            if out.is_empty() {
                return Err(EngineError::invalid("set", format!("`{set}` has no two-node beams")));
            }
            if out.len() > MAX_ENDS {
                return Err(EngineError::invalid("set", format!("has more than {MAX_ENDS} beam ends")));
            }
        }
    }
    Ok(out)
}

fn beam_ends(s: &mut Session, p: &Value) -> Result<Value> {
    let free = released(p)?;
    let ends = chosen(s, p)?;
    // Both ends of an element are set at once: one alone could be refused for what the other still releases.
    let mut wanted: BTreeMap<u32, BeamReleases> = BTreeMap::new();
    for e in &ends {
        let releases = wanted.entry(e.element).or_insert_with(|| s.model.beam_releases(e.element));
        if let Some(end) = releases.0.get_mut(e.end) {
            *end = free;
        }
    }
    let changed = ends.iter().filter(|e| s.model.beam_releases(e.element).0.get(e.end) != Some(&free)).count();
    for (element, releases) in wanted {
        s.model.set_beam_releases(element, releases)?;
    }
    let listed: Vec<Value> = ends
        .iter()
        .take(LISTED)
        .map(|e| {
            let node = s.model.element(e.element).and_then(|el| el.nodes.get(e.end)).copied();
            json!({"element": e.element, "end": e.end + 1, "node": node, "free": s.model.beam_releases(e.element).names(e.end)})
        })
        .collect();
    let count = s.model.released_beams().flat_map(|(_, r)| r.0).filter(|end| end.contains(&true)).count();
    Ok(json!({"changed": changed, "ends": listed, "released": count}))
}

/// A released end as the geometry knows it, before its element is meshed again.
pub(super) struct Kept {
    element: u32,
    nodes: Vec<u32>,
    curve: Option<GeometryRef>,
    end: usize,
    vertex: Option<GeometryRef>,
    at: [f64; 3],
    /// The way the element leaves its node here, and the end of the curve that way.
    away: [f64; 3],
    toward: Option<GeometryRef>,
    /// The element's own orientation, which the section's axes, and so the released forces, follow.
    orientation: Option<[f64; 3]>,
    free: [bool; 6],
}

/// The runs of beams along the model's curves, each from one end of its curve to the other.
struct Runs {
    /// The run of an element, and whether its nodes are in the run's order.
    of: BTreeMap<u32, (usize, bool)>,
    /// The vertices at the two ends of each run.
    ends: Vec<[Option<GeometryRef>; 2]>,
}

impl Runs {
    fn new(model: &Model) -> Runs {
        let c = model.classification();
        // The elements of each curve at each of its nodes.
        let mut curves: BTreeMap<u32, BTreeMap<u32, Vec<u32>>> = BTreeMap::new();
        for (&label, e) in model.elements().iter().filter(|(_, e)| e.kind == ElementKind::Beam2) {
            let Some(curve) = c.elements().get(&label).and_then(|t| t.region) else { continue };
            let at = curves.entry(curve).or_default();
            for n in &e.nodes {
                at.entry(*n).or_default().push(label);
            }
        }
        let mut out = Runs { of: BTreeMap::new(), ends: Vec::new() };
        for at in curves.values() {
            for (&first, from) in at {
                let [start] = from.as_slice() else { continue };
                let (mut node, mut next) = (first, Some(*start));
                let run = out.ends.len();
                while let Some(label) = next.filter(|l| !out.of.contains_key(l)) {
                    let Some([a, b]) = model.element(label).and_then(|e| <[u32; 2]>::try_from(e.nodes.as_slice()).ok()) else { break };
                    out.of.insert(label, (run, a == node));
                    node = if a == node { b } else { a };
                    next = at.get(&node).and_then(|l| l.iter().find(|l| **l != label)).copied();
                }
                if node != first {
                    out.ends.push([vertex_of(model, first), vertex_of(model, node)]);
                }
            }
        }
        out
    }

    /// The vertex at the end of the curve that `element` leads to from its node at `end`, where the curve's two ends have
    /// vertices of their own.
    fn toward(&self, element: u32, end: usize) -> Option<&GeometryRef> {
        let (run, forward) = self.of.get(&element)?;
        let [a, b] = self.ends.get(*run)?;
        let (a, b) = (a.as_ref()?, b.as_ref()?);
        (a != b).then_some(if *forward == (end == 0) { b } else { a })
    }
}

/// Whether released forces are the same whichever way the section's axes are turned about the beam.
fn all_round(free: &[bool; 6]) -> bool {
    let [_, v_y, v_z, _, m_y, m_z] = free;
    v_y == v_z && m_y == m_z
}

fn vertex_of(model: &Model, node: u32) -> Option<GeometryRef> {
    let c = model.classification();
    c.nodes().get(&node).and_then(|t| c.entity(*t)).filter(|g| matches!(g.entity, Entity::Vertex(_))).cloned()
}

fn curve_of(model: &Model, element: u32) -> Option<GeometryRef> {
    let c = model.classification();
    c.elements().get(&element).and_then(|t| t.region).and_then(|t| c.entity(t)).cloned()
}

/// The direction from a beam's node at `end` to its other node.
fn away(model: &Model, nodes: &[u32], end: usize) -> Option<[f64; 3]> {
    let (a, b) = (model.node(*nodes.get(end)?)?.xyz, model.node(*nodes.get(1 - end.min(1))?)?.xyz);
    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let l = libm::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    (l > 0.0).then(|| d.map(|x| x / l))
}

/// How far apart two readings of one place can be: a share of the model's own size, wherever it is, and no less than
/// its coordinates can tell apart.
fn same_place(model: &Model) -> f64 {
    let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for n in model.nodes().values() {
        for (x, (l, h)) in n.xyz.into_iter().zip(low.iter_mut().zip(&mut high)) {
            (*l, *h) = (l.min(x), h.max(x));
        }
    }
    let size = low.iter().zip(&high).map(|(l, h)| h - l).fold(0.0, f64::max);
    (SAME * size).max(ROUNDING * f64::EPSILON * model.coordinate_scale())
}

/// The model's released ends.
pub(super) fn keep(model: &Model) -> Vec<Kept> {
    let mut out = Vec::new();
    if model.released_beams().next().is_none() {
        return out;
    }
    let runs = Runs::new(model);
    for (element, BeamReleases(ends)) in model.released_beams() {
        let Some(e) = model.element(element) else { continue };
        for (end, free) in ends.into_iter().enumerate().filter(|(_, free)| free.contains(&true)) {
            let Some((node, at)) = e.nodes.get(end).and_then(|n| Some((*n, model.node(*n)?.xyz))) else { continue };
            let Some(away) = away(model, &e.nodes, end) else { continue };
            out.push(Kept {
                element,
                nodes: e.nodes.clone(),
                curve: curve_of(model, element),
                end,
                vertex: vertex_of(model, node),
                at,
                away,
                toward: runs.toward(element, end).cloned(),
                orientation: model.beam_orientation(element),
                free,
            });
        }
    }
    out
}

/// Give the releases of ends whose elements were meshed again to the new elements. Returns how many found theirs, and
/// the old elements of those that did not.
pub(super) fn carry(model: &mut Model, kept: &[Kept]) -> Result<(usize, Vec<u32>)> {
    let there =
        |k: &Kept| model.element(k.element).is_some_and(|e| e.nodes == k.nodes) && model.beam_releases(k.element).0.get(k.end) == Some(&k.free);
    let gone: Vec<&Kept> = kept.iter().filter(|k| !there(k)).collect();
    if gone.is_empty() {
        return Ok((0, Vec::new()));
    }
    // The ends of the beams of each curve: element, end, its node and the way the element leaves it.
    let mut on: BTreeMap<GeometryRef, Vec<(u32, usize, u32, [f64; 3])>> = BTreeMap::new();
    for (&label, e) in model.elements().iter().filter(|(_, e)| e.kind == ElementKind::Beam2) {
        if let Some(curve) = curve_of(model, label) {
            let ends = on.entry(curve).or_default();
            ends.extend(e.nodes.iter().enumerate().filter_map(|(end, n)| Some((label, end, *n, away(model, &e.nodes, end)?))));
        }
    }
    let runs = Runs::new(model);
    let near = same_place(model);
    let (mut moved, mut lost) = (0, Vec::new());
    for k in gone {
        let ends = k.curve.as_ref().and_then(|c| on.get(c)).map(Vec::as_slice).unwrap_or_default();
        let gap = |node: u32| -> Option<f64> {
            let apart = |n: &fieldcraft_model::Node| n.xyz.iter().zip(k.at).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            match &k.vertex {
                Some(v) => (vertex_of(model, node).as_ref() == Some(v)).then_some(0.0),
                None => model.node(node).map(apart).filter(|d| *d <= near),
            }
        };
        // The nearest of the curve's nodes, and the element that leaves it the way the old one did: inside a curve two
        // elements meet, one on each side of the joint.
        let there: Vec<(f64, f64, u32, usize)> = ends
            .iter()
            .filter_map(|(element, end, node, away)| {
                let along: f64 = away.iter().zip(k.away).map(|(a, b)| a * b).sum();
                Some((gap(*node)?, along, *element, *end))
            })
            .collect();
        let nearest = there.iter().map(|c| c.0).fold(f64::INFINITY, f64::min);
        let mut there: Vec<_> = there.into_iter().filter(|c| c.0 <= nearest).collect();
        if let Some(toward) = k.toward.as_ref().filter(|_| there.len() > 1) {
            there.retain(|c| runs.toward(c.2, c.3) == Some(toward));
        }
        there.sort_by(|a, b| b.1.total_cmp(&a.1));
        // Two that leave it alike cannot be told apart.
        let found = match there.as_slice() {
            [first, second, ..] if first.1 - second.1 <= SAME => None,
            [first, ..] => Some((first.2, first.3)),
            [] => None,
        };
        // A force about one axis of the section is another force once the section is turned.
        let found = found.filter(|(element, _)| all_round(&k.free) || model.beam_orientation(*element) == k.orientation);
        let Some((element, end)) = found else {
            lost.push(k.element);
            continue;
        };
        let mut releases = model.beam_releases(element);
        if let Some(r) = releases.0.get_mut(end) {
            *r = k.free;
        }
        // One element between two joints that were each released more than one element can be.
        if model.set_beam_releases(element, releases).is_ok() { moved += 1 } else { lost.push(k.element) }
    }
    Ok((moved, lost))
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::ElementKind;
    use serde_json::json;

    use super::*;

    /// Beams of steel (20 × 100 mm, upright), each `(label, from, to)`, on nodes at `points` (metres).
    fn frame(points: &[[f64; 3]], beams: &[(u32, u32, u32)]) -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        for (label, p) in (1..).zip(points) {
            s.model.set_node(label, *p).unwrap();
        }
        for &(label, a, b) in beams {
            s.model.set_element(label, ElementKind::Beam2, vec![a, b]).unwrap();
        }
        let labels: Vec<u32> = beams.iter().map(|b| b.0).collect();
        s.execute("model.set.create", &json!({"name": "beams", "elements": labels})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}})).unwrap();
        let kind = json!({"type": "beam", "profile": {"type": "rectangle", "width": 0.02, "height": 0.1}, "orientation": [0, 1, 0]});
        s.execute(
            "model.section.create",
            &json!({"name": "B", "set": "beams", "material": "Steel", "kind": kind, "formulation": {"beam_theory": "euler_bernoulli"}}),
        )
        .unwrap();
        s
    }

    fn end(element: u32, end: usize) -> BeamEnd {
        BeamEnd { element, end }
    }

    /// A member runs between joints, whichever way its elements point; each half of it is the nearer end's.
    #[test]
    fn a_member_is_the_run_between_joints_and_is_picked_by_halves() {
        // A column 1–2–3 (its second element pointing down), a beam 3–4–5 from its top, and a brace from 4.
        let points = [[0., 0., 0.], [0., 0., 1.], [0., 0., 2.], [1., 0., 2.], [3., 0., 2.], [1., 0., 0.]];
        let s = frame(&points, &[(1, 1, 2), (2, 3, 2), (3, 3, 4), (4, 4, 5), (5, 4, 6)]);
        let members = BeamMembers::new(&s.model);
        let labels: Vec<Vec<u32>> = members.members.iter().map(|m| m.iter().map(|p| p.element).collect()).collect();
        assert_eq!(labels, [vec![1, 2], vec![3], vec![4], vec![5]], "a corner and a joint end a member");
        assert_eq!(BeamMembers::ends(&members.members[0]), Some([end(1, 0), end(2, 0)]));
        // Anywhere on the lower element is the foot's half; element 2 starts at the top.
        for t in [0.0, 0.5, 0.99] {
            assert_eq!(members.nearest_end(1, t), Some(end(1, 0)));
            assert_eq!(members.nearest_end(2, t), Some(end(2, 0)));
        }
        assert_eq!(members.half(end(1, 0)), [(1, [0.0, 1.0])]);
        // A member of one element is split at its middle.
        assert_eq!((members.nearest_end(4, 0.4), members.nearest_end(4, 0.6)), (Some(end(4, 0)), Some(end(4, 1))));
        assert_eq!((members.half(end(4, 0)), members.half(end(4, 1))), (vec![(4, [0.0, 0.5])], vec![(4, [0.5, 1.0])]));
        assert_eq!(members.nearest_end(9, 0.5), None);
        // Three elements: the middle one is shared, by the length along the member.
        let s = frame(&[[0., 0., 0.], [1., 0., 0.], [3., 0., 0.], [4., 0., 0.]], &[(1, 1, 2), (2, 3, 2), (3, 3, 4)]);
        let members = BeamMembers::new(&s.model);
        assert_eq!(members.half(end(1, 0)), [(1, [0.0, 1.0]), (2, [0.5, 1.0])]);
        assert_eq!(members.half(end(3, 1)), [(2, [0.0, 0.5]), (3, [0.0, 1.0])]);
        assert_eq!((members.nearest_end(2, 0.9), members.nearest_end(2, 0.1)), (Some(end(1, 0)), Some(end(3, 1))));
        // A closed ring of beams is one member and never loops for ever.
        let ring: Vec<[f64; 3]> = (0..24).map(|i| f64::from(i) * std::f64::consts::TAU / 24.0).map(|a| [a.cos(), a.sin(), 0.0]).collect();
        let beams: Vec<(u32, u32, u32)> = (1..=24).map(|i| (i, i, i % 24 + 1)).collect();
        let members = BeamMembers::new(&frame(&ring, &beams).model);
        assert_eq!(members.members.iter().map(Vec::len).collect::<Vec<_>>(), [24]);
    }

    /// Released ends go to the element that leaves the joint the same way, whichever end of it that is, and to the nearest
    /// node of the curve, wherever in space the model is.
    #[test]
    fn a_release_finds_its_side_of_the_joint_again() {
        let curve = GeometryRef::new("Frame", Entity::Edge("l1".into())).unwrap();
        // A straight curve of `n` elements from x0 to x0 + 2, running back along it where `back`.
        let mesh = |s: &mut Session, x0: f64, n: u32, back: bool| {
            s.model = Model::default();
            let tag = s.model.geometry_tag(&curve).unwrap();
            for i in 0..=n {
                s.model.set_node(i + 1, [x0 + 2.0 * f64::from(i) / f64::from(n), 0.0, 0.0]).unwrap();
            }
            for i in 1..=n {
                s.model.set_element(i, ElementKind::Beam2, if back { vec![i + 1, i] } else { vec![i, i + 1] }).unwrap();
                s.model.tag_element(i, tag).unwrap();
            }
        };
        let middle = [[false; 6], BeamReleases::PINNED];
        for x0 in [0.0, 1e5] {
            let mut s = Session::default();
            mesh(&mut s, x0, 2, false);
            s.model.set_beam_releases(1, BeamReleases(middle)).unwrap();
            let kept = keep(&s.model);
            // Twice as fine: element 2 ends at the middle now.
            mesh(&mut s, x0, 4, false);
            assert_eq!(carry(&mut s.model, &kept).unwrap(), (1, vec![]));
            assert_eq!(s.model.released_beams().collect::<Vec<_>>(), [(2, BeamReleases(middle))], "{x0}");
            // The other way round, it starts there.
            mesh(&mut s, x0, 4, true);
            assert_eq!(carry(&mut s.model, &kept).unwrap(), (1, vec![]));
            assert_eq!(s.model.released_beams().collect::<Vec<_>>(), [(2, BeamReleases([BeamReleases::PINNED, [false; 6]]))], "{x0}");
        }
        // Far from the origin, a node close by is still another place: 0.1 mm from the middle of 2 m.
        let mut s = Session::default();
        mesh(&mut s, 1e5, 2, false);
        s.model.set_beam_releases(1, BeamReleases(middle)).unwrap();
        let kept = keep(&s.model);
        mesh(&mut s, 1e5, 2, false);
        s.model.set_node(2, [1e5 + 1.0001, 0.0, 0.0]).unwrap();
        s.model.set_element(1, ElementKind::Beam2, vec![2, 1]).unwrap();
        assert_eq!(carry(&mut s.model, &kept).unwrap(), (0, vec![1]));
    }

    /// A release inside a curve stays on the side of the joint toward the same end of the curve when the sketch is turned
    /// half way round, and one that no longer has such a side is lost.
    #[test]
    fn a_release_stays_on_its_side_when_the_curve_turns() {
        let edge = GeometryRef::new("Frame", Entity::Edge("l1".into())).unwrap();
        let vertex = |name: &str| GeometryRef::new("Frame", Entity::Vertex(name.into())).unwrap();
        // The curve from (-1, 0) to (1, 0), turned about its middle where `turn` is -1.
        let mesh = |s: &mut Session, n: u32, turn: f64, ends: [&str; 2]| {
            s.model = Model::default();
            let tag = s.model.geometry_tag(&edge).unwrap();
            for i in 0..=n {
                s.model.set_node(i + 1, [turn * (2.0 * f64::from(i) / f64::from(n) - 1.0), 0.0, 0.0]).unwrap();
            }
            for i in 1..=n {
                s.model.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap();
                s.model.tag_element(i, tag).unwrap();
            }
            for (node, name) in [(1, ends[0]), (n / 2 + 1, "middle"), (n + 1, ends[1])] {
                let tag = s.model.geometry_tag(&vertex(name)).unwrap();
                s.model.tag_node(node, tag).unwrap();
            }
        };
        let middle = BeamReleases([[false; 6], BeamReleases::PINNED]);
        let mut s = Session::default();
        mesh(&mut s, 2, 1.0, ["l1.start", "l1.end"]);
        s.model.set_beam_releases(1, middle).unwrap();
        let kept = keep(&s.model);
        mesh(&mut s, 4, -1.0, ["l1.start", "l1.end"]);
        assert_eq!(carry(&mut s.model, &kept).unwrap(), (1, vec![]));
        assert_eq!(s.model.released_beams().collect::<Vec<_>>(), [(2, middle)]);
        mesh(&mut s, 4, 1.0, ["l2.start", "l2.end"]);
        assert_eq!(carry(&mut s.model, &kept).unwrap(), (0, vec![1]));
    }

    /// The moment about one axis of a beam turned by its own orientation is not carried to one that is not.
    #[test]
    fn a_release_about_one_axis_needs_the_same_axes() {
        let curve = GeometryRef::new("Frame", Entity::Edge("l1".into())).unwrap();
        let mesh = |s: &mut Session, orientation: Option<[f64; 3]>| {
            s.model = Model::default();
            let tag = s.model.geometry_tag(&curve).unwrap();
            s.model.set_node(1, [0.0; 3]).unwrap();
            s.model.set_node(2, [1.0, 0.0, 0.0]).unwrap();
            s.model.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
            s.model.tag_element(1, tag).unwrap();
            if let Some(v) = orientation {
                s.model.set_beam_orientation(1, v).unwrap();
            }
        };
        let (turned, one) = (Some([0.0, 1.0, 0.0]), [false, false, false, false, true, false]);
        for (free, after, want) in [(one, None, (0, vec![1])), (one, turned, (1, vec![])), (BeamReleases::PINNED, None, (1, vec![]))] {
            let mut s = Session::default();
            mesh(&mut s, turned);
            s.model.set_beam_releases(1, BeamReleases([free, [false; 6]])).unwrap();
            let kept = keep(&s.model);
            mesh(&mut s, after);
            assert_eq!(carry(&mut s.model, &kept).unwrap(), want, "{free:?} {after:?}");
        }
    }

    /// A beam between two clamped nodes with a load P at its middle bends by P L³ / (192 E I); pinned at both ends, by
    /// P L³ / (48 E I), and its clamps take no moment (Gere & Goodno, Mechanics of Materials, tables of deflections).
    #[test]
    fn pinning_a_clamped_beam_makes_it_simply_supported() {
        let mut s = frame(&[[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]], &[(1, 1, 2), (2, 2, 3)]);
        s.execute("model.set.create", &json!({"name": "clamped", "nodes": [1, 3]})).unwrap();
        s.execute("model.set.create", &json!({"name": "middle", "nodes": [2]})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "Fix", "target": {"set": "clamped"}, "type": "fixed"})).unwrap();
        s.execute("model.load.create", &json!({"name": "P", "target": {"set": "middle"}, "type": "force", "vector": [0, 0, -1000]})).unwrap();
        s.execute("model.step.create", &json!({"name": "S", "procedure": {"type": "static"}, "loads": ["P"], "boundary_conditions": ["Fix"]}))
            .unwrap();
        let middle = |s: &mut Session| {
            s.execute("solve.static", &json!({"step": "S"})).unwrap();
            let probe = s.execute("solve.probe", &json!({"step": "S", "nodes": [2]})).unwrap();
            probe.pointer("/nodes/0/displacement/2").and_then(Value::as_f64).unwrap()
        };
        let bent = |k: f64| -1000.0 * 8.0 / (k * 2.1e11 * (0.02 * 0.1f64.powi(3) / 12.0));
        let close = |got: f64, want: f64| assert!((got - want).abs() <= 1e-9 * want.abs(), "{got} against {want}");
        close(middle(&mut s), bent(192.0));
        let r = s.execute("model.beam.ends", &json!({"set": "beams"})).unwrap();
        assert_eq!((&r["changed"], &r["released"]), (&json!(2), &json!(2)), "{r}");
        assert_eq!(r["ends"][1], json!({"element": 2, "end": 2, "node": 3, "free": ["M_y", "M_z"]}));
        assert_eq!(s.latest_result("S").map(|(_, current)| current), Some(false), "a released end is a step input");
        close(middle(&mut s), bent(48.0));
        // One undo step back to the clamped beam, and `fixed` does the same.
        s.undo().unwrap();
        assert_eq!(s.model.released_beams().count(), 0);
        s.redo().unwrap();
        let r = s.execute("model.beam.ends", &json!({"ends": [{"element": 1, "end": 1}, {"element": 2, "end": 2}], "release": "fixed"})).unwrap();
        assert_eq!((&r["changed"], &r["released"]), (&json!(2), &json!(0)));
        close(middle(&mut s), bent(192.0));
    }

    #[test]
    fn beam_ends_refuses_what_it_cannot_set_and_keeps_the_model() {
        let mut s = frame(&[[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]], &[(1, 1, 2)]);
        s.model.set_element(2, ElementKind::Rod2, vec![2, 3]).unwrap();
        s.execute("model.set.create", &json!({"name": "rod", "elements": [2]})).unwrap();
        let one = json!([{"element": 1, "end": 1}]);
        let before = s.model.clone();
        for p in [
            json!({}),
            json!({"ends": []}),
            json!({"ends": one, "set": "beams"}),
            json!({"ends": [{"element": 1, "end": 0}]}),
            json!({"ends": [{"element": 1, "end": 3}]}),
            json!({"ends": [{"element": 9, "end": 1}]}),
            json!({"ends": [{"element": 2, "end": 1}]}),
            json!({"ends": [{"element": 1, "end": 1}, {"element": 1, "end": 2}], "release": "custom", "free": ["N"]}),
            json!({"ends": one, "release": "custom"}),
            json!({"ends": one, "release": "custom", "free": ["M_x"]}),
            json!({"ends": one, "release": "pinned", "free": ["N"]}),
            json!({"ends": one, "free": ["T"]}),
            json!({"ends": one, "release": "loose"}),
            json!({"set": "rod"}),
            json!({"set": "nothing"}),
        ] {
            assert!(s.execute("model.beam.ends", &p).is_err(), "{p}");
            assert_eq!(s.model, before, "{p}");
        }
        let r = s.execute("model.beam.ends", &json!({"ends": one, "release": "custom", "free": ["T", "M_y"]})).unwrap();
        assert_eq!(r["ends"][0]["free"], json!(["T", "M_y"]));
    }
}
