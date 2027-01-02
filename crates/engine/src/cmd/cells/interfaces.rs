//! Where the meshes of cells and bodies meet, and where those meetings conform.
//!
//! Two cells of a partitioned body meet across a partition `P`, on the faces named
//! `partition:P:a` and `partition:P:b` ([`partition_meetings`]). Two bodies of the design meet
//! where their faces touch ([`contact_meetings`]): faces of the two that face each other and lie
//! on each other, found on their tessellations as a bond finds them ([`fieldcraft_fcm::touching`]),
//! within [`fieldcraft_fcm_step::bond_tolerance`] of the chordal tolerance both were tessellated
//! with (each tessellation lies within that tolerance of the surface they share). Either way a
//! meeting is two [`Side`]s, each a body's element faces on its face, and it conforms where every
//! element face of one side is an element face of the other, node for node within the coincidence
//! distance ([`matching`]): the mesh of the smaller face is part of the larger one's.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::Shape;
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_model::geometry::Entity;
use fieldcraft_model::{ElementFace, GeometryRef, Model};

use crate::{EngineError, Result};

/// Distance (relative to the meshed bodies' joint bounding-box diagonal) within which the nodes
/// of two sides coincide.
pub(in crate::cmd) const COINCIDENT: f64 = 1e-7;

/// Why a meeting whose sides are [`Joined::Apart`] joins nothing.
pub(in crate::cmd) const APART: &str = "their tessellations touch, but no element face of either lies on one of the other: they meet along an edge, or in a band thinner than an element";

/// One side of a meeting: a body's element faces on one of its faces.
#[derive(Debug, Clone)]
pub(in crate::cmd) struct Side {
    pub(in crate::cmd) body: String,
    /// The face's name (`partition:P:a`, or a B-rep face's), which selects its pieces too.
    pub(in crate::cmd) face: String,
    pub(in crate::cmd) faces: Vec<ElementFace>,
    lo: [f64; 3],
    hi: [f64; 3],
}

impl Side {
    fn new(model: &Model, body: String, face: String, faces: Vec<ElementFace>) -> Side {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let nodes: BTreeSet<u32> = faces.iter().filter_map(|f| model.face_nodes(*f)).flatten().collect();
        for n in nodes.iter().filter_map(|&n| model.node(n)) {
            for k in 0..3 {
                lo[k] = lo[k].min(n.xyz[k]);
                hi[k] = hi[k].max(n.xyz[k]);
            }
        }
        Side { body, face, faces, lo, hi }
    }
}

/// Two sides that meet: across the partition `partition`, or (`None`) where two bodies' faces
/// touch.
#[derive(Debug, Clone)]
pub(in crate::cmd) struct Meeting {
    pub(in crate::cmd) partition: Option<String>,
    pub(in crate::cmd) a: Side,
    pub(in crate::cmd) b: Side,
}

/// The element faces of each of `cells` tagged with a partition's cut faces, by partition and
/// side.
pub(in crate::cmd) fn cut_sides(model: &Model, cells: &[String]) -> BTreeMap<String, [Vec<Side>; 2]> {
    let c = model.classification();
    // Tag → (partition, side), for cut faces of the meshed cells.
    let mut cut: BTreeMap<u32, (String, usize, String)> = BTreeMap::new();
    for (t, r) in c.entities().iter().enumerate() {
        let Entity::Face(name) = &r.entity else { continue };
        if !cells.contains(&r.body) {
            continue;
        }
        let base = name.split_once('#').map_or(name.as_str(), |(b, _)| b);
        let Some(rest) = base.strip_prefix("partition:") else { continue };
        let Some((partition, side)) = rest.rsplit_once(':') else { continue };
        let side = match side {
            "a" => 0,
            "b" => 1,
            _ => continue,
        };
        if let Ok(t) = u32::try_from(t) {
            cut.insert(t, (partition.to_string(), side, r.body.clone()));
        }
    }
    let mut grouped: BTreeMap<(String, usize, String), Vec<ElementFace>> = BTreeMap::new();
    for (&element, tags) in c.elements() {
        for (&face, t) in &tags.faces {
            if let Some(key) = cut.get(t) {
                grouped.entry(key.clone()).or_default().push(ElementFace { element, face });
            }
        }
    }
    let mut out: BTreeMap<String, [Vec<Side>; 2]> = BTreeMap::new();
    for ((partition, side, body), faces) in grouped {
        let face = format!("partition:{partition}:{}", if side == 0 { "a" } else { "b" });
        let s = Side::new(model, body, face, faces);
        if let Some(slot) = out.entry(partition).or_insert_with(|| [Vec::new(), Vec::new()]).get_mut(side) {
            slot.push(s);
        }
    }
    out
}

/// The cells of `cells` that meet across a partition: each cell on its `a` side against each on
/// its `b` side whose element faces overlap it in an area (not only along an edge), within `tol`.
pub(in crate::cmd) fn partition_meetings(model: &Model, cells: &[String], tol: f64) -> Vec<Meeting> {
    let mut out = Vec::new();
    for (partition, [a_sides, b_sides]) in cut_sides(model, cells) {
        for a in &a_sides {
            for b in &b_sides {
                // Faces on one plane overlap when their boxes share an area, not just an edge.
                let shared = (0..3).filter(|&i| a.lo[i].max(b.lo[i]) < a.hi[i].min(b.hi[i]) - tol).count();
                let touching = (0..3).all(|i| a.lo[i] <= b.hi[i] + tol && b.lo[i] <= a.hi[i] + tol);
                if touching && shared >= 2 {
                    out.push(Meeting { partition: Some(partition.clone()), a: a.clone(), b: b.clone() });
                }
            }
        }
    }
    out
}

/// Where the faces of the meshed bodies `shapes` touch, each pair of bodies `apart` does not
/// rule out (in the order of the bodies, then of their faces): each body tessellated within
/// `chordal` (a length, the tolerance their meshes were made with) or a thousandth of its own
/// diagonal if that is finer, and each pair of touching faces with the element faces tagged
/// with them.
pub(in crate::cmd) fn contact_meetings(model: &Model, shapes: &[&Shape], chordal: f64, apart: impl Fn(&str, &str) -> bool) -> Result<Vec<Meeting>> {
    if shapes.len() < 2 {
        return Ok(Vec::new());
    }
    // Each body is searched within its own tolerance: the run's, but no coarser than
    // [`fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE`] of the body's own diagonal. Faces within
    // twice it count as touching, on either side, so a tolerance taken from a large assembly's
    // extent (11 mm across 11 m) would join faces on the two sides of a 10 mm plate (#2037).
    let mut own = Vec::with_capacity(shapes.len());
    let mut surfaces = Vec::with_capacity(shapes.len());
    let mut boxes = Vec::with_capacity(shapes.len());
    for shape in shapes {
        let tolerance = chordal.min(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * shape.size()?);
        own.push(tolerance);
        let mesh = shape.tessellate(tolerance)?;
        let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
        let surface = BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options)
            .map_err(|e| EngineError::context(format!("body `{}`", shape.name), e))?;
        let m = shape.measure()?;
        boxes.push((m.bbox_min, m.bbox_max));
        surfaces.push(surface);
    }
    let c = model.classification();
    let mut by_tag: BTreeMap<u32, Vec<ElementFace>> = BTreeMap::new();
    for (&element, tags) in c.elements() {
        for (&face, &t) in &tags.faces {
            by_tag.entry(t).or_default().push(ElementFace { element, face });
        }
    }
    let side = |shape: &Shape, face: u32| -> Result<Option<Side>> {
        let Some(name) = shape.faces().get(face as usize).map(|f| f.name.clone()) else { return Ok(None) };
        let r = GeometryRef::face(shape.name.as_str(), name.as_str())?;
        let mut faces: Vec<ElementFace> = c.tags_selected_by(&r).iter().filter_map(|t| by_tag.get(t)).flatten().copied().collect();
        faces.sort_unstable();
        Ok(Some(Side::new(model, shape.name.clone(), name, faces)))
    };
    let mut out = Vec::new();
    let bodies: Vec<(&Shape, &BoundarySurface, [f64; 3], [f64; 3], f64)> = shapes
        .iter()
        .zip(&surfaces)
        .zip(&boxes)
        .zip(&own)
        .map(|(((shape, surface), &(lo, hi)), &tolerance)| (*shape, surface, lo, hi, tolerance))
        .collect();
    for (i, &(first, sa, lo_a, hi_a, ta)) in bodies.iter().enumerate() {
        for &(second, sb, lo_b, hi_b, tb) in bodies.iter().skip(i + 1) {
            let reach = fieldcraft_fcm_step::bond_tolerance(ta, tb);
            if apart(&first.name, &second.name) || (0..3).any(|k| lo_a[k] > hi_b[k] + reach || lo_b[k] > hi_a[k] + reach) {
                continue;
            }
            let chordal_of = |body: usize| if body == 0 { ta } else { tb };
            let touches = fieldcraft_fcm::touching(&[sa, sb], |_, _| reach, chordal_of).map_err(fieldcraft_fcm_step::Error::from)?;
            for t in touches {
                if let (Some(a), Some(b)) = (side(first, t.first.1)?, side(second, t.second.1)?) {
                    out.push(Meeting { partition: None, a, b });
                }
            }
        }
    }
    Ok(out)
}

/// How the element faces of two sides of a meeting lie on each other ([`matching`]).
#[derive(Debug, Clone, PartialEq)]
pub(in crate::cmd) enum Match {
    /// The faces that lie on each other are the same faces, node for node: the merge that joins
    /// them, each node of a shared element face into the node at its place on the other side
    /// (empty when they share their nodes already).
    Same(BTreeMap<u32, u32>),
    /// No element face of either side lies on one of the other: the faces touch along an edge, or
    /// in a band too thin for an element face's centre.
    Apart,
    /// Faces lie on each other without matching.
    Differ,
}

/// Whether the element faces of `a` and `b` that lie on each other are the same faces, node for
/// node within `tol`: every face of one side is the other's (the mesh of one side is part of the
/// other's), or (faces that overlap in part) every face of either side that is not the other's
/// lies off the other side's faces.
pub(in crate::cmd) fn matching(model: &Model, a: &Side, b: &Side, tol: f64) -> Match {
    let nodes = |s: &Side| -> BTreeSet<u32> { s.faces.iter().filter_map(|f| model.face_nodes(*f)).flatten().collect() };
    let (na, nb) = (nodes(a), nodes(b));
    let both: BTreeSet<u32> = na.union(&nb).copied().collect();
    let Ok(map) = fieldcraft_mesh::join::coincident_nodes(model, Some(&both), tol) else { return Match::Differ };
    // Each element face by its nodes, a node by the survivor of its place.
    let key = |f: ElementFace| -> Option<Vec<u32>> {
        let mut k: Vec<u32> = model.face_nodes(f)?.into_iter().map(|n| map.get(&n).copied().unwrap_or(n)).collect();
        k.sort_unstable();
        Some(k)
    };
    let keys = |s: &Side| -> Option<BTreeSet<Vec<u32>>> { s.faces.iter().map(|&f| key(f)).collect() };
    let (Some(ka), Some(kb)) = (keys(a), keys(b)) else { return Match::Differ };
    let common = ka.intersection(&kb).count();
    let a_on_b = lies_on(model, a, &kb, b, &key);
    let b_on_a = lies_on(model, b, &ka, a, &key);
    if common == 0 {
        return if a_on_b || b_on_a { Match::Differ } else { Match::Apart };
    }
    if common != ka.len() && common != kb.len() && (a_on_b || b_on_a) {
        return Match::Differ;
    }
    let shared: BTreeSet<u32> = ka.intersection(&kb).flatten().copied().collect();
    // Each merge joins a node of one side to one of the other, on the shared element faces.
    Match::Same(
        map.into_iter()
            .filter(|(from, to)| shared.contains(to) && ((na.contains(from) && nb.contains(to)) || (nb.contains(from) && na.contains(to))))
            .collect(),
    )
}

/// The corner positions of element face `f` (three or four, before mid-side nodes).
fn corners(model: &Model, f: ElementFace) -> Option<Vec<[f64; 3]>> {
    let nodes = model.face_nodes(f)?;
    let n = match nodes.len() {
        3 | 6 => 3,
        4 | 8 | 9 => 4,
        _ => return None,
    };
    nodes.iter().take(n).map(|&v| model.node(v).map(|x| x.xyz)).collect()
}

/// Whether a face of `s` whose `key` (its nodes as [`matching`] merges them, sorted) is not one
/// of `others` lies on a face of `other` that shares none of its nodes: its centre within a third
/// of its smallest altitude of one. A face that borders it shares the nodes of that edge or
/// corner (its centre is a third of an altitude from the edge, exactly the bound); one meshed
/// apart on it lies within the chordal gap of the surfaces.
fn lies_on(model: &Model, s: &Side, others: &BTreeSet<Vec<u32>>, other: &Side, key: &dyn Fn(ElementFace) -> Option<Vec<u32>>) -> bool {
    let tris = |f: ElementFace| -> Vec<[[f64; 3]; 3]> {
        match corners(model, f).as_deref() {
            Some(&[a, b, c]) => vec![[a, b, c]],
            Some(&[a, b, c, d]) => vec![[a, b, c], [a, c, d]],
            _ => Vec::new(),
        }
    };
    let theirs: Vec<(Vec<u32>, [[f64; 3]; 3])> =
        other.faces.iter().flat_map(|&f| tris(f).into_iter().map(move |t| (key(f).unwrap_or_default(), t))).collect();
    s.faces.iter().any(|&f| {
        let Some(own) = key(f).filter(|k| !others.contains(k)) else { return false };
        let mine = tris(f);
        let Some(pts) = corners(model, f) else { return false };
        let centre = pts.iter().fold([0.0; 3], |c, p| [c[0] + p[0], c[1] + p[1], c[2] + p[2]]).map(|x| x / pts.len() as f64);
        let altitude = mine
            .iter()
            .flat_map(|&[a, b, c]| {
                let area2 = norm(cross(sub(b, a), sub(c, a)));
                [(a, b), (b, c), (c, a)].map(|(p, q)| area2 / norm(sub(q, p)).max(f64::MIN_POSITIVE))
            })
            .fold(f64::INFINITY, f64::min);
        theirs.iter().filter(|(k, _)| !k.iter().any(|n| own.binary_search(n).is_ok())).any(|&(_, [a, b, c])| {
            let q = fieldcraft_mesh::tet::geometry::closest_on_triangle(centre, a, b, c);
            norm(sub(q, centre)) < altitude / 3.0
        })
    })
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

/// How [`merge_matching`] joined a meeting.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::cmd) enum Joined {
    /// The sides matched: the nodes merged.
    Merged(usize),
    /// No element face of either side lies on the other's ([`Match::Apart`]): nothing to join.
    Apart,
    /// Faces lie on each other without matching: nothing changed.
    Differ,
}

/// Join meeting `m` where its sides match ([`matching`]): their coincident nodes merged.
pub(in crate::cmd) fn merge_matching(model: &mut Model, m: &Meeting, tol: f64) -> Result<Joined> {
    Ok(match matching(model, &m.a, &m.b, tol) {
        Match::Same(map) => {
            if !map.is_empty() {
                model.merge_nodes(&map)?;
            }
            Joined::Merged(map.len())
        }
        Match::Apart => Joined::Apart,
        Match::Differ => Joined::Differ,
    })
}

/// How far apart the two sides of a contact meeting really lie, measured on the exact surfaces:
/// the largest distance by which a node of either side's element faces stands off the other
/// side's face (`gap`, outside the other body) or lies behind it (`overlap`, inside it). Each
/// side's nodes are measured from their foot on their own exact face (a node on a curved face's
/// tessellation lies up to a chord's sag inside it) and count past a thousandth of that side's
/// own tessellation tolerance (`chordal`, or a thousandth of the body's diagonal if finer); a node
/// on a face without an exact surface counts only past the whole tolerance (within it a node is
/// on its face as tessellated),
/// and only where they face the other side (their foot on its face lies on its element faces).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(in crate::cmd) struct Separation {
    pub(in crate::cmd) gap: f64,
    pub(in crate::cmd) overlap: f64,
    /// Measured at a sample of the nodes (a large meeting, past [`MAX_SEPARATION_LOOKS`]): the
    /// largest gap or overlap may lie at a node left out.
    pub(in crate::cmd) sampled: bool,
}

/// The [`Separation`] of meeting `m` between bodies of `shapes`; `None` for a partition, or
/// where neither side's face has a closed-form surface to measure against.
pub(in crate::cmd) fn separation(model: &Model, shapes: &[&Shape], m: &Meeting, chordal: f64) -> Result<Option<Separation>> {
    if m.partition.is_some() {
        return Ok(None);
    }
    let shape = |body: &str| shapes.iter().copied().find(|s| s.name == body);
    let mut out: Option<Separation> = None;
    for (from, onto) in [(&m.a, &m.b), (&m.b, &m.a)] {
        let (Some(own), Some(other)) = (shape(&from.body), shape(&onto.body)) else { continue };
        let Some(index) = other.faces().iter().position(|f| f.name == onto.face) else { continue };
        let Some(Some(surface)) = super::super::mesh::analytic_surfaces(other).into_iter().nth(index) else { continue };
        // A node of this side's mesh lies on its own face's tessellation, up to a chord's sag
        // inside a curved face: measured from its foot on its own exact face where it has one,
        // so the sag is not taken for a gap or an overlap.
        let mine = own.faces().iter().position(|f| f.name == from.face);
        let own_surface = mine.and_then(|i| super::super::mesh::analytic_surfaces(own).into_iter().nth(i).flatten());
        let tolerance = chordal.min(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * own.size()?);
        // The other side's element faces: centre, reach (centre to its farthest node), the
        // outward normal (away from its element's centre) and its outline: the corners in their
        // loop order, with a quadratic face's mid-side nodes between them (its edges bulge).
        let pos = |n: u32| model.node(n).map(|n| n.xyz);
        let mut targets: Vec<([f64; 3], f64, [f64; 3], Vec<[f64; 3]>)> = Vec::with_capacity(onto.faces.len());
        for f in &onto.faces {
            let (Some(nodes), Some(e)) = (model.face_nodes(*f), model.element(f.element)) else { continue };
            let pts: Vec<[f64; 3]> = nodes.iter().filter_map(|&n| pos(n)).collect();
            let all: Vec<[f64; 3]> = e.nodes.iter().filter_map(|&n| pos(n)).collect();
            if pts.len() < 3 || all.is_empty() {
                continue;
            }
            let mean = |p: &[[f64; 3]]| [0, 1, 2].map(|k| p.iter().map(|x| x[k]).sum::<f64>() / p.len() as f64);
            let (c, ce) = (mean(&pts), mean(&all));
            let reach = pts.iter().map(|p| dist(*p, c)).fold(0.0, f64::max);
            let (u, w) = (sub(pts[2], pts[0]), sub(pts[pts.len() - 1], pts[1]));
            let mut n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]];
            if dot(n, sub(c, ce)) < 0.0 {
                n = n.map(|x| -x);
            }
            targets.push((c, reach, n, outline(&pts)));
        }
        if targets.is_empty() {
            continue;
        }
        let nodes: BTreeSet<u32> = from.faces.iter().filter_map(|f| model.face_nodes(*f)).flatten().collect();
        let stride = look_stride(nodes.len(), targets.len());
        let sep = out.get_or_insert_with(Separation::default);
        sep.sampled |= stride > 1;
        for p in nodes.iter().step_by(stride).filter_map(|&n| pos(n)) {
            let p = own_surface.as_ref().and_then(|s| s.project(p)).unwrap_or(p);
            let Some(q) = surface.project(p) else { continue };
            // The sphere round a face is the broad look; the foot must then lie on the face itself
            // (within the tolerance), or the node overhangs the other side and is not measured.
            let Some((_, _, normal, _)) = targets
                .iter()
                .filter(|(c, reach, _, _)| dist(q, *c) <= 1.01 * reach + tolerance)
                .filter(|(_, reach, n, corners)| on_face(q, *n, corners, tolerance + 0.01 * reach))
                .min_by(|x, y| dist(q, x.0).total_cmp(&dist(q, y.0)))
            else {
                continue;
            };
            let normal = *normal;
            let d = dist(p, q);
            // Both points on exact faces: only a skin of rounding is touching. A node left on its
            // tessellation (no exact face of its own) is touching within the tolerance.
            let touching = if own_surface.is_some() { tolerance * EXACT_SKIN } else { tolerance };
            if d <= touching {
                continue;
            }
            if dot(sub(p, q), normal) >= 0.0 {
                sep.gap = sep.gap.max(d);
            } else {
                sep.overlap = sep.overlap.max(d);
            }
        }
    }
    Ok(out)
}

/// Bounded: the step through `nodes` source nodes that keeps their looks at `targets` faces
/// within [`MAX_SEPARATION_LOOKS`] (a budget of nodes per target, the stride rounded up so the
/// sample stays within it; one node per target at least).
fn look_stride(nodes: usize, targets: usize) -> usize {
    let budget = (MAX_SEPARATION_LOOKS / targets.max(1)).max(1);
    nodes.div_ceil(budget).max(1)
}

/// A face's outline in loop order from its node list (corners first, three for a triangle and its
/// six-node form, else four; then the mid-side nodes, the one after corner `k` between corners
/// `k` and `k + 1`): the corners alone for a linear face, corner and mid-side node in turn for a
/// quadratic one.
fn outline(pts: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let k = if matches!(pts.len(), 3 | 6) { 3 } else { 4 };
    let (corners, mids) = (pts.get(..k).unwrap_or(pts), pts.get(k..).unwrap_or_default());
    if mids.len() != corners.len() {
        return corners.to_vec();
    }
    corners.iter().zip(mids).flat_map(|(&c, &m)| [c, m]).collect()
}

/// Whether `q` lies over the flat polygon of `corners` (in loop order, with normal `n`), allowing
/// `slack` outside each edge.
fn on_face(q: [f64; 3], n: [f64; 3], corners: &[[f64; 3]], slack: f64) -> bool {
    let ln = dot(n, n).sqrt();
    if !(ln > 0.0) || corners.len() < 3 {
        return false;
    }
    corners.iter().zip(corners.iter().cycle().skip(1)).all(|(&a, &b)| {
        let (e, v) = (sub(b, a), sub(q, a));
        let c = [e[1] * v[2] - e[2] * v[1], e[2] * v[0] - e[0] * v[2], e[0] * v[1] - e[1] * v[0]];
        // The signed distance of q inside the edge, in the face's plane.
        let le = dot(e, e).sqrt();
        !(le > 0.0) || dot(c, n) / (le * ln) >= -slack
    })
}

/// Of the tessellation tolerance, what counts as touching between two exact faces: rounding,
/// not geometry (a press fit of a few hundredths of a millimetre is far above it).
const EXACT_SKIN: f64 = 1e-3; // unit-factors: a fraction of the tolerance, not a conversion

/// The most node-to-face looks [`separation`] takes for one side of a meeting.
const MAX_SEPARATION_LOOKS: usize = 1 << 22;

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    dot(sub(a, b), sub(a, b)).sqrt()
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::ElementKind;

    use super::*;

    /// Two tetrahedra whose faces on z = 0 meet along the square's diagonal only (their nodes there
    /// coincident, unmerged): each face's centre lies exactly a third of its altitude from the other
    /// face, yet no element face lies on the other side's, so the meeting is apart.
    #[test]
    fn faces_meeting_along_an_edge_are_apart() {
        let mut m = Model::default();
        let below = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]];
        let above = [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 1.0]];
        for (k, p) in below.iter().chain(&above).enumerate() {
            m.set_node(k as u32 + 1, *p).unwrap();
        }
        m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, ElementKind::Tet4, vec![5, 6, 7, 8]).unwrap();
        let side = |e: u32| {
            let faces = (1..=4).map(|face| ElementFace { element: e, face }).collect();
            Side::new(&m, format!("B{e}"), "F".into(), faces)
        };
        assert_eq!(matching(&m, &side(1), &side(2), 1e-9), Match::Apart);
    }

    /// The stride keeps the looks within the cap: 3000 nodes at 3000 faces take at most
    /// MAX_SEPARATION_LOOKS, and a small meeting looks at every node.
    #[test]
    fn the_look_stride_keeps_the_cap() {
        for (nodes, targets) in [(3000, 3000), (2100, 2000), (1 << 22, 1), (10, 1 << 23), (5, 5)] {
            let stride = look_stride(nodes, targets);
            assert!(nodes.div_ceil(stride) * targets <= MAX_SEPARATION_LOOKS.max(targets), "{nodes} × {targets}: stride {stride}");
        }
        assert_eq!(look_stride(5, 5), 1);
    }

    /// A foot inside a unit square is on it, one past an edge by more than the slack is not.
    #[test]
    fn a_foot_off_the_face_is_not_on_it() {
        let square = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let up = [0.0, 0.0, 1.0];
        assert!(on_face([0.5, 0.5, 0.0], up, &square, 1e-6));
        assert!(on_face([1.0 + 1e-7, 0.5, 0.0], up, &square, 1e-6));
        assert!(!on_face([1.1, 0.5, 0.0], up, &square, 1e-6));
        assert!(!on_face([0.5, -0.1, 0.0], up, &square[..3], 1e-6));
    }

    /// A six-node face's outline runs corner, mid-side node, corner, …, so a foot on a mid-side
    /// node bulging out past the straight edge is on the face.
    #[test]
    fn a_quadratic_faces_bulge_is_on_it() {
        let tri6 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.5, -0.2, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]];
        let loop6 = outline(&tri6);
        assert_eq!(loop6.len(), 6);
        assert_eq!(loop6[1], [0.5, -0.2, 0.0]);
        let up = [0.0, 0.0, 1.0];
        assert!(on_face([0.5, -0.15, 0.0], up, &loop6, 1e-6), "inside the bulge");
        assert!(!on_face([0.5, -0.15, 0.0], up, &outline(&tri6[..3]), 1e-6), "outside the straight edge");
    }
}
