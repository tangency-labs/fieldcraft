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
    /// How far apart the two sides' surfaces may lie and still be found touching: 0 across a
    /// partition (one surface), [`fieldcraft_fcm_step::bond_tolerance`] of the chordal tolerance
    /// between bodies.
    pub(in crate::cmd) reach: f64,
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
                    out.push(Meeting { partition: Some(partition.clone()), a: a.clone(), b: b.clone(), reach: 0.0 });
                }
            }
        }
    }
    out
}

/// Where the faces of the meshed bodies `shapes` touch, each pair of bodies `apart` does not
/// rule out (in the order of the bodies, then of their faces): the bodies tessellated within
/// `chordal` (a length, the tolerance their meshes were made with), and each pair of touching
/// faces with the element faces tagged with them.
pub(in crate::cmd) fn contact_meetings(model: &Model, shapes: &[&Shape], chordal: f64, apart: impl Fn(&str, &str) -> bool) -> Result<Vec<Meeting>> {
    if shapes.len() < 2 {
        return Ok(Vec::new());
    }
    let reach = fieldcraft_fcm_step::bond_tolerance(chordal, chordal);
    let mut surfaces = Vec::with_capacity(shapes.len());
    let mut boxes = Vec::with_capacity(shapes.len());
    for shape in shapes {
        let mesh = shape.tessellate(chordal)?;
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
    let bodies: Vec<(&Shape, &BoundarySurface, [f64; 3], [f64; 3])> =
        shapes.iter().zip(&surfaces).zip(&boxes).map(|((shape, surface), &(lo, hi))| (*shape, surface, lo, hi)).collect();
    for (i, &(first, sa, lo_a, hi_a)) in bodies.iter().enumerate() {
        for &(second, sb, lo_b, hi_b) in bodies.iter().skip(i + 1) {
            if apart(&first.name, &second.name) || (0..3).any(|k| lo_a[k] > hi_b[k] + reach || lo_b[k] > hi_a[k] + reach) {
                continue;
            }
            let touches = fieldcraft_fcm::touching(&[sa, sb], |_, _| reach, |_| chordal).map_err(fieldcraft_fcm_step::Error::from)?;
            for t in touches {
                if let (Some(a), Some(b)) = (side(first, t.first.1)?, side(second, t.second.1)?) {
                    out.push(Meeting { partition: None, a, b, reach });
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
pub(in crate::cmd) fn matching(model: &Model, a: &Side, b: &Side, tol: f64, reach: f64) -> Match {
    let nodes = |s: &Side| -> BTreeSet<u32> { s.faces.iter().filter_map(|f| model.face_nodes(*f)).flatten().collect() };
    let (na, nb) = (nodes(a), nodes(b));
    let both: BTreeSet<u32> = na.union(&nb).copied().collect();
    let Ok(mut map) = fieldcraft_mesh::join::coincident_nodes(model, Some(&both), tol) else { return Match::Differ };
    same_mid_sides(model, a, b, reach, &mut map);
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

/// Map, in `map` (coincident nodes to their survivors), the mid-side node of each edge of a face
/// of `b` whose two corners are the corners of an edge of a face of `a` into that edge's mid-side
/// node on `a`. Both are the one edge, but each body placed its mid-side node on its own face,
/// and across a gap or an overlap those lie apart.
///
/// Two conditions keep the merge safe. The nodes must lie within `reach` of each other: each lies
/// on its own body's face, and the meeting found those faces touching within `reach`, so the two
/// placements of one edge are at most that far apart; farther, one was backed off towards the
/// chord to keep a thin element valid (`tet::quadratic`), or the edge folds, and neither is
/// merged. And every element of `b` around the node must stay valid with the node at its new
/// place, by the certified Jacobian test the mesher's validity gate uses
/// ([`fieldcraft_mesh::quality::element_validity`]); a merge that would turn one inside out is
/// left alone, and the faces stay unmatched.
fn same_mid_sides(model: &Model, a: &Side, b: &Side, reach: f64, map: &mut BTreeMap<u32, u32>) {
    let survivor = |map: &BTreeMap<u32, u32>, n: u32| map.get(&n).copied().unwrap_or(n);
    // A quadratic face's edges: its corners in order, each followed round by its mid-side node.
    let edges = |map: &BTreeMap<u32, u32>, f: ElementFace| -> Vec<((u32, u32), u32)> {
        let Some(nodes) = model.face_nodes(f) else { return Vec::new() };
        let n = match nodes.len() {
            6 => 3,
            8 => 4,
            _ => return Vec::new(),
        };
        (0..n)
            .filter_map(|k| {
                let (p, q, mid) = (nodes.get(k)?, nodes.get((k + 1) % n)?, nodes.get(n + k)?);
                let (p, q) = (survivor(map, *p), survivor(map, *q));
                Some(((p.min(q), p.max(q)), *mid))
            })
            .collect()
    };
    let on_a: BTreeMap<(u32, u32), u32> = a.faces.iter().flat_map(|&f| edges(map, f)).collect();
    let xyz = |n: u32| model.node(n).map(|x| x.xyz);
    let mut candidates: BTreeMap<u32, u32> = BTreeMap::new();
    for f in &b.faces {
        for ((p, q), mid) in edges(map, *f) {
            let Some(&theirs) = on_a.get(&(p, q)) else { continue };
            let (mid_b, mid_a) = (survivor(map, mid), survivor(map, theirs));
            if mid_b == mid_a || map.contains_key(&mid) {
                continue;
            }
            let (Some(x), Some(y)) = (xyz(mid_b), xyz(mid_a)) else { continue };
            if norm(sub(x, y)) <= reach {
                candidates.insert(mid, mid_a);
            }
        }
    }
    if candidates.is_empty() {
        return;
    }
    // The elements around each candidate node, checked with the node moved.
    let mut around: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (label, e) in model.elements() {
        for n in e.nodes.iter().filter(|n| candidates.contains_key(n)) {
            around.entry(*n).or_default().push(*label);
        }
    }
    for (mid, to) in candidates {
        let Some(place) = xyz(to) else { continue };
        let stays_valid = around.get(&mid).into_iter().flatten().all(|label| {
            let Some(e) = model.element(*label) else { return false };
            let x: Option<Vec<[f64; 3]>> = e.nodes.iter().map(|n| if *n == mid { Some(place) } else { xyz(*n) }).collect();
            x.and_then(|x| fieldcraft_mesh::quality::element_validity(e.kind, &x).ok())
                .is_some_and(|v| v.validity == fieldcraft_mesh::quality::Validity::Valid)
        });
        if stays_valid {
            map.insert(mid, to);
        }
    }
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
    Ok(match matching(model, &m.a, &m.b, tol, m.reach) {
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
        assert_eq!(matching(&m, &side(1), &side(2), 1e-9, 0.0), Match::Apart);
    }

    /// Two thin tet10s on one right triangle (legs 1, heights 0.002 below and above), the
    /// triangle's mid-side nodes curved to z = -0.0005 on the lower and -0.001 on the upper, both
    /// valid: moving the upper's nodes up to -0.0005 keeps it valid and merges; moving the lower's
    /// down to -0.001, half its height, would turn it inside out, and is not done.
    #[test]
    fn a_mid_side_merge_that_would_invert_an_element_is_not_made() {
        let mut m = Model::default();
        let (p0, p1, p2) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let mid = |a: [f64; 3], b: [f64; 3], z: Option<f64>| {
            let c = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, (a[2] + b[2]) / 2.0];
            [c[0], c[1], z.unwrap_or(c[2])]
        };
        // Lower tet: corners p0, p2, p1 (so its volume is positive), apex below.
        let low = [0.25, 0.25, -0.002];
        let lower = [
            p0,
            p2,
            p1,
            low,
            mid(p0, p2, Some(-0.0005)),
            mid(p2, p1, Some(-0.0005)),
            mid(p1, p0, Some(-0.0005)),
            mid(p0, low, None),
            mid(p2, low, None),
            mid(p1, low, None),
        ];
        // Upper tet: corners p0, p1, p2, apex above.
        let high = [0.25, 0.25, 0.002];
        let upper = [
            p0,
            p1,
            p2,
            high,
            mid(p0, p1, Some(-0.001)),
            mid(p1, p2, Some(-0.001)),
            mid(p2, p0, Some(-0.001)),
            mid(p0, high, None),
            mid(p1, high, None),
            mid(p2, high, None),
        ];
        for (k, p) in lower.iter().enumerate() {
            m.set_node(k as u32 + 1, *p).unwrap();
        }
        for (k, p) in upper.iter().enumerate() {
            m.set_node(k as u32 + 11, *p).unwrap();
        }
        m.set_element(1, ElementKind::Tet10, (1..=10).collect()).unwrap();
        m.set_element(2, ElementKind::Tet10, (11..=20).collect()).unwrap();
        for e in [1, 2] {
            let el = m.element(e).unwrap();
            let x: Vec<[f64; 3]> = el.nodes.iter().map(|n| m.node(*n).unwrap().xyz).collect();
            assert_eq!(
                fieldcraft_mesh::quality::element_validity(el.kind, &x).unwrap().validity,
                fieldcraft_mesh::quality::Validity::Valid,
                "element {e}"
            );
        }
        let side = |e: u32| Side::new(&m, format!("B{e}"), "F".into(), vec![ElementFace { element: e, face: 1 }]);
        let reach = 0.01;
        // The upper's nodes moved onto the lower's: valid, merged node for node.
        let Match::Same(map) = matching(&m, &side(1), &side(2), 1e-9, reach) else { panic!("the upper's mid-side nodes move down") };
        assert!([15, 16, 17].iter().all(|n| map.contains_key(n)), "{map:?}");
        // The lower's nodes moved up onto the upper's would invert the lower: not merged.
        let kept = matching(&m, &side(2), &side(1), 1e-9, reach);
        assert!(!matches!(&kept, Match::Same(map) if [5, 6, 7].iter().any(|n| map.contains_key(n))), "{kept:?}");
    }
}
