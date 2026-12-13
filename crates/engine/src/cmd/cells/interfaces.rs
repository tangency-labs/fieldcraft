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
                    out.push(Meeting { partition: None, a, b });
                }
            }
        }
    }
    Ok(out)
}

/// Where the element faces of `a` and `b` that lie on each other are the same faces, node for node
/// within `tol`: every face of one side is the other's (the mesh of one side is part of the
/// other's), or (faces that overlap in part) every face of either side that is not the other's
/// lies off the other side's faces. The merge that joins them, each node of a shared element face
/// into the node at its place on the other side (empty when they share their nodes already).
/// `None` where faces lie on each other without matching.
pub(in crate::cmd) fn matching(model: &Model, a: &Side, b: &Side, tol: f64) -> Option<BTreeMap<u32, u32>> {
    let nodes = |s: &Side| -> BTreeSet<u32> { s.faces.iter().filter_map(|f| model.face_nodes(*f)).flatten().collect() };
    let (na, nb) = (nodes(a), nodes(b));
    let both: BTreeSet<u32> = na.union(&nb).copied().collect();
    let map = fieldcraft_mesh::join::coincident_nodes(model, Some(&both), tol).ok()?;
    // Each element face by its nodes, a node by the survivor of its place.
    let key = |f: ElementFace| -> Option<Vec<u32>> {
        let mut k: Vec<u32> = model.face_nodes(f)?.into_iter().map(|n| map.get(&n).copied().unwrap_or(n)).collect();
        k.sort_unstable();
        Some(k)
    };
    let keys = |s: &Side| -> Option<BTreeSet<Vec<u32>>> { s.faces.iter().map(|&f| key(f)).collect() };
    let (ka, kb) = (keys(a)?, keys(b)?);
    let common = ka.intersection(&kb).count();
    if common == 0 || (common != ka.len() && common != kb.len() && (lies_on(model, a, &kb, b, &key) || lies_on(model, b, &ka, a, &key))) {
        return None;
    }
    let shared: BTreeSet<u32> = ka.intersection(&kb).flatten().copied().collect();
    // Each merge joins a node of one side to one of the other, on the shared element faces.
    Some(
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
/// of `others` lies on a face of `other`: its centre within a third of its smallest altitude of one.
/// A face off the other side that only borders it has its centre at least that far (a triangle's
/// centroid lies a third of each altitude from that side); one meshed apart on it, within the
/// chordal gap of the surfaces.
fn lies_on(model: &Model, s: &Side, others: &BTreeSet<Vec<u32>>, other: &Side, key: &dyn Fn(ElementFace) -> Option<Vec<u32>>) -> bool {
    let tris = |f: ElementFace| -> Vec<[[f64; 3]; 3]> {
        match corners(model, f).as_deref() {
            Some(&[a, b, c]) => vec![[a, b, c]],
            Some(&[a, b, c, d]) => vec![[a, b, c], [a, c, d]],
            _ => Vec::new(),
        }
    };
    let theirs: Vec<[[f64; 3]; 3]> = other.faces.iter().flat_map(|&f| tris(f)).collect();
    s.faces.iter().any(|&f| {
        if key(f).is_none_or(|k| others.contains(&k)) {
            return false;
        }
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
        theirs.iter().any(|&[a, b, c]| {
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

/// Join meeting `m` where its sides match ([`matching`]): their coincident nodes merged. Returns
/// the nodes merged, or `None` (nothing changed) where they do not match.
pub(in crate::cmd) fn merge_matching(model: &mut Model, m: &Meeting, tol: f64) -> Result<Option<usize>> {
    let Some(map) = matching(model, &m.a, &m.b, tol) else { return Ok(None) };
    if !map.is_empty() {
        model.merge_nodes(&map)?;
    }
    Ok(Some(map.len()))
}
