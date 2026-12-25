//! The space inside a hollow body, as a body of its own ([`Design::with_interiors`]).
//!
//! Each opening is a closed loop of the body's edges. Leaving those edges out parts the body's
//! faces into groups joined across the edges left: one group bounds the space, the others the
//! outside. Which is which follows from the divergence theorem: a group's triangles, closed by a
//! fan over each opening, enclose a volume that is negative where the body's outward normals point
//! into it, as they do on the walls of a space inside. The kernel then copies those faces, closes
//! each opening with one flat face on its loop, and sews them into a solid.
//!
//! The wall faces keep their persistent names, and the face over opening `k` is `opening:<k>`
//! (from 1, in the order given), so sets can tell the walls from the openings.
//!
//! Interiors join the bodies of the design as opened, so partitions, merges and meshes take them
//! as they take any other body.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::interior::{Interior, MAX_INTERIORS, Opening};
use solidcraft_kernel::history::FaceOrigin;
use solidcraft_kernel::{Body, guard};

use crate::edges::{EDGE_TOLERANCE, Edge};
use crate::partition::vec3;
use crate::{Design, Error, Face, FaceSurface, FeatureError, Result, Shape, SurfaceMesh};

/// The interiors of a design: what was asked, and what was built.
#[derive(Debug, Clone, Default)]
pub(crate) struct Interiors {
    requests: Vec<Interior>,
    reports: Vec<InteriorReport>,
}

/// What an interior made.
#[derive(Debug, Clone, PartialEq)]
pub struct InteriorReport {
    pub name: String,
    /// The body made, `<source>/<name>`.
    pub body: String,
    /// The hollow body.
    pub source: String,
    /// The faces that were the hollow body's, by the names they keep.
    pub walls: Vec<String>,
    /// The face over each opening, in the order the openings were given.
    pub openings: Vec<String>,
}

/// Openings with a face of their own a message names at most.
const NAMED: usize = 4;

/// The name of the face over opening `k` (from 0).
fn opening_name(k: usize) -> String {
    format!("opening:{}", k + 1)
}

impl Design {
    /// What the interiors made ([`Design::with_interiors`]), in order.
    pub fn interiors(&self) -> &[InteriorReport] {
        &self.interiors.reports
    }

    /// The design with the space each of `interiors` names as a further body, replacing the
    /// interiors it had. It comes before the partitions ([`Design::partitioned`]), which are to be
    /// applied again. One that fails is listed in [`Design::errors`] (feature `interior <name>`)
    /// and changes nothing.
    pub fn with_interiors(mut self, interiors: &[Interior]) -> Result<Design> {
        if interiors.len() > MAX_INTERIORS {
            return Err(Error::Invalid(format!("a design takes at most {MAX_INTERIORS} interiors")));
        }
        if self.interiors.requests == interiors {
            return Ok(self);
        }
        let old: BTreeSet<&str> = self.interiors.reports.iter().map(|r| r.body.as_str()).collect();
        let mut source: Vec<Shape> = self.source.iter().filter(|b| !old.contains(b.name.as_str())).cloned().collect();
        self.errors.retain(|e| !e.feature.starts_with("interior "));
        let solids = source.len();
        let mut reports = Vec::with_capacity(interiors.len());
        fieldcraft_model::progress::stage("Interiors", Some(interiors.len() as f64), "interiors");
        for (k, m) in interiors.iter().enumerate() {
            fieldcraft_model::progress::count(k as f64);
            fieldcraft_model::progress::check()?;
            let name = format!("{}/{}", m.body, m.name);
            let built = match source.iter().take(solids).find(|b| b.name == m.body) {
                None => Err(Error::Invalid(format!("no body `{}`", m.body))),
                Some(_) if source.iter().any(|b| b.name == name) => Err(Error::Invalid(format!("the design has a body `{name}` already"))),
                Some(body) => build(body, m, name),
            };
            match built {
                Ok((shape, report)) => {
                    source.push(shape);
                    reports.push(report);
                }
                Err(e @ Error::Model(_)) => return Err(e),
                Err(e) => {
                    self.errors.push(FeatureError { feature: format!("interior {}", m.name), message: e.to_string(), bodies: vec![m.body.clone()] })
                }
            }
        }
        self.interiors = std::sync::Arc::new(Interiors { requests: interiors.to_vec(), reports });
        self.bodies = source.clone();
        self.source = std::sync::Arc::new(source);
        self.opened = std::sync::Arc::clone(&self.source);
        // Midsurfaces are kept for the source they were built from.
        self.built = Default::default();
        Ok(self)
    }
}

/// The smaller of two groups' representatives becomes both's.
fn join(parent: &mut [usize], a: usize, b: usize) {
    let (a, b) = (root(parent, a), root(parent, b));
    if let Some(p) = parent.get_mut(a.max(b)) {
        *p = a.min(b);
    }
}

/// The representative of `i`'s group.
fn root(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = parent.get(i).filter(|p| **p != i) {
        let up = parent.get(p).copied().unwrap_or(p);
        if let Some(x) = parent.get_mut(i) {
            *x = up;
        }
        i = up;
    }
    i
}

/// The closed loops of `edges` (indices) by the ends they share, each in index order.
fn loops(edges: &[Edge], of: &[usize]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..of.len()).collect();
    let mut at: BTreeMap<[u64; 3], usize> = BTreeMap::new();
    for (i, &e) in of.iter().enumerate() {
        let Some(points) = edges.get(e).map(|e| &e.points) else { continue };
        for p in points.first().into_iter().chain(points.last()) {
            // The edges of one tessellation end on its nodes, bit for bit.
            let first = *at.entry(p.map(|v| (v + 0.0).to_bits())).or_insert(i);
            join(&mut parent, first, i);
        }
    }
    let mut out: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, &e) in of.iter().enumerate() {
        out.entry(root(&mut parent, i)).or_default().push(e);
    }
    out.into_values().collect()
}

/// The diagonal of the box round some edges.
fn spread(edges: &[Edge], of: &[usize]) -> f64 {
    let points = || of.iter().filter_map(|&e| edges.get(e)).flat_map(|e| &e.points);
    let side = |k: usize| {
        let (lo, hi) = points().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (p[k].min(lo), p[k].max(hi)));
        if hi > lo { hi - lo } else { 0.0 }
    };
    let [x, y, z] = [side(0), side(1), side(2)];
    (x * x + y * y + z * z).sqrt()
}

/// The holes of face `f`: the loops of its edges narrower than its outline, the widest. A bore's
/// wall has two loops as wide as each other and so no hole.
fn holes(edges: &[Edge], f: u32) -> Vec<Vec<usize>> {
    let of: Vec<usize> =
        (0..edges.len()).filter(|&e| edges.get(e).is_some_and(|e| e.faces.contains(&f) && e.faces.iter().any(|g| *g != f))).collect();
    let all: Vec<(f64, Vec<usize>)> = loops(edges, &of).into_iter().map(|l| (spread(edges, &l), l)).collect();
    let widest = all.iter().fold(0.0, |w: f64, (s, _)| w.max(*s));
    all.into_iter().filter(|(s, _)| *s < widest * (1.0 - EDGE_TOLERANCE)).map(|(_, l)| l).collect()
}

/// The edges round opening `k` (from 0) of `source`.
fn rim(source: &Shape, edges: &[Edge], k: usize, opening: &Opening) -> Result<Vec<usize>> {
    let invalid = |m: String| Error::Invalid(format!("opening {}: {m}", k + 1));
    if let Some(face) = &opening.face {
        let f = source.face_index(face).ok_or_else(|| invalid(format!("body `{}` has no face `{face}`", source.name)))?;
        let mut found = holes(edges, f);
        return match (found.pop(), found.len()) {
            (Some(one), 0) => Ok(one),
            (None, _) => Err(invalid(format!("face `{face}` has no hole: name the edges round the opening"))),
            (Some(_), more) => Err(invalid(format!("face `{face}` has {} holes: name the edges round the one meant", more + 1))),
        };
    }
    let mut out = BTreeSet::new();
    for name in &opening.edges {
        let e = edges.iter().position(|e| e.name == *name).ok_or_else(|| invalid(format!("body `{}` has no edge `{name}`", source.name)))?;
        out.insert(e);
    }
    Ok(out.into_iter().collect())
}

/// Six times the volume each group of faces encloses once every opening of it is closed by a fan,
/// by the group of each face: negative where the normals point into the space.
fn enclosed(mesh: &SurfaceMesh, group: &[usize]) -> Vec<f64> {
    let mut out = vec![0.0; group.len()];
    let origin = mesh.positions.first().copied().unwrap_or_default();
    let at = |i: usize| mesh.positions.get(i).map(|p| [p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]]);
    let six = |a: usize, b: usize, c: usize| match (at(a), at(b), at(c)) {
        (Some(a), Some(b), Some(c)) => a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]),
        _ => 0.0,
    };
    // By group and undirected edge: how often it is walked forwards less backwards.
    let mut sides: BTreeMap<(usize, usize, usize), i64> = BTreeMap::new();
    for (t, &face) in mesh.triangles.iter().zip(&mesh.tri_face) {
        let Some(&g) = group.get(face as usize) else { continue };
        let [a, b, c] = t.map(|i| i as usize);
        if let Some(v) = out.get_mut(g) {
            *v += six(a, b, c);
        }
        for (p, q) in [(a, b), (b, c), (c, a)] {
            *sides.entry((g, p.min(q), p.max(q))).or_default() += if p < q { 1 } else { -1 };
        }
    }
    let open: Vec<(usize, usize, usize)> =
        sides.into_iter().filter(|(_, n)| *n != 0).map(|((g, p, q), n)| if n > 0 { (g, p, q) } else { (g, q, p) }).collect();
    let mut parent: Vec<usize> = (0..mesh.positions.len()).collect();
    for &(_, p, q) in &open {
        join(&mut parent, p, q);
    }
    for (g, p, q) in open {
        // The loop's lowest node is the fan's hub.
        let hub = root(&mut parent, p);
        if let Some(v) = out.get_mut(g) {
            *v += six(q, p, hub);
        }
    }
    out
}

/// Which group of `source`'s faces bounds the space `m` asks for, with the group of each face.
fn inside(source: &Shape, mesh: &SurfaceMesh, edges: &[Edge], rims: &[Vec<usize>], m: &Interior) -> Result<(usize, Vec<usize>)> {
    let cut: BTreeSet<usize> = rims.iter().flatten().copied().collect();
    if cut.len() < rims.iter().map(Vec::len).sum::<usize>() {
        return Err(Error::Invalid("two openings share an edge".into()));
    }
    let mut parent: Vec<usize> = (0..source.faces.len()).collect();
    for (_, e) in edges.iter().enumerate().filter(|(i, _)| !cut.contains(i)) {
        for w in e.faces.windows(2) {
            join(&mut parent, w[0] as usize, w[1] as usize);
        }
    }
    let group: Vec<usize> = (0..parent.len()).map(|f| root(&mut parent, f)).collect();
    let volumes = enclosed(mesh, &group);
    let hollow = |g: &usize| volumes.get(*g).is_some_and(|v| *v < 0.0);
    let mut spaces: BTreeSet<usize> = group.iter().copied().filter(hollow).collect();
    for (k, rim) in rims.iter().enumerate() {
        let sides: BTreeSet<usize> =
            rim.iter().filter_map(|&e| edges.get(e)).flat_map(|e| &e.faces).filter_map(|f| group.get(*f as usize)).copied().collect();
        if sides.len() < 2 {
            // Closed there, the space still opens on the outside: name the holes not listed.
            let missed: Vec<String> = (0..source.faces.len())
                .filter_map(|f| u32::try_from(f).ok())
                .filter(|&f| holes(edges, f).iter().any(|hole| hole.iter().all(|e| !cut.contains(e))))
                .map(|f| format!("`{}`", source.face_label(f)))
                .take(NAMED)
                .collect();
            let hint = if missed.is_empty() { String::new() } else { format!(" (faces with a hole not listed: {})", missed.join(", ")) };
            return Err(Error::Invalid(format!(
                "the openings do not close the space: the faces on both sides of opening {} still join, round the rest of its loop or through an opening not listed{hint}",
                k + 1
            )));
        }
        let here: BTreeSet<usize> = sides.into_iter().filter(hollow).collect();
        if here.is_empty() {
            return Err(Error::Invalid(format!("opening {} bounds no space inside `{}`", k + 1, source.name)));
        }
        spaces.retain(|g| here.contains(g));
        if spaces.is_empty() {
            return Err(Error::Invalid(format!("opening {} is not of the same space as those before it: make an interior of each", k + 1)));
        }
    }
    if let Some(wall) = &m.wall {
        let f = source.face_index(wall).ok_or_else(|| Error::Invalid(format!("body `{}` has no face `{wall}`", source.name)))?;
        let own = group.get(f as usize).copied().filter(|g| spaces.contains(g));
        return own.map(|g| (g, group)).ok_or_else(|| Error::Invalid(format!("face `{wall}` is not on a wall of a space the openings close")));
    }
    let mut each = spaces.iter();
    match (each.next(), each.next()) {
        (Some(&one), None) => Ok((one, group)),
        (None, _) if rims.is_empty() => {
            Err(Error::Invalid(format!("`{}` has no closed void: name the openings of the space inside it", source.name)))
        }
        (None, _) => Err(Error::Invalid(format!("the openings bound no space inside `{}`", source.name))),
        (Some(_), Some(_)) => {
            let faces: Vec<String> = spaces
                .iter()
                .take(NAMED)
                .filter_map(|g| group.iter().position(|x| x == g))
                .filter_map(|f| u32::try_from(f).ok())
                .map(|f| format!("`{}`", source.face_label(f)))
                .collect();
            Err(Error::Invalid(format!("there are {} such spaces; `wall` picks one by a face of it: {}", spaces.len(), faces.join(", "))))
        }
    }
}

/// The original face of each face of `made`: the operand it came from and its index there.
fn origins(made: &Body) -> Result<Vec<(usize, usize)>> {
    let lost = || Error::Failed("the kernel did not say where each face of the interior came from".into());
    let found = guard("interior", || {
        let count = made.face_count();
        Ok(made.history().filter(|h| h.faces.len() == count).map(|h| {
            h.faces
                .iter()
                .map(|f| match f.origins.first() {
                    Some(FaceOrigin::Face { operand, face }) => Some((*operand, *face)),
                    _ => None,
                })
                .collect::<Option<Vec<_>>>()
        }))
    })?;
    found.flatten().ok_or_else(lost)
}

/// The face closing opening `k` (from 0), flat, on the edges `rim` of `source`.
fn cap(source: &Shape, edges: &[Edge], rim: &[usize], k: usize) -> Result<Body> {
    // A point of each edge: a node on it, or the middle of a straight one.
    let points: Vec<_> = rim
        .iter()
        .filter_map(|&e| edges.get(e))
        .filter_map(|e| if e.points.len() > 2 { e.points.get(e.points.len() / 2).copied() } else { e.point_at(0.5) })
        .map(vec3)
        .collect();
    let body = guard("interior", || solidcraft_kernel::patch_edges(&source.body, &points))
        .map_err(|e| Error::Invalid(format!("opening {}: no face closes its edges ({e})", k + 1)))?;
    let shape = Shape { name: String::new(), body, faces: Vec::new(), face_map: Vec::new(), cuts: Vec::new(), color: None };
    match shape.brep_face_surfaces()?.as_slice() {
        [Some(FaceSurface::Plane { .. })] => Ok(shape.body),
        _ => Err(Error::Unsupported(format!("opening {} is not flat; only a flat opening can be closed so far", k + 1))),
    }
}

/// The space `m` asks for inside `source`, as the body `name`.
fn build(source: &Shape, m: &Interior, name: String) -> Result<(Shape, InteriorReport)> {
    let (mesh_body, surface) = guard("interior", || Ok((source.body.is_mesh(), source.body.is_surface())))?;
    if mesh_body || surface {
        return Err(Error::Invalid(format!("`{}` is not a solid with faces of its own, so it encloses no space", source.name)));
    }
    let mesh = source.tessellate((source.size()? * EDGE_TOLERANCE).max(1e-4))?;
    let edges = source.edges_of(&mesh);
    let rims: Vec<Vec<usize>> = m.openings.iter().enumerate().map(|(k, o)| rim(source, &edges, k, o)).collect::<Result<_>>()?;
    let (space, group) = inside(source, &mesh, &edges, &rims, m)?;
    let outside: Vec<usize> = group.iter().enumerate().filter(|(_, g)| **g != space).map(|(f, _)| f).collect();
    let mut parts = Vec::with_capacity(rims.len() + 1);
    // A space of which the solid has every face has no solid round it.
    parts.push(guard("interior", || solidcraft_kernel::remove_faces(&source.body, &outside))?);
    for (k, rim) in rims.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        parts.push(cap(source, &edges, rim, k)?);
    }
    let walls = parts.first().map(origins).transpose()?.unwrap_or_default();
    let (body, closed) = guard("interior", || {
        // A tolerance of 0: the bodies' own working tolerance.
        let body = solidcraft_kernel::stitch(&parts.iter().collect::<Vec<_>>(), 0.0)?;
        let closed = !body.is_surface();
        Ok((body, closed))
    })?;
    if !closed {
        return Err(Error::Failed("the walls and the faces over the openings do not close up to a solid".into()));
    }
    let mut report =
        InteriorReport { name: m.name.clone(), body: name.clone(), source: source.name.clone(), walls: Vec::new(), openings: Vec::new() };
    let mut used: BTreeMap<String, usize> = BTreeMap::new();
    let mut faces = Vec::new();
    for (operand, face) in origins(&body)? {
        let (base, exact) = match operand {
            0 => {
                let f = walls.get(face).map(|(_, f)| *f).ok_or_else(|| Error::Failed("a wall of the interior is not a face of the body".into()))?;
                (u32::try_from(f).map(|f| source.face_label(f)).unwrap_or_default(), source.faces.get(f).is_some_and(|f| f.exact))
            }
            k => (opening_name(k - 1), true),
        };
        let n = used.entry(base.clone()).or_default();
        // A face the sewing split has its pieces numbered.
        let label = if *n == 0 { base } else { format!("{base}#{n}") };
        *n += 1;
        if operand == 0 {
            report.walls.push(label.clone())
        } else {
            report.openings.push(label.clone())
        }
        faces.push(Face { name: label, exact, members: Vec::new(), kept_surface: None });
    }
    report.openings.sort_by_key(|n| n.rsplit(':').next().and_then(|k| k.parse::<usize>().ok()));
    Ok((Shape { name, body, faces, face_map: Vec::new(), cuts: Vec::new(), color: None }, report))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sample::{self, Plate};
    use crate::{Cut, open_design};

    fn plate(halves: bool) -> Design {
        open_design(&sample::plate_design(&Plate { hole_halves: halves, ..Plate::default() }).unwrap()).unwrap()
    }

    /// The faces of the plate with a hole in them.
    fn rims(d: &Design) -> Vec<Opening> {
        let body = &d.bodies[0];
        let edges = body.edges().unwrap();
        (0..body.faces().len())
            .filter(|&f| !holes(&edges, f as u32).is_empty())
            .map(|f| Opening { face: Some(body.faces()[f].name.clone()), ..Opening::default() })
            .collect()
    }

    fn air(d: &Design, openings: Vec<Opening>) -> Interior {
        Interior { name: "Air".into(), body: d.bodies[0].name.clone(), openings, wall: None }
    }

    /// The space in a plate's 10 mm hole, 10 mm deep, is that cylinder, exactly: its wall keeps its
    /// name, its two ends are named after the openings, and a partition cuts it like any body.
    #[test]
    fn the_space_in_a_hole_is_its_cylinder() {
        for halves in [false, true] {
            let d = plate(halves);
            let openings = rims(&d);
            assert_eq!(openings.len(), 2, "{openings:?}");
            let want = air(&d, openings);
            let hollow = d.bodies[0].measure().unwrap().volume;
            let d = d.with_interiors(std::slice::from_ref(&want)).unwrap();
            assert!(d.errors.is_empty(), "{:?}", d.errors);
            let name = format!("{}/Air", want.body);
            let body = d.body(&name).unwrap();
            let (m, volume) = (body.measure().unwrap(), std::f64::consts::PI * 250.0);
            assert!((m.volume - volume).abs() < 1e-6 * volume, "{}", m.volume);
            assert!((hollow + m.volume - 40.0 * 30.0 * 10.0).abs() < 1e-6 * hollow);
            let r = &d.interiors()[0];
            assert_eq!(r.openings, ["opening:1", "opening:2"]);
            assert_eq!(r.walls.len(), if halves { 2 } else { 1 });
            assert!(r.walls.iter().all(|w| d.body(&want.body).unwrap().face_index(w).is_some()), "{:?}", r.walls);
            assert_eq!(body.faces().len(), r.walls.len() + 2);
            // The openings by the edges round them, asked again: the one body, not a second.
            let edges = d.body(&want.body).unwrap().edges().unwrap();
            let by_edges = rims(&d)
                .iter()
                .map(|o| {
                    let f = d.body(&want.body).unwrap().face_index(o.face.as_deref().unwrap()).unwrap();
                    Opening { edges: holes(&edges, f)[0].iter().map(|&e| edges[e].name.clone()).collect(), face: None }
                })
                .collect();
            let again = d.with_interiors(&[Interior { openings: by_edges, ..want.clone() }]).unwrap();
            assert_eq!((again.bodies.len(), again.errors.len(), again.interiors().len()), (2, 0, 1), "{:?}", again.errors);
            let cut = Cut { name: "Mid".into(), point: [0.0, 0.0, 5.0], normal: [0.0, 0.0, 1.0], bodies: vec![name.clone()] };
            let halved = again.partitioned(&[cut]).unwrap();
            assert!(halved.errors.is_empty(), "{:?}", halved.errors);
            let cells: Vec<_> = halved.bodies.iter().filter(|b| halved.source_of(&b.name) == Some(name.as_str())).collect();
            assert_eq!(cells.len(), 2);
            assert!(cells.iter().all(|c| (c.measure().unwrap().volume - volume / 2.0).abs() < 1e-6 * volume));
            // Without interiors the design is as opened.
            assert_eq!(halved.with_interiors(&[]).unwrap().bodies.len(), 1);
        }
    }

    /// A box closed all round has its void as its interior, without an opening.
    #[test]
    fn a_closed_void_needs_no_opening() {
        let outer = crate::block([0.0; 3], [40.0, 30.0, 20.0]).unwrap();
        let inner = crate::block([5.0; 3], [35.0, 25.0, 15.0]).unwrap();
        let mut hollow = outer.clone();
        hollow.body = guard("test", || solidcraft_kernel::boolean(&outer.body, &inner.body, solidcraft_kernel::BoolOp::Cut)).unwrap().unwrap();
        let count = hollow.body.face_count();
        hollow.faces = (0..count).map(|i| Face { name: format!("box:{i}"), exact: true, members: Vec::new(), kept_surface: None }).collect();
        hollow.name = "Case".into();
        let mut d = plate(false);
        d.bodies = vec![hollow];
        d.source = std::sync::Arc::new(d.bodies.clone());
        d.opened = std::sync::Arc::clone(&d.source);
        let want = air(&d, Vec::new());
        let d = d.with_interiors(&[want]).unwrap();
        assert!(d.errors.is_empty(), "{:?}", d.errors);
        let m = d.body("Case/Air").unwrap().measure().unwrap();
        assert!((m.volume - 6000.0).abs() < 1e-6 && m.faces == 6, "{m:?}");
        assert!(d.interiors()[0].openings.is_empty());
    }

    #[test]
    fn what_closes_no_space_is_refused_and_changes_nothing() {
        let d = plate(false);
        let both = rims(&d);
        let side = d.bodies[0].faces().iter().map(|f| f.name.clone()).find(|n| both.iter().all(|o| o.face.as_ref() != Some(n))).unwrap();
        let edge = d.bodies[0].edges().unwrap().iter().find(|e| e.points.first() != e.points.last()).unwrap().name.clone();
        let face = |f: &str| Opening { face: Some(f.into()), ..Opening::default() };
        for (openings, wall, says) in [
            (vec![], None, "no closed void"),
            (vec![both[0].clone()], None, "do not close the space"),
            (vec![both[0].clone(), both[0].clone()], None, "share an edge"),
            (vec![face("nothing")], None, "no face `nothing`"),
            (vec![face(&side)], None, "opening 1"),
            (vec![Opening { edges: vec!["nothing".into()], face: None }], None, "no edge `nothing`"),
            (vec![Opening { edges: vec![edge], face: None }], None, "do not close the space"),
            (both.clone(), Some("nothing".to_string()), "no face `nothing`"),
            (both.clone(), both[0].face.clone(), "not on a wall"),
        ] {
            let made = d.clone().with_interiors(&[Interior { wall, ..air(&d, openings.clone()) }]).unwrap();
            assert_eq!(made.bodies.len(), 1);
            assert!(made.errors.len() == 1 && made.errors[0].message.contains(says), "{openings:?}: {:?}", made.errors);
        }
    }
}
