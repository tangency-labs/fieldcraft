//! Topological cleanup of quadrilateral shell meshes (#1404, step 7 of #1353): fewer irregular
//! vertices, by local operations each kept only when it does not lower the worst quality around it.
//!
//! **The operation.** A small cavity of quadrilaterals inside one face (a disk) is emptied and
//! filled again with another quadrilateral pattern on the same boundary vertices: the disk
//! quadrangulation of Reberol, Georgiadis and Remacle (*Quasi-structured quadrilateral meshing in
//! Gmsh: a robust pipeline for complex CAD models*, arXiv 2103.04652, 2021, §6; the paper only).
//! The patterns are all the quadrangulations of a polygon of up to [`MAX_SIDES`] sides with up to
//! [`MAX_INNER`] vertices inside ([`patterns`]), so the classic operations are cases of it
//! (Canann, Muthukrishnan and Phillips, *Topological improvement procedures for quadrilateral
//! finite element meshes*, Eng. Comput. 14(2):168–177, 1998; Kinney, *CleanUp: improving
//! quadrilateral finite element meshes*, Proc. 6th IMR, 1997; Daniels, Silva and Cohen, *Localized
//! quadrilateral coarsening*, CGF 28(5):1437–1444, 2009):
//!
//! - two quadrilaterals across an edge, refilled with another diagonal: the diagonal swap;
//! - the quadrilaterals around one vertex: the doublet's collapse (two of them), and the vertex
//!   split and removal;
//! - those around two vertices joined by an edge or across one quadrilateral: the merge of two
//!   valence-3 vertices.
//!
//! **What is kept.** With `d` a vertex's elements in the face less its ideal number (four inside
//! a face; on its boundary the face's angle there over 90°, rounded, one at least), a pattern is
//! tried only when it lowers Σ d² over the cavity, makes no more vertices inside the face irregular
//! (one of valence 6 is not opened into two of valence 5), and leaves none there with fewer than
//! three elements. New vertices start at the cavity's middle and are smoothed on the face with
//! the cavity's boundary vertices that are inside it. The result is kept when every corner around
//! turns left about the face normal there, exactly, and the smallest corner scaled Jacobian of all
//! the quadrilaterals touched is no lower than before. Else everything goes back.
//!
//! Vertices on curves and free edges, and those of triangles, never move or go; edges on them stay.
//!
//! **Bounds.** Σ d² is a whole number that falls with every operation, so the passes end; they are
//! capped at [`MAX_PASSES`] too, and [`CleanupReport::stopped`] says when the cap came first.
//! Vertices are visited in their order and patterns ranked with their index last, so the mesh is
//! the same on every run.

use std::collections::{BTreeMap, BTreeSet};

use super::{ShellMesh, index};
use crate::predicates::{Sign, corner_turn_sign};
use crate::tet::geometry::Tessellation;
use crate::vec3::{add, angle_deg, cross, dist, dot, norm, scale, sub, unit};
use crate::{Error, Result};

type P = [f64; 3];

/// Most passes over the vertices.
const MAX_PASSES: usize = 8;
/// Most sides of a cavity: those of the star of a valence-6 vertex.
const MAX_SIDES: usize = 12;
/// Most vertices a pattern has inside.
const MAX_INNER: usize = 2;
/// The patterns tried at one vertex, best first.
const MAX_TRIALS: usize = 6;
/// Sweeps that spread a pattern's new vertices, before any is checked.
const SPREAD_SWEEPS: usize = 16;
/// Sweeps of guarded moves of one trial, and the halvings of a move's search step.
const SMOOTH_SWEEPS: usize = 8;
const STEP_HALVINGS: usize = 6;
/// The first step of a move's compass search, of the distance to the farthest neighbour. Any
/// positive start serves (Kolda, Lewis and Torczon, *Optimization by direct search*, SIAM Review
/// 45(3):385–482, 2003, §3). With one move at most before each halving, a quarter keeps the whole
/// search, ¼ (1 + ½ + ¼ + …), within half that distance: nearer to its start than to that neighbour.
const SEARCH_START: f64 = 0.25;

/// What [`clean`] did.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct CleanupReport {
    /// Cavities refilled.
    pub operations: usize,
    pub passes: usize,
    /// Vertices inside a face without exactly four quadrilaterals around them and nothing else.
    pub irregular_before: usize,
    pub irregular_after: usize,
    /// The smallest corner scaled Jacobian about the face normal, before and after: no lower when
    /// every corner was valid before. None when a corner has no face normal.
    pub worst_before: Option<f64>,
    pub worst_after: Option<f64>,
    /// The pass cap was reached while the last pass still changed the mesh.
    pub stopped: bool,
}

/// One way to fill a polygon: its corners are numbered from 0 counterclockwise, the vertices
/// inside after them.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Pattern {
    quads: Vec<[u8; 4]>,
    /// Quadrilaterals at each corner, then at each vertex inside.
    degree: Vec<u8>,
}

/// Every quadrangulation of a polygon of `sides` corners with exactly `inner` vertices inside,
/// each of those in three quadrilaterals or more, in a fixed order. Each is made once: the
/// quadrilateral on a polygon's first side is one of a few (its other two corners corners of the
/// polygon or new), and what it leaves are smaller polygons.
fn patterns(sides: usize, inner: usize) -> Vec<Pattern> {
    let mut found = Vec::new();
    if sides >= 4 && sides.is_multiple_of(2) && sides <= MAX_SIDES && inner <= MAX_INNER {
        let polygon: Vec<u8> = (0..sides as u8).collect();
        fill(vec![(polygon, inner)], sides as u8, &mut Vec::new(), &mut found);
    }
    let count = sides + inner;
    found
        .into_iter()
        .filter_map(|quads| {
            let mut degree = vec![0u8; count];
            for &v in quads.iter().flatten() {
                *degree.get_mut(v as usize)? += 1;
            }
            degree.iter().skip(sides).all(|&d| d >= 3).then_some(Pattern { quads, degree })
        })
        .collect()
}

/// Fill the polygons `open` (each with the number of vertices to put inside it), numbering new
/// vertices from `next`; every completed set of quadrilaterals goes to `found`.
fn fill(mut open: Vec<(Vec<u8>, usize)>, next: u8, quads: &mut Vec<[u8; 4]>, found: &mut Vec<Vec<[u8; 4]>>) {
    let Some((p, inner)) = open.pop() else {
        found.push(quads.clone());
        return;
    };
    let n = p.len();
    if n < 4 {
        // A polygon of two corners is an edge: nothing goes inside.
        if inner == 0 {
            fill(open, next, quads, found);
        }
        return;
    }
    let (a, b) = (p[0], p[1]);
    // The corners from the i-th to the j-th, the first again after the last.
    let run = |i: usize, j: usize| -> Vec<u8> { (i..=j).map(|k| p[k % n]).collect() };
    let mut go = |quad: [u8; 4], rest: Vec<(Vec<u8>, usize)>, next: u8| {
        let mut open = open.clone();
        open.extend(rest);
        quads.push(quad);
        fill(open, next, quads, found);
        quads.pop();
    };
    // The third and the fourth corner both corners of the polygon.
    for i in (2..n - 1).step_by(2) {
        for j in (i + 1..n).step_by(2) {
            for x in 0..=inner {
                for y in 0..=inner - x {
                    let rest = vec![(run(1, i), x), (run(i, j), y), (run(j, n), inner - x - y)];
                    go([a, b, p[i], p[j]], rest, next);
                }
            }
        }
    }
    if inner >= 1 {
        // The third new, the fourth a corner.
        for j in (3..n).step_by(2) {
            for x in 0..inner {
                let mut beside = run(1, j);
                beside.push(next);
                go([a, b, next, p[j]], vec![(beside, x), (run(j, n), inner - 1 - x)], next + 1);
            }
        }
        // The third a corner, the fourth new.
        for i in (2..n - 1).step_by(2) {
            for x in 0..inner {
                let mut beside = run(i, n);
                beside.push(next);
                go([a, b, p[i], next], vec![(run(1, i), x), (beside, inner - 1 - x)], next + 1);
            }
        }
    }
    if inner >= 2 {
        // Both new.
        let mut around = run(1, n);
        around.extend([next + 1, next]);
        go([a, b, next, next + 1], vec![(around, inner - 2)], next + 2);
    }
}

/// A cavity: its quadrilaterals, their face, its boundary counterclockwise and the vertices
/// inside.
struct Cavity {
    quads: BTreeSet<u32>,
    face: u32,
    ring: Vec<u32>,
    inner: Vec<u32>,
}

/// The quality of some quadrilaterals: whether every corner turns left, and then their smallest
/// corner scaled Jacobian, else their smallest corner area.
type Score = (bool, f64);

fn better(a: Score, b: Score) -> bool {
    (a.0 && !b.0) || (a.0 == b.0 && a.1 > b.1)
}

/// The elements around a cavity's vertices.
struct Balance {
    /// Per boundary vertex, its elements outside the cavity less its ideal number.
    base: Vec<i64>,
    /// Per boundary vertex, whether its count decides if it is irregular: it is inside a face and
    /// has no triangle.
    counted: Vec<bool>,
    /// Σ d² over the cavity.
    squares: i64,
    /// Its irregular vertices whose count decides it.
    irregular: usize,
}

/// The mesh while it is cleaned.
struct Cleaner<'a> {
    target: &'a Tessellation,
    points: Vec<P>,
    quads: Vec<[u32; 4]>,
    face: Vec<u32>,
    alive: Vec<bool>,
    /// The live quadrilaterals around each vertex, ascending.
    around: Vec<Vec<u32>>,
    /// The triangles at a vertex, by face, and their edges (low, high).
    tri_at: BTreeMap<(u32, u32), usize>,
    tri_edges: BTreeSet<(u32, u32)>,
    has_tri: Vec<bool>,
    /// The vertices inside a face: every edge at them joins two elements of one face.
    inside: Vec<bool>,
    /// Edges that are not inside one face.
    locked: BTreeSet<(u32, u32)>,
    /// The ideal number of elements at a boundary vertex, by face.
    ideal: BTreeMap<(u32, u32), i64>,
    /// Elements left before the cap.
    room: usize,
    patterns: BTreeMap<(usize, usize), Vec<Pattern>>,
}

fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// Clean the quadrilaterals of `mesh` (its points on the faces of `target`, first order), with at
/// most `max_elements` elements ([module docs](self)). The report's angles are measured again
/// when something changed.
pub(super) fn clean(mut mesh: ShellMesh, target: &Tessellation, max_elements: usize) -> Result<ShellMesh> {
    fieldcraft_model::progress::stage("shell: cleanup", None, "");
    let mut c = Cleaner::new(&mesh, target, max_elements)?;
    let mut report = CleanupReport { irregular_before: c.irregular(), worst_before: c.worst(), ..CleanupReport::default() };
    for _ in 0..MAX_PASSES {
        let made = c.pass()?;
        report.passes += 1;
        report.operations += made;
        report.stopped = made > 0;
        if made == 0 {
            break;
        }
    }
    report.irregular_after = c.irregular();
    report.worst_after = c.worst();
    mesh.report.cleanup = Some(report);
    if report.operations == 0 {
        return Ok(mesh);
    }

    // The curves of the quadrilaterals' edges, by edge and face: a cavity keeps its boundary, so
    // each is still an edge of the face.
    let before = index(mesh.quads.len())?;
    let mut curve_of: BTreeMap<((u32, u32), u32), u32> = BTreeMap::new();
    let mut curve_edges: Vec<(u32, u8, u32)> = Vec::with_capacity(mesh.curve_edges.len());
    let after = index(c.alive.iter().filter(|a| **a).count())?;
    for &(e, k, curve) in &mesh.curve_edges {
        match (mesh.quads.get(e as usize), mesh.quad_face.get(e as usize)) {
            (Some(q), Some(&f)) => {
                let i = usize::from(k).saturating_sub(1);
                curve_of.insert((key(q[i % 4], q[(i + 1) % 4]), f), curve);
            }
            // A triangle, numbered after the quadrilaterals.
            _ => curve_edges.push((e.saturating_sub(before).saturating_add(after), k, curve)),
        }
    }
    let (mut quads, mut quad_face) = (Vec::with_capacity(after as usize), Vec::with_capacity(after as usize));
    for ((q, &f), _) in c.quads.iter().zip(&c.face).zip(&c.alive).filter(|(_, a)| **a) {
        let id = index(quads.len())?;
        for k in 0..4u8 {
            let i = usize::from(k);
            if let Some(&curve) = curve_of.get(&(key(q[i], q[(i + 1) % 4]), f)) {
                curve_edges.push((id, k + 1, curve));
            }
        }
        quads.push(*q);
        quad_face.push(f);
    }
    curve_edges.sort_unstable();
    mesh.points = super::quad::used_points(c.points, &mut quads, &mut mesh.triangles)?;
    (mesh.quads, mesh.quad_face, mesh.curve_edges) = (quads, quad_face, curve_edges);

    let at = |v: u32| mesh.points.get(v as usize).copied().unwrap_or([0.0; 3]);
    let (mut lo, mut hi, mut poor) = (360.0f64, 0.0f64, 0usize);
    let mut take = |angles: &[f64]| {
        let least = angles.iter().copied().fold(f64::INFINITY, f64::min);
        lo = lo.min(least);
        hi = angles.iter().copied().fold(hi, f64::max);
        poor += usize::from(least < super::POOR_ANGLE);
    };
    for q in &mesh.quads {
        take(&crate::quality::shape::quad_corner_angles(q.map(at)));
    }
    for t in &mesh.triangles {
        take(&triangle_angles(t.map(at)));
    }
    (mesh.report.min_angle, mesh.report.max_angle, mesh.report.poor) = (lo, hi, poor);
    fieldcraft_model::progress::check()?;
    Ok(mesh)
}

fn triangle_angles(p: [P; 3]) -> [f64; 3] {
    [0, 1, 2].map(|k| angle_deg(sub(p[(k + 1) % 3], p[k]), sub(p[(k + 2) % 3], p[k])))
}

impl<'a> Cleaner<'a> {
    fn new(mesh: &ShellMesh, target: &'a Tessellation, max_elements: usize) -> Result<Cleaner<'a>> {
        let n = mesh.points.len();
        let at = |v: u32| mesh.points.get(v as usize).copied().ok_or_else(|| Error::Failed(format!("a shell element refers to node {v} of {n}")));
        let mut around: Vec<Vec<u32>> = vec![Vec::new(); n];
        let mut has_tri = vec![false; n];
        let (mut tri_at, mut tri_edges) = (BTreeMap::new(), BTreeSet::new());
        let mut angle: BTreeMap<(u32, u32), f64> = BTreeMap::new();
        // Every element edge with its face.
        let mut edges: Vec<(u32, u32, u32)> = Vec::with_capacity(4 * mesh.quads.len() + 3 * mesh.triangles.len());
        for (e, (q, &f)) in mesh.quads.iter().zip(&mesh.quad_face).enumerate() {
            let p = [at(q[0])?, at(q[1])?, at(q[2])?, at(q[3])?];
            let angles = crate::quality::shape::quad_corner_angles(p);
            for (k, &v) in q.iter().enumerate() {
                if let Some(a) = around.get_mut(v as usize) {
                    a.push(index(e)?);
                }
                *angle.entry((v, f)).or_insert(0.0) += angles[k];
                let (a, b) = key(v, q[(k + 1) % 4]);
                edges.push((a, b, f));
            }
        }
        for (t, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let angles = triangle_angles([at(t[0])?, at(t[1])?, at(t[2])?]);
            for (k, &v) in t.iter().enumerate() {
                if let Some(x) = has_tri.get_mut(v as usize) {
                    *x = true;
                }
                *tri_at.entry((v, f)).or_insert(0usize) += 1;
                *angle.entry((v, f)).or_insert(0.0) += angles[k];
                let (a, b) = key(v, t[(k + 1) % 3]);
                tri_edges.insert((a, b));
                edges.push((a, b, f));
            }
        }
        // Locked: an edge on a curve, or without exactly two elements of one face.
        let mut locked: BTreeSet<(u32, u32)> = BTreeSet::new();
        for &(e, k, _) in &mesh.curve_edges {
            let k = usize::from(k).saturating_sub(1);
            if let Some(q) = mesh.quads.get(e as usize) {
                locked.insert(key(q[k % 4], q[(k + 1) % 4]));
            } else if let Some(t) = (e as usize).checked_sub(mesh.quads.len()).and_then(|t| mesh.triangles.get(t)) {
                locked.insert(key(t[k % 3], t[(k + 1) % 3]));
            }
        }
        edges.sort_unstable();
        for run in edges.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)) {
            if let Some(first) = run.first()
                && (run.len() != 2 || run.iter().any(|e| e.2 != first.2))
            {
                locked.insert((first.0, first.1));
            }
        }
        let mut inside = vec![true; n];
        for v in locked.iter().flat_map(|&(a, b)| [a, b]) {
            if let Some(x) = inside.get_mut(v as usize) {
                *x = false;
            }
        }
        let ideal = angle
            .into_iter()
            .filter(|((v, _), _)| inside.get(*v as usize) == Some(&false))
            .map(|(k, a)| (k, ((a / 90.0).round() as i64).max(1)))
            .collect();
        Ok(Cleaner {
            target,
            points: mesh.points.clone(),
            quads: mesh.quads.clone(),
            face: mesh.quad_face.clone(),
            alive: vec![true; mesh.quads.len()],
            around,
            tri_at,
            tri_edges,
            has_tri,
            inside,
            locked,
            ideal,
            room: max_elements.saturating_sub(mesh.quads.len() + mesh.triangles.len()),
            patterns: BTreeMap::new(),
        })
    }

    fn pt(&self, v: u32) -> P {
        self.points.get(v as usize).copied().unwrap_or([0.0; 3])
    }

    fn put(&mut self, v: u32, p: P) {
        if let Some(x) = self.points.get_mut(v as usize) {
            *x = p;
        }
    }

    fn is_inside(&self, v: u32) -> bool {
        self.inside.get(v as usize) == Some(&true)
    }

    /// Whether `v` may move or go: inside a face, and no triangle's.
    fn is_free(&self, v: u32) -> bool {
        self.is_inside(v) && self.has_tri.get(v as usize) == Some(&false)
    }

    fn quads_at(&self, v: u32) -> &[u32] {
        self.around.get(v as usize).map_or(&[], Vec::as_slice)
    }

    fn quad(&self, e: u32) -> [u32; 4] {
        self.quads.get(e as usize).copied().unwrap_or([0; 4])
    }

    fn face_of(&self, e: u32) -> u32 {
        self.face.get(e as usize).copied().unwrap_or(u32::MAX)
    }

    /// The elements of face `f` at `v`.
    fn count(&self, v: u32, f: u32) -> i64 {
        let quads = self.quads_at(v).iter().filter(|&&e| self.face_of(e) == f).count();
        (quads + self.tri_at.get(&(v, f)).copied().unwrap_or(0)) as i64
    }

    fn ideal_at(&self, v: u32, f: u32) -> i64 {
        if self.is_inside(v) { 4 } else { self.ideal.get(&(v, f)).copied().unwrap_or(1) }
    }

    /// The vertices inside a face that are not regular, as [`super::shell_quality`] counts them.
    fn irregular(&self) -> usize {
        (0..self.points.len() as u32)
            .filter(|&v| {
                let (quads, tri) = (self.quads_at(v).len(), self.has_tri.get(v as usize) == Some(&true));
                self.is_inside(v) && (quads > 0 || tri) && (quads != 4 || tri)
            })
            .count()
    }

    /// One pass over the vertices: the number of cavities refilled.
    fn pass(&mut self) -> Result<usize> {
        let mut made = 0;
        for v in 0..index(self.points.len())? {
            if (v as usize).is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            let faces: BTreeSet<u32> = self.quads_at(v).iter().map(|&e| self.face_of(e)).collect();
            if faces.iter().all(|&f| self.count(v, f) == self.ideal_at(v, f)) {
                continue;
            }
            // A cancel between costly vertices stops the mesh too.
            fieldcraft_model::progress::check()?;
            made += usize::from(self.refill(v)?);
        }
        Ok(made)
    }

    /// The cavities to try at an irregular vertex, smallest first: the pairs across its edges,
    /// the quadrilaterals around it, and those around it and a neighbour (across an edge or a
    /// quadrilateral).
    fn cavities(&self, v: u32) -> Vec<BTreeSet<u32>> {
        let own: BTreeSet<u32> = self.quads_at(v).iter().copied().collect();
        // Along each edge from v, and across each quadrilateral.
        let (mut beside, mut near): (BTreeSet<u32>, BTreeSet<u32>) = (BTreeSet::new(), BTreeSet::new());
        for &e in &own {
            let q = self.quad(e);
            if let Some(k) = q.iter().position(|&w| w == v) {
                beside.extend([q[(k + 1) % 4], q[(k + 3) % 4]]);
                near.insert(q[(k + 2) % 4]);
            }
        }
        near.extend(&beside);
        let mut out: Vec<BTreeSet<u32>> = beside
            .iter()
            .map(|&w| self.quads_at(w).iter().copied().filter(|e| own.contains(e)).collect::<BTreeSet<u32>>())
            .filter(|c| c.len() == 2)
            .collect();
        if self.is_free(v) {
            out.push(own.clone());
            for w in near.into_iter().filter(|&w| self.is_free(w)) {
                out.push(own.iter().chain(self.quads_at(w)).copied().collect());
            }
        }
        out
    }

    /// The cavity `quads` make: in one face, a disk whose edges inside are not locked and whose
    /// vertices inside may go, of at most [`MAX_SIDES`] sides; else none.
    fn cavity(&self, quads: &BTreeSet<u32>) -> Option<Cavity> {
        let face = self.face_of(*quads.first()?);
        // A disk of Q quadrilaterals has 2Q + 2 − 2I sides, I ≤ 2 + 1 for the cavities tried:
        // past this many it has too many whatever I is.
        if quads.len() > MAX_SIDES || quads.iter().any(|&e| self.face_of(e) != face) {
            return None;
        }
        let mut directed: BTreeSet<(u32, u32)> = BTreeSet::new();
        for &e in quads {
            let q = self.quad(e);
            for k in 0..4 {
                // Two elements wound against each other share a directed edge.
                if !directed.insert((q[k], q[(k + 1) % 4])) {
                    return None;
                }
            }
        }
        let mut next: BTreeMap<u32, u32> = BTreeMap::new();
        for &(a, b) in &directed {
            if directed.contains(&(b, a)) {
                if self.locked.contains(&key(a, b)) {
                    return None;
                }
            } else if next.insert(a, b).is_some() {
                return None;
            }
        }
        let start = *next.keys().next()?;
        let mut ring = vec![start];
        let mut v = *next.get(&start)?;
        while v != start {
            if ring.len() >= MAX_SIDES {
                return None;
            }
            ring.push(v);
            v = *next.get(&v)?;
        }
        if ring.len() != next.len() {
            return None;
        }
        let inner: Vec<u32> =
            quads.iter().flat_map(|&e| self.quad(e)).filter(|v| !next.contains_key(v)).collect::<BTreeSet<u32>>().into_iter().collect();
        let disk = 2 * quads.len() + 2 == ring.len() + 2 * inner.len();
        (disk && inner.iter().all(|&v| self.is_free(v))).then(|| Cavity { quads: quads.clone(), face, ring, inner })
    }

    fn balance(&self, c: &Cavity) -> Balance {
        let mut b = Balance { base: Vec::with_capacity(c.ring.len()), counted: Vec::with_capacity(c.ring.len()), squares: 0, irregular: 0 };
        for &v in &c.ring {
            let held = self.quads_at(v).iter().filter(|&e| c.quads.contains(e)).count() as i64;
            let d = self.count(v, c.face) - self.ideal_at(v, c.face);
            let counted = self.is_inside(v) && self.has_tri.get(v as usize) != Some(&true);
            b.squares += d * d;
            b.irregular += usize::from(counted && d != 0);
            b.base.push(d - held);
            b.counted.push(counted);
        }
        for &v in &c.inner {
            let d = self.count(v, c.face) - 4;
            b.squares += d * d;
            b.irregular += usize::from(d != 0);
        }
        b
    }

    /// Fill one of the cavities at `v` with the pattern that lowers Σ d² the most among those that
    /// pass the checks: whether one did.
    fn refill(&mut self, v: u32) -> Result<bool> {
        let cavities: Vec<(Cavity, Balance)> = self
            .cavities(v)
            .iter()
            .filter_map(|quads| self.cavity(quads))
            .map(|c| {
                let balance = self.balance(&c);
                (c, balance)
            })
            .collect();
        // The best patterns: the change of Σ d² (a fall is negative), then the count nearest the
        // old one, then their order.
        let mut ranked: Vec<(i64, usize, usize, usize, usize)> = Vec::new();
        for (at, (c, b)) in cavities.iter().enumerate() {
            let (sides, old) = (c.ring.len(), c.quads.len());
            for inner in 0..=MAX_INNER.min(c.inner.len() + 1) {
                let count = sides / 2 + inner - 1;
                if count.abs_diff(old) > 1 || count > old + self.room {
                    continue;
                }
                for (i, p) in self.patterns.entry((sides, inner)).or_insert_with(|| patterns(sides, inner)).iter().enumerate() {
                    let (mut change, mut irregular) = (-b.squares, 0);
                    for (k, &g) in p.degree.iter().enumerate() {
                        // Those after the boundary's are new, inside the face.
                        let d = b.base.get(k).copied().unwrap_or(-4) + i64::from(g);
                        change += d * d;
                        irregular += usize::from(d != 0 && b.counted.get(k).copied().unwrap_or(true));
                    }
                    if change < 0 && irregular <= b.irregular {
                        ranked.push((change, count.abs_diff(old), at, inner, i));
                    }
                }
            }
        }
        ranked.sort_unstable();
        let mut tried = 0;
        for (_, _, at, inner, i) in ranked {
            if tried == MAX_TRIALS {
                break;
            }
            let Some((c, b)) = cavities.get(at) else { continue };
            let Some(p) = self.patterns.get(&(c.ring.len(), inner)).and_then(|l| l.get(i)).cloned() else { continue };
            if !self.fits(c, &p, &b.base) {
                continue;
            }
            tried += 1;
            if self.attempt(c, &p)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether pattern `p` leaves the mesh simple: no vertex inside a face with fewer than three
    /// elements, and no new edge between two boundary vertices the mesh joins outside.
    fn fits(&self, c: &Cavity, p: &Pattern, base: &[i64]) -> bool {
        let sides = c.ring.len();
        let thin = c
            .ring
            .iter()
            .enumerate()
            .any(|(k, &v)| self.is_inside(v) && 4 + base.get(k).copied().unwrap_or(0) + i64::from(p.degree.get(k).copied().unwrap_or(0)) < 3);
        if thin {
            return false;
        }
        p.quads.iter().all(|q| {
            (0..4).all(|k| {
                let (i, j) = (usize::from(q[k]), usize::from(q[(k + 1) % 4]));
                let (Some(&a), Some(&b)) = (c.ring.get(i), c.ring.get(j)) else { return true };
                let side = (i + 1) % sides == j || (j + 1) % sides == i;
                side || !(self.tri_edges.contains(&key(a, b)) || self.joined_outside(a, b, &c.quads))
            })
        })
    }

    /// Whether a quadrilateral outside `quads` has the edge `a`–`b`.
    fn joined_outside(&self, a: u32, b: u32, quads: &BTreeSet<u32>) -> bool {
        self.quads_at(a).iter().filter(|&e| !quads.contains(e)).any(|&e| {
            let q = self.quad(e);
            (0..4).any(|k| key(q[k], q[(k + 1) % 4]) == key(a, b))
        })
    }

    /// The smallest corner scaled Jacobian of the mesh, each corner about the face normal there;
    /// none without quadrilaterals or when a corner has no normal.
    fn worst(&self) -> Option<f64> {
        let mut least = f64::INFINITY;
        for ((q, &f), _) in self.quads.iter().zip(&self.face).zip(&self.alive).filter(|(_, a)| **a) {
            let p = q.map(|v| self.pt(v));
            for i in 0..4 {
                let n = self.target.face_normal(f, p[i])?;
                let (a, b) = (sub(p[(i + 1) % 4], p[i]), sub(p[(i + 3) % 4], p[i]));
                least = least.min(dot(cross(a, b), n) / (norm(a) * norm(b)).max(f64::MIN_POSITIVE));
            }
        }
        least.is_finite().then_some(least)
    }

    /// The score of quadrilaterals `list` of face `f`, each corner about the face normal there;
    /// none when a corner has no normal.
    fn score<'q>(&self, list: impl Iterator<Item = &'q [u32; 4]>, f: u32) -> Result<Option<Score>> {
        let (mut valid, mut scaled, mut area) = (true, f64::INFINITY, f64::INFINITY);
        for q in list {
            let p = q.map(|v| self.pt(v));
            for i in 0..4 {
                let (prev, cur, next) = (p[(i + 3) % 4], p[i], p[(i + 1) % 4]);
                let Some(n) = self.target.face_normal(f, cur) else { return Ok(None) };
                valid = valid && corner_turn_sign(prev, cur, next, n)? == Sign::Positive;
                let (a, b) = (sub(next, cur), sub(prev, cur));
                let turn = dot(cross(a, b), n);
                area = area.min(turn);
                scaled = scaled.min(turn / (norm(a) * norm(b)).max(f64::MIN_POSITIVE));
            }
        }
        Ok(Some((valid, if valid { scaled } else { area })))
    }

    /// Put pattern `p` in the cavity, smooth it and keep it when nothing around got worse; else
    /// put everything back.
    fn attempt(&mut self, c: &Cavity, p: &Pattern) -> Result<bool> {
        let f = c.face;
        let sides = c.ring.len();
        // The new vertices take the ids of the old ones inside, then new ones.
        let made = p.degree.len().saturating_sub(sides);
        let first_new = self.points.len();
        let mut fresh: Vec<u32> = c.inner.iter().copied().take(made).collect();
        while fresh.len() < made {
            fresh.push(index(first_new + (fresh.len() - c.inner.len().min(made)))?);
        }
        let vertex = |k: u8| -> Option<u32> { c.ring.iter().chain(&fresh).nth(usize::from(k)).copied() };
        let mut filled: Vec<[u32; 4]> = Vec::with_capacity(p.quads.len());
        for q in &p.quads {
            let [Some(x), Some(y), Some(z), Some(w)] = q.map(vertex) else {
                return Err(Error::Failed("a cleanup pattern has a corner its cavity lacks".into()));
            };
            filled.push([x, y, z, w]);
        }
        // What may move, and every quadrilateral a move changes: the pattern's and, outside, those
        // at the boundary's free vertices.
        let ring_free: Vec<u32> = c.ring.iter().copied().filter(|&v| self.is_free(v)).collect();
        let outside: BTreeSet<u32> = ring_free.iter().flat_map(|&v| self.quads_at(v)).copied().filter(|e| !c.quads.contains(e)).collect();
        let outside: Vec<[u32; 4]> = outside.into_iter().map(|e| self.quad(e)).collect();
        let emptied: Vec<[u32; 4]> = c.quads.iter().map(|&e| self.quad(e)).collect();
        let Some(before) = self.score(emptied.iter().chain(&outside), f)? else { return Ok(false) };

        let saved: Vec<(u32, P)> = c.inner.iter().chain(&ring_free).map(|&v| (v, self.pt(v))).collect();
        let kept = self.place(c, &fresh, &ring_free, &filled, &outside, before)?;
        if !kept {
            self.points.truncate(first_new);
            for (v, x) in saved {
                self.put(v, x);
            }
            return Ok(false);
        }

        // Commit: the pattern in the cavity's places, then after the last.
        for (&e, q) in c.quads.iter().zip(&emptied) {
            for &v in q {
                if let Some(l) = self.around.get_mut(v as usize) {
                    l.retain(|x| *x != e);
                }
            }
            if let Some(a) = self.alive.get_mut(e as usize) {
                *a = false;
            }
        }
        let n = self.points.len();
        self.around.resize(n, Vec::new());
        self.inside.resize(n, true);
        self.has_tri.resize(n, false);
        self.room = (self.room + emptied.len()).saturating_sub(filled.len());
        let mut places = c.quads.iter().copied();
        for q in filled {
            let e = match places.next() {
                Some(e) => e,
                None => {
                    self.quads.push(q);
                    self.face.push(f);
                    self.alive.push(false);
                    index(self.quads.len() - 1)?
                }
            };
            if let (Some(slot), Some(a)) = (self.quads.get_mut(e as usize), self.alive.get_mut(e as usize)) {
                (*slot, *a) = (q, true);
            }
            for v in q {
                if let Some(l) = self.around.get_mut(v as usize) {
                    l.push(e);
                    l.sort_unstable();
                }
            }
        }
        Ok(true)
    }

    /// Place the new vertices `fresh` of the pattern `filled` and smooth them with the boundary's
    /// free vertices: whether the quadrilaterals end no worse than `before`. The caller puts the
    /// points back when not.
    fn place(&mut self, c: &Cavity, fresh: &[u32], ring_free: &[u32], filled: &[[u32; 4]], outside: &[[u32; 4]], before: Score) -> Result<bool> {
        let f = c.face;
        let middle = scale(c.ring.iter().fold([0.0; 3], |s, &v| add(s, self.pt(v))), 1.0 / c.ring.len().max(1) as f64);
        let middle = self.target.project_trimmed(f, middle).unwrap_or(middle);
        for &v in fresh {
            if v as usize >= self.points.len() {
                self.points.push(middle);
            } else {
                self.put(v, middle);
            }
        }
        // Each movable vertex with its quadrilaterals and its neighbours along edges.
        let all: Vec<[u32; 4]> = filled.iter().chain(outside).copied().collect();
        let stars: Vec<(u32, Vec<[u32; 4]>, Vec<u32>)> = fresh
            .iter()
            .chain(ring_free)
            .map(|&v| {
                let star: Vec<[u32; 4]> = all.iter().copied().filter(|q| q.contains(&v)).collect();
                let mut nbr: BTreeSet<u32> = BTreeSet::new();
                for q in &star {
                    if let Some(k) = q.iter().position(|&w| w == v) {
                        nbr.extend([q[(k + 1) % 4], q[(k + 3) % 4]]);
                    }
                }
                (v, star, nbr.into_iter().collect())
            })
            .collect();
        let mean = |w: &Self, nbr: &[u32]| -> P {
            let m = scale(nbr.iter().fold([0.0; 3], |s, &u| add(s, w.pt(u))), 1.0 / nbr.len().max(1) as f64);
            w.target.project_trimmed(f, m).unwrap_or(m)
        };
        for _ in 0..SPREAD_SWEEPS {
            for (v, _, nbr) in stars.iter().take(fresh.len()) {
                let p = mean(self, nbr);
                self.put(*v, p);
            }
        }
        for sweep in 0..=SMOOTH_SWEEPS {
            let Some(now) = self.score(all.iter(), f)? else { return Ok(false) };
            if now.0 && !better(before, now) {
                return Ok(true);
            }
            if sweep == SMOOTH_SWEEPS {
                break;
            }
            let mut moved = false;
            for (v, star, nbr) in &stars {
                let to = mean(self, nbr);
                moved |= self.improve(*v, star, nbr, to, f)?;
            }
            if !moved {
                break;
            }
        }
        Ok(false)
    }

    /// Move `v` to where its quadrilaterals `star` score best: its neighbours' mean `mean`, or by
    /// a compass search in the face's tangent plane, the step halving where nothing is better.
    /// Whether it moved.
    fn improve(&mut self, v: u32, star: &[[u32; 4]], nbr: &[u32], mean: P, f: u32) -> Result<bool> {
        let old = self.pt(v);
        let Some(start) = self.score(star.iter(), f)? else { return Ok(false) };
        let Some(n) = self.target.face_normal(f, old) else { return Ok(false) };
        let k = (0..3).fold(0, |k, i| if n[i].abs() < n[k].abs() { i } else { k });
        let mut axis = [0.0; 3];
        axis[k] = 1.0;
        let Some(s) = unit(cross(n, axis)) else { return Ok(false) };
        let t = cross(n, s);
        const D: f64 = std::f64::consts::FRAC_1_SQRT_2;
        const DIRECTIONS: [[f64; 2]; 8] = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [D, D], [-D, D], [-D, -D], [D, -D]];
        let (mut at, mut best) = (old, start);
        self.put(v, mean);
        if let Some(here) = self.score(star.iter(), f)?
            && better(here, best)
        {
            (at, best) = (mean, here);
        }
        let mut step = SEARCH_START * nbr.iter().map(|&u| dist(self.pt(u), old)).fold(0.0, f64::max);
        for _ in 0..STEP_HALVINGS {
            for [a, b] in DIRECTIONS {
                let trial = add(at, add(scale(s, a * step), scale(t, b * step)));
                let trial = self.target.project_trimmed(f, trial).unwrap_or(trial);
                if !trial.iter().all(|x| x.is_finite()) {
                    continue;
                }
                self.put(v, trial);
                if let Some(here) = self.score(star.iter(), f)?
                    && better(here, best)
                {
                    (at, best) = (trial, here);
                    break;
                }
            }
            step *= 0.5;
        }
        self.put(v, at);
        Ok(better(best, start))
    }
}

#[cfg(test)]
mod tests;
