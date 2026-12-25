//! Multi-level sweeping along a straight direction (extrusions) or around an axis (revolutions).
//!
//! **Recognition.** In a sweep frame every point has cross-section coordinates `q` and a sweep
//! coordinate `h` (height along the direction, or angle about the axis). A body is sweepable in
//! the frame when every face is a *cap* (a plane across the sweep: normal along the direction, or
//! a half-plane through the axis) or a *wall* (along the sweep: planes and cylinders parallel to
//! the direction; planes across the axis and coaxial cylinders, cones, spheres and tori), and
//! every edge runs either across the sweep (constant `h`) or along it (constant `q`). The caps
//! and the across edges sit at a finite set of *levels*.
//!
//! **Decomposition.** Projecting into the cross-section every edge that starts a wall upward
//! (the lower outline of each wall) and imprinting them on each other gives a planar arrangement
//! ([`super::arrangement`]) whose regions are the columns of the body: over each region the body
//! is a union of whole level intervals. This is many-to-many sweeping by imprinting all sources
//! and targets into one projection plane (Lai, Benzley, White, IJNME 49(1–2):261–275, 2000;
//! Knupp, *Next-generation sweep tool: a method for generating all-hex meshes on two-and-one-half
//! dimensional geometries*, Proc. 7th International Meshing Roundtable, 1998). Which intervals a
//! region fills is decided by the inside test at its centre ([`super::geom::Inside`]).
//!
//! **Blocks.** The filled regions are cut by the quad mesher's block rules
//! ([`crate::shell::blocks`]: a hole split, a frame round a round hole, an O-grid's cuts, a
//! right-angled region's lattice), a round at a time, and the arrangement is laid out again with
//! the cuts, so they are curves with counts like the others (virtual geometry before interval
//! assignment: Sheffer, Blacker, Bercovier, *Virtual topology operators for meshing*,
//! International Journal of Computational Geometry and Applications 10(3):309–331, 2000; Tam and
//! Armstrong 1991; Whiteley et al. 1996). A cut may not end inside a curve whose seed has a bias.
//!
//! **Meshing.** Interval assignment ([`super::interval`]) gives every curve its count so that
//! every region's scheme fits (four-sided regions with opposite sides equal, three-sided ones the
//! triangle primitive, rings and disks for O-grids, the rest even loops; every curve even for an
//! all-quadrilateral section); each level interval gets its own layer count. Each region is meshed
//! by the shell mesher on its curves, held with their nodes and geometry
//! ([`super::section::shell_section`]: its planner maps, submaps, rings and butterflies where it
//! can and paves the rest; a region it makes one grid counts as structured). Each region's quads are stacked
//! through its intervals; shared curves and levels share nodes, so the hexahedra conform. Nodes of curves on analytic walls are projected onto them; in a revolution, the
//! rotated nodes then lie exactly on every surface of revolution.

use std::collections::HashMap;
use std::f64::consts::{PI, TAU};

use super::arrangement::{self, Arrangement, Q};
use super::brep::{Brep, Face};
use super::geom::{Inside, Surface, add, dist, scale, unit};
use super::interval::Intervals;
use super::region;
use super::section;
use super::{Ctx, Raw};
use crate::message;
use crate::message::Message;
use crate::predicates::Sign;
use crate::seeds::EdgeSeed;
use crate::size::{divide_polyline, edge_divisions};
use crate::vec3::{P, cross, dot, norm, sub};
use crate::{Error, Result};
use fieldcraft_model::{ElementKind, SeedConstraint};

/// The fractions of a step tried in turn.
const SHRINKS: [f64; 6] = [0.5, 0.25, 0.1, 0.03, 0.01, 1e-3]; // unit-factors: fractions of a step

/// Angular tolerance (radians) of "parallel" and "perpendicular" for the recognition.
const ANGLE_TOL: f64 = 1e-6; // unit-factors: an angle in radians
/// Distance (relative to the diagonal) within which two axes of revolution are one.
const RELATIVE_AXIS: f64 = 1e-6; // unit-factors: relative to the diagonal
/// The most candidate frames tried per method.
pub(crate) const MAX_CANDIDATES: usize = 6;

/// A sweep frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Frame {
    /// Cross-section `(p·u, p·v)` relative to `o`, height `p·d`; `u × v = d`.
    Translate { o: P, u: P, v: P, d: P },
    /// Cross-section `(z, r)` (along the axis, from the axis), angle about `a` from `e1`
    /// counter-clockwise; `e2 = a × e1`.
    Rotate { o: P, a: P, e1: P, e2: P },
}

fn perpendicular(d: P) -> P {
    let k = if d[0].abs() <= d[1].abs() && d[0].abs() <= d[2].abs() {
        [1.0, 0.0, 0.0]
    } else if d[1].abs() <= d[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    unit(cross(d, k)).unwrap_or([1.0, 0.0, 0.0])
}

impl Frame {
    pub(crate) fn translate(o: P, d: P) -> Option<Frame> {
        let d = unit(d)?;
        let u = perpendicular(d);
        Some(Frame::Translate { o, u, v: cross(d, u), d })
    }

    pub(crate) fn rotate(o: P, a: P) -> Option<Frame> {
        let a = unit(a)?;
        let e1 = perpendicular(a);
        Some(Frame::Rotate { o, a, e1, e2: cross(a, e1) })
    }

    pub(crate) fn coords(&self, p: P) -> (Q, f64) {
        match *self {
            Frame::Translate { o, u, v, d } => {
                let w = sub(p, o);
                ([dot(w, u), dot(w, v)], dot(w, d))
            }
            Frame::Rotate { o, a, e1, e2 } => {
                let w = sub(p, o);
                let z = dot(w, a);
                let (x, y) = (dot(w, e1), dot(w, e2));
                let t = crate::vec3::atan2(y, x);
                ([z, libm::hypot(x, y)], if t < 0.0 { t + TAU } else { t })
            }
        }
    }

    pub(crate) fn point(&self, q: Q, h: f64) -> P {
        match *self {
            Frame::Translate { o, u, v, d } => add(o, add(add(scale(u, q[0]), scale(v, q[1])), scale(d, h))),
            Frame::Rotate { o, a, e1, e2 } => add(o, add(scale(a, q[0]), scale(add(scale(e1, libm::cos(h)), scale(e2, libm::sin(h))), q[1]))),
        }
    }

    fn periodic(&self) -> bool {
        matches!(self, Frame::Rotate { .. })
    }

    /// The signed sweep distance from `h0` to `h1` (angles wrapped to (−π, π]).
    fn dh(&self, h1: f64, h0: f64) -> f64 {
        let d = h1 - h0;
        match self {
            Frame::Translate { .. } => d,
            Frame::Rotate { .. } => {
                let w = d.rem_euclid(TAU);
                if w > PI { w - TAU } else { w }
            }
        }
    }

    /// The length a sweep distance `dh` spans at cross-section point `q`.
    fn span(&self, q: Q, dh: f64) -> f64 {
        match self {
            Frame::Translate { .. } => dh.abs(),
            Frame::Rotate { .. } => dh.abs() * q[1].abs(),
        }
    }

    pub(crate) fn describe(&self) -> Message {
        let f = |p: P| format!("({:.6}, {:.6}, {:.6})", p[0], p[1], p[2]);
        match *self {
            Frame::Translate { d, .. } => message![format!("extruded along {}", f(d))],
            Frame::Rotate { o, a, .. } => message!["revolved about the axis through ", crate::message::point(o), format!(" along {}", f(a))],
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Role {
    Cap,
    Wall,
}

fn parallel(a: P, b: P) -> bool {
    norm(cross(a, b)) <= ANGLE_TOL
}

/// Whether unit normal `n` points along unit direction `d`: a face across the sweep that faces
/// its far end (an extrusion's target level).
pub(crate) fn faces_along(n: P, d: P) -> bool {
    parallel(n, d) && dot(n, d) > 0.0
}

fn perpendicular_to(a: P, b: P) -> bool {
    dot(a, b).abs() <= ANGLE_TOL
}

/// Distance from `p` to the line through `o` along unit `a`.
fn line_distance(p: P, o: P, a: P) -> f64 {
    let w = sub(p, o);
    norm(sub(w, scale(a, dot(w, a))))
}

/// The face's role in the frame, or why it has none.
fn role(brep: &Brep, face: &Face, frame: &Frame, tol: f64) -> std::result::Result<Role, String> {
    let name = face.id;
    match *frame {
        Frame::Translate { d, .. } => {
            if let Some((_, n)) = face.plane {
                if parallel(n, d) {
                    return Ok(Role::Cap);
                }
                if perpendicular_to(n, d) {
                    return Ok(Role::Wall);
                }
                return Err(format!("planar face {name} is slanted to the direction"));
            }
            match face.surface {
                Some(Surface::Cylinder { axis, .. }) if parallel(axis, d) => Ok(Role::Wall),
                Some(Surface::Cylinder { .. }) => Err(format!("cylindrical face {name} is not parallel to the direction")),
                Some(_) => Err(format!("face {name} is curved across the direction")),
                None => {
                    // A free-form face is a wall when every triangle is parallel to the direction.
                    let ok = face.triangles.iter().all(|&t| {
                        let Some(tri) = brep.surface.triangles().get(t as usize) else { return false };
                        let [a, b, c] = tri.map(|v| brep.point(v));
                        unit(cross(sub(b, a), sub(c, a))).is_some_and(|n| perpendicular_to(n, d))
                    });
                    if ok { Ok(Role::Wall) } else { Err(format!("free-form face {name} is not parallel to the direction")) }
                }
            }
        }
        Frame::Rotate { o, a, .. } => {
            let coaxial = |origin: P, axis: P| parallel(axis, a) && line_distance(origin, o, a) <= tol;
            if let Some((p, n)) = face.plane {
                if perpendicular_to(n, a) && dot(sub(p, o), n).abs() <= tol {
                    return Ok(Role::Cap);
                }
                if parallel(n, a) {
                    return Ok(Role::Wall);
                }
                return Err(format!("planar face {name} neither contains nor crosses the axis"));
            }
            match face.surface {
                Some(Surface::Cylinder { origin, axis, .. })
                | Some(Surface::Cone { apex: origin, axis, .. })
                | Some(Surface::Torus { center: origin, axis, .. })
                    if coaxial(origin, axis) =>
                {
                    Ok(Role::Wall)
                }
                Some(Surface::Sphere { center, .. }) if line_distance(center, o, a) <= tol => Ok(Role::Wall),
                Some(_) => Err(format!("face {name} is not a surface of revolution about the axis")),
                None => Err(format!("free-form face {name}: a revolution needs analytic faces")),
            }
        }
    }
}

/// The outline in the cross-section of a wall of a revolution that is a whole band: a face swept
/// a full turn, bounded by two rims (circles about the axis) and crossed by no edge, such as a
/// tube's planar end when the kernel gives it as one annulus without a seam (#895). With no edge
/// across the sweep to project, its outline is its meridian between the rims, a straight segment
/// for a plane across the axis or a coaxial cylinder or cone, or from the axis to the one rim of
/// a disk across it. A band of a curved meridian
/// (sphere, torus) needs its seam, and one without is refused saying so.
fn band_meridian(brep: &Brep, face: &Face, frame: &Frame) -> Result<Vec<Q>> {
    let straight = face.plane.is_some() || matches!(face.surface, Some(Surface::Cylinder { .. } | Surface::Cone { .. }));
    let rims: Vec<Q> = face
        .loops
        .iter()
        .filter_map(|lp| lp.first())
        .filter_map(|&(e, _)| brep.edges.get(e))
        .map(|edge| frame.coords(brep.point(edge.first())).0)
        .collect();
    match *rims.as_slice() {
        [a, b] if straight => Ok(vec![a, b]),
        // A disk across the axis: its radius from the axis to its rim.
        [a] if face.plane.is_some() => Ok(vec![[a[0], 0.0], a]),
        _ => Err(Error::Unsupported(format!(
            "face {} goes all round the axis with {} rims and no seam; a revolution needs a seam on it, or a meridian it can draw (a plane, cylinder or cone between two rims)",
            face.id,
            rims.len()
        ))),
    }
}

/// Candidate extrusion directions: the normals of planar faces and the axes of cylinders, most
/// common first, over the faces of every body given.
pub(crate) fn translations(breps: &[&Brep]) -> Vec<Frame> {
    let mut dirs: Vec<(P, f64)> = Vec::new();
    let mut push = |d: P, weight: f64| {
        let Some(mut d) = unit(d) else { return };
        // A canonical sign: the largest component positive.
        let k = (0..3).max_by(|&i, &j| d[i].abs().total_cmp(&d[j].abs()).then(j.cmp(&i))).unwrap_or(0);
        if d.get(k).copied().unwrap_or(0.0) < 0.0 {
            d = scale(d, -1.0);
        }
        match dirs.iter_mut().find(|(e, _)| parallel(*e, d)) {
            Some(slot) => slot.1 += weight,
            None => dirs.push((d, weight)),
        }
    };
    for f in breps.iter().flat_map(|b| &b.faces) {
        if let Some((_, n)) = f.plane {
            push(n, f.area);
        } else if let Some(Surface::Cylinder { axis, .. }) = f.surface {
            push(axis, 0.0);
        }
    }
    dirs.sort_by(|a, b| b.1.total_cmp(&a.1));
    let Some(o) = breps.first().map(|b| b.point(0)) else { return Vec::new() };
    dirs.into_iter().filter_map(|(d, _)| Frame::translate(o, d)).collect()
}

/// Candidate axes of revolution: the axes of the analytic surfaces of revolution of every body
/// given.
pub(crate) fn rotations(breps: &[&Brep]) -> Vec<Frame> {
    let mut axes: Vec<(P, P)> = Vec::new();
    let diagonal = breps.iter().map(|b| b.diagonal).fold(0.0, f64::max);
    for f in breps.iter().flat_map(|b| &b.faces) {
        let (o, a) = match f.surface {
            Some(Surface::Cylinder { origin, axis, .. })
            | Some(Surface::Cone { apex: origin, axis, .. })
            | Some(Surface::Torus { center: origin, axis, .. }) => (origin, axis),
            _ => continue,
        };
        if !axes.iter().any(|(p, b)| parallel(*b, a) && line_distance(o, *p, *b) <= RELATIVE_AXIS * diagonal) {
            axes.push((o, a));
        }
    }
    axes.into_iter().filter_map(|(o, a)| Frame::rotate(o, a)).collect()
}

/// The frame's classification of the bodies swept together: face roles (per body) and levels.
pub(crate) struct Setup {
    frame: Frame,
    roles: Vec<Vec<Role>>,
    /// Sorted levels (heights or angles in `[0, 2π)`).
    levels: Vec<f64>,
    /// Sweep coordinates closer than this are one level.
    h_tol: f64,
}

/// Classify faces and edges and find the levels of the bodies (one context each, sharing one
/// tolerance) swept together; an `Unsupported` error says why a body does not sweep in this
/// frame, naming it when there are several.
pub(crate) fn setup(ctxs: &[Ctx], frame: &Frame) -> Result<Setup> {
    let tol = ctxs.first().map_or(0.0, |c| c.tol);
    let r_max = ctxs.iter().flat_map(|c| c.brep.surface.points()).map(|&p| frame.coords(p).0[1].abs()).fold(0.0, f64::max);
    let h_tol = match frame {
        Frame::Translate { .. } => tol,
        Frame::Rotate { .. } => tol / r_max.max(tol),
    };
    let (mut roles, mut heights) = (Vec::with_capacity(ctxs.len()), Vec::new());
    for (c, ctx) in ctxs.iter().enumerate() {
        let named = |e: Error| match e {
            Error::Unsupported(m) if ctxs.len() > 1 => Error::Unsupported(format!("cell {c}: {m}")),
            e => e,
        };
        roles.push(classify(ctx, frame, tol, &mut heights).map_err(named)?);
    }
    heights.sort_by(f64::total_cmp);
    let mut levels: Vec<f64> = Vec::new();
    for h in heights {
        if levels.last().is_none_or(|&l| h - l > h_tol) {
            levels.push(h);
        }
    }
    if frame.periodic()
        && levels.len() > 1
        && let (Some(&first), Some(&last)) = (levels.first(), levels.last())
        && first + TAU - last <= h_tol
    {
        levels.pop();
    }
    let need = if frame.periodic() { 1 } else { 2 };
    if levels.len() < need {
        return Err(Error::Unsupported("no source and target faces across the sweep".into()));
    }
    Ok(Setup { frame: *frame, roles, levels, h_tol })
}

/// One body's face roles in the frame; the heights of its edges across the sweep and of its caps
/// are added to `heights`.
fn classify(ctx: &Ctx, frame: &Frame, tol: f64, heights: &mut Vec<f64>) -> Result<Vec<Role>> {
    let brep = ctx.brep;
    let mut roles = Vec::with_capacity(brep.faces.len());
    for f in &brep.faces {
        roles.push(role(brep, f, frame, tol).map_err(Error::Unsupported)?);
    }
    // A revolved region touching the axis closes its elements there into wedges (pyramids and
    // tetrahedra from a section's triangles); hex20 cannot, having no 15-node wedge.
    if frame.periodic()
        && ctx.opts.quadratic
        && let Some(p) = brep.surface.points().iter().find(|&&p| frame.coords(p).0[1] <= tol)
    {
        return Err(Error::Measured(
            crate::Kind::Unsupported,
            crate::message![
                "the body reaches the axis of revolution (at ",
                crate::message::point(*p),
                "): its elements close there into wedges, and there is no 15-node wedge for order 2; mesh with order 1"
            ],
        ));
    }
    for (e, edge) in brep.edges.iter().enumerate() {
        let pts: Vec<(Q, f64)> = edge.points.iter().map(|&v| frame.coords(brep.point(v))).collect();
        let Some(&(q0, _)) = pts.first() else { continue };
        // The sweep coordinate of the first point off a revolution's axis (on it, any angle is
        // the point's).
        let h0 = pts.iter().find(|&&(q, _)| frame.span(q, 1.0) > tol).or(pts.first()).map_or(0.0, |x| x.1);
        let at = |h: f64| pts.iter().all(|&(q, hq)| frame.span(q, frame.dh(hq, h)) <= tol);
        let across = at(h0);
        let along = pts.iter().all(|&(q, _)| dist([q[0], q[1], 0.0], [q0[0], q0[1], 0.0]) <= tol);
        // An edge through a revolution's axis (a cap's diameter) lies in the half-planes at h0
        // and h0 + π: across the sweep at both.
        let opposite = if h0 > 0.0 { h0 - PI } else { h0 + PI };
        let through =
            frame.periodic() && pts.iter().all(|&(q, hq)| frame.span(q, frame.dh(hq, h0)) <= tol || frame.span(q, frame.dh(hq, opposite)) <= tol);
        if across {
            heights.push(h0);
        } else if through {
            heights.extend([h0, opposite]);
        } else if !along {
            let [f0, f1] = edge.faces.map(|f| brep.face_tag(f));
            return Err(Error::Unsupported(format!("edge {e} between faces {f0} and {f1} runs neither along nor across the sweep")));
        }
    }
    for (f, r) in brep.faces.iter().zip(&roles) {
        if *r == Role::Cap
            && let Some(&v) = f.vertices.first()
        {
            heights.push(frame.coords(brep.point(v)).1);
        }
    }
    Ok(roles)
}

impl Setup {
    /// The number of levels the frame sweeps through (for ordering candidates).
    pub(crate) fn level_count(&self) -> usize {
        self.levels.len()
    }

    /// How far the sweep reaches, from its lowest level to its highest (a length for an
    /// extrusion, an angle for a revolution), and the tolerance within which two reaches are one.
    pub(crate) fn reach(&self) -> (f64, f64) {
        let reach = match (self.levels.first(), self.levels.last()) {
            (Some(lo), Some(hi)) => hi - lo,
            _ => 0.0,
        };
        (reach, self.h_tol)
    }

    /// What the frame uses on `brep` (the first body it was made for): the caps at its lowest
    /// and highest levels, the direction and the length it spans, or the axis and whether the
    /// body goes all the way round, and the levels.
    pub(crate) fn found(&self, brep: &Brep) -> super::Found {
        let roles = self.roles.first().map(Vec::as_slice).unwrap_or_default();
        let caps: Vec<(f64, u32)> = brep
            .faces
            .iter()
            .zip(roles)
            .filter(|(_, r)| **r == Role::Cap)
            .filter_map(|(f, _)| f.vertices.first().map(|&v| (self.frame.coords(brep.point(v)).1, f.id)))
            .collect();
        // The spans between the heights caps lie at: a prism's one, a stepped block's two; a
        // revolution with no meridian faces goes round in one. Levels the B-rep's vertices add
        // (a seam's, a face's split) divide no span.
        let mut heights: Vec<f64> = caps.iter().map(|c| c.0).collect();
        heights.sort_by(f64::total_cmp);
        heights.dedup_by(|a, b| (*a - *b).abs() <= self.h_tol);
        let spans = heights.len().saturating_sub(1).max(1);
        let lo = caps.iter().map(|c| c.0).fold(f64::INFINITY, f64::min);
        let hi = caps.iter().map(|c| c.0).fold(f64::NEG_INFINITY, f64::max);
        let at = |h: f64| caps.iter().filter(|c| (c.0 - h).abs() <= self.h_tol).map(|c| c.1).collect::<Vec<_>>();
        let (sources, targets) =
            if caps.is_empty() { (Vec::new(), Vec::new()) } else { (at(lo), if hi - lo > self.h_tol { at(hi) } else { Vec::new() }) };
        let (direction, axis) = match self.frame {
            Frame::Translate { d, .. } => (Some((d, if caps.is_empty() { 0.0 } else { hi - lo })), None),
            Frame::Rotate { o, a, .. } => (None, Some((o, a, caps.is_empty()))),
        };
        super::Found { sources, targets, direction, axis, levels: spans, ..super::Found::default() }
    }
}

/// The cross-section of a frame the bodies sweep in: the arrangement (cut into blocks),
/// the level intervals and which body fills each region in each of them. It does not depend on
/// the element size, so refinement retries reuse it.
pub(crate) struct Prepared {
    setup: Setup,
    arr: Arrangement,
    intervals: Vec<(f64, f64)>,
    filled: Vec<Vec<Option<u32>>>,
    used: Vec<bool>,
    /// The first arrangement tag of each body's faces (curve tags number the faces of all bodies
    /// one after the other).
    offsets: Vec<usize>,
    /// The pairs of walls (arrangement tags, the smaller first) that meet smoothly along the
    /// sweep, whose seam is no curve end: a curve may run along both.
    smooth_walls: std::collections::BTreeSet<(usize, usize)>,
    /// The seams between smoothly meeting walls that are no curve ends, in the cross-section: a
    /// joined curve's pieces meet there.
    seams: Vec<Q>,
    /// The classification tolerance the arrangement was built with.
    tol: f64,
}

/// A piece of a joined curve between the seams it runs through ([`Prepared::pieces`]).
struct Piece {
    points: Vec<P>,
    /// The fewest divisions its own turn needs ([`super::curve_floor`]).
    floor: usize,
    /// The longest element edge on a curved piece: its length over its floor.
    cap: Option<f64>,
}

/// The exact surfaces a section curve's nodes are projected onto: the one curved wall it lies on,
/// or, along walls that meet smoothly ([`Prepared::smooth_walls`]), each of theirs (planes too),
/// as `(body, face, surface)`. Empty where the curve has no exact wall.
struct Wall {
    walls: Vec<(usize, usize, Surface)>,
    /// Whether a point whose nearest wall is a plane goes onto it (a quadratic mid-side node);
    /// otherwise it stays where it is: a section node on a planar wall is on it already, and a
    /// projection would only add round-off that keeps it from matching its copy bit for bit.
    planes: bool,
}

impl Wall {
    /// `p` projected onto its wall: along several, onto the surface of the face whose triangles
    /// lie nearest `p` (the piece of the curve it is on: an untrimmed surface's extension may
    /// pass nearer), or `None` without one.
    fn project(&self, ctxs: &[Ctx], p: P) -> Option<P> {
        let onto = |s: &Surface| if !self.planes && matches!(s, Surface::Plane { .. }) { Some(p) } else { s.project(p) };
        if let [(_, _, s)] = self.walls.as_slice() {
            return onto(s);
        }
        let mut best: Option<(f64, Surface)> = None;
        let mut bodies: Vec<usize> = self.walls.iter().map(|x| x.0).collect();
        bodies.sort_unstable();
        bodies.dedup();
        for body in &bodies {
            let Some(ctx) = ctxs.get(*body) else { continue };
            let ours = |f: usize| self.walls.iter().find(|(b, g, _)| b == body && *g == f).map(|x| x.2);
            let accept = |t: u32| ctx.brep.face_of_triangle(t).and_then(ours).is_some();
            let Some(hit) = ctx.tree.closest(p, &accept) else { continue };
            let Some(surface) = ctx.brep.face_of_triangle(hit.triangle).and_then(ours) else { continue };
            if best.is_none_or(|(d, _)| hit.dist < d) {
                best = Some((hit.dist, surface));
            }
        }
        best.and_then(|(_, s)| onto(&s))
    }

    fn is_some(&self) -> bool {
        !self.walls.is_empty()
    }
}

impl Prepared {
    /// The walls of arrangement curve `c` ([`Wall`]): one wall's exact surface, a plane's only
    /// with `planes` (a planar wall's section nodes are on it already); along smoothly meeting
    /// walls, every one's, planes too, or none when one of them has no exact surface.
    fn wall(&self, ctxs: &[Ctx], c: usize, planes: bool) -> Wall {
        let Some(curve) = self.arr.curves.get(c) else { return Wall { walls: Vec::new(), planes } };
        let snap = |t: usize| {
            let (b, f) = self.face(ctxs, t)?;
            ctxs.get(b)?.brep.faces.get(f)?.snap.map(|s| (b, f, s))
        };
        if self.joined(c) {
            let all: Option<Vec<(usize, usize, Surface)>> = curve.tags.iter().map(|&t| snap(t)).collect();
            return Wall { walls: all.unwrap_or_default(), planes };
        }
        let walls = curve.tags.iter().find_map(|&t| snap(t)).filter(|x| planes || !matches!(x.2, Surface::Plane { .. })).into_iter().collect();
        Wall { walls, planes }
    }

    /// Whether arrangement curve `c` runs along walls that meet smoothly (their seam no curve
    /// end).
    fn joined(&self, c: usize) -> bool {
        self.arr
            .curves
            .get(c)
            .is_some_and(|curve| curve.tags.iter().any(|&a| curve.tags.iter().any(|&b| a < b && self.smooth_walls.contains(&(a, b)))))
    }

    /// The pieces of joined curve `c` ([`Prepared::joined`]) on its section polyline `poly`, cut
    /// at the seams it runs through: each piece's points, its own floor ([`super::curve_floor`])
    /// and, for a curved piece (a floor above 1), the most an element edge on it may be long for
    /// its own turn (its length over its floor). Empty for a curve that is not joined.
    fn pieces(&self, c: usize, poly: &[P], frame: &Frame, chord: f64) -> Vec<Piece> {
        if !self.joined(c) {
            return Vec::new();
        }
        let at_seam = |p: &P| {
            let q = frame.coords(*p).0;
            self.seams.iter().any(|s| arrangement::d2(*s, q) <= self.tol * self.tol)
        };
        let mut out = Vec::new();
        let mut piece: Vec<P> = Vec::new();
        for (k, p) in poly.iter().enumerate() {
            piece.push(*p);
            if k + 1 < poly.len() && k > 0 && at_seam(p) {
                out.push(std::mem::replace(&mut piece, vec![*p]));
            }
        }
        out.push(piece);
        out.into_iter()
            .map(|pts| {
                let floor = super::curve_floor(&pts, chord);
                let len: f64 = pts.windows(2).map(|w| dist(w[0], w[1])).sum();
                let cap = (floor > 1).then_some(len / floor as f64);
                Piece { points: pts, floor, cap }
            })
            .collect()
    }

    /// The body and face of an arrangement tag.
    fn face(&self, ctxs: &[Ctx], tag: usize) -> Option<(usize, usize)> {
        let c = self.offsets.iter().rposition(|&o| o <= tag)?;
        let f = tag - self.offsets.get(c)?;
        ctxs.get(c).filter(|ctx| f < ctx.brep.faces.len()).map(|_| (c, f))
    }
}

/// Lay out the cross-section of `setup`'s frame, for the bodies of `ctxs` (those `setup` was
/// made for) swept together: the walls of every body are imprinted on each other, so where two
/// bodies meet on a wall they get the same curves, and each region of each level interval is
/// filled by the body it lies in.
pub(crate) fn prepare(ctxs: &[Ctx], setup: Setup) -> Result<Prepared> {
    let ctx = ctxs.first().ok_or_else(|| Error::Failed("no body to sweep".into()))?;
    let tol = ctx.tol;
    let frame = &setup.frame;
    let levels = &setup.levels;
    // Lower outlines of the walls, and every vertex, of every body.
    let mut polylines: Vec<(Vec<Q>, usize)> = Vec::new();
    let mut vertices: Vec<Q> = Vec::new();
    let mut offsets = Vec::with_capacity(ctxs.len());
    let mut smooth_walls = std::collections::BTreeSet::new();
    let mut seams: Vec<Q> = Vec::new();
    let mut offset = 0;
    for (c, body) in ctxs.iter().enumerate() {
        let brep = body.brep;
        let roles = setup.roles.get(c).map(Vec::as_slice).unwrap_or(&[]);
        offsets.push(offset);
        let first_polyline = polylines.len();
        let mut across = vec![false; brep.edges.len()];
        for (e, edge) in brep.edges.iter().enumerate() {
            let pts: Vec<(Q, f64)> = edge.points.iter().map(|&v| frame.coords(brep.point(v))).collect();
            if pts.is_empty() {
                continue;
            }
            // The sweep coordinate of the first point off a revolution's axis (classify's).
            let h0 = pts.iter().find(|&&(q, _)| frame.span(q, 1.0) > tol).or(pts.first()).map_or(0.0, |x| x.1);
            let on = |h: f64| move |&(q, hq): &(Q, f64)| frame.span(q, frame.dh(hq, h)) <= tol;
            let opposite = if h0 > 0.0 { h0 - PI } else { h0 + PI };
            // Across the sweep at h0; or, through a revolution's axis, its half at h0 and its
            // half at h0 + π (a cap's diameter: each side's faces lie above one half).
            let halves: Vec<(Vec<(Q, f64)>, f64)> = if pts.iter().all(on(h0)) {
                vec![(pts.clone(), h0)]
            } else if frame.periodic() && pts.iter().all(|x| on(h0)(x) || on(opposite)(x)) {
                vec![(pts.iter().copied().filter(on(h0)).collect(), h0), (pts.iter().copied().filter(on(opposite)).collect(), opposite)]
            } else {
                continue;
            };
            if let Some(a) = across.get_mut(e) {
                *a = true;
            }
            // A seam has its one face on both sides: one side's triangle is above it, the other's
            // below, so the face is a wall above the seam once.
            let faces: &[usize] = if brep.is_seam(e) { &edge.faces[..1] } else { &edge.faces };
            for &f in faces {
                if roles.get(f) != Some(&Role::Wall) {
                    continue;
                }
                // The wall's triangle on the edge's first segment (in the half at h0): is its
                // third vertex above? A face above one half of a diameter is below the other.
                let above = brep.third_vertices(e, f).into_iter().any(|v| {
                    let (qc, hc) = frame.coords(brep.point(v));
                    frame.dh(hc, h0) > 0.0 && frame.span(qc, frame.dh(hc, h0)) > tol
                });
                for (k, (half, _)) in halves.iter().enumerate() {
                    if above == (k == 0) && half.len() >= 2 {
                        polylines.push((half.iter().map(|x| x.0).collect(), offset + f));
                    }
                }
            }
        }
        // A wall of a revolution without an edge across the sweep is a whole band (#895).
        if frame.periodic() {
            for (f, face) in brep.faces.iter().enumerate() {
                let crossed = face.loops.iter().flatten().any(|&(e, _)| across.get(e) == Some(&true));
                if roles.get(f) == Some(&Role::Wall) && !crossed {
                    polylines.push((band_meridian(brep, face, frame)?, offset + f));
                }
            }
        }
        // A revolution of a body reaching its axis: the axis between the outline's points on it
        // bounds the section (the half-plane's edge, behind no wall).
        if frame.periodic() {
            let on_axis = polylines.iter().skip(first_polyline).flat_map(|(pts, _)| pts.iter()).filter(|q| q[1] <= tol).map(|q| q[0]);
            let (lo, hi) = on_axis.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), z| (lo.min(z), hi.max(z)));
            if hi - lo > tol {
                let ends = [[lo, 0.0], [hi, 0.0]];
                vertices.extend(ends);
                polylines.push((ends.to_vec(), arrangement::CUT));
            }
        }
        // Two walls meeting smoothly along the sweep (a straight side running tangentially into
        // a round) are one side of the section, as a sweep's composite faces are
        // ([`Brep::composite`], virtual topology: Sheffer, Blacker, Bercovier 2000), where one of
        // them is narrower across the sweep than the element size anywhere along their seam (its
        // widest outline shorter than the least size at the seam's points): the vertices at the
        // ends of the seam are no curve ends, so the narrow wall holds no nodes of its own.
        // Elsewhere the seam keeps its line of nodes, so a set, load or boundary condition on
        // either face ends on it.
        let width = |f: usize| {
            polylines
                .iter()
                .skip(first_polyline)
                .filter(|(_, tag)| *tag == offset + f)
                .map(|(pts, _)| pts.windows(2).map(|w| arrangement::d2(w[0], w[1]).sqrt()).sum::<f64>())
                .fold(0.0, f64::max)
        };
        let mut seam_ends: HashMap<u32, bool> = HashMap::new();
        for (e, edge) in brep.edges.iter().enumerate() {
            if across.get(e).copied().unwrap_or(true) || edge.closed() || brep.is_seam(e) {
                continue;
            }
            let walls = edge.faces.iter().all(|&f| roles.get(f) == Some(&Role::Wall));
            let size = edge.points.iter().map(|&v| body.field.size(brep.point(v))).fold(f64::INFINITY, f64::min);
            let narrow = edge.faces.iter().any(|&f| width(f) < size);
            let smooth = walls && narrow && brep.smooth_edge(e);
            if smooth {
                smooth_walls.insert(((offset + edge.faces[0]).min(offset + edge.faces[1]), (offset + edge.faces[0]).max(offset + edge.faces[1])));
            }
            for v in [edge.first(), edge.last()] {
                let all = seam_ends.entry(v).or_insert(true);
                *all = *all && smooth;
            }
        }
        // A seeded edge's ends stay curve ends: a seed holds a whole curve or a chain of them.
        for e in (0..brep.edges.len()).filter(|&e| body.seed_of(e).is_some()) {
            if let Some(edge) = brep.edges.get(e) {
                seam_ends.extend([(edge.first(), false), (edge.last(), false)]);
            }
        }
        // Curve ends: the B-rep vertices and the ends of open edges. A closed edge without a
        // vertex on it (a hole's rim after its halves are merged, #512) starts wherever its chain
        // was picked up: that point is no end, and the cross-section's mesher places its nodes.
        vertices.extend(
            brep.edges
                .iter()
                .filter(|e| !e.closed())
                .flat_map(|e| [e.first(), e.last()])
                .chain(brep.is_vertex.iter().enumerate().filter(|(_, v)| **v).map(|(i, _)| i as u32))
                .filter(|v| !seam_ends.get(v).copied().unwrap_or(false))
                .map(|v| frame.coords(brep.point(v)).0),
        );
        seams.extend(seam_ends.iter().filter(|x| *x.1).map(|(&v, _)| frame.coords(brep.point(v)).0));
        offset += brep.faces.len();
    }
    let coincide = 2.0 * ctx.opts.chordal_tolerance.max(0.0) + 4.0 * tol;
    // Level intervals; a revolution's last one wraps round to the first level.
    let (Some(&first_level), Some(rest)) = (levels.first(), levels.get(1..)) else {
        return Err(Error::Unsupported("no levels".into()));
    };
    let ends: Vec<f64> = if frame.periodic() { rest.iter().copied().chain(std::iter::once(first_level + TAU)).collect() } else { rest.to_vec() };
    let intervals: Vec<(f64, f64)> = levels.iter().copied().zip(ends).collect();
    let mut inside = Occupants::new(ctxs, tol);
    let mut arr = arrangement::build(&vertices, &polylines, tol, coincide)?;
    let (mut filled, mut used) = occupancy(&arr, frame, &intervals, &mut inside)?;
    // The filled regions cut into blocks by the quad mesher's block rules, a round at a time, the
    // arrangement laid out again with the cuts, so they are curves with counts like the others.
    let h_ref = levels.first().copied().unwrap_or(0.0);
    for round in 0..=section::BLOCK_ROUNDS {
        let locked = biased_curves(ctxs, frame, h_ref, &intervals, setup.h_tol, &arr);
        let cuts = section::block_cuts(&arr, &used, &locked, &|q| ctx.field.size(frame.point(q, h_ref)), tol)?;
        if cuts.is_empty() {
            break;
        }
        if round == section::BLOCK_ROUNDS {
            return Err(Error::Failed("the cross-section's blocks did not settle".into()));
        }
        let before = polylines.len();
        polylines.extend(cuts.into_iter().map(|c| (c, arrangement::CUT)));
        let next = arrangement::build(&vertices, &polylines, tol, coincide)?;
        // A cut that divides nothing leaves its region on both its sides: none is kept.
        if slits(&next) > slits(&arr) {
            polylines.truncate(before);
            break;
        }
        arr = next;
        (filled, used) = occupancy(&arr, frame, &intervals, &mut inside)?;
    }
    // In a fixed order (the vertices were gathered by hash).
    seams.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    Ok(Prepared { setup, arr, intervals, filled, used, offsets, smooth_walls, seams, tol })
}

/// The cross-section's quad mesh and the layers a prepared sweep stacks it in ([`layout`]),
/// before any hexahedron is made.
pub(crate) struct Layout {
    /// The cross-section's nodes, and each region's quadrilaterals (indices into them).
    nodes2: Vec<Q>,
    region_quads: Vec<Vec<[u32; 4]>>,
    /// Each region's triangles (a hex-dominant section's), stacked into wedges.
    region_tris: Vec<Vec<[u32; 3]>>,
    /// Per region, how the shell mesher meshed it.
    plans: Vec<Option<section::RegionPlan>>,
    /// The middles of the section's element edges along its curves, on them, with the curve.
    mids: HashMap<(u32, u32), (Q, usize)>,
    /// The layers of each level interval, and the first of them in `heights`.
    layers: Vec<usize>,
    first_layer: Vec<usize>,
    /// The sweep coordinate of every layer boundary, the first level first.
    heights: Vec<f64>,
    /// The hexahedra the mesh has.
    count: usize,
    /// A right prism of planar faces: its section's quality carries through the layers.
    planar_section: bool,
    improvement: Option<Message>,
}

/// Lay out the prepared cross-section, with its curves `2^refine` times finer than the size
/// asks: its quad mesh, each level interval's layers (an extrusion's held count and bias over
/// them, [`super::HexHints`]), and the hexahedra they make, within the element limit.
pub(crate) fn layout(ctxs: &[Ctx], prepared: &Prepared, refine: u32) -> Result<Layout> {
    let ctx = ctxs.first().ok_or_else(|| Error::Failed("no body to sweep".into()))?;
    let Prepared { setup, arr, intervals, filled, used, .. } = prepared;
    let (frame, levels) = (&setup.frame, &setup.levels);
    let h_ref = levels.first().copied().unwrap_or(0.0);
    // Interval assignment over the curves of filled regions, and the layer counts.
    let mut ia = Intervals::default();
    let curve3d = |c: usize| -> Vec<P> {
        arr.curves
            .get(c)
            .map(|cv| cv.points.iter().map(|&p| frame.point(arr.points.get(p).copied().unwrap_or([0.0; 2]), h_ref)).collect())
            .unwrap_or_default()
    };
    // Where a curve's floor leaves its pieces under the collapse length, the size around it is
    // its spacing growing by the model's growth (Persson 2006; Borouchaki, Hecht and Frey 1998),
    // so no held edge is much shorter than its neighbours.
    let mut bound: Vec<(P, f64)> = Vec::new();
    let mut in_regions = std::collections::BTreeSet::new();
    for (region, _) in arr.regions.iter().zip(used.iter()).filter(|(_, u)| **u) {
        for &(c, _) in region.loops.iter().flatten() {
            if !in_regions.insert(c) {
                continue;
            }
            let poly = curve3d(c);
            let floor = super::curve_floor(&poly, ctx.opts.chordal_tolerance);
            let ideal = crate::size::ideal_divisions(ctx.field, &poly)?;
            if ideal < crate::shell::COLLAPSE_BELOW * floor as f64 {
                let len: f64 = poly.windows(2).map(|w| dist(w[0], w[1])).sum();
                bound.extend(poly.iter().map(|&p| (p, len / floor as f64)));
            }
        }
    }
    let growth = fieldcraft_model::sizes::DEFAULT_GROWTH;
    let graded = |p: P| bound.iter().fold(ctx.field.size(p), |h, &(x, s)| h.min(s + growth * dist(p, x)));
    let fine = f64::from(1u32 << refine.min(8));
    // Along a joined curve, each curved piece's spacing is at most its length over its own floor,
    // so its nodes follow its own turn rather than the joined curve's length, and the curve takes
    // at least the sum of its curved pieces' floors.
    let pieces: Vec<Vec<Piece>> = (0..arr.curves.len()).map(|c| prepared.pieces(c, &curve3d(c), frame, ctx.opts.chordal_tolerance)).collect();
    let spaced = |c: usize| {
        let pieces = pieces.get(c).map(Vec::as_slice).unwrap_or(&[]);
        move |p: P| {
            let near =
                |pts: &[P]| pts.windows(2).map(|w| dist(p, crate::tet::geometry::closest_on_segment(p, w[0], w[1]))).fold(f64::INFINITY, f64::min);
            let piece = pieces.iter().min_by(|a, b| near(&a.points).total_cmp(&near(&b.points)));
            let h = graded(p);
            piece.and_then(|x| x.cap).map_or(h, |cap| h.min(cap))
        }
    };
    for c in 0..arr.curves.len() {
        let field = spaced(c);
        let (goal, mut min) = super::curve_goal(&field, &curve3d(c), ctx.opts.chordal_tolerance)?;
        let curved: usize = pieces.get(c).into_iter().flatten().filter(|x| x.cap.is_some()).map(|x| x.floor).sum();
        min = min.max(curved);
        ia.var(goal * fine, min);
    }
    let schemes = section::schemes(arr, used, &mut ia);
    // All quadrilaterals for a hex-only mesh, and for hex20 (there is no 15-node wedge).
    let all_quad = ctx.opts.elements == super::SweepElements::HexOnly || ctx.opts.quadratic;
    if all_quad {
        section::even_curves(arr, used, &mut ia);
    }
    let seeds = Seeds::of(ctxs, frame, h_ref, intervals, setup.h_tol, &(0..arr.curves.len()).map(curve3d).collect::<Vec<_>>())?;
    for (c, seed) in seeds.curves.iter().enumerate() {
        if let Some((seed, _)) = seed {
            ia.seed(c, seed);
        }
    }
    // A seed on an edge cut into several curves holds their sum: a variable of its own, seeded,
    // equal to theirs together.
    for (chain, seed) in &seeds.chains {
        let v = ia.var(seed.count as f64, 1);
        ia.seed(v, seed);
        ia.equal.push((vec![v], chain.clone()));
    }
    // An exact seed sets the counts of the curves its regions tie to it, and of those opposite
    // it in several pieces, not the size along them.
    ia.hold_tied();
    let counts = ia.solve()?;
    // A biased seed's spacing carries across the cross-section's mapped regions to the opposite
    // curves without seeds of their own (#257).
    let ties: Vec<[crate::seeds::Use; 2]> = arr
        .regions
        .iter()
        .zip(&schemes)
        .filter_map(|(region, &scheme)| region.loops.first().map(|lp| region::opposite_ties(lp, scheme)))
        .flatten()
        .collect();
    let carried = crate::seeds::carry(&seeds.curves, |s: &&EdgeSeed| s.bias.is_some(), &ties);
    let spacing: Vec<Option<(&EdgeSeed, bool)>> = seeds.curves.iter().zip(carried).map(|(own, carried)| own.or(carried)).collect();
    let r_max = arr.points.iter().map(|q| q[1].abs()).fold(0.0, f64::max);
    let mut layers = Vec::with_capacity(intervals.len());
    for &(lo, hi) in intervals.iter() {
        // A layer spans the whole cross-section, so it takes the divisions the finest of its
        // lines needs: along the sweep through every point of the cross-section, where a size
        // control on a side face or near one point refines it. (One line through the frame's
        // origin, a point of whichever face the kernel lists first, missed a control elsewhere.)
        let mut n = match frame {
            Frame::Translate { .. } => {
                let mut n = 1;
                for &q in &arr.points {
                    n = n.max(edge_divisions(ctx.field, &[frame.point(q, lo), frame.point(q, hi)])?);
                }
                n
            }
            Frame::Rotate { .. } => {
                let path: Vec<P> = (0..=16).map(|k| frame.point([0.0, r_max], lo + (hi - lo) * k as f64 / 16.0)).collect();
                // The layers divide the circles the cross-section sweeps as curves are divided: the
                // outermost, the one the chordal tolerance binds most, with its chords within it.
                let floor = crate::size::arc_divisions(hi - lo, r_max, ctx.opts.chordal_tolerance, super::max_curve_turn(ctx.opts.chordal_tolerance));
                edge_divisions(ctx.field, &path)?.max(floor)
            }
        };
        if let Some(Some(l)) = seeds.layers.get(layers.len()) {
            let seeded = l.fractions.len().saturating_sub(1).max(1);
            n = match l.seed.constraint {
                SeedConstraint::Exact | SeedConstraint::Free => seeded,
                SeedConstraint::Min => n.max(seeded),
            };
        }
        layers.push(n);
    }
    let held = held_layers(ctx, frame, intervals, &seeds, &mut layers)?;
    // The cross-section's nodes (curve interiors projected onto analytic walls) and quadrilaterals.
    let place = |c: usize, n: usize| -> Result<Vec<Q>> {
        let wall = prepared.wall(ctxs, c, false);
        // Divided along the wall's exact curve, not the tessellation's chords of it.
        let curve = if wall.is_some() { super::onto_exact(&curve3d(c), &|p| wall.project(ctxs, p)) } else { curve3d(c) };
        let pts3 = match spacing.get(c).copied().flatten() {
            Some((seed, rev)) => crate::seeds::place(&curve, &seed.fractions(n, rev))?,
            None => divide_polyline(&spaced(c), &curve, n)?,
        };
        Ok(pts3.iter().map(|p| frame.coords(wall.project(ctxs, *p).unwrap_or(*p)).0).collect())
    };
    let section::Section { nodes: nodes2, quads: region_quads, tris: region_tris, plans, mids } =
        section::shell_section(arr, used, &counts, &place, all_quad, &ctx.opts.quad)?;
    // Layer coordinates.
    let mut heights: Vec<f64> = Vec::new();
    let mut first_layer: Vec<usize> = Vec::with_capacity(intervals.len());
    for (k, &(lo, hi)) in intervals.iter().enumerate() {
        first_layer.push(heights.len());
        let n = layers.get(k).copied().unwrap_or(1);
        let given = held.get(k).cloned().flatten().or_else(|| seeds.layers.get(k).and_then(Option::as_ref).map(|l| l.fractions.clone()));
        let fractions = match given {
            Some(f) if f.len() == n + 1 => f,
            _ => (0..=n).map(|j| j as f64 / n as f64).collect(),
        };
        for f in fractions.iter().take(n) {
            heights.push(lo + (hi - lo) * f);
        }
    }
    if !frame.periodic()
        && let Some(&(_, hi)) = intervals.last()
    {
        heights.push(hi);
    }
    // Element budget.
    let mut count = 0usize;
    for (r, quads) in region_quads.iter().enumerate() {
        let elements = quads.len() + region_tris.get(r).map_or(0, Vec::len);
        for (k, f) in filled.get(r).map(Vec::as_slice).unwrap_or(&[]).iter().enumerate() {
            if f.is_some() {
                count = count.saturating_add(elements.saturating_mul(layers.get(k).copied().unwrap_or(0)));
            }
        }
    }
    if count > ctx.opts.max_elements {
        return Err(Error::Limit(format!("the mesh would have {count} elements; the limit is {}", ctx.opts.max_elements)));
    }
    // The quad map of a right prism is independent of its height, so the section's validity and
    // corner quality carry through the layers. Leave coplanar seams to the face-tagged volume
    // pass, which can distinguish the two faces sharing the same plane.
    let planar_section = matches!(frame, Frame::Translate { .. })
        && intervals.len() == 1
        && ctxs.len() == 1
        && ctx.brep.faces.iter().all(|f| f.plane.is_some())
        && ctx.brep.edges.iter().all(|e| {
            let [a, b] = e.faces.map(|i| ctx.brep.faces[i].plane);
            matches!((a, b), (Some((_, n)), Some((_, m))) if !parallel(n, m))
        });
    // The shell mesher smooths the section itself.
    let improvement = None;
    Ok(Layout { nodes2, region_quads, region_tris, plans, mids, layers, first_layer, heights, count, planar_section, improvement })
}

/// The layers an extrusion is held to ([`super::HexHints::layers`] and `bias`), or the segments
/// a revolution is ([`super::HexHints::segments`]), as each level interval's node fractions, its
/// entry of `layers` set to their count; none held, `None`s. The count and bias run over the
/// whole sweep and are split at its levels.
fn held_layers(ctx: &Ctx, frame: &Frame, intervals: &[(f64, f64)], seeds: &Seeds, layers: &mut [usize]) -> Result<Vec<Option<Vec<f64>>>> {
    let mut held = vec![None; intervals.len()];
    let hints = &ctx.opts.hints;
    let (count, bias, what, unit) = match frame {
        Frame::Translate { .. } => (hints.layers, hints.bias, "extrusion", "layers"),
        Frame::Rotate { .. } => (hints.segments, None, "revolution", "segments"),
    };
    if count.is_none() && bias.is_none() {
        return Ok(held);
    }
    // An exact seed along the sweep sets the layers; a held count that agrees with it adds
    // nothing, one that does not is refused with both counts.
    let seeded: usize = seeds.layers.iter().flatten().map(|l| l.fractions.len().saturating_sub(1)).sum();
    if let Some(l) = seeds.layers.iter().flatten().find(|l| l.seed.constraint == SeedConstraint::Exact) {
        return match (count, bias) {
            (Some(n), None) if n == seeded => Ok(held),
            (Some(n), None) => Err(Error::Invalid(format!(
                "the {what} is held to {n} {unit} and the exact edge seed {} to {seeded}: give the {unit} by the seed or by a count, one of them",
                l.seed.describe()
            ))),
            _ => Err(Error::Invalid(format!(
                "the exact edge seed {} sets the {what}'s {unit} ({seeded}) and their spacing: give the bias on the seed, not on the {what}",
                l.seed.describe()
            ))),
        };
    }
    let n = count.unwrap_or_else(|| layers.iter().sum());
    if !(1..=super::MAX_LAYERS).contains(&n) {
        return Err(Error::Invalid(format!("{n} {unit}; a {what} has 1 to {}", super::MAX_LAYERS)));
    }
    let bias = bias.unwrap_or(1.0);
    if !(1.0 / super::MAX_BIAS..=super::MAX_BIAS).contains(&bias) {
        return Err(Error::Invalid(format!("the bias must be from {} to {}", 1.0 / super::MAX_BIAS, super::MAX_BIAS)));
    }
    let (Some(&(lo, _)), Some(&(_, hi))) = (intervals.first(), intervals.last()) else { return Ok(held) };
    let span = hi - lo;
    let mut bounds: Vec<f64> = intervals.iter().map(|&(l, _)| (l - lo) / span).collect();
    bounds.push(1.0);
    let parts = split_over(&super::extrude_to::parameters(n, bias), &bounds).ok_or_else(|| {
        Error::Invalid(format!("{n} {unit} cannot span the {what}'s {} levels: give at least {}", intervals.len(), intervals.len()))
    })?;
    // A segment of a revolution turns by at most a quarter turn ([`super::MAX_CURVE_TURN`]), or
    // its hexahedra fold back on their neighbours.
    if let Frame::Rotate { .. } = frame {
        let turn = parts.iter().zip(intervals).flat_map(|(f, &(l, h))| f.windows(2).map(move |w| (w[1] - w[0]) * (h - l))).fold(0.0, f64::max);
        if turn > super::MAX_CURVE_TURN {
            let least = (span / super::MAX_CURVE_TURN).ceil() as usize;
            return Err(Error::Invalid(format!(
                "{n} segments turn by {:.1}° each, more than a quarter turn: give at least {least}",
                turn.to_degrees()
            )));
        }
    }
    for ((slot, count), part) in held.iter_mut().zip(layers.iter_mut()).zip(parts) {
        *count = part.len().saturating_sub(1).max(1);
        *slot = Some(part);
    }
    Ok(held)
}

/// What an extrusion's preview shows ([`super::ExtrudeGrid`]): the quadrilaterals of the regions
/// it fills from its first level, on that level, and its layer stations.
pub(crate) fn grid(prepared: &Prepared, layout: &Layout) -> Result<super::ExtrudeGrid> {
    let Frame::Translate { d, .. } = prepared.setup.frame else { return Err(Error::Unsupported("a revolution is no extrusion".into())) };
    let (nodes, quads, triangles) = first_level(prepared, layout)?;
    let base = layout.heights.first().copied().unwrap_or(0.0);
    let stations = layout.heights.iter().map(|h| h - base).collect();
    Ok(super::ExtrudeGrid { nodes, quads, triangles, direction: d, stations, hexes: layout.count })
}

/// What a revolution's preview shows ([`super::RevolveGrid`]): the quadrilaterals of the regions
/// it fills from its first level, on that level, and its segments' angles.
pub(crate) fn revolve_grid(prepared: &Prepared, layout: &Layout) -> Result<super::RevolveGrid> {
    let Frame::Rotate { o, a, .. } = prepared.setup.frame else { return Err(Error::Unsupported("an extrusion is no revolution".into())) };
    let (nodes, quads, triangles) = first_level(prepared, layout)?;
    let base = layout.heights.first().copied().unwrap_or(0.0);
    let angles = layout.heights.iter().map(|h| h - base).collect();
    Ok(super::RevolveGrid { nodes, quads, triangles, axis: (o, a), angles, segments: layout.layers.iter().sum(), hexes: layout.count })
}

/// A layered mesh's first level: its nodes, quadrilaterals and triangles.
type Level = (Vec<P>, Vec<[u32; 4]>, Vec<[u32; 3]>);

/// The quadrilaterals and triangles of the regions a layered mesh fills from its first level, on
/// that level.
fn first_level(prepared: &Prepared, layout: &Layout) -> Result<Level> {
    let frame = prepared.setup.frame;
    let base = layout.heights.first().copied().unwrap_or(0.0);
    let mut index: HashMap<u32, u32> = HashMap::new();
    let (mut nodes, mut quads, mut triangles) = (Vec::new(), Vec::new(), Vec::new());
    let mut id = |v: u32, nodes: &mut Vec<P>| -> Result<u32> {
        if let Some(&i) = index.get(&v) {
            return Ok(i);
        }
        let i = u32::try_from(nodes.len()).map_err(|_| Error::Limit("the grid has too many nodes".into()))?;
        nodes.push(frame.point(layout.nodes2.get(v as usize).copied().unwrap_or([0.0; 2]), base));
        index.insert(v, i);
        Ok(i)
    };
    for (r, region) in layout.region_quads.iter().enumerate() {
        if prepared.filled.get(r).and_then(|row| row.first()).copied().flatten().is_none() {
            continue;
        }
        for q in region {
            let [a, b, c, d] = *q;
            quads.push([id(a, &mut nodes)?, id(b, &mut nodes)?, id(c, &mut nodes)?, id(d, &mut nodes)?]);
        }
        for t in layout.region_tris.get(r).map(Vec::as_slice).unwrap_or(&[]) {
            let [a, b, c] = *t;
            triangles.push([id(a, &mut nodes)?, id(b, &mut nodes)?, id(c, &mut nodes)?]);
        }
    }
    Ok((nodes, quads, triangles))
}

/// Mesh the prepared cross-section, with its curves `2^refine` times finer than the size asks;
/// with the body (index into `ctxs`) of each hexahedron.
pub(crate) fn mesh(ctxs: &[Ctx], prepared: &Prepared, refine: u32) -> Result<(Raw, Vec<u32>)> {
    let Prepared { setup, filled, used, .. } = prepared;
    let frame = &setup.frame;
    let Layout { nodes2, region_quads, region_tris, plans, mids, layers, first_layer, heights, count, planar_section, improvement } =
        layout(ctxs, prepared, refine)?;
    let total_layers = heights.len();
    // A revolution's section nodes on its axis: one node for every layer.
    let tol = ctxs.first().map_or(0.0, |c| c.tol);
    let on_axis = |n2: u32| matches!(frame, Frame::Rotate { .. }) && nodes2.get(n2 as usize).is_some_and(|q| q[1] <= tol);
    // Hexahedra, with nodes made as first used.
    let mut nodes: Vec<P> = Vec::new();
    let mut node_at: HashMap<(u32, usize), u32> = HashMap::new();
    let mut node = |n2: u32, layer: usize, nodes: &mut Vec<P>| -> u32 {
        let layer = if on_axis(n2) {
            0
        } else if frame.periodic() {
            layer % total_layers.max(1)
        } else {
            layer
        };
        *node_at.entry((n2, layer)).or_insert_with(|| {
            let q = nodes2.get(n2 as usize).copied().unwrap_or([0.0; 2]);
            nodes.push(frame.point(q, heights.get(layer).copied().unwrap_or(0.0)));
            nodes.len() as u32 - 1
        })
    };
    let mut hexes: Vec<[u32; 8]> = Vec::with_capacity(count);
    let mut cells: Vec<u32> = Vec::with_capacity(count);
    let mut edge_mids: HashMap<(u32, u32), P> = HashMap::new();
    // Each section curve's wall surface, where it is exact: a column's mid nodes lie on it in
    // every layer, as the projection puts the boundary ones (the tessellated curve is a chord
    // of it).
    let wall: Vec<Wall> = (0..prepared.arr.curves.len()).map(|c| prepared.wall(ctxs, c, true)).collect();
    let (mut others, mut other_cells): (Vec<(ElementKind, Vec<u32>)>, Vec<u32>) = (Vec::new(), Vec::new());
    // The elements that close on a revolution's axis.
    let mut closed = 0usize;
    for (r, quads) in region_quads.iter().enumerate() {
        let tris = region_tris.get(r).map(Vec::as_slice).unwrap_or(&[]);
        for (k, f) in filled.get(r).map(Vec::as_slice).unwrap_or(&[]).iter().enumerate() {
            let Some(cell) = *f else { continue };
            let (s, n) = (first_layer.get(k).copied().unwrap_or(0), layers.get(k).copied().unwrap_or(0));
            for q in quads {
                let axis = q.map(on_axis);
                for j in s..s + n {
                    let b = q.map(|v| node(v, j, &mut nodes));
                    let t = q.map(|v| node(v, j + 1, &mut nodes));
                    match closing_quad(axis, b, t) {
                        Closing::Hex(h) => {
                            // A section edge along a curve keeps its middle on the curve in every
                            // layer, so a quadratic column follows the curve.
                            for k in 0..4 {
                                let (v, w) = (q[k], q[(k + 1) % 4]);
                                let Some(&(m, curve)) = mids.get(&(v.min(w), v.max(w))) else { continue };
                                let surface = wall.get(curve);
                                for (ids, layer) in [(&b, j), (&t, j + 1)] {
                                    let (x, y) = (ids[k], ids[(k + 1) % 4]);
                                    let layer = if frame.periodic() { layer % total_layers.max(1) } else { layer };
                                    let p = frame.point(m, heights.get(layer).copied().unwrap_or(0.0));
                                    edge_mids.insert((x.min(y), x.max(y)), surface.and_then(|s| s.project(ctxs, p)).unwrap_or(p));
                                }
                            }
                            hexes.push(h);
                            cells.push(cell);
                        }
                        Closing::Other(kind, ids) => {
                            others.push((kind, ids));
                            other_cells.push(cell);
                            closed += 1;
                        }
                        Closing::Corner(k) => {
                            let at = q.get(k).and_then(|&v| nodes2.get(v as usize)).copied().unwrap_or([0.0; 2]);
                            return Err(Error::Unsupported(format!(
                                "a section element touches the axis at one corner only, at ({:.6}, {:.6}) in the section: its revolution would collapse one edge",
                                at[0], at[1]
                            )));
                        }
                    }
                }
            }
            // A triangle stacks into wedges, as a quadrilateral into hexahedra; one closing on the
            // axis into a tetrahedron or a pyramid.
            for tri in tris {
                let axis = tri.map(on_axis);
                for j in s..s + n {
                    let b = tri.map(|v| node(v, j, &mut nodes));
                    let t = tri.map(|v| node(v, j + 1, &mut nodes));
                    let element = closing_triangle(axis, b, t);
                    closed += usize::from(element.0 != ElementKind::Wedge6);
                    others.push(element);
                    other_cells.push(cell);
                }
            }
        }
    }
    // The cells of the elements in their order: the hexahedra's, then the others'.
    cells.extend(other_cells);
    let filled_regions = used.iter().filter(|&&u| u).count();
    let planned: Vec<(usize, &section::RegionPlan)> =
        plans.iter().zip(used.iter()).enumerate().filter_map(|(r, (p, &u))| p.as_ref().filter(|_| u).map(|p| (r, p))).collect();
    let structured = planned.iter().filter(|(_, p)| p.gridded).count();
    let bodies = if ctxs.len() > 1 { format!(" ({} cells together)", ctxs.len()) } else { String::new() };
    let spans = ctxs.first().map_or(1, |c| setup.found(c.brep).levels);
    let mut description = frame.describe().then(message![format!(
        "{bodies}: {} level{}, {} region{} ({} structured, {} free), {} layer{}",
        spans,
        if spans == 1 { "" } else { "s" },
        filled_regions,
        if filled_regions == 1 { "" } else { "s" },
        structured,
        filled_regions - structured,
        total_layers.saturating_sub(usize::from(!frame.periodic())),
        if total_layers == 2 { "" } else { "s" },
    )]);
    // Each region's plan and its section's least scaled Jacobian, when some region is free.
    if structured < planned.len() {
        let each: Vec<String> = planned.iter().map(|(r, p)| p.describe(*r)).collect();
        description = description.then(message![format!("; regions (plan, least scaled Jacobian of the section): {}", each.join(", "))]);
    }
    if let Some(status) = improvement {
        description = description.then(message!["; "]).then(status);
    }
    if closed > 0 {
        description = description.then(message![format!("; {closed} elements close on the axis (the axis needs wedges)")]);
    }
    Ok((Raw { nodes, hexes, others, description, optimize_volume: !planar_section, edge_mids }, cells))
}

/// A section element revolved through one segment: a hexahedron, or the element it closes into
/// on the axis, or the corner where it touches the axis at one node only (no element closes so).
enum Closing {
    Hex([u32; 8]),
    Other(ElementKind, Vec<u32>),
    Corner(usize),
}

/// Quadrilateral `b` (one segment's start) and `t` (its end) as an element; `axis` marks its
/// corners on the axis (one node for both). An edge on the axis closes it into a wedge whose
/// triangles are its two other edges' sweeps: the hexahedron `b ++ t` with its axis face
/// collapsed, its faces kept in their orientation.
fn closing_quad(axis: [bool; 4], b: [u32; 4], t: [u32; 4]) -> Closing {
    match axis.iter().filter(|&&a| a).count() {
        0 => Closing::Hex([b[0], b[1], b[2], b[3], t[0], t[1], t[2], t[3]]),
        2 => {
            // The axis edge as (k, k + 1): the wedge [a, d, d', b, c, c'] of quadrilateral a b c d.
            let Some(k) = (0..4).find(|&k| axis[k] && axis[(k + 1) % 4]) else { return Closing::Corner(0) };
            let at = |i: usize| (k + i) % 4;
            Closing::Other(ElementKind::Wedge6, vec![b[at(0)], b[at(3)], t[at(3)], b[at(1)], b[at(2)], t[at(2)]])
        }
        _ => Closing::Corner(axis.iter().position(|&a| a).unwrap_or(0)),
    }
}

/// Triangle `b` (one segment's start) and `t` (its end) as an element: a wedge, or on the axis
/// (`axis` marks its corners there) a tetrahedron (an edge on it) or a pyramid (a corner on it):
/// the wedge `b ++ t` with its collapsed faces gone, its faces kept in their orientation.
fn closing_triangle(axis: [bool; 3], b: [u32; 3], t: [u32; 3]) -> (ElementKind, Vec<u32>) {
    let on: Vec<usize> = (0..3).filter(|&k| axis[k]).collect();
    match on.as_slice() {
        [k] => {
            // Corner a on the axis, b and c off: the pyramid on the sweep of b c, its apex a.
            let (a, p, q) = (*k, (k + 1) % 3, (k + 2) % 3);
            (ElementKind::Pyramid5, vec![b[p], t[p], t[q], b[q], b[a]])
        }
        [_, _] => {
            // The edge a b on the axis, c off: the tetrahedron a b c c'.
            let c = (0..3).find(|k| !axis[*k]).unwrap_or(2);
            let (a, bb) = ((c + 1) % 3, (c + 2) % 3);
            (ElementKind::Tet4, vec![b[a], b[bb], b[c], t[c]])
        }
        _ => (ElementKind::Wedge6, vec![b[0], b[1], b[2], t[0], t[1], t[2]]),
    }
}

/// The edge seeds as a layered mesh takes them: on the cross-section's curves (seeds of edges
/// across the sweep, projected into the cross-section) and on the level intervals (seeds of
/// edges along the sweep, which set the interval's layers). Each with whether it runs against
/// the curve, or from the interval's top down.
struct Seeds<'s> {
    curves: Vec<Option<(&'s EdgeSeed, bool)>>,
    layers: Vec<Option<LayerSeed<'s>>>,
    /// Seeds across the sweep whose edge the cross-section divides into several curves (cut by
    /// its blocks' decomposition): the curves, and the seed their counts add up to.
    chains: Vec<(Vec<usize>, &'s EdgeSeed)>,
}

/// A seed's layers in one level interval: its nodes there, as fractions from the interval's
/// bottom (0) to its top (1).
#[derive(Clone)]
struct LayerSeed<'s> {
    seed: &'s EdgeSeed,
    fractions: Vec<f64>,
}

/// Split a seed's node positions (fractions from the bottom of the span it seeds, 0 to 1) over
/// the level intervals in it (`bounds`: the levels from the bottom of the span to its top, as
/// fractions): each inner level takes the nearest node still free, and the nodes between two
/// levels are stretched to fit between them. Every interval gets at least one division; `None`
/// when there are fewer nodes than that needs.
fn split_over(nodes: &[f64], bounds: &[f64]) -> Option<Vec<Vec<f64>>> {
    let (n, m) = (nodes.len().checked_sub(1)?, bounds.len().checked_sub(1)?);
    if m == 0 || n < m {
        return None;
    }
    // The node index at each level.
    let mut at = vec![0usize; m + 1];
    at[m] = n;
    for i in 1..m {
        let b = bounds.get(i).copied()?;
        let (lo, hi) = (at[i - 1] + 1, n - (m - i));
        at[i] = (lo..=hi).min_by(|&a, &c| (nodes[a] - b).abs().total_cmp(&(nodes[c] - b).abs()))?;
    }
    (0..m)
        .map(|i| {
            let (j0, j1) = (at[i], at[i + 1]);
            let (z0, z1) = (nodes.get(j0).copied()?, nodes.get(j1).copied()?);
            let span = z1 - z0;
            Some(
                (j0..=j1)
                    .map(|j| {
                        if j == j0 {
                            0.0
                        } else if j == j1 {
                            1.0
                        } else {
                            nodes.get(j).map_or(0.0, |z| (z - z0) / span)
                        }
                    })
                    .collect(),
            )
        })
        .collect()
}

impl<'s> Seeds<'s> {
    fn of(ctxs: &'s [Ctx], frame: &Frame, h_ref: f64, intervals: &[(f64, f64)], h_tol: f64, curves: &[Vec<P>]) -> Result<Seeds<'s>> {
        let mut out = Seeds { curves: vec![None; curves.len()], layers: vec![None; intervals.len()], chains: Vec::new() };
        for ctx in ctxs {
            out.add(ctx, frame, h_ref, intervals, h_tol, curves)?;
        }
        Ok(out)
    }

    /// Add the seeds on the edges of one body.
    fn add(&mut self, ctx: &'s Ctx, frame: &Frame, h_ref: f64, intervals: &[(f64, f64)], h_tol: f64, curves: &[Vec<P>]) -> Result<()> {
        let brep = ctx.brep;
        let tol = ctx.tol;
        let out = self;
        let stol = super::seed_tolerance(ctx.opts, tol);
        let conflict = |a: &EdgeSeed, b: &EdgeSeed, why: &str| {
            Error::Invalid(format!(
                "the exact edge seeds {} and {} conflict: {why}; change a count or make a seed `min` or `free`",
                a.describe(),
                b.describe()
            ))
        };
        let unsupported = |seed: &EdgeSeed, why: &str| Error::Unsupported(format!("the exact edge seed {} {why}", seed.describe()));
        for e in 0..brep.edges.len() {
            let Some((seed, rev)) = ctx.seed_of(e) else { continue };
            let exact = seed.constraint == SeedConstraint::Exact;
            let pts: Vec<(Q, f64)> = brep.edge_points(e, true).into_iter().map(|p| frame.coords(p)).collect();
            let (Some(&(_, h0)), Some(&(_, h1))) = (pts.first(), pts.last()) else { continue };
            let across = pts.iter().all(|&(q, h)| frame.span(q, frame.dh(h, h0)) <= tol);
            if across {
                // The seed moved into the cross-section plane at the reference level.
                let projected = EdgeSeed { points: seed.points.iter().map(|&p| frame.point(frame.coords(p).0, h_ref)).collect(), ..seed.clone() };
                match curves.iter().position(|c| crate::seeds::matches(&projected, c, stol).is_some()) {
                    Some(c) => {
                        let r = crate::seeds::matches(&projected, curves.get(c).map(Vec::as_slice).unwrap_or(&[]), stol).unwrap_or(false);
                        let slot = out.curves.get_mut(c).ok_or_else(|| Error::Failed("curve index".into()))?;
                        if let Some((other, _)) = slot
                            && exact
                            && other.constraint == SeedConstraint::Exact
                            && other.count != seed.count
                        {
                            return Err(conflict(other, seed, "both lie on one curve of the swept cross-section"));
                        }
                        *slot = Some((seed, r));
                    }
                    // The cross-section's blocks may cut the edge into several curves: the
                    // seed's count is theirs together.
                    None => match chain_of(&projected, curves, stol) {
                        Some(chain) => out.chains.push((chain, seed)),
                        None if exact => return Err(unsupported(seed, "is not one curve of the swept cross-section")),
                        None => {}
                    },
                }
                continue;
            }
            // Along the sweep: the interval from its lower to its upper end.
            let span = frame.dh(h1, h0);
            let (lo, hi, down) = if span >= 0.0 { (h0, h0 + span, false) } else { (h0 + span, h0, true) };
            let same = |a: f64, b: f64| frame.dh(a, b).abs() <= h_tol;
            let first = intervals.iter().position(|&(l, _)| same(l, lo));
            let last = intervals.iter().position(|&(_, h)| same(h, hi));
            let (Some(k0), Some(k1)) = (first, last) else {
                if exact {
                    return Err(unsupported(seed, "does not run from one level of the sweep to another"));
                }
                continue;
            };
            let spanned = intervals.get(k0..=k1).unwrap_or(&[]);
            let length = frame.dh(hi, lo).abs().max(f64::MIN_POSITIVE);
            let mut bounds: Vec<f64> = spanned.iter().map(|&(l, _)| frame.dh(l, lo) / length).collect();
            bounds.push(1.0);
            // The seed's nodes from the bottom: the seed runs down when the edge does and the
            // seed runs with it, or up against a downward edge.
            let nodes = seed.fractions(seed.count, rev != down);
            let Some(parts) = split_over(&nodes, &bounds) else {
                if exact {
                    return Err(unsupported(seed, &format!("has fewer divisions than the {} level intervals it spans", spanned.len())));
                }
                continue;
            };
            for (k, fractions) in (k0..=k1).zip(parts) {
                let slot = out.layers.get_mut(k).ok_or_else(|| Error::Failed("interval index".into()))?;
                if let Some(other) = slot
                    && exact
                    && other.seed.constraint == SeedConstraint::Exact
                    && other.fractions.len() != fractions.len()
                {
                    return Err(conflict(other.seed, seed, "both set the layers between the same two levels"));
                }
                *slot = Some(LayerSeed { seed, fractions });
            }
        }
        Ok(())
    }
}

/// The curves of `curves` that lie on `seed`'s polyline within `tol` and together run its whole
/// length: an edge the cross-section's blocks cut into several curves. `None` for fewer than two
/// such curves, or ones that leave part of it out.
fn chain_of(seed: &EdgeSeed, curves: &[Vec<P>], tol: f64) -> Option<Vec<usize>> {
    let tol = tol + seed.tolerance;
    let length = |poly: &[P]| poly.windows(2).map(|w| crate::vec3::dist(w[0], w[1])).sum::<f64>();
    let on: Vec<usize> = (0..curves.len())
        .filter(|&c| curves.get(c).is_some_and(|poly| poly.len() >= 2 && poly.iter().all(|&p| crate::seeds::distance_to(&seed.points, p) <= tol)))
        .collect();
    let covered: f64 = on.iter().filter_map(|&c| curves.get(c)).map(|poly| length(poly)).sum();
    (on.len() >= 2 && (covered - length(&seed.points)).abs() <= tol * on.len() as f64).then_some(on)
}

/// The bodies swept together, for inside tests: each body's test and bounding box.
struct Occupants<'a> {
    bodies: Vec<(Inside<'a>, P, P)>,
}

impl<'a> Occupants<'a> {
    fn new(ctxs: &[Ctx<'a>], tol: f64) -> Self {
        let bodies = ctxs
            .iter()
            .map(|c| {
                let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                for p in c.brep.surface.points() {
                    for k in 0..3 {
                        lo[k] = lo[k].min(p[k] - tol);
                        hi[k] = hi[k].max(p[k] + tol);
                    }
                }
                (Inside::new(c.brep.surface), lo, hi)
            })
            .collect();
        Occupants { bodies }
    }

    /// The first body `x` lies in.
    fn body_at(&mut self, x: P) -> Result<Option<u32>> {
        for (i, (inside, lo, hi)) in self.bodies.iter_mut().enumerate() {
            if (0..3).all(|k| x[k] >= lo[k] && x[k] <= hi[k]) && inside.contains(x)? {
                return Ok(u32::try_from(i).ok());
            }
        }
        Ok(None)
    }
}

/// The regions of `arr` whose loops use one curve twice (a slit: a cut that divides nothing).
fn slits(arr: &Arrangement) -> usize {
    arr.regions
        .iter()
        .filter(|r| {
            let mut seen = std::collections::BTreeSet::new();
            r.loops.iter().flatten().any(|&(c, _)| !seen.insert(c))
        })
        .count()
}

/// Which curves of `arr` carry a biased edge seed (a block cut may not end inside them: its pieces
/// could not keep the seed's spacing).
fn biased_curves(ctxs: &[Ctx], frame: &Frame, h_ref: f64, intervals: &[(f64, f64)], h_tol: f64, arr: &Arrangement) -> Vec<bool> {
    let curves: Vec<Vec<P>> =
        arr.curves.iter().map(|cv| cv.points.iter().map(|&p| frame.point(arr.points.get(p).copied().unwrap_or([0.0; 2]), h_ref)).collect()).collect();
    match Seeds::of(ctxs, frame, h_ref, intervals, h_tol, &curves) {
        Ok(seeds) => seeds.curves.iter().map(|s| s.is_some_and(|(seed, _)| seed.bias.is_some())).collect(),
        Err(_) => vec![false; arr.curves.len()],
    }
}

/// Which body fills each region of the arrangement in each level interval (inside tests at the
/// region's centre, mid-interval), and which regions any body fills.
fn occupancy(arr: &Arrangement, frame: &Frame, intervals: &[(f64, f64)], inside: &mut Occupants) -> Result<(Vec<Vec<Option<u32>>>, Vec<bool>)> {
    if arr.regions.is_empty() {
        return Err(Error::Unsupported("the projected outline encloses no region".into()));
    }
    let mut filled: Vec<Vec<Option<u32>>> = Vec::with_capacity(arr.regions.len());
    for region in &arr.regions {
        let c = interior_point(arr, region)?;
        let mut row = Vec::with_capacity(intervals.len());
        for &(lo, hi) in intervals {
            row.push(inside.body_at(frame.point(c, 0.5 * (lo + hi)))?);
        }
        filled.push(row);
    }
    let used: Vec<bool> = filled.iter().map(|r| r.iter().any(Option::is_some)).collect();
    if !used.iter().any(|&u| u) {
        return Err(Error::Unsupported("no region of the cross-section lies inside the body".into()));
    }
    Ok((filled, used))
}

/// A point well inside a region: off the middle of one of its outer edges, inside the outer
/// loop, outside the holes and clear of every boundary segment.
pub(crate) fn interior_point(arr: &Arrangement, region: &arrangement::Region) -> Result<Q> {
    let at = |p: usize| arr.points.get(p).copied().unwrap_or([0.0; 2]);
    let polygon = |lp: &[(usize, bool)]| -> Vec<Q> {
        let mut out = Vec::new();
        for &(c, fwd) in lp {
            let mut v: Vec<usize> = arr.curves.get(c).map(|x| x.points.clone()).unwrap_or_default();
            if !fwd {
                v.reverse();
            }
            v.pop();
            out.extend(v.into_iter().map(at));
        }
        out
    };
    let loops: Vec<Vec<Q>> = region.loops.iter().map(|l| polygon(l)).collect();
    // Crossing-number winding with exact side tests (a probe point off the plane's domain
    // counts as outside).
    let winding = |p: Q, poly: &[Q]| -> i64 {
        let mut wn = 0;
        for k in 0..poly.len() {
            let (a, b) = (poly[k], poly[(k + 1) % poly.len()]);
            let side = arrangement::sign(a, b, p).unwrap_or(Sign::Zero);
            if a[1] <= p[1] {
                if b[1] > p[1] && side == Sign::Positive {
                    wn += 1;
                }
            } else if b[1] <= p[1] && side == Sign::Negative {
                wn -= 1;
            }
        }
        wn
    };
    let clearance = |p: Q| -> f64 {
        loops
            .iter()
            .flat_map(|poly| (0..poly.len()).map(move |k| (poly[k], poly[(k + 1) % poly.len()])))
            .map(|(a, b)| arrangement::seg_dist2(p, a, b).0.sqrt())
            .fold(f64::INFINITY, f64::min)
    };
    let outer = loops.first().ok_or_else(|| Error::Failed("region without a loop".into()))?;
    let mut edges: Vec<(f64, usize)> = (0..outer.len()).map(|k| (arrangement::d2(outer[k], outer[(k + 1) % outer.len()]), k)).collect();
    edges.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut best: Option<(f64, Q)> = None;
    for &(len2, k) in edges.iter().take(64) {
        let (a, b) = (outer[k], outer[(k + 1) % outer.len()]);
        let len = len2.sqrt();
        let (m, n) = ([(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5], [-(b[1] - a[1]) / len, (b[0] - a[0]) / len]);
        for f in SHRINKS {
            let p = [m[0] + n[0] * f * len, m[1] + n[1] * f * len];
            if winding(p, outer) == 0 || loops.iter().skip(1).any(|h| winding(p, h) != 0) {
                continue;
            }
            let c = clearance(p);
            if best.is_none_or(|(bc, _)| c > bc) {
                best = Some((c, p));
            }
        }
    }
    best.filter(|(c, _)| *c > 0.0).map(|(_, p)| p).ok_or_else(|| Error::Failed("no point found inside a cross-section region".into()))
}

#[cfg(test)]
mod seed_tests {
    use super::split_over;

    #[test]
    fn a_seed_over_several_levels_is_split_at_them() {
        // Six even divisions over levels at 0, 0.4 and 1: the level takes the node at 1/3.
        let nodes: Vec<f64> = (0..=6).map(|j| j as f64 / 6.0).collect();
        let parts = split_over(&nodes, &[0.0, 0.4, 1.0]).unwrap();
        assert_eq!(parts.iter().map(|p| p.len() - 1).collect::<Vec<_>>(), vec![2, 4]);
        assert!(parts.iter().all(|p| p[0] == 0.0 && *p.last().unwrap() == 1.0 && p.windows(2).all(|w| w[0] < w[1])));
        // Every interval keeps at least one division; too few nodes is None.
        let parts = split_over(&[0.0, 0.5, 1.0], &[0.0, 0.1, 0.2, 1.0]);
        assert!(parts.is_none());
        let parts = split_over(&[0.0, 0.9, 0.95, 1.0], &[0.0, 0.1, 0.2, 1.0]).unwrap();
        assert_eq!(parts.iter().map(|p| p.len() - 1).collect::<Vec<_>>(), vec![1, 1, 1]);
    }
}
