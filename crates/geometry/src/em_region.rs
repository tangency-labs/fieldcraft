//! Electromagnetic regions: the vacuum enclosed by metal parts, as a body of the design.
//!
//! RF parts arrive as metal only (a flanged waveguide, a cavity block); a field solver needs the
//! space inside them. An [`EmRegion`] names the metal bodies and, per port, the planar face the
//! port opens in; the port itself is an **opening** of that face, one of its inner loops (a flange
//! face has its bolt holes too). [`Design::with_em_regions`] makes the vacuum a body named after
//! the region:
//!
//! 1. each picked face is closed by a **cover plate**, its outer outline without the holes, made
//!    solid a little way outward (the space is not clipped at the port's plane, which would take
//!    away metal and vacuum beyond it where a port is not outermost);
//! 2. a box around it all, less the metal and the plates, falls into pieces. A piece that has a
//!    face of the box is outside; the others are enclosed;
//! 3. each port takes the opening its `opening` point is in or nearest to; else the only one with
//!    an enclosed piece behind it; else the only one whose piece reaches every port. Bolt holes
//!    drop out because they lead outside or end blind. An opening is never guessed: what stays
//!    undecided is refused with every opening listed;
//! 4. the one piece all ports open into is the vacuum. Without ports it is the one enclosed piece.
//!
//! Refused rather than guessed: a leak (naming the opening it goes out through where covering the
//! metal's other openings shows it), ports that do not connect, a way out of the region at a
//! picked face that no port names, metal that overlaps, and another body of the design inside the
//! vacuum (a dielectric).
//!
//! It is built from the bodies as they are when it is applied (defeatured, partitioned,
//! midsurfaced; before face merges and splits), again whenever the design is opened. A metal body
//! that partitions cut stands for its cells. A region that fails is listed in [`Design::errors`]
//! (feature `em region <name>`) and makes no body; the others still apply. What the metal gives,
//! a vacuum or a refusal, is kept while the metal is the same; the design's other bodies are
//! looked at again when they change.
//!
//! **Names.** A port's face is `region:<region>:port<N>`, every other face `region:<region>:wall`,
//! whichever metal it is on ([`EmRegionReport::walls`] counts them by body). Several faces of one
//! name are `…#0`, `…#1`, … ordered by centroid, which a set naming the base selects together. What
//! a face lies on follows the history the kernel records of each boolean; where it records none,
//! it is found by surface. A face that is neither a port nor a wall is an error.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use fieldcraft_model::em_regions::{MAX_EM_METALS, MAX_EM_REGIONS};
use fieldcraft_model::{EmFace, EmPort, EmRegion, EmShape};
use solidcore_record::{Loop2, Plane, Region2, Seg2, Vec2};
use solidcraft_geom::{Aabb2, Aabb3, Loop2Geom, PlaneGeom, Region2Geom, Seg2Geom, Vec2Geom, Vec3Geom};
use solidcraft_kernel::history::{FaceOrigin, History};
use solidcraft_kernel::{Body, BoolOp, KernelError, guard};

use crate::partition::{Faces, MATCH_TOLERANCE, dot, lexical, number_pieces, same_surface, vec3};
use crate::{Design, Error, Face, FaceSurface, FeatureError, LINEAR_TOLERANCE, Result, Shape, same_body, weighted_centres, xyz};

/// Most faces the metal of one region has in all.
const MAX_FACES: usize = 50_000;
/// Most openings of one face, and most boundary segments of one opening.
const MAX_OPENINGS: usize = 1024;
const MAX_SEGMENTS: usize = 4096;
/// Most booleans one region runs to be made, and most to compare it with the other bodies.
const MAX_BOOLEANS: usize = 2048;
/// Most pieces the space around the metal falls into.
const MAX_PIECES: usize = 4096;
/// Most faces covered to find where a region leaks.
const MAX_COVERS: usize = 128;
/// Most openings, pieces or gaps a message lists.
const MAX_LISTED: usize = 64;

/// Points this close, relative to the size of what they belong to, are one: the crate's own
/// tolerance for a face on a plane ([`crate::partition`]) and for one surface
/// ([`crate::virtual_faces`]), well above the round-off of coordinates written to a STEP file.
const SAME_POINT: f64 = 1e-6; // unit-factors: relative to a size
/// A cover plate's thickness, relative to its face's extent: thin, and far above every tolerance.
const PLATE: f64 = 1e-2;
/// The clearance of the box around the metal and its plates, relative to their extent.
const MARGIN: f64 = 0.25;
/// Chord tolerance of an outline's polyline, relative to its extent.
const CHORD: f64 = 1e-4;
/// Gaps between metal bodies below this fraction of the largest one's size are listed with a leak.
const GAP: f64 = 2e-2;

/// One inner loop of a planar face.
#[derive(Debug, Clone, PartialEq)]
pub struct Opening {
    /// Its area centroid.
    pub centre: [f64; 3],
    /// The face's outward normal.
    pub normal: [f64; 3],
    pub area: f64,
    /// Its broad and narrow extent: the sides of a rectangle, however it lies in the plane; a
    /// circle's diameter twice; else the sides of the smallest rectangle around it.
    pub size: [f64; 2],
    /// It has four straight sides at right angles.
    pub rectangle: bool,
}

/// A port as built.
#[derive(Debug, Clone, PartialEq)]
pub struct EmPortReport {
    pub port: u32,
    /// The body its face is on: the cell, for a metal body that partitions cut.
    pub body: String,
    pub face: String,
    /// The port as it is: the opening of the face less the metal of other bodies that stands in it
    /// (a pipe's end in a flange's hole, a coaxial line's inner conductor).
    pub opening: Opening,
}

/// What a region made ([`Design::em_regions`]).
#[derive(Debug, Clone, PartialEq)]
pub struct EmRegionReport {
    pub name: String,
    /// In the order the region gives them.
    pub ports: Vec<EmPortReport>,
    /// Each metal body as the region names it, and how many wall faces it gives (0: it does not
    /// touch the vacuum); a face that is several bodies' counts for each.
    pub walls: Vec<(String, usize)>,
    /// Its volume (mm³).
    pub volume: f64,
}

/// What a region's metal gives: its vacuum, or why there is none. It depends on the request and the
/// metal alone.
#[derive(Debug)]
struct Made {
    request: EmRegion,
    /// The bodies its metal stood for.
    metal: Vec<Shape>,
    vacuum: std::result::Result<(Shape, EmRegionReport), String>,
}

/// A region as last asked for.
#[derive(Debug, Clone)]
pub(crate) struct Built {
    made: Arc<Made>,
    /// The design's other bodies its vacuum was compared with, by name, and whether each shares
    /// space with it.
    beside: BTreeMap<String, (Body, bool)>,
}

impl Built {
    /// Region `r` of `metal`, from `before` when it was made of the same metal. A cancelled job is
    /// an error, kept nowhere.
    fn of(r: &EmRegion, metal: Vec<(&Shape, usize)>, before: &[Built]) -> Result<Built> {
        let same =
            |b: &&Built| b.made.request == *r && b.made.metal.len() == metal.len() && b.made.metal.iter().zip(&metal).all(|(a, (b, _))| a.same_as(b));
        if let Some(b) = before.iter().find(same) {
            return Ok(b.clone());
        }
        let shapes = metal.iter().map(|(s, _)| (*s).clone()).collect();
        let vacuum = match build(r, metal) {
            Err(e @ Error::Model(_)) => return Err(e),
            made => made.map_err(|e| e.to_string()),
        };
        Ok(Built { made: Arc::new(Made { request: r.clone(), metal: shapes, vacuum }), beside: BTreeMap::new() })
    }

    /// Refuse a body of `design` that is not metal and lies in the vacuum.
    fn check_beside(&mut self, design: &Design) -> Result<()> {
        let Ok((vacuum, _)) = &self.made.vacuum else { return Ok(()) };
        let metal: BTreeSet<&str> = self.made.metal.iter().map(|m| m.name.as_str()).collect();
        let others: Vec<&Shape> = design.bodies.iter().filter(|b| !metal.contains(b.name.as_str())).collect();
        let names: BTreeSet<&str> = others.iter().map(|b| b.name.as_str()).collect();
        self.beside.retain(|name, _| names.contains(name.as_str()));
        let mut work = Work { left: MAX_BOOLEANS };
        for b in others {
            fieldcraft_model::progress::check()?;
            let exact = guard("em region", || Ok(!(b.body.is_mesh() || b.body.is_surface())))?;
            let shares = match self.beside.get(&b.name) {
                Some((body, shares)) if same_body(body, &b.body) => *shares,
                _ => {
                    let shares = if exact {
                        work.overlap(&vacuum.body, &b.body)?
                    } else {
                        guard("em region", || Ok(vacuum.body.exact_bounds()?.meets(&b.body.exact_bounds()?)))?
                    };
                    self.beside.insert(b.name.clone(), (b.body.clone(), shares));
                    shares
                }
            };
            if shares {
                let what = if !exact {
                    "is a surface or a mesh beside or inside the region, and whether it lies in the vacuum is not checked: add it to the metal as a solid, or take it out of the design"
                } else if design.regions.iter().any(|r| r.name == b.name) {
                    "is the vacuum of another region that shares space with this one"
                } else {
                    "is a body inside the region (a dielectric), and a region is all vacuum: add it to the metal if it is metal, or take it out of the design"
                };
                return Err(Error::Unsupported(format!("body `{}` {what}", b.name)));
            }
        }
        Ok(())
    }
}

/// The name of port `port`'s face on region `region`.
pub fn port_face_name(region: &str, port: u32) -> String {
    format!("region:{region}:port{port}")
}

/// The name the walls of region `region` share: its faces that are no port.
pub fn wall_face_name(region: &str) -> String {
    format!("region:{region}:wall")
}

impl Design {
    /// What the model's EM regions made, in order.
    pub fn em_regions(&self) -> &[EmRegionReport] {
        &self.regions
    }

    /// What tells the body region `region` made from another shape; `None` when it made none.
    pub fn em_shape(&self, region: &str) -> Result<Option<EmShape>> {
        let (Some(made), Some(shape)) = (self.regions.iter().find(|r| r.name == region), self.body(region)) else { return Ok(None) };
        let m = shape.measure()?;
        let mesh = shape.tessellate((shape.size()? * crate::EDGE_TOLERANCE).max(1e-4))?;
        let count = shape.faces().len();
        // The fractional parts of the multiples of the golden ratio: no symmetry of a face keeps them.
        let uneven = |i: usize| 0.5 + (i as f64 * 0.618_033_988_749_894_9).fract();
        let faces = weighted_centres(&mesh, count, &|_| 1.0).into_iter().zip(weighted_centres(&mesh, count, &uneven));
        Ok(Some(EmShape {
            bounds: [m.bbox_min, m.bbox_max],
            volume: m.volume,
            area: m.area,
            centroid: m.centroid,
            faces: faces
                .map(|(even, uneven)| {
                    let ((centre, area), (mark, _)) = (even.unwrap_or_default(), uneven.unwrap_or_default());
                    EmFace { centre, area, mark }
                })
                .collect(),
            ports: made.ports.iter().map(|p| p.opening.centre).collect(),
        }))
    }

    /// The openings (inner loops) of planar face `face` of body `body` (or of the cell of it that
    /// has the face), the largest first; none for a planar face without holes. A face that is not
    /// planar, is several faces merged or was split is refused.
    pub fn openings(&self, body: &str, face: &str) -> Result<Vec<Opening>> {
        let shapes: Vec<&Shape> = resolve(self, body)?;
        let (shape, brep) = pick(&shapes, body, face)?;
        let seen = read_face(shape, brep)?.ok_or_else(|| not_planar(&shape.name, face))?;
        Ok(seen.holes.into_iter().map(|h| h.opening).collect())
    }

    /// The design with a body for each of `regions` added after its bodies (they replace any
    /// applied before): from its bodies as they are, so after the partitions and midsurfaces and
    /// before the face merges and splits. One that fails is listed in [`Design::errors`] (feature
    /// `em region <name>`) and makes no body; the rest still apply.
    pub fn with_em_regions(mut self, regions: &[EmRegion]) -> Result<Design> {
        if regions.len() > MAX_EM_REGIONS {
            return Err(Error::Invalid(format!("a design takes at most {MAX_EM_REGIONS} em regions")));
        }
        for old in std::mem::take(&mut self.regions) {
            self.bodies.retain(|b| b.name != old.name);
        }
        self.errors.retain(|e| !e.feature.starts_with("em region "));
        let before = std::mem::take(&mut self.built_regions);
        if regions.is_empty() {
            return Ok(self);
        }
        let mut made = Vec::with_capacity(regions.len());
        fieldcraft_model::progress::stage("EM regions", Some(regions.len() as f64), "regions");
        for (k, r) in regions.iter().enumerate() {
            fieldcraft_model::progress::count(k as f64);
            fieldcraft_model::progress::check()?;
            let refused = |message: String| FeatureError {
                feature: format!("em region {}", r.name),
                message,
                bodies: r.metal.iter().take(MAX_EM_METALS).cloned().collect(),
            };
            let mut built = match check_request(&self, r).and_then(|metal| Built::of(r, metal, &before)) {
                Ok(built) => built,
                Err(e @ Error::Model(_)) => return Err(e),
                Err(e) => {
                    self.errors.push(refused(e.to_string()));
                    continue;
                }
            };
            let beside = match built.check_beside(&self) {
                Err(e @ Error::Model(_)) => return Err(e),
                beside => beside.map_err(|e| e.to_string()),
            };
            match (&built.made.vacuum, beside) {
                (Ok((shape, report)), Ok(())) => {
                    self.bodies.push(shape.clone());
                    self.regions.push(report.clone());
                }
                (Err(why), _) => self.errors.push(refused(why.clone())),
                (_, Err(why)) => self.errors.push(refused(why)),
            }
            made.push(built);
        }
        self.built_regions = Arc::new(made);
        Ok(self)
    }
}

/// The unit of a message's numbers, the geometry frame's own. Whoever shows a message converts them
/// (`units::kernel_text` in the engine), which reads `N mm`, `A × B mm`, `(x, y, z) mm` and `N mm³`.
const UNIT: &str = "mm";

/// A length or coordinate in a message ([`UNIT`]), without trailing zeros.
fn number(v: f64) -> String {
    let s = format!("{v:.4}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" { "0".into() } else { s.to_string() }
}

fn place(p: [f64; 3]) -> String {
    format!("({}, {}, {}) {UNIT}", number(p[0]), number(p[1]), number(p[2]))
}

/// An opening in a message: its size, shape and centre.
fn describe(o: &Opening) -> String {
    let kind = if o.rectangle { "a rectangle" } else { "not a rectangle" };
    format!("{} × {} {UNIT} ({kind}) at {}", number(o.size[0]), number(o.size[1]), place(o.centre))
}

fn listed(items: Vec<String>) -> String {
    let more = items.len().saturating_sub(MAX_LISTED);
    let mut out = items.into_iter().take(MAX_LISTED).collect::<Vec<_>>().join("; ");
    if more > 0 {
        out.push_str(&format!("; and {more} more"));
    }
    out
}

fn not_planar(body: &str, face: &str) -> Error {
    Error::Invalid(format!("face `{face}` of body `{body}` is not planar: a port is an opening in a planar face"))
}

/// The current bodies `name` stands for: itself, or the cells partitions cut it into.
fn resolve<'a>(design: &'a Design, name: &str) -> Result<Vec<&'a Shape>> {
    if let Some(b) = design.body(name) {
        return Ok(vec![b]);
    }
    let cell = |b: &&Shape| {
        b.name.strip_prefix(name).and_then(|r| r.strip_prefix('/')).is_some_and(|r| r.split('/').all(fieldcraft_model::virtual_faces::cell_like))
    };
    let cells: Vec<&Shape> = design.bodies.iter().filter(cell).collect();
    match cells.is_empty() {
        false => Ok(cells),
        true if design.midsurface_stands_for(name) => {
            Err(Error::Invalid(format!("body `{name}` is a surface now (a midsurface stands for it): the region needs the solid")))
        }
        true => Err(Error::Invalid(format!("no body `{name}`"))),
    }
}

/// The one of `shapes` (what `body` stands for) with face `face`, and that face's B-rep index.
fn pick<'a>(shapes: &[&'a Shape], body: &str, face: &str) -> Result<(&'a Shape, usize)> {
    let found: Vec<(&Shape, u32)> = shapes.iter().flat_map(|s| s.faces_named(face).into_iter().map(move |f| (*s, f))).collect();
    let (shape, f) = match found.as_slice() {
        [] => return Err(Error::Invalid(format!("body `{body}` has no face `{face}`"))),
        [one] => *one,
        several => {
            let pieces = several.iter().map(|(s, f)| format!("`{}` of `{}`", s.face_label(*f), s.name)).collect();
            return Err(Error::Invalid(format!(
                "face `{face}` of body `{body}` was cut into {} pieces ({}): a port's face must be whole around its opening; move the partition, or pick the piece the opening is in",
                several.len(),
                listed(pieces)
            )));
        }
    };
    if shape.cuts.iter().any(|c| c.faces().0 == f || c.faces().1 == f) {
        return Err(Error::Invalid(format!("face `{face}` of body `{}` is a side of a split face: a port needs the whole face", shape.name)));
    }
    if shape.face_map.is_empty() {
        return Ok((shape, f as usize));
    }
    let mut brep = shape.face_map.iter().enumerate().filter(|(_, v)| **v == f).map(|(i, _)| i);
    match (brep.next(), brep.next()) {
        (Some(i), None) => Ok((shape, i)),
        _ => Err(Error::Invalid(format!("face `{face}` of body `{}` is several faces merged into one: a port needs one face", shape.name))),
    }
}

/// An inner loop of a planar face, in the face's plane.
#[derive(Debug, Clone)]
struct HoleLoop {
    outline: Loop2,
    opening: Opening,
}

/// A planar face as its openings need it.
#[derive(Debug, Clone)]
struct Seen {
    /// Through the face, its normal outward.
    plane: Plane,
    outers: Vec<Loop2>,
    /// The largest first.
    holes: Vec<HoleLoop>,
    /// The diagonal of the outer outline's extent.
    extent: f64,
    /// Points of the face are on its plane within this.
    tol: f64,
}

impl Seen {
    /// The hole `p` (in the plane's coordinates) is in.
    fn hole_at(&self, p: Vec2) -> Option<usize> {
        self.holes.iter().position(|h| h.outline.contains(p))
    }

    fn openings(&self) -> impl Iterator<Item = &Opening> {
        self.holes.iter().map(|h| &h.opening)
    }
}

/// B-rep face `face` of `shape`, read exactly; `None` when it is not planar.
fn read_face(shape: &Shape, face: usize) -> Result<Option<Seen>> {
    let tol = (shape.size()? * SAME_POINT).max(LINEAR_TOLERANCE);
    let read = guard("openings", || {
        let Some(solidcraft_kernel::FaceSurface::Plane { normal, point }) = solidcraft_kernel::face_surface(&shape.body, face) else {
            return Ok(None);
        };
        let Some(plane) = Plane::from_normal(point, normal.vec()) else { return Ok(None) };
        // The surface's normal is the outward one; should the reading of the face disagree, it is
        // read again from its other side.
        for plane in [plane, plane.flipped(false)] {
            let on = solidcraft_kernel::planar_faces_on(&shape.body, &plane, tol)?;
            match on.into_iter().find(|f| f.face == face) {
                Some(f) if f.outward.dot(plane.normal()) > 0.0 => return Ok(Some((plane, f.regions))),
                Some(_) => {}
                None => break,
            }
        }
        Err(KernelError::Failed(format!("face {face} is not read on its own plane")))
    })?;
    let Some((plane, regions)) = read else { return Ok(None) };
    let loops: usize = regions.iter().map(|r| r.holes.len()).sum();
    if loops > MAX_OPENINGS || regions.iter().flat_map(Region2::loops).any(|l| l.segs.len() > MAX_SEGMENTS) {
        return Err(Error::Invalid(format!(
            "face `{}` of body `{}` has more than {MAX_OPENINGS} openings, or an outline of more than {MAX_SEGMENTS} pieces",
            label(shape, face),
            shape.name
        )));
    }
    let extent = regions.iter().map(|r| bounds(&r.outer)).fold(Aabb2::EMPTY, |a, b| a.union(&b)).diagonal();
    if !(extent > 0.0 && extent.is_finite()) {
        return Err(Error::Failed(format!("face `{}` of body `{}` has no outline", label(shape, face), shape.name)));
    }
    let mut holes = Vec::with_capacity(loops);
    let mut outers = Vec::with_capacity(regions.len());
    for r in regions {
        outers.push(r.outer);
        for outline in r.holes {
            let opening = guard("openings", || Ok(measure_opening(&outline, &plane)))?;
            holes.push(HoleLoop { outline, opening });
        }
    }
    // The largest first; equal ones by place. Areas are compared on a grid, so that equal holes
    // are not ordered by round-off.
    let area = |h: &HoleLoop| (h.opening.area / (extent * extent * SAME_POINT)).round();
    holes.sort_by(|a, b| area(b).total_cmp(&area(a)).then_with(|| lexical(&a.opening.centre, &b.opening.centre, extent)));
    Ok(Some(Seen { plane, outers, holes, extent, tol }))
}

fn label(shape: &Shape, brep: usize) -> String {
    let v = if shape.face_map.is_empty() { u32::try_from(brep).ok() } else { shape.face_map.get(brep).copied() };
    v.map_or_else(|| brep.to_string(), |v| shape.face_label(v))
}

fn bounds(outline: &Loop2) -> Aabb2 {
    outline.segs.iter().map(Seg2Geom::bounds).fold(Aabb2::EMPTY, |a, b| a.union(&b))
}

/// What an inner loop of a face in `plane` measures.
fn measure_opening(outline: &Loop2, plane: &Plane) -> Opening {
    let extent = bounds(outline).diagonal();
    let tol = (extent * SAME_POINT).max(2.0 * LINEAR_TOLERANCE);
    let sides = rectangle(outline, tol);
    let size = sides.or_else(|| circle(outline, tol)).unwrap_or_else(|| smallest_box(&outline.polyline((extent * CHORD).max(LINEAR_TOLERANCE))));
    Opening {
        centre: xyz(plane.to_world(outline.centroid())),
        normal: xyz(plane.normal()),
        area: outline.signed_area().abs(),
        size,
        rectangle: sides.is_some(),
    }
}

/// The sides (longer first) of a loop that is a rectangle: straight pieces, those along one side
/// taken together, with four corners that are a rectangle's within `tol`. A parallelogram's
/// diagonals halve each other and a rectangle's are equal, so both are asked of the corners as
/// distances: the angle a side may be off is then `tol` over its length.
fn rectangle(outline: &Loop2, tol: f64) -> Option<[f64; 2]> {
    let mut points: Vec<Vec2> = Vec::with_capacity(outline.segs.len());
    for s in &outline.segs {
        let Seg2::Line { a, b } = s else { return None };
        if a.dist(*b) > tol {
            points.push(*a);
        }
    }
    let n = points.len();
    let at = |i: usize| points.get(i % n.max(1)).copied();
    // A point within `tol` of the chord between its neighbours is no corner.
    let mut corners = Vec::with_capacity(4);
    for i in 0..n {
        let (p, q, r) = (at(i + n - 1)?, at(i)?, at(i + 1)?);
        let along = r - p;
        let off = if along.len() > tol { (q - p).cross(along).abs() / along.len() } else { q.dist(p) };
        if off > tol || (q - p).dot(r - q) < 0.0 {
            corners.push(q);
        }
    }
    let [a, b, c, d] = corners.as_slice() else { return None };
    let halved = ((*a + *c) - (*b + *d)).len() <= 2.0 * tol;
    let equal = (a.dist(*c) - b.dist(*d)).abs() <= 2.0 * tol;
    if !(halved && equal) {
        return None;
    }
    let (u, v) = (0.5 * (a.dist(*b) + c.dist(*d)), 0.5 * (b.dist(*c) + d.dist(*a)));
    Some([u.max(v), u.min(v)])
}

/// The diameter, twice, of a loop that is one circle's arcs.
fn circle(outline: &Loop2, tol: f64) -> Option<[f64; 2]> {
    let mut found: Option<(Vec2, f64)> = None;
    for s in &outline.segs {
        let Seg2::Arc { center, radius, .. } = s else { return None };
        let (c, r) = *found.get_or_insert((*center, *radius));
        if c.dist(*center) > tol || (r - radius).abs() > tol {
            return None;
        }
    }
    found.map(|(_, r)| [2.0 * r, 2.0 * r])
}

/// The sides (longer first) of the rectangle of least area around `points`: one of its sides lies
/// along an edge of their convex hull (H. Freeman, R. Shapira, *Determining the minimum-area
/// encasing rectangle for an arbitrary closed curve*, Comm. ACM 18(7):409–413, 1975).
fn smallest_box(points: &[Vec2]) -> [f64; 2] {
    let hull = convex_hull(points);
    let mut best: Option<(f64, [f64; 2])> = None;
    for (i, p) in hull.iter().enumerate() {
        let Some(q) = hull.get((i + 1) % hull.len()) else { continue };
        let d = *q - *p;
        let l = d.len();
        if !(l > 0.0) {
            continue;
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for r in &hull {
            let r = *r - *p;
            for (k, x) in [r.dot(d) / l, d.cross(r) / l].into_iter().enumerate() {
                lo[k] = lo[k].min(x);
                hi[k] = hi[k].max(x);
            }
        }
        let (u, v) = (hi[0] - lo[0], hi[1] - lo[1]);
        if best.is_none_or(|(a, _)| u * v < a) {
            best = Some((u * v, [u.max(v), u.min(v)]));
        }
    }
    best.map_or([0.0; 2], |b| b.1)
}

/// The convex hull, counter-clockwise (A. M. Andrew, *Another efficient algorithm for convex hulls
/// in two dimensions*, Information Processing Letters 9(5):216–219, 1979). It only measures an
/// extent, so round-off in a turn moves the result by no more.
fn convex_hull(points: &[Vec2]) -> Vec<Vec2> {
    let mut sorted: Vec<Vec2> = points.iter().copied().filter(|p| p.x.is_finite() && p.y.is_finite()).collect();
    sorted.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    sorted.dedup();
    let chain = |points: &mut dyn Iterator<Item = Vec2>| {
        let mut out: Vec<Vec2> = Vec::new();
        for p in points {
            while let [.., a, b] = out.as_slice() {
                if (*b - *a).cross(p - *b) > 0.0 {
                    break;
                }
                out.pop();
            }
            out.push(p);
        }
        out.pop();
        out
    };
    let mut hull = chain(&mut sorted.iter().copied());
    hull.extend(chain(&mut sorted.iter().rev().copied()));
    hull
}

/// A side of a cover plate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Side {
    /// On the face it covers.
    Bottom,
    Top,
    Rim,
}

/// What a face of the space around the metal came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Source {
    /// The box around it all.
    Box,
    /// A face of a metal body (the index of its name in the region).
    Metal(usize),
    Plate(usize, Side),
}

/// A body and what each of its faces came from.
#[derive(Debug, Clone)]
struct Traced {
    body: Body,
    from: Vec<BTreeSet<Source>>,
    /// The kernel recorded every step to it.
    exact: bool,
}

/// `history`'s origin faces of each face of a result, as (operand, face); `None` when it does not
/// describe `faces` faces made from `operands` bodies' faces alone.
fn origins(history: Option<&History>, faces: usize, operands: usize) -> Option<Vec<Vec<(usize, usize)>>> {
    let h = history.filter(|h| h.operands == operands && h.faces.len() == faces)?;
    h.faces
        .iter()
        .map(|f| {
            let from: Option<Vec<(usize, usize)>> = f
                .origins
                .iter()
                .map(|o| match *o {
                    FaceOrigin::Face { operand, face } => Some((operand, face)),
                    _ => None,
                })
                .collect();
            from.filter(|v| !v.is_empty())
        })
        .collect()
}

/// A body of the kernel's as a shape, for what is defined on shapes.
fn bare(body: &Body) -> Shape {
    Shape { name: String::new(), body: body.clone(), faces: Vec::new(), face_map: Vec::new(), cuts: Vec::new(), color: None }
}

/// The same surface seen from its other side.
fn reversed(s: Option<FaceSurface>) -> Option<FaceSurface> {
    match s {
        Some(FaceSurface::Plane { normal, point }) => Some(FaceSurface::Plane { normal: normal.map(|x| -x), point }),
        other => other,
    }
}

/// What each face of `result` came from, by its geometry, for a kernel that recorded no history:
/// the nearest face of an operand on the same surface. `operands` are bodies with their faces'
/// sources, and whether the result has them inside out (the tool of a cut). A face that is on no
/// operand's is an error.
fn by_geometry(result: &Body, operands: &[(&Body, &[BTreeSet<Source>], bool)]) -> Result<Vec<BTreeSet<Source>>> {
    let own = bare(result);
    let tol = (own.size()? * MATCH_TOLERANCE).max(1e-4);
    let own_faces = Faces::of(&own, tol)?;
    let (probes, _) = own_faces.probes(own_faces.surfaces.len());
    let faces: Vec<(Faces, &[BTreeSet<Source>], bool)> =
        operands.iter().map(|(b, from, inside_out)| Ok((Faces::of(&bare(b), tol)?, *from, *inside_out))).collect::<Result<_>>()?;
    let near = (own.size()? * SAME_POINT).max(2.0 * LINEAR_TOLERANCE);
    own_faces
        .surfaces
        .iter()
        .zip(&probes)
        .map(|(surface, (area, p))| {
            let mut best: Option<(f64, &BTreeSet<Source>)> = None;
            for (f, from, inside_out) in &faces {
                let surface = if *inside_out { reversed(*surface) } else { *surface };
                let same = |k: usize| same_surface(surface, f.surfaces.get(k).copied().flatten(), near);
                if let Some((d, k)) = f.nearest_with_distance(*p, same)
                    && let Some(from) = from.get(k)
                    && best.is_none_or(|(b, _)| d < b)
                {
                    best = Some((d, from));
                }
            }
            // Two tessellations of one curved face are apart by the tolerance of each.
            match best.filter(|(d, _)| *area > 0.0 && *d <= 2.0 * tol) {
                Some((_, from)) => Ok(from.clone()),
                None => Err(Error::Failed("a face of the region comes from no face of the metal or its ports".into())),
            }
        })
        .collect()
}

/// `body`, made from `operands` (as [`by_geometry`] takes them), with what its faces came from: by
/// the history the kernel recorded, else by their geometry. `exact`: so were the operands'.
fn traced(body: Body, operands: &[(&Body, &[BTreeSet<Source>], bool)], exact: bool) -> Result<Traced> {
    let faces = guard("em region", || Ok(origins(body.history(), body.face_count(), operands.len())))?;
    let source = |&(operand, face): &(usize, usize)| operands.get(operand)?.1.get(face);
    let from: Option<Vec<BTreeSet<Source>>> = faces.and_then(|faces| {
        faces.iter().map(|of| Some(of.iter().map(source).collect::<Option<Vec<_>>>()?.into_iter().flatten().copied().collect())).collect()
    });
    match from {
        Some(from) => Ok(Traced { body, from, exact }),
        None => {
            let from = by_geometry(&body, operands)?;
            Ok(Traced { body, from, exact: false })
        }
    }
}

/// The kernel work of one region, counted.
struct Work {
    left: usize,
}

impl Work {
    fn boolean(&mut self, a: &Body, b: &Body, op: BoolOp) -> Result<Option<Body>> {
        fieldcraft_model::progress::check()?;
        self.left = self
            .left
            .checked_sub(1)
            .ok_or_else(|| Error::Invalid(format!("the region needs more than {MAX_BOOLEANS} boolean operations: give fewer metal bodies")))?;
        Ok(guard("em region", || solidcraft_kernel::boolean(a, b, op))?)
    }

    /// `space` less `tool`, whose faces came from `from`.
    fn cut(&mut self, space: &Traced, tool: &Body, from: &[BTreeSet<Source>]) -> Result<Traced> {
        let body =
            self.boolean(&space.body, tool, BoolOp::Cut)?.ok_or_else(|| Error::Failed("the metal leaves no space in the box around it".into()))?;
        traced(body, &[(&space.body, &space.from, false), (tool, from, true)], space.exact)
    }

    /// Whether `a` and `b` share volume; bodies that touch do not. What they share is no volume
    /// when it is thinner, on average, than the distance at which points are taken for one.
    fn overlap(&mut self, a: &Body, b: &Body) -> Result<bool> {
        let (common, size) = guard("em region", || Ok((a.exact_bounds()?.intersection(&b.exact_bounds()?), a.size().min(b.size()))))?;
        let thin = (size * SAME_POINT).max(2.0 * LINEAR_TOLERANCE);
        let across = common.size();
        // Nothing in a box is thicker than the box (nor is anything in an empty one).
        if across.x.min(across.y).min(across.z) <= thin {
            return Ok(false);
        }
        let Some(common) = self.boolean(a, b, BoolOp::Intersect)? else { return Ok(false) };
        let m = guard("em region", || solidcraft_kernel::measure(&common))?;
        // A slab's volume is half its area times its thickness.
        Ok(2.0 * m.volume.abs() > thin * m.area)
    }
}

/// The pieces of `space`.
fn pieces(space: &Traced) -> Result<Vec<Traced>> {
    fieldcraft_model::progress::check()?;
    let lumps = guard("em region", || space.body.lumps())?;
    if lumps.len() > MAX_PIECES {
        return Err(Error::Invalid(format!("the metal divides the space into more than {MAX_PIECES} pieces")));
    }
    if lumps.len() < 2 {
        return Ok(vec![space.clone()]);
    }
    lumps.into_iter().map(|body| traced(body, &[(&space.body, &space.from, false)], space.exact)).collect()
}

impl Traced {
    /// It reaches the box around the metal.
    fn outside(&self) -> bool {
        self.from.iter().any(|f| f.contains(&Source::Box))
    }

    /// Its faces on `side` of plate `plate`, as regions in the plane of the plate's face.
    fn on_plate(&self, plate: usize, seen: &Seen, side: Side, thickness: f64) -> Result<Vec<(usize, Region2)>> {
        let mine = |f: usize| self.from.get(f).is_some_and(|s| s.contains(&Source::Plate(plate, side)));
        if !(0..self.from.len()).any(mine) {
            return Ok(Vec::new());
        }
        let plane = if side == Side::Top { seen.plane.offset(thickness) } else { seen.plane };
        let on = guard("em region", || solidcraft_kernel::planar_faces_on(&self.body, &plane, seen.tol))?;
        Ok(on.into_iter().filter(|f| mine(f.face)).flat_map(|f| f.regions.into_iter().map(move |r| (f.face, r))).collect())
    }

    /// Its faces on the bottom of plate `plate`, each with the opening it lies in.
    fn behind(&self, plate: usize, seen: &Seen) -> Result<Vec<(usize, Option<usize>)>> {
        let on = self.on_plate(plate, seen, Side::Bottom, 0.0)?;
        guard("em region", || Ok(on.iter().map(|(f, r)| (*f, seen.hole_at(r.interior_point()))).collect())).map_err(Error::from)
    }
}

/// A face covered.
struct Plate {
    /// The metal shape and its B-rep face.
    shape: usize,
    face: usize,
    seen: Seen,
    /// The cover (a body per outer outline of the face), and the side of it each face is.
    covers: Vec<(Body, Vec<Side>)>,
    thickness: f64,
}

/// The cover over B-rep face `face` of metal shape `shape`.
fn cover(shape: usize, face: usize, seen: Seen) -> Result<Plate> {
    let thickness = (seen.extent * PLATE).max(100.0 * LINEAR_TOLERANCE);
    let outlines: Vec<Region2> = seen.outers.iter().map(|o| Region2 { outer: o.clone(), holes: Vec::new() }).collect();
    let bodies = guard("em region", || solidcraft_kernel::extrude(&seen.plane, &outlines, 0.0, thickness))?;
    if bodies.is_empty() {
        return Err(Error::Failed("the kernel made no cover over the face".into()));
    }
    let n = xyz(seen.plane.normal());
    // Its ends are the only faces along the normal: the rim is swept along it.
    let side = |s: Option<FaceSurface>| match s {
        Some(FaceSurface::Plane { normal, .. }) if dot(normal, n) < -0.5 => Side::Bottom,
        Some(FaceSurface::Plane { normal, .. }) if dot(normal, n) > 0.5 => Side::Top,
        _ => Side::Rim,
    };
    let covers = bodies
        .into_iter()
        .map(|body| {
            let sides = bare(&body).brep_face_surfaces()?.into_iter().map(side).collect();
            Ok((body, sides))
        })
        .collect::<Result<_>>()?;
    Ok(Plate { shape, face, seen, covers, thickness })
}

/// A region being built: its metal, and the space around it.
struct Site<'a> {
    region: &'a EmRegion,
    /// The metal bodies, cells by themselves, and the index of the name in the region each is of.
    metal: Vec<(&'a Shape, usize)>,
    work: Work,
}

/// What a port asks for: its face's plate and the opening a point names.
struct Asked<'a> {
    port: &'a EmPort,
    plate: usize,
    given: Option<usize>,
}

/// The vacuum of region `r` of `metal`, and its report.
fn build(r: &EmRegion, metal: Vec<(&Shape, usize)>) -> Result<(Shape, EmRegionReport)> {
    let mut site = Site { region: r, metal, work: Work { left: MAX_BOOLEANS } };
    site.check_kinds()?;
    let (plates, asked) = site.plates()?;
    site.check_sound()?;
    let mut space = site.space(&plates)?;
    for (i, p) in plates.iter().enumerate() {
        space = site.covered(space, p, i)?;
    }
    let lumps = pieces(&space)?;
    let (vacuum, chosen) = if asked.is_empty() { (site.cavity(&lumps)?, Vec::new()) } else { site.choose(&plates, &asked, &space, &lumps)? };
    let vacuum = lumps.get(vacuum).ok_or_else(|| Error::Failed("a piece of the space went missing".into()))?;
    let (shape, walls) = site.named(vacuum, &plates, &asked, &chosen)?;
    let volume = shape.measure()?.volume;
    let ports = asked
        .iter()
        .zip(&chosen)
        .filter_map(|(a, &hole)| {
            let plate = plates.get(a.plate)?;
            let shape = site.metal.get(plate.shape)?.0;
            Some(clear_opening(vacuum, a.plate, &plate.seen, hole).map(|opening| EmPortReport {
                port: a.port.port,
                body: shape.name.clone(),
                face: label(shape, plate.face),
                opening,
            }))
        })
        .collect::<Result<_>>()?;
    let walls = r.metal.iter().cloned().zip(walls).collect();
    Ok((shape, EmRegionReport { name: r.name.clone(), ports, walls, volume }))
}

/// Refuse a request that is wrong as it stands or that `design` does not fit; else its metal bodies.
fn check_request<'a>(design: &'a Design, r: &EmRegion) -> Result<Vec<(&'a Shape, usize)>> {
    let invalid = |m: String| Err(Error::Invalid(m));
    // An error of the model's own would stop the whole design, as a cancelled job does.
    r.validate().map_err(|e| {
        Error::Invalid(match e {
            fieldcraft_model::Error::Invalid(m) => m,
            other => other.to_string(),
        })
    })?;
    if design.body(&r.name).is_some() || design.source.iter().any(|b| b.name == r.name) {
        return invalid(format!("the design has a body `{}` already", r.name));
    }
    let mut metal: Vec<(&Shape, usize)> = Vec::with_capacity(r.metal.len());
    for (i, name) in r.metal.iter().enumerate() {
        for shape in resolve(design, name)? {
            if metal.iter().any(|(s, _)| s.name == shape.name) {
                return invalid(format!("metal body `{}` is listed twice", shape.name));
            }
            if design.regions.iter().any(|m| m.name == shape.name) {
                return invalid(format!("`{}` is the vacuum of another region, not metal", shape.name));
            }
            metal.push((shape, i));
        }
    }
    if metal.len() > MAX_EM_METALS {
        return invalid(format!("the partitions cut the metal into more than {MAX_EM_METALS} cells"));
    }
    Ok(metal)
}

impl<'a> Site<'a> {
    fn shape(&self, i: usize) -> Result<&'a Shape> {
        self.metal.get(i).map(|m| m.0).ok_or_else(|| Error::Failed("a metal body went missing".into()))
    }

    /// Exact solids, and not too many faces.
    fn check_kinds(&self) -> Result<()> {
        let mut faces = 0usize;
        for (shape, _) in &self.metal {
            fieldcraft_model::progress::check()?;
            let name = &shape.name;
            let (mesh, sheet, count) = guard("em region", || Ok((shape.body.is_mesh(), shape.body.is_surface(), shape.body.face_count())))?;
            if mesh || sheet {
                let what = if mesh { "a triangle mesh" } else { "a surface" };
                return Err(Error::Invalid(format!("metal body `{name}` is {what}: a region needs exact solids")));
            }
            faces = faces.saturating_add(count);
            if faces > MAX_FACES {
                return Err(Error::Invalid(format!("the metal has more than {MAX_FACES} faces")));
            }
        }
        Ok(())
    }

    /// Sound, and not in one another.
    fn check_sound(&mut self) -> Result<()> {
        for (shape, _) in &self.metal {
            fieldcraft_model::progress::check()?;
            if let Some(fault) = guard("em region", || Ok(shape.body.validity()))?.first() {
                return Err(Error::Invalid(format!("metal body `{}` is not a sound solid ({fault})", shape.name)));
            }
        }
        for i in 0..self.metal.len() {
            for j in i + 1..self.metal.len() {
                let (a, b) = (self.shape(i)?, self.shape(j)?);
                if self.work.overlap(&a.body, &b.body)? {
                    return Err(Error::Invalid(format!("metal bodies `{}` and `{}` overlap: they may touch, not share volume", a.name, b.name)));
                }
            }
        }
        Ok(())
    }

    /// The plates that cover the ports' faces (one per face), and what each port asks for.
    fn plates(&self) -> Result<(Vec<Plate>, Vec<Asked<'a>>)> {
        let mut plates: Vec<Plate> = Vec::new();
        let mut asked: Vec<Asked> = Vec::with_capacity(self.region.ports.len());
        for port in &self.region.ports {
            fieldcraft_model::progress::check()?;
            let n = port.port;
            let of = |e: Error| match e {
                Error::Invalid(m) => Error::Invalid(format!("port {n}: {m}")),
                Error::Failed(m) => Error::Failed(format!("port {n}: {m}")),
                other => other,
            };
            // What the metal body it names stands for.
            let named = |k: usize| self.region.metal.get(k).is_some_and(|m| *m == port.body);
            let shapes: Vec<&Shape> = self.metal.iter().filter(|(_, k)| named(*k)).map(|(s, _)| *s).collect();
            let (shape, face) = pick(&shapes, &port.body, &port.face).map_err(of)?;
            let at = self.metal.iter().position(|(s, _)| s.name == shape.name).ok_or_else(|| Error::Failed("a metal body went missing".into()))?;
            let plate = match plates.iter().position(|p| p.shape == at && p.face == face) {
                Some(i) => i,
                None => {
                    let seen = read_face(shape, face).map_err(of)?.ok_or_else(|| of(not_planar(&shape.name, &port.face)))?;
                    if seen.holes.is_empty() {
                        return Err(Error::Invalid(format!(
                            "port {n}: face `{}` of body `{}` has no opening: a port is a hole through a planar face, such as a flange's",
                            port.face, shape.name
                        )));
                    }
                    plates.push(cover(at, face, seen).map_err(of)?);
                    plates.len() - 1
                }
            };
            let given = match (port.opening, plates.get(plate)) {
                (Some(p), Some(plate)) => Some(named_opening(p, &plate.seen).map_err(of)?),
                _ => None,
            };
            asked.push(Asked { port, plate, given });
        }
        Ok((plates, asked))
    }

    /// A box around the metal and the plates, less the metal.
    fn space(&mut self, plates: &[Plate]) -> Result<Traced> {
        let mut around = Aabb3::EMPTY;
        let bodies = self.metal.iter().map(|(s, _)| &s.body).chain(plates.iter().flat_map(|p| p.covers.iter().map(|c| &c.0)));
        for body in bodies {
            around = around.union(&guard("em region", || body.exact_bounds())?);
        }
        let extent = around.diagonal();
        if !(extent > 0.0 && extent.is_finite()) {
            return Err(Error::Invalid("the metal has no extent".into()));
        }
        let around = around.inflated(extent * MARGIN);
        let body = guard("em region", || solidcraft_kernel::box_solid(around.min, around.max))?;
        let faces = guard("em region", || Ok(body.face_count()))?;
        let mut space = Traced { body, from: vec![BTreeSet::from([Source::Box]); faces], exact: true };
        for (shape, k) in self.metal.clone() {
            let faces = guard("em region", || Ok(shape.body.face_count()))?;
            space = self.work.cut(&space, &shape.body, &vec![BTreeSet::from([Source::Metal(k)]); faces]).map_err(|e| in_step(e, &shape.name))?;
        }
        Ok(space)
    }

    /// `space` less plate `index`.
    fn covered(&mut self, mut space: Traced, plate: &Plate, index: usize) -> Result<Traced> {
        let shape = self.shape(plate.shape)?;
        let from = |sides: &[Side]| sides.iter().map(|s| BTreeSet::from([Source::Plate(index, *s)])).collect::<Vec<_>>();
        for (body, sides) in &plate.covers {
            space = self
                .work
                .cut(&space, body, &from(sides))
                .map_err(|e| in_step(e, &format!("{}` at face `{}", shape.name, label(shape, plate.face))))?;
        }
        Ok(space)
    }

    /// The one enclosed piece of a region without ports.
    fn cavity(&self, lumps: &[Traced]) -> Result<usize> {
        let enclosed: Vec<usize> = (0..lumps.len()).filter(|&i| lumps.get(i).is_some_and(|l| !l.outside())).collect();
        match enclosed.as_slice() {
            [one] => Ok(*one),
            [] => {
                Err(Error::Invalid("the metal encloses no void: a region without ports is a closed cavity; give the faces its ports open in".into()))
            }
            several => {
                let voids = several.iter().filter_map(|&i| lumps.get(i)).map(void_at).collect::<Result<Vec<_>>>()?;
                Err(Error::Invalid(format!(
                    "the metal encloses {} separate voids and a region is one ({}): name only the metal around the one meant",
                    several.len(),
                    listed(voids)
                )))
            }
        }
    }

    /// The piece all ports open into, and the opening each port is.
    fn choose(&mut self, plates: &[Plate], asked: &[Asked], space: &Traced, lumps: &[Traced]) -> Result<(usize, Vec<usize>)> {
        // By plate and opening: the pieces behind it.
        let mut behind: Vec<Vec<BTreeSet<usize>>> = plates.iter().map(|p| vec![BTreeSet::new(); p.seen.holes.len()]).collect();
        for (l, lump) in lumps.iter().enumerate() {
            fieldcraft_model::progress::check()?;
            for (p, plate) in plates.iter().enumerate() {
                for (_, hole) in lump.behind(p, &plate.seen)? {
                    if let Some(pieces) = hole.and_then(|h| behind.get_mut(p)?.get_mut(h)) {
                        pieces.insert(l);
                    }
                }
            }
        }
        let enclosed = |l: usize| lumps.get(l).is_some_and(|l| !l.outside());
        let pieces_of = |p: usize, h: usize| behind.get(p).and_then(|b| b.get(h)).cloned().unwrap_or_default();
        // Each port's openings with an enclosed piece behind them, and that piece.
        let mut candidates: Vec<Vec<(usize, usize)>> = Vec::with_capacity(asked.len());
        for a in asked {
            let plate = plates.get(a.plate).ok_or_else(|| Error::Failed("a cover went missing".into()))?;
            let holes = a.given.map_or(0..plate.seen.holes.len(), |g| g..g + 1);
            let found: Vec<(usize, usize)> =
                holes.flat_map(|h| pieces_of(a.plate, h).into_iter().filter(|l| enclosed(*l)).map(move |l| (h, l))).collect();
            if found.is_empty() {
                // The largest one something lies behind (they are in that order).
                let mut holes = a.given.map_or(0..plate.seen.holes.len(), |g| g..g + 1);
                return Err(match holes.find(|&h| !pieces_of(a.plate, h).is_empty()) {
                    Some(h) => self.leak(plates, a, h, space),
                    None => Error::Invalid(format!(
                        "port {}: the opening of face `{}` of body `{}` is filled by other metal",
                        a.port.port, a.port.face, a.port.body
                    )),
                });
            }
            candidates.push(found);
        }
        let common: BTreeSet<usize> = (0..lumps.len()).filter(|l| candidates.iter().all(|c| c.iter().any(|(_, m)| m == l))).collect();
        let mut chosen: Vec<(usize, usize)> = Vec::with_capacity(asked.len());
        for (a, found) in asked.iter().zip(&candidates) {
            let plate = plates.get(a.plate).ok_or_else(|| Error::Failed("a cover went missing".into()))?;
            let n = a.port.port;
            let holes = |of: &mut dyn Iterator<Item = &(usize, usize)>| of.map(|x| x.0).collect::<BTreeSet<usize>>();
            let mut open = holes(&mut found.iter());
            if open.len() > 1 {
                let reach = holes(&mut found.iter().filter(|x| common.contains(&x.1)));
                if reach.len() == 1 {
                    open = reach;
                }
            }
            // Blind holes are enclosed also where the guide itself leaks through a port that was
            // forgotten: an opening larger than any of them that leads outside says so.
            let area = |h: usize| plate.seen.holes.get(h).map_or(0.0, |h| h.opening.area);
            let most = open.iter().map(|&h| area(h)).fold(0.0, f64::max);
            let outside = |h: usize| {
                let pieces = pieces_of(a.plate, h);
                !pieces.is_empty() && !pieces.iter().any(|l| enclosed(*l))
            };
            let larger = |h: &usize| area(*h) > most * (1.0 + SAME_POINT) && outside(*h);
            if a.given.is_none()
                && let Some(h) = (0..plate.seen.holes.len()).find(larger)
            {
                return Err(self.leak(plates, a, h, space));
            }
            let hole = match (open.len(), open.first()) {
                (1, Some(&h)) => h,
                _ => {
                    let list = plate.seen.openings().enumerate().map(|(h, o)| {
                        let pieces = pieces_of(a.plate, h);
                        let leads = match (pieces.iter().any(|l| enclosed(*l)), pieces.iter().any(|l| common.contains(l))) {
                            _ if pieces.is_empty() => "filled by other metal",
                            (false, _) => "leads outside",
                            (true, true) if asked.len() > 1 => "enclosed, reaches every port",
                            (true, _) => "enclosed",
                        };
                        format!("{}, {leads}", describe(o))
                    });
                    return Err(Error::Invalid(format!(
                        "port {n}: face `{}` of body `{}` has {} openings and {} of them could be the port ({}): give `opening`, a point in the one meant",
                        a.port.face,
                        a.port.body,
                        plate.seen.holes.len(),
                        open.len(),
                        listed(list.collect())
                    )));
                }
            };
            let pieces = pieces_of(a.plate, hole);
            let piece = match (pieces.len(), pieces.first()) {
                (1, Some(&l)) => l,
                _ => {
                    let o = plate.seen.holes.get(hole).map(|h| describe(&h.opening)).unwrap_or_default();
                    return Err(Error::Invalid(format!(
                        "port {n}: the metal divides its opening ({o}) into parts that lead to {} separate spaces",
                        pieces.len()
                    )));
                }
            };
            if let Some((other, _)) = asked.iter().zip(&chosen).find(|(b, c)| b.plate == a.plate && c.0 == hole) {
                return Err(Error::Invalid(format!("ports {} and {n} are the same opening", other.port.port)));
            }
            chosen.push((hole, piece));
        }
        let mut groups: BTreeMap<usize, Vec<String>> = BTreeMap::new();
        for (a, (_, piece)) in asked.iter().zip(&chosen) {
            groups.entry(*piece).or_default().push(a.port.port.to_string());
        }
        if groups.len() > 1 {
            let mut groups: Vec<String> = groups.into_values().map(|g| format!("port {}", g.join(" and port "))).collect();
            groups.sort();
            return Err(Error::Invalid(format!("the ports do not connect: {} open into separate spaces", groups.join(", "))));
        }
        let vacuum = chosen.first().map(|c| c.1).ok_or_else(|| Error::Failed("a region without ports".into()))?;
        // What closes it are its ports, and only their undersides.
        for (p, plate) in plates.iter().enumerate() {
            for h in 0..plate.seen.holes.len() {
                if pieces_of(p, h).contains(&vacuum) && !asked.iter().zip(&chosen).any(|(a, c)| a.plate == p && c.0 == h) {
                    let shape = self.shape(plate.shape)?;
                    return Err(Error::Invalid(format!(
                        "the region also goes out through another opening of face `{}` of body `{}`, {}: give it a port, or close it",
                        label(shape, plate.face),
                        shape.name,
                        plate.seen.holes.get(h).map(|h| describe(&h.opening)).unwrap_or_default()
                    )));
                }
            }
        }
        let beyond = lumps.get(vacuum).and_then(|l| {
            l.from.iter().flatten().find_map(|s| match s {
                Source::Plate(p, Side::Top | Side::Rim) => plates.get(*p),
                _ => None,
            })
        });
        if let Some(plate) = beyond {
            let shape = self.shape(plate.shape)?;
            return Err(Error::Invalid(format!(
                "the region reaches in front of face `{}` of body `{}` as well as behind it: a port closes the region from outside",
                label(shape, plate.face),
                shape.name
            )));
        }
        Ok((vacuum, chosen.into_iter().map(|c| c.0).collect()))
    }

    /// Why opening `hole` of port `a` leads outside: the metal's other openings it goes out
    /// through, where covering them all encloses it; else that it leaks elsewhere.
    fn leak(&mut self, plates: &[Plate], a: &Asked, hole: usize, space: &Traced) -> Error {
        let at = plates.get(a.plate).and_then(|p| p.seen.holes.get(hole)).map(|h| describe(&h.opening)).unwrap_or_default();
        let which = if a.given.is_some() { "its opening" } else { "its largest opening" };
        let head =
            format!("port {}: the space behind {which}, {at} on face `{}` of body `{}`, is not enclosed", a.port.port, a.port.face, a.port.body);
        match self.ways_out(plates, a.plate, hole, space) {
            Err(e @ Error::Model(_)) => return e,
            Ok(ways) if !ways.is_empty() => {
                return Error::Invalid(format!("{head}: it goes out through {}. Give that opening a port, or close it", listed(ways)));
            }
            Ok(_) | Err(_) => {}
        }
        match self.gaps() {
            Err(e @ Error::Model(_)) => e,
            Ok(gaps) if !gaps.is_empty() => Error::Invalid(format!(
                "{head}, and covering the metal's other openings did not show where it leaks. There are gaps between metal bodies, which may be the cause: {}",
                listed(gaps)
            )),
            Ok(_) | Err(_) => Error::Invalid(format!(
                "{head}, and covering the metal's other openings did not show where it leaks: the metal around it does not close (a metal body left out, an opening in a curved face, or a gap between bodies too thin to be found: below about a five-hundredth of their size)"
            )),
        }
    }

    /// The openings of the metal's other planar faces that the space behind opening `hole` of
    /// plate `start` goes out through: every such face is covered too, and the pieces are walked
    /// from the one behind the opening through covered openings to the outside. Empty when it is
    /// open to the outside with all of them covered.
    fn ways_out(&mut self, plates: &[Plate], start: usize, hole: usize, space: &Traced) -> Result<Vec<String>> {
        let mut covers: Vec<Plate> = Vec::new();
        for (i, (shape, _)) in self.metal.iter().enumerate() {
            let several = guard("em region", || {
                Ok((0..shape.body.face_count()).filter(|&f| shape.body.topology().face_loops(f).is_some_and(|l| l.len() > 1)).collect::<Vec<usize>>())
            })?;
            for f in several {
                fieldcraft_model::progress::check()?;
                if plates.iter().any(|p| p.shape == i && p.face == f) {
                    continue;
                }
                let Some(seen) = read_face(shape, f)?.filter(|s| !s.holes.is_empty()) else { continue };
                if covers.len() >= MAX_COVERS {
                    return Ok(Vec::new());
                }
                covers.push(cover(i, f, seen)?);
            }
        }
        let mut space = space.clone();
        for (k, c) in covers.iter().enumerate() {
            space = self.covered(space, c, plates.len() + k)?;
        }
        let lumps = pieces(&space)?;
        // The two sides of each covered opening: (cover, opening) to the pieces behind and in front.
        let mut sides: BTreeMap<(usize, usize), [BTreeSet<usize>; 2]> = BTreeMap::new();
        let mut from = BTreeSet::new();
        for (l, lump) in lumps.iter().enumerate() {
            if let Some(p) = plates.get(start)
                && lump.behind(start, &p.seen)?.iter().any(|(_, h)| *h == Some(hole))
            {
                from.insert(l);
            }
            for (k, c) in covers.iter().enumerate() {
                for h in lump.behind(plates.len() + k, &c.seen)?.into_iter().filter_map(|x| x.1) {
                    sides.entry((k, h)).or_default()[0].insert(l);
                }
                let front = lump.on_plate(plates.len() + k, &c.seen, Side::Top, c.thickness)?;
                if front.is_empty() {
                    continue;
                }
                for (h, hole) in c.seen.holes.iter().enumerate() {
                    let over = guard("em region", || {
                        let p = Region2 { outer: hole.outline.ccw(), holes: Vec::new() }.interior_point();
                        Ok(front.iter().any(|(_, r)| r.contains(p)))
                    })?;
                    if over {
                        sides.entry((k, h)).or_default()[1].insert(l);
                    }
                }
            }
        }
        let outside = |l: &usize| lumps.get(*l).is_none_or(Traced::outside);
        let (mut reached, mut todo) = (from.clone(), from);
        let mut ways = Vec::new();
        while let Some(l) = todo.pop_first() {
            if outside(&l) {
                return Ok(Vec::new());
            }
            for ((k, h), [behind, front]) in &sides {
                for (here, there) in [(behind, front), (front, behind)] {
                    if !here.contains(&l) {
                        continue;
                    }
                    for next in there {
                        if outside(next) {
                            if !ways.contains(&(*k, *h)) {
                                ways.push((*k, *h));
                            }
                        } else if reached.insert(*next) {
                            todo.insert(*next);
                        }
                    }
                }
            }
        }
        ways.sort_unstable();
        ways.into_iter()
            .map(|(k, h)| {
                let c = covers.get(k).ok_or_else(|| Error::Failed("a cover went missing".into()))?;
                let shape = self.shape(c.shape)?;
                let o = c.seen.holes.get(h).map(|h| describe(&h.opening)).unwrap_or_default();
                Ok(format!("the opening of face `{}` of body `{}`, {o}", label(shape, c.face), shape.name))
            })
            .collect()
    }

    /// The gaps between metal bodies that nearly touch.
    fn gaps(&self) -> Result<Vec<String>> {
        if self.metal.len() < 2 {
            return Ok(Vec::new());
        }
        let shapes: Vec<&Shape> = self.metal.iter().map(|m| m.0).collect();
        let mut size = 0.0f64;
        for s in &shapes {
            size = size.max(s.size()?);
        }
        let options =
            crate::check::CheckOptions { short_edge: 0.0, small_face: 0.0, sliver: 0.0, gap: 1.0, ..crate::check::CheckOptions::new(size * GAP) };
        let found = crate::check::check(&shapes, &options)?;
        Ok(found
            .iter()
            .filter(|f| f.kind == crate::check::Kind::NearFaces)
            .filter_map(|f| {
                let (other, [a, b]) = (f.other_body.as_ref().filter(|o| **o != f.body)?, f.faces.as_slice()) else { return None };
                Some(format!("{} {UNIT} between `{a}` of `{}` and `{b}` of `{other}` at {}", number(f.value), f.body, place(f.at)))
            })
            .collect())
    }

    /// The vacuum as a shape with its faces named, and how many wall faces each metal body
    /// the region names gives (a flush wall of several counts for each).
    fn named(&self, vacuum: &Traced, plates: &[Plate], asked: &[Asked], chosen: &[usize]) -> Result<(Shape, Vec<usize>)> {
        let mut shape = bare(&vacuum.body);
        shape.name = self.region.name.clone();
        let count = vacuum.from.len();
        let mut port_of: BTreeMap<usize, u32> = BTreeMap::new();
        for (p, plate) in plates.iter().enumerate() {
            for (f, hole) in vacuum.behind(p, &plate.seen)? {
                let port = asked.iter().zip(chosen).find(|(a, h)| a.plate == p && Some(**h) == hole).map(|(a, _)| a.port.port);
                let port = port.ok_or_else(|| Error::Failed("a face of the region lies on a port's face outside its opening".into()))?;
                if port_of.insert(f, port).is_some_and(|other| other != port) {
                    return Err(Error::Failed("a face of the region lies in the openings of two ports".into()));
                }
            }
        }
        let centres = shape.face_centres(count)?;
        let mut walls = vec![0usize; self.region.metal.len()];
        let mut bases: Vec<String> = Vec::with_capacity(count);
        for (f, from) in vacuum.from.iter().enumerate() {
            // The metal it is a wall of, unless some of it is something else.
            let metal: Option<Vec<usize>> = from.iter().map(|s| if let Source::Metal(k) = s { Some(*k) } else { None }).collect();
            bases.push(match (port_of.get(&f), metal) {
                (Some(port), _) if from.len() == 1 && matches!(from.first(), Some(Source::Plate(_, Side::Bottom))) => {
                    port_face_name(&self.region.name, *port)
                }
                (None, Some(metal)) if !metal.is_empty() => {
                    for k in metal {
                        if let Some(n) = walls.get_mut(k) {
                            *n += 1;
                        }
                    }
                    wall_face_name(&self.region.name)
                }
                _ => {
                    let at = centres.get(f).copied().flatten().map(place).unwrap_or_default();
                    return Err(Error::Failed(format!("the face of the region at {at} is neither one port nor a wall of the metal")));
                }
            });
        }
        let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
        for (f, base) in bases.iter().enumerate() {
            groups.entry(base.clone()).or_default().push(f);
        }
        shape.faces = bases.into_iter().map(|name| Face { name, exact: vacuum.exact, members: Vec::new(), kept_surface: None }).collect();
        let size = shape.size()?;
        for of in groups.values_mut() {
            number_pieces(&mut shape.faces, of, &centres, size);
        }
        if let Some(fault) = guard("em region", || Ok(shape.body.validity()))?.first() {
            return Err(Error::Failed(format!("the vacuum is not a sound solid ({fault})")));
        }
        Ok((shape, walls))
    }
}

/// `e`, a failed boolean, with the metal body it failed on.
fn in_step(e: Error, body: &str) -> Error {
    match e {
        Error::Failed(m) => Error::Failed(format!("the kernel could not take metal body `{body}` out of the space around it: {m}")),
        Error::Invalid(m) => Error::Invalid(format!("metal body `{body}`: {m}")),
        other => other,
    }
}

/// What of opening `hole` of plate `plate` is clear: its faces on `vacuum`.
fn clear_opening(vacuum: &Traced, plate: usize, seen: &Seen, hole: usize) -> Result<Opening> {
    let whole = seen.holes.get(hole).ok_or_else(|| Error::Failed("an opening went missing".into()))?;
    let on = vacuum.on_plate(plate, seen, Side::Bottom, 0.0)?;
    Ok(guard("em region", || {
        let clear: Vec<&Region2> = on.iter().map(|(_, r)| r).filter(|r| seen.hole_at(r.interior_point()) == Some(hole)).collect();
        let area = clear.iter().map(|r| r.area()).sum();
        Ok(match clear.as_slice() {
            [one] => {
                let outline = measure_opening(&one.outer, &seen.plane);
                Opening { area, rectangle: outline.rectangle && one.holes.is_empty(), ..outline }
            }
            _ => Opening { area, rectangle: false, ..whole.opening.clone() },
        })
    })?)
}

/// An enclosed piece in a message: its volume and centre.
fn void_at(lump: &Traced) -> Result<String> {
    let m = guard("em region", || solidcraft_kernel::measure(&lump.body))?;
    Ok(format!("{} {UNIT}³ at {}", number(m.volume), place(xyz(m.centroid))))
}

/// The opening of `seen` that `p` is in or nearest to.
fn named_opening(p: [f64; 3], seen: &Seen) -> Result<usize> {
    let height = seen.plane.height(vec3(p));
    let q = seen.plane.to_local(vec3(p));
    let mut near: Vec<(f64, usize)> = guard("em region", || {
        Ok(seen
            .holes
            .iter()
            .enumerate()
            .map(|(i, h)| {
                let d = if h.outline.contains(q) { 0.0 } else { h.outline.segs.iter().map(|s| s.distance_to(q)).fold(f64::INFINITY, f64::min) };
                (d, i)
            })
            .collect())
    })?;
    near.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let list = || listed(seen.openings().map(describe).collect());
    let Some(&(d, i)) = near.first() else { return Err(Error::Invalid("its face has no opening".into())) };
    // A point as far off as the face is wide was meant for another face.
    if !(d * d + height * height <= seen.extent * seen.extent) {
        return Err(Error::Invalid(format!("the point {} of its opening is not near its face; the openings there: {}", place(p), list())));
    }
    if near.get(1).is_some_and(|(e, _)| e - d <= seen.tol) {
        return Err(Error::Invalid(format!("the point {} is as near to one opening as to another; the openings: {}", place(p), list())));
    }
    Ok(i)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::partition::sub;
    use solidcraft_kernel::{boolean, box_solid, cylinder};

    const A: f64 = 22.86;
    const B: f64 = 10.16;
    const L: f64 = 30.0;

    fn bx(a: [f64; 3], b: [f64; 3]) -> Body {
        box_solid(vec3(a), vec3(b)).unwrap()
    }

    fn rod(base: [f64; 3], axis: [f64; 3], radius: f64, height: f64) -> Body {
        cylinder(vec3(base), vec3(axis), radius, height).unwrap()
    }

    fn cut(a: &Body, b: &Body) -> Body {
        boolean(a, b, BoolOp::Cut).unwrap().unwrap()
    }

    fn join(a: &Body, b: &Body) -> Body {
        boolean(a, b, BoolOp::Union).unwrap().unwrap()
    }

    #[derive(Clone, Copy, PartialEq)]
    enum Bolts {
        None,
        Through,
        Blind,
    }

    /// `body`'s four bolt holes in the flange between `lo` and `hi`; blind ones open at `open`.
    fn drilled(mut body: Body, lo: f64, hi: f64, open: f64, bolts: Bolts) -> Body {
        let (from, to) = match bolts {
            Bolts::None => return body,
            Bolts::Through => (lo - 1.0, hi + 1.0),
            Bolts::Blind if open == lo => (lo - 1.0, lo + 3.0),
            Bolts::Blind => (hi - 3.0, hi + 1.0),
        };
        for x in [-15.5, 15.5] {
            for y in [-14.0, 14.0] {
                body = cut(&body, &rod([x, y, from], [0.0, 0.0, 1.0], 2.1, to - from));
            }
        }
        body
    }

    /// A WR-90 guide along z in one piece, with a square flange at each end.
    fn guide(bolts: Bolts) -> Body {
        let mut metal = bx([-A / 2.0 - 2.0, -B / 2.0 - 2.0, 0.0], [A / 2.0 + 2.0, B / 2.0 + 2.0, L]);
        metal = join(&metal, &bx([-20.0, -20.0, 0.0], [20.0, 20.0, 5.0]));
        metal = join(&metal, &bx([-20.0, -20.0, L - 5.0], [20.0, 20.0, L]));
        metal = cut(&metal, &bore(-1.0, L + 1.0));
        drilled(drilled(metal, 0.0, 5.0, 0.0, bolts), L - 5.0, L, L, bolts)
    }

    /// A triangle mesh with a corner at `p`.
    fn tetrahedron(p: [f64; 3]) -> Body {
        let points = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|q| vec3([0, 1, 2].map(|k| p[k] + q[k])));
        solidcraft_kernel::mesh_body(&points, &[[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]).unwrap()
    }

    fn bore(from: f64, to: f64) -> Body {
        bx([-A / 2.0, -B / 2.0, from], [A / 2.0, B / 2.0, to])
    }

    /// A block with the guide's bore from its face z = 0 down to `depth`.
    fn shorted(depth: f64) -> Body {
        cut(&bx([-20.0, -20.0, 0.0], [20.0, 20.0, L]), &bore(-1.0, depth))
    }

    fn design(bodies: &[(&str, Body)]) -> Design {
        let bodies: Vec<Shape> = bodies
            .iter()
            .map(|(name, body)| {
                let mut s = bare(body);
                s.name = name.to_string();
                s.faces = (0..body.face_count())
                    .map(|i| Face { name: format!("{name}:f{i}"), exact: true, members: Vec::new(), kept_surface: None })
                    .collect();
                s
            })
            .collect();
        Design {
            name: "Parts".into(),
            source: Arc::new(bodies.clone()),
            opened: Arc::new(bodies.clone()),
            bodies,
            errors: Vec::new(),
            cuts: Vec::new(),
            source_instances: Arc::new(Vec::new()),
            instances: Vec::new(),
            instance_warnings: Vec::new(),
            history: None,
            defeat: None,
            mids: Vec::new(),
            built: Default::default(),
            regions: Vec::new(),
            built_regions: Default::default(),
        }
    }

    /// The face of `body` through `p` whose outward normal is `n`.
    fn face(d: &Design, body: &str, p: [f64; 3], n: [f64; 3]) -> String {
        let s = d.body(body).unwrap();
        let found: Vec<usize> = s
            .face_surfaces()
            .unwrap()
            .iter()
            .enumerate()
            .filter(|(_, s)| matches!(s, Some(FaceSurface::Plane { normal, point }) if dot(*normal, n) > 0.999_999 && dot(sub(p, *point), n).abs() < 1e-6))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(found.len(), 1, "{found:?}");
        s.faces[found[0]].name.clone()
    }

    const DOWN: [f64; 3] = [0.0, 0.0, -1.0];
    const UP: [f64; 3] = [0.0, 0.0, 1.0];

    fn port(port: u32, body: &str, face: String) -> EmPort {
        EmPort { port, body: body.into(), face, opening: None }
    }

    /// Ports 1 and 2 at the ends z = 0 and z = L of `low` and `high`.
    fn ends(d: &Design, low: &str, high: &str) -> Vec<EmPort> {
        vec![port(1, low, face(d, low, [0.0; 3], DOWN)), port(2, high, face(d, high, [0.0, 0.0, L], UP))]
    }

    fn region(metal: &[&str], ports: Vec<EmPort>) -> EmRegion {
        EmRegion { name: "WG".into(), metal: metal.iter().map(|m| m.to_string()).collect(), ports }
    }

    fn made(d: Design, r: EmRegion) -> Design {
        let n = d.bodies.len();
        let d = d.with_em_regions(&[r]).unwrap();
        assert!(d.errors.is_empty(), "{:?}", d.errors);
        assert_eq!((d.bodies.len(), d.em_regions().len()), (n + 1, 1));
        let shape = d.bodies.last().unwrap();
        let (volume, report) = (shape.measure().unwrap().volume, &d.em_regions()[0]);
        assert_eq!((shape.name.as_str(), report.name.as_str(), report.volume), ("WG", "WG", volume));
        // It meshes as a boundary: closed, and around the same volume.
        let mesh = shape.tessellate(0.01).unwrap().enclosed_volume();
        assert!((mesh - volume).abs() < 1e-2 * volume, "{mesh} {volume}");
        d
    }

    /// The message `r` is refused with; the bodies stay as they were.
    fn refused(d: &Design, r: EmRegion) -> String {
        let after = d.clone().with_em_regions(&[r]).unwrap();
        assert_eq!(after.bodies.len(), d.bodies.len());
        assert!(after.em_regions().is_empty());
        let [e] = after.errors.as_slice() else { panic!("{:?}", after.errors) };
        assert!(e.feature.starts_with("em region ") && crate::virtual_faces::derived(&e.feature), "{}", e.feature);
        e.message.clone()
    }

    fn names(d: &Design) -> Vec<String> {
        let mut n: Vec<String> = d.body("WG").unwrap().faces().iter().map(|f| f.name.clone()).collect();
        n.sort();
        n
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-6 * b.abs()
    }

    const GUIDE: [&str; 6] = ["region:WG:port1", "region:WG:port2", "region:WG:wall#0", "region:WG:wall#1", "region:WG:wall#2", "region:WG:wall#3"];

    /// What the regions rest on: the kernel takes cover plates flush with a flange face that has
    /// a bore and bolt holes, and gives the bore as a piece of its own, its history known.
    #[test]
    fn em_region_kernel_closes_a_flush_flange_with_bolt_holes() {
        for bolts in [Bolts::Through, Bolts::Blind] {
            let metal = guide(bolts);
            let mut rest = cut(&bx([-40.0, -40.0, -20.0], [40.0, 40.0, L + 20.0]), &metal);
            assert!(rest.history().is_some());
            for z in [-2.0, L] {
                rest = cut(&rest, &bx([-20.0, -20.0, z], [20.0, 20.0, z + 2.0]));
                assert!(rest.history().is_some());
            }
            let lumps = rest.lumps().unwrap();
            assert_eq!(lumps.len(), if bolts == Bolts::Blind { 10 } else { 2 });
            let volume = |l: &&Body| close(solidcraft_kernel::measure(l).unwrap().volume, A * B * L);
            let bore: Vec<&Body> = lumps.iter().filter(volume).collect();
            assert_eq!(bore.len(), 1);
            assert_eq!(bore[0].face_count(), 6);
            assert!(bore[0].history().is_some_and(|h| h.operands == 1 && h.faces.len() == 6), "{:?}", bore[0].history());
        }
    }

    /// A flanged WR-90 guide: one vacuum body of its bore, two ports, four walls; the bolt holes
    /// drop out, through or blind.
    #[test]
    fn em_region_flanged_guide() {
        for bolts in [Bolts::Through, Bolts::Blind] {
            let d = design(&[("Guide", guide(bolts))]);
            let ports = ends(&d, "Guide", "Guide");
            let openings = d.openings("Guide", &ports[0].face).unwrap();
            assert_eq!(openings.len(), 5);
            assert!(openings[0].rectangle && close(openings[0].area, A * B), "{openings:?}");
            for o in &openings[1..] {
                assert!(!o.rectangle && close(o.size[0], 4.2) && close(o.size[1], 4.2) && close(o.area, std::f64::consts::PI * 2.1 * 2.1), "{o:?}");
            }
            let d = made(d, region(&["Guide"], ports.clone()));
            let r = &d.em_regions()[0];
            assert!(close(r.volume, A * B * L), "{}", r.volume);
            assert_eq!(names(&d), GUIDE);
            assert_eq!(r.walls, [("Guide".to_string(), 4)]);
            assert!(d.body("WG").unwrap().faces().iter().all(|f| f.exact));
            assert_eq!(d.body("WG").unwrap().faces_named(&wall_face_name("WG")).len(), 4);
            for (p, (asked, z)) in r.ports.iter().zip(ports.iter().zip([0.0, L])) {
                assert_eq!((p.port, &p.body, &p.face), (asked.port, &asked.body, &asked.face));
                let o = &p.opening;
                assert!(o.rectangle && close(o.size[0], A) && close(o.size[1], B) && close(o.area, A * B), "{o:?}");
                assert!(sub(o.centre, [0.0, 0.0, z]).iter().all(|x| x.abs() < 1e-6), "{o:?}");
                assert!((o.normal[2].abs() - 1.0).abs() < 1e-9, "{o:?}");
                // The port's face is where the opening is.
                let c = d.body("WG").unwrap().face_centre(&port_face_name("WG", p.port)).unwrap();
                assert!(sub(c, o.centre).iter().all(|x| x.abs() < 1e-6), "{c:?}");
            }
        }
    }

    #[test]
    fn em_region_turned_part() {
        let (axis, angle) = ([1.0, 2.0, 3.0], 0.7);
        let turn = |b: &Body| solidcraft_kernel::transform(b, vec3([11.0, -7.0, 3.0]), vec3([0.0; 3]), vec3(axis), angle).unwrap();
        // Rodrigues' formula for z.
        let l = 14.0f64.sqrt();
        let k = axis.map(|x| x / l);
        let (s, c) = angle.sin_cos();
        let z = [k[1] * s + k[2] * k[0] * (1.0 - c), -k[0] * s + k[2] * k[1] * (1.0 - c), c + k[2] * k[2] * (1.0 - c)];
        let at = |h: f64| [11.0 + h * z[0], -7.0 + h * z[1], 3.0 + h * z[2]];
        let d = design(&[("Guide", turn(&guide(Bolts::Through)))]);
        let ports = vec![port(1, "Guide", face(&d, "Guide", at(0.0), z.map(|x| -x))), port(2, "Guide", face(&d, "Guide", at(L), z))];
        let d = made(d, region(&["Guide"], ports));
        let r = &d.em_regions()[0];
        assert!(close(r.volume, A * B * L), "{}", r.volume);
        assert_eq!(names(&d), GUIDE);
        for (p, h) in r.ports.iter().zip([0.0, L]) {
            let o = &p.opening;
            assert!(o.rectangle && close(o.size[0], A) && close(o.size[1], B), "{o:?}");
            assert!(sub(o.centre, at(h)).iter().all(|x| x.abs() < 1e-6), "{o:?}");
        }
    }

    /// Flanges and pipe as bodies of their own that touch: flanges butted on the pipe's ends,
    /// and flanges the pipe runs through, whose holes are larger than the port.
    #[test]
    fn em_region_separate_bodies() {
        let outer = |z0: f64, z1: f64| bx([-A / 2.0 - 2.0, -B / 2.0 - 2.0, z0], [A / 2.0 + 2.0, B / 2.0 + 2.0, z1]);
        for through in [false, true] {
            let flange = |z: f64, open: f64| {
                let hole = if through { outer(z - 1.0, z + 6.0) } else { bore(z - 1.0, z + 6.0) };
                drilled(cut(&bx([-20.0, -20.0, z], [20.0, 20.0, z + 5.0]), &hole), z, z + 5.0, open, Bolts::Through)
            };
            let pipe = if through { outer(0.0, L) } else { outer(5.0, L - 5.0) };
            let d = design(&[("Low", flange(0.0, 0.0)), ("Pipe", cut(&pipe, &bore(-1.0, L + 1.0))), ("High", flange(L - 5.0, L))]);
            let ports = ends(&d, "Low", "High");
            let d = made(d, region(&["Low", "Pipe", "High"], ports));
            let r = &d.em_regions()[0];
            assert!(close(r.volume, A * B * L), "{}", r.volume);
            let walls: Vec<usize> = r.walls.iter().map(|w| w.1).collect();
            assert_eq!(walls, if through { [0, 4, 0] } else { [4, 4, 4] }, "{:?}", names(&d));
            // Flush walls are one face, which counts for all three bodies.
            assert_eq!(names(&d), GUIDE);
            assert!(r.ports.iter().all(|p| p.opening.rectangle && close(p.opening.size[0], A) && close(p.opening.size[1], B)), "{:?}", r.ports);
        }
    }

    /// A metal body that partitions cut stands for its cells; a port's face they cut is refused.
    #[test]
    fn em_region_partitioned_metal() {
        let d = design(&[("Guide", guide(Bolts::Through))]);
        let ports = ends(&d, "Guide", "Guide");
        let r = region(&["Guide"], ports);
        let slice = |point: [f64; 3], normal: [f64; 3]| crate::Cut { name: "Cut".into(), point, normal, bodies: Vec::new() };
        let across = d.partitioned(&[slice([0.0, 0.0, 12.0], UP)]).unwrap();
        assert!(across.errors.is_empty() && across.bodies.len() == 2, "{:?}", across.errors);
        let across = made(across, r.clone());
        let report = &across.em_regions()[0];
        assert!(close(report.volume, A * B * L), "{}", report.volume);
        assert_eq!(report.ports.iter().map(|p| p.body.as_str()).collect::<Vec<_>>(), ["Guide/a", "Guide/b"]);
        assert_eq!(report.walls.iter().map(|w| w.0.as_str()).collect::<Vec<_>>(), ["Guide"]);
        assert_eq!(across.body("WG").unwrap().faces_named("region:WG:wall").len(), report.walls[0].1);
        for p in &report.ports {
            assert_eq!(across.openings(&p.body, &p.face).unwrap().len(), 5);
        }
        assert_eq!(across.openings("Guide", &r.ports[0].face).unwrap().len(), 5);
        let along = d.partitioned(&[slice([0.0; 3], [1.0, 0.0, 0.0])]).unwrap();
        assert_eq!(along.bodies.len(), 2, "{:?}", along.errors);
        let why = refused(&along, r);
        assert!(why.contains("was cut into 2 pieces"), "{why}");
    }

    /// One port and a blind hole: which is the port is not guessed.
    #[test]
    fn em_region_one_port_with_a_blind_hole() {
        let d = design(&[("Short", drilled(shorted(20.0), 0.0, 5.0, 0.0, Bolts::Blind))]);
        let mut p = port(1, "Short", face(&d, "Short", [0.0; 3], DOWN));
        let why = refused(&d, region(&["Short"], vec![p.clone()]));
        for part in
            ["port 1", "give `opening`", "22.86 × 10.16 mm (a rectangle) at (0, 0, 0) mm", "4.2 × 4.2 mm (not a rectangle) at (15.5, -14, 0) mm"]
        {
            assert!(why.contains(part), "{part}: {why}");
        }
        for at in [[0.0; 3], [3.0, 1.0, 2.0], [0.0, 6.0, 0.0]] {
            p.opening = Some(at);
            let d = made(d.clone(), region(&["Short"], vec![p.clone()]));
            assert!(close(d.em_regions()[0].volume, A * B * 20.0));
            assert_eq!(names(&d).iter().filter(|n| *n == "region:WG:port1").count(), 1);
        }
        // Between two bolt holes, and far from the face.
        p.opening = Some([30.0, 0.0, 0.0]);
        assert!(refused(&d, region(&["Short"], vec![p.clone()])).contains("as near to one opening as to another"));
        p.opening = Some([0.0, 0.0, 500.0]);
        assert!(refused(&d, region(&["Short"], vec![p])).contains("not near its face"));
    }

    /// A port left out: the message names the opening the space goes out through, whether or not
    /// a blind bolt hole beside the guide is enclosed.
    #[test]
    fn em_region_forgotten_port() {
        for bolts in [Bolts::None, Bolts::Through, Bolts::Blind] {
            let d = design(&[("Guide", guide(bolts))]);
            let ports = ends(&d, "Guide", "Guide");
            let why = refused(&d, region(&["Guide"], ports[..1].to_vec()));
            assert!(why.contains(&format!("goes out through the opening of face `{}` of body `Guide`", ports[1].face)), "{why}");
            assert!(why.contains("(0, 0, 30) mm") && !why.contains("4.2 ×"), "{why}");
        }
    }

    /// An iris is not where a guide leaks: the way out beyond it is.
    #[test]
    fn em_region_forgotten_port_beyond_an_iris() {
        let iris = cut(&bx([-A / 2.0 - 1.0, -B / 2.0 - 1.0, 14.0], [A / 2.0 + 1.0, B / 2.0 + 1.0, 16.0]), &bx([-4.0, -2.0, 13.0], [4.0, 2.0, 17.0]));
        let d = design(&[("Guide", join(&guide(Bolts::Through), &iris))]);
        let ports = ends(&d, "Guide", "Guide");
        let why = refused(&d, region(&["Guide"], ports[..1].to_vec()));
        assert!(why.contains(&ports[1].face) && !why.contains("8 × 4 mm"), "{why}");
        let d = made(d, region(&["Guide"], ports));
        assert!(close(d.em_regions()[0].volume, A * B * 28.0 + 8.0 * 4.0 * 2.0), "{}", d.em_regions()[0].volume);
    }

    /// Two halves of a guide with a slit between them: no opening is blamed, the gap is listed.
    #[test]
    fn em_region_gap_between_bodies() {
        let half = |z0: f64, z1: f64| cut(&bx([-20.0, -20.0, z0], [20.0, 20.0, z1]), &bore(-1.0, L + 1.0));
        let d = design(&[("Low", half(0.0, 14.7)), ("High", half(15.0, L))]);
        let why = refused(&d, region(&["Low", "High"], ends(&d, "Low", "High")));
        assert!(why.contains("did not show where it leaks") && why.contains("0.3 mm between"), "{why}");
    }

    #[test]
    fn em_region_closed_cavity() {
        let shell = cut(&bx([0.0; 3], [40.0, 30.0, 20.0]), &bx([2.0; 3], [38.0, 28.0, 18.0]));
        let d = made(design(&[("Box", shell)]), region(&["Box"], Vec::new()));
        assert!(close(d.em_regions()[0].volume, 36.0 * 26.0 * 16.0));
        assert_eq!(names(&d), (0..6).map(|k| format!("region:WG:wall#{k}")).collect::<Vec<_>>());
        let why = refused(&design(&[("Box", bx([0.0; 3], [40.0, 30.0, 20.0]))]), region(&["Box"], Vec::new()));
        assert!(why.contains("encloses no void"), "{why}");
        let two = cut(&bx([0.0; 3], [40.0, 30.0, 20.0]), &bx([2.0; 3], [18.0, 28.0, 18.0]));
        let two = cut(&two, &bx([20.0, 2.0, 2.0], [38.0, 28.0, 18.0]));
        let why = refused(&design(&[("Box", two)]), region(&["Box"], Vec::new()));
        assert!(why.contains("2 separate voids") && why.contains("(10, 15, 10) mm"), "{why}");
    }

    /// One wall alone has no number; the vacuum of one region is neither metal nor free space of
    /// another.
    #[test]
    fn em_region_names_and_other_regions() {
        let ball = cut(&bx([0.0; 3], [20.0; 3]), &solidcraft_kernel::sphere(vec3([10.0; 3]), 6.0).unwrap());
        let d = design(&[("Ball#1", ball), ("Lid", bx([0.0, 0.0, 20.0], [20.0, 20.0, 22.0]))]);
        let r = region(&["Ball#1"], Vec::new());
        let d = made(d, r.clone());
        assert_eq!(names(&d), ["region:WG:wall"]);
        let named = |name: &str, metal: &[&str]| EmRegion { name: name.into(), ..region(metal, Vec::new()) };
        let both = d.with_em_regions(&[r.clone(), named("Again", &["Ball#1", "Lid"]), named("Third", &["WG"])]).unwrap();
        assert_eq!(both.em_regions().len(), 1);
        let why: Vec<&str> = both.errors.iter().map(|e| e.message.as_str()).collect();
        assert!(why.len() == 2 && why[0].contains("vacuum of another region") && why[1].contains("vacuum of another region"), "{why:?}");
    }

    /// A post across the guide, part of it or a body of its own.
    #[test]
    fn em_region_post() {
        let post = rod([3.0, -B / 2.0, 12.0], [0.0, 1.0, 0.0], 2.0, B);
        let volume = A * B * L - std::f64::consts::PI * 4.0 * B;
        let d = design(&[("Guide", guide(Bolts::Through)), ("Post", post)]);
        let ports = ends(&d, "Guide", "Guide");
        let r = made(d, region(&["Guide", "Post"], ports));
        assert!(close(r.em_regions()[0].volume, volume), "{}", r.em_regions()[0].volume);
        assert_eq!(r.em_regions()[0].walls, [("Guide".to_string(), 4), ("Post".to_string(), 1)]);
        assert_eq!(r.body("WG").unwrap().faces_named("region:WG:wall").len(), 5);
        let one = join(&guide(Bolts::Through), &rod([3.0, -B / 2.0 - 1.0, 12.0], [0.0, 1.0, 0.0], 2.0, B + 2.0));
        let d = design(&[("Guide", one)]);
        let ports = ends(&d, "Guide", "Guide");
        let r = made(d, region(&["Guide"], ports));
        assert!(close(r.em_regions()[0].volume, volume), "{}", r.em_regions()[0].volume);
        assert_eq!(r.em_regions()[0].walls, [("Guide".to_string(), 5)]);
    }

    /// The shape of a vacuum is the same when it is made again, and another one when posts in it
    /// move, also symmetrically: volume, area and centroid do not see that.
    #[test]
    fn em_region_shape_tells_a_symmetric_change() {
        let shape = |x: f64| {
            let post = |x: f64| rod([x, -B / 2.0 - 1.0, 12.0], [0.0, 1.0, 0.0], 1.0, B + 2.0);
            let d = design(&[("Guide", join(&join(&guide(Bolts::Through), &post(-x)), &post(x)))]);
            let ports = ends(&d, "Guide", "Guide");
            let d = made(d, region(&["Guide"], ports));
            assert_eq!(d.em_shape("Guide").unwrap(), None);
            d.em_shape("WG").unwrap().unwrap()
        };
        let (a, again, moved) = (shape(4.0), shape(4.0), shape(5.0));
        assert_eq!(a, again);
        assert!(a.same(&again) && (a.faces.len(), a.bounds) == (moved.faces.len(), moved.bounds));
        assert!(close(a.volume, moved.volume) && close(a.area, moved.area) && (a.centroid[0] - moved.centroid[0]).abs() < 1e-9);
        assert!(!a.same(&moved) && !moved.same(&a));
        assert!(a.ports.len() == 2 && close((a.ports[0][2] - a.ports[1][2]).abs(), L), "{:?}", a.ports);
    }

    /// Four cubes on a line that move so that the sums of their places and of the squares of their
    /// places stay the same: only each by itself tells.
    #[test]
    fn em_region_shape_tells_what_no_sum_does() {
        let shape = |at: [f64; 4]| {
            let block = cut(&bx([-15.0; 3], [15.0; 3]), &bx([-10.0; 3], [10.0; 3]));
            let cubes = at.map(|x| bx([x - 0.5, -0.5, -0.5], [x + 0.5, 0.5, 0.5]));
            let named: Vec<(String, Body)> = std::iter::once(block).chain(cubes).zip(0..).map(|(b, i)| (format!("B{i}"), b)).collect();
            let named: Vec<(&str, Body)> = named.iter().map(|(n, b)| (n.as_str(), b.clone())).collect();
            made(design(&named), region(&["B0", "B1", "B2", "B3", "B4"], Vec::new())).em_shape("WG").unwrap().unwrap()
        };
        let (a, b) = (shape([-8.0, -1.0, 1.0, 8.0]), shape([-7.0, -4.0, 4.0, 7.0]));
        assert!(a.faces.len() == 30 && a.faces.len() == b.faces.len() && close(a.volume, b.volume), "{}", a.faces.len());
        assert!(a.same(&shape([-8.0, -1.0, 1.0, 8.0])) && !a.same(&b));
    }

    /// An elliptic post in the middle of a cavity, turned: every face keeps its centre and its area.
    #[test]
    fn em_region_shape_tells_a_turned_post() {
        let shape = |angle: f64| {
            let at = |x: f64, y: f64| Vec2::new(x * angle.cos() - y * angle.sin(), x * angle.sin() + y * angle.cos());
            let ends = [[4.0, 0.0], [0.0, 2.0], [-4.0, 0.0], [0.0, -2.0]];
            let segs = (0..4).map(|i| {
                let (p, q) = (ends[i], ends[(i + 1) % 4]);
                Seg2::Conic { a: at(p[0], p[1]), apex: at(p[0] + q[0], p[1] + q[1]), b: at(q[0], q[1]), w: std::f64::consts::FRAC_1_SQRT_2 }
            });
            let ellipse = Region2 { outer: Loop2 { segs: segs.collect() }, holes: Vec::new() };
            let post = solidcraft_kernel::extrude_whole_sides(&Plane::XY, &[ellipse], -11.0, 11.0, &|_, _| true).unwrap().remove(0);
            let block = cut(&bx([-15.0; 3], [15.0; 3]), &bx([-10.0; 3], [10.0; 3]));
            made(design(&[("Block", join(&block, &post))]), region(&["Block"], Vec::new())).em_shape("WG").unwrap().unwrap()
        };
        let (a, b) = (shape(0.5), shape(-0.5));
        let near = |a: [f64; 3], b: [f64; 3]| crate::edges::distance(a, b) < 1e-3;
        assert!(a.faces.len() == 7 && close(a.volume, b.volume));
        assert!(a.faces.iter().zip(&b.faces).all(|(a, b)| near(a.centre, b.centre) && (a.area - b.area).abs() < 1e-3 * a.area), "{a:?} {b:?}");
        assert!(a.same(&shape(0.5)));
        // The centres and areas differ by the chords' round-off alone, which is no sign: the marks do.
        let mut turned = a.clone();
        for (face, b) in turned.faces.iter_mut().zip(&b.faces) {
            face.mark = b.mark;
        }
        assert!(a.faces.iter().zip(&b.faces).any(|(a, b)| crate::edges::distance(a.mark, b.mark) > 0.1) && !a.same(&turned));
    }

    /// A round guide, and a coaxial line whose inner conductor stands in the opening.
    #[test]
    fn em_region_round_openings() {
        let block = cut(&bx([-20.0, -20.0, 0.0], [20.0, 20.0, L]), &rod([0.0, 0.0, -1.0], UP, 9.0, L + 2.0));
        let d = design(&[("Block", block), ("Pin", rod([0.0; 3], UP, 3.0, L))]);
        let ports = ends(&d, "Block", "Block");
        let pi = std::f64::consts::PI;
        // The pin left out is a body in the region.
        let why = refused(&d, region(&["Block"], ports.clone()));
        assert!(why.contains("`Pin`") && why.contains("dielectric") && why.starts_with("not supported yet"), "{why}");
        let coax = made(d.clone(), region(&["Block", "Pin"], ports.clone()));
        let r = &coax.em_regions()[0];
        assert!(close(r.volume, pi * (81.0 - 9.0) * L), "{}", r.volume);
        for p in &r.ports {
            assert!(
                !p.opening.rectangle && close(p.opening.size[0], 18.0) && close(p.opening.size[1], 18.0) && close(p.opening.area, pi * 72.0),
                "{p:?}"
            );
        }
        // A plug that fills the opening leaves no port.
        let plugged = design(&[("Block", d.body("Block").unwrap().body.clone()), ("Pin", rod([0.0; 3], UP, 9.0, L))]);
        let why = refused(&plugged, region(&["Block", "Pin"], ports.clone()));
        assert!(why.contains("filled by other metal"), "{why}");
        let mut hollow = d;
        hollow.bodies.pop();
        let hollow = made(hollow, region(&["Block"], ports));
        let r = &hollow.em_regions()[0];
        assert!(close(r.volume, pi * 81.0 * L), "{}", r.volume);
        assert!(r.ports.iter().all(|p| !p.opening.rectangle && close(p.opening.area, pi * 81.0)), "{:?}", r.ports);
    }

    /// Both ends of a bend in one face: each needs its port, and which is which is not guessed.
    #[test]
    fn em_region_two_ports_on_one_face() {
        let mut block = bx([0.0; 3], [60.0, 20.0, 40.0]);
        for tool in [bx([5.0, 5.0, -1.0], [25.0, 15.0, 30.0]), bx([35.0, 5.0, -1.0], [55.0, 15.0, 30.0]), bx([5.0, 5.0, 20.0], [55.0, 15.0, 30.0])] {
            block = cut(&block, &tool);
        }
        let d = design(&[("Bend", block)]);
        let f = face(&d, "Bend", [0.0; 3], DOWN);
        let at = |n: u32, x: Option<f64>| EmPort { opening: x.map(|x| [x, 10.0, 0.0]), ..port(n, "Bend", f.clone()) };
        let r = made(d.clone(), region(&["Bend"], vec![at(1, Some(45.0)), at(2, Some(15.0))]));
        assert!(close(r.em_regions()[0].volume, 2.0 * 20.0 * 10.0 * 20.0 + 50.0 * 10.0 * 10.0), "{}", r.em_regions()[0].volume);
        let centre = r.body("WG").unwrap().face_centre("region:WG:port1").unwrap();
        assert!((centre[0] - 45.0).abs() < 1e-6, "{centre:?}");
        for (ports, says) in [
            (vec![at(1, Some(45.0))], "another opening"),
            (vec![at(1, None), at(2, None)], "give `opening`"),
            (vec![at(1, Some(45.0)), at(2, Some(46.0))], "the same opening"),
        ] {
            let why = refused(&d, region(&["Bend"], ports));
            assert!(why.contains(says), "{says}: {why}");
        }
    }

    #[test]
    fn em_region_ports_that_do_not_connect() {
        let block = cut(&shorted(12.0), &bore(18.0, L + 1.0));
        let d = design(&[("Block", block)]);
        let why = refused(&d, region(&["Block"], ends(&d, "Block", "Block")));
        assert!(why.contains("do not connect: port 1, port 2"), "{why}");
    }

    #[test]
    fn em_region_refuses_what_it_cannot_take() {
        let d = design(&[
            ("Guide", guide(Bolts::Through)),
            ("Clash", bx([15.0, 15.0, 1.0], [30.0, 30.0, 4.0])),
            ("Foam", bx([-5.0, -2.0, 10.0], [5.0, 2.0, 20.0])),
        ]);
        let ports = ends(&d, "Guide", "Guide");
        let why = refused(&d, region(&["Guide"], ports.clone()));
        assert!(why.contains("`Foam`") && why.contains("dielectric"), "{why}");
        let why = refused(&d, region(&["Guide", "Clash"], ports.clone()));
        assert!(why.contains("`Guide` and `Clash` overlap"), "{why}");
        let s = d.body("Guide").unwrap();
        let round = s.face_surfaces().unwrap().iter().position(|s| matches!(s, Some(FaceSurface::Cylinder { .. }))).unwrap();
        let at = |face: String| region(&["Guide"], vec![port(1, "Guide", face)]);
        assert!(refused(&d, at(s.faces[round].name.clone())).contains("not planar"));
        let solid = port(1, "Clash", face(&d, "Clash", [30.0, 20.0, 2.0], [1.0, 0.0, 0.0]));
        assert!(refused(&d, region(&["Clash"], vec![solid])).contains("has no opening"));
        assert!(d.openings("Guide", &s.faces[round].name).is_err());
        assert!(d.openings("Guide", "no").is_err() && d.openings("no", "no").is_err());
    }

    #[test]
    fn em_region_hostile_values_are_errors() {
        let d = design(&[("Guide", guide(Bolts::None))]);
        let ports = ends(&d, "Guide", "Guide");
        let ok = region(&["Guide"], ports.clone());
        let named = |name: &str| EmRegion { name: name.into(), ..ok.clone() };
        let at = |p: [f64; 3]| region(&["Guide"], vec![EmPort { opening: Some(p), ..ports[0].clone() }, ports[1].clone()]);
        let mut bad = vec![
            named(""),
            named(" "),
            named("a/b"),
            named("a\n"),
            named(&"x".repeat(fieldcraft_model::em_regions::MAX_EM_REGION_NAME_LEN + 1)),
            named("Guide"),
            region(&[], Vec::new()),
            region(&["Guide", "Guide"], ports.clone()),
            region(&["No"], ports.clone()),
            region(&[""], Vec::new()),
            region(&vec!["Guide"; MAX_EM_METALS + 1], Vec::new()),
            region(&["Guide"], vec![ports[0].clone(), EmPort { port: 1, ..ports[1].clone() }]),
            region(&["Guide"], vec![port(1, "No", ports[0].face.clone())]),
            region(&["Guide"], vec![port(1, "Guide", "No".into())]),
            region(&["Guide"], vec![port(1, "Guide", String::new())]),
            region(&["Guide"], (1..=fieldcraft_model::MAX_PORTS + 1).map(|n| EmPort { port: n, ..ports[0].clone() }).collect()),
            region(&["Guide"], vec![ports[0].clone(), EmPort { port: 2, ..ports[0].clone() }]),
        ];
        bad.extend([f64::NAN, f64::INFINITY, -1e300, 1e9].map(|x| at([x, 0.0, 0.0])));
        for r in bad {
            let _ = refused(&d, r);
        }
        assert!(d.clone().with_em_regions(&vec![ok.clone(); MAX_EM_REGIONS + 1]).is_err());
        // The second of a name fails, the first stands.
        let twice = d.with_em_regions(&[ok.clone(), ok]).unwrap();
        assert_eq!((twice.em_regions().len(), twice.errors.len()), (1, 1));
    }

    /// The same input gives the same names in the same order; what was built stands only while the
    /// bodies are the same.
    #[test]
    fn em_region_again_is_the_same() {
        let bodies = |bolts| design(&[("Guide", guide(bolts))]);
        let d = bodies(Bolts::Through);
        let r = region(&["Guide"], ends(&d, "Guide", "Guide"));
        let faces = |d: &Design| d.body("WG").unwrap().faces().to_vec();
        let (a, b) = (made(d, r.clone()), made(bodies(Bolts::Through), r.clone()));
        assert_eq!(faces(&a), faces(&b));
        assert_eq!(a.em_regions(), b.em_regions());
        let again = a.partitioned(&[]).unwrap();
        assert!(again.body("WG").is_none() && again.em_regions().is_empty());
        assert_eq!(faces(&made(again.clone(), r.clone())), faces(&a));
        // Applied to a design that has it: in its place, once.
        let twice = a.clone().with_em_regions(std::slice::from_ref(&r)).unwrap();
        assert_eq!((twice.bodies.len(), twice.errors.len()), (2, 0));
        assert!(a.clone().with_em_regions(&[]).unwrap().body("WG").is_none());
        // Another metal of the same name and faces.
        let mut other = again;
        other.bodies[0].body = cut(&other.bodies[0].body, &bx([-A / 2.0, -B / 2.0 - 1.0, 10.0], [A / 2.0, 0.0, 20.0]));
        let other = other.with_em_regions(std::slice::from_ref(&r)).unwrap();
        assert!(!Arc::ptr_eq(&other.built_regions[0].made, &a.built_regions[0].made));
    }

    /// A region is built again only when its metal changes: not for another body, and not when it
    /// failed; a body that comes to lie in the vacuum is refused all the same.
    #[test]
    fn em_region_is_built_once_for_its_metal() {
        let mut d = design(&[("Guide", guide(Bolts::None)), ("Base", bx([-30.0, -30.0, -90.0], [30.0, 30.0, -80.0]))]);
        let ports = ends(&d, "Guide", "Guide");
        let forgotten = EmRegion { name: "Open".into(), ..region(&["Guide"], ports[..1].to_vec()) };
        let asked = [region(&["Guide"], ports), forgotten];
        let apply = |d: &Design| d.partitioned(&[]).unwrap().with_em_regions(&asked).unwrap();
        let kept = |a: &Design, b: &Design| {
            assert_eq!((a.built_regions.len(), b.built_regions.len()), (2, 2));
            a.built_regions.iter().zip(b.built_regions.iter()).all(|(a, b)| Arc::ptr_eq(&a.made, &b.made))
        };
        let shape = |name: &str, body: Body| Shape { name: name.into(), ..bare(&body) };
        d = apply(&d);
        assert_eq!((d.em_regions().len(), d.errors.len()), (1, 1), "{:?}", d.errors);
        let first = d.clone();
        // `partitioned` starts from the design's own bodies.
        let with = |bodies: Vec<Shape>| Design { source: Arc::new(bodies), ..first.clone() };
        let (metal, base) = (first.source[0].clone(), first.source[1].clone());
        let foam = |z: f64| shape("Foam", bx([-5.0, -2.0, z], [5.0, 2.0, z + 5.0]));
        let moved = Shape { body: bx([-30.0, -30.0, -70.0], [30.0, 30.0, -60.0]), ..base.clone() };
        for others in [vec![base.clone()], vec![], vec![moved], vec![base.clone(), foam(-20.0)]] {
            let after = apply(&with(std::iter::once(metal.clone()).chain(others).collect()));
            assert!(kept(&first, &after));
            assert_eq!((after.em_regions(), &after.errors), (first.em_regions(), &first.errors));
        }
        // It comes, goes on being refused, and leaves.
        let beside = apply(&with(vec![metal.clone(), foam(-20.0)]));
        let inside = apply(&Design { source: Arc::new(vec![metal.clone(), foam(10.0)]), ..beside });
        let still = apply(&inside);
        for d in [&inside, &still] {
            assert!(kept(&first, d) && d.em_regions().is_empty() && d.body("WG").is_none());
            assert!(d.errors[0].message.contains("`Foam`") && d.errors[0].message.contains("dielectric"), "{:?}", d.errors);
        }
        // A mesh, which no B-rep tells from another.
        let beside = apply(&with(vec![metal.clone(), shape("Mesh", tetrahedron([0.0, 0.0, -20.0]))]));
        assert_eq!(beside.em_regions().len(), 1, "{:?}", beside.errors);
        let inside = apply(&Design { source: Arc::new(vec![metal.clone(), shape("Mesh", tetrahedron([0.0, 0.0, 10.0]))]), ..beside });
        assert!(kept(&first, &inside) && inside.errors[0].message.contains("a surface or a mesh"), "{:?}", inside.errors);
        let gone = apply(&Design { source: Arc::new(vec![metal]), ..still });
        assert!(kept(&first, &gone) && gone.em_regions() == first.em_regions());
        // The metal itself.
        let plain = shape("Guide", cut(&guide(Bolts::None), &rod([-20.0, 15.0, 2.0], [1.0, 0.0, 0.0], 1.0, 40.0)));
        let plain = Shape {
            faces: (0..plain.body.face_count())
                .map(|i| Face { name: format!("f{i}"), exact: true, members: Vec::new(), kept_surface: None })
                .collect(),
            ..plain
        };
        let other = apply(&with(vec![plain]));
        assert!(!Arc::ptr_eq(&other.built_regions[0].made, &first.built_regions[0].made));
    }

    /// Shapes that differ in anything kept are told apart; two meshes too, which have no B-rep.
    #[test]
    fn em_region_shapes_that_are_the_same() {
        let d = design(&[("Guide", guide(Bolts::None))]);
        let s = d.bodies[0].clone();
        assert!(s.same_as(&s.clone()) && s.same_as(&design(&[("Guide", guide(Bolts::None))]).bodies[0]));
        let mut faces = s.faces.clone();
        faces[3].name = "other".into();
        for other in [
            Shape { name: "Other".into(), ..s.clone() },
            Shape { color: Some([1, 2, 3]), ..s.clone() },
            Shape { faces, ..s.clone() },
            Shape { face_map: vec![0; s.faces.len()], ..s.clone() },
            Shape { body: guide(Bolts::Through), ..s.clone() },
        ] {
            assert!(!s.same_as(&other) && !other.same_as(&s));
        }
        let [a, b] = [0.0, 1.0].map(|x| Shape { body: tetrahedron([x, 0.0, 0.0]), ..s.clone() });
        assert!(a.same_as(&a.clone()) && !a.same_as(&b) && !a.same_as(&s));
    }

    /// Faces matched by their geometry, where the kernel recorded no history, come from where the
    /// history says.
    #[test]
    fn em_region_faces_without_history() {
        let metal = guide(Bolts::Through);
        let space = bx([-40.0, -40.0, -20.0], [40.0, 40.0, L + 20.0]);
        let from = |s: Source, b: &Body| vec![BTreeSet::from([s]); b.face_count()];
        let space = Traced { from: from(Source::Box, &space), body: space, exact: true };
        let metals = from(Source::Metal(0), &metal);
        let cut = Work { left: 1 }.cut(&space, &metal, &metals).unwrap();
        assert!(cut.exact);
        assert_eq!(by_geometry(&cut.body, &[(&space.body, &space.from, false), (&metal, &metals, true)]).unwrap(), cut.from);
        assert!(by_geometry(&cut.body, &[(&space.body, &space.from, false)]).is_err());
        assert!(Work { left: 0 }.cut(&space, &metal, &metals).is_err());
    }

    /// Rectangles are told from what is nearly one, however they lie.
    #[test]
    fn em_region_opening_shapes() {
        let turned = |points: &[[f64; 2]], a: f64| {
            Loop2::polygon(&points.iter().map(|p| Vec2::new(p[0] * a.cos() - p[1] * a.sin(), p[0] * a.sin() + p[1] * a.cos())).collect::<Vec<_>>())
        };
        for a in [0.0, 0.4, 2.0] {
            // A side in two pieces is one side.
            let o = measure_opening(&turned(&[[0.0, 0.0], [3.0, 0.0], [8.0, 0.0], [8.0, 3.0], [0.0, 3.0]], a), &Plane::XY);
            assert!(o.rectangle && close(o.size[0], 8.0) && close(o.size[1], 3.0) && close(o.area, 24.0), "{o:?}");
            for not in [
                vec![[0.0, 0.0], [8.0, 0.0], [8.01, 3.0], [0.01, 3.0]],
                vec![[0.0, 0.0], [8.0, 0.0], [7.0, 3.0], [1.0, 3.0]],
                vec![[0.0, 0.0], [8.0, 0.0], [0.0, 3.0]],
            ] {
                assert!(!measure_opening(&turned(&not, a), &Plane::XY).rectangle, "{not:?}");
            }
            let l = measure_opening(&turned(&[[0.0, 0.0], [8.0, 0.0], [8.0, 1.0], [1.0, 1.0], [1.0, 3.0], [0.0, 3.0]], a), &Plane::XY);
            assert!(!l.rectangle && l.size[0] <= 8.0 + 1e-9 && l.size[0] * l.size[1] <= 24.0 + 1e-9, "{l:?}");
        }
    }
}
