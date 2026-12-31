//! Midsurfaces: the walls of a thin solid as surfaces halfway through them, for shell meshes.
//!
//! SolidCraft finds the walls and builds the surfaces (`solidcraft_doc::midsurface`): faces that
//! face each other across material are paired (M. Rezayat, *Midsurface abstraction from 3D solid
//! models: general theory and applications*, Computer-Aided Design 28(11):905–915, 1996), each
//! pair's overlap is laid halfway between them, and where walls meet the sheets are extended or
//! trimmed to the line their halfway surfaces meet in. This module keeps its vocabulary in
//! persistent face names, applies the model's midsurfaces to a design, and names what comes out.
//!
//! - [`Design::walls`] lists the walls of a body and the faces no wall covers (read-only).
//! - [`Design::midsurfaced`] builds each [`Midsurface`] from the body as the design gives it
//!   (defeatured, before partitions and face merges) and puts the surface body in the place of the
//!   solid, or of the cells partitions cut it into: a mesh of every body is then a shell mesh of
//!   the part, not a solid and a shell mesh of it.
//!
//! A midsurface lives in the FieldCraft model by the persistent names of each wall's two faces
//! and is applied again whenever the design is opened, so a wall made thicker keeps its surface,
//! halfway through the new wall. One that no longer builds is listed in [`Design::errors`]
//! (feature `midsurface <name>`) and leaves the solid as it was.
//!
//! **Names.** The body is `<body>/<name>`. A face is `mid:<A>&<B>` after the two faces it lies
//! between, sorted; a surface in several pieces (a hole the joints cut open) has `…#0`, `…#1`,
//! ordered by centroid, which a set naming `mid:<A>&<B>` selects together. Names do not depend on
//! the order walls are found in.
//!
//! What SolidCraft does not pair (walls that are not flat or cylindrical) is reported, never
//! guessed.

use std::fmt::Display;

use solidcraft_doc::midsurface as mid;
use solidcraft_kernel::history::FaceOrigin;
use solidcraft_kernel::{Body, KernelError, guard};

use fieldcraft_model::Midsurface;
use fieldcraft_model::virtual_faces::{MAX_MIDSURFACE_WALLS, MAX_MIDSURFACES};

use crate::{Design, Error, Face, FeatureError, Result, Shape};

/// A midsurface as built: what it was asked, the surface body and the report. It depends on the
/// solid and the request alone.
#[derive(Debug, Clone)]
pub(crate) struct Built {
    request: Midsurface,
    shape: Shape,
    report: MidsurfaceReport,
}

/// A wall of a body: two of its faces, facing each other across material.
#[derive(Debug, Clone, PartialEq)]
pub struct Wall {
    /// The two faces, by persistent name.
    pub faces: [String; 2],
    /// Its thickness (a drafted wall's mean).
    pub thickness: f64,
    pub thinnest: f64,
    pub thickest: f64,
    /// The angle between its faces (degrees); 0 unless it is drafted.
    pub draft: f64,
    /// Area of its surface before the joints with other walls move its edges.
    pub area: f64,
    /// The share of its smaller face the two faces overlap on (0 to 1).
    pub coverage: f64,
    /// Span over thickness: how thin it is for its size.
    pub aspect: f64,
    /// It lies between two cylinders, not two planes.
    pub round: bool,
    /// Nothing about it needs a decision; else `notes` say what does.
    pub clear: bool,
    /// SolidCraft's notes on it, faces by name.
    pub notes: Vec<String>,
}

/// A face no wall covers.
#[derive(Debug, Clone, PartialEq)]
pub struct Uncovered {
    pub face: String,
    /// Why: `not_plane_or_cylinder`, `out_of_range`, `too_thin`, `no_overlap`, `too_steep`,
    /// `unchecked`, `no_facing_face`, `rim` (of a wall not built), `root_fillet` (a fillet at the root of
    /// two walls, which their joined surfaces cover) or `wall_not_chosen`.
    pub reason: &'static str,
    /// The distance to the face that looks back at it, when one does.
    pub gap: Option<f64>,
}

/// What [`Design::walls`] found.
#[derive(Debug, Clone, PartialEq)]
pub struct Walls {
    /// The largest thickness looked for: the one given, or the one the body suggests.
    pub max_thickness: f64,
    pub walls: Vec<Wall>,
    pub uncovered: Vec<Uncovered>,
    /// How many faces are the thin ends of walls: their walls' surfaces stand for them.
    pub rims: usize,
    /// How many faces the body has.
    pub faces: usize,
}

/// The surface of one wall.
#[derive(Debug, Clone, PartialEq)]
pub struct Sheet {
    /// The wall, its faces by persistent name.
    pub wall: [String; 2],
    /// Its faces on the surface body: one, or its pieces.
    pub faces: Vec<String>,
    pub thickness: f64,
    pub thinnest: f64,
    pub thickest: f64,
    pub draft: f64,
    /// Area (mm²) of openings in one face only, or closed or narrowing between the faces (a
    /// boss, rib, pocket or counterbore stands there), that the surface is filled over.
    pub filled_over: f64,
    /// SolidCraft's notes on the wall and its surface, faces by name; how much is filled over is
    /// `filled_over`.
    pub notes: Vec<String>,
}

/// SolidCraft's note on what a surface is filled over begins so; its area is the pair's
/// `filled_over`.
const FILLED_OVER: &str = "filled over";

/// What a midsurface made ([`Design::midsurfaces`]).
#[derive(Debug, Clone, PartialEq)]
pub struct MidsurfaceReport {
    pub name: String,
    /// The surface body it made.
    pub body: String,
    /// The solid it stands for.
    pub source: String,
    pub sheets: Vec<Sheet>,
    /// The walls it names that have no surface of their own, and why.
    pub unbuilt: Vec<([String; 2], &'static str)>,
    /// The solid's faces it does not cover.
    pub uncovered: Vec<Uncovered>,
}

/// The name of the face halfway between faces `a` and `b`.
pub fn mid_face_name(a: &str, b: &str) -> String {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    format!("mid:{a}&{b}")
}

/// A document error as the kernel's, for [`guard`].
fn kernel<T, E: Display>(r: std::result::Result<T, E>) -> solidcraft_kernel::Result<T> {
    r.map_err(|e| KernelError::Invalid(e.to_string()))
}

/// The name of face `i` of `source`.
fn label(source: &Shape, i: usize) -> String {
    u32::try_from(i).map_or_else(|_| i.to_string(), |i| source.face_label(i))
}

/// The walls of `source` up to `max_thickness` thick (none given: the limit the body suggests),
/// and the limit.
fn analyze(source: &Shape, max_thickness: Option<f64>) -> Result<(mid::Analysis, f64)> {
    let body = &source.body;
    let (mesh, surface) = guard("midsurface", || Ok((body.is_mesh(), body.is_surface())))?;
    if mesh {
        return Err(Error::Invalid(format!("body `{}` is a triangle mesh: a midsurface needs exact faces", source.name)));
    }
    if surface {
        return Err(Error::Invalid(format!("body `{}` is a surface already: mesh.shell meshes it as it is", source.name)));
    }
    let defaults = mid::Options::default();
    let limit = match max_thickness {
        Some(t) if t > 0.0 && t.is_finite() => t,
        Some(_) => return Err(Error::Invalid("the largest thickness must be a positive length".into())),
        None => guard("midsurface", || {
            Ok(kernel(mid::suggested_max_thickness(body, defaults.min_thickness))?.unwrap_or_else(|| mid::probe_max_thickness(body)))
        })?,
    };
    fieldcraft_model::progress::check()?;
    let options = mid::Options { max_thickness: limit, ..defaults };
    let analysis = guard("midsurface", || kernel(mid::analyze(body, &options))).map_err(|e| by_name(e.into(), source))?;
    Ok((analysis, limit))
}

/// Why a face is in no wall, as a code, and the distance to the face that looks back at it.
fn reason(r: &mid::Reason) -> (&'static str, Option<f64>) {
    match r {
        mid::Reason::NotPlanar => ("not_plane_or_cylinder", None),
        mid::Reason::OutOfRange { gap } => ("out_of_range", Some(*gap)),
        mid::Reason::TooThin { gap } => ("too_thin", Some(*gap)),
        mid::Reason::NoOverlap { gap } => ("no_overlap", Some(*gap)),
        mid::Reason::Steep { gap, .. } => ("too_steep", Some(*gap)),
        mid::Reason::Unchecked { .. } => ("unchecked", None),
        mid::Reason::NoFacingFace => ("no_facing_face", None),
        mid::Reason::Rim { .. } => ("rim", None),
        mid::Reason::RootFillet { .. } => ("root_fillet", None),
    }
}

/// Face `i` of `source` as one no wall covers.
fn uncovered(source: &Shape, analysis: &mid::Analysis, i: usize) -> Uncovered {
    let (reason, gap) = analysis.leftovers.iter().find(|l| l.face == i).map_or(("wall_not_chosen", None), |l| reason(&l.reason));
    Uncovered { face: label(source, i), reason, gap }
}

/// `note`, a message of SolidCraft's that names faces by index (`[3, 7]`, `face 12`), with their
/// persistent names.
fn named(note: &str, source: &Shape) -> String {
    let known = |t: &str| t.parse::<usize>().ok().filter(|i| *i < source.faces.len()).map(|i| format!("`{}`", label(source, i)));
    let pair = |t: &str| {
        let (inner, _) = t.strip_prefix('[')?.split_once(']')?;
        let (a, b) = inner.split_once(", ")?;
        Some((format!("{} and {}", known(a)?, known(b)?), inner.len() + 2))
    };
    let mut out = String::with_capacity(note.len());
    let mut rest = note;
    while let Some(at) = rest.find(|c: char| c == '[' || c.is_ascii_digit()) {
        let (before, tail) = rest.split_at(at);
        out.push_str(before);
        let digits = tail.bytes().take_while(u8::is_ascii_digit).count();
        let (text, used) = match tail.get(..digits) {
            Some(number) if digits > 0 => {
                let face = if out.ends_with("face ") { known(number) } else { None };
                (face.unwrap_or_else(|| number.to_string()), digits)
            }
            _ => pair(tail).unwrap_or_else(|| ("[".to_string(), 1)),
        };
        out.push_str(&text);
        rest = tail.get(used..).unwrap_or_default();
    }
    out.push_str(rest);
    out
}

/// SolidCraft's notes with the faces by name; they are its own words, lengths in the design's unit.
fn notes<'a>(from: impl IntoIterator<Item = &'a String>, source: &Shape) -> Vec<String> {
    from.into_iter().map(|n| format!("SolidCraft: {}", named(n, source))).collect()
}

/// `e` with the faces it names by index named.
fn by_name(e: Error, source: &Shape) -> Error {
    match e {
        Error::Invalid(m) => Error::Invalid(named(&m, source)),
        Error::Failed(m) => Error::Failed(named(&m, source)),
        other => other,
    }
}

impl Design {
    /// What the model's midsurfaces made, in order.
    pub fn midsurfaces(&self) -> &[MidsurfaceReport] {
        &self.mids
    }

    /// Whether `body` is a solid (or a cell of one) that a midsurface stands for, and so is not
    /// among the design's bodies.
    pub fn midsurface_stands_for(&self, body: &str) -> bool {
        let solid = self.cell_source(body);
        solid.is_some() && self.body(body).is_none() && self.mids.iter().any(|m| Some(m.source.as_str()) == solid)
    }

    /// The walls of body `body`, as the design gives it (before partitions and face merges), up to
    /// `max_thickness` thick; none given: up to the thickness that takes in every wall that is
    /// clear, and no more.
    pub fn walls(&self, body: &str, max_thickness: Option<f64>) -> Result<Walls> {
        let source = self.source.iter().find(|b| b.name == body).ok_or_else(|| Error::Invalid(format!("no body `{body}`")))?;
        let (analysis, limit) = analyze(source, max_thickness)?;
        let walls = analysis
            .pairs
            .iter()
            .map(|p| Wall {
                faces: p.faces.map(|f| label(source, f)),
                thickness: p.thickness,
                thinnest: p.thinnest,
                thickest: p.thickest,
                draft: p.draft,
                area: p.overlap_area,
                coverage: p.coverage,
                aspect: p.aspect,
                round: p.is_round(),
                clear: p.confidence == mid::Confidence::High,
                notes: notes(&p.notes, source),
            })
            .collect();
        let (rims, open): (Vec<_>, Vec<_>) = analysis.leftovers.iter().partition(|l| matches!(l.reason, mid::Reason::Rim { .. }));
        let uncovered = |l: &mid::Leftover| {
            let (reason, gap) = reason(&l.reason);
            Uncovered { face: label(source, l.face), reason, gap }
        };
        Ok(Walls { max_thickness: limit, walls, uncovered: open.into_iter().map(uncovered).collect(), rims: rims.len(), faces: analysis.faces })
    }

    /// The design with `midsurfaces` built (they replace any applied before by way of
    /// [`Design::partitioned`], whose result this takes): each solid that one builds from, and
    /// the cells partitions cut it into, give their place to the surface body. One that fails (a
    /// body or face that is not there, faces that are not the two sides of a wall) is listed in
    /// [`Design::errors`] and changes nothing.
    pub fn midsurfaced(mut self, midsurfaces: &[Midsurface]) -> Result<Design> {
        if midsurfaces.len() > MAX_MIDSURFACES {
            return Err(Error::Invalid(format!("a design takes at most {MAX_MIDSURFACES} midsurfaces")));
        }
        self.mids = Vec::new();
        let before = std::mem::take(&mut self.built);
        if midsurfaces.is_empty() {
            return Ok(self);
        }
        let source = std::sync::Arc::clone(&self.source);
        let mut made: Vec<Built> = Vec::with_capacity(midsurfaces.len());
        fieldcraft_model::progress::stage("Midsurfaces", Some(midsurfaces.len() as f64), "midsurfaces");
        for (k, m) in midsurfaces.iter().enumerate() {
            fieldcraft_model::progress::count(k as f64);
            fieldcraft_model::progress::check()?;
            let name = format!("{}/{}", m.body, m.name);
            let taken = source.iter().chain(&self.bodies).chain(made.iter().map(|b| &b.shape)).any(|b| b.name == name);
            let built = match source.iter().find(|b| b.name == m.body) {
                None => Err(Error::Invalid(format!("no body `{}`", m.body))),
                Some(_) if taken => Err(Error::Invalid(format!("the design has a body `{name}` already"))),
                Some(solid) => before.iter().find(|b| b.request == *m).map_or_else(|| build(solid, m, &name), |b| Ok(b.clone())),
            };
            match built {
                Ok(built) => made.push(built),
                Err(e @ Error::Model(_)) => return Err(e),
                Err(e) => {
                    self.errors.push(FeatureError { feature: format!("midsurface {}", m.name), message: e.to_string(), bodies: vec![m.body.clone()] })
                }
            }
        }
        // Each solid's surfaces go where it (or its first cell) was.
        self.mids = made.iter().map(|b| b.report.clone()).collect();
        let mut shapes: Vec<Option<Shape>> = made.iter().map(|b| Some(b.shape.clone())).collect();
        let mut bodies = Vec::with_capacity(self.bodies.len());
        for b in std::mem::take(&mut self.bodies) {
            let solid = self.source_of(&b.name);
            let stands = |m: &MidsurfaceReport| Some(m.source.as_str()) == solid;
            if self.mids.iter().any(stands) {
                bodies.extend(self.mids.iter().zip(&mut shapes).filter(|(m, _)| stands(m)).filter_map(|(_, shape)| shape.take()));
            } else {
                bodies.push(b);
            }
        }
        self.built = std::sync::Arc::new(made);
        self.instances = crate::instances::remap_for_bodies(&self.source_instances, &bodies);
        self.bodies = bodies;
        Ok(self)
    }
}

/// The pairs of `analysis` that are the walls `m` names.
fn chosen(source: &Shape, analysis: &mid::Analysis, m: &Midsurface) -> Result<Vec<mid::Pair>> {
    if m.walls.is_empty() || m.walls.len() > MAX_MIDSURFACE_WALLS {
        return Err(Error::Invalid(format!("a midsurface takes 1 to {MAX_MIDSURFACE_WALLS} walls")));
    }
    let index = |name: &str| {
        let i = source.face_index(name).ok_or_else(|| Error::Invalid(format!("body `{}` has no face `{name}`", source.name)))?;
        Ok::<usize, Error>(i as usize)
    };
    let mut out: Vec<mid::Pair> = Vec::with_capacity(m.walls.len());
    for [a, b] in &m.walls {
        let (i, j) = (index(a)?, index(b)?);
        let Some(pair) = analysis.pairs.iter().find(|p| p.faces == [i, j] || p.faces == [j, i]) else {
            let why = |f: usize| analysis.leftovers.iter().find(|l| l.face == f).map_or("in_another_wall", |l| reason(&l.reason).0);
            return Err(Error::Invalid(format!(
                "faces `{a}` ({}) and `{b}` ({}) of body `{}` are not the two sides of a wall within the midsurface's largest thickness",
                why(i),
                why(j),
                source.name
            )));
        };
        if !out.iter().any(|p| p.faces == pair.faces) {
            out.push(pair.clone());
        }
    }
    Ok(out)
}

/// The surfaces of the walls `m` names, as one body named `name`.
fn build(source: &Shape, m: &Midsurface, name: &str) -> Result<Built> {
    let (analysis, _) = analyze(source, Some(m.max_thickness))?;
    let pairs = chosen(source, &analysis, m)?;
    let made =
        guard("midsurface", || kernel(mid::sheets_with(&source.body, &pairs, &mid::Build::default()))).map_err(|e| by_name(e.into(), source))?;
    fieldcraft_model::progress::check()?;
    // The sheets one by one, each knowing its patches: sewing then says which patch each face
    // came from.
    let mut patches: Vec<Body> = Vec::with_capacity(made.len());
    let mut owner: Vec<usize> = Vec::with_capacity(made.len());
    for (i, sheet) in made.iter().enumerate().filter(|(_, s)| !s.collapsed) {
        let bodies =
            guard("midsurface", || kernel(mid::surface_bodies(std::slice::from_ref(sheet), false))).map_err(|e| by_name(e.into(), source))?;
        owner.extend(std::iter::repeat_n(i, bodies.len()));
        patches.extend(bodies);
    }
    let unbuilt: Vec<([String; 2], &'static str)> = pairs
        .iter()
        .filter_map(|p| match made.iter().find(|s| s.faces == p.faces) {
            None => Some((p.faces.map(|f| label(source, f)), "its faces do not cover the same part of the wall")),
            Some(s) if s.collapsed => Some((p.faces.map(|f| label(source, f)), "it lies within the walls it joins, whose surfaces stand for it")),
            Some(_) => None,
        })
        .collect();
    if patches.is_empty() {
        let why: Vec<String> = unbuilt.iter().map(|([a, b], why)| format!("`{a}` and `{b}`: {why}")).collect();
        return Err(Error::Invalid(format!("no wall it names gives a surface ({})", why.join("; "))));
    }
    let (body, sheet_of) = match sew(&patches, &owner) {
        Ok(sewn) => sewn,
        Err(e @ Error::Model(_)) => return Err(e),
        // The stitch's own error stands where no rib corner explains it.
        Err(e) => {
            return Err(match t_corner(source, &made) {
                Ok(Some(corner)) => corner,
                Err(cancelled @ Error::Model(_)) => cancelled,
                Ok(None) | Err(_) => e,
            });
        }
    };
    let mut shape = Shape { name: name.to_string(), body, faces: Vec::new(), face_map: Vec::new(), cuts: Vec::new(), color: source.color };
    let exact = |f: usize| source.faces.get(f).is_some_and(|f| f.exact);
    // Each face after its sheet's wall; the pieces of one sheet numbered by centroid.
    let mut names: Vec<(String, bool)> = sheet_of
        .iter()
        .map(|&i| match made.get(i) {
            Some(s) => (mid_face_name(&label(source, s.faces[0]), &label(source, s.faces[1])), s.faces.iter().all(|&f| exact(f))),
            None => (String::new(), false),
        })
        .collect();
    let mut sheets = Vec::with_capacity(made.len());
    let mut centres: Option<Vec<Option<[f64; 3]>>> = None;
    for (i, s) in made.iter().enumerate().filter(|(_, s)| !s.collapsed) {
        let Some(pair) = pairs.iter().find(|p| p.faces == s.faces) else { continue };
        let mut own: Vec<usize> = (0..sheet_of.len()).filter(|&f| sheet_of.get(f) == Some(&i)).collect();
        if own.len() > 1 {
            if centres.is_none() {
                centres = Some(shape.face_centres(sheet_of.len())?);
            }
            let at = centres.as_deref().unwrap_or_default();
            let size = shape.size()?;
            let centre = |f: usize| at.get(f).copied().flatten().unwrap_or_default();
            own.sort_by(|&x, &y| crate::partition::lexical(&centre(x), &centre(y), size).then(x.cmp(&y)));
            for (k, &f) in own.iter().enumerate() {
                if let Some((n, _)) = names.get_mut(f) {
                    *n = format!("{n}#{k}");
                }
            }
        }
        sheets.push(Sheet {
            wall: s.faces.map(|f| label(source, f)),
            faces: own.iter().filter_map(|&f| names.get(f)).map(|(n, _)| n.clone()).collect(),
            thickness: pair.thickness,
            thinnest: pair.thinnest,
            thickest: pair.thickest,
            draft: pair.draft,
            filled_over: pair.filled_over,
            notes: notes(pair.notes.iter().chain(&s.notes).filter(|n| !n.starts_with(FILLED_OVER)), source),
        });
    }
    shape.faces = names.into_iter().map(|(name, exact)| Face { name, exact, members: Vec::new(), kept_surface: None }).collect();
    let built: Vec<mid::Pair> = pairs.into_iter().filter(|p| made.iter().any(|s| s.faces == p.faces)).collect();
    let missed = guard("midsurface", || Ok(mid::completeness(&analysis, &built).reported))?;
    let report = MidsurfaceReport {
        name: m.name.clone(),
        body: name.to_string(),
        source: source.name.clone(),
        sheets,
        unbuilt,
        uncovered: missed.iter().map(|(f, _)| uncovered(source, &analysis, *f)).collect(),
    };
    Ok(Built { request: m.clone(), shape, report })
}

/// Why sewing `patches` (of the sheets `made`, by `owner`) failed, where the reason is a rib's
/// corner: two joints of a rib, each a T (its rim on two other sheets' rims) or an end in a wall
/// (its rim across another sheet), that end at one point, as where a rib meets the bottom of a
/// tray and its side wall. SolidCraft's stitch does not sew that (SMLib status 1005); one T alone
/// it sews. The rib is the sheet both joints have. `None` where no such corner is found.
fn t_corner(source: &Shape, made: &[mid::Sheet]) -> Result<Option<Error>> {
    type P = [f64; 3];
    let tol = source.size()? * crate::edges::EDGE_TOLERANCE;
    let sub = |a: P, b: P| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let dot = |a: P, b: P| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    // Each sheet's rims: the sides of its polygon as the joints left it (no tessellation: a
    // patch the kernel builds need not tessellate where it failed to sew).
    let sheets: Vec<(usize, &mid::Sheet)> = made.iter().enumerate().filter(|(_, s)| !s.collapsed && s.corners.len() >= 3).collect();
    let mut rims: Vec<(usize, Vec<P>)> = Vec::new();
    for &(i, sheet) in &sheets {
        let n = sheet.corners.len();
        for k in 0..n {
            if let (Some(&a), Some(&b)) = (sheet.corners.get(k), sheet.corners.get((k + 1) % n)) {
                rims.push((i, vec![a, b]));
            }
        }
    }
    // Whether `p` lies on sheet `i` inside its polygon: on its plane within `tol`, and inside
    // its outline (even–odd, in the plane's frame).
    let lies_in = |i: usize, p: P| -> bool {
        let Some(sheet) = made.get(i) else { return false };
        let (Some(&o), Some(&c1)) = (sheet.corners.first(), sheet.corners.get(1)) else { return false };
        let n = sheet.normal;
        if dot(sub(p, o), n).abs() > tol {
            return false;
        }
        let d = sub(c1, o);
        let l = dot(d, d).sqrt();
        if !(l > 0.0) {
            return false;
        }
        let u = d.map(|x| x / l);
        let v = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]];
        let flat = |q: P| (dot(sub(q, o), u), dot(sub(q, o), v));
        let (x, y) = flat(p);
        let k = sheet.corners.len();
        let mut inside = false;
        for j in 0..k {
            let (Some(&a), Some(&b)) = (sheet.corners.get(j), sheet.corners.get((j + 1) % k)) else { continue };
            let ((xa, ya), (xb, yb)) = (flat(a), flat(b));
            if (ya > y) != (yb > y) && x < xa + (y - ya) * (xb - xa) / (yb - ya) {
                inside = !inside;
            }
        }
        inside
    };
    // The joints: each rim with the sheets it lies on, and its ends.
    let mut joints: Vec<(Vec<usize>, [P; 2])> = Vec::new();
    for (i, (sheet, poly)) in rims.iter().enumerate() {
        let (Some(&a), Some(&b), Some(middle)) = (poly.first(), poly.last(), halfway(poly)) else { continue };
        // A side the joints shrank to a point lies on whatever meets there: it is no rim.
        if distance(a, &[b]) <= tol {
            continue;
        }
        // The other rims along this one, counted as rims: two of one sheet are the two sides of
        // a slit the joints cut in it (where a rib's end stands in a wall).
        let along: Vec<usize> = rims
            .iter()
            .enumerate()
            .filter(|(j, (_, p))| *j != i && p.first().zip(p.last()).is_some_and(|(&c, &d)| distance(c, &[d]) > tol) && distance(middle, p) <= tol)
            .map(|(_, (t, _))| *t)
            .collect();
        let mut on_rims = along.clone();
        on_rims.sort_unstable();
        on_rims.dedup();
        let across: Vec<usize> = sheets.iter().map(|&(t, _)| t).filter(|t| t != sheet && !on_rims.contains(t) && lies_in(*t, middle)).collect();
        if along.len() < 2 && across.is_empty() {
            continue;
        }
        let mut on: Vec<usize> = on_rims.into_iter().chain(across).chain([*sheet]).collect();
        on.sort_unstable();
        on.dedup();
        if !joints.iter().any(|(s, _)| *s == on) {
            joints.push((on, [a, b]));
        }
    }
    let near = |p: P, q: P| (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt() <= tol;
    let wall = |k: usize| made.get(k).map(|s| s.faces.map(|f| label(source, f)));
    for (i, (first, ends)) in joints.iter().enumerate() {
        for (second, others) in joints.iter().skip(i + 1) {
            let common: Vec<usize> = first.iter().copied().filter(|x| second.contains(x)).collect();
            let ([rib], true) = (common.as_slice(), ends.iter().any(|&p| others.iter().any(|&q| near(p, q)))) else { continue };
            let Some([ra, rb]) = wall(*rib) else { continue };
            let mut met: Vec<String> =
                first.iter().chain(second).filter(|&&k| k != *rib).filter_map(|&k| wall(k)).map(|[a, b]| format!("`{a}`/`{b}`")).collect();
            met.sort();
            met.dedup();
            // Walls built without the rib keep the cuts it made in them (a slot in the floor,
            // a slit in the wall): the rib's feature taken out, the solid has none.
            let feature = ra
                .split_once(':')
                .map(|(f, _)| f)
                .filter(|f| f.strip_prefix('F').is_some_and(|d| !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit())));
            let way = match feature {
                Some(f) => format!(
                    "take the rib's feature out first, geometry.defeature {{\"name\": \"Rib\", \"features\": [\"{f}\"]}}, and build the midsurface again"
                ),
                None => "take the feature that makes the rib out first (geometry.defeature) and build the midsurface again".to_string(),
            };
            return Ok(Some(Error::Unsupported(format!(
                "the rib between `{ra}` and `{rb}` meets the walls {} at a corner where they join each other; that joint can't be built yet (SolidCraft cannot sew it). To build the walls without the rib, {way}",
                met.join(" and ")
            ))));
        }
    }
    Ok(None)
}

/// The point halfway along a polyline.
fn halfway(poly: &[[f64; 3]]) -> Option<[f64; 3]> {
    let len = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| (b[k] - a[k]).powi(2)).sum::<f64>().sqrt();
    let total: f64 = poly.windows(2).map(|w| len(w[0], w[1])).sum();
    let mut walked = 0.0;
    for w in poly.windows(2) {
        let l = len(w[0], w[1]);
        if l > 0.0 && walked + l >= total / 2.0 {
            let t = (total / 2.0 - walked) / l;
            return Some([0, 1, 2].map(|k| w[0][k] + t * (w[1][k] - w[0][k])));
        }
        walked += l;
    }
    poly.first().copied()
}

/// The distance from `p` to a polyline.
fn distance(p: [f64; 3], poly: &[[f64; 3]]) -> f64 {
    let segment = |a: [f64; 3], b: [f64; 3]| {
        let d = [0, 1, 2].map(|k| b[k] - a[k]);
        let l2: f64 = d.iter().map(|x| x * x).sum();
        let t = if l2 > 0.0 { ((0..3).map(|k| (p[k] - a[k]) * d[k]).sum::<f64>() / l2).clamp(0.0, 1.0) } else { 0.0 };
        (0..3).map(|k| (a[k] + t * d[k] - p[k]).powi(2)).sum::<f64>().sqrt()
    };
    match poly {
        [a] => segment(*a, *a),
        _ => poly.windows(2).map(|w| segment(w[0], w[1])).fold(f64::INFINITY, f64::min),
    }
}

/// `patches` sewn where they share edges, as one body, and by face of it the `owner` of the patch
/// it came from.
fn sew(patches: &[Body], owner: &[usize]) -> Result<(Body, Vec<usize>)> {
    let lost = || Error::Failed("the kernel did not say which wall each face of the midsurface came from".into());
    if let [one] = patches {
        let faces = guard("midsurface", || Ok(one.face_count()))?;
        let i = owner.first().copied().ok_or_else(lost)?;
        return Ok((one.clone(), vec![i; faces]));
    }
    let refs: Vec<&Body> = patches.iter().collect();
    let (body, origins) = guard("midsurface", || {
        // A tolerance of 0: the bodies' own working tolerance.
        let body = solidcraft_kernel::stitch(&refs, 0.0)?;
        let origins: Option<Vec<Option<usize>>> = body.history().filter(|h| h.faces.len() == body.face_count()).map(|h| {
            h.faces
                .iter()
                .map(|f| match f.origins.first() {
                    Some(FaceOrigin::Face { operand, .. }) => Some(*operand),
                    _ => None,
                })
                .collect()
        });
        Ok((body, origins))
    })?;
    let sheets: Option<Vec<usize>> = origins.ok_or_else(lost)?.into_iter().map(|o| owner.get(o?).copied()).collect();
    Ok((body, sheets.ok_or_else(lost)?))
}
