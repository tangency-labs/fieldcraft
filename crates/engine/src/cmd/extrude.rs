//! `mesh.hex.extrude`: hexahedra from a quad section up to a target surface
//! ([`fieldcraft_mesh::hex::extrude_to_surface`]).
//!
//! The section is, in this order: the quadrilaterals of a set (`source_set`: shell elements or
//! element faces); the mesh already on the source faces (element faces tagged with them, or the
//! boundary faces of a neighbouring body's mesh lying on them), whose nodes the extrusion shares
//! so it conforms with that mesh; the body's own quad shells on them (a 2D mesh of the source,
//! replaced with the body's mesh: the hexahedra start from its nodes' places); or a fresh quad
//! mesh of a planar source face. Target and side
//! faces are projected onto through the trimmed B-rep projection that projection blocking uses
//! ([`fieldcraft_mesh::tet::geometry::Tessellation::project_trimmed`]): exact on analytic faces,
//! the tessellation's accuracy on free-form ones.

use std::collections::BTreeMap;

use fieldcraft_geometry::{FaceSurface, Shape};
use fieldcraft_mesh::hex::{ExtrudeLayers, ExtrudePath, ExtrudeRole, ExtrudeSpec, MAX_BIAS, MAX_LAYERS, extrude_plan, extrude_to_surface};
use fieldcraft_mesh::planar::{face_boundary, mesh_region_seeded};
use fieldcraft_mesh::project::Geometry;
use fieldcraft_mesh::seeds::EdgeSeed;
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_mesh::tet::geometry::Tessellation;
use fieldcraft_model::{ElementKind, Entity, GeometryRef, Model, SeedConstraint};
use serde_json::{Value, json};

use super::sizes::DEFAULT_RELATIVE_SIZE;
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const HEX_EXTRUDE: CommandSpec = CommandSpec {
    id: "mesh.hex.extrude",
    label: "Extrude to Surface",
    params: r#"{"source": [{"body": "Post", "face": "F1"}] (the section: faces already meshed, by this body or a neighbour, or one face meshed here, planar or curved) or "source_set": "Section" (a set of quad shell elements or element faces, such as a 2D mesh), "to_surface": [{"body": "Wall", "face": "F7"}] (the target faces the last layer lies on), "sides": [{"body": "Post", "face": "F3"}, …] (optional: the faces the section's sides follow), "direction": [0, 0, 1] or "normal": true (each node along the section's normal toward the target; the default), "layers": 8 or "size": 2.0 (layer thickness, a length; also the size of a section meshed here; default the global size (mesh.size.global), else 1/25 of the body's bounding-box diagonal; a planar section meshed here takes the counts and spacing of the edge and face seeds on its edges, mesh.seed.edge and mesh.seed.face, and of the exact seeds on the target's edges, carried back along the path; an exact seed on an edge along the extrusion sets the layers; an exact seed the extrusion cannot hold (a section taken from a mesh that divides its edge otherwise, a `layers` that disagrees, an edge it does not divide) is refused before anything is meshed, naming it), "bias": 1.0 (last layer's thickness over the first's, 0.001 to 1000), "body": "Post" (the body the elements fill; default: the first source face's body), "tolerance": 0.05 (chordal tolerance of the tessellation, a length; default 1e-3 of each body's diagonal)} — replaces `body`'s mesh with hex8 layers stacked on the section, each node along its own straight path, the last layer on the target surface; with `sides`, every layer's boundary nodes lie on the side faces (which need not be straight) and the interior follows them. A section taken from an existing mesh keeps its nodes, so the extrusion conforms with the neighbour across it. Boundary element faces are tagged with `body`'s source, target and side faces. Reports the layers, counts, quality, the target gap and where the section came from; a path that misses the target, or elements that would invert, is an error that says where"#,
    form: Some(super::forms::HEX_EXTRUDE),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_extrude,
};

/// Most faces in `source`, `to_surface` or `sides`.
const MAX_FACES: usize = 1000;
const DEFAULT_RELATIVE_TOLERANCE: f64 = 1e-3; // unit-factors: relative to the extent
const MIN_RELATIVE_TOLERANCE: f64 = 1e-5;
/// Most quadrilaterals of a section meshed here.
const MAX_SECTION_QUADS: usize = 1_000_000;

/// The bodies the extrusion's faces lie on, and every face it names, with one projection.
struct Faces {
    bodies: Vec<Tessellation>,
    /// Per body: its name, and its faces' names.
    names: Vec<(String, Vec<String>)>,
    /// Face id → (body, B-rep face).
    faces: Vec<(usize, u32)>,
    /// The largest chordal tolerance used.
    tolerance: f64,
}

impl Geometry for Faces {
    fn project(&self, face: u32, p: [f64; 3]) -> Option<[f64; 3]> {
        let &(b, f) = self.faces.get(face as usize)?;
        self.bodies.get(b)?.project_trimmed(f, p)
    }
    fn normal(&self, face: u32, p: [f64; 3]) -> Option<[f64; 3]> {
        let &(b, f) = self.faces.get(face as usize)?;
        self.bodies.get(b)?.face_normal(f, p)
    }
}

impl Faces {
    /// The ids of the faces `refs` names (a name selects all its pieces), loading their bodies.
    fn add(&mut self, s: &Session, refs: &[GeometryRef], tolerance: Option<f64>, key: &str) -> Result<Vec<u32>> {
        let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
        let mut out = Vec::new();
        for r in refs {
            if !matches!(r.entity, Entity::Face(_)) {
                return Err(EngineError::invalid(key, format!("{r} is not a face")));
            }
            let shape = design.body(&r.body).ok_or_else(|| EngineError::invalid(key, format!("no body `{}`", r.body)))?;
            let b = match self.names.iter().position(|(n, _)| *n == shape.name) {
                Some(b) => b,
                None => self.load(shape, tolerance)?,
            };
            let names = self.names.get(b).map(|(_, f)| f.clone()).unwrap_or_default();
            let before = out.len();
            for (i, name) in names.iter().enumerate() {
                if r.selects(&GeometryRef::face(shape.name.as_str(), name.as_str())?) {
                    let id = self.id(b, i as u32);
                    if !out.contains(&id) {
                        out.push(id);
                    }
                }
            }
            if out.len() == before {
                return Err(EngineError::invalid(key, format!("body `{}` has no face `{}`", r.body, r.entity.name().unwrap_or_default())));
            }
        }
        Ok(out)
    }

    fn load(&mut self, shape: &Shape, tolerance: Option<f64>) -> Result<usize> {
        let diag = shape.size()?;
        let tol = tolerance.unwrap_or(DEFAULT_RELATIVE_TOLERANCE * diag);
        if tol < MIN_RELATIVE_TOLERANCE * diag {
            return Err(crate::units::below_diagonal("tolerance", MIN_RELATIVE_TOLERANCE, diag, &format!("body `{}`'s", shape.name)));
        }
        let mesh = shape.tessellate(tol)?;
        let surface = BoundarySurface::new(
            &mesh.positions,
            &mesh.triangles,
            &mesh.tri_face,
            &SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() },
        )
        .map_err(|e| EngineError::context(format!("body `{}`", shape.name), e))?;
        self.bodies.push(Tessellation::new(&surface, super::mesh::analytic_surfaces(shape)));
        self.names.push((shape.name.clone(), shape.faces().iter().map(|f| f.name.clone()).collect()));
        self.tolerance = self.tolerance.max(tol);
        Ok(self.bodies.len() - 1)
    }

    fn id(&mut self, b: usize, f: u32) -> u32 {
        match self.faces.iter().position(|x| *x == (b, f)) {
            Some(i) => i as u32,
            None => {
                self.faces.push((b, f));
                (self.faces.len() - 1) as u32
            }
        }
    }

    /// The body and face name of face `id`.
    fn name(&self, id: u32) -> Option<(&str, &str)> {
        let &(b, f) = self.faces.get(id as usize)?;
        let (body, faces) = self.names.get(b)?;
        Some((body.as_str(), faces.get(f as usize)?.as_str()))
    }
}

/// The section: node coordinates, the model label of each node it shares (none for a fresh
/// section), and its quadrilaterals.
struct Section {
    nodes: Vec<[f64; 3]>,
    labels: Vec<Option<u32>>,
    quads: Vec<[u32; 4]>,
    from: &'static str,
    /// Why a four-sided curved face was meshed free instead of mapped, when it was.
    mapped_fallback: Option<String>,
}

impl Section {
    /// A section of model nodes: each label once, in order of first use.
    fn of_labels(model: &Model, quads: &[[u32; 4]], from: &'static str) -> Result<Section> {
        let mut index: BTreeMap<u32, u32> = BTreeMap::new();
        let mut s = Section { nodes: Vec::new(), labels: Vec::new(), quads: Vec::with_capacity(quads.len()), from, mapped_fallback: None };
        for q in quads {
            let mut local = [0u32; 4];
            for (slot, &l) in local.iter_mut().zip(q) {
                *slot = match index.get(&l) {
                    Some(&i) => i,
                    None => {
                        let xyz = model.nodes().get(&l).map(|n| n.xyz).ok_or_else(|| EngineError::Params(format!("node {l} is not in the model")))?;
                        let i = s.nodes.len() as u32;
                        s.nodes.push(xyz);
                        s.labels.push(Some(l));
                        index.insert(l, i);
                        i
                    }
                };
            }
            s.quads.push(local);
        }
        Ok(s)
    }
}

/// The four corners of element `e`'s face `face` (1-based), when it is a quadrilateral.
fn quad_face(model: &Model, e: u32, face: u8) -> Option<[u32; 4]> {
    let el = model.elements().get(&e)?;
    let local = el.kind.faces().get(usize::from(face).checked_sub(1)?)?;
    if local.len() < 4 || (local.len() != 4 && local.len() != 8) {
        return None;
    }
    let corner = |k: usize| local.get(k).and_then(|&i| el.nodes.get(i)).copied();
    Some([corner(0)?, corner(1)?, corner(2)?, corner(3)?])
}

/// The corners of a quad shell element.
fn quad_shell(model: &Model, e: u32) -> Option<[u32; 4]> {
    let el = model.elements().get(&e)?;
    if !matches!(el.kind, ElementKind::Quad4 | ElementKind::Quad8) {
        return None;
    }
    Some([*el.nodes.first()?, *el.nodes.get(1)?, *el.nodes.get(2)?, *el.nodes.get(3)?])
}

/// The elements of `body`'s mesh.
fn body_elements(model: &Model, body: &str) -> std::collections::BTreeSet<u32> {
    model.body_elements(body).into_iter().collect()
}

/// The quadrilaterals tagged with the faces `refs` names (shell elements filling them, element
/// faces on them), leaving out `exclude`'s elements.
fn tagged_quads(model: &Model, refs: &[GeometryRef], exclude: &std::collections::BTreeSet<u32>) -> Result<Vec<[u32; 4]>> {
    let c = model.classification();
    let mut tags: Vec<u32> = refs.iter().flat_map(|r| c.tags_selected_by(r)).collect();
    tags.sort_unstable();
    tags.dedup();
    let mut out = Vec::new();
    for (&e, t) in c.elements() {
        if exclude.contains(&e) {
            continue;
        }
        if t.region.is_some_and(|r| tags.binary_search(&r).is_ok()) {
            out.push(quad_shell(model, e).ok_or_else(|| EngineError::Params(format!("element {e} on the source face is not a quadrilateral")))?);
        }
        for (&f, tag) in &t.faces {
            if tags.binary_search(tag).is_ok() {
                out.push(
                    quad_face(model, e, f)
                        .ok_or_else(|| EngineError::Params(format!("element {e}'s face {f} on the source face is not a quadrilateral")))?,
                );
            }
        }
    }
    Ok(out)
}

/// The body's own quad shell elements (`own`: its elements) filling the faces `refs` names: a 2D
/// mesh of the source made to be extruded, which the extrusion replaces with its hexahedra.
fn own_shells(model: &Model, refs: &[GeometryRef], own: &std::collections::BTreeSet<u32>) -> Vec<[u32; 4]> {
    let c = model.classification();
    let mut tags: Vec<u32> = refs.iter().flat_map(|r| c.tags_selected_by(r)).collect();
    tags.sort_unstable();
    tags.dedup();
    c.elements()
        .iter()
        .filter(|(e, t)| own.contains(*e) && t.region.is_some_and(|r| tags.binary_search(&r).is_ok()))
        .filter_map(|(&e, _)| quad_shell(model, e))
        .collect()
}

/// The boundary faces of other bodies' meshes (tagged faces) that lie on the source faces.
fn neighbour_quads(model: &Model, geometry: &Faces, source: &[u32], exclude: &std::collections::BTreeSet<u32>) -> Vec<[u32; 4]> {
    let tol = 10.0 * geometry.tolerance.max(crate::units::min_length());
    let on = |p: [f64; 3]| {
        source
            .iter()
            .any(|&f| geometry.project(f, p).is_some_and(|q| (0..3).map(|k| fieldcraft_model::powi(q[k] - p[k], 2)).sum::<f64>().sqrt() <= tol))
    };
    let xyz = |l: u32| model.nodes().get(&l).map(|n| n.xyz);
    let mut out = Vec::new();
    for (&e, t) in model.classification().elements() {
        if exclude.contains(&e) {
            continue;
        }
        for &f in t.faces.keys() {
            let Some(q) = quad_face(model, e, f) else { continue };
            let Some(pts) = q.iter().map(|&l| xyz(l)).collect::<Option<Vec<_>>>() else { continue };
            let centre = pts.iter().fold([0.0; 3], |a, p| [a[0] + p[0] / 4.0, a[1] + p[1] / 4.0, a[2] + p[2] / 4.0]);
            if pts.iter().all(|p| on(*p)) && on(centre) {
                out.push(q);
            }
        }
    }
    out
}

/// A quad mesh of one face of `shape` of about `size`: planar faces by the planar mesher in the
/// face's plane, with the edge seeds `seeds` on the edges they lie on; curved ones by the
/// curved-face mesher ([`fieldcraft_mesh::quad::curved`]) with the nodes on the face's exact
/// surface where it has one, at the size alone.
fn mesh_source_face(shape: &Shape, face: u32, size: f64, tolerance: f64, seeds: &[EdgeSeed]) -> Result<Section> {
    let surfaces = shape.face_surfaces()?;
    let Some(Some(FaceSurface::Plane { normal, point })) = surfaces.get(face as usize).copied() else {
        return mesh_curved_face(shape, face, surfaces.get(face as usize).copied().flatten(), size, tolerance);
    };
    let n = unit(normal).ok_or_else(|| EngineError::Params("the source face has no normal".into()))?;
    let t = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit(cross(n, t)).ok_or_else(|| EngineError::Params("the source face has no normal".into()))?;
    let v = cross(n, u);
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let mesh = shape.tessellate(tolerance)?;
    // The tessellation in the face's frame, the face at z = 0.
    let local: Vec<[f64; 3]> = mesh
        .positions
        .iter()
        .map(|p| {
            let d = [p[0] - point[0], p[1] - point[1], p[2] - point[2]];
            [dot(d, u), dot(d, v), dot(d, n)]
        })
        .collect();
    let weld = mesh.weld_distance.max(tolerance);
    let boundary = face_boundary(&local, &mesh.triangles, &mesh.tri_face, face, weld)?;
    // The seeds in the face's frame, as its boundary is.
    let seeds: Vec<EdgeSeed> = seeds
        .iter()
        .map(|seed| EdgeSeed {
            points: seed
                .points
                .iter()
                .map(|p| {
                    let d = [p[0] - point[0], p[1] - point[1], p[2] - point[2]];
                    [dot(d, u), dot(d, v), dot(d, n)]
                })
                .collect(),
            ..seed.clone()
        })
        .collect();
    let opts = fieldcraft_mesh::quad::QuadOptions { max_elements: MAX_SECTION_QUADS, ..Default::default() };
    let m = mesh_region_seeded(&boundary.loops, ElementKind::Quad4, size, &seeds, weld, &opts)?;
    let at = |xy: [f64; 2]| [0, 1, 2].map(|k| point[k] + xy[0] * u[k] + xy[1] * v[k]);
    let nodes: Vec<[f64; 3]> = m.nodes.iter().map(|xy| at(*xy)).collect();
    let quads = m
        .elements
        .iter()
        .map(|e| match e.as_slice() {
            [a, b, c, d, ..] => Ok([*a, *b, *c, *d]),
            _ => Err(EngineError::Params("the section mesher made an element that is not a quadrilateral".into())),
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(Section { labels: vec![None; nodes.len()], nodes, quads, from: "meshed", mapped_fallback: None })
}

/// A quad mesh of one curved face of `shape` (exact surface `surface`, if it has one).
fn mesh_curved_face(shape: &Shape, face: u32, surface: Option<FaceSurface>, size: f64, tolerance: f64) -> Result<Section> {
    let mesh = shape.tessellate(tolerance)?;
    let body = fieldcraft_mesh::quad::curved::BodyFace {
        positions: &mesh.positions,
        triangles: &mesh.triangles,
        tri_face: &mesh.tri_face,
        face,
        surface: surface.map(super::mesh::analytic_surface),
        // Points are the same point within the tessellation's weld distance, not its chordal
        // tolerance (a face thinner than the tolerance would collapse).
        tolerance: mesh.weld_distance,
    };
    let opts = fieldcraft_mesh::quad::QuadOptions { max_elements: MAX_SECTION_QUADS, ..Default::default() };
    let m = fieldcraft_mesh::quad::curved::face_quad_mesh(&body, size, &opts)?;
    let mesh = m.mesh;
    Ok(Section { labels: vec![None; mesh.nodes.len()], nodes: mesh.nodes, quads: mesh.quads, from: "meshed", mapped_fallback: m.mapped_fallback })
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    (l > 0.0 && l.is_finite()).then(|| a.map(|x| x / l))
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// A list of face references.
fn face_refs(p: &Value, key: &str, required: bool) -> Result<Vec<GeometryRef>> {
    let refs: Vec<GeometryRef> = match p.get(key) {
        None if !required => return Ok(Vec::new()),
        None => return Err(EngineError::param(key, ProblemKind::Required)),
        Some(v) => serde_json::from_value(v.clone()).map_err(|e| EngineError::invalid(key, format!("a list of {{\"body\", \"face\"}}: {e}")))?,
    };
    if refs.len() > MAX_FACES || (required && refs.is_empty()) {
        return Err(EngineError::invalid(key, format!("1 to {MAX_FACES} faces")));
    }
    Ok(refs)
}

/// The body the elements fill: `body`, or the first source face's.
pub(super) fn extrude_body(_: &Session, p: &Value) -> Result<Vec<String>> {
    if let Some(b) = p.get("body") {
        let name = b.as_str().ok_or_else(|| EngineError::param("body", ProblemKind::NotAName))?;
        GeometryRef::body(name)?;
        return Ok(vec![name.to_string()]);
    }
    let source = face_refs(p, "source", false)?;
    let first = source.first().ok_or_else(|| EngineError::Params("give `body` (the body the elements fill) with `source_set`".into()))?;
    Ok(vec![first.body.clone()])
}

/// The quadrilaterals already meshed on `faces` of `body` (2D elements filling them, or element
/// faces of other meshes tagged with them): the section `mesh.hex.extrude` keeps.
pub(super) fn meshed_quads(model: &Model, body: &str, faces: &[String]) -> Result<usize> {
    let refs = faces.iter().map(|f| GeometryRef::face(body, f.as_str())).collect::<std::result::Result<Vec<_>, _>>()?;
    let own = body_elements(model, body);
    Ok(tagged_quads(model, &refs, &own)?.len() + own_shells(model, &refs, &own).len())
}

/// An extrusion read from its parameters: the body it fills, its faces, its section, its paths
/// and its layers.
struct Setup {
    body: String,
    faces: Faces,
    section: Section,
    source_ids: Vec<u32>,
    target_ids: Vec<u32>,
    side_ids: Vec<u32>,
    path: ExtrudePath,
    layers: ExtrudeLayers,
    bias: f64,
}

impl Setup {
    fn spec(&self) -> ExtrudeSpec<'_> {
        ExtrudeSpec {
            nodes: &self.section.nodes,
            quads: &self.section.quads,
            path: self.path,
            targets: &self.target_ids,
            sides: &self.side_ids,
            layers: self.layers,
            bias: self.bias,
            tolerance: self.faces.tolerance.max(crate::units::min_length()),
            max_elements: fieldcraft_model::MAX_ELEMENTS / 8,
        }
    }
}

/// What `mesh.hex.extrude` would stack with `p` (its `size` the global size when unset), without
/// making it: the section, each node's straight path end on the target, and the layer parameters.
pub(super) struct Preview {
    pub(super) nodes: Vec<[f64; 3]>,
    pub(super) quads: Vec<[u32; 4]>,
    pub(super) ends: Vec<[f64; 3]>,
    pub(super) fractions: Vec<f64>,
}

pub(super) fn preview(s: &Session, p: &Value) -> Result<Preview> {
    let p = &super::sizes::sized(s, p);
    let x = setup(s, p)?;
    let plan = extrude_plan(&x.spec(), &x.faces).map_err(|e| EngineError::of_body(&x.body, e))?;
    Ok(Preview { nodes: x.section.nodes, quads: x.section.quads, ends: plan.ends, fractions: plan.fractions })
}

fn hex_extrude(s: &mut Session, p: &Value) -> Result<Value> {
    let p = &super::sizes::sized(s, p);
    let x = setup(s, p)?;
    let m = extrude_to_surface(&x.spec(), &x.faces).map_err(|e| EngineError::of_body(&x.body, e))?;
    write(s, x, &m)
}

/// Read an extrusion's parameters `p`: its faces, its section and its layers.
fn setup(s: &Session, p: &Value) -> Result<Setup> {
    let tolerance = super::hex::number(p, "tolerance")?;
    let size = super::hex::number(p, "size")?;
    let layers = match p.get("layers") {
        None => None,
        Some(v) => Some(
            v.as_u64()
                .filter(|n| (1..=MAX_LAYERS as u64).contains(n))
                .ok_or_else(|| EngineError::invalid("layers", format!("a whole number from 1 to {MAX_LAYERS}")))? as usize,
        ),
    };
    let bias = match p.get("bias") {
        None => 1.0,
        Some(v) => v
            .as_f64()
            .filter(|b| (1.0 / MAX_BIAS..=MAX_BIAS).contains(b))
            .ok_or_else(|| EngineError::invalid("bias", format!("a number from {} to {MAX_BIAS}", 1.0 / MAX_BIAS)))?,
    };
    let path = match (p.get("direction"), p.get("normal")) {
        (Some(d), None) => {
            let d: [f64; 3] = serde_json::from_value(d.clone()).map_err(|_| EngineError::param("direction", ProblemKind::NotAVector { len: 3 }))?;
            if !d.iter().all(|x| x.is_finite()) || unit(d).is_none() {
                return Err(EngineError::invalid("direction", "a vector with a length"));
            }
            ExtrudePath::Direction(d)
        }
        (None, None) => ExtrudePath::Normal,
        (None, Some(n)) => match n.as_bool() {
            Some(true) => ExtrudePath::Normal,
            _ => return Err(EngineError::invalid("normal", "true, or give `direction`")),
        },
        (Some(_), Some(_)) => return Err(EngineError::Params("give `direction` or `normal`, not both".into())),
    };
    let source = face_refs(p, "source", false)?;
    let source_set = match p.get("source_set") {
        None => None,
        Some(v) => Some(v.as_str().ok_or_else(|| EngineError::param("source_set", ProblemKind::NotAName))?.to_string()),
    };
    if source.is_empty() == source_set.is_none() {
        return Err(EngineError::Params("give the section as `source` (faces) or `source_set` (a set), one of them".into()));
    }
    let targets = face_refs(p, "to_surface", true)?;
    let sides = face_refs(p, "sides", false)?;
    let body = extrude_body(s, p)?.into_iter().next().unwrap_or_default();
    GeometryRef::body(body.as_str())?;
    let mut faces = Faces { bodies: Vec::new(), names: Vec::new(), faces: Vec::new(), tolerance: 0.0 };
    let source_ids = faces.add(s, &source, tolerance, "source")?;
    let target_ids = faces.add(s, &targets, tolerance, "to_surface")?;
    let side_ids = faces.add(s, &sides, tolerance, "sides")?;
    if let Some(f) = target_ids.iter().find(|f| source_ids.contains(f) || side_ids.contains(f)) {
        let (b, n) = faces.name(*f).unwrap_or_default();
        return Err(EngineError::Params(format!("face `{n}` of body `{b}` is both a target and a source or side face")));
    }

    // The body's exact edge seeds: along the extrusion they set the layers, on the section (or
    // on a target face, carried back to it along the path) its divisions.
    let placed = place_seeds(s, &faces, &body, &source_ids, &target_ids, &path)?;
    // The section: a set, the mesh already on the source faces, or a fresh mesh of one face.
    let own = body_elements(&s.model, &body);
    let section = match &source_set {
        Some(name) => {
            let r = s.model.resolve_set(name)?;
            let mut quads = Vec::new();
            for &e in &r.elements {
                if let Some(q) = quad_shell(&s.model, e) {
                    quads.push(q);
                }
            }
            for f in &r.faces {
                quads.push(
                    quad_face(&s.model, f.element, f.face).ok_or_else(|| {
                        EngineError::Params(format!("set `{name}`: element {}'s face {} is not a quadrilateral", f.element, f.face))
                    })?,
                );
            }
            if quads.is_empty() {
                return Err(EngineError::Params(format!("set `{name}` has no quadrilaterals (quad shell elements or hex element faces)")));
            }
            Section::of_labels(&s.model, &quads, "set")?
        }
        None => {
            let tagged = tagged_quads(&s.model, &source, &own)?;
            if !tagged.is_empty() {
                Section::of_labels(&s.model, &tagged, "mesh")?
            } else {
                let near = neighbour_quads(&s.model, &faces, &source_ids, &own);
                let drawn = own_shells(&s.model, &source, &own);
                if !near.is_empty() {
                    Section::of_labels(&s.model, &near, "neighbour")?
                } else if !drawn.is_empty() {
                    // Fresh nodes where the shells' are: the body's mesh, shells too, is replaced.
                    let mut section = Section::of_labels(&s.model, &drawn, "mesh")?;
                    section.labels.fill(None);
                    section
                } else {
                    let [id] = source_ids.as_slice() else {
                        return Err(EngineError::Params("the source faces are not meshed: give one face to mesh here, or mesh them first".into()));
                    };
                    let (b, f) = faces.faces.get(*id as usize).copied().ok_or_else(|| EngineError::Params("no source face".into()))?;
                    let name = faces.names.get(b).map(|n| n.0.clone()).unwrap_or_default();
                    let shape = s.design.as_deref().and_then(|d| d.body(&name)).ok_or_else(|| EngineError::Params(format!("no body `{name}`")))?;
                    let extent = shape.size()?;
                    let h = size.unwrap_or(DEFAULT_RELATIVE_SIZE * extent);
                    let mut seeds = super::seeds::edge_seeds(s)?;
                    seeds.extend(placed.carried.iter().cloned());
                    mesh_source_face(shape, f, h, tolerance.unwrap_or(DEFAULT_RELATIVE_TOLERANCE * extent), &seeds)?
                }
            }
        }
    };

    // Every exact seed on the section holds there, or the extrusion is refused before it runs.
    for seed in placed.section.iter().chain(&placed.carried) {
        let made = divisions_along(&section, seed, placed.tol + seed.tolerance);
        if made != seed.count {
            return Err(EngineError::Params(format!(
                "the exact edge seed {} lies on the section, which has {made} divisions there (the section comes from {}): {}",
                seed.describe(),
                section.from,
                if section.from == "meshed" {
                    "change the seed's count to suit the face's other seeds"
                } else {
                    "remesh the section with the seed, or clear it"
                }
            )));
        }
    }
    let layers = match (layers, placed.layers) {
        (Some(n), Some(seed)) if n != seed.count => {
            return Err(EngineError::Params(format!(
                "`layers` is {n} and the exact edge seed {} along the extrusion asks for {}: give one of them",
                seed.describe(),
                seed.count
            )));
        }
        (_, Some(seed)) => Some(seed.count),
        (n, None) => n,
    };
    let layers = match (layers, size) {
        (Some(n), _) => ExtrudeLayers::Count(n),
        (None, Some(h)) => ExtrudeLayers::Size(h),
        (None, None) => {
            let extent = s.design.as_deref().and_then(|d| d.body(&body)).map(Shape::size).transpose()?.unwrap_or(1.0);
            ExtrudeLayers::Size(DEFAULT_RELATIVE_SIZE * extent)
        }
    };
    Ok(Setup { body, faces, section, source_ids, target_ids, side_ids, path, layers, bias })
}

/// Where a body's exact edge seeds lie on an extrusion ([`place_seeds`]).
struct Placed {
    /// The seed along the extrusion, which sets the layers.
    layers: Option<EdgeSeed>,
    /// Seeds on the section's edges.
    section: Vec<EdgeSeed>,
    /// Seeds on a target face's edges, carried back along the path onto the section's plane.
    carried: Vec<EdgeSeed>,
    /// How far a seed's points may lie from the faces (besides its own tolerance).
    tol: f64,
}

/// The exact edge seeds of body `body`, by where they lie: along the extrusion (one end on a
/// source face, the other on a target face), on the section (every point on a source face) or on
/// a target face (carried back along the path onto the plane of a planar source). A seed the
/// extrusion cannot hold is refused, naming it: two along it that disagree, a biased one along it
/// (`bias` sets the spacing), one on a target face of a curved section, and one on no such edge.
fn place_seeds(s: &Session, faces: &Faces, body: &str, source: &[u32], target: &[u32], path: &ExtrudePath) -> Result<Placed> {
    let tol = 2.0 * faces.tolerance;
    let prefix = format!("{body}:");
    let seeds: Vec<EdgeSeed> =
        super::seeds::edge_seeds(s)?.into_iter().filter(|e| e.constraint == SeedConstraint::Exact && e.name.starts_with(&prefix)).collect();
    let mut out = Placed { layers: None, section: Vec::new(), carried: Vec::new(), tol };
    let dist = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| fieldcraft_model::powi(a[k] - b[k], 2)).sum::<f64>().sqrt();
    for seed in seeds {
        let near = seed.tolerance + tol;
        let on = |ids: &[u32], p: [f64; 3]| ids.iter().any(|&f| faces.project(f, p).is_some_and(|q| dist(p, q) <= near));
        let all_on = |ids: &[u32]| seed.points.iter().all(|&p| on(ids, p));
        let (Some(&first), Some(&last)) = (seed.points.first(), seed.points.last()) else { continue };
        if all_on(source) {
            out.section.push(seed);
        } else if all_on(target) {
            // Back along the path onto the source's plane.
            let src = source.first().copied().ok_or_else(|| EngineError::Params("no source face".into()))?;
            let base = faces.project(src, first).ok_or_else(|| EngineError::Params("the source face has no point".into()))?;
            let n = faces.normal(src, base).and_then(unit).ok_or_else(|| EngineError::Params("the source face has no normal".into()))?;
            let planar = seed.points.iter().all(|&p| {
                faces.project(src, p).and_then(|q| faces.normal(src, q)).and_then(unit).is_some_and(|m| {
                    let c = cross(m, n);
                    c.iter().map(|x| x * x).sum::<f64>().sqrt() <= f64::EPSILON.sqrt()
                })
            });
            let d = match path {
                ExtrudePath::Direction(d) => *d,
                ExtrudePath::Normal => n,
            };
            let along_n = d[0] * n[0] + d[1] * n[1] + d[2] * n[2];
            if !planar || along_n.abs() <= f64::EPSILON.sqrt() {
                return Err(EngineError::Params(format!(
                    "the exact edge seed {} lies on a target face, and the section is not a plane it can be carried back to: seed the section's edge instead",
                    seed.describe()
                )));
            }
            let back = |p: [f64; 3]| {
                let h = (0..3).map(|k| (p[k] - base[k]) * n[k]).sum::<f64>() / along_n;
                [0, 1, 2].map(|k| p[k] - h * d[k])
            };
            out.carried.push(EdgeSeed { points: seed.points.iter().map(|&p| back(p)).collect(), ..seed });
        } else if (on(source, first) && on(target, last)) || (on(target, first) && on(source, last)) {
            if seed.bias.is_some() {
                return Err(EngineError::Params(format!(
                    "the exact edge seed {} along the extrusion is biased; the layers' spacing is `bias`: give it there and seed the count alone",
                    seed.describe()
                )));
            }
            match &out.layers {
                Some(other) if other.count != seed.count => {
                    return Err(EngineError::Params(format!(
                        "the exact edge seeds {} and {} both run along the extrusion and ask for different layers: change one",
                        other.describe(),
                        seed.describe()
                    )));
                }
                Some(_) => {}
                None => out.layers = Some(seed),
            }
        } else {
            return Err(EngineError::Params(format!(
                "the exact edge seed {} lies on no edge the extrusion divides (the section, a target face, or along it from one to the other): clear it, or extrude with mesh.hex.generate",
                seed.describe()
            )));
        }
    }
    Ok(out)
}

/// The divisions of `section`'s boundary along `seed`'s polyline: its boundary edges with both
/// ends within `tol` of it.
fn divisions_along(section: &Section, seed: &EdgeSeed, tol: f64) -> usize {
    let mut uses: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for q in &section.quads {
        for k in 0..4 {
            let (a, b) = (q[k], q[(k + 1) % 4]);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let on = |v: u32| section.nodes.get(v as usize).is_some_and(|&p| fieldcraft_mesh::seeds::distance_to(&seed.points, p) <= tol);
    uses.into_iter().filter(|((a, b), n)| *n == 1 && on(*a) && on(*b)).count()
}

/// `mesh.hex.extrude`'s mesh `m` of `setup` written into the session's model, replacing the
/// body's mesh, and its reply.
fn write(s: &mut Session, setup: Setup, m: &fieldcraft_mesh::hex::Extruded) -> Result<Value> {
    let Setup { body, faces, section, source_ids, .. } = setup;
    let body_ref = GeometryRef::body(body.as_str())?;
    // Replace the body's mesh; the section's shared nodes stay.
    let mut model = s.model.clone();
    let cleared = super::replace::clear(&mut model, [body.as_str()]);
    if let Some(l) = section.labels.iter().flatten().find(|l| !model.nodes().contains_key(l)) {
        return Err(EngineError::Params(format!("the section's node {l} belongs to body `{body}`'s mesh, which the extrusion replaces")));
    }
    let n_src = section.nodes.len();
    let fresh = m.nodes.len() - section.labels.iter().flatten().count();
    let (first_node, first_element) = super::fresh_labels(&model, fresh, m.hexes.len())?;
    let mut labels = Vec::with_capacity(m.nodes.len());
    let mut next = first_node;
    for (i, xyz) in m.nodes.iter().enumerate() {
        let shared = if i < n_src { section.labels.get(i).copied().flatten() } else { None };
        labels.push(match shared {
            Some(l) => l,
            None => {
                model.set_node(next, *xyz)?;
                next += 1;
                next - 1
            }
        });
    }
    let body_tag = model.geometry_tag(&body_ref)?;
    for (e, h) in m.hexes.iter().enumerate() {
        let nodes: Vec<u32> = h.iter().map(|&i| labels.get(i as usize).copied().unwrap_or(0)).collect();
        let l = first_element + e as u32;
        model.set_element(l, ElementKind::Hex8, nodes)?;
        model.tag_element(l, body_tag)?;
    }
    // Boundary faces on the body's own B-rep faces get their tags.
    let source_own: Vec<u32> = source_ids.iter().copied().filter(|&f| faces.name(f).is_some_and(|(b, _)| b == body)).collect();
    let mut tags: BTreeMap<u32, u32> = BTreeMap::new();
    for b in &m.boundary {
        let face = match b.role {
            ExtrudeRole::Source => source_own.first().copied(),
            ExtrudeRole::Target(f) | ExtrudeRole::Side(Some(f)) => Some(f),
            ExtrudeRole::Side(None) => None,
        };
        let Some((owner, name)) = face.and_then(|f| faces.name(f)) else { continue };
        if owner != body {
            continue;
        }
        let key = face.unwrap_or_default();
        let tag = match tags.get(&key) {
            Some(&t) => t,
            None => {
                let t = model.geometry_tag(&GeometryRef::face(body.as_str(), name)?)?;
                tags.insert(key, t);
                t
            }
        };
        model.tag_element_face(first_element + b.element, b.face, tag)?;
    }
    let (nodes, elements) = (model.nodes().len(), model.elements().len());
    s.model = model;
    let reply = json!({
        "body": body,
        "section": {"from": section.from, "quadrilaterals": section.quads.len(), "nodes": n_src, "shared_nodes": section.labels.iter().flatten().count(), "mapped_fallback": section.mapped_fallback},
        "layers": m.layers,
        "kind": "hex8",
        "elements": m.hexes.len(),
        "new_nodes": fresh,
        "quality": {"min_scaled_jacobian": m.min_scaled_jacobian, "mean_scaled_jacobian": m.mean_scaled_jacobian},
        "volume": m.gate.volume,
        "max_target_gap": m.max_target_gap,
        "nodes": nodes,
        "model_elements": elements,
    });
    Ok(cleared.report(s, reply))
}

#[cfg(test)]
mod tests;
