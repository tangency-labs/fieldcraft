//! Size controls: `mesh.size.global` sets the model's element size, the one every mesher starts
//! from when its own `size` is not given; `mesh.size.set` asks for elements of a size at vertices,
//! along edges, on faces or bodies, in a box or in a sphere; `mesh.size.growth` sets how fast the
//! size grows away from them; `mesh.size.clear` removes controls and `mesh.size.list` lists them
//! with what each covers in the open design.
//! Controls live in the model (`fieldcraft_model::sizes`), are saved with it, and every mesher
//! reads them through [`Sizing`]: the tetrahedral mesher bakes them into its graded size field,
//! the structured hex meshers and the octree take the exact graded field
//! ([`fieldcraft_mesh::size::RegionSize`]), and the block projection (`mesh.hex.project`) divides
//! its block edges by it.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use fieldcraft_geometry::{Design, Edge, Shape, Vertex};
use fieldcraft_mesh::size::{LocalSize, MidsideRule, MidsideRules, Region, RegionSize};
use fieldcraft_mesh::tet::QualityOptions;
use fieldcraft_model::{Entity, GeometryRef, SizeControl, SizeRegion};
use serde::Deserialize;
use serde_json::{Value, json};

use super::opt;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most controls one `mesh.size.clear` names.
const MAX_NAMES: usize = 10_000;
/// The chordal tolerance of the tessellation a face control is resolved on, relative to the
/// body's diagonal (as the meshers' default).
const FACE_TOLERANCE: f64 = 1e-3; // unit-factors: relative to the body's diagonal

pub const SIZE_GLOBAL: CommandSpec = CommandSpec {
    id: "mesh.size.global",
    label: "Global Size",
    params: r#"{"size": 5 (a length)} — the model's element size: every mesher (mesh.tet.generate, mesh.hex.*, mesh.hex.octree, mesh.shell, mesh.cells, mesh.planar) meshes at it when its own `size` is not given, refined by edge seeds and local sizes (mesh.size.set). A mesher's `size` still wins for its run. Saved with the model; mesh.size.global.clear removes it"#,
    form: Some(super::forms::SIZE_GLOBAL),
    kind: CommandKind::Model,
    requires: &[],
    run: size_global,
};

pub const SIZE_GLOBAL_CLEAR: CommandSpec = CommandSpec {
    id: "mesh.size.global.clear",
    label: "Clear Global Size",
    params: "{} — removes the model's element size: a mesher run without `size` takes its own default again",
    form: Some(&[]),
    kind: CommandKind::Model,
    requires: &[Requirement::GlobalSize],
    run: size_global_clear,
};

pub const SIZE_SET: CommandSpec = CommandSpec {
    id: "mesh.size.set",
    label: "Refine Mesh",
    params: r#"{"name": "Hole", "size": 0.5, and one of "vertices": [{"body": "Body1", "vertex": "F1|F2|F3"}, …], "edges": [{"body": "Body1", "edge": "F1|F2"}, …], "faces": [{"body": "Body1", "face": "F3"}, …] (persistent names, geometry.bodies; an edge without its `~k` number or a face without its `#k` takes every piece), "bodies": ["Body1", …], "box": {"min": [x, y, z], "max": [x, y, z]}, "sphere": {"center": [x, y, z], "radius": r}, "growth"?: 0.1 (0.05..=2; default the model's rate, mesh.size.growth), "project_midside"?: true | false (second-order elements: true puts the mid-side nodes of the element edges whose middle lies within `size` of the region on the geometry, false leaves them on their chords; default as the mesher puts them elsewhere, on the geometry in mesh.tet.generate and by its own `project_midside` in mesh.shell)} — refines the mesh locally: adds the size control `name`, or replaces it: elements of about `size` at those vertices, along those edges, on those faces, in those bodies, in the box or in the sphere. Every mesher honours it: the size at a point is the smallest of the mesher's size and, over the controls, a control's size plus its growth rate (its own `growth`, else mesh.size.growth) times the distance to its region, so elements grow away from it gradually: neighbouring elements differ by about 1 + rate (0.1: about 1.1 times, 0.5: about 1.5 times). A control finer than the mesher's size refines; a coarser one changes nothing, except on whole bodies, where it is the body's size in place of the mesher's `size` (meshers that mesh several bodies together, mesh.hex.blocks and mesh.cells, take it as a control on the body's surface; mesh.tet.generate's `together` meshing keeps it the body's size and, with a `growth` of its own, grades the bodies beside it from its surface at that rate). An edge or vertex takes a size here; mesh.seed.edge gives an edge an exact count or a bias instead. `project_midside` is honoured by mesh.tet.generate and mesh.shell, the other meshers place their mid-side nodes themselves; where the regions of several controls that give it meet, the finest one's decides. Saved with the model; mesh.size.list shows it"#,
    form: Some(super::forms::SIZE_SET),
    kind: CommandKind::Model,
    requires: &[],
    run: size_set,
};

pub const SIZE_GROWTH: CommandSpec = CommandSpec {
    id: "mesh.size.growth",
    label: "Size Growth",
    params: r#"{"rate": 0.3 (0.05..=2; omitted or null: back to the default, 0.3)} — the size field's growth rate: the largest change of element size per unit length away from a size control or an edge seed. mesh.tet.generate's `grading` overrides it for one run"#,
    form: Some(super::forms::SIZE_GROWTH),
    kind: CommandKind::Model,
    requires: &[],
    run: size_growth,
};

pub const SIZE_CLEAR: CommandSpec = CommandSpec {
    id: "mesh.size.clear",
    label: "Clear Local Sizes",
    params: r#"{"names"?: ["Hole", …]} — removes these size controls, or every one"#,
    form: Some(super::forms::SIZE_CLEAR),
    kind: CommandKind::Model,
    requires: &[Requirement::SizeControl],
    run: size_clear,
};

pub const SIZE_LIST: CommandSpec = CommandSpec {
    id: "mesh.size.list",
    label: "Local Sizes",
    params: "{} — the size controls by name, each with its region, size and growth rate (`own_growth`: its own, not the model's), `project_midside` (null: as the mesher does) and, for vertices, edges, faces and bodies, what it covers in the open design (`stale`: names the design no longer has), and the model's growth rate",
    form: Some(&[]),
    kind: CommandKind::Model,
    requires: &[],
    run: size_list,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BoxParams {
    min: [f64; 3],
    max: [f64; 3],
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SphereParams {
    center: [f64; 3],
    radius: f64,
}

fn size_set(s: &mut Session, p: &Value) -> Result<Value> {
    let name: String = opt(p, "name")?.ok_or_else(|| EngineError::Params("`name` is required".into()))?;
    let size: f64 = opt(p, "size")?.ok_or_else(|| EngineError::Params("`size` is required: the element size".into()))?;
    let vertices: Option<Vec<GeometryRef>> = opt(p, "vertices")?;
    let edges: Option<Vec<GeometryRef>> = opt(p, "edges")?;
    let faces: Option<Vec<GeometryRef>> = opt(p, "faces")?;
    let bodies: Option<Vec<String>> = opt(p, "bodies")?;
    let boxed: Option<BoxParams> = opt(p, "box")?;
    let sphere: Option<SphereParams> = opt(p, "sphere")?;
    let growth: Option<f64> = opt(p, "growth")?;
    let project_midside: Option<bool> = opt(p, "project_midside")?;
    let one_of = || EngineError::Params("give one of `vertices`, `edges`, `faces`, `bodies`, `box` or `sphere`".into());
    let given = [vertices.is_some(), edges.is_some(), faces.is_some(), bodies.is_some(), boxed.is_some(), sphere.is_some()];
    if given.iter().filter(|g| **g).count() != 1 {
        return Err(one_of());
    }
    // A list names one kind of geometry, the one it is called after.
    let of_kind = |key: &str, kind: &str, refs: Vec<GeometryRef>| match refs.iter().find(|r| r.entity.kind() != kind) {
        Some(r) => Err(EngineError::Params(format!("`{key}` lists the {r}; name {key} as {{body, {kind}}}"))),
        None => Ok(SizeRegion::Geometry(refs)),
    };
    let region = if let Some(vertices) = vertices {
        of_kind("vertices", "vertex", vertices)?
    } else if let Some(edges) = edges {
        of_kind("edges", "edge", edges)?
    } else if let Some(faces) = faces {
        of_kind("faces", "face", faces)?
    } else if let Some(bodies) = bodies {
        SizeRegion::Geometry(bodies.into_iter().map(|b| GeometryRef::new(b, Entity::Body)).collect::<fieldcraft_model::Result<_>>()?)
    } else if let Some(b) = boxed {
        SizeRegion::Box { min: b.min, max: b.max }
    } else if let Some(sp) = sphere {
        SizeRegion::Sphere { center: sp.center, radius: sp.radius }
    } else {
        return Err(one_of());
    };
    let control = SizeControl { region, size, growth, project_midside };
    // Geometry must be the open design's, when there is one.
    let mut found = Found::default();
    if let (Some(design), SizeRegion::Geometry(refs)) = (s.design.as_deref(), &control.region) {
        for r in refs {
            if covered(design, r, &mut found)?.is_empty() {
                return Err(EngineError::Params(format!("the design has no {r} (geometry.bodies lists the faces, edges and vertices)")));
            }
        }
    }
    s.model.set_size_control(&name, control.clone())?;
    Ok(report(s, &name, &control, &mut found))
}

fn size_global(s: &mut Session, p: &Value) -> Result<Value> {
    let size: f64 = opt(p, "size")?.ok_or_else(|| EngineError::Params("`size` is required: the model's element size".into()))?;
    s.model.set_global_size(Some(size))?;
    Ok(json!({"size": size}))
}

fn size_global_clear(s: &mut Session, _: &Value) -> Result<Value> {
    // Its requirement has refused a model without one.
    s.model.set_global_size(None)?;
    Ok(json!({"cleared": true}))
}

fn size_growth(s: &mut Session, p: &Value) -> Result<Value> {
    let rate: Option<f64> = opt(p, "rate")?;
    s.model.set_size_growth(rate)?;
    Ok(json!({"growth": s.model.size_growth(), "default": !s.model.size_growth_set()}))
}

fn size_clear(s: &mut Session, p: &Value) -> Result<Value> {
    let names: Option<Vec<String>> = opt(p, "names")?;
    let cleared = match names {
        None => {
            let all: Vec<String> = s.model.size_controls().keys().cloned().collect();
            if all.is_empty() {
                return Err(EngineError::Params("the model has no size controls".into()));
            }
            for n in &all {
                s.model.remove_size_control(n)?;
            }
            all.len()
        }
        Some(names) => {
            if names.is_empty() || names.len() > MAX_NAMES {
                return Err(EngineError::Params(format!("`names` must list 1 to {MAX_NAMES} size controls")));
            }
            for n in &names {
                s.model.remove_size_control(n)?;
            }
            names.len()
        }
    };
    Ok(json!({"cleared": cleared, "left": s.model.size_controls().len()}))
}

fn size_list(s: &mut Session, _: &Value) -> Result<Value> {
    let mut found = Found::default();
    let controls: serde_json::Map<String, Value> = s.model.size_controls().iter().map(|(n, c)| (n.clone(), report(s, n, c, &mut found))).collect();
    Ok(json!({"controls": controls, "growth": s.model.size_growth(), "global": s.model.global_size()}))
}

/// The edges and vertices of the bodies asked for: finding them tessellates the body, so once for
/// all the names looked up on it.
#[derive(Default)]
struct Found(BTreeMap<String, (Vec<Edge>, Vec<Vertex>)>);

impl Found {
    fn on(&mut self, body: &Shape) -> Result<&(Vec<Edge>, Vec<Vertex>)> {
        let on: &(Vec<Edge>, Vec<Vertex>) = match self.0.entry(body.name.clone()) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => e.insert(body.edges_and_vertices()?),
        };
        Ok(on)
    }
}

/// A control's report: its definition and, for geometry, the names each reference covers in the
/// open design.
fn report(s: &Session, name: &str, c: &SizeControl, found: &mut Found) -> Value {
    let mut v = json!({
        "name": name,
        "size": c.size,
        "region": c.region,
        "growth": c.growth.unwrap_or(s.model.size_growth()),
        "own_growth": c.growth.is_some(),
        "project_midside": c.project_midside,
    });
    if let (SizeRegion::Geometry(refs), Some(design)) = (&c.region, s.design.as_deref()) {
        let on: Vec<Value> = refs.iter().map(|r| json!({"target": r.to_string(), "covers": covered(design, r, found).unwrap_or_default()})).collect();
        v["stale"] = json!(on.iter().any(|o| o["covers"].as_array().is_none_or(Vec::is_empty)));
        v["on"] = json!(on);
    }
    v
}

/// The faces a face reference selects (its `#k` pieces too), the edges an edge reference selects
/// (its `~k` pieces too), or the vertex or body a reference names.
fn covered(design: &Design, r: &GeometryRef, found: &mut Found) -> Result<Vec<String>> {
    let Some(body) = design.body(&r.body) else { return Ok(Vec::new()) };
    let on = |entity: Entity| selects(r, &body.name, entity);
    Ok(match r.entity {
        Entity::Body => vec![body.name.clone()],
        Entity::Face(_) => body.faces().iter().map(|f| f.name.clone()).filter(|f| on(Entity::Face(f.clone()))).collect(),
        Entity::Edge(_) => found.on(body)?.0.iter().map(|e| e.name.clone()).filter(|e| on(Entity::Edge(e.clone()))).collect(),
        Entity::Vertex(_) => found.on(body)?.1.iter().map(|v| v.name.clone()).filter(|v| on(Entity::Vertex(v.clone()))).collect(),
    })
}

fn selects(r: &GeometryRef, body: &str, entity: Entity) -> bool {
    GeometryRef::new(body, entity).is_ok_and(|g| r.selects(&g))
}

/// A mesher's parameters `p` with the model's global size as their `size` when they give none:
/// the size it meshes at, refined by seeds and size controls as a given size is. A `size` given
/// wins; with neither, `p` is as given and the mesher takes its own default.
pub(crate) fn sized(s: &Session, p: &Value) -> Value {
    let mut out = p.clone();
    if p.get("size").is_none_or(Value::is_null)
        && let (Some(global), Some(o)) = (s.model.global_size(), out.as_object_mut())
    {
        o.insert("size".into(), json!(global));
    }
    out
}

/// A mesher's element size relative to the bounding-box diagonal of what it meshes, when neither
/// its `size` nor the global size is given: about 25 elements across the part.
pub(crate) const DEFAULT_RELATIVE_SIZE: f64 = 1.0 / 25.0;

/// The diagonal of the joint bounding box of `shapes`, in the geometry's units; an error when
/// they have no extent.
pub(crate) fn joint_diagonal<'a>(shapes: impl IntoIterator<Item = &'a Shape>) -> Result<f64> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for shape in shapes {
        let m = shape.measure()?;
        for k in 0..3 {
            lo[k] = lo[k].min(m.bbox_min[k]);
            hi[k] = hi[k].max(m.bbox_max[k]);
        }
    }
    let diagonal = (0..3).map(|k| (hi[k] - lo[k]).powi(2)).sum::<f64>().sqrt();
    if diagonal > 0.0 && diagonal.is_finite() { Ok(diagonal) } else { Err(EngineError::Params("the bodies have no extent".into())) }
}

/// The element size, in SI, mesher `command` with parameters `p` meshes its bodies at (`body` or
/// `bodies`, else every body of the open design) when neither its `size` nor the global size is
/// given: the smallest and largest over the bodies. The structured hex meshers and the shell
/// mesher take [`DEFAULT_RELATIVE_SIZE`] of the bodies' joint diagonal (one size for the run); the
/// octree takes it of each body's diagonal; the tetrahedral mesher's base size is the diagonal
/// (joint for automatic joining, per body otherwise) over [`fieldcraft_mesh::tet::DEFAULT_ELEMENTS_ACROSS`],
/// refined below it at curves and thin walls. An unknown body, or a command with no automatic size, is an error.
pub fn automatic_size(s: &Session, command: &str, p: &Value) -> Result<(f64, f64)> {
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let (names, automatic_join) = if command == "mesh.tet.generate" {
        let (mode, names) = super::tet_join::selection(s, p)?;
        (names, matches!(mode, super::tet_join::Mode::Automatic(_)))
    } else {
        (super::hex::targets(s, p)?, false)
    };
    let shapes = names.iter().map(|n| design.body(n).ok_or_else(|| super::hex::no_body(s, n))).collect::<Result<Vec<&Shape>>>()?;
    let each = || shapes.iter().map(|b| Ok(b.size()?)).collect::<Result<Vec<f64>>>();
    let sizes: Vec<f64> = match command {
        "mesh.hex.generate" | "mesh.hex.sweep" | "mesh.hex.mapped" | "mesh.shell" => {
            vec![DEFAULT_RELATIVE_SIZE * joint_diagonal(shapes.iter().copied())?]
        }
        "mesh.hex.octree" => each()?.into_iter().map(|d| DEFAULT_RELATIVE_SIZE * d).collect(),
        "mesh.tet.generate" if automatic_join && shapes.len() > 1 => {
            vec![joint_diagonal(shapes.iter().copied())? / fieldcraft_mesh::tet::DEFAULT_ELEMENTS_ACROSS]
        }
        "mesh.tet.generate" => each()?.into_iter().map(|d| d / fieldcraft_mesh::tet::DEFAULT_ELEMENTS_ACROSS).collect(),
        other => return Err(EngineError::Params(format!("`{other}` has no automatic size"))),
    };
    let lo = sizes.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = sizes.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let si = crate::units::geometry_length;
    if lo > 0.0 && hi.is_finite() { Ok((si(lo), si(hi))) } else { Err(EngineError::Params("the bodies have no extent".into())) }
}

/// The model's size controls resolved on the open design, as the meshers take them.
#[derive(Debug, Clone, Default)]
pub(crate) struct Sizing {
    /// Local sizes at vertices, along edges, on faces, in boxes and in spheres.
    pub(crate) locals: Vec<LocalSize>,
    /// Where the mid-side nodes near the controls that say so lie, for the meshers that take it
    /// (mesh.tet.generate and mesh.shell). The same for every body, so the nodes bodies share
    /// are decided alike.
    pub(crate) midside: MidsideRules,
    /// Per body, the size its body controls set.
    pub(crate) bodies: BTreeMap<String, f64>,
    /// Per body, its body controls' sizes and own growth rates: for the meshers that take them on
    /// the body's surface. Which of them matter ([`finest_somewhere`]) is decided there, where the
    /// rate of those without their own is known.
    body_controls: BTreeMap<String, Vec<(f64, Option<f64>)>>,
    /// Per body, its boundary surface's triangles (for the meshers that take a body control as
    /// a local size on its surface).
    surfaces: BTreeMap<String, Vec<[[f64; 3]; 3]>>,
    pub(crate) growth: f64,
}

/// The triangles of `shape`'s faces that `select` picks.
fn triangles(shape: &Shape, select: impl Fn(&str) -> bool) -> Result<Vec<[[f64; 3]; 3]>> {
    let tolerance = FACE_TOLERANCE * shape.size()?;
    let mesh = shape.tessellate(tolerance)?;
    let names = shape.faces();
    let point = |i: u32| mesh.positions.get(i as usize).copied();
    Ok(mesh
        .triangles
        .iter()
        .zip(&mesh.tri_face)
        .filter(|(_, f)| names.get(**f as usize).is_some_and(|n| select(&n.name)))
        .filter_map(|(t, _)| Some([point(t[0])?, point(t[1])?, point(t[2])?]))
        .collect())
}

/// The rules on mid-side nodes alone, for a mesher that does not take the size controls.
pub(crate) fn midside_rules(s: &Session) -> Result<MidsideRules> {
    // Only the controls with a rule are resolved: a control that only sets a size, on a body that
    // does not tessellate say, is nothing to that mesher.
    Ok(resolved(s, |c| c.project_midside.is_some())?.midside)
}

/// Resolve the model's size controls on the open design. Controls on geometry the design does not
/// have are left out (mesh.size.list shows them as stale).
pub(crate) fn sizing(s: &Session) -> Result<Sizing> {
    resolved(s, |_| true)
}

/// [`sizing`] of the size controls `takes` picks.
fn resolved(s: &Session, takes: impl Fn(&SizeControl) -> bool) -> Result<Sizing> {
    let mut out = Sizing { growth: s.model.size_growth(), ..Sizing::default() };
    let mut found = Found::default();
    let mut rules = Vec::new();
    for c in s.model.size_controls().values().filter(|c| takes(c)) {
        // Where the control's size is a local one, and the surfaces of the bodies whose own size
        // it is.
        let (mut regions, mut whole) = (Vec::new(), Vec::new());
        match &c.region {
            SizeRegion::Box { min, max } => regions.push(Region::Box { lo: *min, hi: *max }),
            SizeRegion::Sphere { center, radius } => regions.push(Region::Sphere { center: *center, radius: *radius }),
            SizeRegion::Geometry(refs) => {
                let Some(design) = s.design.as_deref() else { continue };
                let (mut tris, mut points) = (Vec::new(), Vec::new());
                for r in refs {
                    let Some(shape) = design.body(&r.body) else { continue };
                    match &r.entity {
                        Entity::Body => {
                            let size = out.bodies.entry(shape.name.clone()).or_insert(c.size);
                            *size = size.min(c.size);
                            out.body_controls.entry(shape.name.clone()).or_default().push((c.size, c.growth));
                            if !out.surfaces.contains_key(&shape.name) {
                                out.surfaces.insert(shape.name.clone(), triangles(shape, |_| true)?);
                            }
                            if c.project_midside.is_some()
                                && let Some(surface) = out.surfaces.get(&shape.name)
                            {
                                whole.push(Region::Triangles(surface.clone()));
                            }
                        }
                        Entity::Face(_) => tris.extend(triangles(shape, |f| selects(r, &shape.name, Entity::Face(f.into())))?),
                        // A region per edge: the size field looks only at those near a point.
                        Entity::Edge(_) => {
                            let on = |e: &&Edge| selects(r, &shape.name, Entity::Edge(e.name.clone()));
                            regions.extend(found.on(shape)?.0.iter().filter(on).map(|e| Region::Segments(segments(&e.points))));
                        }
                        Entity::Vertex(_) => {
                            let on = |v: &&Vertex| selects(r, &shape.name, Entity::Vertex(v.name.clone()));
                            points.extend(found.on(shape)?.1.iter().filter(on).map(|v| [v.point; 2]));
                        }
                    }
                }
                if !tris.is_empty() {
                    regions.push(Region::Triangles(tris));
                }
                if !points.is_empty() {
                    regions.push(Region::Segments(points));
                }
            }
        }
        if let Some(project) = c.project_midside {
            rules.extend(regions.iter().cloned().chain(whole).map(|region| MidsideRule { region, size: c.size, project }));
        }
        out.locals.extend(regions.into_iter().map(|region| LocalSize { region, size: c.size, growth: c.growth }));
    }
    out.midside = MidsideRules::new(rules);
    Ok(out)
}

/// The segments of a polyline.
fn segments(points: &[[f64; 3]]) -> Vec<[[f64; 3]; 2]> {
    points.iter().zip(points.iter().skip(1)).map(|(a, b)| [*a, *b]).collect()
}

/// The controls `(size, growth)` each of which is the finest at some distance: those no other is
/// at least as fine as and grows no faster than (`growth` `None`: at the rate `inherited`). A
/// coarser control with a slower rate stays, the finer one farther away.
fn finest_somewhere(controls: impl IntoIterator<Item = (f64, Option<f64>)>, inherited: f64) -> Vec<(f64, Option<f64>)> {
    let rate = |g: Option<f64>| g.unwrap_or(inherited);
    let mut front: Vec<(f64, Option<f64>)> = Vec::new();
    for (size, growth) in controls {
        if front.iter().any(|&(s, g)| s <= size && rate(g) <= rate(growth)) {
            continue;
        }
        front.retain(|&(s, g)| !(size <= s && rate(growth) <= rate(g)));
        front.push((size, growth));
    }
    front
}

impl Sizing {
    /// The size of `body` meshed alone: its body control's, else `size`.
    pub(crate) fn body_size(&self, body: &str, size: f64) -> f64 {
        self.bodies.get(body).copied().unwrap_or(size)
    }

    /// The sizing of several bodies meshed together at one size, so the curves and faces they
    /// share are divided alike: every control on part of a body, in a box or a sphere, and each body control as a
    /// local size on that body's surface.
    pub(crate) fn joint(&self, bodies: &[&str]) -> Sizing {
        self.joint_at(bodies, self.growth)
    }

    /// [`Self::joint`] for a mesher that grades the controls without a rate of their own at
    /// `inherited` (its command's `grading`) in place of the model's rate.
    pub(crate) fn joint_at(&self, bodies: &[&str], inherited: f64) -> Sizing {
        let mut locals = self.locals.clone();
        for b in bodies {
            if let (Some(controls), Some(tris)) = (self.body_controls.get(*b), self.surfaces.get(*b)) {
                for (size, growth) in finest_somewhere(controls.iter().copied(), inherited) {
                    locals.push(LocalSize { region: Region::Triangles(tris.clone()), size, growth });
                }
            }
        }
        Sizing { locals, midside: self.midside.clone(), growth: self.growth, ..Sizing::default() }
    }

    /// This sizing with the body controls on `bodies` that have a growth rate of their own also
    /// taken as local sizes on their bodies' surfaces, each body keeping its body control's size:
    /// for the meshers that mesh bodies together at their own sizes (mesh.tet.generate's
    /// `together` meshing), where such a rate grades the bodies beside the control's from its
    /// surface. A body control at the model's rate stays its body's size only.
    pub(crate) fn with_graded_bodies(mut self, bodies: &[&str]) -> Sizing {
        for b in bodies {
            if let (Some(controls), Some(tris)) = (self.body_controls.get(*b), self.surfaces.get(*b)) {
                // Compared among themselves: one at the model's rate, however fine, does not reach
                // the bodies beside it.
                for (size, growth) in finest_somewhere(controls.iter().copied().filter(|c| c.1.is_some()), self.growth) {
                    self.locals.push(LocalSize { region: Region::Triangles(tris.clone()), size, growth });
                }
            }
        }
        self
    }

    /// The graded field of `body` meshed at `size` (its body control's size in place of it).
    pub(crate) fn field(&self, body: &str, size: f64) -> Result<RegionSize> {
        Ok(RegionSize::new(self.body_size(body, size), self.growth, self.locals.clone())?)
    }

    /// The graded field of the controls on part of a body, in a box or a sphere, about a size already chosen (body
    /// controls taken into it, or a mesh plan's size), for a mesher that takes a uniform size
    /// and an optional field; `None` when no control refines it.
    pub(crate) fn local_field(&self, size: f64) -> Result<Option<RegionSize>> {
        Ok(Some(RegionSize::new(size, self.growth, self.locals.clone())?).filter(|f| !f.is_uniform()))
    }

    /// The tetrahedral mesher's options for `body`: its body control's size in place of the
    /// global one, the local sizes, where the mid-edge nodes near them lie, and the growth rate unless the command gives `grading`.
    pub(crate) fn tet_options(&self, body: &str, p: &Value, o: &QualityOptions) -> QualityOptions {
        QualityOptions {
            size: self.bodies.get(body).copied().or(o.size),
            locals: self.locals.clone(),
            midside: self.midside.clone(),
            grading: if p.get("grading").is_some() { o.grading } else { self.growth },
            ..o.clone()
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use fieldcraft_mesh::size::SizeField;

    fn plate() -> (Session, std::path::PathBuf) {
        super::super::datum::tests::plate()
    }

    /// The name of the plate's face that lies in the plane x = `x`.
    pub(crate) fn face_at_x(s: &Session, x: f64) -> String {
        let body = s.design.as_ref().unwrap().body("Body1").unwrap();
        let mesh = body.tessellate(0.1).unwrap();
        let faces = body.faces();
        (0..faces.len())
            .find(|&f| {
                let mut pts = mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, g)| **g as usize == f).flat_map(|(t, _)| t.iter());
                pts.clone().next().is_some() && pts.all(|&v| (mesh.positions[v as usize][0] - x).abs() < 1e-6)
            })
            .map(|f| faces[f].name.clone())
            .unwrap()
    }

    /// Every element edge of the model's tet4 or hex8 elements, once: its two end points, in
    /// millimetres as the design is.
    fn edges(s: &Session) -> Vec<([f64; 3], [f64; 3])> {
        const TET: &[[usize; 2]] = &[[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
        const HEX: &[[usize; 2]] = &[[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]];
        let mut seen = std::collections::BTreeSet::new();
        let mut out = Vec::new();
        for e in s.model.elements().values() {
            let pairs = if e.nodes.len() == 4 { TET } else { HEX };
            for [a, b] in pairs {
                let (a, b) = (e.nodes[*a], e.nodes[*b]);
                if seen.insert((a.min(b), a.max(b))) {
                    let mm = crate::units::to_geometry_point;
                    out.push((mm(s.model.nodes()[&a].xyz), mm(s.model.nodes()[&b].xyz)));
                }
            }
        }
        out
    }

    fn length((a, b): &([f64; 3], [f64; 3])) -> f64 {
        ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
    }

    fn mean(v: &[f64]) -> f64 {
        assert!(!v.is_empty());
        v.iter().sum::<f64>() / v.len() as f64
    }

    #[test]
    fn controls_are_set_listed_cleared_saved_and_undone() {
        let (mut s, dir) = plate();
        let end = face_at_x(&s, 40.0);
        let r = s.execute("mesh.size.set", &json!({"name": "End", "size": 1.5, "faces": [{"body": "Body1", "face": end}]})).unwrap();
        assert_eq!(r["on"][0]["covers"], json!([end]), "{r}");
        assert_eq!(r["stale"], false);
        s.execute("mesh.size.set", &json!({"name": "Zone", "size": 2, "box": {"min": [0, 0, 0], "max": [5, 5, 10]}})).unwrap();
        // A control with a rate of its own (#1595): listed with it, the others with the model's.
        s.execute("mesh.size.set", &json!({"name": "Zone", "size": 2, "sphere": {"center": [0, 0, 0], "radius": 3}, "growth": 0.1})).unwrap();
        for bad in [json!(0.0), json!(5.0), json!(-0.1), json!("fast")] {
            let p = json!({"name": "Bad", "size": 2, "sphere": {"center": [0, 0, 0], "radius": 3}, "growth": bad});
            assert!(s.execute("mesh.size.set", &p).is_err(), "{p}");
        }
        s.execute("mesh.size.set", &json!({"name": "Whole", "size": 4, "bodies": ["Body1"]})).unwrap();
        s.execute("mesh.size.growth", &json!({"rate": 0.5})).unwrap();
        let list = s.execute("mesh.size.list", &json!({})).unwrap();
        assert_eq!(list["controls"].as_object().unwrap().len(), 3, "{list}");
        assert_eq!(list["controls"]["Zone"]["region"]["sphere"]["radius"], 3.0);
        assert_eq!(list["growth"], 0.5);
        assert_eq!(
            (list["controls"]["Zone"]["growth"].as_f64(), list["controls"]["Zone"]["own_growth"].as_bool()),
            (Some(0.1), Some(true)),
            "{list}"
        );
        assert_eq!((list["controls"]["End"]["growth"].as_f64(), list["controls"]["End"]["own_growth"].as_bool()), (Some(0.5), Some(false)), "{list}");
        assert_eq!(s.model.size_controls()["Zone"].growth, Some(0.1));
        // The meshers take it with the control.
        let sizing = sizing(&s).unwrap();
        assert!(sizing.locals.iter().any(|l| l.growth == Some(0.1) && matches!(l.region, Region::Sphere { .. })), "{:?}", sizing.locals);

        let file = dir.join("sized.fieldcraft");
        s.execute("file.save", &json!({"path": file.to_str().unwrap()})).unwrap();
        let mut back = Session::default();
        back.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
        assert_eq!(back.model.size_controls(), s.model.size_controls());
        assert_eq!(back.model.size_growth(), 0.5);

        s.execute("mesh.size.clear", &json!({"names": ["Zone"]})).unwrap();
        assert_eq!(s.model.size_controls().len(), 2);
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.size_controls().len(), 3);
        assert!(s.execute("mesh.size.clear", &json!({"names": ["Nope"]})).is_err());
        assert_eq!(s.execute("mesh.size.clear", &json!({})).unwrap()["cleared"], 3);
        assert!(s.execute("mesh.size.clear", &json!({})).is_err(), "nothing to clear");
        s.execute("mesh.size.growth", &json!({})).unwrap();
        assert_eq!(s.model.size_growth(), fieldcraft_model::sizes::DEFAULT_GROWTH);
    }

    /// The global size is set in the display units and stored in SI, listed, saved, undone and
    /// cleared; clearing needs one.
    #[test]
    fn the_global_size_is_set_listed_saved_and_cleared() {
        let (mut s, dir) = plate();
        assert!(s.execute("mesh.size.global.clear", &json!({})).is_err(), "nothing to clear");
        let r = s.execute("mesh.size.global", &json!({"size": 5})).unwrap();
        assert_eq!(r["size"], 5.0, "{r}");
        let mm = s.model.global_size().map(crate::units::to_geometry_length);
        assert!(mm.is_some_and(|g| (g - 5.0).abs() < 1e-9), "{mm:?}");
        assert_eq!(s.execute("mesh.size.list", &json!({})).unwrap()["global"], 5.0);
        let file = dir.join("global.fieldcraft");
        s.execute("file.save", &json!({"path": file.to_str().unwrap()})).unwrap();
        let mut back = Session::default();
        back.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
        assert_eq!(back.model.global_size(), s.model.global_size());
        s.execute("mesh.size.global.clear", &json!({})).unwrap();
        assert_eq!(s.model.global_size(), None);
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.global_size(), back.model.global_size());
        for p in [json!({}), json!({"size": 0}), json!({"size": -2}), json!({"size": 1e300}), json!({"size": "big"}), json!({"size": 5, "x": 1})] {
            assert!(s.execute("mesh.size.global", &p).is_err(), "{p}");
        }
        assert_eq!(s.model.global_size(), back.model.global_size(), "a refusal leaves it");
    }

    #[test]
    fn hostile_params_never_panic() {
        let (mut s, _) = plate();
        for p in [
            json!({}),
            json!({"name": "A"}),
            json!({"name": "A", "size": 1}),
            json!({"name": "A", "size": 0, "bodies": ["Body1"]}),
            json!({"name": "A", "size": -1, "bodies": ["Body1"]}),
            json!({"name": "A", "size": 1e300, "bodies": ["Body1"]}),
            json!({"name": "A", "size": "big", "bodies": ["Body1"]}),
            json!({"name": "A", "size": 1, "bodies": ["Nope"]}),
            json!({"name": "A", "size": 1, "bodies": []}),
            json!({"name": "A", "size": 1, "faces": [{"body": "Body1", "face": "Nope"}]}),
            json!({"name": "A", "size": 1, "faces": [{"body": "Body1", "edge": "E"}]}),
            json!({"name": "A", "size": 1, "edges": [{"body": "Body1", "edge": "Nope"}]}),
            json!({"name": "A", "size": 1, "edges": [{"body": "Body1", "face": "F1"}]}),
            json!({"name": "A", "size": 1, "edges": [{"body": "Body1"}]}),
            json!({"name": "A", "size": 1, "edges": []}),
            json!({"name": "A", "size": 1, "vertices": [{"body": "Body1", "vertex": "Nope"}]}),
            json!({"name": "A", "size": 1, "vertices": [{"body": "Body1", "edge": "E"}]}),
            json!({"name": "A", "size": 1, "vertices": [[0, 0, 0]]}),
            json!({"name": "A", "size": 1, "vertices": [], "edges": []}),
            json!({"name": "A", "size": 1, "bodies": ["Body1"], "project_midside": "yes"}),
            json!({"name": "A", "size": 1, "bodies": ["Body1"], "box": {"min": [0, 0, 0], "max": [1, 1, 1]}}),
            json!({"name": "A", "size": 1, "box": {"min": [1, 0, 0], "max": [0, 1, 1]}}),
            json!({"name": "A", "size": 1, "box": {"min": [0, 0], "max": [1, 1, 1]}}),
            json!({"name": "A", "size": 1, "sphere": {"center": [0, 0, 0], "radius": 0}}),
            json!({"name": "A", "size": 1, "sphere": {"center": [0, 0, 0], "radius": 1, "x": 1}}),
            json!({"name": "1 bad", "size": 1, "bodies": ["Body1"]}),
        ] {
            assert!(s.execute("mesh.size.set", &p).is_err(), "{p}");
        }
        for p in [json!({"rate": 0}), json!({"rate": 5}), json!({"rate": "x"})] {
            assert!(s.execute("mesh.size.growth", &p).is_err(), "{p}");
        }
        assert!(s.execute("mesh.size.clear", &json!({"names": []})).is_err());
        assert!(s.model.size_controls().is_empty());
    }

    /// Two body controls where neither is both finer and slower both reach the meshers that take
    /// them on the body's surface: the finer one near it, the slower one farther away (#1595).
    #[test]
    fn joint_sizing_keeps_body_controls_that_are_finest_somewhere() {
        let tri = vec![[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]];
        let mut sizing = Sizing { growth: 0.3, ..Sizing::default() };
        sizing.surfaces.insert("A".into(), tri);
        let controls = vec![(1.0, Some(2.0)), (2.0, Some(0.05)), (3.0, Some(0.1)), (2.0, Some(0.05)), (4.0, None)];
        assert_eq!(finest_somewhere(controls.iter().copied(), 0.3), vec![(1.0, Some(2.0)), (2.0, Some(0.05))]);
        sizing.body_controls.insert("A".into(), controls);
        let joint = sizing.joint(&["A"]);
        let field = RegionSize::new(10.0, joint.growth, joint.locals).unwrap();
        // Two units off the triangle's plane: min(1 + 2 × 2, 2 + 0.05 × 2).
        assert!((field.size([0.2, 0.2, 2.0]) - 2.1).abs() < 1e-12, "{}", field.size([0.2, 0.2, 2.0]));
        assert!((field.size([0.2, 0.2, 0.0]) - 1.0).abs() < 1e-12);
        // A finer control at the model's rate replaces the slower one only when it is slower too.
        assert_eq!(finest_somewhere([(2.0, Some(0.05)), (1.0, Some(0.05))], 0.3), vec![(1.0, Some(0.05))]);

        // At the model's rate 0.3 a control of 1 hides one of 2 that grows at 0.5; under a
        // command's `grading` of 2 it does not: 2 + 0.5 × 2 is the finer two units off.
        sizing.body_controls.insert("A".into(), vec![(1.0, None), (2.0, Some(0.5))]);
        assert_eq!(sizing.joint(&["A"]).locals.len(), 1);
        let joint = sizing.joint_at(&["A"], 2.0);
        let field = RegionSize::new(10.0, 2.0, joint.locals).unwrap();
        assert!((field.size([0.2, 0.2, 2.0]) - 3.0).abs() < 1e-12, "{}", field.size([0.2, 0.2, 2.0]));
        // The one with its own rate reaches the bodies beside its own whatever the other's size.
        let graded = sizing.with_graded_bodies(&["A"]);
        assert_eq!(graded.locals.iter().map(|l| (l.size, l.growth)).collect::<Vec<_>>(), vec![(2.0, Some(0.5))]);
    }

    /// A mesher run with no `size` meshes at the global size, and one given wins; a shell mesh
    /// with neither meshes at the automatic size, 1/25 of the body's diagonal.
    #[test]
    fn meshers_take_the_global_size_when_no_size_is_given() {
        let (mut s, _) = plate();
        s.execute("mesh.size.global", &json!({"size": 2.5})).unwrap();
        s.execute("mesh.hex.generate", &json!({"body": "Body1"})).unwrap();
        let at_global = s.model.elements().len();
        s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 2.5})).unwrap();
        assert_eq!(s.model.elements().len(), at_global, "the global size is the size");
        s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 5})).unwrap();
        assert!(s.model.elements().len() < at_global, "a size given wins");
        s.execute("mesh.size.global.clear", &json!({})).unwrap();
        let automatic = s.execute("mesh.shell", &json!({"body": "Body1"})).unwrap()["elements"].as_u64().unwrap();
        let (lo, hi) = automatic_size(&s, "mesh.shell", &json!({"body": "Body1"})).unwrap();
        assert_eq!(lo, hi);
        let given = crate::units::to_geometry_length(lo);
        let at_size = s.execute("mesh.shell", &json!({"body": "Body1", "size": given})).unwrap()["elements"].as_u64().unwrap();
        assert_eq!(automatic, at_size, "the automatic size is the size");
    }

    /// The tet mesher's automatic size, shown before it runs, is the base size it meshes at:
    /// a box's diagonal over [`fieldcraft_mesh::tet::DEFAULT_ELEMENTS_ACROSS`].
    #[test]
    fn the_tet_automatic_size_is_its_base_size() {
        let (_dir, mut s) = super::super::datum::tests::scripted(json!([
            {"command": "solid.box", "params": {"length": 30, "width": 20, "height": 10, "corner": [0, 0, 0], "body_name": "Box"}},
        ]));
        let (lo, hi) = automatic_size(&s, "mesh.tet.generate", &json!({})).unwrap();
        assert_eq!(lo, hi);
        let want = (30.0f64 * 30.0 + 20.0 * 20.0 + 10.0 * 10.0).sqrt() / fieldcraft_mesh::tet::DEFAULT_ELEMENTS_ACROSS;
        assert!((crate::units::to_geometry_length(lo) - want).abs() < 1e-9 * want, "{lo}");
        let r = s.execute("mesh.tet.generate", &json!({"body": "Box"})).unwrap();
        let meshed = r["bodies"][0]["size"].as_f64().unwrap();
        assert!((meshed - want).abs() < 1e-9 * want, "{r}");
        assert!(automatic_size(&s, "mesh.node.move", &json!({})).is_err());
    }

    /// A size-3 box in a size-6 mesh makes the tetrahedra inside it those of a size-3 mesh; a
    /// face control gives its face the size it asks for, and the elements grow away from it no
    /// faster than the growth rate allows.
    #[test]
    fn tet_meshes_follow_size_controls() {
        let (mut s, _) = plate();
        s.execute("mesh.tet.generate", &json!({"body": "Body1", "size": 3, "tolerance": 0.2})).unwrap();
        // A third of the plate: a few hundred nodes at size 3, clear of the hole's curvature sizing.
        let inside = |e: &&([f64; 3], [f64; 3])| [e.0, e.1].iter().all(|p| p[0] >= 25.0);
        let uniform = mean(&edges(&s).iter().filter(inside).map(length).collect::<Vec<_>>());
        s.execute("mesh.size.set", &json!({"name": "Zone", "size": 3, "box": {"min": [25, -1, -1], "max": [41, 31, 11]}})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": "Body1", "size": 6, "tolerance": 0.2})).unwrap();
        let boxed = mean(&edges(&s).iter().filter(inside).map(length).collect::<Vec<_>>());
        assert!((boxed / uniform - 1.0).abs() < 0.15, "box: {boxed} against {uniform} for a uniform size of 3");

        s.execute("mesh.size.clear", &json!({})).unwrap();
        let end = face_at_x(&s, 40.0);
        s.execute("mesh.size.set", &json!({"name": "End", "size": 1.5, "faces": [{"body": "Body1", "face": end}]})).unwrap();
        s.execute("mesh.size.growth", &json!({"rate": 0.5})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": "Body1", "size": 6, "tolerance": 0.2})).unwrap();
        let all = edges(&s);
        let on_face: Vec<f64> = all.iter().filter(|e| (e.0[0] - 40.0).abs() < 1e-6 && (e.1[0] - 40.0).abs() < 1e-6).map(length).collect();
        let m = mean(&on_face);
        assert!((1.2..1.95).contains(&m), "on the face: {m}");
        // Slabs away from the face: the mean edge stays near 1.5 + 0.5 d (and below 6).
        for d in [3.0, 6.0, 9.0] {
            let slab: Vec<f64> = all.iter().filter(|e| (40.0 - 0.5 * (e.0[0] + e.1[0]) - d).abs() < 1.0).map(length).collect();
            let want = (1.5f64 + 0.5 * d).min(6.0);
            let m = mean(&slab);
            assert!(m < want * 1.3 && m > want * 0.5, "{d} mm from the face: mean edge {m}, field {want}");
        }
    }

    fn middle((a, b): &([f64; 3], [f64; 3])) -> [f64; 3] {
        [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]))
    }

    /// The plate's rim of the hole at z = 10, and its corner at (40, 30, 10): their names.
    fn rim_and_corner(s: &Session) -> (String, String) {
        let (edges, vertices) = s.design.as_ref().unwrap().body("Body1").unwrap().edges_and_vertices().unwrap();
        let on_rim = |p: &[f64; 3]| (p[2] - 10.0).abs() < 1e-6 && ((p[0] - 15.0).hypot(p[1] - 15.0) - 5.0).abs() < 0.1;
        let rim = edges.iter().find(|e| e.points.iter().all(on_rim)).unwrap().name.clone();
        let at = |p: [f64; 3]| (p[0] - 40.0).abs() + (p[1] - 30.0).abs() + (p[2] - 10.0).abs() < 1e-6;
        (rim, vertices.iter().find(|v| at(v.point)).unwrap().name.clone())
    }

    /// An edge and a vertex refine the tetrahedra at them, listed with what they cover, and the
    /// mesh coarsens away from them.
    #[test]
    fn tet_meshes_refine_along_edges_and_at_vertices() {
        let (mut s, _) = plate();
        let (rim, corner) = rim_and_corner(&s);
        let mesh = |s: &mut Session| {
            s.execute("mesh.tet.generate", &json!({"body": "Body1", "size": 6, "tolerance": 0.2, "curvature_angle": 0, "grading": 0.5})).unwrap();
            edges(s)
        };
        let far = |p: [f64; 3]| ((p[0] - 40.0).powi(2) + (p[1] - 30.0).powi(2) + (p[2] - 10.0).powi(2)).sqrt();
        let at_corner =
            |all: &[([f64; 3], [f64; 3])]| mean(&all.iter().filter(|e| far(e.0) < 1e-6 || far(e.1) < 1e-6).map(length).collect::<Vec<_>>());
        let coarse = mesh(&mut s);
        assert!(at_corner(&coarse) > 3.0, "{}", at_corner(&coarse));

        let r = s.execute("mesh.size.set", &json!({"name": "Corner", "size": 0.5, "vertices": [{"body": "Body1", "vertex": corner}]})).unwrap();
        assert_eq!((&r["on"][0]["covers"], &r["stale"], &r["project_midside"]), (&json!([corner]), &json!(false), &json!(null)), "{r}");
        let all = mesh(&mut s);
        let m = at_corner(&all);
        assert!((0.25..1.0).contains(&m), "at the vertex: {m}");
        let shell: Vec<f64> = all.iter().filter(|e| (6.0..10.0).contains(&far(middle(e)))).map(length).collect();
        assert!(mean(&shell) > 1.5, "6 to 10 mm from the vertex: {}", mean(&shell));

        s.execute("mesh.size.clear", &json!({})).unwrap();
        let r = s.execute("mesh.size.set", &json!({"name": "Rim", "size": 0.5, "edges": [{"body": "Body1", "edge": rim}]})).unwrap();
        assert_eq!(r["on"][0]["covers"], json!([rim]), "{r}");
        let on_rim = |p: [f64; 3]| (p[2] - 10.0).abs() < 1e-6 && ((p[0] - 15.0).hypot(p[1] - 15.0) - 5.0).abs() < 1e-6;
        let along = |all: &[([f64; 3], [f64; 3])]| all.iter().filter(|e| on_rim(e.0) && on_rim(e.1)).map(length).collect::<Vec<_>>();
        let m = mean(&along(&mesh(&mut s)));
        assert!((0.25..0.75).contains(&m), "along the edge: {m}");
        assert!(mean(&along(&coarse)) > 1.5 * m, "{} without it", mean(&along(&coarse)));
    }

    /// The second-order elements of the model whose element edges have both ends on the plate's
    /// hole: each edge's middle and its mid-side node, in millimetres. (The hole is hollow, so
    /// such an edge lies on its wall.)
    fn mids_on_the_hole(s: &Session) -> Vec<([f64; 3], [f64; 3])> {
        const TET: &[[usize; 2]] = &[[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];
        let at = |v: u32| crate::units::to_geometry_point(s.model.nodes()[&v].xyz);
        let on = |p: [f64; 3]| ((p[0] - 15.0).hypot(p[1] - 15.0) - 5.0).abs() < 1e-6;
        let mut out = Vec::new();
        for e in s.model.elements().values() {
            let corners = e.kind.corner_count();
            for (k, [a, b]) in TET.iter().take(e.nodes.len() - corners).enumerate() {
                let (a, b) = (at(e.nodes[*a]), at(e.nodes[*b]));
                // Along the axis the chord is on the wall: nothing to tell.
                if on(a) && on(b) && (a[0] - b[0]).hypot(a[1] - b[1]) > 0.5 {
                    out.push((middle(&(a, b)), at(e.nodes[corners + k])));
                }
            }
        }
        assert!(out.len() > 10, "{}", out.len());
        out
    }

    fn radius(p: [f64; 3]) -> f64 {
        (p[0] - 15.0).hypot(p[1] - 15.0)
    }

    /// `project_midside: false` leaves the tet10 mid-edge nodes near the control's region on their
    /// chords; the others stay on the hole's cylinder.
    #[test]
    fn tet10_mid_side_nodes_follow_the_controls() {
        let (mut s, _) = plate();
        let (rim, _) = rim_and_corner(&s);
        let mesh = |s: &mut Session| {
            s.execute("mesh.tet.generate", &json!({"body": "Body1", "size": 3, "tolerance": 0.05, "order": "quadratic"})).unwrap();
            mids_on_the_hole(s)
        };
        for (_, m) in mesh(&mut s) {
            assert!((radius(m) - 5.0).abs() < 1e-6, "{m:?} off the hole");
        }
        let set = json!({"name": "Rim", "size": 2, "edges": [{"body": "Body1", "edge": rim}], "project_midside": false});
        assert_eq!(s.execute("mesh.size.set", &set).unwrap()["project_midside"], false);
        let (mut straight, mut curved) = (0, 0);
        for (chord, m) in mesh(&mut s) {
            // The rule reaches one element (2 mm) from the rim, at z = 10.
            if chord[2] > 8.5 {
                assert!((0..3).all(|k| (m[k] - chord[k]).abs() < 1e-9), "{m:?} off its chord {chord:?}");
                straight += 1;
            } else if chord[2] < 7.5 {
                assert!((radius(m) - 5.0).abs() < 1e-6, "{m:?} off the hole");
                curved += 1;
            }
        }
        assert!(straight > 5 && curved > 5, "{straight} straight, {curved} curved");
    }

    /// `project_midside: true` puts a shell's mid-side nodes near the control's region on the
    /// geometry, without the mesher's own option; `false` keeps them on their chords under it.
    #[test]
    fn shell_mid_side_nodes_follow_the_controls() {
        let (mut s, _) = plate();
        let body = s.design.as_ref().unwrap().body("Body1").unwrap();
        let hole = {
            let mesh = body.tessellate(0.1).unwrap();
            let on = |f: usize| {
                let mut points = mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, g)| **g as usize == f).flat_map(|(t, _)| t.iter());
                points.all(|&v| (radius(mesh.positions[v as usize]) - 5.0).abs() < 1e-3)
            };
            let names = body.faces();
            (0..names.len()).find(|&f| on(f)).map(|f| names[f].name.clone()).unwrap()
        };
        for project in [true, false] {
            let shell = json!({"body": "Body1", "size": 2, "order": 2, "project_midside": !project});
            s.execute("mesh.size.clear", &json!({})).ok();
            let on_geometry = |s: &Session| mids_on_the_hole(s).into_iter().map(|(_, m)| (radius(m) - 5.0).abs() < 1e-6).collect::<Vec<_>>();
            s.execute("mesh.shell", &shell).unwrap();
            assert!(on_geometry(&s).iter().all(|on| *on != project), "the mesher's option, {project}");
            let set = json!({"name": "Hole", "size": 2, "faces": [{"body": "Body1", "face": hole}], "project_midside": project});
            s.execute("mesh.size.set", &set).unwrap();
            s.execute("mesh.shell", &shell).unwrap();
            assert!(on_geometry(&s).iter().all(|on| *on == project), "the control's, {project}");
        }
    }

    /// The structured and the octree hex meshers take an edge's size too.
    #[test]
    fn hex_meshes_refine_along_edges() {
        let (mut s, _) = plate();
        let body = s.design.as_ref().unwrap().body("Body1").unwrap();
        let off = |p: [f64; 3]| (p[0] - 40.0).hypot(p[1] - 30.0);
        let edge = body.edges().unwrap().into_iter().find(|e| e.points.iter().all(|p| off(*p) < 1e-6)).unwrap().name;
        let along = |s: &Session| edges(s).iter().filter(|e| off(middle(e)) < 2.0).map(length).collect::<Vec<_>>();
        for (mesher, size) in [("mesh.hex.generate", 5), ("mesh.hex.octree", 6)] {
            s.execute("mesh.size.clear", &json!({})).ok();
            let p = json!({"body": "Body1", "size": size});
            s.execute(mesher, &p).unwrap();
            let coarse = mean(&along(&s));
            s.execute("mesh.size.set", &json!({"name": "Edge", "size": 1.25, "edges": [{"body": "Body1", "edge": edge}]})).unwrap();
            s.execute(mesher, &p).unwrap();
            let fine = mean(&along(&s));
            assert!(fine < 2.0 && coarse > 1.5 * fine, "{mesher}: {coarse}, then {fine}");
        }
    }

    /// A face control sets the hex divisions of the face's edges: the swept plate's end face gets
    /// elements of the size asked for.
    #[test]
    fn hex_meshes_follow_size_controls() {
        let (mut s, _) = plate();
        let end = face_at_x(&s, 40.0);
        s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 5})).unwrap();
        let on_end = |s: &Session| -> Vec<f64> {
            edges(s).iter().filter(|e| (e.0[0] - 40.0).abs() < 1e-6 && (e.1[0] - 40.0).abs() < 1e-6).map(length).collect()
        };
        let coarse = on_end(&s).into_iter().fold(0.0, f64::max);
        assert!(coarse > 3.0, "{coarse}");
        s.execute("mesh.size.set", &json!({"name": "End", "size": 1.25, "faces": [{"body": "Body1", "face": end}]})).unwrap();
        s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 5})).unwrap();
        let fine = on_end(&s);
        assert!(fine.iter().all(|&l| l < 1.25 * 1.3), "{fine:?}");
        assert!(mean(&fine) > 1.25 * 0.7, "{fine:?}");
    }

    /// The octree's cells on a face with a size control reach the level its size needs.
    #[test]
    fn octree_meshes_follow_size_controls() {
        let (mut s, _) = plate();
        let end = face_at_x(&s, 40.0);
        s.execute("mesh.size.set", &json!({"name": "End", "size": 2, "faces": [{"body": "Body1", "face": end}]})).unwrap();
        s.execute("mesh.hex.octree", &json!({"body": "Body1", "size": 6})).unwrap();
        let on_end: Vec<f64> = edges(&s).iter().filter(|e| (e.0[0] - 40.0).abs() < 1e-3 && (e.1[0] - 40.0).abs() < 1e-3).map(length).collect();
        assert!(!on_end.is_empty() && mean(&on_end) < 2.0 * 1.3, "{on_end:?}");
    }
}
