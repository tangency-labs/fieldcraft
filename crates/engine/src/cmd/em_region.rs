//! Electromagnetic regions: `geometry.em_region.create` makes the vacuum a set of metal bodies
//! encloses a body of its own, closed at the apertures of its waveguide ports, and sets the
//! electromagnetic model up on it.
//!
//! A region is part of the model (`fieldcraft_model::EmRegion`, its ports by the persistent names
//! of the metal's faces); the geometry layer makes its body (`fieldcraft_geometry::em_region`)
//! after the partitions and midsurfaces and before the face merges and splits, whenever the design
//! is opened or cut again ([`super::datum::partitioned`]). The metal stays in the design.
//!
//! Whatever is not a body is vacuum, and the metal is a perfect conductor unless a conductivity is
//! given (J.-M. Jin, *The Finite Element Method in Electromagnetics*, 3rd ed., Wiley 2014;
//! J. L. Volakis, A. Chatterjee, L. C. Kempel, *Finite Element Method for Electromagnetics*, IEEE
//! Press 1998). What is made on the body are ordinary definitions, named after the region: a set
//! and a waveguide port condition per port, a set and one condition for all its walls (a face with
//! neither would be a magnetic wall, n × H = 0, the natural condition of the weak form), and the
//! vacuum with its set, material and section. Running the command again updates those of them that
//! still belong to the region and never takes over one that does not.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::em_region::{EmPortReport, EmRegionReport, Opening, port_face_name as port_face};
use fieldcraft_geometry::partition::base_name;
use fieldcraft_geometry::{Design, FeatureError, Shape, SurfaceMesh};
use fieldcraft_model::{
    BoundaryCondition, DisplaySystem, Electromagnetic, ElementFace, EmPort, EmRegion, Entity, Formulation, GeometryRef, Material, Model, Procedure,
    Section, SectionKind, Set, Target, short,
};
use fieldcraft_solver::driven::{NotAPort, aperture};
use serde::Deserialize;
use serde_json::{Value, json};

use super::midsurface::design;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const EM_REGION: CommandSpec = CommandSpec {
    id: "geometry.em_region.create",
    label: "EM Region",
    params: r#"{"name": "WG", "metal"?: ["Guide"] (the metal bodies; default: every solid body of the design), "ports": [{"body": "Guide", "face": "F1:-x", "port"?: 1 (its number in the S-matrix; default: its place in the list), "opening"?: [x, y, z] (a point at the opening meant, when the face has several)}] ([]: a closed cavity), "conductivity"?: 5.8e7 (S/m: the walls are a good conductor; default: a perfect one), "permeability"?: 1 (the metal's relative permeability, with `conductivity`)} — makes the vacuum the metal encloses a solid body `WG` of the design, closed at each port across the opening in the picked flange face, and sets the electromagnetic model up on it; the metal stays. Whatever is not a body is vacuum. Creates, as ordinary definitions: per port the set and waveguide_port condition `WG_port1`; the set and perfect_conductor (or conductor) condition `WG_walls` on every other face; the set, material (relative permittivity and permeability 1) and solid section `WG_vacuum`. A port's opening is a rectangle in a coordinate plane, its sides along the axes and not equal, as the driven step takes a waveguide port: any other is refused, a coaxial one too, for now. Ports are numbered from 1 without a gap. List the conditions in the step, and mesh this body alone: mesh.tet.generate {"body": "WG"} (without `body` it meshes the metal too). Replies the `volume`, per port its face, `centre`, `size`, `rectangle` and every opening of the face (`openings`), the wall faces per metal body, and what it made. Kept in the model by persistent face names and made again whenever the design is opened or cut; the body's mesh goes when its shape changes (`replaced`; a saved model whose design changed since says so when opened), and a region that no longer builds, or has a face no condition is on, is a warning; model.check and the solve also warn when the step leaves one out. A metal body that partitions cut stands for its cells. The same name again edits the region: its definitions are updated (a material or section you changed is kept, with a warning), those of ports left out go; refused while a step uses one of those, and when a definition of such a name is not the region's"#,
    form: Some(super::forms::EM_REGION),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: create,
};

pub const EM_REGION_DELETE: CommandSpec = CommandSpec {
    id: "geometry.em_region.delete",
    label: "Delete EM Region",
    params: r#"{"name": "WG"} — removes an electromagnetic region: its body with its mesh (`replaced`), and the sets, conditions, section and material made for it that are still its own; refused while a step or another definition uses one of them. The metal is unchanged; other sets naming the body are `stale_sets`"#,
    form: Some(super::forms::EM_REGION_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::EmRegion],
    run: delete,
};

/// A port as the command takes it.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PortParams {
    body: String,
    face: String,
    port: Option<u32>,
    opening: Option<[f64; 3]>,
}

fn port_name(region: &str, port: u32) -> String {
    format!("{region}_port{port}")
}

fn walls_name(region: &str) -> String {
    format!("{region}_walls")
}

fn vacuum_name(region: &str) -> String {
    format!("{region}_vacuum")
}

fn feature(region: &str) -> String {
    format!("em region {region}")
}

fn vacuum() -> Material {
    Material { electromagnetic: Some(Electromagnetic::default()), ..Material::default() }
}

/// Whether set `name` holds geometry of the body of `region` and nothing else.
fn owns_set(m: &Model, region: &str, name: &str) -> bool {
    m.set(name).is_some_and(|s| {
        let labels = s.nodes.len() + s.elements.len() + s.faces.len() + s.edges.len();
        labels == 0 && !s.geometry.is_empty() && s.geometry.iter().all(|r| r.body == region)
    })
}

/// Whether boundary condition `name` is the region's: port `port` (its walls, for `None`) on the
/// set of its own name.
fn owns_condition(m: &Model, name: &str, port: Option<u32>) -> bool {
    m.boundary_condition(name).is_some_and(|b| {
        let kind = match (b, port) {
            (BoundaryCondition::WaveguidePort { port: n, .. }, Some(p)) => *n == p,
            (BoundaryCondition::PerfectConductor { .. } | BoundaryCondition::Conductor { .. }, None) => true,
            _ => false,
        };
        kind && b.target().set() == Some(name)
    })
}

/// Whether the section on the region's vacuum is still on the vacuum's set.
fn owns_section(m: &Model, name: &str) -> bool {
    m.section(name).is_some_and(|x| x.set == name)
}

/// Whether the region's material is its own: what its section uses, or still the vacuum it made.
fn owns_material(m: &Model, name: &str) -> bool {
    (owns_section(m, name) && m.section(name).is_some_and(|x| x.material == name)) || m.material(name) == Some(&vacuum())
}

/// Refuse region `r` when a definition of a name it makes exists and is not its own; `before`,
/// whether the model has the region already (what a region not made yet finds is someone else's).
fn check_free(m: &Model, r: &EmRegion, before: bool) -> Result<()> {
    let (walls, vacuum) = (walls_name(&r.name), vacuum_name(&r.name));
    let mut taken: Vec<String> = Vec::new();
    let mut check = |what: &str, name: &str, exists: bool, own: bool| {
        if exists && !(before && own) {
            taken.push(format!("{what} `{name}`"));
        }
    };
    let ports = r.ports.iter().map(|p| (port_name(&r.name, p.port), Some(p.port)));
    for (name, port) in ports.chain([(walls, None)]) {
        check("set", &name, m.set(&name).is_some(), owns_set(m, &r.name, &name));
        check("boundary condition", &name, m.boundary_condition(&name).is_some(), owns_condition(m, &name, port));
    }
    check("set", &vacuum, m.set(&vacuum).is_some(), owns_set(m, &r.name, &vacuum));
    check("section", &vacuum, m.section(&vacuum).is_some(), owns_section(m, &vacuum));
    check("material", &vacuum, m.material(&vacuum).is_some(), owns_material(m, &vacuum));
    if taken.is_empty() {
        return Ok(());
    }
    Err(EngineError::Params(format!(
        "em region `{}` makes definitions of these names, and those the model has are not its own: {}. Rename them, or give the region another name",
        r.name,
        fieldcraft_model::first_few(taken.into_iter())
    )))
}

/// Refuse region `name` when a body has its name (its own from before aside).
fn check_body_name(s: &Session, name: &str, before: bool) -> Result<()> {
    let d = design(s)?;
    let made = before && d.em_regions().iter().any(|r| r.name == name);
    let body = d.source_body(name).is_some()
        || (d.body(name).is_some() && !made)
        || s.surfaces.iter().any(|x| x.name == name)
        || (!before && !s.model.body_elements(name).is_empty());
    if body {
        return Err(EngineError::invalid("name", format!("a body is called `{name}` already: give the region a name of its own")));
    }
    Ok(())
}

/// The region `p` asks for, its metal the design's bodies.
fn asked(s: &Session, p: &Value) -> Result<EmRegion> {
    let name = super::name(p)?.to_string();
    let design = design(s)?;
    let regions: BTreeSet<&str> = s.model.em_regions().iter().map(|r| r.name.as_str()).collect();
    let solids = || {
        let mut names: Vec<String> = Vec::new();
        for b in design.bodies.iter().filter(|b| !regions.contains(b.name.as_str()) && !super::hex::is_surface_body(b)) {
            // The body, not the cells partitions cut it into: they may change.
            let body = design.cell_source(&b.name).unwrap_or(&b.name);
            if !names.iter().any(|n| n == body) {
                names.push(body.to_string());
            }
        }
        names
    };
    let metal: Vec<String> = match super::opt(p, "metal")? {
        Some(m) => m,
        None => solids(),
    };
    let given: Vec<PortParams> = super::req(p, "ports")?;
    if given.len() > fieldcraft_model::MAX_PORTS as usize {
        return Err(EngineError::invalid("ports", format!("at most {} ports", fieldcraft_model::MAX_PORTS)));
    }
    let ports = given
        .into_iter()
        .zip(1..)
        .map(|(q, place)| {
            // A cell picked in the view, of a body listed whole.
            let whole = design.cell_source(&q.body).filter(|b| !metal.contains(&q.body) && metal.iter().any(|m| m == b));
            EmPort { port: q.port.unwrap_or(place), body: whole.map_or(q.body.clone(), str::to_string), face: q.face, opening: q.opening }
        })
        .collect();
    let region = EmRegion { name, metal, ports };
    region.validate()?;
    Ok(region)
}

/// Refuse a port whose aperture the driven step does not take (`fieldcraft_solver::driven`, "Ports
/// in this step"): it fills a rectangle whose sides run along two axes and differ. The rule is the
/// solver's, on `mesh`, the surface of the region's body, where its mesh will lie.
fn check_aperture(s: &Session, shape: &Shape, mesh: &SurfaceMesh, region: &str, port: &EmPortReport) -> Result<()> {
    let refuse = |why: &str| {
        Err(EngineError::Params(format!(
            "port {} (face `{}` of `{}`): {why}. A region's ports are rectangular waveguide ports only, for now",
            port.port,
            short(&port.face),
            short(&port.body)
        )))
    };
    let [broad, narrow] = port.opening.size;
    let sides = || format!("{} × {}", crate::units::shown_length(s, broad), crate::units::shown_length(s, narrow));
    if !port.opening.rectangle {
        return refuse(&format!("its opening ({} across) is not a rectangle", sides()));
    }
    let faces: BTreeSet<u32> = shape.faces_named(&port_face(region, port.port)).into_iter().collect();
    let (mut lo, mut hi, mut area) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3], 0.0);
    for (t, _) in mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, f)| faces.contains(f)) {
        let [Some(a), Some(b), Some(c)] = t.map(|i| mesh.positions.get(i as usize).copied()) else { continue };
        for p in [a, b, c] {
            lo = [0, 1, 2].map(|k| lo[k].min(p[k]));
            hi = [0, 1, 2].map(|k| hi[k].max(p[k]));
        }
        area += super::names::triangle_area(a, b, c);
    }
    if !(area > 0.0 && area.is_finite()) {
        return refuse("its opening has no face on the region's body");
    }
    match aperture(lo, hi, area) {
        Ok(_) => {}
        Err(NotAPort::OffAxis) => return refuse("its face does not lie in a coordinate plane (its normal along X, Y or Z)"),
        Err(NotAPort::NotFilled(_)) => return refuse("the sides of its opening do not run along the axes: it is turned in its plane"),
        Err(NotAPort::Square(_)) => {
            return refuse(&format!("its opening is square ({}), where the TE₁₀ and TE₀₁ modes have one cutoff", sides()));
        }
    }
    Ok(())
}

/// The references that select every face of `shape`, the body of `r`: each port's own, and the
/// walls' (by the names their pieces share).
fn faces_of(shape: &Shape, r: &EmRegion) -> Result<(Vec<(u32, GeometryRef)>, Vec<GeometryRef>)> {
    let mut ports = Vec::with_capacity(r.ports.len());
    for p in &r.ports {
        let face = port_face(&r.name, p.port);
        if shape.faces_named(&face).is_empty() {
            return Err(EngineError::Params(format!("em region `{}`: its body has no face for port {}", r.name, p.port)));
        }
        ports.push((p.port, GeometryRef::face(r.name.as_str(), face)?));
    }
    let mut walls: BTreeSet<GeometryRef> = BTreeSet::new();
    for f in shape.faces() {
        let face = GeometryRef::face(r.name.as_str(), f.name.as_str())?;
        if !ports.iter().any(|(_, port)| port.selects(&face)) {
            walls.insert(GeometryRef::face(r.name.as_str(), base_name(&f.name))?);
        }
    }
    if walls.is_empty() {
        return Err(EngineError::Params(format!("em region `{}`: its body has no wall", r.name)));
    }
    Ok((ports, walls.into_iter().collect()))
}

/// Whether a port's set and the walls' set of region `r` take every face of `shape`, its body, once
/// each and name nothing it lacks.
fn covered(m: &Model, r: &EmRegion, shape: &Shape) -> bool {
    let mut taken = vec![0_usize; shape.faces().len()];
    for set in ports_and_walls(r) {
        let Some(set) = m.set(&set) else { return false };
        let mut faces: BTreeSet<u32> = BTreeSet::new();
        for reference in set.geometry.iter().filter(|g| g.body == r.name) {
            let on = reference.entity.name().map(|face| shape.faces_named(face)).unwrap_or_default();
            if on.is_empty() {
                return false;
            }
            faces.extend(on);
        }
        for f in faces {
            if let Some(n) = taken.get_mut(f as usize) {
                *n += 1;
            }
        }
    }
    taken.iter().all(|n| *n == 1)
}

/// The body region `name` made in `d`: none when the design has one of its own called that, which
/// the region then does not replace.
fn body_of<'a>(d: &'a Design, name: &str) -> Option<&'a Shape> {
    if d.source_body(name).is_some() { None } else { d.body(name) }
}

/// The names of the faces of `shape`.
fn shape_faces(shape: &Shape) -> Vec<String> {
    shape.faces().iter().map(|f| f.name.clone()).collect()
}

/// The names of the faces of region `r`'s body its mesh lies on, which tell them without the design.
fn mesh_faces(m: &Model, r: &EmRegion) -> Vec<String> {
    let c = m.classification();
    let tags: BTreeSet<u32> = c.elements().values().flat_map(|t| t.faces.values().copied()).collect();
    let on = tags.into_iter().filter_map(|t| c.entity(t)).filter(|g| g.body == r.name);
    on.filter_map(|g| g.entity.name().map(str::to_string)).collect()
}

/// Those of `faces`, of the body of `r`, that none of `conditions` is on, as the mesh's facets
/// are selected: by the faces' own names, not those of the faces they were merged from, or facet
/// by facet (`Set::faces`), a face then taken once all of its facets are.
fn bare_faces<'a>(m: &Model, r: &EmRegion, faces: &[String], conditions: impl Iterator<Item = &'a BoundaryCondition>) -> Vec<String> {
    let mut taken: Vec<&GeometryRef> = Vec::new();
    let mut facets = BTreeSet::new();
    for set in conditions.filter_map(|b| m.set(b.target().set()?)) {
        facets.extend(set.faces.iter().copied());
        for reference in set.geometry.iter().filter(|g| g.body == r.name) {
            match &reference.entity {
                Entity::Body => return Vec::new(),
                Entity::Face(_) => taken.push(reference),
                _ => {}
            }
        }
    }
    let has = |face: &str| GeometryRef::face(r.name.as_str(), face).is_ok_and(|face| taken.iter().any(|t| t.selects(&face)));
    let mut bare: Vec<String> = faces.iter().filter(|f| !has(f)).cloned().collect();
    if !facets.is_empty() && !bare.is_empty() {
        // Per face of the geometry the mesh lies on, whether all of its facets are listed.
        let mut listed: BTreeMap<u32, bool> = BTreeMap::new();
        for (&element, tags) in m.classification().elements() {
            for (&face, &on) in &tags.faces {
                *listed.entry(on).or_insert(true) &= facets.contains(&ElementFace { element, face });
            }
        }
        bare.retain(|face| {
            let Ok(face) = GeometryRef::face(r.name.as_str(), face.as_str()) else { return true };
            let on = m.classification().tags_selected_by(&face);
            let mut facets = on.iter().filter_map(|t| listed.get(t)).peekable();
            facets.peek().is_none() || !facets.all(|all| *all)
        });
    }
    bare
}

/// What a warning is about: region `name`.
pub(super) fn subject(name: &str) -> String {
    format!("em region `{name}`")
}

/// What to say of `faces` of a region's body, which `none` is on.
fn magnetic_walls(faces: &[String], none: &str, then: &str) -> String {
    let faces = fieldcraft_model::first_few(faces.iter().map(|f| format!("face `{f}`")));
    format!("{none} is on {faces} of its body, which makes them magnetic walls: {then}")
}

/// What to warn of, by its [`subject`], for each region of `m` with a face no electromagnetic boundary condition is on.
/// Such a face is a magnetic wall to the solver, which has no way to tell that it was not meant.
pub(super) fn bare(m: &Model, now: &Design) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for r in m.em_regions() {
        let Some(shape) = body_of(now, &r.name) else { continue };
        let faces = bare_faces(m, r, &shape_faces(shape), m.boundary_conditions().values().filter(|b| b.is_electromagnetic()));
        if !faces.is_empty() {
            let then = format!("run geometry.em_region.create again for `{}`, or add them to a set of its conditions", r.name);
            out.push((subject(&r.name), magnetic_walls(&faces, "no electromagnetic boundary condition", &then)));
        }
    }
    out
}

/// [`bare`] as a reply's warnings.
pub(super) fn bare_warnings(m: &Model, now: &Design) -> Vec<String> {
    bare(m, now).into_iter().map(|(of, why)| format!("{of}: {why}")).collect()
}

/// What to warn of, by its [`subject`], for each meshed region with a face that has a condition, but none that `step`, a
/// driven or cavity one, lists and takes: the walls' was forgotten, most likely. A cavity takes conductors only.
/// Without the design, which a solve does not need, the faces are the mesh's.
pub(super) fn bare_in_step(s: &Session, step: &str) -> Vec<(String, String)> {
    let m = &s.model;
    let Some(step) = m.step(step) else { return Vec::new() };
    if !matches!(step.procedure, Procedure::Driven { .. } | Procedure::Cavity { .. }) {
        return Vec::new();
    }
    let cavity = matches!(step.procedure, Procedure::Cavity { .. });
    let conductor = |b: &BoundaryCondition| matches!(b, BoundaryCondition::PerfectConductor { .. } | BoundaryCondition::Conductor { .. });
    let acts = |b: &&BoundaryCondition| if cavity { conductor(b) } else { b.is_electromagnetic() };
    let then = if cavity {
        "list a conductor on them in the step, unless they are symmetry planes"
    } else {
        "list the conditions on them in the step, unless they are symmetry planes"
    };
    let mut out = Vec::new();
    let meshed = m.meshed_bodies();
    for r in m.em_regions().iter().filter(|r| meshed.contains(r.name.as_str())) {
        let all = match s.design.as_deref() {
            Some(now) => body_of(now, &r.name).map(shape_faces).unwrap_or_default(),
            None if made(s, &r.name) => mesh_faces(m, r),
            None => continue,
        };
        let ever = bare_faces(m, r, &all, m.boundary_conditions().values().filter(|b| b.is_electromagnetic()));
        let mut faces = bare_faces(m, r, &all, step.boundary_conditions.iter().filter_map(|n| m.boundary_condition(n)).filter(acts));
        faces.retain(|f| !ever.contains(f));
        if !faces.is_empty() {
            let none = format!("no {} of step `{}`", if cavity { "conductor" } else { "electromagnetic boundary condition" }, step.name);
            out.push((subject(&r.name), magnetic_walls(&faces, &none, then)));
        }
    }
    out
}

/// The names of the region's port and wall conditions.
fn ports_and_walls(r: &EmRegion) -> impl Iterator<Item = String> + '_ {
    r.ports.iter().map(|p| port_name(&r.name, p.port)).chain([walls_name(&r.name)])
}

/// `e`, a feature error of the design, as the user of `display` reads it: a region's gives its
/// sizes and places in the geometry's millimetres.
pub(super) fn shown_error(display: &DisplaySystem, e: &FeatureError) -> FeatureError {
    let message = if e.feature.starts_with("em region ") { crate::units::kernel_text_in(display, &e.message) } else { e.message.clone() };
    FeatureError { message, ..e.clone() }
}

fn put_set(m: &mut Model, name: &str, geometry: Vec<GeometryRef>) -> Result<()> {
    let set = Set::of_geometry(geometry);
    if m.set(name).is_some() {
        m.replace_set(name, set)?
    } else {
        m.add_set(name, set)?
    }
    Ok(())
}

fn put_condition(m: &mut Model, name: &str, condition: BoundaryCondition) -> Result<()> {
    if m.boundary_condition(name).is_some() {
        m.replace_boundary_condition(name, condition)?
    } else {
        m.add_boundary_condition(name, condition)?
    }
    Ok(())
}

/// Remove port `port`'s condition and set, those that are still the region's.
fn remove_port(m: &mut Model, region: &str, port: u32) -> Result<()> {
    let name = port_name(region, port);
    if owns_condition(m, &name, Some(port)) {
        m.remove_boundary_condition(&name)?;
    }
    if owns_set(m, region, &name) {
        m.remove_set(&name)?;
    }
    Ok(())
}

fn opening_json(o: &Opening) -> Value {
    json!({"centre": o.centre, "normal": o.normal, "size": o.size, "area": o.area, "rectangle": o.rectangle})
}

fn create(s: &mut Session, p: &Value) -> Result<Value> {
    let (conductivity, permeability): (Option<f64>, Option<f64>) = (super::opt(p, "conductivity")?, super::opt(p, "permeability")?);
    if permeability.is_some() && conductivity.is_none() {
        return Err(EngineError::invalid("permeability", "goes with `conductivity`: a perfect conductor has no skin for it to matter in"));
    }
    let region = asked(s, p)?;
    let name = region.name.clone();
    let before = s.model.em_region(&name).cloned();
    check_body_name(s, &name, before.is_some())?;
    check_free(&s.model, &region, before.is_some())?;
    let (walls, vacuum_of) = (walls_name(&name), vacuum_name(&name));
    let wall_target = Target::Set(walls.clone());
    let wall_condition = match conductivity {
        Some(conductivity) => BoundaryCondition::Conductor { target: wall_target, conductivity, permeability: permeability.unwrap_or(1.0) },
        None => BoundaryCondition::PerfectConductor { target: wall_target },
    };
    // Before the geometry, which takes longer.
    wall_condition.validate()?;

    s.model.set_em_region(region.clone())?;
    let region = s.model.em_region(&name).cloned().unwrap_or(region);
    let cleared = super::datum::recut_making(s, Some(&name))?;
    let d = design(s)?;
    let errors: Vec<String> = d.errors.iter().filter(|e| e.feature == feature(&name)).map(|e| shown_error(s.units(), e).message).collect();
    if !errors.is_empty() {
        return Err(EngineError::Params(format!("em region `{name}`: {}", errors.join("; "))));
    }
    let not_made = || EngineError::Params(format!("em region `{name}` made no body"));
    let shape = d.body(&name).ok_or_else(not_made)?;
    let report: EmRegionReport = d.em_regions().iter().find(|r| r.name == name).ok_or_else(not_made)?.clone();
    if !report.ports.is_empty() {
        let mesh = shape.tessellate(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * shape.size()?)?;
        for port in &report.ports {
            check_aperture(s, shape, &mesh, &name, port)?;
        }
    }
    let (port_faces, wall_faces) = faces_of(shape, &region)?;
    let mut ports = Vec::with_capacity(report.ports.len());
    for port in &report.ports {
        let all = d.openings(&port.body, &port.face)?;
        let mut v = opening_json(&port.opening);
        if let Some(o) = v.as_object_mut() {
            o.insert("port".into(), json!(port.port));
            o.insert("body".into(), json!(port.body));
            o.insert("face".into(), json!(port.face));
            o.insert("openings".into(), all.iter().map(opening_json).collect());
            o.insert("condition".into(), json!(port_name(&name, port.port)));
        }
        ports.push(v);
    }

    let m = &mut s.model;
    for old in before.iter().flat_map(|b| &b.ports).filter(|q| !region.ports.iter().any(|p| p.port == q.port)) {
        remove_port(m, &name, old.port)?;
    }
    let mut conditions: Vec<String> = Vec::new();
    for (port, face) in port_faces {
        let of = port_name(&name, port);
        put_set(m, &of, vec![face])?;
        put_condition(m, &of, BoundaryCondition::WaveguidePort { target: Target::Set(of.clone()), port })?;
        conditions.push(of);
    }
    put_set(m, &walls, wall_faces)?;
    put_condition(m, &walls, wall_condition)?;
    conditions.push(walls);
    put_set(m, &vacuum_of, vec![GeometryRef::body(name.as_str())?])?;
    if !s.design.as_deref().and_then(|d| d.body(&name)).is_some_and(|shape| covered(m, &region, shape)) {
        return Err(EngineError::Params(format!("em region `{name}`: its ports and walls do not take each face of its body once")));
    }
    // The command decides nothing about these two once made: what the user made of them stays.
    if m.material(&vacuum_of).is_none() {
        m.add_material(&vacuum_of, vacuum())?;
    }
    if m.section(&vacuum_of).is_none() {
        let section = Section {
            set: vacuum_of.clone(),
            material: vacuum_of.clone(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        };
        m.add_section(&vacuum_of, section)?;
    }
    let kept = m.section(&vacuum_of).map(|x| x.material.clone()).filter(|x| m.material(x) != Some(&vacuum()));

    let mut sets = conditions.clone();
    sets.push(vacuum_of.clone());
    let note = format!(
        "List {} in the electromagnetic step, and mesh this body alone: mesh.tet.generate {{\"body\": \"{name}\"}} (without `body` every body is meshed, the metal too)",
        fieldcraft_model::listed(conditions.iter().map(String::as_str))
    );
    let mut reply = json!({
        "name": name,
        "body": name,
        "metal": region.metal,
        "volume": report.volume,
        "ports": ports,
        "walls": report.walls.iter().map(|(body, faces)| json!({"body": body, "faces": faces})).collect::<Vec<_>>(),
        "sets": sets,
        "boundary_conditions": conditions,
        "material": vacuum_of,
        "section": vacuum_of,
        "note": note,
    });
    if let (Some(material), Some(o)) = (kept, reply.as_object_mut()) {
        o.insert(
            "warnings".into(),
            json!([format!("section `{vacuum_of}` keeps material `{material}`, which you gave it or changed: it is not vacuum")]),
        );
    }
    let mut reply = cleared.report_if_any(s, reply);
    super::virtual_faces::report_stale(s, std::slice::from_ref(&name), &mut reply);
    Ok(reply)
}

/// Whether the mesh of region `name` is of the body it made, not of one of the design's own that has
/// come to have the name; without the design, by what the file says of the mesh.
fn made(s: &Session, name: &str) -> bool {
    match s.design.as_deref() {
        Some(d) => d.source_body(name).is_none(),
        None => s.em_shapes.get(name) != Some(&None),
    }
}

fn delete(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?;
    let removed = s.model.remove_em_region(name)?;
    let (walls, vacuum) = (walls_name(name), vacuum_name(name));
    let m = &mut s.model;
    for p in &removed.ports {
        remove_port(m, name, p.port)?;
    }
    if owns_condition(m, &walls, None) {
        m.remove_boundary_condition(&walls)?;
    }
    // Before its section goes, which tells whose it is.
    let own_material = owns_material(m, &vacuum);
    if owns_section(m, &vacuum) {
        m.remove_section(&vacuum)?;
    }
    if own_material {
        m.remove_material(&vacuum)?;
    }
    for set in [&walls, &vacuum] {
        if owns_set(m, name, set) {
            m.remove_set(set)?;
        }
    }
    // A body of the design's own that has come to have the name keeps its mesh.
    let bodies = if made(s, name) { vec![name.to_string()] } else { Vec::new() };
    super::virtual_faces::reapply(s, &[], &bodies, json!({"deleted": name, "metal": removed.metal}))
}

/// What a file keeps of the meshed bodies of the regions, to tell on opening whether the vacuum is
/// still the one they were meshed in: their shapes in the open design, else as they were read. One
/// that cannot be measured is left out.
pub(super) fn shapes(s: &Session) -> fieldcraft_io::EmShapes {
    let bodies = s.model.meshed_bodies();
    let meshed = s.model.em_regions().iter().filter(|r| bodies.contains(r.name.as_str()));
    let shape = |name: &str| match s.design.as_deref() {
        Some(d) => d.em_shape(name).ok(),
        None => s.em_shapes.get(name).cloned(),
    };
    meshed.filter_map(|r| Some((r.name.clone(), shape(&r.name)?))).collect()
}

/// The regions of `model` whose mesh is not known to be of the vacuum `now` has: `shapes`, saved
/// with it, has another shape, or none at all. Keeping the latter would let the next save say that
/// it fits.
pub(super) fn outdated(model: &Model, now: &Design, shapes: &fieldcraft_io::EmShapes) -> Vec<String> {
    let bodies = model.meshed_bodies();
    let meshed = model.em_regions().iter().filter(|r| bodies.contains(r.name.as_str()));
    let fits = |name: &str| match (shapes.get(name), now.em_shape(name)) {
        (Some(Some(was)), Ok(Some(is))) => was.same(&is),
        (Some(None), Ok(None)) => true,
        _ => false,
    };
    meshed.filter(|r| !fits(&r.name)).map(|r| r.name.clone()).collect()
}

/// The regions of `model` whose body changed from `before` to `now`, is no longer made, or is made
/// where it was not: the mesh of that name is of a vacuum that is no longer there, or of a body of
/// the design's own that had the name.
pub(super) fn changed(model: &Model, before: &Design, now: &Design) -> Result<Vec<String>> {
    let mut out = Vec::new();
    for r in model.em_regions() {
        let kept = match (body_of(before, &r.name), body_of(now, &r.name)) {
            (Some(was), Some(is)) => super::edit::same_shape(was, is)?,
            (None, None) => true,
            _ => false,
        };
        if !kept {
            out.push(r.name.clone());
        }
    }
    Ok(out)
}

/// The parameters that make region `name` as it is, for its form.
pub fn params(m: &Model, name: &str) -> Option<Value> {
    let r = m.em_region(name)?;
    let mut v = json!({"name": r.name, "metal": r.metal, "ports": r.ports});
    let walls = walls_name(name);
    if let (Some(BoundaryCondition::Conductor { conductivity, permeability, .. }), Some(o)) = (m.boundary_condition(&walls), v.as_object_mut())
        && owns_condition(m, &walls, None)
    {
        o.insert("conductivity".into(), json!(conductivity));
        o.insert("permeability".into(), json!(permeability));
    }
    Some(v)
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use fieldcraft_geometry::em_region::wall_face_name;

    use super::super::datum::tests::scripted;
    use super::*;

    /// The bore of a WR-90 guide, in millimetres.
    const A: f64 = 22.86;
    const B: f64 = 10.16;
    /// The length of the guides.
    const L: f64 = 30.0;

    fn boxed(lo: [f64; 3], hi: [f64; 3], more: Value) -> Value {
        let mut p = json!({"length": hi[0] - lo[0], "width": hi[1] - lo[1], "height": hi[2] - lo[2], "corner": lo});
        p.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
        json!({"command": "solid.box", "params": p})
    }

    /// A guide `Guide` along z from 0 to `length`, its walls 2 mm, with a square flange at each
    /// end and four bolt holes (`bolt` from the middle along x) through each flange; `bore` cuts
    /// its inside.
    fn guide_of(length: f64, bolt: f64, bore: Value) -> Vec<Value> {
        let on = |op: &str| json!({"operation": op, "targets": ["Guide"]});
        let mut c = vec![
            boxed([-A / 2.0 - 2.0, -B / 2.0 - 2.0, 0.0], [A / 2.0 + 2.0, B / 2.0 + 2.0, length], json!({"body_name": "Guide"})),
            boxed([-20.0, -20.0, 0.0], [20.0, 20.0, 5.0], on("join")),
            boxed([-20.0, -20.0, length - 5.0], [20.0, 20.0, length], on("join")),
            bore,
        ];
        for x in [-bolt, bolt] {
            for y in [-14.0, 14.0] {
                for z in [0.0, length - 5.0] {
                    c.push(json!({"command": "solid.cylinder", "params": {"base": [x, y, z], "axis": "Z", "diameter": 4.2, "height": 5, "operation": "cut", "targets": ["Guide"]}}));
                }
            }
        }
        c
    }

    fn bore(length: f64) -> Value {
        boxed([-A / 2.0, -B / 2.0, 0.0], [A / 2.0, B / 2.0, length], json!({"operation": "cut", "targets": ["Guide"]}))
    }

    fn guide() -> (crate::tests::TempDir, Session) {
        scripted(json!(guide_of(L, 15.5, bore(L))))
    }

    /// The guide with a plate `Plug` on its far flange.
    fn plugged() -> (crate::tests::TempDir, Session) {
        let mut c = guide_of(L, 15.5, bore(L));
        c.push(boxed([-20.0, -20.0, L], [20.0, 20.0, L + 2.0], json!({"body_name": "Plug"})));
        scripted(json!(c))
    }

    /// The face of `body` at `point`.
    fn face_at(s: &Session, body: &str, point: [f64; 3]) -> String {
        let shape = s.design.as_ref().unwrap().body(body).unwrap();
        let f = shape.nearest_faces(&[point], 0.01).unwrap()[0].unwrap();
        shape.faces()[f as usize].name.clone()
    }

    /// The flange faces of `Guide`, near and far.
    fn flanges(s: &Session, length: f64) -> [String; 2] {
        [face_at(s, "Guide", [18.0, 0.0, 0.0]), face_at(s, "Guide", [18.0, 0.0, length])]
    }

    fn two_ports(s: &Session, length: f64) -> Value {
        let [near, far] = flanges(s, length);
        json!([{"body": "Guide", "face": near}, {"body": "Guide", "face": far}])
    }

    fn make(s: &mut Session) -> Value {
        let ports = two_ports(s, L);
        s.execute("geometry.em_region.create", &json!({"name": "WG", "ports": ports})).unwrap()
    }

    fn bodies(s: &Session) -> Vec<&str> {
        s.design.as_deref().unwrap().bodies.iter().map(|b| b.name.as_str()).collect()
    }

    fn close(a: &Value, b: f64, tol: f64) {
        assert!((a.as_f64().unwrap() - b).abs() <= tol, "{a} vs {b}");
    }

    /// `command` is refused with a message holding every one of `says`, and changes nothing.
    fn refused(s: &mut Session, command: &str, params: Value, says: &[&str]) {
        let (model, journal, had) = (s.model.clone(), s.journal.len(), s.design.as_deref().map(|d| d.bodies.len()));
        let e = s.execute(command, &params).map(|r| panic!("{params} was taken: {r}")).unwrap_err().to_string();
        assert!(!e.contains("panicked") && !e.contains("internal"), "{e}");
        for x in says {
            assert!(e.contains(x), "no `{x}` in: {e}");
        }
        assert!(s.model == model && s.journal.len() == journal, "{params} changed the model");
        assert_eq!(s.design.as_deref().map(|d| d.bodies.len()), had, "{params} changed the design");
    }

    fn drive(s: &mut Session, conditions: Value) {
        s.execute(
            "model.step.create",
            &json!({"name": "Sweep", "procedure": {"type": "driven", "start_hz": 1e10, "stop_hz": 1e10, "order": 1}, "boundary_conditions": conditions}),
        )
        .unwrap();
    }

    /// The vacuum of a flanged WR-90 guide: its body beside the metal, every one of its faces in a
    /// port's set or the walls', and the definitions on them.
    #[test]
    fn a_guide_gets_its_vacuum_ports_and_walls() {
        let (_dir, mut s) = guide();
        let r = make(&mut s);
        assert_eq!(bodies(&s), ["Guide", "WG"]);
        assert_eq!((r["body"].as_str(), &r["metal"]), (Some("WG"), &json!(["Guide"])));
        close(&r["volume"], A * B * L, 1e-6 * A * B * L);
        for (i, z) in [0.0, L].into_iter().enumerate() {
            let p = &r["ports"][i];
            assert_eq!((p["port"].as_u64(), p["rectangle"].as_bool()), (Some(i as u64 + 1), Some(true)), "{p}");
            for (k, x) in [0.0, 0.0, z].into_iter().enumerate() {
                close(&p["centre"][k], x, 1e-6);
            }
            close(&p["size"][0], A, 1e-6);
            close(&p["size"][1], B, 1e-6);
            close(&p["area"], A * B, 1e-4);
            // The bore and the four bolt holes.
            assert_eq!(p["openings"].as_array().unwrap().len(), 5, "{p}");
        }
        assert_eq!(r["walls"], json!([{"body": "Guide", "faces": 4}]));
        assert_eq!(r["boundary_conditions"], json!(["WG_port1", "WG_port2", "WG_walls"]));
        assert_eq!(r["sets"], json!(["WG_port1", "WG_port2", "WG_walls", "WG_vacuum"]));
        assert!(r["note"].as_str().unwrap().contains(r#"mesh.tet.generate {"body": "WG"}"#), "{r}");
        assert!(r.get("warnings").is_none(), "{r}");

        let m = &s.model;
        for port in [1, 2] {
            let name = format!("WG_port{port}");
            assert_eq!(m.boundary_condition(&name), Some(&BoundaryCondition::WaveguidePort { target: Target::Set(name.clone()), port }));
            assert_eq!(m.set(&name).unwrap().geometry, [GeometryRef::face("WG", port_face("WG", port)).unwrap()]);
        }
        assert_eq!(m.boundary_condition("WG_walls"), Some(&BoundaryCondition::PerfectConductor { target: Target::Set("WG_walls".into()) }));
        assert_eq!(m.set("WG_vacuum").unwrap().geometry, [GeometryRef::body("WG").unwrap()]);
        assert_eq!(m.section("WG_vacuum").map(|x| (x.set.as_str(), x.material.as_str())), Some(("WG_vacuum", "WG_vacuum")));
        assert_eq!(m.material("WG_vacuum").unwrap().electromagnetic, Some(Electromagnetic::default()));
        each_face_once(&s, 6);
    }

    /// Each of the `count` faces of `WG` is in exactly one of the sets of its ports and walls.
    fn each_face_once(s: &Session, count: usize) {
        let faces = s.design.as_deref().unwrap().body("WG").unwrap().faces();
        assert_eq!(faces.len(), count, "{:?}", faces.iter().map(|f| &f.name).collect::<Vec<_>>());
        for f in faces {
            let face = GeometryRef::face("WG", f.name.as_str()).unwrap();
            let on = |name: &str| s.model.set(name).unwrap().geometry.iter().any(|g| g.selects(&face));
            assert_eq!(["WG_port1", "WG_port2", "WG_walls"].iter().filter(|n| on(n)).count(), 1, "{}", f.name);
        }
    }

    /// A tube from 0 to `L` and a flange of its own on its end, 5 mm thick; the flange's bore is
    /// `step` wider on each side.
    fn tube_and_flange(step: f64) -> Vec<Value> {
        let on = |body: &str| json!({"operation": "cut", "targets": [body]});
        vec![
            boxed([-A / 2.0 - 2.0, -B / 2.0 - 2.0, 0.0], [A / 2.0 + 2.0, B / 2.0 + 2.0, L], json!({"body_name": "Tube"})),
            boxed([-A / 2.0, -B / 2.0, 0.0], [A / 2.0, B / 2.0, L], on("Tube")),
            boxed([-20.0, -20.0, L], [20.0, 20.0, L + 5.0], json!({"body_name": "Flange"})),
            boxed([-A / 2.0 - step, -B / 2.0 - step, L], [A / 2.0 + step, B / 2.0 + step, L + 5.0], on("Flange")),
        ]
    }

    /// The walls keep their name whatever bodies are behind them, so their set stays right when an
    /// edit of the design changes how many there are, in the model file too. A set the user
    /// changed is not overwritten: the faces left without a condition are named.
    #[test]
    fn the_walls_set_outlives_a_changed_design() {
        let (dir, mut s) = scripted(json!(tube_and_flange(0.0)));
        let ports = json!([
            {"body": "Tube", "face": face_at(&s, "Tube", [12.5, 0.0, 0.0])},
            {"body": "Flange", "face": face_at(&s, "Flange", [18.0, 0.0, L + 5.0])},
        ]);
        s.execute("geometry.em_region.create", &json!({"name": "WG", "ports": ports})).unwrap();
        each_face_once(&s, 6);
        let walls = s.model.set("WG_walls").unwrap().clone();
        assert_eq!(walls.geometry, [GeometryRef::face("WG", wall_face_name("WG")).unwrap()]);
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        let write = |step: f64| {
            let c = json!({"commands": tube_and_flange(step)});
            std::fs::write(&path, fieldcraft_geometry::script_design(&c.to_string()).unwrap()).unwrap();
        };
        let file = dir.path().join("two.fieldcraft");
        s.execute("file.save", &json!({"path": file.to_str().unwrap()})).unwrap();

        // Flush walls are four faces; with a step there are four of each body and the tube's end.
        write(1.0);
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!((&r["warnings"], &r["stale"]["sets"]), (&json!([]), &json!([])), "{r}");
        each_face_once(&s, 11);
        let mut t = Session::default();
        let r = t.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
        assert!(!r["warnings"].to_string().contains("magnetic walls"), "{r}");
        each_face_once(&t, 11);
        assert_eq!((s.model.set("WG_walls"), t.model.set("WG_walls")), (Some(&walls), Some(&walls)));

        // A set of the user's own.
        let first = format!("{}#0", wall_face_name("WG"));
        let mine = json!({"name": "WG_walls", "geometry": [{"body": "WG", "face": first}]});
        t.execute("model.set.edit", &mine).unwrap();
        let kept = t.model.set("WG_walls").unwrap().clone();
        let r = t.execute("geometry.open", &json!({"path": path})).unwrap();
        assert!(magnetic(&r["warnings"]).contains("region:WG:wall#1"), "{r}");
        assert_eq!(t.model.set("WG_walls"), Some(&kept));
    }

    /// What `v` says of magnetic walls.
    fn magnetic(v: &Value) -> String {
        let text = v.to_string();
        if text.contains("magnetic walls") { text } else { String::new() }
    }

    fn checked(s: &mut Session) -> String {
        magnetic(&s.execute("model.check", &json!({})).unwrap()["diagnostics"])
    }

    /// A wall merged with another has a new name, by which its facets are tagged: the walls' set
    /// no longer takes it, which is said until the region is made again.
    #[test]
    fn a_merged_wall_is_not_left_a_magnetic_wall_unsaid() {
        let (_dir, mut s) = guide();
        make(&mut s);
        assert_eq!(checked(&mut s), "");
        let wall = |p: [f64; 3]| json!({"body": "WG", "face": face_at(&s, "WG", p)});
        let faces = json!([wall([A / 2.0, 0.0, 15.0]), wall([0.0, B / 2.0, 15.0])]);
        let r = s.execute("geometry.faces.merge", &json!({"name": "Corner", "faces": faces})).unwrap();
        assert!(magnetic(&r["warnings"]).contains("merge:Corner"), "{r}");
        assert!(checked(&mut s).contains("merge:Corner"));
        let ports = two_ports(&s, L);
        s.execute("geometry.em_region.create", &json!({"name": "WG", "ports": ports})).unwrap();
        assert_eq!(checked(&mut s), "");
        each_face_once(&s, 5);
    }

    /// A wall condition moved to another set leaves the walls bare; one the step does not list
    /// leaves them bare in it. The check says both, and the solve the second.
    #[test]
    fn walls_without_an_active_condition_are_said() {
        let (_dir, mut s) = guide();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 12})).unwrap();
        drive(&mut s, json!(["WG_port1", "WG_port2"]));
        let said = checked(&mut s);
        assert!(said.contains("no electromagnetic boundary condition of step `Sweep`") && said.contains("region:WG:wall"), "{said}");
        let r = s.execute("solve.driven", &json!({"step": "Sweep"})).unwrap();
        assert!(magnetic(&r["warnings"]).contains("step `Sweep`"), "{r}");

        let (_dir, mut s) = guide();
        make(&mut s);
        let target = Target::Set("WG_port1".into());
        s.model.replace_boundary_condition("WG_walls", BoundaryCondition::PerfectConductor { target }).unwrap();
        assert!(checked(&mut s).contains("no electromagnetic boundary condition is on face `region:WG:wall"));
    }

    /// A model whose design is not found still says which walls a step forgot, by its mesh; one of a
    /// body of the design's own that had the name says nothing.
    #[test]
    fn forgotten_walls_are_said_without_the_design() {
        let (dir, mut s) = guide();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 12})).unwrap();
        drive(&mut s, json!(["WG_port1", "WG_port2"]));
        let with = checked(&mut s);
        let file = dir.path().join("guide.fieldcraft").to_str().unwrap().to_string();
        s.execute("file.save", &json!({"path": file})).unwrap();
        std::fs::remove_file(s.sources.design.as_ref().unwrap().path()).unwrap();
        let mut t = Session::default();
        t.execute("file.open", &json!({"path": file})).unwrap();
        assert!(t.design.is_none());
        let said = checked(&mut t);
        assert!(said.contains("no electromagnetic boundary condition of step `Sweep`") && said.contains("region:WG:wall"), "{said}");
        assert!(!said.contains("region:WG:port") && with.contains("region:WG:wall"), "{said}");
        let r = t.execute("solve.driven", &json!({"step": "Sweep"})).unwrap();
        assert!(magnetic(&r["warnings"]).contains("step `Sweep`"), "{r}");
        t.em_shapes.insert("WG".into(), None);
        assert_eq!(checked(&mut t), "");
    }

    /// A condition that holds no field leaves a wall bare, and so does a port in a cavity step,
    /// which takes conductors only.
    #[test]
    fn conditions_that_do_not_act_leave_walls_bare() {
        let (_dir, mut s) = guide();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 12})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Modes", "procedure": {"type": "cavity", "modes": 2}, "boundary_conditions": ["WG_port1", "WG_walls"]}),
        )
        .unwrap();
        let said = checked(&mut s);
        assert!(said.contains("no conductor of step `Modes`") && said.contains("region:WG:port1") && !said.contains("region:WG:wall"), "{said}");
        s.model.replace_boundary_condition("WG_walls", BoundaryCondition::Fixed { target: Target::Set("WG_walls".into()) }).unwrap();
        assert!(checked(&mut s).contains("no electromagnetic boundary condition is on face `region:WG:wall"));
    }

    /// Walls given facet by facet have their condition, as long as no facet is left out.
    #[test]
    fn walls_listed_by_facets_are_not_bare() {
        let (_dir, mut s) = guide();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 12})).unwrap();
        let mut faces = s.model.resolve_set("WG_walls").unwrap().faces;
        s.model.replace_set("WG_walls", Set { faces: faces.clone(), ..Set::default() }).unwrap();
        assert_eq!(checked(&mut s), "");
        faces.pop();
        s.model.replace_set("WG_walls", Set { faces, ..Set::default() }).unwrap();
        assert!(checked(&mut s).contains("region:WG:wall"));
    }

    /// A cut through a port's face breaks the region: the partition's reply says so.
    #[test]
    fn a_cut_that_breaks_a_region_says_so() {
        let (_dir, mut s) = guide();
        make(&mut s);
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 0}})).unwrap();
        let r = s.execute("geometry.partition", &json!({"name": "Half", "datum": "Mid"})).unwrap();
        assert_eq!(bodies(&s), ["Guide/a", "Guide/b"]);
        let warnings = r["warnings"].to_string();
        assert!(warnings.contains("em region WG") && warnings.contains("cut into 2 pieces"), "{r}");
    }

    /// Undo takes the region out whole and redo puts it back; the file keeps the recipe and
    /// opening it makes the body again.
    #[test]
    fn a_region_is_undone_saved_and_made_again() {
        let (dir, mut s) = guide();
        let before = s.model.clone();
        make(&mut s);
        let made = s.model.clone();
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model == before && bodies(&s) == ["Guide"]);
        s.execute("edit.redo", &json!({})).unwrap();
        assert!(s.model == made && bodies(&s) == ["Guide", "WG"]);
        let file = dir.path().join("guide.fieldcraft");
        s.execute("file.save", &json!({"path": file.to_str().unwrap()})).unwrap();
        let mut t = Session::default();
        let r = t.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
        assert_eq!(r["stale"], json!({"mesh_bodies": [], "sets": [], "seeds": [], "references": []}), "{r}");
        assert!(t.model.em_regions() == s.model.em_regions() && t.model.sets() == s.model.sets());
        assert_eq!(t.design.as_deref().unwrap().em_regions(), s.design.as_deref().unwrap().em_regions());
        // Opening the design again makes it too, and finds nothing stale.
        let design = s.sources.design.as_ref().unwrap().path().to_string();
        let r = s.execute("geometry.open", &json!({"path": design})).unwrap();
        assert_eq!((&r["errors"], &r["stale"]["sets"]), (&json!([]), &json!([])), "{r}");
        assert_eq!(bodies(&s), ["Guide", "WG"]);
    }

    /// The same name again edits the region: its conditions change in place, a port left out goes
    /// with its set and condition, and the mesh of a vacuum that did not change stays.
    #[test]
    fn the_same_name_again_edits_the_region() {
        let (_dir, mut s) = plugged();
        let ports = two_ports(&s, L);
        let open = json!({"name": "WG", "metal": ["Guide"], "ports": ports});
        s.execute("geometry.em_region.create", &open).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 8})).unwrap();
        let meshed = s.model.elements().len();
        // Copper walls on the same vacuum.
        let mut copper = open.clone();
        copper["conductivity"] = json!(5.8e7);
        let r = s.execute("geometry.em_region.create", &copper).unwrap();
        assert!(r.get("replaced").is_none() && s.model.elements().len() == meshed, "{r}");
        let walls = Target::Set("WG_walls".into());
        let copper_walls = BoundaryCondition::Conductor { target: walls, conductivity: 5.8e7, permeability: 1.0 };
        assert_eq!(s.model.boundary_condition("WG_walls"), Some(&copper_walls));
        assert_eq!(params(&s.model, "WG").unwrap()["conductivity"], json!(5.8e7));
        // The far end closed by the plug: port 2 goes, and the plug is a wall.
        let short = json!({"name": "WG", "ports": [ports[0]]});
        drive(&mut s, json!(["WG_port1", "WG_port2", "WG_walls"]));
        refused(&mut s, "geometry.em_region.create", short.clone(), &["WG_port2", "step `Sweep`"]);
        s.execute("model.step.activate", &json!({"step": "Sweep", "boundary_conditions": ["WG_port2"], "active": false})).unwrap();
        let r = s.execute("geometry.em_region.create", &short).unwrap();
        assert_eq!(r["metal"], json!(["Guide", "Plug"]));
        assert_eq!(r["walls"], json!([{"body": "Guide", "faces": 4}, {"body": "Plug", "faces": 1}]));
        assert!(s.model.set("WG_port2").is_none() && s.model.boundary_condition("WG_port2").is_none());
        assert_eq!(s.model.set("WG_walls").unwrap().geometry, [GeometryRef::face("WG", wall_face_name("WG")).unwrap()]);
        assert_eq!(s.model.em_regions().len(), 1);
        // Another end makes another body: its mesh goes.
        assert_eq!(r["replaced"][0]["body"], "WG", "{r}");
        // A dielectric the user gave the vacuum stays, and is said.
        s.execute("model.material.edit", &json!({"name": "WG_vacuum", "electromagnetic": {"permittivity": 2.1}})).unwrap();
        let r = s.execute("geometry.em_region.create", &short).unwrap();
        assert!(r["warnings"][0].as_str().unwrap().contains("not vacuum"), "{r}");
        assert_eq!(s.model.material("WG_vacuum").unwrap().electromagnetic.unwrap().permittivity, 2.1);
    }

    /// Deleting takes the body, its mesh and its definitions, with or without the design open;
    /// refused while a step uses a condition.
    #[test]
    fn deleting_takes_what_was_made() {
        let (_dir, mut s) = guide();
        let before = s.model.clone();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 8})).unwrap();
        drive(&mut s, json!(["WG_port1", "WG_walls"]));
        refused(&mut s, "geometry.em_region.delete", json!({"name": "WG"}), &["WG_port1", "step `Sweep`"]);
        refused(&mut s, "geometry.em_region.delete", json!({"name": "Other"}), &["Other"]);
        s.execute("model.step.delete", &json!({"name": "Sweep"})).unwrap();
        s.execute("model.set.create", &json!({"name": "Mine", "geometry": [{"body": "WG", "face": "region:WG:port1"}]})).unwrap();
        let undeleted = s.model.clone();
        let r = s.execute("geometry.em_region.delete", &json!({"name": "WG"})).unwrap();
        assert_eq!((&r["replaced"][0]["body"], &r["stale_sets"]), (&json!("WG"), &json!(["Mine"])), "{r}");
        assert_eq!(bodies(&s), ["Guide"]);
        assert!(s.model.elements().is_empty() && s.model.em_regions().is_empty());
        s.execute("model.set.delete", &json!({"name": "Mine"})).unwrap();
        assert!(s.model.sets() == before.sets() && s.model.boundary_conditions() == before.boundary_conditions());
        assert!(s.model.materials() == before.materials() && s.model.sections() == before.sections());
        // Without the design; a condition made something else since is the user's.
        let mut t = Session { model: undeleted, ..Session::default() };
        t.model.replace_boundary_condition("WG_port1", BoundaryCondition::WaveguidePort { target: Target::Set("Mine".into()), port: 1 }).unwrap();
        t.execute("geometry.em_region.delete", &json!({"name": "WG"})).unwrap();
        assert!(t.model.em_regions().is_empty() && t.model.elements().is_empty());
        assert_eq!(t.model.boundary_conditions().keys().collect::<Vec<_>>(), ["WG_port1"]);
    }

    /// No definition or body of someone else's is taken over.
    #[test]
    fn names_that_are_taken_are_refused() {
        let (_dir, mut s) = guide();
        let ports = two_ports(&s, L);
        let ask = |name: &str| json!({"name": name, "ports": ports});
        refused(&mut s, "geometry.em_region.create", ask("Guide"), &["Guide"]);
        refused(&mut s, "geometry.em_region.create", json!({"name": "Guide", "metal": ["Other"], "ports": ports}), &["Guide"]);
        let taken = [
            ("model.set.create", json!({"name": "WG_port2", "geometry": [{"body": "Guide"}]}), "set `WG_port2`"),
            ("model.material.create", json!({"name": "WG_vacuum", "electromagnetic": {}}), "material `WG_vacuum`"),
        ];
        for (command, params, says) in taken {
            s.execute(command, &params).unwrap();
            refused(&mut s, "geometry.em_region.create", ask("WG"), &[says]);
            s.execute("edit.undo", &json!({})).unwrap();
        }
        // Once made, one that no longer targets the region is not its own any more.
        make(&mut s);
        s.execute("model.set.edit", &json!({"name": "WG_walls", "geometry": [{"body": "Guide"}]})).unwrap();
        refused(&mut s, "geometry.em_region.create", ask("WG"), &["set `WG_walls`"]);
    }

    /// An aperture the driven step does not take is refused with its reason.
    #[test]
    fn apertures_the_solver_cannot_take_are_refused() {
        let square = boxed([-8.0, -5.0, 0.0], [2.0, 5.0, L], json!({"operation": "cut", "targets": ["Guide"]}));
        let round = json!({"command": "solid.cylinder", "params": {"base": [0, 0, 0], "axis": "Z", "diameter": 9, "height": L, "operation": "cut", "targets": ["Guide"]}});
        for (bore, says) in [(square, "is square"), (round, "is not a rectangle")] {
            let mut c = guide_of(L, 15.5, bore);
            c.truncate(4);
            let (_dir, mut s) = scripted(json!(c));
            let ports = two_ports(&s, L);
            refused(&mut s, "geometry.em_region.create", json!({"name": "WG", "ports": ports}), &["port 1", says]);
        }
        // A bore turned 20° in its plane.
        let (sin, cos) = (0.342_020_143_325_668_7, 0.939_692_620_785_908_4);
        let corner = |x: f64, y: f64| json!([x * cos - y * sin, x * sin + y * cos]);
        let (a, b) = (8.0, 3.0);
        let mut c = guide_of(L, 15.5, bore(L));
        c.truncate(3);
        c.extend([
            json!({"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}}),
            json!({"command": "sketch.line", "params": {"points": [corner(-a, -b), corner(a, -b), corner(a, b), corner(-a, b)], "closed": true}}),
            json!({"command": "sketch.finish", "params": {}}),
            json!({"command": "solid.extrude", "params": {"distance": L, "operation": "cut", "targets": ["Guide"]}}),
        ]);
        let (_dir, mut s) = scripted(json!(c));
        let ports = two_ports(&s, L);
        refused(&mut s, "geometry.em_region.create", json!({"name": "WG", "ports": ports}), &["port 1", "turned in its plane"]);
    }

    /// Bad and hostile parameters are refused and change nothing.
    #[test]
    fn hostile_parameters_change_nothing() {
        let (_dir, mut s) = guide();
        let [near, far] = flanges(&s, L);
        let side = face_at(&s, "Guide", [20.0, 0.0, 2.0]);
        let port = |face: &str, more: Value| {
            let mut p = json!({"body": "Guide", "face": face});
            p.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
            p
        };
        let both = json!([port(&near, json!({})), port(&far, json!({}))]);
        for bad in [
            json!({}),
            json!({"name": "WG"}),
            json!({"name": "9", "ports": both}),
            json!({"name": "WG/a", "ports": both}),
            json!({"name": "R".repeat(60), "ports": both}),
            json!({"name": "R".repeat(1 << 20), "ports": both}),
            json!({"name": "WG", "ports": 3}),
            json!({"name": "WG", "ports": [{"body": "Guide"}]}),
            json!({"name": "WG", "ports": [{"body": "Nope", "face": near}]}),
            json!({"name": "WG", "ports": [port("nope", json!({}))]}),
            json!({"name": "WG", "ports": [port(&side, json!({}))]}),
            json!({"name": "WG", "ports": [port(&near, json!({"port": 0}))]}),
            json!({"name": "WG", "ports": [port(&near, json!({"port": -1}))]}),
            json!({"name": "WG", "ports": [port(&near, json!({"port": 1})), port(&far, json!({"port": 1}))]}),
            json!({"name": "WG", "ports": [port(&near, json!({"port": 1})), port(&far, json!({"port": 3}))]}),
            json!({"name": "WG", "ports": [port(&near, json!({"port": 4_294_967_296_u64}))]}),
            json!({"name": "WG", "ports": [port(&near, json!({"opening": [1, 2]}))]}),
            json!({"name": "WG", "ports": [port(&near, json!({"opening": [1e300, 0, 0]})), port(&far, json!({}))]}),
            json!({"name": "WG", "ports": (0..65).map(|_| port(&near, json!({}))).collect::<Vec<_>>()}),
            // One aperture twice, and one left open.
            json!({"name": "WG", "ports": [port(&near, json!({})), port(&near, json!({}))]}),
            json!({"name": "WG", "ports": [port(&near, json!({}))]}),
            json!({"name": "WG", "metal": [], "ports": both}),
            json!({"name": "WG", "metal": ["Nope"], "ports": []}),
            json!({"name": "WG", "metal": ["Guide", "Guide"], "ports": both}),
            json!({"name": "WG", "metal": (0..300).map(|i| format!("B{i}")).collect::<Vec<_>>(), "ports": []}),
            json!({"name": "WG", "ports": both, "conductivity": 0}),
            json!({"name": "WG", "ports": both, "conductivity": -5}),
            json!({"name": "WG", "ports": both, "conductivity": 5.8e7, "permeability": 0}),
            json!({"name": "WG", "ports": both, "permeability": 2}),
            json!({"name": "WG", "ports": both, "region": "open"}),
        ] {
            refused(&mut s, "geometry.em_region.create", bad, &[]);
        }
        refused(&mut Session::default(), "geometry.em_region.create", json!({"name": "WG", "ports": []}), &["design"]);
    }

    /// In a session in inches the opening's point is read, and the reply given, in inches.
    #[test]
    fn a_region_in_inches() {
        let (_dir, mut s) = guide();
        s.execute("model.units", &json!({"system": "in-lbf-s-psi"})).unwrap();
        let [near, far] = flanges(&s, L);
        let ports = json!([{"body": "Guide", "face": near, "opening": [0.1, 0.0, 0.0]}, {"body": "Guide", "face": far}]);
        let r = s.execute("geometry.em_region.create", &json!({"name": "WG", "ports": ports, "conductivity": 5.8e7})).unwrap();
        close(&r["volume"], A * B * L / 25.4f64.powi(3), 1e-6);
        close(&r["ports"][1]["size"][0], 0.9, 1e-8);
        close(&r["ports"][1]["centre"][2], L / 25.4, 1e-8);
        close(&r["ports"][1]["area"], 0.36, 1e-8);
        assert_eq!((&r["units"]["length"], &r["units"]["volume"]), (&json!("in"), &json!("in³")), "{r}");
        close(&json!(s.model.em_region("WG").unwrap().ports[0].opening.unwrap()[0]), 0.00254, 1e-15);
        // Refusals too: a forgotten port, its opening given.
        let e = s.execute("geometry.em_region.create", &json!({"name": "Other", "ports": [ports[1]]})).unwrap_err().to_string();
        assert!(e.contains("0.9 × 0.4 in") && !e.contains(" mm"), "{e}");
        let walls = Target::Set("WG_walls".into());
        assert_eq!(
            s.model.boundary_condition("WG_walls"),
            Some(&BoundaryCondition::Conductor { target: walls, conductivity: 5.8e7, permeability: 1.0 })
        );
    }

    /// An edited design changes the vacuum: the mesh of the old one goes and is reported. Moving
    /// the bolt holes leaves the vacuum and its mesh as they were.
    #[test]
    fn a_changed_metal_takes_the_mesh_of_its_vacuum() {
        let (_dir, mut s) = guide();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 8})).unwrap();
        let meshed = s.model.elements().len();
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        let write = |length: f64, bolt: f64| {
            let c = json!({"commands": guide_of(length, bolt, bore(length))});
            std::fs::write(&path, fieldcraft_geometry::script_design(&c.to_string()).unwrap()).unwrap();
        };
        write(L, 16.5);
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert!(r.get("replaced").is_none() && s.model.elements().len() == meshed, "{r}");
        write(L + 4.0, 16.5);
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!((&r["errors"], &r["replaced"][0]["body"]), (&json!([]), &json!("WG")), "{r}");
        assert!(s.model.elements().is_empty());
        let volume = s.design.as_deref().unwrap().em_regions()[0].volume;
        assert!((volume - A * B * (L + 4.0)).abs() < 1e-6 * volume, "{volume}");
    }

    /// Metal that no longer encloses the vacuum takes its mesh along, and the opened file says
    /// where it leaks in the units the session shows.
    #[test]
    fn a_metal_that_leaks_takes_the_mesh_of_its_vacuum() {
        let (dir, mut s) = guide();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 12})).unwrap();
        let file = dir.path().join("guide.fieldcraft");
        s.execute("file.save", &json!({"path": file.to_str().unwrap()})).unwrap();
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        let mut c = guide_of(L, 15.5, bore(L));
        c.push(boxed([0.0, -2.0, 12.0], [20.0, 2.0, 18.0], json!({"operation": "cut", "targets": ["Guide"]})));
        std::fs::write(&path, fieldcraft_geometry::script_design(&json!({"commands": c}).to_string()).unwrap()).unwrap();
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!((&r["replaced"][0]["body"], bodies(&s)), (&json!("WG"), vec!["Guide"]), "{r}");
        assert!(s.model.elements().is_empty() && r["errors"].to_string().contains("not enclosed"), "{r}");
        assert_eq!(r["stale"]["mesh_bodies"], json!([]), "it has no mesh any more");

        let mut inches = Session::default();
        inches.execute("model.units", &json!({"system": "in-lbf-s-psi"})).unwrap();
        let mut t = Session { default_units: inches.units().clone(), ..Session::default() };
        let r = t.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
        let said = r["warnings"].to_string();
        assert_eq!(r["stale"]["mesh_bodies"], json!([]), "{r}");
        assert!(t.model.display_units().is_none() && said.contains("0.9 × 0.4 in") && !said.contains(" mm"), "{said}");
    }

    /// A body of the design's own that came to have the region's name is not the region's: it
    /// keeps its mesh when the region goes.
    #[test]
    fn deleting_leaves_a_body_of_the_same_name_its_mesh() {
        let (_dir, mut s) = guide();
        make(&mut s);
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        let mut c = guide_of(L, 15.5, bore(L));
        c.push(boxed([40.0, 0.0, 0.0], [50.0, 10.0, 10.0], json!({"body_name": "WG"})));
        std::fs::write(&path, fieldcraft_geometry::script_design(&json!({"commands": c}).to_string()).unwrap()).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 5})).unwrap();
        let meshed = s.model.elements().len();
        let r = s.execute("geometry.em_region.delete", &json!({"name": "WG"})).unwrap();
        assert!(r.get("replaced").is_none() && meshed > 0 && s.model.elements().len() == meshed, "{r}");
    }

    /// Such a body gone again, the vacuum is made in its place: the body's mesh is not the
    /// vacuum's. While the body stays, so does its mesh.
    #[test]
    fn a_region_made_again_does_not_take_over_a_mesh() {
        let (_dir, mut s) = guide();
        make(&mut s);
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        let write = |more: Option<Value>| {
            let c: Vec<Value> = guide_of(L, 15.5, bore(L)).into_iter().chain(more).collect();
            std::fs::write(&path, fieldcraft_geometry::script_design(&json!({"commands": c}).to_string()).unwrap()).unwrap();
        };
        write(Some(boxed([40.0, 0.0, 0.0], [50.0, 10.0, 10.0], json!({"body_name": "WG"}))));
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 5})).unwrap();
        let meshed = s.model.elements().len();
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert!(r.get("replaced").is_none() && meshed > 0 && s.model.elements().len() == meshed, "{r}");
        write(None);
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!((&r["replaced"][0]["body"], bodies(&s)), (&json!("WG"), vec!["Guide", "WG"]), "{r}");
        assert!(s.model.elements().is_empty());
    }

    /// Writes the guide with `more` in it over the session's design file.
    fn rewrite(path: &str, more: Vec<Value>) {
        let c: Vec<Value> = guide_of(L, 15.5, bore(L)).into_iter().chain(more).collect();
        std::fs::write(path, fieldcraft_geometry::script_design(&json!({"commands": c}).to_string()).unwrap()).unwrap();
    }

    /// Two posts across the guide, `x` either side of its middle.
    fn posts(x: f64) -> Vec<Value> {
        [-x, x].map(|x| boxed([x - 1.0, -B / 2.0, 12.0], [x + 1.0, B / 2.0, 14.0], json!({"operation": "join", "targets": ["Guide"]}))).to_vec()
    }

    /// A saved model whose metal changed since opens without the mesh of the vacuum that was, also
    /// where volume, area and centroid stayed; an unchanged one keeps it, whatever else changed.
    #[test]
    fn a_saved_mesh_of_another_vacuum_goes_on_opening() {
        let (dir, mut s) = guide();
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        rewrite(&path, posts(4.0));
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 12})).unwrap();
        let meshed = s.model.elements().len();
        let file = dir.path().join("guide.fieldcraft").to_str().unwrap().to_string();
        s.execute("file.save", &json!({"path": file})).unwrap();
        let open = |file: &str| {
            let mut t = Session::default();
            let r = t.execute("file.open", &json!({"path": file})).unwrap();
            (t, r["warnings"].to_string())
        };
        let (t, said) = open(&file);
        assert!(meshed > 0 && t.model.elements().len() == meshed && !said.contains("em region") && !t.is_dirty(), "{said}");
        rewrite(&path, [posts(4.0), vec![boxed([40.0, 0.0, 0.0], [50.0, 10.0, 10.0], json!({"body_name": "Foot"}))]].concat());
        let (t, said) = open(&file);
        assert!(t.model.elements().len() == meshed && !said.contains("em region"), "{said}");

        rewrite(&path, posts(5.0));
        let (t, said) = open(&file);
        assert!(t.model.elements().is_empty() && t.design.is_some() && t.is_dirty(), "{said}");
        assert!(said.contains("em region `WG`: its mesh") && said.contains("mesh it again"), "{said}");
        // Recovered from an autosave, the same.
        let mut t = Session::default();
        let r = fieldcraft_io::read(&s.recovery_bytes().unwrap()).map(|f| Session::from_file(f, None, &t.file_access, &t.default_units)).unwrap();
        t.replace_with(r.0);
        assert!(t.model.elements().is_empty(), "{:?}", r.1);

        // Without its design the mesh stays, and what it was made in is saved on; the design found
        // again, by either way, tells.
        let away = format!("{path}.away");
        std::fs::rename(&path, &away).unwrap();
        let (mut t, _) = open(&file);
        assert!(t.design.is_none() && t.model.elements().len() == meshed);
        t.execute("file.save", &json!({"path": file})).unwrap();
        std::fs::rename(&away, &path).unwrap();
        assert!(open(&file).0.model.elements().is_empty());
        let r = t.execute("geometry.open", &json!({"path": path})).unwrap();
        assert!(r["replaced"][0]["body"] == "WG" && t.model.elements().is_empty(), "{r}");
        t.execute("edit.undo", &json!({})).unwrap();
        rewrite(&path, posts(4.0));
        let r = t.execute("geometry.open", &json!({"path": path})).unwrap();
        assert!(r.get("replaced").is_none() && t.model.elements().len() == meshed && !r["warnings"].to_string().contains("em region"), "{r}");
    }

    /// A saved mesh of a body of the design's own that had the region's name is not the vacuum's;
    /// while the body stays, so does its mesh, also when the region is deleted without the design at
    /// hand. A mesh of which the file kept no shape is not taken for the vacuum's.
    #[test]
    fn a_saved_mesh_of_another_body_goes_on_opening() {
        let (dir, mut s) = guide();
        make(&mut s);
        let path = s.sources.design.as_ref().unwrap().path().to_string();
        rewrite(&path, vec![boxed([40.0, 0.0, 0.0], [50.0, 10.0, 10.0], json!({"body_name": "WG"}))]);
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 5})).unwrap();
        let meshed = s.model.elements().len();
        let file = dir.path().join("guide.fieldcraft").to_str().unwrap().to_string();
        s.execute("file.save", &json!({"path": file})).unwrap();
        let mut t = Session::default();
        t.execute("file.open", &json!({"path": file})).unwrap();
        assert!(meshed > 0 && t.model.elements().len() == meshed);
        let away = format!("{path}.away");
        std::fs::rename(&path, &away).unwrap();
        t.execute("file.open", &json!({"path": file})).unwrap();
        assert!(t.design.is_none());
        let r = t.execute("geometry.em_region.delete", &json!({"name": "WG"})).unwrap();
        assert!(r.get("replaced").is_none() && t.model.elements().len() == meshed, "{r}");
        std::fs::rename(&away, &path).unwrap();
        rewrite(&path, Vec::new());
        let r = t.execute("file.open", &json!({"path": file})).unwrap();
        assert!(t.model.elements().is_empty() && bodies(&t) == ["Guide", "WG"], "{r}");

        let mut read = fieldcraft_io::read(&std::fs::read(&file).unwrap()).unwrap();
        assert_eq!(read.em_shapes.remove("WG"), Some(None));
        let (u, said, ..) = Session::from_file(read, dir.path().into(), &t.file_access, &t.default_units);
        assert!(u.model.elements().is_empty() && said.iter().any(|w| w.contains("does not say")), "{said:?}");
    }

    /// The form of a closed cavity sends its empty list of ports without a row being touched.
    #[test]
    fn the_form_starts_without_ports() {
        let filled = crate::schema::prefill(super::super::forms::EM_REGION, &json!({"name": "Cavity"}));
        assert_eq!(filled["ports"], json!([]));
    }

    /// Partitions cut the metal, not the vacuum: a region names the whole body, also when it was
    /// picked by a cell, and fills the same space. The body is built again from the cells, so its
    /// mesh goes, and the cut says so.
    #[test]
    fn a_partitioned_metal_encloses_the_same_vacuum() {
        let (_dir, mut s) = guide();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 8})).unwrap();
        let (meshed, volume) = (s.model.elements().len(), s.design.as_deref().unwrap().em_regions()[0].volume);
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "xy", "offset": 15}})).unwrap();
        let r = s.execute("geometry.partition", &json!({"name": "Half", "datum": "Mid"})).unwrap();
        assert_eq!(r["replaced"][0]["body"], "WG", "{r}");
        let d = s.design.as_deref().unwrap();
        assert!(d.errors.is_empty(), "{:?}", d.errors);
        assert_eq!(bodies(&s), ["Guide/a", "Guide/b", "WG"]);
        assert!((d.em_regions()[0].volume - volume).abs() < 1e-9 * volume);
        assert!(meshed > 0 && s.model.elements().is_empty());
        // Made on the cells.
        s.execute("geometry.em_region.delete", &json!({"name": "WG"})).unwrap();
        let ports = json!([
            {"body": "Guide/a", "face": face_at(&s, "Guide/a", [18.0, 0.0, 0.0])},
            {"body": "Guide/b", "face": face_at(&s, "Guide/b", [18.0, 0.0, L])},
        ]);
        let r = s.execute("geometry.em_region.create", &json!({"name": "WG", "ports": ports})).unwrap();
        assert_eq!(r["metal"], json!(["Guide"]), "{r}");
        close(&r["volume"], volume, 1e-9 * volume);
    }

    /// Metal that does not touch the vacuum has no wall there: the set names no face of it.
    #[test]
    fn metal_away_from_the_vacuum_is_in_no_set() {
        let mut c = guide_of(L, 15.5, bore(L));
        c.push(boxed([60.0, 0.0, 0.0], [70.0, 10.0, 10.0], json!({"body_name": "Foot"})));
        let (_dir, mut s) = scripted(json!(c));
        let r = make(&mut s);
        assert_eq!(r["metal"], json!(["Guide", "Foot"]));
        assert!(r.get("stale_sets").is_none(), "{r}");
        assert_eq!(s.model.set("WG_walls").unwrap().geometry, [GeometryRef::face("WG", wall_face_name("WG")).unwrap()]);
        let d = s.design.as_deref().unwrap();
        assert!(super::super::names::stale_uses(&s.model, d).is_empty());
    }

    /// A guide that comes back from a STEP file, without the names of the features that made it,
    /// has the same vacuum, ports and walls.
    #[test]
    fn a_guide_from_a_step_file_has_the_same_vacuum() {
        let (dir, mut s) = guide();
        let built = make(&mut s);
        s.execute("geometry.em_region.delete", &json!({"name": "WG"})).unwrap();
        let path = dir.path().join("guide.step");
        s.execute("geometry.export.step", &json!({"path": path})).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = make(&mut s);
        close(&r["volume"], A * B * L, 1e-6);
        assert_eq!(r["walls"], built["walls"]);
        assert_eq!(r["boundary_conditions"], built["boundary_conditions"]);
        for (k, z) in [(0, 0.0), (1, L)] {
            let p = &r["ports"][k];
            close(&p["size"][0], A, 1e-6);
            close(&p["size"][1], B, 1e-6);
            close(&p["centre"][2], z, 1e-6);
            assert_eq!(p["openings"].as_array().unwrap().len(), 5);
        }
    }

    /// Metal alone to an S-matrix: region, mesh, step, solve. A lossless guide passes its mode
    /// whole; how accurately is the oracle's business.
    #[test]
    fn a_metal_guide_solves_from_its_region() {
        let (_dir, mut s) = guide();
        make(&mut s);
        s.execute("mesh.tet.generate", &json!({"body": "WG", "size": 6})).unwrap();
        assert!(s.model.body_elements("Guide").is_empty());
        drive(&mut s, json!(["WG_port1", "WG_port2", "WG_walls"]));
        let r = s.execute("solve.driven", &json!({"step": "Sweep"})).unwrap();
        let [re, im] = [0, 1].map(|k| r["points"][0]["s"][1][0][k].as_f64().unwrap());
        let s21 = re.hypot(im);
        assert!((s21 - 1.0).abs() < 0.02, "|S21| = {s21}: {r}");
    }
}
