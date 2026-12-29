//! FieldCraft's grid step: bodies of a model, each given as its tagged surface and held to the
//! others by the model's bonds, solved by the finite cell solver ([`fieldcraft_fcm`]) under the
//! model's one static step, and sampled on those surfaces. What `solve.static.grid` and
//! SolidCraft's stress check both run, with no session.
//!
//! The model supplies the step's boundary conditions and loads, whose sets name whole faces of
//! the bodies, the bonds between them, and the isotropic material of each body's solid section.
//! Where no bond of the model joins any two of several bodies and the caller asks for it
//! ([`Problem::find_bonds`]), the bodies are bonded where their faces are found to touch
//! ([`fieldcraft_fcm::touching`]), and the result says which ([`Joint::found`]).
//! The caller supplies the surfaces and the settings. Every number in and out is SI, the
//! model's: a caller whose geometry is in millimetres converts at its own boundary through
//! `fieldcraft_model::units` (`geometry_point`, `geometry_length`, `to_geometry_length`). What
//! the solver cannot do is refused by name and never left out in silence, and whatever the
//! solver did other than what was asked is among the warnings ([`fallbacks`]).

#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]

pub mod sampled;

use sampled::{Read, Sampled};

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fcm::{Curved, Load as GridLoad, MAX_PARTS, Material as GridMaterial, Options, Solution, Stats, Support};
use fieldcraft_fem::frame;
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_model::{
    BoundaryCondition, Distribution, Elastic, Entity, GeometryRef, Load, Model, Procedure, SectionKind, Set, Step, Symmetry, Target, bodies_named,
    first_few, listed, short,
};
use fieldcraft_solver::Limits;

/// The cell size when none is given, as a part of the body's bounding-box diagonal: a starting
/// point and no constant of the method, as the solver's default degree is
/// ([`Options::DEGREE`]). A cube has eleven to twelve cells along an edge at it.
pub const RELATIVE_CELL: f64 = 1.0 / 20.0;
/// The smallest and the largest cell, as parts of the diagonal: one that the solver's grid
/// could not hold for any body, and one that holds the whole body many times over.
pub const MIN_RELATIVE_CELL: f64 = 1e-4;
/// The largest cell, as a part of the diagonal ([`MIN_RELATIVE_CELL`]).
pub const MAX_RELATIVE_CELL: f64 = 2.0;
/// The levels of [`Options::refine`] when none are given: one halving of the cells where the
/// surface is curved. A choice of cost and not fitted to a result: what the levels did not
/// resolve is counted in the reply ([`fieldcraft_fcm::Stats::turning_cells`]).
pub const REFINE: u64 = 1;
/// The facets of a curved face are to be this many to the edge of the smallest cell, at the
/// tightest radius those cells resolve: cells as small as the facets see the facets, and the
/// solver's own check of a curved face has them a fifth of its finest cells at most
/// (`crates/fcm/tests/turning.rs`).
const FACETS_A_CELL: f64 = 5.0;
/// The chordal tolerance, as parts of the diagonal: the meshers' default is the coarsest a
/// body is triangulated at when none is given, and their floor the finest at all.
const MAX_RELATIVE_TOLERANCE: f64 = fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE;
const MIN_RELATIVE_TOLERANCE: f64 = fieldcraft_mesh::MIN_RELATIVE_TOLERANCE;
/// Points of [`Problem::at`], at most: a bound on the reads, as the sampling has its own.
pub const MAX_AT: usize = 10_000;

/// What a grid step cannot be solved for, or the solver's error.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// What the grid cannot solve, by name.
    #[error("not supported yet: {0}")]
    Refused(String),
    /// A definition that is missing or contradictory.
    #[error("{0}")]
    Params(String),
    /// The model's own error, a cancellation among them ([`fieldcraft_model::Error::Cancelled`]).
    #[error(transparent)]
    Model(#[from] fieldcraft_model::Error),
    /// The body's triangulation does not bound a solid.
    #[error("body `{body}`: its surface cannot bound a solid: {source}")]
    Surface { body: String, source: fieldcraft_mesh::Error },
    /// The finite cell solver's error: an invalid input, a limit reached, a singular system.
    #[error(transparent)]
    Grid(#[from] fieldcraft_fcm::Error),
}

/// The crate's result.
pub type Result<T> = std::result::Result<T, Error>;

/// The static step to solve (the only one when `name` is None), refused when the model holds
/// what a grid solve would leave out.
pub fn step<'a>(model: &'a Model, name: Option<&str>) -> Result<&'a Step> {
    let step = model.select_step(name, |procedure| matches!(procedure, Procedure::Static {}), "static")?;
    refuse_interactions(model)?;
    refuse_fields_and_amplitudes(model, step)?;
    Ok(step)
}

/// What the model holds that the grid would leave out: it joins bodies by bonds alone.
fn refuse_interactions(model: &Model) -> Result<()> {
    let kinds: [(&str, Vec<&str>); 6] = [
        ("contact", model.contacts().keys().map(String::as_str).collect()),
        ("tie", model.ties().keys().map(String::as_str).collect()),
        ("coupling", model.couplings().keys().map(String::as_str).collect()),
        ("point mass", model.masses().keys().map(String::as_str).collect()),
        ("spring", model.springs().keys().map(String::as_str).collect()),
        ("cyclic symmetry", model.cyclic_symmetries().keys().map(String::as_str).collect()),
    ];
    for (what, names) in kinds {
        if !names.is_empty() {
            return Err(Error::Refused(format!(
                "the model has {what} {}: the grid joins bodies by bonds alone, without contacts, ties, couplings, point masses, springs or cyclic symmetry (solve.static solves them on a mesh)",
                listed(names.into_iter())
            )));
        }
    }
    Ok(())
}

/// What a static step on a mesh starts from or refuses, and the grid would solve past in
/// silence: the model's initial fields where they act in `step`
/// ([`fieldcraft_model::initial::acts_in`]), which are values at the nodes of a mesh, and a
/// load or boundary condition of `step` that follows an amplitude, which a step with no time
/// has nothing to evaluate at (the model's check refuses it for a meshed solve).
fn refuse_fields_and_amplitudes(model: &Model, step: &Step) -> Result<()> {
    let fields = model.initial_fields();
    if !fields.is_empty() && fieldcraft_model::initial::acts_in(&step.procedure) {
        return Err(Error::Refused(format!(
            "{} {}: initial stresses and temperatures are given at the nodes of a mesh, and the grid has none (solve.static takes them on a mesh; model.initial_field.delete removes one)",
            if fields.len() == 1 { "initial field" } else { "initial fields" },
            listed(fields.keys().map(String::as_str))
        )));
    }
    let loads = step.loads.iter().filter_map(|load| model.load_amplitude(load).map(|amplitude| ("load", load, amplitude)));
    let held = step
        .boundary_conditions
        .iter()
        .filter_map(|bc| model.boundary_condition_amplitude(bc).map(|amplitude| ("boundary condition", bc, amplitude)));
    let mut follow = loads.chain(held);
    if let Some((what, name, amplitude)) = follow.next() {
        let more = match follow.count() {
            0 => String::new(),
            more => format!(" (and {more} more in this step)"),
        };
        return Err(Error::Model(fieldcraft_model::Error::Invalid(format!(
            "{what} `{}` follows amplitude `{}`{more}, but a static step has no time to evaluate it at: leave the amplitude out here",
            short(name),
            short(amplitude)
        ))));
    }
    Ok(())
}

/// Whether set `set` names `body` as a whole.
fn names_body(model: &Model, set: &str, body: &str) -> bool {
    model.set(set).is_some_and(|set| set.geometry.iter().any(|g| g.body == body && g.entity == Entity::Body))
}

/// Whether a section is assigned to `body`: one on a set that names the body as a whole.
pub fn sectioned(model: &Model, body: &str) -> bool {
    model.sections().values().any(|section| names_body(model, &section.set, body))
}

/// The isotropic material of the body's solid section, and the material's name.
pub fn material<'a>(model: &'a Model, body: &str, warnings: &mut Vec<String>) -> Result<(GridMaterial, &'a str)> {
    let sections: Vec<(&String, &fieldcraft_model::Section)> =
        model.sections().iter().filter(|(_, section)| names_body(model, &section.set, body)).collect();
    let (name, section) = match sections.as_slice() {
        [one] => *one,
        [] => {
            return Err(Error::Params(format!(
                "no section is assigned to body `{}`: give it one on a set that names the body (model.set.create {{\"geometry\": [{{\"body\": …}}]}}, then model.section.create)",
                short(body)
            )));
        }
        many => {
            return Err(Error::Params(format!(
                "body `{}` has the sections {}: one section gives the body its material",
                short(body),
                listed(many.iter().map(|(n, _)| n.as_str()))
            )));
        }
    };
    if section.kind != (SectionKind::Solid {}) {
        return Err(Error::Refused(format!(
            "section `{}` of body `{}` is a {} section: the grid solves solids",
            short(name),
            short(body),
            section.kind.name()
        )));
    }
    let found = model.material(&section.material).ok_or_else(|| Error::Params(format!("section `{}` names no material", short(name))))?;
    let (young, poisson) = match found.elastic {
        Some(Elastic::Isotropic { young, poisson }) => (young, poisson),
        Some(Elastic::EngineeringConstants { .. }) => {
            return Err(Error::Refused(format!("material `{}` is orthotropic: the grid solves isotropic elasticity only", short(&section.material))));
        }
        None => return Err(Error::Params(format!("material `{}` has no elastic constants", short(&section.material)))),
    };
    if found.plastic.is_some() || found.hyperelastic.is_some() || found.temperature_dependent.is_some() {
        warnings.push(format!("material `{}`: a linear solve uses its elastic constants alone", short(&section.material)));
    }
    Ok((GridMaterial { young, poisson, density: found.density.unwrap_or(0.0) }, section.material.as_str()))
}

/// Whether a set lists geometry alone: no nodes, elements, element faces or edges of a mesh.
fn of_geometry(set: &Set) -> bool {
    set.nodes.is_empty() && set.elements.is_empty() && set.faces.is_empty() && set.edges.is_empty()
}

/// A face of the body: its name as a set names it, the outward normal of a plane face and the
/// surface of a round one.
pub struct Face {
    /// The name a set's `GeometryRef::face` gives the face.
    pub name: String,
    /// The outward unit normal of a plane face, which a frictionless support holds it along;
    /// `None` for a curved face.
    pub plane_normal: Option<[f64; 3]>,
    /// The cylinder, sphere, cone or torus a round face lies on, in the frame and unit of the
    /// body's surface; `None` for any other face. A sliding bond's faces slide across it.
    pub curved: Option<Curved>,
}

/// One body as the solver takes it: its surface, and what its faces are called and lie on.
pub struct Part {
    name: String,
    surface: BoundarySurface,
    /// The area of every face, by tag, and the sum of its triangles' area vectors (normal
    /// times area), which a pressure's resultant is along.
    areas: BTreeMap<u32, (f64, [f64; 3])>,
    /// The faces, by tag.
    faces: Vec<Face>,
    /// Every face as a set names it, by tag; `None` for a name no set can hold.
    named: Vec<Option<GeometryRef>>,
}

impl Part {
    /// Body `name` with its triangulated surface and its faces, in the order of the surface's
    /// face tags.
    pub fn new(name: impl Into<String>, surface: BoundarySurface, faces: Vec<Face>) -> Part {
        let name = name.into();
        Part {
            areas: face_areas(&surface),
            named: faces.iter().map(|face| GeometryRef::face(name.as_str(), face.name.as_str()).ok()).collect(),
            name,
            surface,
            faces,
        }
    }

    /// The body's name.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The body's surface as the solver takes it.
    pub fn surface(&self) -> &BoundarySurface {
        &self.surface
    }

    /// The name of the face with this tag.
    pub fn face_name(&self, tag: u32) -> String {
        self.faces.get(tag as usize).map(|f| f.name.clone()).unwrap_or_else(|| format!("face {tag}"))
    }

    fn area(&self, face: u32) -> (f64, [f64; 3]) {
        self.areas.get(&face).copied().unwrap_or((0.0, [0.0; 3]))
    }

    /// The faces `faces` selects that lie on a round surface, with that surface, as the solver
    /// takes them ([`fieldcraft_fcm::Part::curved`]). A face the triangulation has none of is
    /// left out: the solver knows no such face.
    fn curved(&self, faces: impl Fn(u32) -> bool) -> Vec<(u32, Curved)> {
        (0u32..)
            .zip(&self.faces)
            .filter(|(tag, _)| faces(*tag) && self.areas.contains_key(tag))
            .filter_map(|(tag, face)| Some((tag, face.curved?)))
            .collect()
    }

    /// The axis a plane face is normal to, if it is one.
    fn normal_axis(&self, face: u32) -> Option<usize> {
        match self.faces.get(face as usize).and_then(|f| f.plane_normal) {
            Some(normal) => Symmetry::from_normal(normal)?.axis(),
            None => None,
        }
    }

    /// The faces (their tags) of this body that `g`, its face `face`, names, for `what`.
    fn tags(&self, g: &GeometryRef, face: &str, what: &str) -> Result<Vec<u32>> {
        let mut out = Vec::new();
        for (index, named) in self.named.iter().enumerate() {
            if named.as_ref().is_some_and(|tag| g.selects(tag)) {
                out.push(u32::try_from(index).map_err(|_| Error::Params("the body has too many faces".into()))?);
            }
        }
        if out.is_empty() {
            return Err(Error::Params(format!("{what}: body `{}` has no face `{}`", short(self.name()), short(face))));
        }
        Ok(out)
    }
}

/// The faces (their tags) of each part that set `set` names, for `what` ("boundary condition
/// `Clamp`"), in the order of the parts; none for a part it names no face of. The set is to
/// name whole faces of the bodies solved, at least one, and nothing else.
fn faces_of(model: &Model, parts: &[&Part], set: &str, what: &str) -> Result<Vec<Vec<u32>>> {
    let definition = model.set(set).ok_or_else(|| Error::Params(format!("{what}: no set `{}`", short(set))))?;
    if !of_geometry(definition) {
        return Err(Error::Refused(format!(
            "{what}: set `{}` lists nodes, elements or element faces of a mesh; the grid has none and takes whole faces of the body (a set of geometry faces)",
            short(set)
        )));
    }
    let mut out = vec![Vec::new(); parts.len()];
    for g in &definition.geometry {
        let Some((at, part)) = parts.iter().enumerate().find(|(_, part)| part.name() == g.body) else {
            return Err(not_solved(what, set, &g.body, parts));
        };
        let Entity::Face(face) = &g.entity else {
            return Err(Error::Refused(format!(
                "{what}: set `{}` names {}; the grid supports and loads whole faces only",
                short(set),
                short(&g.to_string())
            )));
        };
        let tags = part.tags(g, face, what)?;
        if let Some(faces) = out.get_mut(at) {
            faces.extend(tags);
        }
    }
    for faces in &mut out {
        faces.sort_unstable();
        faces.dedup();
    }
    if out.iter().all(Vec::is_empty) {
        return Err(Error::Refused(format!("{what}: set `{}` names no geometry face", short(set))));
    }
    Ok(out)
}

/// The refusal of set `set`, for `what`, that names `body`, which is none of `parts`.
fn not_solved(what: &str, set: &str, body: &str, parts: &[&Part]) -> Error {
    Error::Refused(format!(
        "{what}: set `{}` names body `{}`, which is not solved with {}",
        short(set),
        short(body),
        listed(parts.iter().map(|part| part.name()))
    ))
}

/// The set a boundary condition or a force acts on; a reference point is refused.
fn target_set<'a>(target: &'a Target, what: &str) -> Result<&'a str> {
    match target {
        Target::Set(set) => Ok(set),
        Target::ReferencePoint(point) => {
            Err(Error::Refused(format!("{what} acts on reference point `{}`; the grid has no reference points", short(point))))
        }
    }
}

/// A face's prescribed components: the value of each that is prescribed, and the boundary
/// condition that prescribes it.
type Held<'a> = [Option<(f64, &'a str)>; 3];

/// The step's boundary conditions as supports of faces, one per face, for each part in order.
/// One body is to be held by some; of several, a body that only bonds hold has none, and the
/// solver refuses a body that nothing holds.
fn supports(model: &Model, parts: &[&Part], step: &Step, warnings: &mut Vec<String>) -> Result<Vec<Vec<Support>>> {
    let mut held: BTreeMap<(usize, u32), Held> = BTreeMap::new();
    for name in &step.boundary_conditions {
        let what = format!("boundary condition `{}`", short(name));
        let bc = model
            .boundary_condition(name)
            .ok_or_else(|| Error::Params(format!("step `{}` names {what}, which the model does not have", short(&step.name))))?;
        // The components the condition holds on every face, or `None` where each face says.
        let components: Option<Vec<(usize, f64)>> = match bc {
            BoundaryCondition::Fixed { .. } => Some(vec![(0, 0.0), (1, 0.0), (2, 0.0)]),
            BoundaryCondition::Displacement { values, .. } => {
                if values.iter().skip(3).any(Option::is_some) {
                    warnings.push(format!("{what}: its rotations are left out (a solid has none)"));
                }
                let translations: Vec<(usize, f64)> = values.iter().take(3).enumerate().filter_map(|(k, v)| v.map(|v| (k, v))).collect();
                if translations.is_empty() {
                    return Err(Error::Refused(format!("{what} prescribes rotations only; a solid has none")));
                }
                Some(translations)
            }
            BoundaryCondition::Symmetry { plane, .. } => match plane.axis() {
                Some(axis) => Some(vec![(axis, 0.0)]),
                None => {
                    return Err(Error::Refused(format!(
                        "{what} is a symmetry plane inclined to the axes; the grid holds displacement components along X, Y and Z only"
                    )));
                }
            },
            BoundaryCondition::Frictionless { .. } => None,
            _ => {
                return Err(Error::Refused(format!(
                    "{what} is not one the grid takes: it holds whole faces fixed, by displacement components, by symmetry about a global plane or without friction"
                )));
            }
        };
        let on = faces_of(model, parts, target_set(bc.target(), &what)?, &what)?;
        for (index, face) in on.iter().enumerate().flat_map(|(index, faces)| faces.iter().map(move |face| (index, *face))) {
            let Some(part) = parts.get(index) else { continue };
            let on_face = match &components {
                Some(all) => all.clone(),
                None => match part.normal_axis(face) {
                    Some(axis) => vec![(axis, 0.0)],
                    None => {
                        return Err(Error::Refused(format!(
                            "{what} on face `{}`, which is no plane normal to X, Y or Z; the grid holds displacement components along the axes only",
                            short(&part.face_name(face))
                        )));
                    }
                },
            };
            let entry = held.entry((index, face)).or_default();
            for (k, v) in on_face {
                let Some(component) = entry.get_mut(k) else { continue };
                match *component {
                    Some((value, by)) if value != v => {
                        return Err(Error::Params(format!(
                            "boundary conditions `{}` and `{}` prescribe different values for displacement component {} of face `{}`",
                            short(by),
                            short(name),
                            k + 1,
                            short(&part.face_name(face))
                        )));
                    }
                    _ => *component = Some((v, name.as_str())),
                }
            }
        }
    }
    if let [part] = parts
        && held.is_empty()
    {
        return Err(Error::Params(format!(
            "step `{}` holds body `{}` nowhere: none of its boundary conditions supports a face of the body",
            short(&step.name),
            short(part.name())
        )));
    }
    let mut out: Vec<Vec<Support>> = parts.iter().map(|_| Vec::new()).collect();
    for ((index, face), held) in held {
        if let Some(supports) = out.get_mut(index) {
            supports.push(Support { face, fixed: held.map(|c| c.is_some()), value: held.map(|c| c.map_or(0.0, |(value, _)| value)) });
        }
    }
    Ok(out)
}

/// The area of every face of the surface, by tag, and the sum of its triangles' area vectors.
fn face_areas(surface: &BoundarySurface) -> BTreeMap<u32, (f64, [f64; 3])> {
    let mut out: BTreeMap<u32, (f64, [f64; 3])> = BTreeMap::new();
    let points = surface.points();
    let corner = |i: u32| points.get(i as usize).copied();
    for (t, tag) in surface.triangles().iter().zip(surface.tri_face()) {
        let (Some(a), Some(b), Some(c)) = (corner(t[0]), corner(t[1]), corner(t[2])) else { continue };
        let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
        let n = [0.5 * (u[1] * v[2] - u[2] * v[1]), 0.5 * (u[2] * v[0] - u[0] * v[2]), 0.5 * (u[0] * v[1] - u[1] * v[0])];
        let entry = out.entry(*tag).or_insert((0.0, [0.0; 3]));
        entry.0 += frame::norm(n);
        entry.1 = [entry.1[0] + n[0], entry.1[1] + n[1], entry.1[2] + n[2]];
    }
    out
}

/// The step's loads as the solver's, for each body in order: one per loaded face, and one for
/// gravity; a gravity on a set of bodies none of which is solved is said in `warnings`.
fn loads(model: &Model, bodies: &[Body], step: &Step, warnings: &mut Vec<String>) -> Result<Vec<Vec<GridLoad>>> {
    let parts: Vec<&Part> = bodies.iter().map(|body| body.part).collect();
    let parts = parts.as_slice();
    let mut out: Vec<Vec<GridLoad>> = parts.iter().map(|_| Vec::new()).collect();
    for name in &step.loads {
        let what = format!("load `{}`", short(name));
        let load =
            model.load(name).ok_or_else(|| Error::Params(format!("step `{}` names {what}, which the model does not have", short(&step.name))))?;
        match load {
            Load::Force { target, vector, distribution } => {
                if *distribution != Distribution::Total {
                    return Err(Error::Refused(format!("{what} is a force at every node of a mesh; the grid takes a force as a total over faces")));
                }
                // The total, spread evenly over the area of all the set's faces together, on
                // every body they are of.
                let on = faces_of(model, parts, target_set(target, &what)?, &what)?;
                let area = |index: usize, face: u32| parts.get(index).map_or(0.0, |part| part.area(face).0);
                let total: f64 = on.iter().enumerate().flat_map(|(index, faces)| faces.iter().map(move |face| area(index, *face))).sum();
                if !(total > 0.0) {
                    return Err(Error::Params(format!("{what}: its faces have no area")));
                }
                for ((index, faces), loads) in on.iter().enumerate().zip(&mut out) {
                    for face in faces {
                        let share = area(index, *face) / total;
                        loads.push(GridLoad::Force { face: *face, force: vector.map(|c| c * share) });
                    }
                }
            }
            Load::Traction { set, vector } => {
                for (faces, loads) in faces_of(model, parts, set, &what)?.into_iter().zip(&mut out) {
                    loads.extend(faces.into_iter().map(|face| GridLoad::Traction { face, traction: *vector }));
                }
            }
            Load::Pressure { set, magnitude } => {
                for (faces, loads) in faces_of(model, parts, set, &what)?.into_iter().zip(&mut out) {
                    loads.extend(faces.into_iter().map(|face| GridLoad::Pressure { face, pressure: *magnitude }));
                }
            }
            Load::Gravity { acceleration, set } => {
                let named = match set {
                    Some(set) => {
                        let definition = model.set(set).ok_or_else(|| Error::Params(format!("{what}: no set `{}`", short(set))))?;
                        if !of_geometry(definition) || definition.geometry.iter().any(|g| g.entity != Entity::Body) {
                            return Err(Error::Refused(format!(
                                "{what}: set `{}` is not a set of whole bodies; on the grid gravity acts on the whole body",
                                short(set)
                            )));
                        }
                        let named: Vec<&str> = definition.geometry.iter().map(|g| g.body.as_str()).collect();
                        // As a set of supports or loads: bodies solved, and nothing else; a set
                        // of other bodies only loads none of these.
                        let solved = |name: &&str| parts.iter().any(|part| part.name() == *name);
                        match (named.iter().find(|name| solved(name)), named.iter().find(|name| !solved(name))) {
                            (Some(_), Some(away)) => return Err(not_solved(&what, set, away, parts)),
                            (None, _) => warnings.push(format!(
                                "{what} acts on set `{}`, whose bodies are not solved here, and loads none of the bodies solved",
                                short(set)
                            )),
                            (Some(_), None) => {}
                        }
                        Some(named)
                    }
                    None => None,
                };
                for (body, loads) in bodies.iter().zip(&mut out) {
                    // Gravity of other bodies does not load this one.
                    if named.as_ref().is_some_and(|named| !named.contains(&body.part.name())) {
                        continue;
                    }
                    if !(body.material.density > 0.0) {
                        return Err(Error::Params(format!("{what} needs the density of material `{}`", short(body.material_name))));
                    }
                    loads.push(GridLoad::Gravity { acceleration: *acceleration });
                }
            }
            other => {
                return Err(Error::Refused(format!(
                    "{what} is a {} load; the grid takes forces, tractions and pressures on whole faces, and gravity",
                    other.kind().replace('_', " ")
                )));
            }
        }
    }
    Ok(out)
}

/// What a load pushes the body with in all; gravity's by the `volume` the solver integrated.
fn resultant(load: &GridLoad, part: &Part, density: f64, volume: f64) -> [f64; 3] {
    match load {
        GridLoad::Force { force, .. } => *force,
        GridLoad::Traction { face, traction } => traction.map(|c| c * part.area(*face).0),
        // Pushing into the part: against the outward normal.
        GridLoad::Pressure { face, pressure } => part.area(*face).1.map(|c| -pressure * c),
        GridLoad::Gravity { acceleration } => acceleration.map(|a| a * density * volume),
    }
}

/// The chordal tolerance when none is given, for cells of `finest` at their smallest: facets
/// of a curved face [`FACETS_A_CELL`] to the cell's edge at the radius R those cells resolve,
/// which is the cell over the turning the solver divides for (`turn`, the cell's size over
/// the radius: [`Options::turn_limit`]). A chord of length c on a radius R is c² / 8R from the
/// arc, to first order, so the tolerance is `finest · turn / (8 · FACETS_A_CELL²)`, kept
/// between the two parts of the diagonal a body is triangulated at.
fn default_tolerance(finest: f64, turn: f64, diagonal: f64) -> f64 {
    (finest * turn / (8.0 * FACETS_A_CELL * FACETS_A_CELL)).clamp(MIN_RELATIVE_TOLERANCE * diagonal, MAX_RELATIVE_TOLERANCE * diagonal)
}

/// The chordal tolerance a body of bounding-box `diagonal` is triangulated at when none is
/// given, for the cells `options` asks for. Refused for a diagonal that is not a positive number.
pub fn tolerance(options: &Options, diagonal: f64) -> Result<f64> {
    if !(diagonal > 0.0 && diagonal.is_finite()) {
        return Err(Error::Params(format!("a body whose bounding-box diagonal is {diagonal} has no size")));
    }
    // The smallest cells the options allow: halved once for every level.
    let finest = options.cell_size / (1u64 << options.finest()) as f64;
    Ok(default_tolerance(finest, options.turn_limit(), diagonal))
}

/// The tolerance of a bond that gives none, between two bodies triangulated within the
/// chordal tolerances `first` and `second`: each triangulation lies within its own of the
/// surface, so where faces of the two lie on each other their triangulations are apart by no
/// more than the sum of the two, which twice the larger bounds.
pub fn bond_tolerance(first: f64, second: f64) -> f64 {
    2.0 * first.max(second)
}

/// The faces of two bodies that touch.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Pair {
    /// The faces of the first body that touch the second, by the tags of their triangles.
    pub first: BTreeSet<u32>,
    /// The faces of the second body that touch the first.
    pub second: BTreeSet<u32>,
    /// Every face of the first with a face of the second it touches, and the area of the first
    /// that the second covers, in the order of the faces.
    pub faces: Vec<(u32, u32, f64)>,
    /// The sum of those areas.
    pub area: f64,
}

/// The bodies of `surfaces` that touch, each pair of a body and a later one (their indices)
/// with its faces that do: what [`fieldcraft_fcm::touching`] finds with these tolerances,
/// within its limits, by pair of bodies.
pub fn touching_pairs(
    surfaces: &[&BoundarySurface],
    tolerance: impl Fn(usize, usize) -> f64,
    chordal: impl Fn(usize) -> f64,
) -> Result<BTreeMap<(usize, usize), Pair>> {
    touching_pairs_shared(surfaces, tolerance, chordal, &mut fieldcraft_fcm::TouchBudget::default())
}

/// [`touching_pairs`] spending `budget` ([`fieldcraft_fcm::touching_shared`]), so searches of
/// one command body pair by body pair share the limits of one search.
pub fn touching_pairs_shared(
    surfaces: &[&BoundarySurface],
    tolerance: impl Fn(usize, usize) -> f64,
    chordal: impl Fn(usize) -> f64,
    budget: &mut fieldcraft_fcm::TouchBudget,
) -> Result<BTreeMap<(usize, usize), Pair>> {
    let mut pairs: BTreeMap<(usize, usize), Pair> = BTreeMap::new();
    for touch in fieldcraft_fcm::touching_shared(surfaces, tolerance, chordal, budget)? {
        let pair = pairs.entry((touch.first.0, touch.second.0)).or_default();
        pair.first.insert(touch.first.1);
        pair.second.insert(touch.second.1);
        pair.faces.push((touch.first.1, touch.second.1, touch.area));
        pair.area += touch.area;
    }
    Ok(pairs)
}

/// Body `body`'s triangulation as the solver takes it: corners that `weld_distance` apart or
/// closer are one, and every triangle has the tag of its face (`tri_face`).
pub fn surface(body: &str, positions: &[[f64; 3]], triangles: &[[u32; 3]], tri_face: &[u32], weld_distance: f64) -> Result<BoundarySurface> {
    let options = SurfaceOptions { weld_distance, ..SurfaceOptions::default() };
    BoundarySurface::new(positions, triangles, tri_face, &options).map_err(|source| Error::Surface { body: body.to_string(), source })
}

/// The largest of a value over the points the result is sampled at, with where it is.
#[derive(Clone, Copy, Debug)]
pub struct Peak {
    /// The largest value.
    pub value: f64,
    /// The sampled point it is at.
    pub at: [f64; 3],
    /// The body the point is on (its place among [`Problem::bodies`]).
    pub body: usize,
    /// The tag of the face of that body the point is on.
    pub face: u32,
}

/// The largest von Mises stress and displacement over the points the result is sampled at,
/// each on its face of `point_faces` ([`Sampled::point_faces`]), which is the body and the tag
/// its place in `faces` gives, and the points that are in no cell that holds material.
fn peaks(sampled: &Sampled<Read>, point_faces: &[Option<u32>], faces: &[(usize, u32)]) -> (Option<Peak>, Option<Peak>, usize) {
    let (mut stress, mut travel, mut outside) = (None::<Peak>, None::<Peak>, 0usize);
    for ((at, face), read) in sampled.points.iter().zip(point_faces).zip(&sampled.values) {
        let Some(&(body, face)) = face.and_then(|face| faces.get(face as usize)) else { continue };
        let Some((u, s)) = *read else {
            outside += 1;
            continue;
        };
        let (von_mises, moved) = (fieldcraft_fem::von_mises(&s), frame::norm(u));
        if stress.is_none_or(|p| von_mises > p.value) {
            stress = Some(Peak { value: von_mises, at: *at, body, face });
        }
        if travel.is_none_or(|p| moved > p.value) {
            travel = Some(Peak { value: moved, at: *at, body, face });
        }
    }
    (stress, travel, outside)
}

/// What the solver did other than what was asked ([`Stats`]), as a warning for each that
/// happened and costs something (a Nitsche parameter that stopped short of settling does not).
pub fn fallbacks(stats: &Stats, asked: &Options, warnings: &mut Vec<String>) {
    if stats.fictitious > asked.fictitious {
        warnings.push(format!(
            "the system was singular to working precision, and was solved with the stiffness of the cells' empty volume raised from {:e} to {:e} of the material's (a nearly incompressible material): the stress of cells that hold little material is less accurate for it",
            asked.fictitious, stats.fictitious
        ));
    }
    if stats.joined {
        warnings.push("with its narrow gaps open the body has a piece of material that nothing holds: it was solved with them joined wherever a cell reaches across one".into());
    }
    if stats.dropped_gap_levels > 0 {
        warnings.push(format!(
            "{} of the {} levels where gaps end were given up: with them the step passed a limit",
            stats.dropped_gap_levels, asked.gaps
        ));
    }
    if stats.left_out {
        warnings.push(format!(
            "a round of refinement was left out, too large or not to be solved: the result is that of {} of the {} rounds",
            stats.rounds, asked.adapt
        ));
    }
    if stats.refactored {
        warnings.push("the iteration used up its steps before it settled, and the system was factored after all".into());
    }
    if stats.turning_cells > 0 {
        warnings.push(format!(
            "{} cells hold surface that is curved more tightly than they resolve: the stress there is not resolved (more levels of `refine`, or smaller cells)",
            stats.turning_cells
        ));
    }
    if stats.holding > 0 {
        warnings.push(format!(
            "where a narrow gap ends, {} cells still hold its two sides together over more than {} widths of the gap (more `gap_levels`, or smaller cells)",
            stats.holding,
            2.0 * Options::GAP
        ));
    }
    if stats.unmeasured_cells > 0 {
        warnings.push(format!(
            "in {} cells the width of a gap could not be measured within the work allowed: a gap there may be closed at its end",
            stats.unmeasured_cells
        ));
    }
    if stats.unplaced_pieces > 0 {
        warnings.push(format!(
            "{} pieces of surface bound material too thin to be told from none and were put with the largest piece of their cell: the two sides of a gap may be joined there",
            stats.unplaced_pieces
        ));
    }
    if stats.depth_limited_cells > 0 {
        warnings.push(format!(
            "{} cut cells were integrated by an octree that stopped at its depth where the surface is curved: their stiffness is approximate",
            stats.depth_limited_cells
        ));
    }
    if stats.bounded_parameters > 0 {
        warnings.push(format!(
            "{} Nitsche parameters are twice a bound of their eigenvalue and can be well above what is needed: the supports are less accurate in those cells",
            stats.bounded_parameters
        ));
    }
}

/// The sum of `terms`.
fn sum(terms: &[[f64; 3]]) -> [f64; 3] {
    terms.iter().fold([0.0; 3], |sum, t| [sum[0] + t[0], sum[1] + t[1], sum[2] + t[2]])
}

/// One body of a problem: its part, its material and the settings it is solved with.
pub struct Body<'a> {
    /// The body.
    pub part: &'a Part,
    /// The body's material and its name in the model ([`material`]).
    pub material: &'a GridMaterial,
    pub material_name: &'a str,
    /// The grid, the basis and the solver ([`tolerance`] is the surface's for them).
    pub options: &'a Options,
    /// The chordal tolerance the body's surface was triangulated within: a bond of the body that
    /// gives no tolerance of its own takes [`bond_tolerance`] of the two bodies'.
    pub tolerance: f64,
}

/// What `solve` solves: the model's step, the bodies and the settings.
pub struct Problem<'a> {
    /// The model whose step, sets, boundary conditions, loads and bonds are solved.
    pub model: &'a Model,
    /// The step ([`step`]).
    pub step: &'a Step,
    /// The bodies, 1 to [`MAX_PARTS`], each once; the model's bonds hold them to each other.
    pub bodies: &'a [Body<'a>],
    /// Whether several bodies that no bond of the model joins, none to another, are bonded
    /// where their faces are found to touch ([`fieldcraft_fcm::touching`], on the surfaces as
    /// they are given, each pair within [`bond_tolerance`] of the two bodies'): one bonded bond
    /// for each pair of bodies that touch, said in the warnings and marked in
    /// [`Solved::joints`]. With one bond of the model between two of the bodies nothing is
    /// searched for: the bonds are the model's then. `false` solves the bodies as the model
    /// has them.
    pub find_bonds: bool,
    /// The caps on unknowns and factor entries.
    pub limits: &'a Limits,
    /// The points the result is read at, at most [`MAX_AT`].
    pub at: &'a [[f64; 3]],
}

/// A point of [`Problem::at`] read: on the first body whose material holds it, or where none
/// does, on the first whose cells hold it.
#[derive(Clone, Copy, Debug)]
pub struct Point {
    /// The body (its place among [`Problem::bodies`]).
    pub body: usize,
    /// The displacement and the stress there.
    pub read: ([f64; 3], [f64; 6]),
    /// The fraction of its cell's volume in material.
    pub fraction: Option<f64>,
}

/// A bond that was solved: what it is called, what it joins and over which area.
#[derive(Clone, Debug)]
pub struct Joint {
    /// The name of a bond of the model; of one found where faces touch, the names of its two
    /// bodies ("Base to Cap").
    pub name: String,
    /// Whether the bond is none of the model's: one found where faces of two bodies touch
    /// ([`Problem::find_bonds`]).
    pub found: bool,
    /// How the two hold each other: a bond found is bonded.
    pub grip: fieldcraft_model::Grip,
    /// A body (its place among [`Problem::bodies`]) and the tags of its faces the bond names.
    pub first: (usize, Vec<u32>),
    /// The other body and its faces.
    pub second: (usize, Vec<u32>),
    /// How far apart faces of the two may be and still touch: the bond's own, or
    /// [`bond_tolerance`] of the two bodies'.
    pub tolerance: f64,
    /// The area the bond joins.
    pub area: f64,
}

/// A solved step: what the solver gave, the sampled surfaces and the points read.
pub struct Solved {
    /// What the solver gave for each body, in order: statistics, strain energy, the reaction of
    /// every supported face. Of several bodies, the entries and how the system was solved are
    /// those of the one system of them all ([`fieldcraft_fcm::Assembly::solutions`]).
    pub solutions: Vec<Solution>,
    /// The bonds solved, in the order of their names.
    pub joints: Vec<Joint>,
    /// The sum of the loads' resultants (a pressure's along its face's area vector, gravity's
    /// by the volume the cells hold), as it is.
    pub applied_total: [f64; 3],
    /// The sum of the supported faces' reactions, as it is (each face's is in
    /// [`Solution::reactions`]).
    pub reaction_total: [f64; 3],
    /// The sum of the magnitudes of the applied forces and the reactions: the scale their
    /// round-off is measured against.
    pub forces: f64,
    /// The bodies' surfaces, as one triangulation, refined until its points resolve the cells'
    /// polynomials, with the displacement and the stress at every point ([`sampled`]).
    pub sampled: Sampled<Read>,
    /// The face of every sampled point: its place in [`Solved::faces`].
    pub point_faces: Vec<Option<u32>>,
    /// The faces of all the bodies, in order: each body and the tag of its face.
    pub faces: Vec<(usize, u32)>,
    /// The largest von Mises stress and displacement over the sampled points.
    pub max_von_mises: Option<Peak>,
    pub max_displacement: Option<Peak>,
    /// Per point of [`Problem::at`]: its read ([`Point`]), where a body's cells hold it.
    pub points: Vec<Option<Point>>,
    /// The step's and the solver's warnings, in order, after those the caller gave.
    pub warnings: Vec<String>,
}

/// The solver's error with what it numbers named: it numbers the bodies in the order of
/// `parts` and the bonds in the order of `bonds`. Each body and bond the message names by its
/// number is named, however many there are; a message that names none is followed by the
/// first few of each.
fn numbered(e: fieldcraft_fcm::Error, parts: &[&Part], bonds: &[Joint]) -> fieldcraft_fcm::Error {
    let parts: Vec<String> = parts.iter().map(|part| format!("`{}`", short(part.name()))).collect();
    let bonds: Vec<String> = bonds.iter().map(Joint::called).collect();
    let note = |m: &str| {
        let named: Vec<String> = [("body", &parts), ("bond", &bonds)]
            .into_iter()
            .flat_map(|(word, names)| {
                numbers_after(m, word).into_iter().filter_map(move |i| names.get(i).map(|name| format!("{word} {i} is {name}")))
            })
            .collect();
        if !named.is_empty() {
            return named.join(", ");
        }
        let mut note = first_few(parts.iter().enumerate().map(|(i, name)| format!("body {i} is {name}")));
        if !bonds.is_empty() {
            note = format!("{note}; {}", first_few(bonds.iter().enumerate().map(|(i, name)| format!("bond {i} is {name}"))));
        }
        note
    };
    said(e, |m| format!("{m} ({})", note(&m)))
}

/// The solver's error with its message as `say` gives it; an error that carries no message of
/// the solver's own is left as it is.
fn said(e: fieldcraft_fcm::Error, say: impl FnOnce(String) -> String) -> fieldcraft_fcm::Error {
    use fieldcraft_fcm::Error as G;
    match e {
        G::Invalid(m) => G::Invalid(say(m)),
        G::Limit(m) => G::Limit(say(m)),
        G::Singular(m) => G::Singular(say(m)),
        G::Internal(m) => G::Internal(say(m)),
        other => other,
    }
}

/// The numbers that follow `word` and a space in `message` ("body 3"), in order, each once.
fn numbers_after(message: &str, word: &str) -> BTreeSet<usize> {
    let lead = format!("{word} ");
    message
        .match_indices(lead.as_str())
        .filter_map(|(at, _)| {
            let rest = message.get(at + lead.len()..)?;
            let end = rest.find(|c: char| !c.is_ascii_digit()).unwrap_or(rest.len());
            rest.get(..end)?.parse().ok()
        })
        .collect()
}

impl Joint {
    /// What a message calls the bond.
    fn called(&self) -> String {
        let name = short(&self.name);
        if self.found { format!("`{name}`, found where their faces touch") } else { format!("`{name}`") }
    }

    /// The bond as the solver takes it.
    fn bond(&self) -> fieldcraft_fcm::Bond {
        let grip = match self.grip {
            fieldcraft_model::Grip::Bonded => fieldcraft_fcm::Grip::Bonded,
            fieldcraft_model::Grip::Sliding => fieldcraft_fcm::Grip::Sliding,
        };
        fieldcraft_fcm::Bond { first: self.first.clone(), second: self.second.clone(), tolerance: self.tolerance, grip }
    }
}

/// The model's bonds to solve, in the order of their names, the area each joins not yet known:
/// each side a set of faces of one of `bodies`, the two of different bodies. A bond's tolerance
/// defaults to [`bond_tolerance`] of the chordal tolerances of the two bodies. A bond whose sets
/// name no body of `bodies` is left out, with a warning; one that names a body of `bodies` and
/// another body is refused.
fn bonds(model: &Model, bodies: &[Body], warnings: &mut Vec<String>) -> Result<Vec<Joint>> {
    let parts: Vec<&Part> = bodies.iter().map(|body| body.part).collect();
    let mut out = Vec::new();
    for (name, bond) in model.bonds() {
        let what = format!("bond `{}`", short(name));
        // A set the model does not have is refused by `faces_of`.
        let solved = |set: &str| model.set(set).is_none_or(|d| d.geometry.iter().any(|g| parts.iter().any(|part| part.name() == g.body)));
        if !solved(&bond.first) && !solved(&bond.second) {
            warnings.push(format!("{what} joins bodies that are not solved here"));
            continue;
        }
        let side = |set: &str| -> Result<(usize, Vec<u32>)> {
            let mut on = faces_of(model, &parts, set, &what)?.into_iter().enumerate().filter(|(_, faces)| !faces.is_empty());
            match (on.next(), on.next()) {
                (Some(one), None) => Ok(one),
                _ => Err(Error::Params(format!(
                    "{what}: set `{}` names faces of several bodies; each side of a bond is faces of one body",
                    short(set)
                ))),
            }
        };
        let (first, second) = (side(&bond.first)?, side(&bond.second)?);
        if first.0 == second.0 {
            let body = parts.get(first.0).map_or("", |part| part.name());
            return Err(Error::Params(format!("{what} joins body `{}` to itself", short(body))));
        }
        let tolerance = bond.tolerance.unwrap_or_else(|| pair_tolerance(bodies, first.0, second.0));
        out.push(Joint { name: name.clone(), found: false, grip: bond.grip, first, second, tolerance, area: 0.0 });
    }
    Ok(out)
}

/// The tolerance a bond of bodies `first` and `second` of `bodies` takes that gives none:
/// [`bond_tolerance`] of the chordal tolerances of the two.
fn pair_tolerance(bodies: &[Body], first: usize, second: usize) -> f64 {
    let chordal = |body: usize| bodies.get(body).map_or(0.0, |body| body.tolerance);
    bond_tolerance(chordal(first), chordal(second))
}

/// The bonds of `bodies` that the model gives none, the area each joins not yet known: one
/// bonded bond for each pair of bodies with faces that touch, of all the faces of each that
/// touch the other, in the order of their names. Faces touch as [`touching_pairs`] finds them
/// on the surfaces the bodies are solved with, within the tolerance a bond of the two takes
/// that gives none ([`bond_tolerance`]): what the search finds is what the solve joins, up to
/// what each body's solve moves its surface onto the planes of its cells. A face that stands
/// on another, the wall of a hole on the face the hole ends at, is not found with it. A
/// search the solver refuses says why faces were searched for.
fn found(bodies: &[Body]) -> Result<Vec<Joint>> {
    let parts: Vec<&Part> = bodies.iter().map(|body| body.part).collect();
    let surfaces: Vec<&BoundarySurface> = parts.iter().map(|part| part.surface()).collect();
    let chordal = |body: usize| bodies.get(body).map_or(0.0, |body| body.tolerance);
    let tolerance = |first: usize, second: usize| pair_tolerance(bodies, first, second);
    let pairs = touching_pairs(&surfaces, tolerance, chordal).map_err(|e| match e {
        Error::Grid(e) => {
            let why = "the model has no bond between the bodies solved, so their faces that touch were searched for (with bonds of its own, interaction.bond, nothing is searched)";
            Error::Grid(numbered(said(e, |m| format!("{m}: {why}")), &parts, &[]))
        }
        other => other,
    })?;
    let name = |body: usize| parts.get(body).map_or("", |part| part.name());
    let mut joints: Vec<Joint> = pairs
        .into_iter()
        .map(|((first, second), pair)| Joint {
            name: format!("{} to {}", name(first), name(second)),
            found: true,
            grip: fieldcraft_model::Grip::Bonded,
            first: (first, pair.first.into_iter().collect()),
            second: (second, pair.second.into_iter().collect()),
            tolerance: tolerance(first, second),
            area: 0.0,
        })
        .collect();
    joints.sort_by(|a, b| a.name.cmp(&b.name));
    Ok(joints)
}

/// The surfaces of `parts` as one triangulation, none sharing a point with another: its
/// points, its triangles and the face of each, a face numbered by its place among the faces of
/// all the bodies, and those faces as each body and tag. A body's faces are its named ones and
/// the tags its triangles carry, in the order of the tags: a tag far past the others numbers no
/// face between.
struct Joined {
    points: Vec<[f64; 3]>,
    triangles: Vec<[u32; 3]>,
    tri_face: Vec<u32>,
    faces: Vec<(usize, u32)>,
}

fn joined(parts: &[&Part]) -> Result<Joined> {
    let too_many = || Error::Params("the surfaces of the bodies have too many points or faces".into());
    let mut out = Joined { points: Vec::new(), triangles: Vec::new(), tri_face: Vec::new(), faces: Vec::new() };
    for (body, part) in parts.iter().enumerate() {
        let surface = part.surface();
        let offset = u32::try_from(out.points.len()).map_err(|_| too_many())?;
        // Every point's number fits once the last does.
        u32::try_from(out.points.len() + surface.points().len()).map_err(|_| too_many())?;
        let named = u32::try_from(part.faces.len()).map_err(|_| too_many())?;
        let tags: BTreeSet<u32> = (0..named).chain(surface.tri_face().iter().copied()).collect();
        let mut number = BTreeMap::new();
        for tag in tags {
            number.insert(tag, u32::try_from(out.faces.len()).map_err(|_| too_many())?);
            out.faces.push((body, tag));
        }
        for tag in surface.tri_face() {
            out.tri_face.push(number.get(tag).copied().ok_or_else(too_many)?);
        }
        out.points.extend_from_slice(surface.points());
        out.triangles.extend(surface.triangles().iter().map(|t| t.map(|i| i.saturating_add(offset))));
    }
    Ok(out)
}

/// Solves `problem`; `warnings` are what the caller said already (the materials'). The caller
/// sets the thread pool (`fieldcraft_parallel::with_threads`); the result does not depend on it.
pub fn solve(problem: &Problem, mut warnings: Vec<String>) -> Result<Solved> {
    if problem.at.len() > MAX_AT {
        return Err(Error::Params(format!("{} points to read the result at: at most {MAX_AT}", problem.at.len())));
    }
    let (model, step, bodies) = (problem.model, problem.step, problem.bodies);
    if bodies.is_empty() || bodies.len() > MAX_PARTS {
        return Err(Error::Params(format!("{} bodies to solve: 1 to {MAX_PARTS}", bodies.len())));
    }
    let parts: Vec<&Part> = bodies.iter().map(|body| body.part).collect();
    // Sets name bodies by name: a second body of one name would be given nothing.
    for (index, part) in parts.iter().enumerate() {
        if parts.iter().take(index).any(|other| other.name() == part.name()) {
            return Err(Error::Params(format!("body `{}` is given twice: each body is solved once", short(part.name()))));
        }
    }
    let supports = supports(model, &parts, step, &mut warnings)?;
    let loads = loads(model, bodies, step, &mut warnings)?;
    if loads.iter().all(Vec::is_empty) && supports.iter().flatten().all(|support| support.value == [0.0; 3]) {
        warnings.push(format!(
            "step `{}` neither loads {} nor moves a support: nothing deforms it",
            short(&step.name),
            bodies_named(parts.iter().map(|part| part.name()))
        ));
    }
    let mut joints = bonds(model, bodies, &mut warnings)?;
    let several = bodies.len() > 1;
    // With no bond of the model between any two of them, several bodies are bonded where their
    // faces touch, and the warnings say which were and which were not. The warnings are lost
    // with a refusal of the solve, which says itself whether bonds were found.
    let mut why: Option<&str> = None;
    if several && joints.is_empty() && problem.find_bonds {
        joints = found(bodies)?;
        if joints.is_empty() {
            warnings.push(
                "the model has no bond between the bodies solved, and no faces of theirs were found to touch: each body is solved on its own".into(),
            );
            why = Some("the model has no bond between these bodies, and no faces of theirs were found to touch");
        } else {
            warnings.push(format!(
                "the model has no bond between the bodies solved: they are solved bonded where their faces were found to touch ({}); interaction.bond.find with `create` makes such bonds the model's, to make one sliding or to leave out one of several: it searches again, so give it the two bodies and the tolerance of each bond in turn, and check that it finds the same faces",
                listed(joints.iter().map(|joint| joint.name.as_str()))
            ));
            let bonded: BTreeSet<usize> = joints.iter().flat_map(|joint| [joint.first.0, joint.second.0]).collect();
            if bonded.len() < parts.len() {
                let alone = parts.iter().enumerate().filter(|(body, _)| !bonded.contains(body));
                warnings.push(format!(
                    "no bond was found for {}, whose faces were not found to touch another body solved",
                    bodies_named(alone.map(|(_, part)| part.name()))
                ));
            }
            why = Some(
                "the bonds are those found where faces touch, the model having none between these bodies (interaction.bond.find with `create` makes such bonds the model's, to change, by a search of its own)",
            );
        }
    }

    let (solutions, areas) = match (bodies, supports.as_slice(), loads.as_slice()) {
        ([body], [supports], [loads]) if joints.is_empty() => {
            (vec![fieldcraft_fcm::solve(body.part.surface(), body.material, supports, loads, body.options, problem.limits)?], Vec::new())
        }
        _ => {
            // The round faces of a sliding bond slide across the surface they lie on and not
            // across their facets: a pin held across every facet of its hole could not turn in
            // it. Elsewhere the surface changes nothing, and is not given.
            let sliding: BTreeSet<(usize, u32)> = joints
                .iter()
                .filter(|joint| joint.grip == fieldcraft_model::Grip::Sliding)
                .flat_map(|joint| [&joint.first, &joint.second])
                .flat_map(|(body, faces)| faces.iter().map(move |face| (*body, *face)))
                .collect();
            let curved: Vec<Vec<(u32, Curved)>> =
                parts.iter().enumerate().map(|(index, part)| part.curved(|face| sliding.contains(&(index, face)))).collect();
            let assembled: Vec<fieldcraft_fcm::Part> = bodies
                .iter()
                .zip(supports.iter().zip(&loads))
                .zip(&curved)
                .map(|((body, (supports, loads)), curved)| fieldcraft_fcm::Part {
                    surface: body.part.surface(),
                    material: *body.material,
                    supports,
                    loads,
                    options: *body.options,
                    curved,
                })
                .collect();
            let tied: Vec<fieldcraft_fcm::Bond> = joints.iter().map(Joint::bond).collect();
            let assembly = fieldcraft_fcm::solve_assembly(&assembled, &tied, problem.limits).map_err(|e| {
                let e = numbered(e, &parts, &joints);
                match why {
                    Some(why) => said(e, |m| format!("{m}; {why}")),
                    None => e,
                }
            })?;
            (assembly.solutions, assembly.areas)
        }
    };
    let mut applied: Vec<[f64; 3]> = Vec::new();
    for ((body, loads), solution) in bodies.iter().zip(&loads).zip(&solutions) {
        applied.extend(loads.iter().map(|load| resultant(load, body.part, body.material.density, solution.stats.volume)));
    }
    let reactions: Vec<[f64; 3]> = solutions.iter().flat_map(|solution| solution.reactions.iter().map(|r| r.force)).collect();
    let forces: f64 = applied.iter().chain(&reactions).map(|force| frame::norm(*force)).filter(|size| size.is_finite()).sum();

    // The bodies' surfaces as one, each point read on the solution of its own body.
    let surfaces = joined(&parts)?;
    // The shortest side each body's points can be split to, by how far that body is from the
    // origin: a small body is not held to the rounding of a large one far away.
    let floors: Vec<f64> = parts.iter().map(|part| sampled::resolution(part.surface().points())).collect();
    let read = |x: [f64; 3], face: Option<u32>| {
        let body = face.and_then(|face| surfaces.faces.get(face as usize)).map(|(body, _)| *body);
        match (body.and_then(|b| solutions.get(b)), body.and_then(|b| bodies.get(b)), body.and_then(|b| floors.get(b))) {
            (Some(solution), Some(body), Some(floor)) => sampled::read(solution, body.options.degree, *floor, x),
            _ => (f64::INFINITY, None),
        }
    };
    let sampled = sampled::refine(&surfaces.points, &surfaces.triangles, &surfaces.tri_face, read)?;
    // A point of `at` is read on the first body whose material holds it: a cut cell of another
    // body may hold it too, where that body's polynomial is continued past its material. Where
    // no body's does (a point on a surface), it is read on the first whose cells hold it.
    let read_at = sampled::each(problem.at, |x| {
        let read = |(body, solution): (usize, &Solution)| solution.at(x).map(|read| Point { body, read, fraction: solution.material_fraction(x) });
        let first = |inside: bool| solutions.iter().enumerate().filter(|(_, s)| !inside || s.holds(x)).find_map(read);
        if several { first(true).or_else(|| first(false)) } else { first(false) }
    })?;
    if let Some(stopped) = sampled.stopped {
        let why = match stopped {
            sampled::Stopped::Points => format!("halving its sides once more would pass the {} points it keeps", sampled::MOST_POINTS),
            sampled::Stopped::Rounds => format!("its sides were halved in {} rounds, the most it runs", sampled::MOST_ROUNDS),
        };
        warnings.push(format!(
            "the result is sampled at {} points and {why}: on some sides of the {}'s triangulation its points are further apart than the cell's size over the degree, and a peak between them can be missed",
            sampled.points.len(),
            if several { "bodies" } else { "body" }
        ));
    }
    let point_faces = sampled.point_faces();
    let (stress, travel, outside) = peaks(&sampled, &point_faces, &surfaces.faces);
    if outside > 0 {
        warnings.push(format!(
            "{outside} of the {} points the result is sampled at are in no cell that holds material and have no value",
            sampled.points.len()
        ));
    }
    for (body, solution) in bodies.iter().zip(&solutions) {
        let mut said = Vec::new();
        fallbacks(&solution.stats, body.options, &mut said);
        warnings.extend(said.into_iter().map(|w| if several { format!("body `{}`: {w}", short(body.part.name())) } else { w }));
    }
    for (joint, area) in joints.iter_mut().zip(&areas) {
        joint.area = *area;
    }
    Ok(Solved {
        joints,
        solutions,
        applied_total: sum(&applied),
        reaction_total: sum(&reactions),
        forces,
        sampled,
        point_faces,
        faces: surfaces.faces,
        max_von_mises: stress,
        max_displacement: travel,
        points: read_at,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sector would be solved as the whole part: the grid has no cuts to tie.
    #[test]
    fn a_sector_of_a_cyclic_part_is_refused() {
        let mut m = Model::default();
        for (set, node) in [("low", 1), ("high", 2)] {
            m.add_set(set, fieldcraft_model::Set { nodes: vec![node], ..Default::default() }).unwrap();
        }
        m.add_step(Step::new("Load", Procedure::Static {}), None).unwrap();
        assert!(step(&m, None).is_ok());
        let sector = fieldcraft_model::CyclicSymmetry {
            axis_origin: [0.0; 3],
            axis_direction: [0.0, 0.0, 1.0],
            sectors: 6,
            low: "low".into(),
            high: "high".into(),
            tolerance: None,
        };
        m.add_cyclic_symmetry("cyc", sector).unwrap();
        let e = step(&m, None).unwrap_err().to_string();
        assert!(e.contains("cyclic symmetry") && e.contains("`cyc`"), "{e}");
    }

    /// The numbers after a word are read, each once.
    #[test]
    fn numbers_after_a_word_are_read() {
        assert_eq!(numbers_after("body 12 and body 3, bond 4; body 12.", "body"), BTreeSet::from([3, 12]));
        assert!(numbers_after("bodies 3 and body x", "body").is_empty());
    }

    /// A solver's error names each body it numbers, past the first few too.
    #[test]
    fn a_solver_error_names_the_bodies_it_numbers() {
        let points: Vec<[f64; 3]> = (0..8).map(|i| [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]).collect();
        let triangles =
            [[0, 2, 3], [0, 3, 1], [4, 5, 7], [4, 7, 6], [0, 1, 5], [0, 5, 4], [2, 6, 7], [2, 7, 3], [0, 4, 6], [0, 6, 2], [1, 3, 7], [1, 7, 5]];
        let parts: Vec<Part> =
            (0..10).map(|i| Part::new(format!("B{i}"), surface("B", &points, &triangles, &[0; 12], 1e-9).unwrap(), Vec::new())).collect();
        let parts: Vec<&Part> = parts.iter().collect();
        let bond = |name: &str, found: bool| Joint {
            name: name.into(),
            found,
            grip: fieldcraft_model::Grip::Bonded,
            first: (0, vec![0]),
            second: (1, vec![0]),
            tolerance: 1.0,
            area: 0.0,
        };
        let glue = [bond("Glue", false)];
        let e = numbered(fieldcraft_fcm::Error::Invalid("nothing holds body 9".into()), &parts, &glue).to_string();
        assert!(e.ends_with("(body 9 is `B9`)"), "{e}");
        // A message that numbers nothing is followed by the first few of each.
        let e = numbered(fieldcraft_fcm::Error::Limit("too large".into()), &parts, &glue).to_string();
        assert!(e.contains("(body 0 is `B0`, ") && e.contains("; bond 0 is `Glue`)"), "{e}");
        // A bond found is said to be one.
        let e = numbered(fieldcraft_fcm::Error::Invalid("bond 0 joins nothing".into()), &parts, &[bond("B0 to B1", true)]).to_string();
        assert!(e.ends_with("(bond 0 is `B0 to B1`, found where their faces touch)"), "{e}");
    }
}
