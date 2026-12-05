//! FieldCraft's grid step: one body of a model, given as its tagged surface, solved by the finite
//! cell solver ([`fieldcraft_fcm`]) under the model's one static step, and sampled on that
//! surface. What `solve.static.grid` and SolidCraft's stress check both run, with no session.
//!
//! The model supplies the step's boundary conditions and loads, whose sets name whole faces of
//! the body, and the isotropic material of the body's solid section. The caller supplies the
//! surface and the settings. Every number in and out is SI, the model's: a caller whose geometry
//! is in millimetres converts at its own boundary through `fieldcraft_model::units`
//! (`geometry_point`, `geometry_length`, `to_geometry_length`). What the solver cannot do is refused by
//! name and never left out in silence, and whatever the solver did other than what was asked is
//! among the warnings ([`fallbacks`]).

#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]

pub mod sampled;

use sampled::{Read, Sampled};

use std::collections::BTreeMap;

use fieldcraft_fcm::{Load as GridLoad, Material as GridMaterial, Options, Solution, Stats, Support};
use fieldcraft_fem::frame;
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_model::{
    BoundaryCondition, Distribution, Elastic, Entity, GeometryRef, Load, Model, Procedure, SectionKind, Set, Step, Symmetry, Target, listed, short,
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
/// what a one-body grid solve would leave out.
pub fn step<'a>(model: &'a Model, name: Option<&str>) -> Result<&'a Step> {
    let step = model.select_step(name, |procedure| matches!(procedure, Procedure::Static {}), "static")?;
    refuse_interactions(model)?;
    refuse_fields_and_amplitudes(model, step)?;
    Ok(step)
}

/// What the model holds that a solve of one body on its own would leave out.
fn refuse_interactions(model: &Model) -> Result<()> {
    let kinds: [(&str, Vec<&str>); 6] = [
        ("contact", model.contacts().keys().map(String::as_str).collect()),
        ("tie", model.ties().keys().map(String::as_str).collect()),
        ("bond", model.bonds().keys().map(String::as_str).collect()),
        ("coupling", model.couplings().keys().map(String::as_str).collect()),
        ("point mass", model.masses().keys().map(String::as_str).collect()),
        ("spring", model.springs().keys().map(String::as_str).collect()),
    ];
    for (what, names) in kinds {
        if !names.is_empty() {
            return Err(Error::Refused(format!(
                "the model has {what} {}: the grid solves one body on its own, without contacts, ties, bonds, couplings, point masses or springs (solve.static solves all but bonds on a mesh)",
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

/// The isotropic material of the body's solid section, and the material's name.
pub fn material<'a>(model: &'a Model, body: &str, warnings: &mut Vec<String>) -> Result<(GridMaterial, &'a str)> {
    let on_body = |set: &str| model.set(set).is_some_and(|set| set.geometry.iter().any(|g| g.body == body && g.entity == Entity::Body));
    let sections: Vec<(&String, &fieldcraft_model::Section)> = model.sections().iter().filter(|(_, section)| on_body(&section.set)).collect();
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

/// A face of the body: its name as a set names it, and the outward normal of a plane face.
pub struct Face {
    /// The name a set's `GeometryRef::face` gives the face.
    pub name: String,
    /// The outward unit normal of a plane face, which a frictionless support holds it along;
    /// `None` for a curved face.
    pub plane_normal: Option<[f64; 3]>,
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

    /// The axis a plane face is normal to, if it is one.
    fn normal_axis(&self, face: u32) -> Option<usize> {
        match self.faces.get(face as usize).and_then(|f| f.plane_normal) {
            Some(normal) => Symmetry::from_normal(normal)?.axis(),
            None => None,
        }
    }

    /// The faces (their tags) that set `set` names, for `what` ("boundary condition `Clamp`"):
    /// whole faces of this body and nothing else.
    fn faces(&self, model: &Model, set: &str, what: &str) -> Result<Vec<u32>> {
        let definition = model.set(set).ok_or_else(|| Error::Params(format!("{what}: no set `{}`", short(set))))?;
        if !of_geometry(definition) {
            return Err(Error::Refused(format!(
                "{what}: set `{}` lists nodes, elements or element faces of a mesh; the grid has none and takes whole faces of the body (a set of geometry faces)",
                short(set)
            )));
        }
        let mut out = Vec::new();
        for g in &definition.geometry {
            if g.body != self.name() {
                return Err(Error::Refused(format!(
                    "{what}: set `{}` names body `{}`; the grid solves body `{}` on its own",
                    short(set),
                    short(&g.body),
                    short(self.name())
                )));
            }
            let Entity::Face(face) = &g.entity else {
                return Err(Error::Refused(format!(
                    "{what}: set `{}` names {}; the grid supports and loads whole faces only",
                    short(set),
                    short(&g.to_string())
                )));
            };
            let before = out.len();
            for (index, named) in self.named.iter().enumerate() {
                if named.as_ref().is_some_and(|tag| g.selects(tag)) {
                    out.push(u32::try_from(index).map_err(|_| Error::Params("the body has too many faces".into()))?);
                }
            }
            if out.len() == before {
                return Err(Error::Params(format!("{what}: body `{}` has no face `{}`", short(self.name()), short(face))));
            }
        }
        if out.is_empty() {
            return Err(Error::Refused(format!("{what}: set `{}` names no geometry face", short(set))));
        }
        out.sort_unstable();
        out.dedup();
        Ok(out)
    }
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

/// The step's boundary conditions as supports of faces, one per face.
fn supports(model: &Model, part: &Part, step: &Step, warnings: &mut Vec<String>) -> Result<Vec<Support>> {
    let mut held: BTreeMap<u32, Held> = BTreeMap::new();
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
        for face in part.faces(model, target_set(bc.target(), &what)?, &what)? {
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
            let entry = held.entry(face).or_default();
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
    if held.is_empty() {
        return Err(Error::Params(format!(
            "step `{}` holds body `{}` nowhere: none of its boundary conditions supports a face of the body",
            short(&step.name),
            short(part.name())
        )));
    }
    Ok(held
        .into_iter()
        .map(|(face, held)| Support { face, fixed: held.map(|c| c.is_some()), value: held.map(|c| c.map_or(0.0, |(value, _)| value)) })
        .collect())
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

/// The step's loads as the solver's: one per loaded face, and one for gravity.
fn loads(model: &Model, part: &Part, step: &Step, density: f64, material_name: &str) -> Result<Vec<GridLoad>> {
    let mut out = Vec::new();
    for name in &step.loads {
        let what = format!("load `{}`", short(name));
        let load =
            model.load(name).ok_or_else(|| Error::Params(format!("step `{}` names {what}, which the model does not have", short(&step.name))))?;
        match load {
            Load::Force { target, vector, distribution } => {
                if *distribution != Distribution::Total {
                    return Err(Error::Refused(format!("{what} is a force at every node of a mesh; the grid takes a force as a total over faces")));
                }
                // The total, spread evenly over the area of all the set's faces together.
                let on = part.faces(model, target_set(target, &what)?, &what)?;
                let total: f64 = on.iter().map(|f| part.area(*f).0).sum();
                if !(total > 0.0) {
                    return Err(Error::Params(format!("{what}: its faces have no area")));
                }
                for face in on {
                    let share = part.area(face).0 / total;
                    out.push(GridLoad::Force { face, force: vector.map(|c| c * share) });
                }
            }
            Load::Traction { set, vector } => {
                for face in part.faces(model, set, &what)? {
                    out.push(GridLoad::Traction { face, traction: *vector });
                }
            }
            Load::Pressure { set, magnitude } => {
                for face in part.faces(model, set, &what)? {
                    out.push(GridLoad::Pressure { face, pressure: *magnitude });
                }
            }
            Load::Gravity { acceleration, set } => {
                if let Some(set) = set {
                    let definition = model.set(set).ok_or_else(|| Error::Params(format!("{what}: no set `{}`", short(set))))?;
                    if !of_geometry(definition) || definition.geometry.iter().any(|g| g.entity != Entity::Body) {
                        return Err(Error::Refused(format!(
                            "{what}: set `{}` is not a set of whole bodies; on the grid gravity acts on the whole body",
                            short(set)
                        )));
                    }
                    // Gravity of other bodies does not load this one.
                    if !definition.geometry.iter().any(|g| g.body == part.name()) {
                        continue;
                    }
                }
                if !(density > 0.0) {
                    return Err(Error::Params(format!("{what} needs the density of material `{}`", short(material_name))));
                }
                out.push(GridLoad::Gravity { acceleration: *acceleration });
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
    /// The tag of the face the point is on.
    pub face: u32,
}

/// The largest von Mises stress and displacement over the points the result is sampled at,
/// each on its face of `point_faces` ([`Sampled::point_faces`]), and the points that are in no
/// cell that holds material.
fn peaks(sampled: &Sampled<Read>, point_faces: &[Option<u32>]) -> (Option<Peak>, Option<Peak>, usize) {
    let (mut stress, mut travel, mut outside) = (None::<Peak>, None::<Peak>, 0usize);
    for ((at, face), read) in sampled.points.iter().zip(point_faces).zip(&sampled.values) {
        let Some(face) = *face else { continue };
        let Some((u, s)) = *read else {
            outside += 1;
            continue;
        };
        let (von_mises, moved) = (fieldcraft_fem::von_mises(&s), frame::norm(u));
        if stress.is_none_or(|p| von_mises > p.value) {
            stress = Some(Peak { value: von_mises, at: *at, face });
        }
        if travel.is_none_or(|p| moved > p.value) {
            travel = Some(Peak { value: moved, at: *at, face });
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

/// What `solve` solves: the model's step, the body's part, its material and the settings.
pub struct Problem<'a> {
    /// The model whose step, sets, boundary conditions and loads are solved.
    pub model: &'a Model,
    /// The step ([`step`]).
    pub step: &'a Step,
    /// The body.
    pub part: &'a Part,
    /// The body's material and its name in the model ([`material`]).
    pub material: &'a GridMaterial,
    pub material_name: &'a str,
    /// The grid, the basis and the solver ([`tolerance`] is the surface's for them).
    pub options: &'a Options,
    /// The caps on unknowns and factor entries.
    pub limits: &'a Limits,
    /// The points the result is read at, at most [`MAX_AT`].
    pub at: &'a [[f64; 3]],
}

/// A solved step: what the solver gave, the sampled surface and the points read.
pub struct Solved {
    /// What the solver gave: statistics, strain energy, the reaction of every supported face.
    pub solution: Solution,
    /// The sum of the loads' resultants (a pressure's along its face's area vector, gravity's
    /// by the volume the cells hold), as it is.
    pub applied_total: [f64; 3],
    /// The sum of the supported faces' reactions, as it is (each face's is in
    /// [`Solution::reactions`]).
    pub reaction_total: [f64; 3],
    /// The sum of the magnitudes of the applied forces and the reactions: the scale their
    /// round-off is measured against.
    pub forces: f64,
    /// The body's surface refined until its points resolve the cells' polynomials, with the
    /// displacement and the stress at every point ([`sampled`]).
    pub sampled: Sampled<Read>,
    /// The face (its tag) of every sampled point.
    pub point_faces: Vec<Option<u32>>,
    /// The largest von Mises stress and displacement over the sampled points.
    pub max_von_mises: Option<Peak>,
    pub max_displacement: Option<Peak>,
    /// Per point of [`Problem::at`]: its read, and the fraction of its cell's volume in material.
    pub points: Vec<(Read, Option<f64>)>,
    /// The step's and the solver's warnings, in order, after those the caller gave.
    pub warnings: Vec<String>,
}

/// Solves `problem`; `warnings` are what the caller said already (the material's). The caller
/// sets the thread pool (`fieldcraft_parallel::with_threads`); the result does not depend on it.
pub fn solve(problem: &Problem, mut warnings: Vec<String>) -> Result<Solved> {
    if problem.at.len() > MAX_AT {
        return Err(Error::Params(format!("{} points to read the result at: at most {MAX_AT}", problem.at.len())));
    }
    let (model, step, part, material, options) = (problem.model, problem.step, problem.part, problem.material, problem.options);
    let supports = supports(model, part, step, &mut warnings)?;
    let loads = loads(model, part, step, material.density, problem.material_name)?;
    if loads.is_empty() && supports.iter().all(|support| support.value == [0.0; 3]) {
        warnings.push(format!("step `{}` neither loads body `{}` nor moves a support: nothing deforms it", short(&step.name), short(part.name())));
    }

    let solution = fieldcraft_fcm::solve(part.surface(), material, &supports, &loads, options, problem.limits)?;
    let stats = &solution.stats;
    let applied: Vec<[f64; 3]> = loads.iter().map(|load| resultant(load, part, material.density, stats.volume)).collect();
    let reactions: Vec<[f64; 3]> = solution.reactions.iter().map(|r| r.force).collect();
    let forces: f64 = applied.iter().chain(&reactions).map(|force| frame::norm(*force)).filter(|size| size.is_finite()).sum();

    let surface = part.surface();
    let floor = sampled::resolution(surface.points());
    let read = |x| sampled::read(&solution, options.degree, floor, x);
    let sampled = sampled::refine(surface.points(), surface.triangles(), surface.tri_face(), read)?;
    let read_at = sampled::each(problem.at, |x| {
        let read = solution.at(x);
        (read, read.and_then(|_| solution.material_fraction(x)))
    })?;
    if let Some(stopped) = sampled.stopped {
        let why = match stopped {
            sampled::Stopped::Points => format!("halving its sides once more would pass the {} points it keeps", sampled::MOST_POINTS),
            sampled::Stopped::Rounds => format!("its sides were halved in {} rounds, the most it runs", sampled::MOST_ROUNDS),
        };
        warnings.push(format!(
            "the result is sampled at {} points and {why}: on some sides of the body's triangulation its points are further apart than the cell's size over the degree, and a peak between them can be missed",
            sampled.points.len()
        ));
    }
    let point_faces = sampled.point_faces();
    let (stress, travel, outside) = peaks(&sampled, &point_faces);
    if outside > 0 {
        warnings.push(format!(
            "{outside} of the {} points the result is sampled at are in no cell that holds material and have no value",
            sampled.points.len()
        ));
    }
    fallbacks(stats, options, &mut warnings);
    Ok(Solved {
        solution,
        applied_total: sum(&applied),
        reaction_total: sum(&reactions),
        forces,
        sampled,
        point_faces,
        max_von_mises: stress,
        max_displacement: travel,
        points: read_at,
        warnings,
    })
}
