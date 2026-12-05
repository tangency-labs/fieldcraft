//! `solve.static.grid`: a linear static step of one body of the open design, solved with no
//! volume mesh by the finite cell solver on a background grid ([`fieldcraft_fcm`]).
//!
//! The command reads what a mesh solve reads, without the mesh: the body's tessellation (all
//! the solver knows of the geometry), the material of the body's solid section, and the step's
//! boundary conditions and loads, whose sets name whole faces of the body. What the solver
//! cannot do is refused by name and never left out in silence, and whatever the solver did
//! other than what was asked is in the reply ([`fallbacks`]).

use std::collections::BTreeMap;

use fieldcraft_fcm::{Basis, Load as GridLoad, MAX_DEGREE, MAX_REFINE, Material as GridMaterial, Options, Solution, Solver, Stats, Support};
use fieldcraft_geometry::Shape;
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_mesh::tet::geometry::AnalyticSurface;
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{
    BoundaryCondition, Distribution, Elastic, Entity, GeometryRef, Load, Model, Procedure, SectionKind, Set, Step, Symmetry, Target,
};
use fieldcraft_solver::StaticResult;
use serde_json::{Value, json};

use super::mesh::{number_in, optional_count};
use super::opt;
use super::solve::{CANCELLED, limits, threads, with_threads};
use crate::requirement::Requirement;
use crate::results::{DesignStamp, FaceReaction, GridResult, magnitude, short};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const STATIC_GRID: CommandSpec = CommandSpec {
    id: "solve.static.grid",
    label: "Solve Static Step on a Grid",
    params: r#"{"step": "Load", "body": "Bracket", "cell_size": 4.0, "degree": 3, "basis": "tensor", "refine": 1, "adapt": 0, "settle": 0, "gaps": "open", "gap_levels": 0, "solver": "auto", "tolerance": 0.005, "at": [[0, 0, 0]], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — solves a linear static step (the only one when `step` is left out) for one body of the open design (the only one when `body` is left out) with no volume mesh, by the finite cell method: the body's surface, triangulated within `tolerance`, is embedded in a grid of cubic cells of `cell_size` (a length; a twentieth of the body's bounding-box diagonal when left out) that carry shape functions of polynomial `degree` (1 to 8, default 3), the full `"tensor"` product or its `"trunk"` space (fewer unknowns a cell, less accurate degree for degree). With `refine` (0 to 6 levels, default 1) a cell across which the surface is curved more tightly than its degree resolves is divided into eight, level by level, so a coarse grid resolves a fillet or a hole without fine cells everywhere; with `adapt` (0 to 6 rounds, default 0) the step is solved, the cells the solution is least resolved in are divided and it is solved again, until a round changes the strain energy U by no more than √|ΔU/U| ≤ `settle` (0 to 1, default 0: every round runs but one that changes nothing). Material on the two sides of a gap narrower than a cell is kept apart (`"gaps": "open"`, the default) and the cells where such a gap ends are divided `gap_levels` times (0 to 6, default 0); `"gaps": "joined"` solves the body as if every such gap were closed wherever a cell reaches across it. `tolerance` (a length) defaults to what keeps the facets of a curved face a fifth of the smallest cells at the tightest radius those cells resolve, between 1e-5 and 1e-3 of the diagonal. `solver` is `"auto"` (factored where the factor fits `max_factor_entries`, iterated on by conjugate gradients where it does not), `"factor"` or `"iterate"`. The body takes the isotropic elastic material of its solid section (a section on a set that names the body). The step's boundary conditions hold displacement components of whole faces (fixed, displacement, symmetry about a global plane, frictionless on a plane face normal to X, Y or Z) and its loads act on whole faces (a total force, a traction, a pressure) or on the body (gravity): each on a set of geometry faces of this body. A material with plastic, hyperelastic or temperature-dependent data is solved with its elastic constants alone, with a warning. Refused, changing nothing: any other boundary condition or load, a set of nodes, elements, edges or vertices, a reference point, an orthotropic material, a section that is not solid, a cell of a partitioned body, a load or boundary condition of the step that follows an amplitude, and a model with contacts, ties, couplings, point masses, springs or initial fields. Returns what was solved (`cell_size`, `degree`, `basis`, `refine`, the rounds run as `adapt` with the change of the strain energy in the last as `settled`, `gaps`, the `tolerance` and the `triangles` it gave), the `unknowns`, the entries of the stiffness and of the factor, the `cells` (the `grid`'s along X, Y and Z, those `inside` the body, those its surface `cut`s, those of each of the `levels`, those `split` between separate pieces of material, those added `at_gaps`, and the `smallest_fraction` of its volume that a cut cell holds in material), the points the result is sampled at (`samples`), the largest von Mises stress and displacement over them with where they are (`at`, the `face`, and the `fraction` of its cell's volume that holds material: the stress of a cell that holds little is the least accurate; null when no point is in a cell that holds material), the reaction of every supported face, the applied and reaction totals, the `volume` the cells hold against the surface's (`surface_volume`), the strain energy, how the system was solved (`solved_by` `"factorization"` or `"iteration"`, with the iteration's `iterations`, which are 0 as well where the iteration had nothing left to find, its estimate `iteration_error` and the `iteration_condition` it measured), and under `points` the displacement, stress (xx, yy, zz, xy, xz, yz), von Mises stress and `fraction` at each point of `at` (null where a point is in no cell that holds material). `fallbacks` has everything the solver did other than what was asked: counts, yes or no, and the `fictitious` stiffness it solved with; `warnings` says each in words, but for the Nitsche parameters that only stopped short of settling (`unsettled_parameters`), which cost nothing. The result is kept as the step's, sampled on the body's surface: at the vertices of its triangulation and at points added between them until no side of a triangle is longer than the size of the cell at its ends over the degree, each round of halving the sides only while it keeps the points within 250000 and for at most 64 rounds (a warning says when that stopped it short). The results display draws it on that surface; solve.probe, results.reactions and results.export.csv read it; commands that read a result through a mesh's nodes and elements refuse it, and the model file does not keep it. `max_dofs` caps the unknowns and may only be lowered; `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_STATIC_GRID),
    kind: CommandKind::Model,
    requires: &[Requirement::Design, Requirement::Material, Requirement::Section, Requirement::Step],
    run,
};

/// The cell size when none is given, as a part of the body's bounding-box diagonal: a starting
/// point and no constant of the method, as the solver's default degree is
/// ([`Options::DEGREE`]). A cube has eleven to twelve cells along an edge at it.
const RELATIVE_CELL: f64 = 1.0 / 20.0;
/// The smallest and the largest cell, as parts of the diagonal: one that the solver's grid
/// could not hold for any body, and one that holds the whole body many times over.
const MIN_RELATIVE_CELL: f64 = 1e-4;
const MAX_RELATIVE_CELL: f64 = 2.0;
/// The levels of [`Options::refine`] when none are given: one halving of the cells where the
/// surface is curved. A choice of cost and not fitted to a result: what the levels did not
/// resolve is counted in the reply ([`Stats::turning_cells`]).
const REFINE: u64 = 1;
/// The facets of a curved face are to be this many to the edge of the smallest cell, at the
/// tightest radius those cells resolve: cells as small as the facets see the facets, and the
/// solver's own check of a curved face has them a fifth of its finest cells at most
/// (`crates/fcm/tests/turning.rs`).
const FACETS_A_CELL: f64 = 5.0;
/// The chordal tolerance, as parts of the diagonal: the meshers' default is the coarsest a
/// body is triangulated at when none is given, and their floor the finest at all.
const MAX_RELATIVE_TOLERANCE: f64 = super::hex::DEFAULT_RELATIVE_TOLERANCE;
const MIN_RELATIVE_TOLERANCE: f64 = super::hex::MIN_RELATIVE_TOLERANCE;
/// Points of `at`, at most.
pub(super) const MAX_AT: usize = 10_000;
/// Names shown of a list in a message.
const NAMED: usize = 8;

/// The first few of `names`, for a message.
fn listed<'a>(names: impl Iterator<Item = &'a str>) -> String {
    let all: Vec<&str> = names.collect();
    let mut shown: Vec<String> = all.iter().take(NAMED).map(|n| format!("`{}`", short(n))).collect();
    if all.len() > NAMED {
        shown.push(format!("{} more", all.len() - NAMED));
    }
    shown.join(", ")
}

fn refused(message: String) -> EngineError {
    EngineError::Solver(fieldcraft_solver::Error::NotSupported(message))
}

/// The solver's error as the engine's: its kinds are the implicit solver's.
fn grid_error(e: fieldcraft_fcm::Error) -> EngineError {
    use fieldcraft_fcm::Error as G;
    use fieldcraft_solver::Error as S;
    match e {
        G::Invalid(m) => EngineError::Solver(S::Invalid(m)),
        G::Limit(m) => EngineError::Solver(S::Limit(m)),
        G::Singular(m) => EngineError::Solver(S::Singular(m)),
        G::Internal(m) => EngineError::Solver(S::Internal(m)),
        G::Surface(e) => EngineError::Mesh(e),
        G::Solver(e) => EngineError::Solver(e),
    }
}

/// A length of the model as a message shows it.
fn length(s: &Session, si: f64) -> String {
    Quantity::Length.format(si, s.units()).unwrap_or_else(|_| format!("{si} m"))
}

/// The body to solve: `body`, or the only body of the design. A cell of a partitioned body is
/// refused: its cut faces join it to the other cells, which a solve of the cell alone leaves
/// free.
fn body<'a>(s: &'a Session, p: &Value) -> Result<&'a Shape> {
    let Some(design) = s.design.as_deref() else {
        return Err(refused(
            "a body that is no body of an open design (geometry.open); imported surface meshes are not solved on the grid yet".into(),
        ));
    };
    let names = || listed(design.bodies.iter().map(|b| b.name.as_str()));
    let shape = match opt::<String>(p, "body")? {
        Some(name) => match design.body(&name) {
            Some(shape) => shape,
            None if s.surfaces.iter().any(|t| t.name == name) => {
                return Err(EngineError::invalid(
                    "body",
                    format!("not supported yet: `{}` is an imported surface mesh; the grid solves bodies of the open design", short(&name)),
                ));
            }
            None => return Err(EngineError::invalid("body", format!("there is no body `{}` (the bodies: {})", short(&name), names()))),
        },
        None => match design.bodies.as_slice() {
            [one] => one,
            [] => return Err(EngineError::Params("the open design has no body".into())),
            many => {
                return Err(EngineError::invalid(
                    "body",
                    format!("not supported yet: the {} bodies of the design in one solve; name one ({})", many.len(), names()),
                ));
            }
        },
    };
    if let Some(source) = design.source_of(&shape.name).filter(|source| *source != shape.name) {
        return Err(refused(format!(
            "body `{}` is a cell of the partitioned body `{}`: its cut faces join it to the other cells, and the grid solves a whole body on its own",
            short(&shape.name),
            short(source)
        )));
    }
    Ok(shape)
}

/// What the model holds that a solve of one body on its own would leave out.
fn refuse_interactions(model: &Model) -> Result<()> {
    let kinds: [(&str, Vec<&str>); 5] = [
        ("contact", model.contacts().keys().map(String::as_str).collect()),
        ("tie", model.ties().keys().map(String::as_str).collect()),
        ("coupling", model.couplings().keys().map(String::as_str).collect()),
        ("point mass", model.masses().keys().map(String::as_str).collect()),
        ("spring", model.springs().keys().map(String::as_str).collect()),
    ];
    for (what, names) in kinds {
        if !names.is_empty() {
            return Err(refused(format!(
                "the model has {what} {}: the grid solves one body on its own, without contacts, ties, couplings, point masses or springs (solve.static solves them on a mesh)",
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
        return Err(refused(format!(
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
        return Err(EngineError::Model(fieldcraft_model::Error::Invalid(format!(
            "{what} `{}` follows amplitude `{}`{more}, but a static step has no time to evaluate it at: leave the amplitude out here",
            short(name),
            short(amplitude)
        ))));
    }
    Ok(())
}

/// The isotropic material of the body's solid section, and the material's name.
fn material<'a>(model: &'a Model, body: &str, warnings: &mut Vec<String>) -> Result<(GridMaterial, &'a str)> {
    let on_body = |set: &str| model.set(set).is_some_and(|set| set.geometry.iter().any(|g| g.body == body && g.entity == Entity::Body));
    let sections: Vec<(&String, &fieldcraft_model::Section)> = model.sections().iter().filter(|(_, section)| on_body(&section.set)).collect();
    let (name, section) = match sections.as_slice() {
        [one] => *one,
        [] => {
            return Err(EngineError::Params(format!(
                "no section is assigned to body `{}`: give it one on a set that names the body (model.set.create {{\"geometry\": [{{\"body\": …}}]}}, then model.section.create)",
                short(body)
            )));
        }
        many => {
            return Err(EngineError::Params(format!(
                "body `{}` has the sections {}: one section gives the body its material",
                short(body),
                listed(many.iter().map(|(n, _)| n.as_str()))
            )));
        }
    };
    if section.kind != (SectionKind::Solid {}) {
        return Err(refused(format!(
            "section `{}` of body `{}` is a {} section: the grid solves solids",
            short(name),
            short(body),
            section.kind.name()
        )));
    }
    let found = model.material(&section.material).ok_or_else(|| EngineError::Params(format!("section `{}` names no material", short(name))))?;
    let (young, poisson) = match found.elastic {
        Some(Elastic::Isotropic { young, poisson }) => (young, poisson),
        Some(Elastic::EngineeringConstants { .. }) => {
            return Err(refused(format!("material `{}` is orthotropic: the grid solves isotropic elasticity only", short(&section.material))));
        }
        None => return Err(EngineError::Params(format!("material `{}` has no elastic constants", short(&section.material)))),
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

/// One body as the solver takes it: its surface, and what its faces are called and lie on.
struct Part<'a> {
    shape: &'a Shape,
    surface: BoundarySurface,
    /// The area of every face, by tag, and the sum of its triangles' area vectors (normal
    /// times area), which a pressure's resultant is along.
    areas: BTreeMap<u32, (f64, [f64; 3])>,
    /// The exact surface of every face, where the kernel gives it (in the geometry's frame:
    /// only directions are read from it).
    exact: Vec<Option<AnalyticSurface>>,
    /// Every face as a set names it, by tag; `None` for a name no set can hold.
    named: Vec<Option<GeometryRef>>,
}

impl<'a> Part<'a> {
    fn new(shape: &'a Shape, surface: BoundarySurface) -> Part<'a> {
        Part {
            shape,
            areas: face_areas(&surface),
            surface,
            exact: super::mesh::analytic_surfaces(shape),
            named: shape.faces().iter().map(|face| GeometryRef::face(shape.name.as_str(), face.name.as_str()).ok()).collect(),
        }
    }

    fn name(&self) -> &str {
        &self.shape.name
    }

    /// The name of the face with this tag.
    fn face_name(&self, tag: u32) -> String {
        self.shape.faces().get(tag as usize).map(|f| f.name.clone()).unwrap_or_else(|| format!("face {tag}"))
    }

    fn area(&self, face: u32) -> (f64, [f64; 3]) {
        self.areas.get(&face).copied().unwrap_or((0.0, [0.0; 3]))
    }

    /// The axis a plane face is normal to, if it is one.
    fn normal_axis(&self, face: u32) -> Option<usize> {
        match self.exact.get(face as usize) {
            Some(Some(AnalyticSurface::Plane { normal, .. })) => Symmetry::from_normal(*normal)?.axis(),
            _ => None,
        }
    }

    /// The faces (their tags) that set `set` names, for `what` ("boundary condition `Clamp`"):
    /// whole faces of this body and nothing else.
    fn faces(&self, model: &Model, set: &str, what: &str) -> Result<Vec<u32>> {
        let definition = model.set(set).ok_or_else(|| EngineError::Params(format!("{what}: no set `{}`", short(set))))?;
        if !of_geometry(definition) {
            return Err(refused(format!(
                "{what}: set `{}` lists nodes, elements or element faces of a mesh; the grid has none and takes whole faces of the body (a set of geometry faces)",
                short(set)
            )));
        }
        let mut out = Vec::new();
        for g in &definition.geometry {
            if g.body != self.name() {
                return Err(refused(format!(
                    "{what}: set `{}` names body `{}`; the grid solves body `{}` on its own",
                    short(set),
                    short(&g.body),
                    short(self.name())
                )));
            }
            let Entity::Face(face) = &g.entity else {
                return Err(refused(format!(
                    "{what}: set `{}` names {}; the grid supports and loads whole faces only",
                    short(set),
                    short(&g.to_string())
                )));
            };
            let before = out.len();
            for (index, named) in self.named.iter().enumerate() {
                if named.as_ref().is_some_and(|tag| g.selects(tag)) {
                    out.push(u32::try_from(index).map_err(|_| EngineError::Params("the body has too many faces".into()))?);
                }
            }
            if out.len() == before {
                return Err(EngineError::Params(format!("{what}: body `{}` has no face `{}`", short(self.name()), short(face))));
            }
        }
        if out.is_empty() {
            return Err(refused(format!("{what}: set `{}` names no geometry face", short(set))));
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
        Target::ReferencePoint(point) => Err(refused(format!("{what} acts on reference point `{}`; the grid has no reference points", short(point)))),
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
            .ok_or_else(|| EngineError::Params(format!("step `{}` names {what}, which the model does not have", short(&step.name))))?;
        // The components the condition holds on every face, or `None` where each face says.
        let components: Option<Vec<(usize, f64)>> = match bc {
            BoundaryCondition::Fixed { .. } => Some(vec![(0, 0.0), (1, 0.0), (2, 0.0)]),
            BoundaryCondition::Displacement { values, .. } => {
                if values.iter().skip(3).any(Option::is_some) {
                    warnings.push(format!("{what}: its rotations are left out (a solid has none)"));
                }
                let translations: Vec<(usize, f64)> = values.iter().take(3).enumerate().filter_map(|(k, v)| v.map(|v| (k, v))).collect();
                if translations.is_empty() {
                    return Err(refused(format!("{what} prescribes rotations only; a solid has none")));
                }
                Some(translations)
            }
            BoundaryCondition::Symmetry { plane, .. } => match plane.axis() {
                Some(axis) => Some(vec![(axis, 0.0)]),
                None => {
                    return Err(refused(format!(
                        "{what} is a symmetry plane inclined to the axes; the grid holds displacement components along X, Y and Z only"
                    )));
                }
            },
            BoundaryCondition::Frictionless { .. } => None,
            _ => {
                return Err(refused(format!(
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
                        return Err(refused(format!(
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
                        return Err(EngineError::Params(format!(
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
        return Err(EngineError::Params(format!(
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
        entry.0 += magnitude(n);
        entry.1 = [entry.1[0] + n[0], entry.1[1] + n[1], entry.1[2] + n[2]];
    }
    out
}

/// The step's loads as the solver's: one per loaded face, and one for gravity.
fn loads(model: &Model, part: &Part, step: &Step, density: f64, material_name: &str) -> Result<Vec<GridLoad>> {
    let mut out = Vec::new();
    for name in &step.loads {
        let what = format!("load `{}`", short(name));
        let load = model
            .load(name)
            .ok_or_else(|| EngineError::Params(format!("step `{}` names {what}, which the model does not have", short(&step.name))))?;
        match load {
            Load::Force { target, vector, distribution } => {
                if *distribution != Distribution::Total {
                    return Err(refused(format!("{what} is a force at every node of a mesh; the grid takes a force as a total over faces")));
                }
                // The total, spread evenly over the area of all the set's faces together.
                let on = part.faces(model, target_set(target, &what)?, &what)?;
                let total: f64 = on.iter().map(|f| part.area(*f).0).sum();
                if !(total > 0.0) {
                    return Err(EngineError::Params(format!("{what}: its faces have no area")));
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
                    let definition = model.set(set).ok_or_else(|| EngineError::Params(format!("{what}: no set `{}`", short(set))))?;
                    if !of_geometry(definition) || definition.geometry.iter().any(|g| g.entity != Entity::Body) {
                        return Err(refused(format!(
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
                    return Err(EngineError::Params(format!("{what} needs the density of material `{}`", short(material_name))));
                }
                out.push(GridLoad::Gravity { acceleration: *acceleration });
            }
            other => {
                return Err(refused(format!(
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

/// The surface of `shape`, triangulated within `tolerance` (a length of the model), as the
/// solver takes it: the geometry is in its own frame, the surface in the model's.
fn surface(shape: &Shape, tolerance: f64) -> Result<BoundarySurface> {
    let mesh = shape.tessellate(crate::units::to_geometry_length(tolerance))?;
    let positions: Vec<[f64; 3]> = mesh.positions.iter().map(|p| crate::units::geometry_point(*p)).collect();
    let options = SurfaceOptions { weld_distance: crate::units::geometry_length(mesh.weld_distance), ..SurfaceOptions::default() };
    BoundarySurface::new(&positions, &mesh.triangles, &mesh.tri_face, &options)
        .map_err(|e| EngineError::context(format!("body `{}`: its surface cannot bound a solid", short(&shape.name)), e))
}

/// The largest of a value over the points the result is sampled at, with where it is.
#[derive(Clone, Copy)]
struct Peak {
    value: f64,
    at: [f64; 3],
    face: u32,
}

impl Peak {
    fn json(peak: Option<Peak>, part: &Part, solution: &Solution) -> Value {
        match peak {
            Some(p) => json!({"value": p.value, "at": p.at, "face": part.face_name(p.face), "fraction": solution.material_fraction(p.at)}),
            None => Value::Null,
        }
    }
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
        let (von_mises, moved) = (fieldcraft_fem::von_mises(&s), magnitude(u));
        if stress.is_none_or(|p| von_mises > p.value) {
            stress = Some(Peak { value: von_mises, at: *at, face });
        }
        if travel.is_none_or(|p| moved > p.value) {
            travel = Some(Peak { value: moved, at: *at, face });
        }
    }
    (stress, travel, outside)
}

/// What the solver did other than what was asked ([`Stats`]): each by its count, its flag or
/// its value for the reply's `fallbacks`, and a sentence for each that happened and costs
/// something (a Nitsche parameter that stopped short of settling does not).
fn fallbacks(stats: &Stats, asked: &Options, warnings: &mut Vec<String>) -> Value {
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
    json!({
        "fictitious": stats.fictitious,
        "joined": stats.joined,
        "dropped_gap_levels": stats.dropped_gap_levels,
        "left_out": stats.left_out,
        "refactored": stats.refactored,
        "turning_cells": stats.turning_cells,
        "holding_cells": stats.holding,
        "unmeasured_cells": stats.unmeasured_cells,
        "unplaced_pieces": stats.unplaced_pieces,
        "depth_limited_cells": stats.depth_limited_cells,
        "unsettled_parameters": stats.unsettled_parameters,
        "bounded_parameters": stats.bounded_parameters,
    })
}

/// The sum of `terms`.
fn sum(terms: &[[f64; 3]]) -> [f64; 3] {
    terms.iter().fold([0.0; 3], |sum, t| [sum[0] + t[0], sum[1] + t[1], sum[2] + t[2]])
}

/// `sum` with its round-off set to 0, as the reply gives it: a component below [`CANCELLED`],
/// the meshed solve's fraction, of the magnitudes of all the forces of the step, applied and
/// carried (`all`), and not of its own terms alone: a support that only lets a face slide
/// carries what rounding leaves of the forces across it.
fn settled(sum: [f64; 3], all: f64) -> [f64; 3] {
    sum.map(|c| if c.abs() <= CANCELLED * all { 0.0 } else { c })
}

/// One of the words of `choices`; anything else names them.
fn word<T: Copy>(p: &Value, key: &str, choices: &[(&str, T)]) -> Result<Option<T>> {
    let Some(given) = opt::<String>(p, key)? else { return Ok(None) };
    match choices.iter().find(|(name, _)| *name == given) {
        Some((_, value)) => Ok(Some(*value)),
        None => {
            let names: Vec<String> = choices.iter().map(|(name, _)| format!("\"{name}\"")).collect();
            Err(EngineError::invalid(key, format!("`{}` is none of {}", short(&given), names.join(", "))))
        }
    }
}

/// A length parameter between two parts of the body's diagonal, or `None` when it is left out.
fn length_in(s: &Session, p: &Value, key: &str, parts: (f64, f64), diagonal: f64) -> Result<Option<f64>> {
    let Some(given) = p.get(key) else { return Ok(None) };
    let (least, most) = (parts.0 * diagonal, parts.1 * diagonal);
    match given.as_f64().filter(|v| (least..=most).contains(v)) {
        Some(v) => Ok(Some(v)),
        None => Err(EngineError::invalid(
            key,
            format!(
                "must be a length from {} to {} ({:e} to {:e} of the body's bounding-box diagonal)",
                length(s, least),
                length(s, most),
                parts.0,
                parts.1
            ),
        )),
    }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(p)?;
    let threads = threads(s, p)?;
    let levels = 0..=MAX_REFINE as u64;
    let degree = optional_count(p, "degree", Options::DEGREE as u64, 1..=MAX_DEGREE as u64)?;
    let refine = optional_count(p, "refine", REFINE, levels.clone())?;
    let adapt = optional_count(p, "adapt", 0, levels.clone())?;
    let gap_levels = optional_count(p, "gap_levels", 0, levels)?;
    let settle = number_in(p, "settle", 0.0, 0.0..=1.0)?;
    let basis = word(p, "basis", &[("tensor", Basis::Tensor), ("trunk", Basis::Trunk)])?.unwrap_or(Basis::Tensor);
    let separate = word(p, "gaps", &[("open", true), ("joined", false)])?.unwrap_or(true);
    let solver = word(p, "solver", &[("auto", Solver::Auto), ("factor", Solver::Factor), ("iterate", Solver::Iterate)])?.unwrap_or(Solver::Auto);
    let at = if p.get("at").is_some() { super::points(p, "at", MAX_AT)? } else { Vec::new() };

    let shape = body(s, p)?;
    let model = &s.model;
    let step = model.select_step(opt::<String>(p, "step")?.as_deref(), |procedure| matches!(procedure, Procedure::Static {}), "static")?;
    refuse_interactions(model)?;
    refuse_fields_and_amplitudes(model, step)?;
    let mut warnings = Vec::new();
    let (material, material_name) = material(model, &shape.name, &mut warnings)?;

    let diagonal = crate::units::geometry_length(shape.size()?);
    if !(diagonal > 0.0 && diagonal.is_finite()) {
        return Err(EngineError::Params(format!("body `{}` has no size", short(&shape.name))));
    }
    let cell_size = length_in(s, p, "cell_size", (MIN_RELATIVE_CELL, MAX_RELATIVE_CELL), diagonal)?.unwrap_or(RELATIVE_CELL * diagonal);
    let options =
        Options { degree, basis, refine, adapt, settle, separate, gaps: if separate { gap_levels } else { 0 }, solver, ..Options::new(cell_size) };
    // The smallest cells the options allow: halved once for every level.
    let finest = cell_size / (1u64 << options.finest()) as f64;
    let tolerance = match length_in(s, p, "tolerance", (MIN_RELATIVE_TOLERANCE, 1.0), diagonal)? {
        Some(tolerance) => tolerance,
        None => default_tolerance(finest, options.turn_limit(), diagonal),
    };

    fieldcraft_model::progress::check()?;
    let surface = surface(shape, tolerance)?;
    let part = Part::new(shape, surface);
    let supports = supports(model, &part, step, &mut warnings)?;
    let loads = loads(model, &part, step, material.density, material_name)?;
    if loads.is_empty() && supports.iter().all(|support| support.value == [0.0; 3]) {
        warnings.push(format!("step `{}` neither loads body `{}` nor moves a support: nothing deforms it", short(&step.name), short(part.name())));
    }

    let solution =
        with_threads(threads, || fieldcraft_fcm::solve(&part.surface, &material, &supports, &loads, &options, &limits)).map_err(grid_error)?;
    let stats = &solution.stats;
    let applied: Vec<[f64; 3]> = loads.iter().map(|load| resultant(load, &part, material.density, stats.volume)).collect();
    let reactions: Vec<[f64; 3]> = solution.reactions.iter().map(|r| r.force).collect();
    let forces: f64 = applied.iter().chain(&reactions).map(|force| magnitude(*force)).filter(|size| size.is_finite()).sum();

    let surface = &part.surface;
    let (sampled, read_at) = with_threads(threads, || -> Result<_> {
        let floor = sampled::resolution(surface.points());
        let read = |x| sampled::read(&solution, options.degree, floor, x);
        let sampled = sampled::refine(surface.points(), surface.triangles(), surface.tri_face(), read)?;
        let read_at = sampled::each(&at, |x| {
            let read = solution.at(x);
            (read, read.and_then(|_| solution.material_fraction(x)))
        })?;
        Ok((sampled, read_at))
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
    let points: Vec<Value> = at
        .iter()
        .zip(&read_at)
        .map(|(x, (read, fraction))| {
            json!({
                "at": x,
                "displacement": read.map(|(u, _)| u),
                "stress": read.map(|(_, stress)| stress),
                "von_mises": read.map(|(_, stress)| fieldcraft_fem::von_mises(&stress)),
                "fraction": fraction,
            })
        })
        .collect();
    let fallbacks = fallbacks(stats, &options, &mut warnings);
    let iterated = stats.iterated;
    // The result keeps the sums as they are, as the meshed solve's does; the reply settles them.
    let (applied_total, reaction_total) = (sum(&applied), sum(&reactions));
    let reply = json!({
        "step": step.name,
        "body": part.name(),
        "material": material_name,
        "cell_size": cell_size,
        "degree": degree,
        "basis": match basis { Basis::Tensor => "tensor", Basis::Trunk => "trunk" },
        "refine": refine,
        "adapt": stats.rounds,
        "settled": (stats.rounds > 0).then_some(stats.settled),
        "gaps": if separate && !stats.joined { "open" } else { "joined" },
        "tolerance": tolerance,
        "triangles": part.surface.triangles().len(),
        "samples": sampled.points.len(),
        "unknowns": stats.unknowns,
        "cells": {
            "grid": stats.cells,
            "inside": stats.inside_cells,
            "cut": stats.cut_cells,
            "levels": stats.levels.iter().take(1 + stats.levels.iter().rposition(|n| *n > 0).unwrap_or(0)).collect::<Vec<_>>(),
            "split": stats.split_cells,
            "at_gaps": stats.gap_cells,
            "smallest_fraction": stats.smallest_fraction,
        },
        "stiffness_entries": stats.stiffness_entries,
        "factor_entries": stats.factor_entries,
        "solved_by": if iterated { "iteration" } else { "factorization" },
        "iterations": stats.iterations,
        "iteration_error": iterated.then_some(stats.iteration_error),
        "iteration_condition": iterated.then_some(stats.iteration_condition),
        "max_von_mises": Peak::json(stress, &part, &solution),
        "max_displacement": Peak::json(travel, &part, &solution),
        "applied_total": settled(applied_total, forces),
        "reaction_total": settled(reaction_total, forces),
        "reactions": solution.reactions.iter().map(|r| json!({"face": part.face_name(r.face), "force": r.force})).collect::<Vec<_>>(),
        "volume": stats.volume,
        "surface_volume": stats.surface_volume,
        "strain_energy": solution.strain_energy,
        "points": points,
        "fallbacks": fallbacks,
        "warnings": warnings,
    });
    let display = sampled::display(&sampled)?;
    let result = StaticResult {
        step: step.name.clone(),
        nodes: display.nodes.iter().map(|node| node.label).collect(),
        displacement: sampled.values.iter().map(|read| read.map_or([f64::NAN; 3], |(u, _)| u)).collect(),
        rotation: Vec::new(),
        reaction: Vec::new(),
        reaction_moment: Vec::new(),
        stress: sampled.values.iter().map(|read| read.map_or([f64::NAN; 6], |(_, stress)| stress)).collect(),
        von_mises: sampled.values.iter().map(|read| read.map_or(f64::NAN, |(_, stress)| fieldcraft_fem::von_mises(&stress))).collect(),
        elements: Vec::new(),
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points: Vec::new(),
        applied_total,
        reaction_total,
        stats: fieldcraft_solver::Stats { dofs: stats.unknowns, equations: stats.unknowns, factor_entries: stats.factor_entries, lanczos_vectors: 0 },
        warnings,
        table_ranges: Vec::new(),
        temperature: None,
        nonlinear: None,
        contacts: Vec::new(),
    };
    let grid = GridResult {
        design: DesignStamp::of(s.design.as_ref()),
        body: part.name().to_string(),
        result,
        display,
        point_face: point_faces,
        faces: shape.faces().iter().map(|face| face.name.clone()).collect(),
        reactions: solution.reactions.iter().map(|r| FaceReaction { face: part.face_name(r.face), force: r.force }).collect(),
    };
    s.store_result(StepResult::Grid(Box::new(grid)));
    Ok(reply)
}

mod sampled;
use sampled::{Read, Sampled};

#[cfg(test)]
mod tests;
