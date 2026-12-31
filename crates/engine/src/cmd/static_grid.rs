//! `solve.static.grid`: a linear static step of bodies of the open design, held to each other
//! by the model's bonds, solved with no volume mesh by the finite cell solver on a background
//! grid ([`fieldcraft_fcm`]).
//!
//! The command reads what a mesh solve reads, without the mesh: each body's tessellation (all
//! the solver knows of the geometry), the material of its solid section, the bonds between the
//! bodies, and the step's boundary conditions and loads, whose sets name whole faces of the
//! bodies. What the solver cannot do is refused by name and never left out in silence, and
//! whatever the solver did other than what was asked is in the reply
//! ([`fieldcraft_fcm_step::fallbacks`]).

use fieldcraft_fcm::{Basis, Curved, MAX_DEGREE, MAX_PARTS, MAX_REFINE, Material as GridMaterial, Options, Solution, Solver, Stats};
use fieldcraft_fcm_step::{Body, Face, MAX_AT, MAX_RELATIVE_CELL, MIN_RELATIVE_CELL, Part, Peak, Problem, REFINE, RELATIVE_CELL};
use fieldcraft_geometry::tagged_mesh::TaggedSurface;
use fieldcraft_geometry::{Design, Shape};
use fieldcraft_mesh::MIN_RELATIVE_TOLERANCE;
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_mesh::tet::geometry::AnalyticSurface;
use fieldcraft_model::listed;
use fieldcraft_model::units::Quantity;
use fieldcraft_solver::StaticResult;
use serde_json::{Value, json};

use super::mesh::{number_in, optional_count};
use super::opt;
use super::solve::{limits, threads, with_threads, without_round_off};
use crate::requirement::Requirement;
use crate::results::{DesignStamp, FaceReaction, GridFace, GridResult, short};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const STATIC_GRID: CommandSpec = CommandSpec {
    id: "solve.static.grid",
    label: "Solve Static Step on a Grid",
    params: r#"{"step": "Load", "bodies": ["Base", "Cap"], "find_bonds": true, "cell_size": 4.0, "degree": 3, "basis": "tensor", "refine": 1, "adapt": 0, "settle": 0, "gaps": "open", "gap_levels": 0, "solver": "auto", "tolerance": 0.005, "at": [[0, 0, 0]], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — solves a linear static step (the only one when `step` is left out) for bodies of the open design with no volume mesh, by the finite cell method: the body `body` (`"body": "Bracket"`, in place of `bodies`: give one or the other, not both), the bodies `bodies` held to each other by the model's bonds (interaction.bond), or with neither the only body or, of several, every body a section is assigned to (a warning names those left out). Each body's surface, triangulated within `tolerance`, is embedded in a grid of cubic cells of `cell_size` (a length; a twentieth of the body's bounding-box diagonal when left out) that carry shape functions of polynomial `degree` (1 to 8, default 3), the full `"tensor"` product or its `"trunk"` space (fewer unknowns a cell, less accurate degree for degree). With `refine` (0 to 6 levels, default 1) a cell across which the surface is curved more tightly than its degree resolves is divided into eight, level by level, so a coarse grid resolves a fillet or a hole without fine cells everywhere; with `adapt` (0 to 6 rounds, default 0) the step is solved, the cells the solution is least resolved in are divided and it is solved again, until a round changes the strain energy U by no more than √|ΔU/U| ≤ `settle` (0 to 1, default 0: every round runs but one that changes nothing). Material on the two sides of a gap narrower than a cell is kept apart (`"gaps": "open"`, the default) and the cells where such a gap ends are divided `gap_levels` times (0 to 6, default 0); `"gaps": "joined"` solves the body as if every such gap were closed wherever a cell reaches across it. `tolerance` (a length) defaults to what keeps the facets of a curved face a fifth of the smallest cells at the tightest radius those cells resolve, between 1e-5 and 1e-3 of the diagonal. `solver` is `"auto"` (factored where the factor fits `max_factor_entries`, iterated on by conjugate gradients where it does not), `"factor"` or `"iterate"`. Each body takes the isotropic elastic material of its solid section (a section on a set that names the body). The step's boundary conditions hold displacement components of whole faces (fixed, displacement, symmetry about a global plane, frictionless on a plane face normal to X, Y or Z) and its loads act on whole faces (a total force, spread over the area of all its faces; a traction, a pressure) or on the bodies (gravity): each on a set of geometry faces of the bodies solved, but gravity, which acts on a set of whole bodies, or on all of them with no set; a gravity whose set names only bodies not solved loads none of these, with a warning. A bond's two sets are faces of two of the bodies solved; a bond between bodies not solved is left out, with a warning. Several bodies of which no bond of the model joins any two are bonded where their faces are found to touch (`find_bonds`, default true), as interaction.bond.find finds them, on the triangulations solved and for each pair of bodies within twice the larger chordal tolerance of the two: one bonded bond for each pair of bodies that touch, of all the faces of each that touch the other, listed under `bonds` with `found` true and said in a warning. Nothing of it is kept in the model (interaction.bond.find with `create` makes such bonds the model's, to make one sliding or to leave out one of several; it searches again, so give it the two bodies and the `tolerance` of each bond in turn, and check that it finds the same faces); with one bond of the model between any two of the bodies solved nothing is searched for, and `"find_bonds": false` solves the bodies as the model has them. The faces of a sliding bond that lie on a cylinder, a sphere, a cone or a torus slide across that surface, as the kernel gives it, and not across their facets: a pin slides and turns in its hole. A material with plastic, hyperelastic or temperature-dependent data is solved with its elastic constants alone, with a warning. Refused, changing nothing: any other boundary condition or load, a set of nodes, elements, edges or vertices, a set or a bond that names a body not solved, a reference point, an orthotropic material, a section that is not solid, a cell of a partitioned body, a body of several that nothing holds, `adapt` with several bodies, a load or boundary condition of the step that follows an amplitude, and a model with contacts, ties, couplings, point masses, springs or initial fields. Returns the `bodies` and what was solved (`cell_size`, `degree`, `basis`, `refine`, the rounds run as `adapt` with the change of the strain energy in the last as `settled`, `gaps`, the `tolerance` and the `triangles` it gave), the `unknowns`, the entries of the stiffness and of the factor, the `cells` (the `grid`'s along X, Y and Z, those `inside` the body, those its surface `cut`s, those of each of the `levels`, those `split` between separate pieces of material, those added `at_gaps`, and the `smallest_fraction` of its volume that a cut cell holds in material), the points the result is sampled at (`samples`), the largest von Mises stress and displacement over them with where they are (`at`, the `body` and the `face`, and the `fraction` of its cell's volume that holds material: the stress of a cell that holds little is the least accurate; null when no point is in a cell that holds material), the reaction of every supported face, the applied and reaction totals, the `volume` the cells hold against the surface's (`surface_volume`), the strain energy, how the system was solved (`solved_by` `"factorization"` or `"iteration"`, with the iteration's `iterations`, which are 0 as well where the iteration had nothing left to find, its estimate `iteration_error` and the `iteration_condition` it measured), and under `points` the `body`, displacement, stress (xx, yy, zz, xy, xz, yz), von Mises stress and `fraction` at each point of `at`, read on the first body whose material holds it, or where none does (a point on a surface) on the first whose cells hold it (null where no cell does). With several bodies, what is each body's own (`body`, `material`, `cell_size`, `adapt`, `settled`, `gaps`, `tolerance`, `triangles`, `unknowns`, `cells`, `volume`, `surface_volume`, `fallbacks`) is listed under `parts`, `unknowns` and `strain_energy` are their sums, the entries and how the system was solved are those of the one system of them all, and `bonds` gives each bond's `name` (of a bond found, the names of its two bodies, as "Base to Cap"), whether it was `found`, its `grip` (`"bonded"` or `"sliding"`; a bond found is bonded), the body and the faces it names on each side (`first`, `second`), its `tolerance` and the `area` it joins. `fallbacks` has everything the solver did other than what was asked: counts, yes or no, and the `fictitious` stiffness it solved with; `warnings` says each in words, but for the Nitsche parameters that only stopped short of settling (`unsettled_parameters`), which cost nothing. The result is kept as the step's, sampled on the bodies' surfaces: at the vertices of their triangulations and at points added between them until no side of a triangle is longer than the size of the cell at its ends over the degree, each round of halving the sides only while it keeps the points within 250000 and for at most 64 rounds (a warning says when that stopped it short). The results display draws it on that surface; solve.probe, results.reactions and results.export.csv read it; commands that read a result through a mesh's nodes and elements refuse it, and the model file does not keep it. `max_dofs` caps the unknowns and may only be lowered; `max_factor_entries` and `threads` as for solve.static"#,
    form: Some(super::forms::SOLVE_STATIC_GRID),
    kind: CommandKind::Model,
    requires: &[Requirement::Design, Requirement::Material, Requirement::Section, Requirement::Step],
    run,
};

fn refused(message: String) -> EngineError {
    EngineError::Solver(fieldcraft_solver::Error::NotSupported(message))
}

/// The grid step's error as the engine's: a refusal is the solver's not-supported, and the
/// solver's errors keep their kinds.
impl From<fieldcraft_fcm_step::Error> for EngineError {
    fn from(e: fieldcraft_fcm_step::Error) -> Self {
        use fieldcraft_fcm::Error as G;
        use fieldcraft_fcm_step::Error as E;
        use fieldcraft_solver::Error as S;
        match e {
            E::Refused(m) => refused(m),
            E::Params(m) => EngineError::Params(m),
            E::Model(e) => EngineError::Model(e),
            E::Surface { body, source } => EngineError::context(format!("body `{}`: its surface cannot bound a solid", short(&body)), source),
            E::Grid(G::Invalid(m)) => EngineError::Solver(S::Invalid(m)),
            E::Grid(G::Limit(m)) => EngineError::Solver(S::Limit(m)),
            E::Grid(G::Singular(m)) => EngineError::Solver(S::Singular(m)),
            E::Grid(G::Internal(m)) => EngineError::Solver(S::Internal(m)),
            E::Grid(G::Surface(e)) => EngineError::Mesh(e),
            E::Grid(G::Solver(e)) => EngineError::Solver(e),
        }
    }
}

/// A length of the model as a message shows it.
fn length(s: &Session, si: f64) -> String {
    Quantity::Length.format(si, s.units()).unwrap_or_else(|_| format!("{si} m"))
}

/// The bodies to solve: `body`, the list `bodies`, or with neither the only body of the design
/// or, of several, every one a section is assigned to (a warning names those left out). A cell
/// of a partitioned body is refused: its cut faces join it to the other cells, which a solve of
/// the cell without them leaves free.
fn bodies<'a>(s: &'a Session, p: &Value, warnings: &mut Vec<String>) -> Result<Vec<&'a Shape>> {
    let Some(design) = s.design.as_deref() else {
        return Err(refused(
            "a body that is no body of an open design (geometry.open); imported surface meshes are not solved on the grid yet".into(),
        ));
    };
    let names = || listed(design.bodies.iter().map(|b| b.name.as_str()));
    let chosen: Vec<&Shape> = match (opt::<String>(p, "body")?, opt::<Vec<String>>(p, "bodies")?) {
        (Some(_), Some(_)) => return Err(EngineError::Params("give `body` or `bodies`, not both".into())),
        (Some(name), None) => design_bodies(design, &s.surfaces, "body", &[name])?,
        (None, Some(list)) => design_bodies(design, &s.surfaces, "bodies", &list)?,
        (None, None) => match design.bodies.as_slice() {
            [] => return Err(EngineError::Params("the open design has no body".into())),
            [one] => vec![one],
            many => {
                let (covered, left): (Vec<&Shape>, Vec<&Shape>) = many.iter().partition(|b| fieldcraft_fcm_step::sectioned(&s.model, &b.name));
                if covered.is_empty() {
                    return Err(EngineError::Params(format!(
                        "no section is assigned to any of the {} bodies of the design ({}): assign a solid section to each body to solve",
                        many.len(),
                        names()
                    )));
                }
                if covered.len() > MAX_PARTS {
                    return Err(EngineError::invalid(
                        "bodies",
                        format!(
                            "the design has {} bodies with a section, and one solve takes {MAX_PARTS} at most: name those to solve",
                            covered.len()
                        ),
                    ));
                }
                if !left.is_empty() {
                    warnings.push(format!("no section is assigned to {}: not solved", listed(left.iter().map(|b| b.name.as_str()))));
                }
                covered
            }
        },
    };
    if let Some(why) = partition_cell(design, &chosen) {
        return Err(refused(why));
    }
    Ok(chosen)
}

/// Why the grid does not solve the first of `shapes` that is a cell of a partitioned body: its
/// cut faces join it to the other cells, which a solve of the cell without them leaves free.
pub(super) fn partition_cell(design: &Design, shapes: &[&Shape]) -> Option<String> {
    shapes.iter().find_map(|shape| {
        design.cell_source(&shape.name).filter(|source| *source != shape.name).map(|source| {
            format!(
                "body `{}` is a cell of the partitioned body `{}`: its cut faces join it to the other cells, and the grid solves a whole body on its own",
                short(&shape.name),
                short(source)
            )
        })
    })
}

/// The bodies of the open design that `names` lists, for parameter `key`: 1 to [`MAX_PARTS`],
/// each once. An imported surface mesh is refused: the grid solves bodies of the design.
pub(super) fn design_bodies<'a>(
    design: &'a Design,
    surfaces: &[std::sync::Arc<TaggedSurface>],
    key: &str,
    names: &[String],
) -> Result<Vec<&'a Shape>> {
    if names.is_empty() || names.len() > MAX_PARTS {
        return Err(EngineError::invalid(key, format!("must name 1 to {MAX_PARTS} bodies")));
    }
    let mut out: Vec<&Shape> = Vec::with_capacity(names.len());
    for name in names {
        let shape = match design.body(name) {
            Some(shape) => shape,
            None if surfaces.iter().any(|t| t.name == *name) => {
                return Err(EngineError::invalid(
                    key,
                    format!("not supported yet: `{}` is an imported surface mesh; the grid solves bodies of the open design", short(name)),
                ));
            }
            None => {
                let all = listed(design.bodies.iter().map(|b| b.name.as_str()));
                return Err(EngineError::invalid(key, format!("there is no body `{}` (the bodies: {all})", short(name))));
            }
        };
        if out.iter().any(|b| b.name == shape.name) {
            return Err(EngineError::invalid(key, format!("names body `{}` twice", short(name))));
        }
        out.push(shape);
    }
    Ok(out)
}

/// The reply's `fallbacks`: each count the solver kept, which [`fieldcraft_fcm_step::fallbacks`] words as warnings.
fn counts(stats: &Stats) -> Value {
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

/// A peak of the result as the reply gives it: its value, where, on which body and face, and
/// the fraction of its cell's volume that holds material.
fn peak(peak: Option<Peak>, parts: &[Part], solutions: &[Solution]) -> Value {
    let Some(p) = peak else { return Value::Null };
    let part = parts.get(p.body);
    json!({
        "value": p.value,
        "at": p.at,
        "body": part.map(Part::name),
        "face": part.map(|part| part.face_name(p.face)),
        "fraction": solutions.get(p.body).and_then(|solution| solution.material_fraction(p.at)),
    })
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

/// The solver's options the parameters `p` give, for cells of `cell_size`.
fn options(p: &Value, cell_size: f64) -> Result<Options> {
    let levels = 0..=MAX_REFINE as u64;
    let degree = optional_count(p, "degree", Options::DEGREE as u64, 1..=MAX_DEGREE as u64)?;
    let refine = optional_count(p, "refine", REFINE, levels.clone())?;
    let adapt = optional_count(p, "adapt", 0, levels.clone())?;
    let gap_levels = optional_count(p, "gap_levels", 0, levels)?;
    let settle = number_in(p, "settle", 0.0, 0.0..=1.0)?;
    let basis = word(p, "basis", &[("tensor", Basis::Tensor), ("trunk", Basis::Trunk)])?.unwrap_or(Basis::Tensor);
    let separate = word(p, "gaps", &[("open", true), ("joined", false)])?.unwrap_or(true);
    let solver = word(p, "solver", &[("auto", Solver::Auto), ("factor", Solver::Factor), ("iterate", Solver::Iterate)])?.unwrap_or(Solver::Auto);
    Ok(Options { degree, basis, refine, adapt, settle, separate, gaps: if separate { gap_levels } else { 0 }, solver, ..Options::new(cell_size) })
}

/// The chordal tolerance `solve.static.grid` triangulates a body of bounding-box diagonal
/// `diagonal` at when every parameter is left at its default: that of the options no
/// parameters give, with cells of the default size.
pub(super) fn default_chordal(diagonal: f64) -> Result<f64> {
    Ok(fieldcraft_fcm_step::tolerance(&options(&json!({}), RELATIVE_CELL * diagonal)?, diagonal)?)
}

/// The cells `solve.static.grid` gives a body of bounding-box diagonal `diagonal` and surface
/// `surface` (triangulated at [`default_chordal`]) when every parameter is left at its default:
/// their size, and the smallest its curved faces divide them to ([`fieldcraft_fcm::finest_cell`]).
pub(super) fn default_cells(surface: &BoundarySurface, diagonal: f64) -> Result<(f64, f64)> {
    let options = options(&json!({}), RELATIVE_CELL * diagonal)?;
    Ok((options.cell_size, fieldcraft_fcm::finest_cell(surface, &options).map_err(fieldcraft_fcm_step::Error::from)?))
}

/// The surface of `shape`, triangulated within `tolerance` (a length of the model), as the
/// solver takes it: the geometry is in its own frame, the surface in the model's.
pub(super) fn surface(shape: &Shape, tolerance: f64) -> Result<BoundarySurface> {
    let mesh = shape.tessellate(crate::units::to_geometry_length(tolerance))?;
    let positions: Vec<[f64; 3]> = mesh.positions.iter().map(|p| crate::units::geometry_point(*p)).collect();
    let weld_distance = crate::units::geometry_length(mesh.weld_distance);
    Ok(fieldcraft_fcm_step::surface(&shape.name, &positions, &mesh.triangles, &mesh.tri_face, weld_distance)?)
}

/// Body `shape` as the solver takes it: its surface triangulated within `tolerance`, its faces
/// by name, with the normal of each plane one and the surface of each round one, converted
/// from the geometry's unit.
fn part(shape: &Shape, tolerance: f64) -> Result<Part> {
    use crate::units::{geometry_length, geometry_point};
    let surface = surface(shape, tolerance)?;
    let exact = super::mesh::analytic_surfaces(shape);
    let faces: Vec<Face> = shape
        .faces()
        .iter()
        .enumerate()
        .map(|(i, face)| {
            let exact = exact.get(i).copied().flatten();
            Face {
                name: face.name.clone(),
                plane_normal: match exact {
                    Some(AnalyticSurface::Plane { normal, .. }) => Some(normal),
                    _ => None,
                },
                curved: match exact {
                    Some(AnalyticSurface::Cylinder { origin, axis, .. }) => Some(Curved::Cylinder { origin: geometry_point(origin), axis }),
                    Some(AnalyticSurface::Sphere { center, .. }) => Some(Curved::Sphere { centre: geometry_point(center) }),
                    Some(AnalyticSurface::Cone { apex, axis, half_angle }) => Some(Curved::Cone { apex: geometry_point(apex), axis, half_angle }),
                    Some(AnalyticSurface::Torus { center, axis, major, .. }) => {
                        Some(Curved::Torus { centre: geometry_point(center), axis, major: geometry_length(major) })
                    }
                    Some(AnalyticSurface::Plane { .. }) | None => None,
                },
            }
        })
        .collect();
    Ok(Part::new(&shape.name, surface, faces))
}

/// One body's share of the solve: its material, and the grid and the triangulation it is
/// solved on.
struct Setup<'a> {
    shape: &'a Shape,
    material: GridMaterial,
    material_name: &'a str,
    cell_size: f64,
    options: Options,
    tolerance: f64,
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let threads = threads(s, p)?;
    // Every body's options but its cell size.
    let settings = options(p, 1.0)?;
    let (degree, basis, refine, separate) = (settings.degree, settings.basis, settings.refine, settings.separate);
    let at = if p.get("at").is_some() { super::points(p, "at", MAX_AT)? } else { Vec::new() };
    let find_bonds = opt::<bool>(p, "find_bonds")?.unwrap_or(true);

    let mut warnings = Vec::new();
    let shapes = bodies(s, p, &mut warnings)?;
    let model = &s.model;
    let step = fieldcraft_fcm_step::step(model, opt::<String>(p, "step")?.as_deref())?;
    // The grid needs no mesh and so no model check, but it follows the faces the sets name.
    let used = model.sets().iter().filter(|(n, _)| model.step_uses_set(step, n));
    warnings.extend(used.filter_map(|(n, set)| Some(format!("set `{n}`: {}", set.doubt_message()?))));
    let mut setups = Vec::with_capacity(shapes.len());
    for shape in shapes {
        let (material, material_name) = fieldcraft_fcm_step::material(model, &shape.name, &mut warnings)?;
        let diagonal = crate::units::geometry_length(shape.size()?);
        if !(diagonal > 0.0 && diagonal.is_finite()) {
            return Err(EngineError::Params(format!("body `{}` has no size", short(&shape.name))));
        }
        let cell_size = length_in(s, p, "cell_size", (MIN_RELATIVE_CELL, MAX_RELATIVE_CELL), diagonal)?.unwrap_or(RELATIVE_CELL * diagonal);
        let options = Options { cell_size, ..settings };
        let tolerance = match length_in(s, p, "tolerance", (MIN_RELATIVE_TOLERANCE, 1.0), diagonal)? {
            Some(tolerance) => tolerance,
            None => fieldcraft_fcm_step::tolerance(&options, diagonal)?,
        };
        setups.push(Setup { shape, material, material_name, cell_size, options, tolerance });
    }
    let mut parts = Vec::with_capacity(setups.len());
    for setup in &setups {
        fieldcraft_model::progress::check()?;
        parts.push(part(setup.shape, setup.tolerance)?);
    }
    let bodies: Vec<Body> = setups
        .iter()
        .zip(&parts)
        .map(|(setup, part)| Body {
            part,
            material: &setup.material,
            material_name: setup.material_name,
            options: &setup.options,
            tolerance: setup.tolerance,
        })
        .collect();
    let problem = Problem { model, step, bodies: &bodies, find_bonds, limits: &limits, at: &at };
    let solved = with_threads(threads, || fieldcraft_fcm_step::solve(&problem, warnings))?;
    let names: Vec<&str> = parts.iter().map(Part::name).collect();
    let several = parts.len() > 1;
    let points: Vec<Value> = at
        .iter()
        .zip(&solved.points)
        .map(|(x, found)| {
            let read = found.map(|point| point.read);
            json!({
                "at": x,
                "body": found.and_then(|point| names.get(point.body)),
                "displacement": read.map(|(u, _)| u),
                "stress": read.map(|(_, stress)| stress),
                "von_mises": read.map(|(_, stress)| fieldcraft_fem::von_mises(&stress)),
                "fraction": found.and_then(|point| point.fraction),
            })
        })
        .collect();
    let face_reactions: Vec<FaceReaction> = parts
        .iter()
        .zip(&solved.solutions)
        .flat_map(|(part, solution)| {
            solution.reactions.iter().map(move |r| FaceReaction { body: part.name().to_string(), face: part.face_name(r.face), force: r.force })
        })
        .collect();
    // What is each body's own: one body's is the reply's, several are listed under `parts`.
    let mut own = Vec::with_capacity(parts.len());
    for ((part, setup), solution) in parts.iter().zip(&setups).zip(&solved.solutions) {
        let stats = &solution.stats;
        own.push(json!({
            "body": part.name(),
            "material": setup.material_name,
            "cell_size": setup.cell_size,
            "adapt": stats.rounds,
            "settled": (stats.rounds > 0).then_some(stats.settled),
            "gaps": if separate && !stats.joined { "open" } else { "joined" },
            "tolerance": setup.tolerance,
            "triangles": part.surface().triangles().len(),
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
            "volume": stats.volume,
            "surface_volume": stats.surface_volume,
            "fallbacks": counts(stats),
        }));
    }
    // One system holds every body: its size and how it was solved are those of each.
    let system = solved.solutions.first().map(|solution| &solution.stats);
    let iterated = system.is_some_and(|stats| stats.iterated);
    let unknowns: usize = solved.solutions.iter().map(|solution| solution.stats.unknowns).sum();
    let factor_entries = system.map_or(0, |stats| stats.factor_entries);
    // The result keeps the sums as they are, as the meshed solve's does; the reply settles them.
    let (applied_total, reaction_total) = (solved.applied_total, solved.reaction_total);
    let mut reply = json!({
        "step": step.name,
        "bodies": names,
        "degree": degree,
        "basis": match basis { Basis::Tensor => "tensor", Basis::Trunk => "trunk" },
        "refine": refine,
        "samples": solved.sampled.points.len(),
        "unknowns": unknowns,
        "stiffness_entries": system.map(|stats| stats.stiffness_entries),
        "factor_entries": factor_entries,
        "solved_by": if iterated { "iteration" } else { "factorization" },
        "iterations": system.map(|stats| stats.iterations),
        "iteration_error": system.filter(|_| iterated).map(|stats| stats.iteration_error),
        "iteration_condition": system.filter(|_| iterated).map(|stats| stats.iteration_condition),
        "max_von_mises": peak(solved.max_von_mises, &parts, &solved.solutions),
        "max_displacement": peak(solved.max_displacement, &parts, &solved.solutions),
        // Round-off of all the forces of the step, applied and carried, and not of the sum's own
        // terms alone: a support that only lets a face slide carries what rounding leaves of the
        // forces across it.
        "applied_total": without_round_off(applied_total, solved.forces),
        "reaction_total": without_round_off(reaction_total, solved.forces),
        "reactions": face_reactions.iter().map(|r| json!({"body": r.body, "face": r.face, "force": r.force})).collect::<Vec<_>>(),
        "strain_energy": solved.solutions.iter().map(|solution| solution.strain_energy).sum::<f64>(),
        "points": points,
        "warnings": solved.warnings,
    });
    if several {
        reply["parts"] = Value::Array(own);
        let side = |(body, faces): &(usize, Vec<u32>)| {
            let part = parts.get(*body);
            json!({"body": part.map(Part::name), "faces": part.map(|part| faces.iter().map(|face| part.face_name(*face)).collect::<Vec<_>>())})
        };
        reply["bonds"] = solved
            .joints
            .iter()
            .map(|joint| {
                json!({
                    "name": joint.name,
                    "found": joint.found,
                    "grip": joint.grip,
                    "first": side(&joint.first),
                    "second": side(&joint.second),
                    "tolerance": joint.tolerance,
                    "area": joint.area,
                })
            })
            .collect();
    } else if let (Some(Value::Object(own)), Value::Object(top)) = (own.into_iter().next(), &mut reply) {
        top.extend(own);
    }
    let display = sampled::display(&solved.sampled)?;
    let values = &solved.sampled.values;
    let result = StaticResult {
        step: step.name.clone(),
        nodes: display.nodes.iter().map(|node| node.label).collect(),
        displacement: values.iter().map(|read| read.map_or([f64::NAN; 3], |(u, _)| u)).collect(),
        rotation: Vec::new(),
        reaction: Vec::new(),
        reaction_moment: Vec::new(),
        stress: values.iter().map(|read| read.map_or([f64::NAN; 6], |(_, stress)| stress)).collect(),
        von_mises: values.iter().map(|read| read.map_or(f64::NAN, |(_, stress)| fieldcraft_fem::von_mises(&stress))).collect(),
        elements: Vec::new(),
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points: Vec::new(),
        applied_total,
        reaction_total,
        stats: fieldcraft_solver::Stats { dofs: unknowns, equations: unknowns, factor_entries, lanczos_vectors: 0 },
        warnings: solved.warnings,
        table_ranges: Vec::new(),
        temperature: None,
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
    };
    let faces: Vec<GridFace> = solved
        .faces
        .iter()
        .map(|(body, tag)| GridFace { body: *body, name: parts.get(*body).map_or_else(|| format!("face {tag}"), |part| part.face_name(*tag)) })
        .collect();
    let grid = GridResult {
        design: DesignStamp::of(s.design.as_ref()),
        bodies: names.iter().map(|name| name.to_string()).collect(),
        result,
        display,
        point_face: solved.point_faces,
        faces,
        reactions: face_reactions,
    };
    s.store_result(StepResult::Grid(Box::new(grid)));
    Ok(reply)
}

mod sampled;

#[cfg(test)]
mod tests;
