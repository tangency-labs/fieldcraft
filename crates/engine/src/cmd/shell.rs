//! `mesh.shell`: shell meshes of the faces of surface bodies ([`fieldcraft_mesh::shell`]).
//!
//! Every body is tessellated, the tessellations are put together and stitched where two bodies
//! share an edge (their samplings of it differ: [`fieldcraft_geometry::stitch`]), and the whole is
//! remeshed at once, so bodies that meet along an edge share its nodes.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::SurfaceMesh;
use fieldcraft_geometry::face_split::{MAX_SPLITS, PlaneSplit};
use fieldcraft_mesh::shell::blocks;
use fieldcraft_mesh::shell::field::FieldBackend;
use fieldcraft_mesh::shell::hole_blocks::{CROSSED_RADII, Cut, Frame, HoleBlocks, Rim, hole_blocks, plain_blocks, sector_cuts, takes_radii};
use fieldcraft_mesh::shell::revolved::{revolved_blocks, ring_cut};
use fieldcraft_mesh::shell::{
    DEFAULT_CORNER_ANGLE, DEFAULT_MAX_ELEMENTS, DEFAULT_PASSES, ExactGeometry, MAX_PASSES, QuadMethod, RoundFaces, STEEP_BAND, ShellInput, ShellKind,
    ShellOptions, ShellQuality, Spread, shell_mesh_on, shell_quality,
};
use fieldcraft_mesh::tet::geometry::AnalyticSurface;
use fieldcraft_model::{ElementKind, Entity, GeometryRef};
use serde_json::{Value, json};

use super::hex::Input;
use super::mesh::{number_in, optional_count};
use crate::requirement::Requirement;
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const SHELL: CommandSpec = CommandSpec {
    id: "mesh.shell",
    label: "Surface Mesh",
    params: r#"{"size": 5.0 (default the global size, mesh.size.global, else 1/25 of the bodies' joint bounding-box diagonal), "kind"?: "tri3" (default) | "quad4" (all quadrilaterals: the triangles remeshed at twice the size, recombined in pairs and split once, so every element is a quadrilateral of about `size`; a face with four sides (four corners where its boundary turns by more than `corner_angle`) whose opposite sides take equal counts is a mapped grid instead, by transfinite interpolation on the same side nodes, and a planar face whose corners are all right angles in one frame (an L, T, C or U) a submapped one: cut by the lines through its corners into rectangles of equal counts across each line, holes with right-angled corners included; a planar face with four corners round one round hole an O-grid: four mapped blocks between its sides and the hole, cut from its corners towards the hole's centre; a planar face with four corners, a hole with four corners and a round hole is first split virtually between the holes, along a side of its outline, so one half is submapped and the other an O-grid; a planar face with four corners round one round hole is split along its sides two hole radii from the hole's centre, each split from edge to edge of the face where the pieces stay four-sided, so the hole is an O-grid inside a square frame and the rest rectangles whose rows and columns run straight across the face, and the hole's cylindrical wall in quarters on the frame's diagonals, so both rims are divided alike; several round holes, in a planar face with four corners, in a tube's wall between two rims or in a round flange with a bore or none, are each boxed so where straight lines part them (along the plate's sides; rings and lines along the axis on the tube, circles and radii on the flange, whose lines run on over the faces beside), so each hole is an O-grid in its box and the rest four-sided blocks; staggered holes that no straight line parts share a box, each with a ring of its own where there is room and the rest of that box meshed freely; a hole that opens on another bore's wall has a box as wide as that bore's, so one count runs from box to hole; the pieces keep the face's name, and `virtual_splits` counts the splits, all of these included; a mesh with free edges warns of them in `warnings`, naming the B-rep edges in `free_curves`: an open outline, or a slot where faces were meant to meet; and of faces whose cuts into blocks the geometry refused, which are meshed whole), "method"?: "fast" (default: as `kind` says) | "field" (quad4 only, field-aligned: Instant Meshes' orientation and position fields over the whole shell, every face boundary an isoline, whose lattice points each face is triangulated on exactly and paired into quadrilaterals, so element rows follow the edges and continue across fillets and blends; quad-dominant, so it needs "allow_triangles": true), "round_faces"?: "field" (default: with the fast method, a face between two round rims, one more than four times as long as the other, such as a funnel or a disc round a small bore, has its rows laid along the field method's fields, of one size all over; the few triangles where rows end are kept with "allow_triangles", else each split into three quadrilaterals) | "radial" (rings and radii, the count thinned three to one in whole rings) | "free" (recombined triangles) | "mixed" (rings and radii of one count from the wide rim in to 1/√2 of its radius, field rows inside that ring), "allow_triangles"?: false (default: all quadrilaterals; true makes a quad-dominant mesh: the fast method remeshes at the size and recombines by the same matching without the final split, its mapped, submapped and O-grid faces drawn on the side nodes themselves, so the triangles that pair into no quadrilateral with every corner at least 20° from flat or folded stay tri3; the field method keeps the triangles that pair into no quadrilateral with every corner within 30°–150°, and needs it for now), "backend"?: "cpu" (default: the field method's fields on CPU threads in double precision, the same mesh on every machine) | "gpu" (method field only: the fields' sweeps on the GPU `FIELDCRAFT_GPU` picks, in single precision, deterministic per device and within the stated tolerance of the CPU field, so the mesh can differ from one device to another; small levels stay on the CPU, and when all are the reply's field says backend "cpu"; the mesh is built and checked on the CPU in double precision either way; an error when the build has no GPU), "cleanup"?: false (quad4 only, by either method: true refills small cavities of quadrilaterals round irregular vertices (inside a face, without exactly four quadrilaterals around) with the pattern that has the fewest, inside each face; each is kept only when every corner stays valid and the smallest corner scaled Jacobian around it does not drop, and no node on a face boundary or of a triangle moves), "body"?: "Body1" (default: every body of the design, meshed together), "tolerance"?: 0.25 (chordal tolerance of the tessellation the mesh follows, at most size/4; default the smaller of size/20 and 1e-3 of each body's diagonal, no finer than 1e-5 of it), "corner_angle"?: 30 (degrees: where a face boundary turns more, a node stays at the turn), "passes"?: 8 (1..=50), "max_elements"?: 1000000 (1..=20000000), "order"?: 1 (default) | 2 (second order: tri6 or quad8, the same corners with a node on the middle of every element edge, one per edge, shared by every element along it, so the mesh conforms where the first-order one does; on its chord unless `project_midside`), "project_midside"?: false (second order, opt-in as it costs a projection per node and a check per element: the mid-side nodes on the geometry, by the geometry kernel's closest points: an edge on a face boundary on its B-rep edge's own curve, an edge inside a face on the face's exact surface, any curve or surface (lines, arcs, ellipses, splines, lofted and blended faces); an answer further than twice the tessellation's tolerance from the tessellation's point, or on an edge that near another edge's polyline too, is not kept, and the node stays on the tessellation (the face's triangles, or the edge's polyline), counted in `exact_fallbacks`), "straighten"?: true (with `project_midside`: a mid-side node that would fold an element (its Jacobian against the element's normal not proven positive by its Bernstein coefficients) stays on its chord, and the reply counts it in `straightened` and lists the elements in `straightened_elements`; false refuses such a mesh, naming the elements), "project_corners"?: false (either order, opt-in as it moves the nodes of every mesh with curved edges: the nodes inside each B-rep edge (not its ends, nor where edges meet) moved from the tessellation's polyline onto the edge's own curve, any curve (lines, arcs, ellipses, splines), by the geometry kernel's closest point; an answer further than twice the tessellation's tolerance from the node or from the edge's polyline, or that near another edge's polyline too, is not kept, counted in `corner_fallbacks`, and a move that would fold an element (an element's normal turning by more than 60°, or losing its area) is not made, counted in `corners_kept`; `corners_projected` counts the nodes moved)} — meshes the faces of the bodies with tri3 or quad4 shell elements (tri6 or quad8 with `order` 2, both in a quad-dominant mesh) of about `size` for shell sections: surface bodies (a midsurface model: surface extrudes, revolves and patches) or the skin of a solid. The bodies are meshed together, so where two of them share an edge (a split face, or bodies stitched edge to edge within twice the tolerance) they share its nodes; where three or more faces meet at an edge (a T-junction) the mesh conforms too. Each element is tagged with its face, and each element edge on a face boundary with the body's B-rep edge, so sets on faces, edges and whole bodies carry sections, loads and boundary conditions. An edge of one body that lies on another body's face (a leg trimmed against a wall the wall is not split for) is imprinted on that face within twice the tolerance, so they meet in a T-junction too. Replaces the bodies' meshes. Replies the element and node counts, the passes, splits, collapses and flips made, the smallest and largest corner angles, the poor elements (an angle below 20°), `quads` and `triangles`, `mapped`, `submapped` and `o_grids` (the faces meshed as mapped, submapped and O-grid blocks), `quality` (the spread {min, mean, p1, p5, p50, p95, p99, max} of every element corner angle in degrees (`corner_angle`) and, over the quadrilaterals, of each one's smallest corner scaled Jacobian, its warp in degrees (the angle between the two triangles on a diagonal, the larger diagonal) and η (1 − its worst corner's distance from 90°, over 90°), null without quadrilaterals; the `interior_vertices` (every element edge at them inside one face), the `regular_vertices` among them (exactly four quadrilaterals around), `d4` their share, and `efficiency` τ: exp of the mean over the `edges` of l − 1 below the size and 1/l − 1 above it, l an edge's length over the size, so 1 when every edge is the size), the node moves that improved a quadrilateral's corner outside 30°–150° (`optimized`), the free and junction edges, the edges imprinted (`imprinted`, with the `scanned` searches that compared every triangle of a face's input triangle) and stitched (`stitched`), and `stopped`: which of the remeshing's capped sub-passes (`split`, `collapse`, `flip`, `delaunay`) still had work when their cap was reached in the last pass (the mesh is valid; mesh again with more passes for a finer finish), and whether the moves that improve the worst corners (`quality`), the flips and moves that lift a quad-dominant mesh's thin triangles (`slivers`), the rounds that space the nodes along the grids' sides evenly (`spacing`) and those that line the blocks' cuts up across a face (`lines`) did. With "cleanup": true the reply has `cleanup`: the cavities refilled (`operations`), the `passes`, the irregular vertices before and after (`irregular_before`, `irregular_after`), the smallest corner scaled Jacobian about the face normal before and after (`worst_before`, `worst_after`: no lower when every corner was valid before, null when a corner has no face normal) and `stopped`, true when the pass cap came while there was more to do. With "method": "field" the reply has `field`: the `lattice_points` (`merged_points` of them from two the position field put within half the size of each other, at their mean; `dropped_points` that were not kept: near the boundary but on none of its nodes, or crowded) and the `steiner_points` refinement added where the lattice left gaps (`filled_points` of them each gap's missing lattice point, `circumcentres` where none fitted, `centroids` where neither did; none of them within the boundary's clearance), the `faces` meshed from the lattice and the `fallback_faces` whose triangles of the size were paired into quadrilaterals instead (a face that cannot be flattened, such as a whole tube between two rims, or whose lattice mesh would go past `max_elements`), the `singular_triangles` of the orientation field, and the fields' `sweeps` and `stopped` levels, the `undivided_curves` (every curve is first divided into the whole number of equal segments nearest the size, so the lattice's rows meet its nodes; this counts those the triangles around them kept from it), the triangle pairs the pairing left and a repair joined (`repaired`, along short augmenting paths, with the diagonal `flips` that opened them, and `repair_stopped` true when its round cap was reached while the last round still paired some), the pairs left side by side then joined by moving a corner of their quadrilateral inside the face (`moved`, with `move_stopped` true when its cap on the pairs tried was reached with another still to try), and `leftover`: the triangles left, each counted once under its first cause of `singular` (within 1.5 sizes of a singularity of the orientation or position field), `steiner` (a corner on a Steiner point), `merged` (a corner on a merged lattice point, or within 1.5 sizes of a dropped one), `adjacent` (beside another triangle left, inside one face) and `other`. A mesh with an element turned over against its face, or with no area, is refused"#,
    form: Some(super::forms::SHELL),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: shell,
};

/// Free curves a warning names before it counts the rest.
const MAX_NAMED_FREE: usize = 12;

/// Most elements a shell mesh may have.
pub(super) const MAX_SHELL_ELEMENTS: u64 = 20_000_000;
/// The default chordal tolerance as a fraction of the element size: curves are then followed to
/// within a twentieth of an element.
const TOLERANCE_OF_SIZE: f64 = 0.05; // a fraction of the element size
/// The largest chordal tolerance as a fraction of the element size. Twice the tolerance is also
/// how far bodies are stitched and imprinted: at a quarter of the size that is half an element,
/// within the 4/5 of the size below which the remesher collapses an edge anyway, so the reach
/// joins nothing the mesh could still tell apart.
const MAX_TOLERANCE_OF_SIZE: f64 = 0.25; // a fraction of the element size
/// Most rounds in which the lines of blocks run on from face to face ([`split_for_blocks`]).
const MAX_LINE_ROUNDS: usize = 16;
/// The least distance the pieces of a split body are stitched within, of its tessellation's tolerance:
/// above the rounding of a cut's points, far below any edge.
const FINEST_STITCH: f64 = 1e-6; // unit-factors: a fraction of the tolerance
/// How far a cut's end may lie from the edge beside it, in weld distances: the split takes points within two of them for
/// one, at the end of the cut and at the vertex of the edge it ends on.
const CUT_END_WELDS: f64 = 4.0;
/// Most cuts of one face into blocks: every piece of a lattice between holes with no line in common
/// is a cut, as many as their square, each at least an element. A face that needs more is meshed
/// freely.
const MAX_BLOCK_CUTS: usize = 4096;

fn shell(s: &mut Session, p: &Value) -> Result<Value> {
    let p = &super::sizes::sized(s, p);
    // The method and kind are checked before the design is asked for, so an option that does
    // not apply is refused whatever the session holds.
    let kind = match p.get("kind") {
        None => ShellKind::Tri3,
        Some(v) => match v.as_str() {
            Some("tri3") => ShellKind::Tri3,
            Some("quad4") => ShellKind::Quad4,
            _ => return Err(EngineError::param("kind", ProblemKind::NotAChoice)),
        },
    };
    let method = match p.get("method") {
        None => QuadMethod::Fast,
        Some(v) => match v.as_str() {
            Some("fast") => QuadMethod::Fast,
            Some("field") => QuadMethod::Field,
            Some("aligned") => {
                return Err(EngineError::Mesh(fieldcraft_mesh::Error::Unsupported(
                    "not supported yet: the aligned method (Delquad, option C of #1353); use \"fast\" or \"field\"".into(),
                )));
            }
            _ => return Err(EngineError::param("method", ProblemKind::NotAChoice)),
        },
    };
    let backend = match p.get("backend") {
        None => FieldBackend::Cpu,
        Some(v) => match v.as_str() {
            Some("cpu") => FieldBackend::Cpu,
            Some("gpu") => FieldBackend::Device,
            _ => return Err(EngineError::param("backend", ProblemKind::NotAChoice)),
        },
    };
    let allow_triangles = match p.get("allow_triangles") {
        None => false,
        Some(v) => v.as_bool().ok_or_else(|| EngineError::param("allow_triangles", ProblemKind::NotABool))?,
    };
    let round_faces = match p.get("round_faces") {
        None => RoundFaces::default(),
        Some(v) => v.as_str().and_then(RoundFaces::named).ok_or_else(|| EngineError::param("round_faces", ProblemKind::NotAChoice))?,
    };
    // Quadrilaterals with triangles allowed are the mesher's quad-dominant kind, by either method.
    let kind = if kind == ShellKind::Quad4 && allow_triangles { ShellKind::QuadDominant } else { kind };
    let cleanup = match p.get("cleanup") {
        None => false,
        Some(v) => v.as_bool().ok_or_else(|| EngineError::param("cleanup", ProblemKind::NotABool))?,
    };
    ShellOptions { kind, method, backend, cleanup, ..ShellOptions::default() }.check_method()?;
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let names = super::replace::body_or_all(s, p)?;
    if names.is_empty() || names.len() > super::hex::MAX_BODIES {
        return Err(EngineError::Params(format!("{} bodies to mesh; meshing takes 1 to {}", names.len(), super::hex::MAX_BODIES)));
    }
    let size = match p.get("size").filter(|v| !v.is_null()) {
        // The bodies are meshed in one piece: the automatic size is of their joint extent.
        None => {
            let shapes = names.iter().map(|n| design.body(n).ok_or_else(|| super::hex::no_body(s, n))).collect::<Result<Vec<_>>>()?;
            super::sizes::DEFAULT_RELATIVE_SIZE * super::sizes::joint_diagonal(shapes)?
        }
        Some(v) => v
            .as_f64()
            .filter(|v| *v > 0.0 && v.is_finite() && *v <= fieldcraft_model::MAX_COORD)
            .ok_or_else(|| super::wrong(p, "size", ProblemKind::NotPositive))?,
    };
    let mut options = ShellOptions {
        size,
        corner_angle: number_in(p, "corner_angle", DEFAULT_CORNER_ANGLE, 1.0..=180.0)?,
        passes: optional_count(p, "passes", DEFAULT_PASSES as u64, 1..=MAX_PASSES as u64)?,
        max_elements: optional_count(p, "max_elements", DEFAULT_MAX_ELEMENTS as u64, 1..=MAX_SHELL_ELEMENTS)?,
        growth: s.model.size_growth(),
        held: Vec::new(),
        anisotropic: true,
        round_faces,
        inner_faces: Vec::new(),
        kind,
        method,
        backend,
        order: match optional_count(p, "order", 1, 1..=2)? {
            2 => 2,
            _ => 1,
        },
        project_midside: match p.get("project_midside") {
            None => false,
            Some(v) => v.as_bool().ok_or_else(|| EngineError::invalid("project_midside", "true or false"))?,
        },
        project_corners: match p.get("project_corners") {
            None => false,
            Some(v) => v.as_bool().ok_or_else(|| EngineError::invalid("project_corners", "true or false"))?,
        },
        cleanup,
    };
    let straighten = match p.get("straighten") {
        None => true,
        Some(v) => v.as_bool().ok_or_else(|| EngineError::invalid("straighten", "true or false"))?,
    };
    // Each body tessellated to the tolerance given, or to a twentieth of the size (no coarser
    // than the volume meshers' default).
    let tolerance = super::hex::number(p, "tolerance")?;
    if tolerance.is_some_and(|t| t > MAX_TOLERANCE_OF_SIZE * size) {
        return Err(EngineError::Params(
            "`tolerance` must be at most a quarter of `size`: twice it is also how far bodies are stitched and imprinted, and a larger reach joins what the mesh keeps apart".into(),
        ));
    }
    // The remesher does not hold edge seeds yet: refuse them rather than ignore them.
    if let Some(seed) = s.model.seeds().iter().find(|seed| names.contains(&seed.on.body)) {
        return Err(EngineError::Mesh(fieldcraft_mesh::Error::Unsupported(format!(
            "not supported yet: mesh.shell does not honour edge seeds, and the {} is seeded; clear its seed (mesh.seed.clear) or mesh it with another mesher",
            seed.on
        ))));
    }
    let mut inputs: Vec<Input> = Vec::with_capacity(names.len());
    // Each body as meshed: split for blocks (quadrilaterals), else as the design has it.
    let mut shapes: Vec<fieldcraft_geometry::Shape> = Vec::with_capacity(names.len());
    let mut analytic = Vec::new();
    let mut largest = 0.0f64;
    let mut virtual_splits = 0usize;
    // Whether the lines of some body's blocks had further to run ([`MAX_LINE_ROUNDS`]).
    let mut lines_stopped = false;
    // The faces whose cuts into blocks the geometry refused.
    let mut uncut: Vec<String> = Vec::new();
    for name in &names {
        let shape = design.body(name).ok_or_else(|| super::hex::no_body(s, name))?;
        let tol = match tolerance {
            Some(t) => t,
            None => {
                // No finer than the kernel's minimum, which `shape_input` refuses below; when even
                // that is coarser than a quarter of the size, the reach invariant cannot hold.
                let diag = shape.size()?;
                let finest = fieldcraft_mesh::MIN_RELATIVE_TOLERANCE * diag;
                if finest > MAX_TOLERANCE_OF_SIZE * size {
                    return Err(EngineError::Params(format!(
                        "`size` is too small for body `{name}`: its finest tessellation ({:e} of its diagonal) is more than {MAX_TOLERANCE_OF_SIZE} of the size; mesh with a larger size",
                        fieldcraft_mesh::MIN_RELATIVE_TOLERANCE
                    )));
                }
                (TOLERANCE_OF_SIZE * size).min(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * diag).max(finest)
            }
        };
        largest = largest.max(tol);
        // A planar face with a right-angled hole and a round one is split between them, for
        // the fast method's quadrilaterals only: a submapped half and an O-grid half; the halves
        // keep its name. The field method's rows run through the whole face.
        let Blocked { shape, names: original, splits, unfinished, inner, whole } = match (options.kind, options.method) {
            (ShellKind::Quad4 | ShellKind::QuadDominant, QuadMethod::Fast) => {
                split_for_blocks(shape, tol, options.corner_angle, size, options.round_faces)?
            }
            _ => Blocked::not(shape),
        };
        virtual_splits += splits;
        let first = inputs.iter().map(|i: &Input| i.face_names.len()).sum::<usize>();
        options.inner_faces.extend(inner.into_iter().filter_map(|f| u32::try_from(first + f).ok()));
        lines_stopped |= unfinished;
        uncut.extend(whole.iter().map(|face| format!("`{face}` of body `{name}`")));
        let mut input = super::hex::shape_input(&shape, Some(tol)).map_err(|e| EngineError::context(format!("body `{name}`"), e))?;
        let mut surfaces = super::mesh::analytic_surfaces(&shape);
        surfaces.resize(input.face_names.len(), None);
        analytic.extend(surfaces);
        input.face_names = original;
        if splits > 0 {
            // A cut ends on the edges of the faces beside it, which have no point there: give them
            // one, or the stitching of the bodies below would move the cut's end to one of theirs.
            let reach = (CUT_END_WELDS * input.mesh.weld_distance).max(FINEST_STITCH * tol);
            input.mesh = fieldcraft_geometry::stitch::stitch_bodies(&input.mesh, reach)?.0;
        }
        inputs.push(input);
        shapes.push(shape);
    }
    // One surface of all the bodies, faces numbered across them.
    let mut soup = SurfaceMesh::default();
    let mut owner: Vec<(usize, u32)> = Vec::new();
    for (b, input) in inputs.iter().enumerate() {
        let (base, first_face) = (soup.positions.len() as u32, owner.len() as u32);
        let faces = input.face_names.len() as u32;
        if let Some(f) = input.mesh.tri_face.iter().find(|f| **f >= faces) {
            return Err(EngineError::Mesh(fieldcraft_mesh::Error::Failed(format!(
                "body `{}`: its tessellation tags a triangle with face {f} of {faces}",
                input.name
            ))));
        }
        soup.positions.extend(&input.mesh.positions);
        soup.triangles.extend(input.mesh.triangles.iter().map(|t| t.map(|v| v + base)));
        soup.tri_face.extend(input.mesh.tri_face.iter().map(|f| first_face + *f));
        soup.weld_distance = soup.weld_distance.max(input.mesh.weld_distance);
        owner.extend((0..faces).map(|f| (b, f)));
    }
    // Two bodies' chords of a shared curved edge lie up to a tolerance from the curve each: stitch
    // them within twice the largest.
    let (soup, stitched) =
        if inputs.len() > 1 { fieldcraft_geometry::stitch::stitch_bodies(&soup, 2.0 * largest)? } else { (soup, Default::default()) };
    let input = ShellInput {
        positions: &soup.positions,
        triangles: &soup.triangles,
        tri_face: &soup.tri_face,
        weld_distance: soup.weld_distance,
        analytic: &analytic,
        imprint_distance: 2.0 * largest,
    };
    // Second order and the corners on the geometry: the kernel's closest points on the bodies'
    // faces and edges. A tessellation's point lies within its body's tolerance of the geometry;
    // stitched bodies' within twice.
    let exact = ((options.order == 2 && options.project_midside) || options.project_corners).then(|| Exact {
        surfaces: shapes.iter().map(fieldcraft_geometry::Shape::exact_surfaces).collect(),
        shapes: &shapes,
        owner: &owner,
        reach: 2.0 * largest,
    });
    let exact = exact.as_ref().map(|e| e as &dyn ExactGeometry);
    let mesh = shell_mesh_on(&input, &options, exact)?;
    let measured = shell_quality(&mesh, size)?;

    // Replace the bodies' meshes (replace.rs); other bodies and the definitions stay.
    let cleared = super::replace::clear(&mut s.model, names.iter().map(String::as_str));
    // The elements with their kinds and faces: the quadrilaterals first, then the triangles (the
    // order of the mesh's curve edges), each with its corners and then, second order, its
    // mid-side nodes.
    let second = options.order == 2;
    let (quad_kind, tri_kind) = if second { (ElementKind::Quad8, ElementKind::Tri6) } else { (ElementKind::Quad4, ElementKind::Tri3) };
    let with_mids = |corners: &[u32], mids: Option<&[u32]>| -> Vec<u32> { corners.iter().chain(mids.into_iter().flatten()).copied().collect() };
    let elements: Vec<(ElementKind, Vec<u32>)> = mesh
        .quads
        .iter()
        .enumerate()
        .map(|(i, q)| (quad_kind, with_mids(q, mesh.quad_mids.get(i).map(|m| &m[..]))))
        .chain(mesh.triangles.iter().enumerate().map(|(i, t)| (tri_kind, with_mids(t, mesh.tri_mids.get(i).map(|m| &m[..])))))
        .collect();
    if let Some((k, _)) = elements.iter().find(|(k, nodes)| nodes.len() != k.node_count()) {
        return Err(EngineError::Mesh(fieldcraft_mesh::Error::Failed(format!("a {} element without all its nodes", k.name()))));
    }
    let element_count = elements.len();
    let element_face: Vec<u32> = mesh.quad_face.iter().chain(&mesh.tri_face).copied().collect();
    let kind = if mesh.quads.is_empty() { tri_kind } else { quad_kind };
    let (first_node, first_element) = super::fresh_labels(&s.model, mesh.points.len(), element_count)?;
    // The elements a mid-side node on the surface would fold, by label: the mesher numbers them
    // as `elements` does, the quadrilaterals first.
    let straightened: Vec<u32> =
        mesh.report.straightened_elements.iter().filter(|&&e| (e as usize) < element_count).map(|&e| first_element + e).collect();
    if !straighten && !straightened.is_empty() {
        return Err(EngineError::Mesh(fieldcraft_mesh::Error::Failed(format!(
            "{} elements would fold with their mid-side nodes on the surface (their Jacobian is not proven positive): {}; mesh finer, or let `straighten` keep those nodes on their chords",
            straightened.len(),
            listed_labels(&straightened)
        ))));
    }
    for (i, xyz) in mesh.points.iter().enumerate() {
        s.model.set_node(first_node + i as u32, *xyz)?;
    }
    let face_name = |g: u32| -> Option<(&str, &str)> {
        let &(b, f) = owner.get(g as usize)?;
        let input = inputs.get(b)?;
        Some((input.name.as_str(), input.face_names.get(f as usize)?.as_str()))
    };
    let mut face_tags: BTreeMap<u32, u32> = BTreeMap::new();
    let mut per_body: BTreeMap<&str, usize> = BTreeMap::new();
    for (i, ((element_kind, nodes), &g)) in elements.iter().zip(&element_face).enumerate() {
        let label = first_element + i as u32;
        s.model.set_element(label, *element_kind, nodes.iter().map(|v| first_node + v).collect())?;
        let Some((body, face)) = face_name(g) else { continue };
        *per_body.entry(body).or_default() += 1;
        let tag = match face_tags.get(&g) {
            Some(t) => *t,
            None => {
                let t = s.model.geometry_tag(&GeometryRef::face(body, face)?)?;
                face_tags.insert(g, t);
                t
            }
        };
        s.model.tag_element(label, tag)?;
    }
    // Element edges on curves, with the B-rep edge of the element's own body they lie on.
    let edge_names: Vec<Vec<String>> = inputs.iter().zip(&shapes).map(|(i, shape)| shape.edge_names(&i.mesh)).collect();
    let mut edge_tags: BTreeMap<(u32, usize), Option<u32>> = BTreeMap::new();
    for &(t, k, c) in &mesh.curve_edges {
        let Some(&g) = element_face.get(t as usize) else { continue };
        let Some(&(b, _)) = owner.get(g as usize) else { continue };
        // The cut between the halves of a face split for blocks lies inside that face.
        let named: std::collections::BTreeSet<Option<(&str, &str)>> =
            mesh.curves.get(c as usize).map(|curve| curve.faces.iter().map(|&h| face_name(h)).collect()).unwrap_or_default();
        if named.len() == 1 && mesh.curves.get(c as usize).is_some_and(|curve| curve.faces.len() == 2) {
            continue;
        }
        let tag = if let Some(t) = edge_tags.get(&(c, b)) {
            *t
        } else {
            let t = match (brep_edge(&mesh, c, b, &owner, &inputs, &edge_names, 2.0 * largest), inputs.get(b)) {
                (Some(name), Some(i)) => Some(s.model.geometry_tag(&GeometryRef::new(i.name.clone(), Entity::Edge(name))?)?),
                _ => None,
            };
            edge_tags.insert((c, b), t);
            t
        };
        if let Some(tag) = tag {
            s.model.tag_element_edge(first_element + t, k, tag)?;
        }
    }
    // The surface's free curves (one face along them), named by their B-rep edges: a slot where
    // another free curve runs beside it closer than an element (two faces meant to meet that do
    // not, a gap the mesh cannot span), else an open rim of the surface's outline.
    let free_curves: Vec<(u32, u32)> = mesh
        .curves
        .iter()
        .enumerate()
        .filter_map(|(c, curve)| Some((u32::try_from(c).ok()?, *curve.faces.as_slice().first().filter(|_| curve.faces.len() == 1)?)))
        .collect();
    // Beside along its length: its quarter, middle and three-quarter points all near one other
    // free curve (a neighbour on the outline meets it only at an end).
    let beside = |c: u32| {
        let Some(k) = mesh.curves.get(c as usize) else { return false };
        let n = k.points.len();
        let probes: Vec<[f64; 3]> = [n / 4, n / 2, 3 * n / 4].iter().filter_map(|&i| k.points.get(i).copied()).collect();
        !probes.is_empty()
            && free_curves.iter().any(|&(o, _)| {
                o != c && mesh.curves.get(o as usize).is_some_and(|other| probes.iter().all(|&p| polyline_distance(&other.points, p) <= size))
            })
    };
    let (mut free, mut slots): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    for &(c, g) in &free_curves {
        let Some(&(b, _)) = owner.get(g as usize) else { continue };
        let body = inputs.get(b).map_or("?", |i| i.name.as_str());
        let name = match brep_edge(&mesh, c, b, &owner, &inputs, &edge_names, 2.0 * largest) {
            Some(edge) => format!("`{edge}` of `{body}`"),
            None => format!("a curve of face `{}` of `{body}`", face_name(g).map_or("?", |(_, f)| f)),
        };
        if beside(c) {
            slots.push(name.clone());
        }
        free.push(name);
    }
    free.sort();
    free.dedup();
    slots.sort();
    slots.dedup();
    let listed = |names: &[String]| {
        let shown: Vec<&str> = names.iter().take(MAX_NAMED_FREE).map(String::as_str).collect();
        let more = names.len().saturating_sub(shown.len());
        format!("{}{}", shown.join(", "), if more > 0 { format!(" and {more} more") } else { String::new() })
    };
    let mut warnings: Vec<String> = Vec::new();
    if !uncut.is_empty() {
        warnings.push(format!("the geometry could not be cut into blocks on {}: meshed whole", listed(&uncut)));
    }
    if !slots.is_empty() {
        warnings.push(format!(
            "the mesh has slots: free edges along {}, each beside another, where faces were meant to meet and do not (check them with mesh.check.duplicates)",
            listed(&slots)
        ));
    } else if !free.is_empty() {
        warnings.push(format!("the mesh has {} free element edges, all on the surface's open rims: {}", mesh.report.free_edges, listed(&free)));
    }
    if !straightened.is_empty() {
        warnings.push(format!(
            "{} mid-side nodes stay on their chords, off the surface, where they would fold elements {}: mesh finer where the surface turns sharply",
            mesh.report.straightened,
            listed_labels(&straightened)
        ));
    }
    let (fallbacks, kept) = (mesh.report.corner_fallbacks, mesh.report.corners_kept);
    if fallbacks + kept > 0 {
        warnings.push(format!(
            "{} nodes along edges stay on the tessellation, off the exact edge: {fallbacks} the geometry kernel gave no point near for, {kept} that on the edge would fold an element",
            fallbacks + kept
        ));
    }
    let r = &mesh.report;
    let mut reply = json!({
        "kind": kind.name(),
        "order": options.order,
        "size": size,
        "nodes": mesh.points.len(),
        "elements": element_count,
        "first_node": first_node,
        "first_element": first_element,
        "bodies": names.iter().map(|n| json!({"body": n, "elements": per_body.get(n.as_str()).copied().unwrap_or(0)})).collect::<Vec<_>>(),
        "passes": r.passes,
        "splits": r.splits,
        "collapses": r.collapses,
        "flips": r.flips,
        "curves": r.curves,
        "corners": r.corners,
        "min_angle": r.min_angle,
        "max_angle": r.max_angle,
        "poor": r.poor,
        "recombined": r.recombined,
        "mapped": r.mapped,
        "submapped": r.submapped,
        "o_grids": r.o_grids,
        "field_faces": r.field_faces,
        "optimized": r.optimized,
        "quads": measured.quads,
        "triangles": measured.triangles,
        "quality": quality_reply(&measured),
        "free_edges": r.free_edges,
        "junction_edges": r.junction_edges,
        "imprinted": {"vertices": r.imprinted.vertices, "edges": r.imprinted.edges, "left": r.imprinted.left, "scanned": r.imprinted.scanned},
        "stitched": {"merged": stitched.merged, "split": stitched.split, "open_before": stitched.open_before, "open_after": stitched.open_after},
        "stopped": {"split": r.stopped.split, "collapse": r.stopped.collapse, "flip": r.stopped.flip, "delaunay": r.stopped.delaunay, "quality": r.stopped.quality, "slivers": r.stopped.slivers, "spacing": r.stopped.spacing, "lines": lines_stopped},
        "virtual_splits": virtual_splits,
        "straightened": r.straightened,
        "straightened_elements": straightened,
        "exact_fallbacks": r.exact_fallbacks,
        "corners_projected": r.corners_projected,
        "corner_fallbacks": r.corner_fallbacks,
        "corners_kept": r.corners_kept,
        "free_curves": free,
        "warnings": warnings,
    });
    if let Some(c) = &r.cleanup {
        reply["cleanup"] = json!({
            "operations": c.operations,
            "passes": c.passes,
            "irregular_before": c.irregular_before,
            "irregular_after": c.irregular_after,
            "worst_before": c.worst_before,
            "worst_after": c.worst_after,
            "stopped": c.stopped,
        });
    }
    if let Some(l) = &r.lattice {
        reply["field"] = json!({
            "lattice_points": l.lattice_points,
            "steiner_points": l.steiner_points,
            "faces": l.faces,
            "fallback_faces": l.fallback_faces,
            "singular_triangles": l.singular_triangles,
            "undivided_curves": r.undivided_curves,
            "merged_points": l.merged_points,
            "dropped_points": l.dropped_points,
            "filled_points": l.filled_points,
            "circumcentres": l.circumcentres,
            "centroids": l.centroids,
            "repaired": l.repaired,
            "flips": l.flips,
            "repair_stopped": l.repair_stopped,
            "moved": l.moved,
            "move_stopped": l.move_stopped,
            "leftover": {
                "singular": l.leftover.singular,
                "steiner": l.leftover.steiner,
                "merged": l.leftover.merged,
                "adjacent": l.leftover.adjacent,
                "other": l.leftover.other,
            },
            "sweeps": l.sweeps,
            "stopped": l.stopped,
            "backend": if l.device.is_some() { "gpu" } else { "cpu" },
            "device": l.device,
            "device_levels": l.device_levels,
        });
    }
    Ok(cleared.report(s, reply))
}

/// A body with its faces split into blocks ([`split_for_blocks`]).
struct Blocked {
    shape: fieldcraft_geometry::Shape,
    /// The faces' original names, by their index in `shape`: every piece keeps its face's.
    names: Vec<String>,
    /// The splits made.
    splits: usize,
    /// Whether the lines had further to run after [`MAX_LINE_ROUNDS`] or past [`MAX_BLOCK_CUTS`].
    unfinished: bool,
    /// The faces that are the inside of one between a wide and a narrow rim, cut where its rings stop.
    inner: Vec<usize>,
    /// The original names of the faces left whole because the geometry refused their cuts.
    whole: Vec<String>,
}

impl Blocked {
    /// `shape` with no face split.
    fn not(shape: &fieldcraft_geometry::Shape) -> Blocked {
        Blocked {
            shape: shape.clone(),
            names: shape.faces().iter().map(|f| f.name.clone()).collect(),
            splits: 0,
            unfinished: false,
            inner: Vec::new(),
            whole: Vec::new(),
        }
    }
}

/// What a split made, `None` where the geometry refuses it (a plane that does not cross the face, or a cut that is not
/// supported) or it takes more cuts than there is room for ([`BlockSplit::room`]). A cancellation, and a failure of the kernel, stay errors.
fn unless_refused<T>(made: Result<T>) -> Result<Option<T>> {
    match made {
        Ok(made) => Ok(Some(made)),
        Err(EngineError::Geometry(fieldcraft_geometry::Error::Invalid(_) | fieldcraft_geometry::Error::Unsupported(_))) => Ok(None),
        Err(EngineError::Mesh(fieldcraft_mesh::Error::Limit(_))) => Ok(None),
        Err(e) => Err(e),
    }
}

/// `shape` with each planar face that has four corners, a hole with four corners and a round
/// hole (a plate with a window and a bore) split between the two holes along a line of its
/// outline's frame, so the quadrilateral mesher can submap the window's half; then each face with
/// one round hole in four corners split round it by [`blocks::frame_cuts`], so the hole is an O-grid in
/// a square frame and the rest rectangles (each a face the mesher maps:
/// [`fieldcraft_mesh::shell`]). Each frame cut splits the whole face where all of them run from
/// side to side of it ([`blocks::Frame::across`]) and none would leave less than an element beside
/// a node the splits already hold or a line of the window's, so the rectangles' rows and columns
/// are straight across the face; else the later cuts split only the piece with the hole.
///
/// A cut the geometry refuses leaves its face whole, and named in the result; a cancellation or a failure of the kernel is
/// an error. The shape is tessellated within `tol` to read the faces' loops; corners
/// turn by more than `corner_angle` degrees, as the mesher finds them.
fn split_for_blocks(shape: &fieldcraft_geometry::Shape, tol: f64, corner_angle: f64, size: f64, round_faces: RoundFaces) -> Result<Blocked> {
    let mut whole: Vec<String> = Vec::new();
    let mut inner: Vec<usize> = Vec::new();
    let mut names: Vec<String> = shape.faces().iter().map(|f| f.name.clone()).collect();
    let mesh = shape.tessellate(tol)?;
    let surfaces = super::mesh::analytic_surfaces(shape);
    let mut out = shape.clone();
    let mut splits = 0;
    // By piece of a face split between a window and a bore: the window's corners.
    let mut windows: BTreeMap<usize, Vec<P3>> = BTreeMap::new();
    for (f, name) in shape.faces().iter().map(|f| f.name.clone()).enumerate() {
        let Ok(tag) = u32::try_from(f) else { break };
        let Some(Some(AnalyticSurface::Plane { normal, .. })) = surfaces.get(f) else { continue };
        let Some(loops) = face_loops(&mesh, tag, corner_angle) else { continue };
        let Some((point, along)) = blocks::block_cut(&loops, *normal) else { continue };
        let b = out.faces().len();
        let split = free_split_name(out.faces().iter().map(|x| x.name.as_str()), format!("blocks{f}"));
        out = out.split_face(&split, &name, point, along)?;
        if out.faces().len() > b {
            names.push(name);
            splits += 1;
            let window: Vec<P3> = loops.corners.iter().skip(1).flatten().copied().collect();
            windows.extend([(f, window.clone()), (b, window)]);
        }
    }
    // Each face with one round hole in a four-cornered outline: a square frame round the hole,
    // its O-grid inside and rectangles round it.
    let mesh = out.tessellate(tol)?;
    let surfaces = super::mesh::analytic_surfaces(&out);
    // The hole walls already split round a frame (a through hole's wall is round both ends').
    let mut walls: BTreeSet<usize> = BTreeSet::new();
    // Where the lines of the frame cuts so far meet their faces' outlines.
    let mut ends: Vec<P3> = Vec::new();
    let faces: Vec<Option<blocks::FaceLoops>> =
        (0..surfaces.len().min(out.faces().len())).map(|f| face_loops(&mesh, u32::try_from(f).ok()?, corner_angle)).collect();
    let weld = 2.0 * mesh.weld_distance;
    // Faces with holes in blocks right across them: the planes first, whose O-grids a wall between
    // two of them takes its lines from.
    let mut plans: BTreeMap<usize, HoleBlocks> = BTreeMap::new();
    let planar = |f: usize| matches!(surfaces.get(f), Some(Some(AnalyticSurface::Plane { .. })));
    let order: Vec<usize> = (0..faces.len()).filter(|&f| planar(f)).chain((0..faces.len()).filter(|&f| !planar(f))).collect();
    let apart = |a: P3, b: P3| {
        let d = dot3(sub3(a, b), sub3(a, b)).sqrt();
        d <= weld || d > size
    };
    // Faces of revolution with shaped rims: rings and generators.
    let mut done: BTreeSet<usize> = BTreeSet::new();
    let (revolved, mut unfinished) = revolved_blocks(&faces, &surfaces, size, tol, round_faces.rings_to());
    for turned in revolved {
        // One of too many cuts is meshed as it is.
        if turned.cuts.len() > MAX_BLOCK_CUTS {
            unfinished = true;
            continue;
        }
        let mut split = BlockSplit::of(&out, &names, MAX_SPLITS.saturating_sub(splits));
        // A face its cuts do not divide keeps its shape, and is meshed as it is.
        let made = split.make(turned.face, &turned.cuts).and_then(|()| split.made(&out));
        let Some((shape, face_names, made)) = unless_refused(made)? else {
            whole.extend(names.get(turned.face).cloned());
            continue;
        };
        // The first cut's new piece comes after the faces there were.
        inner.extend(turned.inner.then_some(out.faces().len()));
        (out, names) = (shape, face_names);
        splits += made;
        done.insert(turned.face);
    }
    // The other faces between a wide and a narrow rim, whose rings stop part of the way in.
    if let Some(to) = round_faces.rings_to().filter(|to| *to < 1.0) {
        for (f, (loops, surface)) in faces.iter().zip(&surfaces).enumerate() {
            let (Some(loops), Some(surface)) = (loops, surface) else { continue };
            if done.contains(&f) || windows.contains_key(&f) {
                continue;
            }
            let Some(cut) = ring_cut(loops, surface, size, tol, STEEP_BAND, to) else { continue };
            let mut split = BlockSplit::of(&out, &names, MAX_SPLITS.saturating_sub(splits));
            let Some((shape, face_names, made)) = unless_refused(split.make(f, &[cut]).and_then(|()| split.made(&out)))? else {
                whole.extend(names.get(f).cloned());
                continue;
            };
            inner.push(out.faces().len());
            (out, names) = (shape, face_names);
            splits += made;
            done.insert(f);
        }
    }
    for f in order {
        let (Some(Some(loops)), Some(Some(surface))) = (faces.get(f), surfaces.get(f)) else { continue };
        if done.contains(&f) || loops.loops.len() < 2 || windows.contains_key(&f) {
            continue;
        }
        let others: Vec<&HoleBlocks> = plans.values().collect();
        let held: Vec<P3> = others.iter().flat_map(|o| o.ends.iter().copied()).collect();
        let Some(blocks) = hole_blocks(loops, surface, size, tol, &others, &held, Frame::Radii(blocks::FRAME_RADII)) else { continue };
        // Not where a line would end within an element of a node another face's cut holds on
        // this face's edge.
        // Nor one of too many cuts, before its lines run on over the faces beside.
        if blocks.cuts.len() > MAX_BLOCK_CUTS {
            unfinished = true;
        } else if held.iter().filter(|p| blocks.on_surface(**p, tol)).all(|p| blocks.ends.iter().all(|e| apart(*p, *e))) {
            plans.insert(f, blocks);
        }
    }
    // A hole that opens on another's wall has a box as wide as that one's, where they meet round an
    // edge of the body: the walls carry one count from the one to the other. Each such face, and
    // the plane faces of the bores its holes open on.
    let crossing: Vec<(usize, BTreeSet<usize>)> = plans
        .iter()
        .filter(|(f, _)| planar(**f))
        .filter_map(|(&f, blocks)| {
            let bores = plans.iter().filter(|(g, wall)| !planar(**g) && blocks.holes.iter().any(|h| wall.holes.iter().any(|w| h.opens_as(w, tol))));
            let crossed: BTreeSet<usize> = bores
                .filter_map(|(_, wall)| wall.axis().zip(wall.rims.first().map(|r| r.radius)))
                .flat_map(|(axis, radius)| {
                    plans.iter().filter(move |(g, b)| **g != f && planar(**g) && b.holes.iter().any(|h| h.on_axis(axis, radius, tol)))
                })
                .map(|(&g, _)| g)
                .collect();
            (!crossed.is_empty()).then_some((f, crossed))
        })
        .collect();
    let mut again = |f: usize, others: &[usize], held: &[usize], frame: Frame| {
        let others: Vec<&HoleBlocks> = others.iter().filter_map(|g| plans.get(g)).collect();
        let held: Vec<P3> = held.iter().filter_map(|g| plans.get(g)).flat_map(|b| b.ends.iter().copied()).collect();
        if let (Some(Some(loops)), Some(Some(surface))) = (faces.get(f), surfaces.get(f))
            && let Some(blocks) = hole_blocks(loops, surface, size, tol, &others, &held, frame)
        {
            if blocks.cuts.len() <= MAX_BLOCK_CUTS {
                plans.insert(f, blocks);
            } else {
                unfinished = true;
            }
        }
    };
    let mut narrowed: Vec<usize> = Vec::new();
    for g in crossing.iter().flat_map(|(_, crossed)| crossed.iter().copied()) {
        // Not one whose own holes open on another bore: it takes that one's width.
        if !narrowed.contains(&g) && crossing.iter().all(|(f, _)| *f != g) {
            again(g, &narrowed, &[], Frame::Radii(CROSSED_RADII));
            narrowed.push(g);
        }
    }
    for (f, crossed) in &crossing {
        again(*f, &[], &crossed.iter().copied().collect::<Vec<_>>(), Frame::Held);
    }
    // The lines run on over the plane faces beside, from edge to edge, until none ends on an edge
    // it is not taken on from: round a block and back in as many faces as it has sides.
    let mut beside: BTreeMap<usize, HoleBlocks> = plans.clone();
    if !plans.is_empty() {
        for (f, loops) in faces.iter().enumerate() {
            if let (Some(loops), Some(Some(surface)), false) = (loops, surfaces.get(f), windows.contains_key(&f))
                && let Some(plain) = plain_blocks(loops, surface, tol)
            {
                beside.insert(f, plain);
            }
        }
    }
    // The round after the last only looks whether a line would run on.
    for round in 0..=MAX_LINE_ROUNDS {
        let mut changed = false;
        for f in beside.keys().copied().collect::<Vec<_>>() {
            let held: Vec<P3> = beside.iter().filter(|(g, _)| **g != f).flat_map(|(_, b)| b.ends.iter().copied()).collect();
            let (Some(Some(loops)), Some(blocks)) = (faces.get(f), beside.get(&f)) else { continue };
            let more = blocks.with_held(loops, &held, size, tol);
            if more.cuts.len() == blocks.cuts.len() {
                continue;
            }
            if round == MAX_LINE_ROUNDS || more.cuts.len() > MAX_BLOCK_CUTS {
                unfinished = true;
            } else {
                changed = true;
                beside.insert(f, more);
            }
        }
        if !changed {
            break;
        }
    }
    for (&f, blocks) in beside.iter().filter(|(_, b)| !b.cuts.is_empty()) {
        if done.contains(&f) || walls.contains(&f) || blocks.cuts.len() > MAX_BLOCK_CUTS {
            continue;
        }
        let mut split = BlockSplit::of(&out, &names, MAX_SPLITS.saturating_sub(splits));
        let mut cut = split.make(f, &blocks.cuts);
        // The lines along an axis run on over the faces of revolution that share the rims they
        // end on: a tube's end faces, and through them its bore, unless those have blocks of
        // their own.
        let mut round = BTreeSet::from([f]);
        let mut met = blocks.ends.clone();
        let mut rims: Vec<Rim> = blocks.rims.clone();
        while let Some((origin, axis)) = blocks.axis()
            && let Some((g, more)) = faces.iter().enumerate().find_map(|(g, l)| {
                let free = !round.contains(&g) && !done.contains(&g) && !walls.contains(&g) && !beside.contains_key(&g);
                let l = l.as_ref().filter(|l| l.loops.len() == 2 && free)?;
                let own = blocks.rims_of(l, tol).filter(|own| !planar(g) || takes_radii(own))?;
                let lines = rims.iter().find(|r| own.iter().any(|a| (a.0 - r.height).abs() <= tol && (a.1 - r.radius).abs() <= tol))?.lines.clone();
                Some((g, own.into_iter().map(|(height, radius)| Rim { height, radius, lines: lines.clone() }).collect::<Vec<_>>()))
            })
        {
            if let Some(rim) = more.first() {
                cut = cut.and_then(|()| split.make(g, &sector_cuts(0, origin, axis, &rim.lines)));
            }
            for r in &more {
                met.extend(r.lines.iter().map(|d| [0, 1, 2].map(|k| origin[k] + r.height * axis[k] + r.radius * d[k])));
            }
            round.insert(g);
            rims.extend(more);
        }
        let mut quartered = walls.clone();
        quartered.extend(&round);
        for hole in &blocks.holes {
            if let Some(corners) = &hole.corners
                && let Some(g) = hole_wall((&surfaces, &faces), &quartered, (hole.centre, hole.radius, hole.normal), tol)
            {
                quartered.insert(g);
                cut = cut.and_then(|()| split.make(g, &sector_cuts(0, hole.centre, hole.normal, corners)));
            }
        }
        // A cut the geometry refuses, or more cuts than are left, leaves the face, and those cut with it, whole.
        let Some((shape, faces_names, made)) = unless_refused(cut.and_then(|()| split.made(&out)))? else {
            whole.extend(round.iter().filter_map(|g| names.get(*g).cloned()));
            continue;
        };
        (out, names) = (shape, faces_names);
        splits += made;
        walls = quartered;
        done.extend(round);
        ends.extend(met);
    }
    for f in 0..faces.len() {
        let Some(Some(AnalyticSurface::Plane { normal, .. })) = surfaces.get(f) else { continue };
        // Past the cap the faces left go to the free mesher whole.
        if done.contains(&f) || splits + FRAME_CUTS > MAX_SPLITS {
            continue;
        }
        let Some(loops) = faces.get(f).and_then(Option::as_ref) else { continue };
        let Some(frame) = blocks::frame_cuts(loops, *normal, size) else { continue };
        let original = names.get(f).cloned().unwrap_or_default();
        let cut_ends = |cuts: &[(P3, P3, bool)]| -> Vec<P3> {
            cuts.iter().flat_map(|&(point, normal, _)| blocks::chord(loops, frame.normal, point, normal)).flatten().collect()
        };
        // The cuts along the first side split the pieces beside the frame too, unless one would
        // end within an element of a node another face's cut holds on this face's outline, or
        // run on into the window's half within an element of a line of its lattice.
        let apart = |d: f64| d <= 2.0 * mesh.weld_distance || d > size;
        let across = frame.across.filter(|&first| {
            let later = frame.cuts.get(first..).unwrap_or_default();
            let held: Vec<P3> = ends.iter().copied().filter(|p| dot3(sub3(*p, frame.centre), frame.normal).abs() <= tol).collect();
            cut_ends(later).iter().all(|e| held.iter().all(|p| apart(dot3(sub3(*e, *p), sub3(*e, *p)).sqrt())))
                && windows.get(&f).into_iter().flatten().all(|c| later.iter().all(|&(point, normal, _)| apart(dot3(sub3(*c, point), normal).abs())))
        });
        ends.extend(cut_ends(&frame.cuts));
        // The pieces the next cut splits, the one with the hole first: that one alone, until the
        // first cut across takes in those the cuts before it left beside the frame.
        let mut level = vec![f];
        let mut beside: Vec<usize> = Vec::new();
        for (k, &(point, normal, positive)) in frame.cuts.iter().enumerate() {
            if across == Some(k) {
                level.append(&mut beside);
            }
            for (j, at) in level.iter_mut().enumerate() {
                let Some(piece) = out.faces().get(*at).map(|face| face.name.clone()) else { continue };
                let b = out.faces().len();
                let split = free_split_name(out.faces().iter().map(|x| x.name.as_str()), format!("frame{f}-{k}-{j}"));
                out = out.split_face(&split, &piece, point, normal)?;
                if out.faces().len() > b {
                    names.push(original.clone());
                    splits += 1;
                    // The side of the cut towards the hole is split on.
                    beside.push(if positive { std::mem::replace(at, b) } else { b });
                }
            }
        }
        // The hole's wall, a cylinder round it, split along the frame's diagonals: four mapped
        // quarters between the rims, so the O-grids at its two ends, which meet it there, divide
        // its rims alike and its quadrilaterals run straight between them.
        if let Some(diagonals) = frame.diagonals
            && let Some(g) = hole_wall((&surfaces, &faces), &walls, (frame.centre, frame.radius, frame.normal), tol)
        {
            walls.insert(g);
            let mut split = BlockSplit::of(&out, &names, MAX_SPLITS.saturating_sub(splits));
            let [d1, d2] = diagonals;
            split.make(g, &sector_cuts(0, frame.centre, frame.normal, &[d1, d2, d1.map(|c| -c), d2.map(|c| -c)]))?;
            let made;
            (out, names, made) = split.made(&out)?;
            splits += made;
        }
    }
    Ok(Blocked { shape: out, names, splits, unfinished, inner, whole })
}

type P3 = [f64; 3];

/// The most cuts one framed hole takes: its four lines, the later two through up to three pieces each, and three for the
/// quarters of its wall.
const FRAME_CUTS: usize = 2 + 2 * 3 + 3;

/// `name`, or it with as many `+` after it as make it new: no face of `faces` is a piece of a split of that name, the
/// user's included.
fn free_split_name<'a>(faces: impl Iterator<Item = &'a str> + Clone, mut name: String) -> String {
    let taken =
        |name: &str| faces.clone().any(|f| f.strip_prefix("split:").and_then(|f| f.strip_suffix(":a").or(f.strip_suffix(":b"))) == Some(name));
    while taken(&name) {
        name.push('+');
    }
    name
}

/// The wall of a round hole (its centre, radius and axis): the cylinder of `surfaces` round it not
/// in `walls` yet, without holes of its own (its loops in `faces`), one of whose rims is the hole's
/// edge (another bore on the same axis has its own).
fn hole_wall(
    (surfaces, faces): (&[Option<AnalyticSurface>], &[Option<blocks::FaceLoops>]),
    walls: &BTreeSet<usize>,
    (centre, radius, normal): (P3, f64, P3),
    tol: f64,
) -> Option<usize> {
    (0..surfaces.len()).find(|&g| {
        !walls.contains(&g)
            && faces.get(g).and_then(Option::as_ref).is_some_and(|l| {
                l.loops.len() == 2
                    && l.loops.iter().any(|rim| {
                        let heights = || rim.iter().map(|&p| dot3(sub3(p, centre), normal));
                        heights().fold(f64::INFINITY, f64::min) <= 2.0 * tol && heights().fold(f64::NEG_INFINITY, f64::max) >= -2.0 * tol
                    })
            })
            && matches!(surfaces.get(g), Some(Some(AnalyticSurface::Cylinder { origin, axis, radius: r }))
            if unit3(*axis).is_some_and(|a| {
                let across = cross3(a, normal);
                let off = sub3(centre, *origin);
                let along = dot3(off, a);
                let gap = sub3(off, a.map(|c| c * along));
                dot3(across, across).sqrt() <= f64::EPSILON.sqrt() && dot3(gap, gap).sqrt() <= 2.0 * tol && (r - radius).abs() <= 2.0 * tol
            }))
    })
}

/// Splits of a shape's faces into blocks ([`fieldcraft_mesh::shell::hole_blocks`]), made together
/// ([`BlockSplit::made`]) as each tessellates the body.
struct BlockSplit {
    /// The faces' names in the shape and their original ones, by index, as the splits leave them.
    faces: Vec<String>,
    names: Vec<String>,
    splits: Vec<PlaneSplit>,
    /// How many splits there may be: a body takes [`MAX_SPLITS`] in all, as a design does.
    room: usize,
}

impl BlockSplit {
    /// No splits yet of `shape`, whose faces' original names are `names`, and at most `room` to come.
    fn of(shape: &fieldcraft_geometry::Shape, names: &[String], room: usize) -> BlockSplit {
        BlockSplit { faces: shape.faces().iter().map(|f| f.name.clone()).collect(), names: names.to_vec(), splits: Vec::new(), room }
    }

    /// `shape` with the splits made, its faces' original names and how many splits there are.
    fn made(self, shape: &fieldcraft_geometry::Shape) -> Result<(fieldcraft_geometry::Shape, Vec<String>, usize)> {
        Ok((shape.split_faces(&self.splits)?, self.names, self.splits.len()))
    }

    /// Split face `f` by `cuts`, whose pieces are numbered from the face itself.
    fn make(&mut self, f: usize, cuts: &[Cut]) -> Result<()> {
        let missing = || EngineError::Mesh(fieldcraft_mesh::Error::Failed("a face to split into blocks is not there".into()));
        let mut pieces = vec![f];
        for cut in cuts {
            let (Some(&piece), Some((&(point, normal), within))) = (pieces.get(cut.piece), cut.planes.split_first()) else { return Err(missing()) };
            if self.splits.len() >= self.room {
                return Err(EngineError::Mesh(fieldcraft_mesh::Error::Limit(format!(
                    "more than {MAX_SPLITS} splits of the body's faces into blocks"
                ))));
            }
            let b = self.faces.len();
            let name = free_split_name(self.faces.iter().map(String::as_str), format!("holes{b}"));
            let face = self.faces.get_mut(piece).ok_or_else(missing)?;
            let face = std::mem::replace(face, format!("split:{name}:a"));
            self.faces.push(format!("split:{name}:b"));
            self.names.push(self.names.get(piece).cloned().unwrap_or_default());
            self.splits.push(PlaneSplit { name, face, point, normal, within: within.to_vec() });
            pieces.push(b);
        }
        Ok(())
    }
}

fn cross3(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn sub3(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot3(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit3(a: P3) -> Option<P3> {
    let l = dot3(a, a).sqrt();
    (l > 0.0).then(|| a.map(|c| c / l))
}

/// The loops of face `tag` of `mesh` ([`blocks::FaceLoops`]): its triangles' edges whose reverse
/// is not one of them, chained, with their corners where they turn by more than `corner_angle`
/// degrees; `None` where two loops touch at a vertex.
fn face_loops(mesh: &SurfaceMesh, tag: u32, corner_angle: f64) -> Option<blocks::FaceLoops> {
    let at = |v: u32| mesh.positions.get(v as usize).copied();
    let mut directed: std::collections::BTreeSet<(u32, u32)> = std::collections::BTreeSet::new();
    for (t, _) in mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, g)| **g == tag) {
        directed.extend([(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]);
    }
    let mut next: BTreeMap<u32, u32> = BTreeMap::new();
    for &(a, b) in &directed {
        if !directed.contains(&(b, a)) && next.insert(a, b).is_some() {
            return None;
        }
    }
    let mut loops: Vec<Vec<P3>> = Vec::new();
    let mut seen: std::collections::BTreeSet<u32> = std::collections::BTreeSet::new();
    for &start in next.keys() {
        if !seen.insert(start) {
            continue;
        }
        let mut cycle = vec![at(start)?];
        let mut v = start;
        for _ in 0..next.len() {
            v = *next.get(&v)?;
            if v == start {
                break;
            }
            seen.insert(v);
            cycle.push(at(v)?);
        }
        loops.push(cycle);
    }
    Some(blocks::FaceLoops::of(loops, libm::cos(corner_angle.to_radians())))
}

/// The bodies' exact geometry for a second-order mesh's mid-side nodes ([`ExactGeometry`]): the
/// kernel's closest points on their faces (`surfaces`, one per body) and edges
/// (`fieldcraft_geometry::Shape`), the mesher's faces numbered across the bodies as `owner` says.
/// A refusal is no answer, which the mesher counts.
struct Exact<'a> {
    surfaces: Vec<fieldcraft_geometry::exact::ExactFaces>,
    shapes: &'a [fieldcraft_geometry::Shape],
    owner: &'a [(usize, u32)],
    reach: f64,
}

impl Exact<'_> {
    /// The point of the mesher's face `face`'s exact surface nearest `p`.
    fn on_face(&self, face: u32, p: [f64; 3]) -> Option<[f64; 3]> {
        let &(b, f) = self.owner.get(face as usize)?;
        self.surfaces.get(b)?.closest(f, p)
    }
}

impl ExactGeometry for Exact<'_> {
    fn face_points(&self, face: u32, points: &[[f64; 3]]) -> Vec<Option<[f64; 3]>> {
        let has = self.owner.get(face as usize).and_then(|&(b, f)| self.surfaces.get(b).map(|s| s.has(f)));
        if has != Some(true) {
            return Vec::new();
        }
        points.iter().map(|&p| self.on_face(face, p)).collect()
    }

    fn curve_point(&self, curve: &fieldcraft_mesh::shell::Curve, p: [f64; 3]) -> Option<[f64; 3]> {
        // The body of the curve's first face: stitched bodies share the edge within the reach.
        let &first_face = curve.faces.iter().find(|&&f| self.owner.get(f as usize).is_some())?;
        let &(b, f) = self.owner.get(first_face as usize)?;
        let shape = self.shapes.get(b)?;
        // A curve between pieces of one B-rep face (split along a plane for blocks) lies on no
        // B-rep edge but on that face: its point on the face's exact surface.
        let first = shape.brep_face(f as usize);
        let brep = |g: u32| self.owner.get(g as usize).filter(|(gb, _)| *gb == b).and_then(|&(_, g)| shape.brep_face(g as usize));
        if first.is_some() && curve.faces.len() > 1 && curve.faces.iter().all(|&g| brep(g) == first) {
            return self.on_face(first_face, p);
        }
        shape.closest_edge_point(p).ok().flatten()
    }

    fn reach(&self) -> f64 {
        self.reach
    }
}

/// Element labels for a message: the first [`MAX_NAMED_FREE`], then how many more.
fn listed_labels(labels: &[u32]) -> String {
    let shown: Vec<String> = labels.iter().take(MAX_NAMED_FREE).map(u32::to_string).collect();
    let more = labels.len().saturating_sub(shown.len());
    format!("{}{}", shown.join(", "), if more > 0 { format!(" and {more} more") } else { String::new() })
}

/// The reply's `quality`: the spreads, the interior and regular vertices with d4, and τ.
fn quality_reply(q: &ShellQuality) -> Value {
    json!({
        "corner_angle": spread(q.corner_angle),
        "scaled_jacobian": spread(q.scaled_jacobian),
        "warp": spread(q.warp),
        "eta": spread(q.eta),
        "interior_vertices": q.interior_vertices,
        "regular_vertices": q.regular_vertices,
        "d4": q.d4,
        "edges": q.edges,
        "efficiency": q.efficiency,
    })
}

/// A spread as `{min, mean, p1, p5, p50, p95, p99, max}` ([`fieldcraft_mesh::shell::PERCENTILES`]),
/// or null.
fn spread(s: Option<Spread>) -> Value {
    s.map_or(Value::Null, |s| {
        let [p1, p5, p50, p95, p99] = s.percentiles;
        json!({"min": s.min, "mean": s.mean, "p1": p1, "p5": p5, "p50": p50, "p95": p95, "p99": p99, "max": s.max})
    })
}

/// The name of body `b`'s B-rep edge that curve `c` of the shell mesh lies on: an edge bounding
/// exactly the body's faces along the curve whose polyline passes within `reach` of the curve's
/// middle point, the nearest when several do. A curve on no such edge (a free edge imprinted inside
/// a face) gets none.
fn brep_edge(
    mesh: &fieldcraft_mesh::shell::ShellMesh,
    c: u32,
    b: usize,
    owner: &[(usize, u32)],
    inputs: &[Input],
    names: &[Vec<String>],
    reach: f64,
) -> Option<String> {
    let curve = mesh.curves.get(c as usize)?;
    let mut faces: Vec<u32> = curve.faces.iter().filter_map(|g| owner.get(*g as usize)).filter(|(ob, _)| *ob == b).map(|(_, f)| *f).collect();
    faces.sort_unstable();
    faces.dedup();
    let input = inputs.get(b)?;
    let middle = *curve.points.get(curve.points.len() / 2)?;
    input
        .mesh
        .edge_faces
        .iter()
        .enumerate()
        .filter(|(_, ef)| {
            let mut ef = (*ef).clone();
            ef.sort_unstable();
            ef.dedup();
            ef == faces
        })
        .filter_map(|(e, _)| Some((polyline_distance(input.mesh.edges.get(e)?, middle), names.get(b)?.get(e)?.clone())))
        .filter(|(d, _)| *d <= reach)
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .map(|x| x.1)
}

/// The distance from `p` to the polyline `pts` (to its point when it has one; infinite when empty).
fn polyline_distance(pts: &[[f64; 3]], p: [f64; 3]) -> f64 {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let to_point = |a: [f64; 3]| dot(sub(p, a), sub(p, a)).sqrt();
    let mut best = pts.first().map_or(f64::INFINITY, |a| to_point(*a));
    for w in pts.windows(2) {
        let &[a, b] = w else { continue };
        let (ab, ap) = (sub(b, a), sub(p, a));
        let len2 = dot(ab, ab);
        let t = if len2 > 0.0 { (dot(ap, ab) / len2).clamp(0.0, 1.0) } else { 0.0 };
        best = best.min(to_point([a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]]));
    }
    best
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use fieldcraft_mesh::shell::blocks;
    use fieldcraft_mesh::shell::hole_blocks::Cut;
    use fieldcraft_mesh::tet::geometry::AnalyticSurface;
    use serde_json::json;

    use super::{TOLERANCE_OF_SIZE, unless_refused};
    use crate::{EngineError, Session};

    /// An open cylinder (r 100, h 300) standing on a 300 × 300 patch at z = 0, as two surface
    /// bodies: the cylinder's bottom rim lies inside the patch, on none of its edges.
    fn cup() -> (crate::tests::TempDir, Session) {
        design(json!([
            {"command": "sketch.create", "params": {"plane": "XY"}},
            {"command": "sketch.circle.center", "params": {"center": [0, 0], "radius": 100}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.extrude", "params": {"distance": "300 mm"}},
            {"command": "sketch.create", "params": {"plane": "XY"}},
            {"command": "sketch.rectangle.two_point", "params": {"p0": [-150, -150], "p1": [150, 150]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.patch", "params": {}},
        ]))
    }

    /// The design SolidCraft's `commands` build, opened.
    fn design(commands: serde_json::Value) -> (crate::tests::TempDir, Session) {
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, s)
    }

    fn bodies(s: &Session) -> Vec<String> {
        s.design.as_deref().unwrap().bodies.iter().map(|b| b.name.clone()).collect()
    }

    #[test]
    fn surface_bodies_get_one_conforming_shell_mesh_that_sections_and_solves() {
        let (_dir, mut s) = cup();
        let names = bodies(&s);
        assert_eq!(names.len(), 2, "{names:?}");
        let r = s.execute("mesh.shell", &json!({"size": 20})).unwrap();
        assert_eq!(r["kind"], "tri3");
        let elements = r["elements"].as_u64().unwrap();
        // The cylinder (188 500 mm²) and the patch (90 000 mm²) at about 173 mm² per triangle.
        assert!((1200..=2400).contains(&elements), "{r}");
        assert!(r["bodies"].as_array().unwrap().iter().all(|b| b["elements"].as_u64().unwrap() > 100), "{r}");
        // The rim is imprinted on the patch: a junction all round, nothing left free there.
        assert!(r["imprinted"]["edges"].as_u64().unwrap() > 0 && r["imprinted"]["left"] == 0, "{r}");
        assert!(r["min_angle"].as_f64().unwrap() > 15.0, "{r}");
        // Its quality (#1397): triangles only, so no quadrilateral measures; edges near the size.
        assert_eq!((r["quads"].as_u64(), r["triangles"].as_u64()), (Some(0), Some(elements)), "{r}");
        let q = &r["quality"];
        assert_eq!(q["corner_angle"]["min"], r["min_angle"], "{r}");
        assert_eq!(q["corner_angle"]["max"], r["max_angle"], "{r}");
        assert!(q["warp"].is_null() && q["scaled_jacobian"].is_null() && q["eta"].is_null() && q["d4"].is_null(), "{r}");
        let tau = q["efficiency"].as_f64().unwrap();
        assert!(tau > 0.75 && tau <= 1.0, "{r}");
        let order: Vec<f64> = ["min", "p1", "p5", "p50", "p95", "p99", "max"].iter().map(|k| q["corner_angle"][k].as_f64().unwrap()).collect();
        assert!(order.windows(2).all(|w| w[0] <= w[1]), "{r}");
        let uses = {
            let mut u = std::collections::BTreeMap::new();
            for e in s.model.elements().values() {
                for k in 0..3 {
                    let (a, b) = (e.nodes[k], e.nodes[(k + 1) % 3]);
                    *u.entry((a.min(b), a.max(b))).or_insert(0) += 1;
                }
            }
            u
        };
        let junction: f64 = uses
            .iter()
            .filter(|(_, n)| **n == 3)
            .map(|((a, b), _)| {
                let (p, q) = (s.model.nodes()[a].xyz, s.model.nodes()[b].xyz);
                (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt()
            })
            .sum();
        // The rim, 2π · 100 mm, in metres (the model is SI), less the chords' shortfall.
        assert!((junction - std::f64::consts::TAU * 0.1).abs() < 0.002, "junction {junction} m");
        // A whole-body set, a shell section and a check.
        let members: Vec<_> = names.iter().map(|b| json!({"body": b})).collect();
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}),
        )
        .unwrap();
        s.execute("model.set.create", &json!({"name": "all", "geometry": members})).unwrap();
        s.execute("model.section.create", &json!({"name": "t3", "set": "all", "material": "Steel", "kind": {"type": "shell", "thickness": 3}}))
            .unwrap();
        let check = s.execute("model.check", &json!({})).unwrap();
        let errors: Vec<&serde_json::Value> = check["findings"].as_array().into_iter().flatten().filter(|f| f["severity"] == "error").collect();
        assert!(errors.iter().all(|f| !f.to_string().contains("no section")), "{check}");
        // Element edges on the patch's outline carry its B-rep edges: a set of them resolves.
        let patch = names
            .iter()
            .find(|n| {
                s.model.body_elements(n).len() < 1000
                    && s.design.as_deref().unwrap().body(n).is_some_and(|b| {
                        b.faces().len() == 1
                            && b.face_surfaces().unwrap().first().is_some_and(|f| matches!(f, Some(fieldcraft_geometry::FaceSurface::Plane { .. })))
                    })
            })
            .unwrap();
        let shape = s.design.as_deref().unwrap().body(patch).unwrap();
        let edge = shape.edges().unwrap().into_iter().next().unwrap().name;
        s.execute("model.set.create", &json!({"name": "side", "geometry": [{"body": patch, "edge": edge}]})).unwrap();
        let side = s.execute("model.set.resolve", &json!({"name": "side"})).unwrap();
        assert!(side["nodes"]["count"].as_u64().unwrap() >= 10, "{side}");
    }

    /// An open cylinder (r 100, h 300) and a disc closing its bottom, two surface bodies sharing
    /// the rim circle. The disc's rim is three 120° arcs: the kernel samples each arc on its own,
    /// so its points are not the cylinder's (a full circle sampled evenly), and the two bodies
    /// meet along the rim only once stitched.
    #[test]
    fn bodies_sharing_a_curved_edge_are_stitched_and_conform_along_it() {
        let h = 100.0 * 3f64.sqrt() / 2.0;
        let commands = json!([
            {"command": "sketch.create", "params": {"plane": "XY"}},
            {"command": "sketch.circle.center", "params": {"center": [0, 0], "radius": 100}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.extrude", "params": {"distance": "300 mm"}},
            {"command": "sketch.create", "params": {"plane": "XY"}},
            {"command": "sketch.arc.three_point", "params": {"start": [100, 0], "end": [-50, h], "through": [50, h]}},
            {"command": "sketch.arc.three_point", "params": {"start": [-50, h], "end": [-50, -h], "through": [-100, 0]}},
            {"command": "sketch.arc.three_point", "params": {"start": [-50, -h], "end": [100, 0], "through": [50, -h]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.patch", "params": {}},
        ]);
        let (_dir, mut s) = design(commands);
        let names = bodies(&s);
        assert_eq!(names.len(), 2, "{names:?}");
        let r = s.execute("mesh.shell", &json!({"size": 20})).unwrap();
        // The two samplings of the rim were made one: no rim edge is left open.
        let stitched = &r["stitched"];
        assert!(stitched["merged"].as_u64().unwrap() + stitched["split"].as_u64().unwrap() > 0, "{r}");
        assert!(stitched["open_after"].as_u64().unwrap() < stitched["open_before"].as_u64().unwrap(), "{r}");
        // Every element edge on the rim (z = 0, r = 0.1 m) has two elements, one of each body.
        let body: std::collections::BTreeMap<u32, usize> =
            names.iter().enumerate().flat_map(|(i, n)| s.model.body_elements(n).into_iter().map(move |e| (e, i))).collect();
        let on_rim = |n: u32| {
            let p = s.model.nodes()[&n].xyz;
            p[2].abs() < 1e-9 && ((p[0] * p[0] + p[1] * p[1]).sqrt() - 0.1).abs() < 1e-3
        };
        let mut rim: std::collections::BTreeMap<(u32, u32), Vec<usize>> = std::collections::BTreeMap::new();
        for (label, e) in s.model.elements() {
            for k in 0..3 {
                let (a, b) = (e.nodes[k], e.nodes[(k + 1) % 3]);
                if on_rim(a) && on_rim(b) {
                    rim.entry((a.min(b), a.max(b))).or_default().push(body[label]);
                }
            }
        }
        assert!(rim.len() > 20, "{} rim edges", rim.len());
        for (edge, mut owners) in rim.clone() {
            owners.sort_unstable();
            assert_eq!(owners, vec![0, 1], "rim edge {edge:?}");
        }
        let length: f64 = rim
            .keys()
            .map(|(a, b)| {
                let (p, q) = (s.model.nodes()[a].xyz, s.model.nodes()[b].xyz);
                (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt()
            })
            .sum();
        assert!((length - std::f64::consts::TAU * 0.1).abs() < 0.002, "rim {length} m");
    }

    /// Second order (#1354): an open cylinder's tri6 and quad8 meshes have every mid-side node on
    /// the cylinder (r 100 mm), the rims' included, and nothing to straighten.
    #[test]
    fn second_order_shells_have_their_mid_side_nodes_on_the_surface() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY"}},
            {"command": "sketch.circle.center", "params": {"center": [0, 0], "radius": 100}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.extrude", "params": {"distance": "300 mm"}},
        ]));
        for (kind, element) in [("tri3", fieldcraft_model::ElementKind::Tri6), ("quad4", fieldcraft_model::ElementKind::Quad8)] {
            let r = s.execute("mesh.shell", &json!({"size": 40, "kind": kind, "order": 2, "project_midside": true})).unwrap();
            assert_eq!((r["kind"].as_str(), r["order"].as_u64(), r["straightened"].as_u64()), (Some(element.name()), Some(2), Some(0)), "{r}");
            assert_eq!(r["straightened_elements"], json!([]), "{r}");
            assert!(r["elements"].as_u64().unwrap() > 50, "{r}");
            let corners = element.corner_count();
            for e in s.model.elements().values() {
                assert_eq!((e.kind, e.nodes.len()), (element, element.node_count()));
                for v in &e.nodes[corners..] {
                    let p = s.model.nodes()[v].xyz;
                    assert!((p[0].hypot(p[1]) - 0.1).abs() < 1e-9, "{kind}: a mid-side node at r {} m", p[0].hypot(p[1]));
                }
            }
            // The first-order mesh has the same corners.
            let corners_of = |s: &Session| {
                s.model.elements().values().map(|e| e.nodes[..corners].iter().map(|v| s.model.nodes()[v].xyz).collect::<Vec<_>>()).collect::<Vec<_>>()
            };
            let second = corners_of(&s);
            s.execute("mesh.shell", &json!({"size": 40, "kind": kind})).unwrap();
            assert_eq!(corners_of(&s), second, "{kind}");
        }
        // Not asked to project (the default): every mid-side node on its chord.
        s.execute("mesh.shell", &json!({"size": 40, "order": 2})).unwrap();
        for e in s.model.elements().values() {
            for k in 0..3 {
                let (a, b, m) = (s.model.nodes()[&e.nodes[k]].xyz, s.model.nodes()[&e.nodes[(k + 1) % 3]].xyz, s.model.nodes()[&e.nodes[3 + k]].xyz);
                assert!((0..3).all(|i| (m[i] - 0.5 * (a[i] + b[i])).abs() < 1e-12), "{a:?} {b:?} {m:?}");
            }
        }
        for bad in [
            json!({"size": 40, "order": 3}),
            json!({"size": 40, "order": 2, "straighten": "no"}),
            json!({"size": 40, "order": 2, "project_midside": 1}),
        ] {
            assert!(s.execute("mesh.shell", &bad).is_err(), "{bad}");
        }
    }

    /// Second order round a hole (#1354): the skin of the sample plate (40 × 30 × 10 mm, a 10 mm
    /// hole about (15, 15)) meshed with quad8 and tri6, projected. Every mid-side node of an edge
    /// whose corners lie on the hole's rims or wall is on the hole's circle (r 5 mm), the rims'
    /// put on the B-rep edges' exact arcs.
    #[test]
    fn mid_side_nodes_follow_a_hole() {
        let bytes = fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let radius = |p: [f64; 3]| (p[0] - 0.015).hypot(p[1] - 0.015);
        for kind in ["quad4", "tri3"] {
            let r = s.execute("mesh.shell", &json!({"size": 2, "kind": kind, "order": 2, "project_midside": true})).unwrap();
            assert_eq!(r["straightened"], 0, "{r}");
            let mut rim = 0;
            for e in s.model.elements().values() {
                let corners = e.kind.corner_count();
                let xyz = |v: &u32| s.model.nodes()[v].xyz;
                let near = |p: [f64; 3]| (radius(p) - 0.005).abs() < 5e-4;
                for (k, v) in e.nodes[corners..].iter().enumerate() {
                    let (a, b) = (xyz(&e.nodes[k]), xyz(&e.nodes[(k + 1) % corners]));
                    if near(a) && near(b) {
                        let p = xyz(v);
                        assert!((radius(p) - 0.005).abs() < 1e-9, "{kind}: a mid-side node on the hole at r {} m", radius(p));
                        if p[2].abs() < 1e-9 || (p[2] - 0.01).abs() < 1e-9 {
                            rim += 1;
                        }
                    }
                }
            }
            // Each rim edge twice (the plate's face and the hole's wall), on two rims.
            assert!(rim >= 24, "{kind}: {rim} rim mid-side nodes {r}");
        }
    }

    /// Corner nodes on the exact edges (#1526): the skin of the sample plate (40 × 30 × 10 mm, a
    /// 10 mm hole about (15, 15)) meshed with `project_corners`, tri3 and quad4. Every node on the
    /// hole's rims is on the circle (r 5 mm), not on the tessellation's chords, none is left on
    /// the tessellation, and second order keeps those corners.
    #[test]
    fn corner_nodes_follow_a_hole() {
        let bytes = fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let radius = |p: [f64; 3]| (p[0] - 0.015).hypot(p[1] - 0.015);
        // Within 0.2 mm of the circle: the tessellation's chords are within its tolerance (at most
        // 0.1 mm here), the faces' inside nodes about the size away.
        let rim = |p: [f64; 3]| (radius(p) - 0.005).abs() < 2e-4 && (p[2].abs() < 1e-9 || (p[2] - 0.01).abs() < 1e-9);
        for kind in ["tri3", "quad4"] {
            let r = s.execute("mesh.shell", &json!({"size": 2, "kind": kind, "project_corners": true})).unwrap();
            assert_eq!((r["corner_fallbacks"].as_u64(), r["corners_kept"].as_u64()), (Some(0), Some(0)), "{kind}: {r}");
            assert!(r["corners_projected"].as_u64().unwrap() > 0, "{kind}: {r}");
            let on_rims: Vec<[f64; 3]> = s.model.nodes().values().map(|n| n.xyz).filter(|p| rim(*p)).collect();
            // Two rims of about 16 nodes each.
            assert!(on_rims.len() >= 24, "{kind}: {} rim nodes", on_rims.len());
            for p in &on_rims {
                assert!((radius(*p) - 0.005).abs() < 1e-9, "{kind}: a rim node at r {} m", radius(*p));
            }
            // Not asked: the reply says nothing was moved.
            let r = s.execute("mesh.shell", &json!({"size": 2, "kind": kind})).unwrap();
            assert_eq!(r["corners_projected"], 0, "{kind}: {r}");
        }
        let r = s.execute("mesh.shell", &json!({"size": 2, "order": 2, "project_midside": true, "project_corners": true})).unwrap();
        assert_eq!((r["corner_fallbacks"].as_u64(), r["exact_fallbacks"].as_u64()), (Some(0), Some(0)), "{r}");
        for e in s.model.elements().values() {
            for v in &e.nodes[..e.kind.corner_count()] {
                let p = s.model.nodes()[v].xyz;
                if rim(p) {
                    assert!((radius(p) - 0.005).abs() < 1e-9, "a second-order rim corner at r {} m", radius(p));
                }
            }
        }
        assert!(s.execute("mesh.shell", &json!({"size": 2, "project_corners": 1})).is_err());
    }

    /// Second order on a face with no closed form (#1354): an open spline extruded 40 mm. Every
    /// mid-side node inside the face and on its edges takes the kernel's point (none falls back
    /// to the tessellation), the spline's bend moves them off their chords, and none would fold
    /// an element.
    #[test]
    fn mid_side_nodes_go_onto_a_spline_face() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Wave"}},
            {"command": "sketch.spline.fit_point", "params": {"points": [[0, 0], [30, 20], [60, 0], [90, 20]], "ids": ["s1"]}},
            {"command": "sketch.finish", "params": {}},
            // An open curve: its surface extrude names it, as the sketch has no closed profile.
            {"command": "surface.extrude", "params": {"sketch": "Wave", "curves": ["s1"], "distance": 40}},
        ]));
        for kind in ["tri3", "quad4"] {
            let r = s.execute("mesh.shell", &json!({"size": 5, "kind": kind, "order": 2, "project_midside": true})).unwrap();
            assert_eq!((r["exact_fallbacks"].as_u64(), r["straightened"].as_u64()), (Some(0), Some(0)), "{kind}: {r}");
            let mut off_chord = 0;
            for e in s.model.elements().values() {
                let corners = e.kind.corner_count();
                for (k, v) in e.nodes[corners..].iter().enumerate() {
                    let (a, b, m) = (s.model.nodes()[&e.nodes[k]].xyz, s.model.nodes()[&e.nodes[(k + 1) % corners]].xyz, s.model.nodes()[v].xyz);
                    if (0..3).any(|i| (m[i] - 0.5 * (a[i] + b[i])).abs() > 1e-9) {
                        off_chord += 1;
                    }
                }
            }
            assert!(off_chord > 0, "{kind}: {r}");
        }
    }

    /// The defaults the parameters' description and the form state are the mesher's.
    #[test]
    fn the_stated_defaults_are_the_mesher_s() {
        use fieldcraft_mesh::shell::{DEFAULT_CORNER_ANGLE, DEFAULT_MAX_ELEMENTS, DEFAULT_PASSES, MAX_PASSES};
        let doc = super::SHELL.params;
        for (key, value) in [
            ("corner_angle", DEFAULT_CORNER_ANGLE.to_string()),
            ("passes", DEFAULT_PASSES.to_string()),
            ("max_elements", DEFAULT_MAX_ELEMENTS.to_string()),
        ] {
            assert!(doc.contains(&format!("\"{key}\"?: {value} ")), "{key}: {doc}");
            let field = super::super::forms::SHELL.iter().find(|f| f.key == key).unwrap();
            assert_eq!(field.hint, value, "{key}");
        }
        assert!(doc.contains(&format!("(1..={MAX_PASSES})")) && doc.contains(&format!("(1..={})", super::MAX_SHELL_ELEMENTS)), "{doc}");
    }

    #[test]
    fn the_same_design_gives_the_same_mesh() {
        let (_dir, mut s) = cup();
        s.execute("mesh.shell", &json!({"size": 30})).unwrap();
        let first = s.model.clone();
        s.execute("mesh.shell", &json!({"size": 30})).unwrap();
        let nodes = |m: &fieldcraft_model::Model| m.nodes().values().copied().collect::<Vec<_>>();
        let elements = |m: &fieldcraft_model::Model| m.elements().values().map(|e| e.nodes.clone()).collect::<Vec<_>>();
        assert_eq!(nodes(&first), nodes(&s.model));
        assert_eq!(elements(&first), elements(&s.model));
    }

    #[test]
    fn volume_meshers_say_a_surface_body_is_one() {
        let (_dir, mut s) = cup();
        let names = bodies(&s);
        for (id, extra) in [("mesh.tet.generate", json!({"size": 20})), ("mesh.hex.generate", json!({"size": 20}))] {
            let mut p = extra.clone();
            p["body"] = json!(names[0]);
            let e = s.execute(id, &p).unwrap_err().to_string();
            assert!(e.contains("surface body") && e.contains("mesh.shell"), "{id}: {e}");
        }
    }

    #[test]
    fn seeds_are_refused_not_ignored() {
        let (_dir, mut s) = cup();
        let names = bodies(&s);
        let face = s.design.as_deref().unwrap().body(&names[0]).unwrap().faces()[0].name.clone();
        s.execute("mesh.seed.face", &json!({"faces": [{"body": names[0], "face": face}], "count": 8})).unwrap();
        let e = s.execute("mesh.shell", &json!({"size": 20})).unwrap_err().to_string();
        assert!(e.contains("seed"), "{e}");
        assert!(s.model.elements().is_empty());
    }

    #[test]
    fn hostile_params_are_refused() {
        let (_dir, mut s) = cup();
        // No size is not hostile: the shell takes the global or automatic size.
        for bad in [
            json!({"size": 0}),
            json!({"size": -1}),
            json!({"size": "big"}),
            json!({"size": 1e300}),
            json!({"size": 20, "passes": 0}),
            json!({"size": 20, "passes": 51}),
            json!({"size": 20, "corner_angle": 0}),
            json!({"size": 20, "corner_angle": 181}),
            json!({"size": 20, "tolerance": -1}),
            json!({"size": 20, "tolerance": 6}),
            json!({"size": 20, "body": "nope"}),
            json!({"size": 20, "body": 3}),
            json!({"size": 0.01, "max_elements": 1000}),
        ] {
            assert!(s.execute("mesh.shell", &bad).is_err(), "{bad}");
        }
        // A quarter of the size below the finest tessellation of the cylinder (1e-5 of its 412 mm
        // diagonal): the default tolerance cannot keep within it, so the size is refused by name.
        let e = s.execute("mesh.shell", &json!({"size": 0.01})).unwrap_err().to_string();
        assert!(e.contains("too small for body"), "{e}");
        assert!(s.model.elements().is_empty());
        // Without a design.
        assert!(Session::default().execute("mesh.shell", &json!({"size": 20})).is_err());
    }
    /// The Scordelis–Lo roof (MacNeal and Harder, *A proposed standard set of problems to test
    /// finite element accuracy*, FEAD 1 (1985) 3–20, Fig. 8, Table 5(a); the oracle case
    /// `scordelis-lo-roof-shell`): R 25, L 50, t 0.25, ±40°, E 4.32·10⁸, ν 0, a body force of
    /// 360 per volume, rigid diaphragms at the curved ends; 0.3024 down at the middle of a free
    /// edge. Here the whole roof is one SolidCraft surface extrude of an arc, meshed by
    /// `mesh.shell`, in consistent units (mm, N, MPa). Returns the deflection and the elements.
    fn scordelis_lo(kind: &str, size: f64) -> (f64, u64) {
        let (s40, c40) = (25.0 * 40f64.to_radians().sin(), 25.0 * 40f64.to_radians().cos());
        let commands = json!([
            {"command": "sketch.create", "params": {"plane": "YZ", "name": "Arc"}},
            {"command": "sketch.arc.three_point", "params": {"start": [-s40, c40], "through": [0, 25], "end": [s40, c40]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.extrude", "params": {"sketch": "Arc", "curves": ["a1"], "distance": "50 mm", "body_name": "Roof"}},
        ]);
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("mesh.shell", &json!({"size": size, "kind": kind})).unwrap();
        assert_eq!(r["kind"], kind, "{r}");
        let nodes: Vec<(u32, [f64; 3])> = s.model.nodes().iter().map(|(k, n)| (*k, n.xyz)).collect();
        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
        for (_, p) in &nodes {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        // The diaphragms (x at either end), one node held along x, the free-edge node at mid-span.
        let ends: Vec<u32> = nodes.iter().filter(|(_, p)| (p[0] - lo[0]).abs() < 1e-12 || (p[0] - hi[0]).abs() < 1e-12).map(|(k, _)| *k).collect();
        let near = |t: [f64; 3]| {
            nodes
                .iter()
                .min_by(|a, b| {
                    let d = |p: [f64; 3]| (0..3).map(|k| (p[k] - t[k]).powi(2)).sum::<f64>();
                    d(a.1).total_cmp(&d(b.1))
                })
                .unwrap()
                .0
        };
        let xm = 0.5 * (lo[0] + hi[0]);
        let (crown, free) = (near([xm, 0.0, hi[2]]), near([xm, hi[1], lo[2]]));
        // Within half an element of mid-span, where the deflection is flat (a cosine across the span).
        assert!((s.model.nodes()[&free].xyz[0] - xm).abs() < 0.5e-3 * size, "a node at the middle of the free edge");
        for (command, params) in [
            ("model.set.create", json!({"name": "all", "geometry": [{"body": "Roof"}]})),
            ("model.set.create", json!({"name": "ends", "nodes": ends})),
            ("model.set.create", json!({"name": "pin", "nodes": [crown]})),
            ("model.material.create", json!({"name": "Mat", "elastic": {"type": "isotropic", "young": 4.32e8, "poisson": 0.0}})),
            ("model.section.create", json!({"name": "t", "set": "all", "material": "Mat", "kind": {"type": "shell", "thickness": 0.25}})),
            (
                "model.boundary_condition.create",
                json!({"name": "dia", "type": "displacement", "target": {"set": "ends"}, "values": [null, 0, 0, 0, null, null]}),
            ),
            (
                "model.boundary_condition.create",
                json!({"name": "pin", "type": "displacement", "target": {"set": "pin"}, "values": [0, null, null, null, null, null]}),
            ),
            ("model.load.create", json!({"name": "w", "type": "body_force", "set": "all", "vector": [0, 0, -360.0]})),
            ("model.step.create", json!({"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["dia", "pin"], "loads": ["w"]})),
            ("solve.static", json!({})),
        ] {
            s.execute(command, &params).unwrap();
        }
        let probe = s.execute("solve.probe", &json!({"step": "Load", "nodes": [free]})).unwrap();
        (probe["nodes"][0]["displacement"][2].as_f64().unwrap(), r["elements"].as_u64().unwrap())
    }

    /// Quad4 (MITC4) shells from `mesh.shell` carry the Scordelis–Lo roof within MacNeal and
    /// Harder's 2 % grading on a coarse mesh (602 quadrilaterals at size 2; sizes 4, 1 and 0.5
    /// give −0.1 %, −1.0 % and −0.5 %). Tri3 at size 2 is −5.4 % (−1.6 % at 1, −0.7 % at 0.5).
    #[test]
    fn quad_shells_carry_the_scordelis_lo_roof() {
        let (uz, elements) = scordelis_lo("quad4", 2.0);
        assert!((uz + 0.3024).abs() < 0.02 * 0.3024, "{uz} on {elements} quadrilaterals");
    }

    /// The cup's open rim is a free curve: the mesh says so, naming it; a closed box's skin has
    /// none and says nothing.
    #[test]
    fn free_edges_are_warned_of_and_named() {
        let (_dir, mut s) = cup();
        let r = s.execute("mesh.shell", &json!({"size": 20, "kind": "quad4"})).unwrap();
        let warnings = r["warnings"].as_array().unwrap();
        assert!(warnings.iter().any(|w| w.as_str().is_some_and(|w| w.contains("free element edges") && w.contains("open rims"))), "{r}");
        assert!(!r["free_curves"].as_array().unwrap().is_empty(), "{r}");
        let (_dir, mut s) = design(json!([{"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Box"}}]));
        let r = s.execute("mesh.shell", &json!({"size": 4})).unwrap();
        assert_eq!((&r["warnings"], &r["free_curves"]), (&json!([]), &json!([])), "{r}");
    }

    /// A plate with a rectangular window and a round bore: each of its big faces is split
    /// between them, the window's half submapped and the bore's an O-grid in a square frame, and
    /// every element is on a face of the design.
    #[test]
    fn a_plate_with_a_window_and_a_bore_is_split_into_blocks() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.box", "params": {"length": 100, "width": 60, "height": 5, "body_name": "Plate"}},
            {"command": "solid.box", "params": {"length": 25, "width": 20, "height": 5, "corner": [15, 20, 0], "operation": "cut"}},
            {"command": "solid.cylinder", "params": {"diameter": 16, "height": 5, "base": [70, 30, 0], "axis": "Z", "operation": "cut", "targets": ["Plate"]}},
        ]));
        let r = s.execute("mesh.shell", &json!({"size": 4, "kind": "quad4"})).unwrap();
        // The top and the bottom each split between the window and the bore's frame, the bore's
        // half again in three by three about the square frame centred on the bore, and the bore's
        // wall in quarters on the frame's diagonals: the window's half submapped, the frame an O-grid, the rest
        // and the wall's quarters mapped; no wedge-shaped fans, on the wall either.
        assert_eq!(r["virtual_splits"], 2 + 2 * 8 + 3, "{r}");
        assert!(r["o_grids"].as_u64().unwrap() >= 2 && r["submapped"].as_u64().unwrap() >= 2, "{r}");
        let q = &r["quality"];
        assert!(q["scaled_jacobian"]["min"].as_f64().unwrap() > 0.3 && q["corner_angle"]["min"].as_f64().unwrap() > 30.0, "{q}");
        // Every element is tagged with a face of the design: the halves keep their face's name.
        let shape = s.design.as_deref().unwrap().body("Plate").unwrap();
        let names: Vec<String> = shape.faces().iter().map(|f| f.name.clone()).collect();
        let c = s.model.classification();
        let regions: Vec<u32> = c.elements().values().filter_map(|t| t.region).collect();
        assert_eq!(regions.len(), s.model.elements().len());
        for t in regions {
            match c.entities().get(t as usize).map(|r| &r.entity) {
                Some(fieldcraft_model::Entity::Face(f)) => assert!(names.contains(f), "{f}"),
                other => panic!("{other:?}"),
            }
        }
    }

    /// A plate with a round hole off its centre (#1666): round the O-grid's square frame the mesh is
    /// a regular grid, every row and column straight from edge to edge of the plate and through
    /// the frame's nodes. The hole's radius is 10 about (40, 25), so the frame is
    /// 20–60 × 5–45 mm, less what the hole's facets take off its radius.
    #[test]
    fn a_plate_s_rows_and_columns_run_straight_past_an_off_centre_hole() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.box", "params": {"length": 110, "width": 70, "height": 5, "body_name": "Plate"}},
            {"command": "solid.cylinder", "params": {"diameter": 20, "height": 5, "base": [40, 25, 0], "axis": "Z", "operation": "cut", "targets": ["Plate"]}},
        ]));
        let r = s.execute("mesh.shell", &json!({"size": 3, "kind": "quad4"})).unwrap();
        // Each big face in nine blocks, the bore's wall in quarters.
        assert_eq!((&r["virtual_splits"], &r["o_grids"]), (&json!(2 * 8 + 3), &json!(2)), "{r}");
        const TOL: f64 = 1e-9; // metres, as the model's nodes are
        let near = |a: f64, b: f64| (a - b).abs() < TOL;
        let lines = |mut xs: Vec<f64>| {
            xs.sort_by(f64::total_cmp);
            xs.dedup_by(|a, b| near(*a, *b));
            xs
        };
        for z in [0.0, 0.005] {
            let nodes: Vec<[f64; 2]> = s.model.nodes().values().map(|n| n.xyz).filter(|p| near(p[2], z)).map(|p| [p[0], p[1]]).collect();
            // The columns and rows, where they start: on the bottom and the left edge.
            let columns = lines(nodes.iter().filter(|p| near(p[1], 0.0)).map(|p| p[0]).collect());
            let rows = lines(nodes.iter().filter(|p| near(p[0], 0.0)).map(|p| p[1]).collect());
            let on = |ls: &[f64], x: f64| ls.iter().any(|&l| near(l, x));
            assert!(on(&columns, 0.0) && on(&columns, 0.11) && on(&rows, 0.0) && on(&rows, 0.07), "{columns:?} {rows:?}");
            // The frame's lines: the nearest to where the exact circle puts them.
            let line = |ls: &[f64], x: f64| {
                let l = ls.iter().copied().min_by(|a, b| (a - x).abs().total_cmp(&(b - x).abs())).unwrap();
                assert!((l - x).abs() < 5e-5, "{x}: {ls:?}");
                l
            };
            let (x0, x1, y0, y1) = (line(&columns, 0.02), line(&columns, 0.06), line(&rows, 0.005), line(&rows, 0.045));
            let in_frame = |x: f64, y: f64| x > x0 + TOL && x < x1 - TOL && y > y0 + TOL && y < y1 - TOL;
            // Every node outside the frame or on it is where a column meets a row, and there is
            // one at every such place.
            let outside: Vec<[f64; 2]> = nodes.into_iter().filter(|p| !in_frame(p[0], p[1])).collect();
            for p in &outside {
                assert!(on(&columns, p[0]) && on(&rows, p[1]), "{p:?} is off the columns {columns:?} and the rows {rows:?}");
            }
            for (x, y) in columns.iter().flat_map(|&x| rows.iter().map(move |&y| (x, y))).filter(|&(x, y)| !in_frame(x, y)) {
                let here = outside.iter().filter(|p| near(p[0], x) && near(p[1], y)).count();
                assert_eq!(here, 1, "nodes at ({x}, {y})");
            }
        }
    }

    /// The cuts into blocks take no name a face split of the user's has, and no more of them are queued than there is room
    /// for.
    #[test]
    fn block_cuts_avoid_the_users_names_and_are_bounded() {
        let (_dir, s) = design(json!([
            {"command": "solid.box", "params": {"length": 30, "width": 20, "height": 3, "body_name": "Plate"}}
        ]));
        let plate = s.design.as_deref().unwrap().body("Plate").unwrap();
        let across = [Cut { piece: 0, planes: vec![([10.0, 0.0, 0.0], [1.0, 0.0, 0.0])] }];
        let faces = |shape: &fieldcraft_geometry::Shape| shape.faces().iter().map(|f| f.name.clone()).collect::<Vec<String>>();
        let mesh = plate.tessellate(0.1).unwrap();
        // The faces the planes x = const cross: any but the box's two ends.
        let crossed = |g: usize| {
            let xs: Vec<f64> = mesh
                .triangles
                .iter()
                .zip(&mesh.tri_face)
                .filter(|(_, f)| **f as usize == g)
                .flat_map(|(t, _)| t.map(|v| mesh.positions[v as usize][0]))
                .collect();
            xs.iter().copied().fold(f64::MIN, f64::max) - xs.iter().copied().fold(f64::MAX, f64::min) > 1.0
        };
        let sides: Vec<usize> = (0..plate.faces().len()).filter(|g| crossed(*g)).collect();
        let next = plate.faces().len() + 1;
        // The name the next cut would take: the user has it, and the one after it.
        let user = plate.split_face(&format!("holes{next}"), &plate.faces()[sides[0]].name, [10.0, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap();
        let mut split = super::BlockSplit::of(&user, &faces(&user), 2);
        split.make(sides[1], &across).unwrap();
        split.make(sides[2], &across).unwrap();
        assert!(split.make(sides[3], &across).unwrap_err().to_string().contains("splits"));
        let (shape, _, made) = split.made(&user).unwrap();
        assert_eq!((made, shape.faces().len()), (2, user.faces().len() + 2));
        let names = faces(&shape);
        assert!(names.contains(&format!("split:holes{next}:a")) && names.contains(&format!("split:holes{next}+:a")), "{names:?}");
    }

    /// Six holes in two rows: every hole in its own O-grid, and on the plate's long edges, which
    /// both faces' cuts divide, each node of the top edge is over one of the bottom edge.
    #[test]
    fn a_plate_with_rows_of_holes_is_blocked_round_each_with_straight_side_walls() {
        let mut steps = vec![json!({"command": "solid.box", "params": {"length": 300, "width": 150, "height": 3, "body_name": "Plate"}})];
        for x in [50, 150, 250] {
            for y in [37.5, 112.5] {
                steps.push(json!({"command": "solid.cylinder", "params":
                    {"diameter": 15, "height": 3, "base": [x, y, 0], "axis": "Z", "operation": "cut", "targets": ["Plate"]}}));
            }
        }
        let (_dir, mut s) = design(json!(steps));
        let r = s.execute("mesh.shell", &json!({"size": 4, "kind": "quad4"})).unwrap();
        assert_eq!(r["o_grids"], 12, "{r}");
        assert!(r["quality"]["corner_angle"]["min"].as_f64().unwrap() > 44.0, "{r}");
        for y in [0.0, 0.15] {
            let at = |z: f64| -> Vec<f64> {
                let on = |p: &[f64; 3]| (p[1] - y).abs() < 1e-9 && (p[2] - z).abs() < 1e-9;
                let mut xs: Vec<f64> = s.model.nodes().values().map(|n| n.xyz).filter(on).map(|p| p[0]).collect();
                xs.sort_by(f64::total_cmp);
                xs
            };
            let (bottom, top) = (at(0.0), at(0.003));
            assert!(bottom.len() > 40 && bottom.len() == top.len(), "{bottom:?} {top:?}");
            // Each face's frames are read from its own loops, so within the facets' error.
            assert!(bottom.iter().zip(&top).all(|(a, b)| (a - b).abs() < 5e-5), "{bottom:?} {top:?}");
        }
    }

    /// The nodes of `s` on the plane `axis` = `at` (mm), in the other two directions.
    fn on_plane(s: &Session, axis: usize, at: f64) -> Vec<[f64; 2]> {
        let on = |p: &[f64; 3]| (1e3 * p[axis] - at).abs() < 1e-6;
        let others = [(axis + 1) % 3, (axis + 2) % 3];
        s.model.nodes().values().map(|n| n.xyz).filter(on).map(|p| others.map(|k| 1e3 * p[k])).collect()
    }

    /// The angles between neighbouring nodes round the circle of `radius` about `centre`.
    /// Its nodes are on the tessellation's chords, up to its `tolerance` inside the circle.
    fn gaps(nodes: &[[f64; 2]], centre: [f64; 2], radius: f64, tolerance: f64) -> Vec<f64> {
        let round = nodes.iter().map(|p| [p[0] - centre[0], p[1] - centre[1]]).filter(|p| (p[0].hypot(p[1]) - radius).abs() < tolerance + 1e-6);
        let mut at: Vec<f64> = round.map(|p| p[1].atan2(p[0])).collect();
        at.sort_by(f64::total_cmp);
        let turned = at.first().map(|a| a + std::f64::consts::TAU);
        at.iter().zip(at.iter().skip(1).copied().chain(turned)).map(|(a, b)| b - a).collect()
    }

    /// Two staggered holes that no straight line parts: only their shared box is meshed freely, and
    /// every node outside it is where a straight column meets a straight row, evenly spaced.
    #[test]
    fn staggered_holes_leave_the_grid_outside_their_box_alone() {
        let hole = |x: f64, y: f64| {
            json!({"command": "solid.cylinder", "params":
                {"diameter": 20, "height": 3, "base": [x, y, 0], "axis": "Z", "operation": "cut", "targets": ["Plate"]}})
        };
        let (_dir, mut s) = design(json!([
            {"command": "solid.box", "params": {"length": 200, "width": 150, "height": 3, "body_name": "Plate"}},
            hole(75.0, 65.0),
            hole(95.0, 87.5),
        ]));
        let r = s.execute("mesh.shell", &json!({"size": 4, "kind": "quad4"})).unwrap();
        assert_eq!(r["poor"], 0, "{r}");
        for z in [0.0, 3.0] {
            let nodes = on_plane(&s, 2, z);
            let lines = |k: usize| {
                let mut xs: Vec<f64> = nodes.iter().filter(|p| p[1 - k].abs() < 1e-6).map(|p| p[k]).collect();
                xs.sort_by(f64::total_cmp);
                xs
            };
            let ls = [lines(0), lines(1)];
            for l in &ls {
                let steps: Vec<f64> = l.windows(2).map(|w| w[1] - w[0]).collect();
                let (lo, hi) = steps.iter().fold((f64::MAX, 0.0f64), |(lo, hi), &d| (lo.min(d), hi.max(d)));
                assert!(l.len() > 30 && hi < 1.5 * lo, "{l:?}");
            }
            // The box: two radii from the holes' middles, 55–115 × 45–107.5 mm.
            for p in nodes.iter().filter(|p| !(p[0] > 54.9 && p[0] < 115.1 && p[1] > 44.9 && p[1] < 107.6)) {
                assert!([0, 1].iter().all(|&k| ls[k].iter().any(|x| (x - p[k]).abs() < 1e-6)), "{p:?} is off the grid {ls:?}");
            }
        }
    }

    /// A round flange with a bore and six bolt holes: circles and radii, with an O-grid round every
    /// bolt hole on both faces, and no irregular node.
    #[test]
    fn a_flange_s_bolt_holes_are_each_an_o_grid_in_circles_and_radii() {
        let mut steps = vec![
            json!({"command": "solid.cylinder", "params": {"diameter": 200, "height": 10, "base": [0, 0, 0], "axis": "Z", "body_name": "Flange"}}),
            json!({"command": "solid.cylinder", "params": {"diameter": 100, "height": 10, "base": [0, 0, 0], "axis": "Z", "operation": "cut", "targets": ["Flange"]}}),
        ];
        for k in 0..6 {
            let t = f64::from(k) * std::f64::consts::FRAC_PI_3;
            steps.push(json!({"command": "solid.cylinder", "params":
                {"diameter": 16, "height": 10, "base": [75.0 * t.cos(), 75.0 * t.sin(), 0], "axis": "Z", "operation": "cut", "targets": ["Flange"]}}));
        }
        let (_dir, mut s) = design(json!(steps));
        let r = s.execute("mesh.shell", &json!({"size": 6, "kind": "quad4"})).unwrap();
        assert_eq!((&r["o_grids"], &r["poor"]), (&json!(12), &json!(0)), "{r}");
        assert_eq!(r["quality"]["d4"], 1.0, "{r}");
    }

    /// A small bore crossing a large one off its middle: their O-grids have one count from the box
    /// to the hole (no irregular node), and elements about as wide all the way round it.
    #[test]
    fn crossing_bores_have_even_o_grids_of_one_count() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.box", "params": {"length": 100, "width": 80, "height": 60, "body_name": "Block"}},
            {"command": "solid.cylinder", "params": {"diameter": 30, "height": 60, "base": [40, 40, 0], "axis": "Z", "operation": "cut", "targets": ["Block"]}},
            {"command": "solid.cylinder", "params": {"diameter": 15, "height": 100, "base": [0, 45, 30], "axis": "X", "operation": "cut", "targets": ["Block"]}},
        ]));
        let r = s.execute("mesh.shell", &json!({"size": 4, "kind": "quad4"})).unwrap();
        assert_eq!((&r["o_grids"], &r["poor"]), (&json!(6), &json!(0)), "{r}");
        assert_eq!(r["quality"]["d4"], 1.0, "{r}");
        // The default tolerance, as the command takes it: the smaller of these two.
        let diagonal = [100f64, 80.0, 60.0].iter().map(|l| l * l).sum::<f64>().sqrt();
        let tolerance = (TOLERANCE_OF_SIZE * 4.0).min(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * diagonal);
        for z in [0.0, 60.0] {
            let gaps = gaps(&on_plane(&s, 2, z), [40.0, 40.0], 15.0, tolerance);
            let (lo, hi) = gaps.iter().fold((f64::MAX, 0.0f64), |(lo, hi), &d| (lo.min(d), hi.max(d)));
            assert!(gaps.len() >= 48 && hi < 2.0 * lo, "{z}: {gaps:?}");
        }
    }

    /// Two bores of one radius on one axis, apart: each hole's wall is the one its edge is on.
    #[test]
    fn a_hole_s_wall_is_the_one_at_its_edge() {
        let bore = |z: f64| {
            let rim = |z: f64| (0..32).map(|k| f64::from(k) * std::f64::consts::TAU / 32.0).map(|t| [5.0 * t.cos(), 5.0 * t.sin(), z]).collect();
            Some(blocks::FaceLoops::of(vec![rim(z), rim(z + 10.0)], 0.9))
        };
        let wall = Some(AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 5.0 });
        let (surfaces, faces) = ([wall, wall], [bore(0.0), bore(40.0)]);
        let of = |z: f64| super::hole_wall((&surfaces, &faces), &BTreeSet::new(), ([0.0, 0.0, z], 5.0, [0.0, 0.0, 1.0]), 0.01);
        assert_eq!([0.0, 10.0, 40.0, 50.0, 25.0].map(of), [Some(0), Some(0), Some(1), Some(1), None]);
    }

    /// A tube with a hole through both walls: an O-grid round each of its four mouths, and past
    /// them rings and lines along the axis from rim to rim, straight within the tessellation's
    /// tolerance (0.245 mm, a thousandth of the tube's diagonal, a twentieth of an element).
    #[test]
    fn a_tube_s_rings_and_lines_run_straight_past_a_hole_through_it() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.cylinder", "params": {"diameter": 100, "height": 200, "base": [0, 0, 0], "axis": "Z", "body_name": "Tube"}},
            {"command": "solid.cylinder", "params": {"diameter": 94, "height": 200, "base": [0, 0, 0], "axis": "Z", "operation": "cut", "targets": ["Tube"]}},
            {"command": "solid.cylinder", "params": {"diameter": 30, "height": 150, "base": [-75, 0, 100], "axis": "X", "operation": "cut", "targets": ["Tube"]}},
        ]));
        let r = s.execute("mesh.shell", &json!({"size": 5, "kind": "quad4"})).unwrap();
        assert_eq!(r["o_grids"], 4, "{r}");
        const TOL: f64 = 1e-9;
        const FACETS: f64 = 2.45e-4;
        // The frame: 30 mm either side of the hole's middle, in height and (the hole's half angle
        // doubled) round the axis; a little over for the facets.
        let half = 2.0 * 0.3f64.asin() + 1e-3;
        let outer: Vec<[f64; 3]> = s.model.nodes().values().map(|n| n.xyz).filter(|p| (p[0].hypot(p[1]) - 0.05).abs() < FACETS).collect();
        let angle = |p: &[f64; 3]| p[1].atan2(p[0]);
        let apart = |a: f64, b: f64| (a - b + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
        let rim: Vec<f64> = outer.iter().filter(|p| p[2].abs() < TOL).map(angle).collect();
        let mut checked = 0;
        for p in &outer {
            let t = angle(p);
            let round = apart(t, 0.0).abs().min(apart(t, std::f64::consts::PI).abs());
            if round < half && (p[2] - 0.1).abs() < 0.0301 {
                continue;
            }
            assert!(rim.iter().any(|&a| 0.05 * apart(a, t).abs() < FACETS), "{p:?} is on no line from the rim");
            checked += 1;
        }
        assert!(checked > 500, "{checked}");
    }

    #[test]
    fn quad_shells_are_all_quadrilaterals_and_conform_across_bodies() {
        let (_dir, mut s) = cup();
        let r = s.execute("mesh.shell", &json!({"size": 20, "kind": "quad4"})).unwrap();
        assert_eq!(r["kind"], "quad4");
        assert!(s.model.elements().values().all(|e| e.kind == fieldcraft_model::ElementKind::Quad4));
        let mut uses = std::collections::BTreeMap::new();
        for e in s.model.elements().values() {
            for k in 0..4 {
                let (a, b) = (e.nodes[k], e.nodes[(k + 1) % 4]);
                *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        // The rim stands on the patch: a junction all round (three elements on each edge).
        let junction: f64 = uses
            .iter()
            .filter(|(_, n)| **n == 3)
            .map(|((a, b), _)| {
                let (p, q) = (s.model.nodes()[a].xyz, s.model.nodes()[b].xyz);
                (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt()
            })
            .sum();
        // Nodes on the rim (the tube's foot, radius 0.1 m at z = 0) and the edges' uses by count.
        let rim: Vec<(u32, [f64; 3])> = s
            .model
            .nodes()
            .iter()
            .map(|(&id, n)| (id, n.xyz))
            .filter(|(_, p)| p[2].abs() < 1e-6 && ((p[0] * p[0] + p[1] * p[1]).sqrt() - 0.1).abs() < 1e-3)
            .collect();
        let mut by_uses = std::collections::BTreeMap::new();
        for n in uses.values() {
            *by_uses.entry(*n).or_insert(0) += 1;
        }
        assert!(
            (junction - std::f64::consts::TAU * 0.1).abs() < 0.002,
            "junction {junction} m; edges by their uses {by_uses:?}; {} nodes on the rim: {rim:?}; {r}",
            rim.len()
        );
        // Its quality (#1397): all quadrilaterals, none turned over, convex (warp below 180°), most
        // interior vertices regular, edges near the size.
        assert_eq!((r["quads"].clone(), r["triangles"].clone()), (r["elements"].clone(), json!(0)), "{r}");
        let q = &r["quality"];
        assert_eq!(q["corner_angle"]["min"], r["min_angle"], "{r}");
        assert!(q["scaled_jacobian"]["min"].as_f64().unwrap() > 0.0 && q["eta"]["min"].as_f64().unwrap() > 0.0, "{r}");
        assert!(q["warp"]["max"].as_f64().unwrap() < 45.0, "{r}");
        let d4 = q["d4"].as_f64().unwrap();
        assert!(d4 > 0.3 && d4 <= 1.0 && q["regular_vertices"].as_u64() <= q["interior_vertices"].as_u64(), "{r}");
        assert!(q["efficiency"].as_f64().unwrap() > 0.7, "{r}");
        // The smallest corner scaled Jacobian, which the smoothing makes as large as it can: the
        // sine of the corner furthest from square, the smallest angle's or the largest's. Above
        // sin 20°, so the corners are also within the quad shell study's gate (§7), 20°–160°.
        let sine = |key: &str| r[key].as_f64().unwrap().to_radians().sin();
        let worst = sine("min_angle").min(sine("max_angle"));
        assert!(worst > 0.343, "smallest corner scaled Jacobian {worst}: {r}");
        assert!(s.execute("mesh.shell", &json!({"size": 20, "kind": "hex8"})).is_err());
        // The same design gives the same mesh.
        let first = s.model.clone();
        s.execute("mesh.shell", &json!({"size": 20, "kind": "quad4"})).unwrap();
        let nodes = |m: &fieldcraft_model::Model| m.nodes().values().copied().collect::<Vec<_>>();
        assert_eq!(nodes(&first), nodes(&s.model));
    }

    /// Option D of #1353: a 200 × 100 patch meshed field-aligned, quad-dominant.
    #[test]
    fn the_field_method_makes_a_quad_dominant_mesh_and_says_what_it_did() {
        let (_dir, mut s) = design(json!([
            {"command": "sketch.create", "params": {"plane": "XY"}},
            {"command": "sketch.rectangle.two_point", "params": {"p0": [0, 0], "p1": [200, 100]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.patch", "params": {}},
        ]));
        let params = json!({"size": 25, "kind": "quad4", "method": "field", "allow_triangles": true});
        let r = s.execute("mesh.shell", &params).unwrap();
        assert_eq!(r["kind"], "quad4");
        let (quads, triangles) = (r["quads"].as_u64().unwrap(), r["triangles"].as_u64().unwrap());
        assert_eq!(quads + triangles, r["elements"].as_u64().unwrap(), "{r}");
        assert!(quads > 0 && quads > 2 * triangles, "{r}");
        assert_eq!((r["field"]["faces"].as_u64(), r["field"]["fallback_faces"].as_u64()), (Some(1), Some(0)), "{r}");
        assert!(r["field"]["lattice_points"].as_u64().unwrap() > 0, "{r}");
        assert_eq!((&r["field"]["backend"], &r["field"]["device"], &r["field"]["device_levels"]), (&json!("cpu"), &json!(null), &json!(0)), "{r}");
        // The model holds each element with its own kind.
        let count = |k: fieldcraft_model::ElementKind| s.model.elements().values().filter(|e| e.kind == k).count() as u64;
        assert_eq!((count(fieldcraft_model::ElementKind::Quad4), count(fieldcraft_model::ElementKind::Tri3)), (quads, triangles));
        // The same design gives the same mesh.
        let first = s.model.clone();
        s.execute("mesh.shell", &params).unwrap();
        let elements = |m: &fieldcraft_model::Model| m.elements().values().map(|e| e.nodes.clone()).collect::<Vec<_>>();
        assert_eq!(elements(&first), elements(&s.model));
        // Where it does not apply, it is refused.
        for bad in [
            json!({"size": 25, "method": "field", "allow_triangles": true}),
            json!({"size": 25, "kind": "quad4", "method": "field"}),
            json!({"size": 25, "kind": "quad4", "method": "aligned", "allow_triangles": true}),
            json!({"size": 25, "kind": "quad4", "method": "best"}),
            json!({"size": 25, "kind": "quad4", "allow_triangles": "yes"}),
            json!({"size": 25, "kind": "quad4", "backend": "gpu"}),
            json!({"size": 25, "backend": "gpu"}),
            json!({"size": 25, "kind": "quad4", "method": "field", "allow_triangles": true, "backend": "metal"}),
            json!({"size": 25, "kind": "quad4", "method": "field", "allow_triangles": true, "backend": 1}),
        ] {
            assert!(s.execute("mesh.shell", &bad).is_err(), "{bad}");
        }
        // The options are refused before any geometry is asked for. The handler itself, as
        // `execute` already refuses a session without a design.
        let all_quad = json!({"size": 25, "kind": "quad4", "method": "field"});
        let e = super::shell(&mut Session::default(), &all_quad).unwrap_err().to_string();
        assert!(e.contains("allow triangles"), "{e}");
        // The engine's tests register no GPU: the GPU backend is refused, saying what to do, and
        // the model keeps its mesh.
        let before = s.model.clone();
        let gpu = json!({"size": 25, "kind": "quad4", "method": "field", "allow_triangles": true, "backend": "gpu"});
        let e = s.execute("mesh.shell", &gpu).unwrap_err().to_string();
        assert!(e.contains("backend: \"cpu\""), "{e}");
        assert_eq!(elements(&before), elements(&s.model));
    }
    /// Option B of #1353: the cup's two bodies recombined at the size without the split,
    /// conforming at the junction.
    #[test]
    fn the_fast_method_makes_a_quad_dominant_mesh_where_triangles_are_allowed() {
        let (_dir, mut s) = cup();
        let r = s.execute("mesh.shell", &json!({"size": 20, "kind": "quad4", "allow_triangles": true})).unwrap();
        let (quads, triangles) = (r["quads"].as_u64().unwrap(), r["triangles"].as_u64().unwrap());
        assert!(quads > triangles && quads + triangles == r["elements"].as_u64().unwrap(), "{r}");
        assert!(r["field"].is_null() && r["junction_edges"].as_u64().unwrap() > 0, "{r}");
        // All quadrilaterals by default.
        let all = s.execute("mesh.shell", &json!({"size": 20, "kind": "quad4"})).unwrap();
        assert_eq!(all["triangles"], 0, "{all}");
    }

    /// The cup cleaned of irregular vertices, its worst corner about the face normal no worse.
    #[test]
    fn the_cleanup_leaves_fewer_irregular_vertices() {
        let (_dir, mut s) = cup();
        let plain = s.execute("mesh.shell", &json!({"size": 20, "kind": "quad4"})).unwrap();
        let r = s.execute("mesh.shell", &json!({"size": 20, "kind": "quad4", "cleanup": true})).unwrap();
        let c = &r["cleanup"];
        assert!(plain["cleanup"].is_null() && c["operations"].as_u64().unwrap() > 0, "{c}");
        assert!(c["irregular_after"].as_u64().unwrap() < c["irregular_before"].as_u64().unwrap(), "{c}");
        assert!(c["worst_after"].as_f64().unwrap() >= c["worst_before"].as_f64().unwrap(), "{c}");
        assert_eq!((&r["triangles"], &r["free_edges"]), (&plain["triangles"], &plain["free_edges"]));
        for wrong in [json!({"size": 20, "cleanup": true}), json!({"size": 20, "kind": "quad4", "cleanup": 1})] {
            assert!(s.execute("mesh.shell", &wrong).is_err(), "{wrong}");
        }
    }

    /// A drum of radius 300 mm with a 30 mm bore: its two ends lie between rims ten to one. Their
    /// rows follow the field by default, or are rings and radii, or free; no element is folded
    /// (the mesher refuses those), every mode is closed, and the walls keep their grids.
    #[test]
    fn a_face_between_a_wide_and_a_narrow_rim_is_meshed_as_asked() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.cylinder", "params": {"diameter": 600, "height": 200, "base": [0, 0, 0], "body_name": "Drum"}},
            {"command": "solid.cylinder", "params": {"diameter": 60, "height": 200, "base": [0, 0, 0], "operation": "cut", "targets": ["Drum"]}},
        ]));
        let mut mesh = |more: serde_json::Value| {
            let mut p = json!({"size": 30, "kind": "quad4"});
            p.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
            s.execute("mesh.shell", &p)
        };
        for (params, field, triangles) in [
            (json!({}), 2, false),
            (json!({"allow_triangles": true}), 2, true),
            (json!({"round_faces": "radial"}), 0, false),
            (json!({"round_faces": "free"}), 0, false),
            (json!({"round_faces": "mixed"}), 2, false),
        ] {
            let r = mesh(params.clone()).unwrap();
            assert_eq!(r["field_faces"], field, "{params}: {r}");
            assert_eq!(r["free_edges"], 0, "{params}: {r}");
            // Its wall or its bore's keeps its rings, whatever its ends are.
            assert!(r["o_grids"].as_u64().unwrap() > 0, "{params}: {r}");
            assert!(triangles || r["triangles"] == 0, "{params}: {r}");
        }
        assert!(mesh(json!({"round_faces": "spiral"})).is_err());
    }

    /// A cut the geometry refuses leaves the face whole; a cancellation and a failure of the kernel are not taken for that.
    #[test]
    fn only_a_refused_cut_leaves_a_face_whole() {
        use fieldcraft_geometry::Error;
        let made = |e: Error| unless_refused(Err::<(), _>(EngineError::Geometry(e)));
        assert!(matches!(made(Error::Invalid("the plane does not cross the face".into())), Ok(None)));
        assert!(matches!(made(Error::Unsupported("the cut".into())), Ok(None)));
        assert!(made(Error::Model(fieldcraft_model::Error::Cancelled)).unwrap_err().is_cancelled());
        assert!(made(Error::Failed("the kernel".into())).is_err());
        assert!(matches!(unless_refused(Ok(1)), Ok(Some(1))));
    }

    /// Ends between rims five to one, cut at 1/√2 of the wide one: outside that ring they have rings of one count from
    /// the wide rim, a node of each on every radius from it; what is left inside is three and a half to one, and its
    /// rows still follow the field.
    #[test]
    fn a_mixed_face_has_radii_by_its_wide_rim_and_the_field_inside() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.cylinder", "params": {"diameter": 600, "height": 200, "base": [0, 0, 0], "body_name": "Drum"}},
            {"command": "solid.cylinder", "params": {"diameter": 120, "height": 200, "base": [0, 0, 0], "operation": "cut", "targets": ["Drum"]}},
        ]));
        let r = s.execute("mesh.shell", &json!({"size": 30, "kind": "quad4", "round_faces": "mixed"})).unwrap();
        assert_eq!((&r["field_faces"], &r["free_edges"]), (&json!(2), &json!(0)), "{r}");
        // One ring cut in each end, and none in the walls.
        assert_eq!(r["virtual_splits"], 2, "{r}");
        // The top's nodes from the ring out, by distance from the axis: the tessellation keeps them within 1 mm of it.
        let ring = 0.3 * std::f64::consts::FRAC_1_SQRT_2;
        let mut outer: Vec<(f64, f64)> = s
            .model
            .nodes()
            .values()
            .filter(|n| (n.xyz[2] - 0.2).abs() < 1e-6)
            .map(|n| (n.xyz[0].hypot(n.xyz[1]), n.xyz[1].atan2(n.xyz[0])))
            .filter(|n| n.0 > ring - 1e-3)
            .collect();
        outer.sort_by(|a, b| b.0.total_cmp(&a.0));
        // A new ring where the distance steps by more than a quarter of the size.
        let mut rings: Vec<Vec<(f64, f64)>> = Vec::new();
        for n in outer {
            match rings.last_mut() {
                Some(ring) if ring[0].0 - n.0 < 0.0075 => ring.push(n),
                _ => rings.push(vec![n]),
            }
        }
        assert!(rings.len() >= 3, "a row or more between the rim and the ring: {}", rings.len());
        let count = rings[0].len();
        assert!((rings[rings.len() - 1][0].0 - ring).abs() < 1e-3, "{}", rings[rings.len() - 1][0].0);
        for ring in &rings {
            assert_eq!(ring.len(), count, "one count from the rim to the ring");
            for &(_, angle) in &rings[0] {
                let off = |a: f64| (a - angle).sin().abs().max(if (a - angle).cos() > 0.0 { 0.0 } else { 1.0 });
                let nearest = ring.iter().map(|n| off(n.1)).fold(f64::INFINITY, f64::min);
                assert!(nearest < 0.1 * std::f64::consts::TAU / count as f64, "no node on the radius at {angle}: {nearest}");
            }
        }
    }

    /// The bent plate the field method was measured on (#1464): 80 mm flat, a bend of radius 20
    /// mm, 80 mm down, 120 mm wide, one surface body; with `hole`, the bracket: a 32 mm hole in
    /// the flat part.
    fn bent_plate(hole: bool) -> (crate::tests::TempDir, Session) {
        let mut commands = vec![
            json!({"command": "sketch.create", "params": {"plane": "XZ", "name": "Profile"}}),
            json!({"command": "sketch.line", "params": {"points": [[0, 0], [80, 0]]}}),
            json!({"command": "sketch.arc.three_point", "params": {"start": [80, 0], "through": [94.142136, -5.857864], "end": [100, -20]}}),
            json!({"command": "sketch.line", "params": {"points": [[100, -20], [100, -100]]}}),
            json!({"command": "sketch.finish", "params": {}}),
            json!({"command": "surface.extrude", "params": {"sketch": "Profile", "distance": 120, "body_name": "Bracket", "curves": ["l1", "a1", "l2"]}}),
        ];
        if hole {
            commands.extend([
                json!({"command": "sketch.create", "params": {"plane": "XY", "name": "Hole"}}),
                json!({"command": "sketch.circle.center", "params": {"center": [40, 60], "radius": 16}}),
                json!({"command": "sketch.finish", "params": {}}),
                json!({"command": "surface.extrude", "params": {"sketch": "Hole", "distance": 20, "body_name": "Tool", "direction": "symmetric"}}),
                json!({"command": "surface.trim", "params": {"body": "Bracket", "tool": {"body": "Tool", "point": [56, 60, 0]}, "keep": [2, 60, 0]}}),
                json!({"command": "solid.remove", "params": {"bodies": ["Tool"]}}),
            ]);
        }
        design(serde_json::Value::Array(commands))
    }

    /// #1486: at 2.5 mm the bent plate is all square quadrilaterals, and the bracket keeps fewer
    /// triangles than the 30 of #1464, each with a cause. Whether some lie beside each other depends
    /// on the size: of fifteen from 2 to 6 mm, two have none that do (#1498).
    #[test]
    fn the_field_method_leaves_triangles_only_where_the_field_needs_them() {
        let params = json!({"size": 2.5, "kind": "quad4", "method": "field", "allow_triangles": true});
        let (_plate_dir, mut plate) = bent_plate(false);
        let r = plate.execute("mesh.shell", &params).unwrap();
        assert_eq!(r["triangles"], 0, "{r}");
        let angle = &r["quality"]["corner_angle"];
        assert!(angle["min"].as_f64().unwrap() > 89.0 && angle["max"].as_f64().unwrap() < 91.0, "{r}");

        let (_bracket_dir, mut bracket) = bent_plate(true);
        let r = bracket.execute("mesh.shell", &params).unwrap();
        let (triangles, left) = (r["triangles"].as_u64().unwrap(), &r["field"]["leftover"]);
        let causes = ["singular", "steiner", "merged", "adjacent", "other"].map(|k| left[k].as_u64().unwrap());
        assert_eq!(causes.iter().sum::<u64>(), triangles, "{r}");
        assert!(triangles < 30, "{r}");
        assert_eq!((left["adjacent"].as_u64(), left["other"].as_u64()), (Some(0), Some(0)), "{r}");
        // The edges two triangles of the model share.
        let mut edges: Vec<(u32, u32)> = Vec::new();
        for e in bracket.model.elements().values().filter(|e| e.kind == fieldcraft_model::ElementKind::Tri3) {
            for k in 0..3 {
                let (a, b) = (e.nodes[k], e.nodes[(k + 1) % 3]);
                edges.push((a.min(b), a.max(b)));
            }
        }
        let all = edges.len();
        edges.sort_unstable();
        edges.dedup();
        let shared = all - edges.len();
        // The counts, frozen.
        let counts = (r["quads"].as_u64().unwrap(), triangles, causes, shared);
        assert_eq!(counts, (3557, 22, [22, 0, 0, 0, 0], 0), "{r}");
    }

    /// A quad-dominant second-order mesh with triangles left writes both kinds: quad8 for the
    /// quadrilaterals and tri6 for the triangles, each with all its mid-side nodes.
    #[test]
    fn a_quad_dominant_second_order_mesh_writes_quad8_and_tri6() {
        use fieldcraft_model::ElementKind;
        let (_dir, mut s) = cup();
        let r = s.execute("mesh.shell", &json!({"size": 20, "kind": "quad4", "allow_triangles": true, "order": 2})).unwrap();
        let (quads, triangles) = (r["quads"].as_u64().unwrap(), r["triangles"].as_u64().unwrap());
        assert!(quads > 0 && triangles > 0, "{r}");
        let count = |kind: ElementKind| s.model.elements().values().filter(|e| e.kind == kind).count() as u64;
        assert_eq!((count(ElementKind::Quad8), count(ElementKind::Tri6)), (quads, triangles), "{r}");
        assert_eq!(s.model.elements().len() as u64, r["elements"].as_u64().unwrap(), "{r}");
        for e in s.model.elements().values() {
            assert_eq!(e.nodes.len(), e.kind.node_count(), "{:?}", e.kind);
            let corners = e.kind.corner_count();
            let xyz = |v: &u32| s.model.nodes()[v].xyz;
            // Not projected: each mid-side node on the middle of its edge's chord.
            for k in 0..corners {
                let (a, b, m) = (xyz(&e.nodes[k]), xyz(&e.nodes[(k + 1) % corners]), xyz(&e.nodes[corners + k]));
                assert!((0..3).all(|i| (m[i] - 0.5 * (a[i] + b[i])).abs() < 1e-12), "{:?}: {a:?} {b:?} {m:?}", e.kind);
            }
        }
    }
}
