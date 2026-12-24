//! What the viewport draws: the model's display data in the chosen style and the theme's
//! colours. The GPU viewport and the headless render (`ui.render`) draw the same [`Scene`].
//!
//! Geometry (the open design, imported surfaces) draws as faces with their boundaries while
//! the model has no element faces; once it is meshed, as its boundaries drawn along the mesh
//! (the element edges on geometry edges), so the mesh is not hidden behind coincident faces and
//! every line lies on the element faces. The analysis setup's symbols ([`symbols`]) are a layer of
//! their own over the model, a constant size on screen, muted over a results plot.

use fieldcraft_render::glyphs::{Definition, Drawn, GlyphView, Glyphs};
use fieldcraft_render::{Aabb3, Camera, DisplayMesh, Rgb, Scene, SceneFill, SceneLabel, SceneLine, ScenePoint, SceneTri, Vec3};

use crate::theme::{Tokens, rgb};

pub use fieldcraft_engine::view::{Show, Style};

/// Draw the analysis setup's symbols into `s` at the nodes' positions `pos` and symbol unit
/// `unit` (model length, [`fieldcraft_render::glyphs::symbol_unit`]), muted over a results plot,
/// the `highlight`ed definition's in the selection colour.
#[allow(clippy::too_many_arguments)]
pub fn symbols(
    s: &mut Scene,
    glyphs: &Glyphs,
    display: &DisplayMesh,
    show: Show,
    results: bool,
    unit: f64,
    extent: Aabb3,
    highlight: Option<(Definition, &str)>,
    t: &Tokens,
) -> Drawn {
    let colors = t.glyph_colors();
    let colors = if results { colors.over_results(rgb(t.viewport_bottom)) } else { colors };
    let view = GlyphView { show: show.glyphs(), colors: &colors, unit, extent, highlight };
    glyphs.draw(|n| display.node_position(n), &view, s)
}

/// Draw the datums the session's view shows at the model (`bounds`) into `s`, and `selected` (the
/// datum selected in the browser), shown or hidden, highlighted; returns the box around them.
pub fn datums(s: &mut Scene, session: &fieldcraft_engine::Session, bounds: &Aabb3, selected: Option<&str>, t: &Tokens) -> Aabb3 {
    let shown = |name: &str| session.shows(fieldcraft_engine::ItemKind::Datum, name);
    fieldcraft_render::glyphs::datums(&session.model, bounds, &shown, selected, &t.glyph_colors(), s)
}

/// A datum being defined in a form, drawn highlighted (through the part) where OK would put it.
pub fn datum_preview(s: &mut Scene, datum: fieldcraft_model::Datum, bounds: &Aabb3, t: &Tokens) -> Aabb3 {
    const NAME: &str = "preview";
    let mut model = fieldcraft_model::Model::default();
    if model.add_datum(NAME, datum).is_err() {
        return Aabb3::EMPTY;
    }
    fieldcraft_render::glyphs::datums(&model, bounds, &|_| true, Some(NAME), &t.glyph_colors(), s)
}

/// A sphere drawn translucent (a tool's region of influence, such as Relax Nodes'), with its
/// three great circles as lines.
pub fn sphere(s: &mut Scene, c: Vec3, r: f64, color: Rgb) {
    if !(r > 0.0 && r.is_finite()) {
        return;
    }
    const RINGS: usize = 12;
    const SEGMENTS: usize = 24;
    let at = |i: usize, j: usize| {
        let theta = std::f64::consts::PI * i as f64 / RINGS as f64;
        let phi = std::f64::consts::TAU * j as f64 / SEGMENTS as f64;
        Vec3 { x: theta.sin() * phi.cos(), y: theta.sin() * phi.sin(), z: theta.cos() }
    };
    for i in 0..RINGS {
        for j in 0..SEGMENTS {
            let (a, b, d, e) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            for tri in [[a, b, d], [a, d, e]] {
                let n = (tri[0] + tri[1] + tri[2]).normalized().unwrap_or(tri[0]);
                s.fills.push(SceneFill { tri: SceneTri::flat(tri.map(|v| c + v * r), n, color), alpha: 0.18 });
            }
        }
    }
    for k in 0..SEGMENTS {
        let (p, q) = (std::f64::consts::TAU * k as f64 / SEGMENTS as f64, std::f64::consts::TAU * (k + 1) as f64 / SEGMENTS as f64);
        for (u, v) in [
            (Vec3 { x: p.cos(), y: p.sin(), z: 0.0 }, Vec3 { x: q.cos(), y: q.sin(), z: 0.0 }),
            (Vec3 { x: p.cos(), y: 0.0, z: p.sin() }, Vec3 { x: q.cos(), y: 0.0, z: q.sin() }),
            (Vec3 { x: 0.0, y: p.cos(), z: p.sin() }, Vec3 { x: 0.0, y: q.cos(), z: q.sin() }),
        ] {
            s.lines.push(SceneLine { a: c + u * r, b: c + v * r, color, width: 1.0 });
        }
    }
}

/// The light outline round an overlay mark, each side, in points: it reads on the accent fill
/// it crosses.
const HALO: f64 = 1.5;
/// The pieces a dashed overlay line is cut into, odd so it starts and ends on a dash.
const DASHES: usize = 15;
/// How far an overlay axis reaches past the part, as a fraction of the part's half diagonal.
const AXIS_OVERSHOOT: f64 = 0.15;

/// The segments `lines` drawn over everything in `color`, as wide as a selected edge, each first
/// in a wider `halo` outline.
fn haloed(s: &mut Scene, lines: &[(Vec3, Vec3)], color: Rgb, halo: Rgb) {
    let width = crate::selection::EDGE_WIDTH;
    s.on_top.extend(lines.iter().map(|&(a, b)| SceneLine { a, b, color: halo, width: width + 2.0 * HALO }));
    s.on_top.extend(lines.iter().map(|&(a, b)| SceneLine { a, b, color, width }));
}

/// Most curves [`sketch_curves`] draws, and the pieces a curve that is not straight is drawn in.
const MAX_SKETCH_DRAWN: usize = 5_000;
const SKETCH_SEGMENTS: usize = 32;

/// The drawn curves of the design's sketches over everything in `color` with a `halo` outline:
/// those of `sketch` (by name or `F<id>`) when given, only `curves` of it when given (curve ids
/// with no sketch are ignored), else every sketch's. What the open Line Mesh form meshes (#1543).
pub fn sketch_curves(
    s: &mut Scene,
    design: &fieldcraft_geometry::Design,
    sketch: Option<&str>,
    curves: Option<&[String]>,
    color: Rgb,
    halo: Rgb,
) -> Aabb3 {
    let mut bounds = Aabb3::EMPTY;
    let Ok(all) = design.sketch_curves() else { return bounds };
    let m = fieldcraft_engine::units::geometry_point;
    let mut lines = Vec::new();
    // A sketch by its feature id first, else by its name, as `mesh.line.generate` reads it.
    let by_id = sketch.is_some_and(|n| all.iter().any(|sk| format!("F{}", sk.sketch) == n));
    let chosen: Vec<&fieldcraft_geometry::SketchCurves> =
        all.iter().filter(|sk| sketch.is_none_or(|n| if by_id { format!("F{}", sk.sketch) == n } else { sk.name == n })).collect();
    // A selection Run would refuse draws nothing: a sketch whose name another shares (its members
    // would share tags), or a curve the sketch does not have.
    if sketch.is_some() && chosen.iter().any(|sk| all.iter().filter(|o| o.name == sk.name).count() > 1) {
        return bounds;
    }
    // Curve ids name curves of one sketch (the command reads them so): with no sketch chosen yet,
    // every sketch's curves show, whatever ids are typed.
    let curves = curves.filter(|_| sketch.is_some());
    let wanted: Option<std::collections::BTreeSet<&str>> = curves.map(|ids| ids.iter().map(String::as_str).collect());
    if let Some(wanted) = &wanted {
        let have: std::collections::BTreeSet<&str> = chosen.iter().flat_map(|sk| sk.curves.iter()).map(|c| c.id.as_str()).collect();
        if !wanted.is_subset(&have) {
            return bounds;
        }
    }
    for c in
        chosen.iter().flat_map(|sk| sk.curves.iter()).filter(|c| wanted.as_ref().is_none_or(|ids| ids.contains(c.id.as_str()))).take(MAX_SKETCH_DRAWN)
    {
        let straight = c.pieces.iter().all(|p| matches!(p, fieldcraft_geometry::Piece::Line { .. }));
        if straight {
            // Through the pieces' own ends: points equally spaced along the curve would cut the
            // corners between pieces of unequal length.
            lines.extend(c.pieces.iter().filter_map(|p| match p {
                fieldcraft_geometry::Piece::Line { a, b } if a.iter().chain(b).all(|x| x.is_finite()) => Some((Vec3::from(m(*a)), Vec3::from(m(*b)))),
                _ => None,
            }));
            continue;
        }
        let Ok(points) = c.points(SKETCH_SEGMENTS) else { continue };
        lines.extend(points.windows(2).filter_map(|w| match w {
            [a, b] => Some((Vec3::from(m(*a)), Vec3::from(m(*b)))),
            _ => None,
        }));
    }
    for (a, b) in &lines {
        for p in [*a, *b] {
            if p.is_finite() {
                bounds.add(p);
            }
        }
    }
    haloed(s, &lines, color, halo);
    bounds
}

/// The dashes of the line from `a` to `b`: every other one of [`DASHES`] equal pieces.
fn dashes(a: Vec3, b: Vec3) -> Vec<(Vec3, Vec3)> {
    let at = |k: usize| a + (b - a) * (k as f64 / DASHES as f64);
    (0..DASHES).step_by(2).map(|k| (at(k), at(k + 1))).collect()
}

/// A dashed line from `from` to `to`, drawn over everything in `color` with a `halo` outline (its
/// arrowhead is drawn in screen space, a constant size: `viewport::hex_marks`).
pub fn dashed_line(s: &mut Scene, from: Vec3, to: Vec3, color: Rgb, halo: Rgb) {
    if !(from.is_finite() && to.is_finite()) || from.dist(to) == 0.0 {
        return;
    }
    haloed(s, &dashes(from, to), color, halo);
}

/// A swept preview's grid line, in points: the thinnest the viewport draws, so a fine grid reads as
/// lines over the face.
const GRID_WIDTH: f64 = 1.0;
/// The most outline segments a swept preview's layer lines draw: past it every k-th layer is drawn
/// (the last always), so the lines stay a picture of the layers and not a fill.
const MAX_LAYER_SEGMENTS: usize = 200_000;

/// A swept mesh's preview drawn over everything in `color`: the section's quadrilaterals
/// (`quads`, indices into `nodes`), then at each of the `boundaries` layer boundaries past the
/// first, the section's outline with node `v` where `at(k, v)` puts it at boundary `k`. An
/// extrusion carries each node along its path, a sweep moves the section along its path, a
/// revolution turns it about its axis.
pub fn layered_grid(s: &mut Scene, nodes: &[Vec3], quads: &[[u32; 4]], boundaries: usize, at: &dyn Fn(usize, u32) -> Option<Vec3>, color: Rgb) {
    let mut uses: std::collections::BTreeMap<(u32, u32), u32> = std::collections::BTreeMap::new();
    for q in quads {
        for m in 0..4 {
            let (a, b) = (q[m], q[(m + 1) % 4]);
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    let node = |v: u32| nodes.get(v as usize).copied();
    let line = |a: Vec3, b: Vec3| SceneLine { a, b, color, width: GRID_WIDTH };
    s.on_top.extend(uses.keys().filter_map(|&(a, b)| Some(line(node(a)?, node(b)?))));
    let outline: Vec<(u32, u32)> = uses.into_iter().filter(|(_, n)| *n == 1).map(|(e, _)| e).collect();
    let layers = boundaries.saturating_sub(1);
    let stride = outline.len().saturating_mul(layers).div_ceil(MAX_LAYER_SEGMENTS).max(1);
    for k in 1..boundaries {
        if k % stride != 0 && k != layers {
            continue;
        }
        s.on_top.extend(outline.iter().filter_map(|&(a, b)| Some(line(at(k, a)?, at(k, b)?))));
    }
}

/// The rotation-minimising frames along `path`: per point, its unit tangent (from its
/// neighbours, one-sided at the ends) and two unit normals, carried from the first point by the
/// double-reflection method (W. Wang, B. Jüttler, D. Zheng, Y. Liu, "Computation of rotation
/// minimizing frames", ACM Transactions on Graphics 27(1), 2008). A straight path keeps one
/// frame. `None` for fewer than two points, or when two neighbours coincide (no tangent).
pub fn path_frames(path: &[Vec3]) -> Option<Vec<[Vec3; 3]>> {
    let n = path.len();
    if n < 2 {
        return None;
    }
    let tangent = |i: usize| (*path.get((i + 1).min(n - 1))? - *path.get(i.saturating_sub(1))?).normalized();
    let t0 = tangent(0)?;
    // Any normal to start from: across the axis the tangent leans least along.
    let least = [Vec3::X, Vec3::Y, Vec3::Z].into_iter().min_by(|a, b| a.dot(t0).abs().total_cmp(&b.dot(t0).abs()))?;
    let r0 = t0.cross(least).normalized()?;
    let mut frames = vec![[t0, r0, t0.cross(r0)]];
    for i in 1..n {
        let [t, r, _] = *frames.last()?;
        let t1 = tangent(i)?;
        let reflect = |x: Vec3, v: Vec3| {
            let c = v.dot(v);
            if c > 0.0 { x - v * (2.0 * v.dot(x) / c) } else { x }
        };
        // The first reflection maps point i−1 onto point i, the second the reflected tangent onto t1.
        let v1 = *path.get(i)? - *path.get(i - 1)?;
        let (r_l, t_l) = (reflect(r, v1), reflect(t, v1));
        let r1 = reflect(r_l, t1 - t_l).normalized()?;
        frames.push([t1, r1, t1.cross(r1)]);
    }
    Some(frames)
}

/// `p`, placed in the frame of `path`'s first point, carried to the frame of point `k`
/// ([`path_frames`]).
pub fn along_path(p: Vec3, path: &[Vec3], frames: &[[Vec3; 3]], k: usize) -> Option<Vec3> {
    let (start, [t0, r0, s0]) = (*path.first()?, *frames.first()?);
    let (end, [t, r, s]) = (*path.get(k)?, *frames.get(k)?);
    let d = p - start;
    Some(end + t * d.dot(t0) + r * d.dot(r0) + s * d.dot(s0))
}

/// `p` turned by `angle` radians about the axis through `point` along unit `direction`
/// (Rodrigues' rotation formula).
pub fn turned(p: Vec3, point: Vec3, direction: Vec3, angle: f64) -> Vec3 {
    let r = p - point;
    let (sin, cos) = angle.sin_cos();
    point + r * cos + direction.cross(r) * sin + direction * (direction.dot(r) * (1.0 - cos))
}

/// A layered extrusion's layers drawn over everything in `color`: at each layer parameter of
/// `fractions` (0 to 1 along `along` from `start`), the body's actual cross-section there, cut
/// from its tessellation (`positions`, `triangles`), so a layer past a level of a stepped part
/// shows the section it meshes, never the source's outline in the air.
pub fn layer_sections(s: &mut Scene, positions: &[[f64; 3]], triangles: &[[u32; 3]], start: Vec3, along: Vec3, fractions: &[f64], color: Rgb) {
    let Some(normal) = along.normalized() else { return };
    let mut first = Vec::new();
    let Some((&t0, rest)) = fractions.split_first() else { return };
    section(&mut first, positions, triangles, start + along * t0, normal, color);
    let stride = first.len().saturating_mul(fractions.len()).div_ceil(MAX_LAYER_SEGMENTS).max(1);
    s.on_top.extend(first);
    let last = rest.len();
    for (k, &t) in rest.iter().enumerate() {
        if (k + 1) % stride == 0 || k + 1 == last {
            section(&mut s.on_top, positions, triangles, start + along * t, normal, color);
        }
    }
}

/// The segments where the plane through `point` with unit `normal` cuts the triangles: per
/// triangle, between the points where its edges cross the plane. A vertex on the plane counts as
/// on its positive side, so an edge lying in the plane is drawn once and a face in it not at all.
fn section(out: &mut Vec<SceneLine>, positions: &[[f64; 3]], triangles: &[[u32; 3]], point: Vec3, normal: Vec3, color: Rgb) {
    for t in triangles {
        let corner = |i: u32| positions.get(i as usize).map(|p| Vec3::from(*p));
        let (Some(a), Some(b), Some(c)) = (corner(t[0]), corner(t[1]), corner(t[2])) else { continue };
        let p = [a, b, c];
        let d = p.map(|q| (q - point).dot(normal));
        let cut: Vec<Vec3> = [(0, 1), (1, 2), (2, 0)]
            .into_iter()
            .filter(|&(i, j)| (d[i] >= 0.0) != (d[j] >= 0.0))
            .map(|(i, j)| p[i] + (p[j] - p[i]) * (d[i] / (d[i] - d[j])))
            .collect();
        // A triangle that only touches the plane at a corner crosses it nowhere.
        if let [a, b] = cut[..]
            && a.dist(b) > 0.0
        {
            out.push(SceneLine { a, b, color, width: GRID_WIDTH });
        }
    }
}

/// The line through `point` along `dir` across `bounds` and a little past them (an axis through
/// the part), dashed, drawn over everything in `color` with a `halo` outline; returns its ends.
pub fn axis_line(s: &mut Scene, point: Vec3, dir: Vec3, bounds: &Aabb3, color: Rgb, halo: Rgb) -> Option<(Vec3, Vec3)> {
    let d = dir.normalized().filter(|_| point.is_finite() && !bounds.is_empty())?;
    // The point of the line nearest the part's centre, and past the part's half diagonal each way.
    let middle = point + d * (bounds.center() - point).dot(d);
    let reach = 0.5 * bounds.diagonal() * (1.0 + AXIS_OVERSHOOT);
    let (a, b) = (middle - d * reach, middle + d * reach);
    haloed(s, &dashes(a, b), color, halo);
    Some((a, b))
}

/// The scene for `display` drawn in `style` in the theme's colours: the engine's builder, which
/// the headless pictures use too.
pub fn build(display: &DisplayMesh, style: Style, show: Show, t: &Tokens) -> Scene {
    fieldcraft_engine::view::build(display, style, show, &t.palette())
}

/// Whether the seed ticks and their counts are drawn: not while a solve runs (its mesh is not the design's to check).
pub fn seeds_shown(solving: bool) -> bool {
    !solving
}

/// Size of a seed's tick (points).
const SEED_TICK: f64 = 6.0;

/// Draw the model's seeds as ticks at the nodes they put along their edges (the drawn bodies'
/// B-rep edges, [`DisplayMesh::curves`], named by `names`): on each edge the seed that decides it
/// ([`fieldcraft_model::Model::edge_seed`]: its own, else its seeded faces'), the seeded count,
/// spaced by the bias, so a grading shows as ticks crowding toward an end. Where the mesh drawn has
/// another number of element edges along the edge ([`meshed_divisions`]) the ticks are in the
/// error colour, with a label such as `6 seeded, 20 meshed` (#342).
pub fn seeds(s: &mut Scene, model: &fieldcraft_model::Model, names: &[crate::selection::BodyNames], display: &DisplayMesh, t: &Tokens) {
    if model.seeds().is_empty() {
        return;
    }
    let color = rgb(t.warm);
    for run in display.curves.chunk_by(|a, b| a.body == b.body && a.edge == b.edge) {
        let Some(first) = run.first() else { continue };
        let Some(body) = names.get(first.body as usize) else { continue };
        let Some(edge) = body.edge(first.edge) else { continue };
        let lengths: Vec<f64> = run.iter().map(|c| c.a.dist(c.b)).collect();
        let total: f64 = lengths.iter().sum();
        if !(total > 0.0 && total.is_finite()) {
            continue;
        }
        // The scene is in metres; seeds, as the geometry, in millimetres. The edge's length along
        // its exact curve where known, which the engine seeds by: the drawn polyline is shorter.
        let length = body
            .edge_lengths
            .get(first.edge as usize)
            .copied()
            .filter(|l| l.is_finite() && *l > 0.0)
            .unwrap_or_else(|| fieldcraft_engine::units::to_geometry_length(total));
        let Some(seed) = model.edge_seed(&edge, &body.faces_of_edge(first.edge), length) else { continue };
        let count = seed.count(length);
        let divisions = meshed_divisions(display, run, total);
        let color = if divisions > 0 && divisions != count as usize {
            let mid = run.get(run.len() / 2).map_or(first.a, |c| (c.a + c.b) * 0.5);
            s.labels.push(SceneLabel { p: mid, text: format!("{count} seeded, {divisions} meshed"), color: rgb(t.error) });
            rgb(t.error)
        } else {
            color
        };
        // Walk the polyline to each node's arc length.
        let (mut k, mut walked) = (0, 0.0);
        for f in seed.spacing(count) {
            let target = f * total;
            while k + 1 < run.len() && walked + lengths.get(k).copied().unwrap_or(0.0) < target {
                walked += lengths.get(k).copied().unwrap_or(0.0);
                k += 1;
            }
            let (Some(c), Some(l)) = (run.get(k), lengths.get(k)) else { continue };
            let u = if *l > 0.0 { ((target - walked) / l).clamp(0.0, 1.0) } else { 0.0 };
            s.points.push(ScenePoint { p: c.a + (c.b - c.a) * u, color, size: SEED_TICK });
        }
    }
}

/// Width of an edge a size control refines, and size of a point (points).
const REFINED_EDGE: f64 = 4.0;
const REFINED_POINT: f64 = 9.0;

/// Draw the model's size controls (mesh.size.set) where they apply: the faces and bodies they
/// refine tinted on the drawn geometry, the edges as thick lines and the points as dots, a box as its twelve edges, a sphere as
/// [`sphere`] draws one, each labelled with its name and size in `units` (stored in metres).
pub fn sizes(
    s: &mut Scene,
    model: &fieldcraft_model::Model,
    names: &[crate::selection::BodyNames],
    display: &DisplayMesh,
    units: &fieldcraft_model::DisplaySystem,
    t: &Tokens,
) {
    use fieldcraft_model::{Entity, GeometryRef, SizeRegion};
    if model.size_controls().is_empty() {
        return;
    }
    let color = rgb(t.warm);
    for (name, c) in model.size_controls() {
        let size = fieldcraft_model::units::Quantity::Length.format(c.size, units).unwrap_or_else(|_| fieldcraft_model::units::format_number(c.size));
        let text = format!("{name} {size}");
        let v = |p: [f64; 3]| Vec3 { x: p[0], y: p[1], z: p[2] };
        match &c.region {
            SizeRegion::Box { min, max } => {
                let corner = |k: usize| v([0, 1, 2].map(|a| if (k >> a) & 1 == 1 { max[a] } else { min[a] }));
                for k in 0..8usize {
                    for a in 0..3 {
                        if (k >> a) & 1 == 0 {
                            s.lines.push(SceneLine { a: corner(k), b: corner(k | (1 << a)), color, width: 1.5 });
                        }
                    }
                }
                s.labels.push(SceneLabel { p: (corner(0) + corner(7)) * 0.5, text, color });
            }
            SizeRegion::Sphere { center, radius } => {
                sphere(s, v(*center), *radius, color);
                s.labels.push(SceneLabel { p: v(*center), text, color });
            }
            SizeRegion::Geometry(refs) => {
                let (mut sum, mut n) = (Vec3 { x: 0.0, y: 0.0, z: 0.0 }, 0usize);
                for tri in &display.surface_tris {
                    let Some(body) = names.get(tri.body as usize) else { continue };
                    let face = body.faces.get(tri.face as usize).and_then(|f| GeometryRef::face(body.name.clone(), f.clone()).ok());
                    let hit = refs.iter().any(|r| match &r.entity {
                        Entity::Edge(_) | Entity::Vertex(_) => false,
                        Entity::Body => r.body == body.name,
                        _ => face.as_ref().is_some_and(|f| r.selects(f)),
                    });
                    if hit {
                        s.fills.push(SceneFill { tri: SceneTri { p: tri.p, normal: tri.normal, color, normals: tri.normals }, alpha: 0.3 });
                        sum = sum + (tri.p[0] + tri.p[1] + tri.p[2]) * (1.0 / 3.0);
                        n += 1;
                    }
                }
                if refs.iter().any(|r| matches!(r.entity, Entity::Edge(_))) {
                    for run in display.curves.chunk_by(|a, b| a.body == b.body && a.edge == b.edge) {
                        let edge = run.first().and_then(|c| names.get(c.body as usize)?.edge(c.edge));
                        if edge.is_some_and(|e| refs.iter().any(|r| r.selects(&e))) {
                            for c in run {
                                s.lines.push(SceneLine { a: c.a, b: c.b, color, width: REFINED_EDGE });
                                sum = sum + (c.a + c.b) * 0.5;
                                n += 1;
                            }
                        }
                    }
                }
                if refs.iter().any(|r| matches!(r.entity, Entity::Vertex(_))) {
                    for body in names {
                        for (vertex, p) in &body.vertices {
                            if body.vertex(vertex).is_some_and(|v| refs.iter().any(|r| r.selects(&v))) {
                                s.points.push(ScenePoint { p: *p, color, size: REFINED_POINT });
                                sum = sum + *p;
                                n += 1;
                            }
                        }
                    }
                }
                if n > 0 {
                    s.labels.push(SceneLabel { p: sum * (1.0 / n as f64), text, color });
                }
            }
        }
    }
}

/// How many element edges of the drawn mesh lie along the geometry edge `run` (its polyline,
/// `length` long): those whose ends and middle are all on it, counted once per element edge
/// (a quadratic edge is drawn in pieces). 0 when the mesh has none there (not meshed).
///
/// Mesh nodes of an edge sit on it to rounding, so "on it" is [`edge_tolerance`]: nothing
/// nearer than a thin slab's other face or a graded layer is taken in.
fn meshed_divisions(display: &DisplayMesh, run: &[fieldcraft_render::SurfaceCurve], length: f64) -> usize {
    let tol = edge_tolerance(run, length);
    let near = |p: Vec3| run.iter().any(|c| distance_to_segment(p, c.a, c.b) <= tol);
    let mut on: std::collections::BTreeSet<[u32; 2]> = std::collections::BTreeSet::new();
    for e in &display.edges {
        if near(e.p[0]) && near(e.p[1]) && near((e.p[0] + e.p[1]) * 0.5) {
            on.insert(e.corners);
        }
    }
    on.len()
}

/// How far from the polyline `run` a node on its edge may lie: the rounding of the node
/// positions (`length` times the square root of the machine epsilon), and, on a curved edge, the
/// most any vertex stands off the chord through its neighbours (the polyline is a chord of the true
/// curve, which the nodes lie on).
fn edge_tolerance(run: &[fieldcraft_render::SurfaceCurve], length: f64) -> f64 {
    let rounding = length * f64::EPSILON.sqrt();
    let bend = run.windows(2).map(|w| distance_to_segment(w[0].b, w[0].a, w[1].b)).fold(0.0, f64::max);
    rounding.max(bend)
}

fn distance_to_segment(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let k = if len2 > 0.0 { ((p - a).dot(ab) / len2).clamp(0.0, 1.0) } else { 0.0 };
    p.dist(a + ab * k)
}

/// The radius around the camera target that holds the bounds (for the clipping planes).
pub fn radius(b: &Aabb3, cam: &Camera) -> f64 {
    if b.is_empty() { 1.0 } else { (cam.target.dist(b.center()) + b.diagonal() * 0.5).max(fieldcraft_render::MIN_SIZE) }
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::{ElementKind, Model};

    use super::*;

    /// A stepped block's layers are its sections: past the step the outline is the low part's,
    /// and a plane through a face draws that face's rim once, not the face.
    #[test]
    fn layer_sections_cut_the_body_where_each_layer_is() {
        // A box x 0–2, y 0–1, z 0–1 and a step x 0–1, y 0–1, z 1–2, as two closed boxes.
        let mut positions = Vec::new();
        let mut triangles = Vec::new();
        for (lo, hi) in [([0.0, 0.0, 0.0], [2.0, 1.0, 1.0]), ([0.0, 0.0, 1.0], [1.0, 1.0, 2.0])] {
            let base = positions.len() as u32;
            for k in 0..8 {
                positions.push([
                    if k & 1 == 0 { lo[0] } else { hi[0] },
                    if k & 2 == 0 { lo[1] } else { hi[1] },
                    if k & 4 == 0 { lo[2] } else { hi[2] },
                ]);
            }
            for q in [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]] {
                triangles.push([base + q[0], base + q[1], base + q[2]]);
                triangles.push([base + q[0], base + q[2], base + q[3]]);
            }
        }
        let red = Rgb(255, 0, 0);
        let cut = |x: f64| {
            let mut s = Scene::default();
            layer_sections(&mut s, &positions, &triangles, Vec3::from([0.0, 0.5, 0.5]), Vec3::from([2.0, 0.0, 0.0]), &[x / 2.0], red);
            s.on_top
        };
        let high = cut(0.5);
        assert!(high.iter().all(|l| l.a.x == 0.5 && l.b.x == 0.5), "on the plane");
        assert!(high.iter().any(|l| l.a.z > 1.0), "before the step, the section is the whole height");
        let low = cut(1.5);
        assert!(!low.is_empty() && low.iter().all(|l| l.a.z <= 1.0 && l.b.z <= 1.0), "past it, the low part only: {low:?}");
        assert_eq!(cut(2.0).len(), 4, "the end face's rim, once per side");
    }

    #[test]
    fn the_seed_overlay_is_not_drawn_during_a_solve() {
        assert!(seeds_shown(false));
        assert!(!seeds_shown(true));
    }

    #[test]
    fn seeds_draw_ticks_at_their_nodes() {
        use fieldcraft_model::{Bias, BiasToward, Divisions, Entity, GeometryRef, Seed, SeedConstraint};
        let mut d = DisplayMesh::default();
        // Two edges of 10 mm; the first in two segments.
        d.add_curves(&[vec![[0.0; 3], [4.0, 0.0, 0.0], [10.0, 0.0, 0.0]], vec![[0.0; 3], [0.0, 10.0, 0.0]]]);
        let names = [crate::selection::BodyNames {
            name: "B".into(),
            faces: vec![],
            edges: vec!["a|b".into(), "a|c".into()],
            edge_faces: Vec::new(),
            vertices: Vec::new(),
            edge_lengths: Vec::new(),
        }];
        let mut m = Model::default();
        let edge = GeometryRef::new("B", Entity::Edge("a|b".into())).unwrap();
        m.set_seed(Seed::new(edge, Divisions::Count(4), Some(Bias { ratio: 8.0, toward: BiasToward::Start }), SeedConstraint::Exact).unwrap())
            .unwrap();
        let mut s = Scene::default();
        seeds(&mut s, &m, &names, &d, &Tokens::dark());
        let xs: Vec<f64> = s.points.iter().map(|p| p.p.x).collect();
        let want = [0.0, 10.0 / 15.0, 30.0 / 15.0, 70.0 / 15.0, 10.0];
        assert_eq!(xs.len(), 5);
        assert!(xs.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9), "{xs:?}");
        assert!(s.points.iter().all(|p| p.p.y == 0.0), "only the seeded edge has ticks");
        assert!(s.labels.is_empty());
        // A mesh with other divisions on the edge: the ticks turn to the error colour, labelled;
        // with as many, they stay as they are.
        let mesh = |n: u32| {
            let mut d = d.clone();
            d.edges = (0..n)
                .map(|k| {
                    let x = |k: u32| Vec3::new(10.0 * f64::from(k) / f64::from(n), 0.0, 0.0);
                    fieldcraft_render::DisplayEdge {
                        p: [x(k), x(k + 1)],
                        nodes: [k, k + 1],
                        corners: [k, k + 1],
                        feature: true,
                        wire: false,
                        shared: false,
                    }
                })
                .collect();
            // An element edge across the seeded edge is not along it.
            d.edges.push(fieldcraft_render::DisplayEdge {
                p: [Vec3::ZERO, Vec3 { x: 0.0, y: 10.0, z: 0.0 }],
                nodes: [0, 99],
                corners: [0, 99],
                feature: true,
                wire: false,
                shared: false,
            });
            d
        };
        let mut s = Scene::default();
        seeds(&mut s, &m, &names, &mesh(20), &Tokens::dark());
        let error = rgb(Tokens::dark().error);
        assert!(s.points.iter().all(|p| p.color == error));
        assert_eq!(s.labels.iter().map(|l| l.text.as_str()).collect::<Vec<_>>(), ["4 seeded, 20 meshed"]);
        let mut s = Scene::default();
        seeds(&mut s, &m, &names, &mesh(4), &Tokens::dark());
        assert!(s.labels.is_empty(), "the mesh follows the seed");
    }

    /// A seeded edge of a one-cell-deep slab counts only the element edges along it, not the slab's other face.
    #[test]
    fn a_thin_slab_edge_counts_its_own_divisions() {
        use fieldcraft_model::{Divisions, Entity, GeometryRef, Seed, SeedConstraint};
        let mut d = DisplayMesh::default();
        d.add_curves(&[vec![[0.0; 3], [10.0, 0.0, 0.0]]]);
        let names = [crate::selection::BodyNames {
            name: "B".into(),
            faces: vec![],
            edges: vec!["a|b".into()],
            edge_faces: Vec::new(),
            vertices: Vec::new(),
            edge_lengths: Vec::new(),
        }];
        let mut m = Model::default();
        let edge = GeometryRef::new("B", Entity::Edge("a|b".into())).unwrap();
        m.set_seed(Seed::new(edge, Divisions::Count(4), None, SeedConstraint::Exact).unwrap()).unwrap();
        // 4 divisions along the edge and 4 along the slab's other face, 0.001 deep (far below 1 % of the length).
        let x = |k: u32, z: f64| Vec3::new(10.0 * f64::from(k) / 4.0, 0.0, z);
        for (z, base) in [(0.0, 0u32), (1e-3, 10)] {
            for k in 0..4 {
                d.edges.push(fieldcraft_render::DisplayEdge {
                    p: [x(k, z), x(k + 1, z)],
                    nodes: [base + k, base + k + 1],
                    corners: [base + k, base + k + 1],
                    feature: true,
                    wire: false,
                    shared: false,
                });
            }
        }
        let mut s = Scene::default();
        seeds(&mut s, &m, &names, &d, &Tokens::dark());
        assert!(s.labels.is_empty(), "{:?}", s.labels.iter().map(|l| &l.text).collect::<Vec<_>>());
    }

    /// is in metres), and an edge's own seed in its place.
    /// A face seed ticks every edge of its face, each by its own length in millimetres (the scene
    #[test]
    fn face_seeds_draw_ticks_on_every_edge_of_the_face() {
        use fieldcraft_model::{Divisions, Entity, GeometryRef, Seed, SeedConstraint};
        let mut d = DisplayMesh::default();
        // Edges of 10 mm and 5 mm, both bounding face `a`; a third bounds `b` and `c` only.
        d.add_curves(&[vec![[0.0; 3], [0.01, 0.0, 0.0]], vec![[0.0; 3], [0.0, 0.005, 0.0]], vec![[0.0; 3], [0.0, 0.0, 0.01]]]);
        let names = [crate::selection::BodyNames {
            name: "B".into(),
            faces: vec!["a".into(), "b".into(), "c".into()],
            edges: vec!["a|b".into(), "a|c".into(), "b|c".into()],
            edge_faces: vec![vec![0, 1], vec![0, 2], vec![1, 2]],
            vertices: Vec::new(),
            edge_lengths: Vec::new(),
        }];
        let mut m = Model::default();
        m.set_seed(Seed::new(GeometryRef::face("B", "a").unwrap(), Divisions::Size(2.5), None, SeedConstraint::Exact).unwrap()).unwrap();
        let ticks = |m: &Model| {
            let mut s = Scene::default();
            seeds(&mut s, m, &names, &d, &Tokens::dark());
            let along = |axis: usize| s.points.iter().filter(|p| [p.p.x, p.p.y, p.p.z][axis] > 0.0).count();
            (along(0), along(1), along(2))
        };
        // 4 and 2 divisions: 4 and 2 ticks past the shared corner.
        assert_eq!(ticks(&m), (4, 2, 0));
        let edge = GeometryRef::new("B", Entity::Edge("a|c".into())).unwrap();
        m.set_seed(Seed::new(edge, Divisions::Count(5), None, SeedConstraint::Exact).unwrap()).unwrap();
        assert_eq!(ticks(&m), (4, 5, 0));
    }

    /// Over the mesh the geometry's outline is drawn along the element edges on geometry edges,
    /// never the design's tessellation, which lies off the element faces (#260).
    #[test]
    fn geometry_edges_over_the_mesh_follow_its_element_edges() {
        let mut m = Model::default();
        for (i, p) in
            [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]].into_iter().enumerate()
        {
            m.set_node(i as u32 + 1, p).unwrap();
        }
        m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
        let edge = fieldcraft_model::GeometryRef::new("B", fieldcraft_model::Entity::Edge("e".into())).unwrap();
        let tag = m.geometry_tag(&edge).unwrap();
        m.tag_element_edge(1, 1, tag).unwrap();
        let mut d = DisplayMesh::from_model(&m);
        // The design's own edge, a little off the element edge (its chord error).
        d.add_surface(&[[0.0, -0.01, 0.0], [1.0, -0.01, 0.0], [0.5, -0.01, 1.0]], &[[0, 1, 2]], &[0]);
        let t = Tokens::dark();
        let geometry = |s: &Scene| s.lines.iter().filter(|l| l.color == rgb(t.geometry_edge)).map(|l| [l.a, l.b]).collect::<Vec<_>>();
        let s = build(&d, Style::ShadedEdges, Show::DEFAULT, &t);
        assert_eq!(geometry(&s), vec![[Vec3 { x: 0.0, y: 0.0, z: 0.0 }, Vec3 { x: 1.0, y: 0.0, z: 0.0 }]]);
        // Without the mesh the design's edges are drawn.
        let s = build(&d, Style::ShadedEdges, Show { mesh: false, ..Show::DEFAULT }, &t);
        assert_eq!(geometry(&s).len(), 3);
    }

    #[test]
    fn styles_choose_faces_edges_and_nodes() {
        let mut m = Model::default();
        for (i, p) in [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]].into_iter().enumerate() {
            m.set_node(i as u32 + 1, p).unwrap();
        }
        m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        let d = DisplayMesh::from_model(&m);
        let t = Tokens::dark();
        let s = build(&d, Style::ShadedEdges, Show::DEFAULT, &t);
        assert_eq!((s.tris.len(), s.lines.len(), s.points.len()), (4, 6, 0));
        let s = build(&d, Style::Shaded, Show { nodes: true, ..Show::DEFAULT }, &t);
        assert_eq!((s.tris.len(), s.lines.len(), s.points.len()), (4, 0, 4));
        let s = build(&d, Style::ShadedEdges, Show { mesh: false, ..Show::DEFAULT }, &t);
        assert_eq!((s.tris.len(), s.lines.len()), (0, 0), "a hidden mesh draws nothing");
        let s = build(&d, Style::Wireframe, Show::DEFAULT, &t);
        assert_eq!((s.tris.len(), s.lines.len()), (0, 6));
        assert_eq!(s.tris.first().map(|t| t.color), None);
        assert!(radius(&d.bounds, &Camera::default()) > 0.5);
    }

    #[test]
    fn size_controls_draw_where_they_apply() {
        use fieldcraft_model::{SizeControl, SizeRegion};
        let mut m = Model::default();
        m.set_size_control(
            "Zone",
            SizeControl { region: SizeRegion::Box { min: [0.0; 3], max: [1.0; 3] }, size: 0.5, growth: None, project_midside: None },
        )
        .unwrap();
        m.set_size_control(
            "Ball",
            SizeControl { region: SizeRegion::Sphere { center: [0.0; 3], radius: 2.0 }, size: 0.002, growth: None, project_midside: None },
        )
        .unwrap();
        let mut s = Scene::default();
        let units = fieldcraft_model::DisplaySystem::default();
        sizes(&mut s, &m, &[], &DisplayMesh::default(), &units, &Tokens::dark());
        assert!(s.lines.len() >= 12 && !s.fills.is_empty(), "the box's edges and the sphere");
        let mut labels: Vec<&str> = s.labels.iter().map(|l| l.text.as_str()).collect();
        labels.sort();
        assert_eq!(labels, ["Ball 2 mm", "Zone 500 mm"], "sizes in the display units (stored in metres)");
        let mut empty = Scene::default();
        sizes(&mut empty, &Model::default(), &[], &DisplayMesh::default(), &units, &Tokens::dark());
        assert!(empty.lines.is_empty() && empty.labels.is_empty());
    }

    /// The Line Mesh form's overlay: the chosen sketch's curves, or only those it lists, in metres,
    /// and where they are drawn, for framing them.
    #[test]
    fn sketch_curves_draw_what_the_line_mesh_form_meshes() {
        let session = crate::results::tests::hanging_block();
        assert_eq!(session.names(fieldcraft_engine::schema::Collection::Sketch), ["Profile"]);
        let design = session.design.as_deref().unwrap();
        let (color, halo) = (Rgb(255, 0, 0), Rgb(255, 255, 255));
        let drawn = |sketch: Option<&str>, curves: Option<&[String]>| {
            let mut s = Scene::default();
            sketch_curves(&mut s, design, sketch, curves, color, halo);
            s.on_top
        };
        // The 20 × 10 mm profile's four lines, each once in its colour over its halo.
        let all = drawn(Some("Profile"), None);
        assert_eq!(all.iter().filter(|l| l.color == color).count(), 4);
        assert_eq!(all.len(), 8);
        assert!(all.iter().all(|l| l.a.z.abs() < 1e-12 && l.a.x <= 0.02 + 1e-12 && l.b.y <= 0.01 + 1e-12), "{all:?}");
        assert_eq!(drawn(None, None).len(), 8);
        // Curve ids before a sketch is chosen name no sketch's curves yet: every sketch shows.
        let typed = design.sketch_curves().unwrap()[0].curves[0].id.clone();
        assert_eq!(drawn(None, Some(&[typed])).len(), 8);
        let first = design.sketch_curves().unwrap()[0].curves[0].id.clone();
        assert_eq!(drawn(Some("Profile"), Some(&[first])).len(), 2);
        assert!(drawn(Some("Nope"), None).is_empty());
        // A list Run would refuse (a curve the sketch does not have) draws nothing.
        assert!(drawn(Some("Profile"), Some(&[design.sketch_curves().unwrap()[0].curves[0].id.clone(), "typo".to_string()])).is_empty());
        let mut s = Scene::default();
        let bounds = sketch_curves(&mut s, design, Some("Profile"), None, color, halo);
        assert!((bounds.diagonal() - 0.02f64.hypot(0.01)).abs() < 1e-12, "{bounds:?}");
        assert!(sketch_curves(&mut Scene::default(), design, Some("Nope"), None, color, halo).is_empty());
    }

    /// An edge a control refines is drawn as a line and a point as a dot, each labelled; the other
    /// edges and vertices of the body are not.
    #[test]
    fn size_controls_draw_on_edges_and_at_points() {
        use fieldcraft_model::{Entity, GeometryRef, SizeControl, SizeRegion};
        let at = |x: f64| Vec3 { x, y: 0.0, z: 0.0 };
        let names = [crate::selection::BodyNames {
            name: "B".into(),
            faces: Vec::new(),
            edges: vec!["F1|F2".into(), "F1|F3".into()],
            edge_faces: Vec::new(),
            vertices: vec![("F1|F2|F3".into(), at(0.0)), ("F1|F2|F4".into(), at(1.0))],
            edge_lengths: Vec::new(),
        }];
        let curve = |a: f64, b: f64, edge: u32| fieldcraft_render::SurfaceCurve { a: at(a), b: at(b), body: 0, edge };
        let display = DisplayMesh { curves: vec![curve(0.0, 0.5, 0), curve(0.5, 1.0, 0), curve(5.0, 6.0, 1)], ..DisplayMesh::default() };
        let draw = |entity: Entity| {
            let mut m = Model::default();
            let region = SizeRegion::Geometry(vec![GeometryRef::new("B", entity).unwrap()]);
            m.set_size_control("Fine", SizeControl { region, size: 0.002, growth: None, project_midside: None }).unwrap();
            let mut s = Scene::default();
            sizes(&mut s, &m, &names, &display, &fieldcraft_model::DisplaySystem::default(), &Tokens::dark());
            s
        };
        let edge = draw(Entity::Edge("F1|F2".into()));
        assert_eq!((edge.lines.len(), edge.points.len(), edge.labels.len()), (2, 0, 1));
        assert_eq!((edge.labels[0].text.as_str(), edge.labels[0].p), ("Fine 2 mm", at(0.5)));
        let point = draw(Entity::Vertex("F1|F2|F4".into()));
        assert_eq!((point.lines.len(), point.points.len(), point.labels.len()), (0, 1, 1));
        assert_eq!(point.points[0].p, at(1.0));
    }

    /// A section carried round a quarter bend ends square to the path: in the plane across the
    /// end tangent, at the distances it started at; a straight path only moves it.
    #[test]
    fn a_section_turns_with_a_bent_path() {
        let steps = 32;
        let quarter = std::f64::consts::FRAC_PI_2;
        let path: Vec<Vec3> = (0..=steps)
            .map(|i| {
                let a = quarter * i as f64 / steps as f64;
                Vec3::new(10.0 * a.cos(), 10.0 * a.sin(), 0.0)
            })
            .collect();
        let frames = path_frames(&path).unwrap();
        // Each end's tangent is taken from one chord, off the bend's by half a step's angle: the
        // start's tilts the section, the end's the plane it is measured across.
        let off = (quarter / steps as f64 / 2.0).sin();
        for p in [Vec3::new(11.0, 0.0, 0.0), Vec3::new(10.0, 0.0, 1.0), Vec3::new(9.0, 0.0, -1.0)] {
            let q = along_path(p, &path, &frames, steps).unwrap();
            let (from, to) = (p - path[0], q - path[steps]);
            assert!((to.len() - from.len()).abs() < 1e-9, "{q:?}");
            assert!(to.dot(Vec3::new(-1.0, 0.0, 0.0)).abs() <= 2.0 * off * from.len(), "{q:?} leans out of the end section");
        }
        let straight = [Vec3::ZERO, Vec3::new(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, 10.0)];
        let frames = path_frames(&straight).unwrap();
        let q = along_path(Vec3::new(1.0, 2.0, 0.0), &straight, &frames, 2).unwrap();
        assert!(q.dist(Vec3::new(1.0, 2.0, 10.0)) < 1e-12, "{q:?}");
    }
}
