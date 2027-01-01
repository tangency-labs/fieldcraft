//! Headless pictures of a session: the model, its geometry and the results display drawn with
//! the CPU rasterizer of [`fieldcraft_render`], with no window or GPU (the MCP server's
//! screenshots without an app, docs/mcp.md).
//!
//! The picture follows the desktop viewport's conventions: geometry draws as faces with their
//! boundaries while the model has no element faces, then as boundaries only; elements in their
//! kind's colour with their edges; a results view ([`crate::results::ResultsView`]) draws the
//! deformed shape (automatic or chosen scale) with its contour bands, or a fluid step's slice,
//! coloured obstacles and streamlines over the undeformed part ([`crate::flow`]). Animation is not drawn: a
//! picture shows the full deformation (a mode at its positive shape). The analysis setup's
//! symbols ([`fieldcraft_render::glyphs`]) are drawn over the model as the viewport draws them,
//! muted over a results plot (and only those its step used), at their default size on screen
//! once the camera is known.

use fieldcraft_model::ElementKind;
use fieldcraft_render::contour::{Bands, banded, bands_color};
use fieldcraft_render::glyphs::{self, GlyphColors, GlyphShow, GlyphView, Glyphs};
use fieldcraft_render::section::{Plane, clip_scene, mesh_caps, surface_caps};
use fieldcraft_render::{Aabb3, Camera, DisplayMesh, Lighting, Orientation, Rgb, Scene, SceneLine, ScenePoint, SceneTri, SurfaceTri, Vec3};
use serde_json::Value;

use crate::results::{Kind, deformation_unit, displacements, shown_scale};
use crate::{EngineError, Result, Session};

/// The colours of a picture.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Palette {
    /// Background gradient, top to bottom.
    pub background: (Rgb, Rgb),
    pub hex: Rgb,
    pub tet: Rgb,
    pub wedge: Rgb,
    pub pyramid: Rgb,
    pub shell: Rgb,
    pub line_element: Rgb,
    pub mesh_edge: Rgb,
    /// Streamlines when the legend shows another field than velocity: stands out from the
    /// background.
    pub streamline: Rgb,
    /// Nodes, when they are shown.
    pub node: Rgb,
    pub geometry: Rgb,
    pub geometry_edge: Rgb,
    /// The bodies of a design with several, in turn.
    pub bodies: [Rgb; 8],
    /// Faces of nodes without a value in a contour plot.
    pub no_result: Rgb,
    /// The contour colour scale, low to high.
    pub contour: [Rgb; 5],
    /// Values above a clamped legend's maximum.
    pub contour_over: Rgb,
    /// The elements `mesh.quality.mark` marked.
    pub marked: Rgb,
    /// Faces merged for meshing (`geometry.faces.merge`).
    pub merged: Rgb,
    /// The analysis setup's symbols.
    pub glyphs: GlyphColors,
}

/// Values above a clamped legend's maximum (both themes): a deep purple apart from the scale's red.
pub const CONTOUR_OVER: Rgb = Rgb(0x6e, 0x2c, 0x80);

impl Palette {
    /// The desktop app's light theme (its `Tokens::light().palette()`, a test there checks).
    pub const LIGHT: Palette = Palette {
        background: (Rgb(240, 243, 247), Rgb(203, 210, 221)),
        hex: Rgb(0x78, 0x9c, 0xc0),
        tet: Rgb(0x80, 0xb4, 0x8a),
        wedge: Rgb(0xc0, 0xaa, 0x78),
        pyramid: Rgb(0x8c, 0x80, 0xb0),
        shell: Rgb(0xc0, 0x8c, 0x78),
        line_element: Rgb(0xc8, 0x8c, 0x1e),
        mesh_edge: Rgb(0x1e, 0x23, 0x2a),
        streamline: Rgb(0x28, 0x2e, 0x38),
        node: Rgb(0xb4, 0x3c, 0x8c),
        geometry: Rgb(176, 186, 198),
        geometry_edge: Rgb(40, 44, 52),
        bodies: [
            Rgb(0x8f, 0xb4, 0xd9),
            Rgb(0xe0, 0xa4, 0x6c),
            Rgb(0x8c, 0xc4, 0x8a),
            Rgb(0xd6, 0x8c, 0x96),
            Rgb(0xb0, 0x9c, 0xd8),
            Rgb(0xd8, 0xc8, 0x70),
            Rgb(0x7c, 0xc4, 0xc0),
            Rgb(0xc0, 0xa0, 0x84),
        ],
        no_result: Rgb(0x9a, 0xa0, 0xaa),
        contour: [Rgb(0x2b, 0x4f, 0xd8), Rgb(0x2f, 0xb8, 0xe0), Rgb(0x3c, 0xc8, 0x64), Rgb(0xf0, 0xd2, 0x3c), Rgb(0xe0, 0x40, 0x2e)],
        contour_over: CONTOUR_OVER,
        marked: Rgb(214, 54, 54),
        merged: Rgb(222, 150, 30),
        glyphs: GlyphColors {
            constraint: Rgb(0x00, 0x8a, 0xa8),
            load: Rgb(0xd0, 0x24, 0x24),
            interaction: Rgb(0x9a, 0x30, 0xc0),
            thermal: Rgb(0xe8, 0x4c, 0x00),
            label: Rgb(0x26, 0x2a, 0x32),
            datum: Rgb(0x1e, 0x8c, 0x6e),
            contact: Rgb(0x6a, 0x8a, 0x00),
            highlight: Rgb(0xd6, 0x00, 0x7f),
        },
    };

    /// The colour elements of this kind are drawn in.
    pub fn element(&self, kind: ElementKind) -> Rgb {
        match kind {
            ElementKind::Hex8 | ElementKind::Hex20 => self.hex,
            ElementKind::Tet4 | ElementKind::Tet10 => self.tet,
            ElementKind::Wedge6 => self.wedge,
            ElementKind::Pyramid5 | ElementKind::Pyramid13 => self.pyramid,
            ElementKind::Tri3 | ElementKind::Tri6 | ElementKind::Quad4 | ElementKind::Quad8 => self.shell,
            ElementKind::Rod2 | ElementKind::Rod3 | ElementKind::Beam2 | ElementKind::Beam3 => self.line_element,
        }
    }
}

/// How the model is drawn.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Style {
    /// Lit faces with the element edges on them.
    #[default]
    ShadedEdges,
    /// Lit faces only.
    Shaded,
    /// Element edges only.
    Wireframe,
}

impl Style {
    pub const ALL: [Style; 3] = [Style::ShadedEdges, Style::Shaded, Style::Wireframe];
    pub fn label(self) -> &'static str {
        match self {
            Style::ShadedEdges => "Shaded with edges",
            Style::Shaded => "Shaded",
            Style::Wireframe => "Wireframe",
        }
    }
}

/// What is shown (the browser's eye toggles).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Show {
    /// The open design and imported surfaces.
    pub geometry: bool,
    /// Elements.
    pub mesh: bool,
    pub nodes: bool,
    /// Boundary conditions and loads.
    pub loads: bool,
    /// Reference points, couplings and rigid walls.
    pub interactions: bool,
}

impl Show {
    /// Geometry, mesh and the analysis setup, without nodes.
    pub const DEFAULT: Show = Show { geometry: true, mesh: true, nodes: false, loads: true, interactions: true };

    /// The extent of model primitives in these visibility settings.
    pub fn extent(self, display: &DisplayMesh) -> Aabb3 {
        display.visible_bounds(self.mesh, self.geometry, self.nodes)
    }

    pub fn glyphs(self) -> GlyphShow {
        GlyphShow { loads: self.loads, interactions: self.interactions }
    }
}

/// Mesh edge width, geometry edge width, line element width and node size, in points.
const EDGE_WIDTH: f64 = 1.0;
/// The outline width of the bodies drawn beside the mesh, in points.
const CONTEXT_EDGE_WIDTH: f64 = 1.0;
const GEOMETRY_EDGE_WIDTH: f64 = 1.5;
pub(crate) const LINE_ELEMENT_WIDTH: f64 = 3.0;
const NODE_SIZE: f64 = 5.0;

/// Coordinates beyond this magnitude in a camera command are refused.
const MAX_TARGET: f64 = 1e12; // unit-factors: a cap on hostile input
/// Section plane coordinates beyond this magnitude are refused.
pub const MAX_SECTION: f64 = 1e12; // unit-factors: a cap on hostile input
/// A closed surface's volume is well away from 0 when above this fraction of its area times
/// its size.
const ENCLOSES: f64 = 1e-6; // unit-factors: relative to the area times the size
/// The smallest sine of the half angle a perspective fit divides by.
const MIN_SINE: f64 = 1e-6; // unit-factors: the sine of an angle

/// Mesh outlines carry the element color when no shaded surface backs them: in wireframe, and
/// on a body drawn as wireframe ([`fieldcraft_render::DisplayEdge::wire`]), whose edges are drawn in every style.
/// Shaded draws no other element edges. An edge the wire body shares with a shaded one is backed
/// by the shaded face, so it takes the edge colour wherever the shaded body's edges are drawn.
pub(crate) fn mesh_outlines<'a>(display: &'a DisplayMesh, style: Style, p: &Palette) -> impl Iterator<Item = SceneLine> + 'a {
    let (bare, edge) = (p.hex, p.mesh_edge);
    display.edges.iter().filter(move |e| style != Style::Shaded || e.wire).map(move |e| SceneLine {
        a: e.p[0],
        b: e.p[1],
        color: if style == Style::Wireframe || (e.wire && (style == Style::Shaded || !e.shared)) { bare } else { edge },
        width: EDGE_WIDTH,
    })
}

/// The edges of the beams' sections drawn in `style`: as for the other elements none when shaded, and a round
/// section's facets, which are no edges of it, in the wireframe alone.
fn beam_outlines(display: &DisplayMesh, style: Style) -> impl Iterator<Item = &fieldcraft_render::BeamEdge> {
    display.beam_edges.iter().filter(move |e| match style {
        Style::Shaded => false,
        Style::ShadedEdges => !e.facet,
        Style::Wireframe => true,
    })
}

/// The scene for `display` drawn in `style` with `p`'s colours: the one builder of the window's
/// viewport and the headless pictures, so both draw the same model.
///
/// Geometry (the open design, imported surfaces) draws as faces with their boundaries while
/// the model has no element faces; once it is meshed, as its boundaries drawn along the mesh
/// (the element edges on geometry edges), so the mesh is not hidden behind coincident faces and
/// every line lies on the element faces.
pub fn build(display: &DisplayMesh, style: Style, show: Show, p: &Palette) -> Scene {
    let mut s = Scene { background: Some(p.background), ..Default::default() };
    // Geometry faces draw where no element faces cover them.
    let mesh_faces = show.mesh && display.covers_geometry();
    if style != Style::Wireframe {
        if show.mesh {
            // A wireframe body's faces are kept for a results plot only.
            s.tris = display.tris.iter().filter(|d| !d.wire).map(|d| SceneTri::flat(d.p, d.normal, p.element(d.kind))).collect();
            s.tris.extend(display.beam_tris.iter().map(|d| SceneTri::flat(d.p, d.normal, p.element(d.kind))));
        }
        if show.geometry {
            s.tris.extend(surface_scene_tris(display, mesh_faces, p));
        }
    }
    if show.mesh {
        s.lines = mesh_outlines(display, style, p).collect();
        s.lines.extend(beam_outlines(display, style).map(|e| SceneLine { a: e.p[0], b: e.p[1], color: p.mesh_edge, width: EDGE_WIDTH }));
    }
    // Face boundaries in every style: they are the geometry's outline. Over the mesh they are
    // the element edges on geometry edges, so they lie exactly on the element faces; the
    // geometry's own tessellation lies off them by its chord error.
    if show.geometry {
        let color = p.geometry_edge;
        if mesh_faces {
            s.lines.extend(display.edges.iter().filter(|e| e.feature).map(|e| SceneLine { a: e.p[0], b: e.p[1], color, width: GEOMETRY_EDGE_WIDTH }));
            // The outlines of the bodies drawn beside the mesh.
            s.lines.extend(
                display
                    .surface_edges
                    .iter()
                    .zip(&display.surface_edge_bodies)
                    .filter(|(_, b)| display.is_context(**b))
                    .map(|([a, b], _)| SceneLine { a: *a, b: *b, color, width: CONTEXT_EDGE_WIDTH }),
            );
        } else {
            s.lines.extend(display.surface_edges.iter().map(|[a, b]| SceneLine { a: *a, b: *b, color, width: GEOMETRY_EDGE_WIDTH }));
        }
    }
    if show.mesh {
        s.lines.extend(display.lines.iter().map(|l| SceneLine { a: l.a, b: l.b, color: p.element(l.kind), width: LINE_ELEMENT_WIDTH }));
    }
    if show.nodes {
        s.points = display.nodes.iter().map(|n| ScenePoint { p: n.p, color: p.node, size: NODE_SIZE }).collect();
    }
    s
}

/// Take the beams' extruded sections out of `scene`, just [`build`]t of `display` in `style`: their
/// triangles come after the element faces', their edges after the mesh outlines. The beams stay as
/// the lines they are drawn along.
pub(crate) fn drop_beam_sections(scene: &mut Scene, display: &DisplayMesh, style: Style) {
    let drop = |start: usize, count: usize, len: usize| (start + count <= len).then_some(start..start + count);
    if style != Style::Wireframe {
        let faces = display.tris.iter().filter(|t| !t.wire).count();
        if let Some(range) = drop(faces, display.beam_tris.len(), scene.tris.len()) {
            scene.tris.drain(range);
        }
    }
    let outlines = display.edges.iter().filter(|e| style != Style::Shaded || e.wire).count();
    if let Some(range) = drop(outlines, beam_outlines(display, style).count(), scene.lines.len()) {
        scene.lines.drain(range);
    }
}

/// Whether surface `body` of `display` draws as faces: every body while no element faces are
/// drawn (`mesh_faces` false), then only the bodies without elements ([`DisplayMesh::is_context`]).
fn draws_faces(display: &DisplayMesh, body: u32, mesh_faces: bool) -> bool {
    !mesh_faces || display.is_context(body)
}

/// The colour surface `body` draws in: beside the mesh its design's colour, else the palette's
/// geometry colour (or its colour among several bodies).
fn surface_color(display: &DisplayMesh, body: u32, mesh_faces: bool, p: &Palette) -> Rgb {
    if mesh_faces {
        return display.context_color(body, p.geometry);
    }
    if display.bodies <= 1 { p.geometry } else { p.bodies.get(body as usize % p.bodies.len()).copied().unwrap_or(p.geometry) }
}

/// The geometry faces drawn ([`draws_faces`]) as scene triangles.
fn surface_scene_tris<'a>(display: &'a DisplayMesh, mesh_faces: bool, p: &'a Palette) -> impl Iterator<Item = SceneTri> + 'a {
    display.surface_tris.iter().filter(move |d| draws_faces(display, d.body, mesh_faces)).map(move |d| SceneTri {
        p: d.p,
        normal: d.normal,
        color: surface_color(display, d.body, mesh_faces, p),
        normals: d.normals,
        plain: false,
        colors: None,
    })
}

/// Draw the trusses and beams of a contoured mesh in `field`'s bands, as its faces are: `scene` as
/// [`build`] made it of `display`, the line elements the last of its first `drawn` lines and its triangles
/// replaced by the bands. The beams' sections, which went with the triangles, come back in the
/// bands too. A beam without the field ([`Field::on_beams`]) takes the colour of a missing value,
/// not its own, which could be read as one of the legend's, unless `stress` has it on the beam's section.
pub fn contour_line_elements(
    (scene, drawn): (&mut Scene, usize),
    display: &DisplayMesh,
    field: crate::results::Field,
    at: &dyn Fn(u32) -> f64,
    bands: &Bands,
    color: &(impl Fn(Option<u32>) -> Rgb + Sync),
    stress: Option<&crate::beam_plot::BeamPlot>,
) {
    let value = |kind: ElementKind, node: u32| if kind.is_beam() && !field.on_beams() { f64::NAN } else { at(node) };
    match stress {
        Some(plot) => scene.tris.extend(plot.sections(display, bands, color)),
        None => {
            for tri in &display.beam_tris {
                banded(tri.p, tri.nodes.map(|n| value(tri.kind, n)), tri.normal, bands, color, &mut scene.tris);
            }
        }
    }
    let drawn = drawn.min(scene.lines.len());
    let Some(first) = drawn.checked_sub(display.lines.len()) else { return };
    // What was drawn since, such as streamlines, stays.
    let since = scene.lines.split_off(drawn);
    scene.lines.truncate(first);
    if let Some(plot) = stress {
        let own = |i: usize| display.lines.get(i).filter(|l| l.kind.is_beam());
        let own = |i: usize| own(i).map(|l| SceneLine { a: l.a, b: l.b, color: color(None), width: LINE_ELEMENT_WIDTH });
        plot.axes(display, own, true, bands, color, &mut scene.lines);
    }
    for line in display.lines.iter().filter(|l| stress.is_none() || !l.kind.is_beam()) {
        let ends = line.nodes.map(|n| Some(value(line.kind, n)).filter(|v| !v.is_nan()));
        crate::external_view::split_line(line, ends, bands, |a, b, band| {
            scene.lines.push(SceneLine { a, b, color: color(band), width: LINE_ELEMENT_WIDTH });
        });
    }
    scene.lines.extend(since);
}

/// The bodies drawn beside a contoured mesh, as [`build`] draws them: a contour plot replaces the
/// scene's triangles with its bands, then adds these back.
pub fn context_tris<'a>(display: &'a DisplayMesh, p: &'a Palette) -> impl Iterator<Item = SceneTri> + 'a {
    display.surface_tris.iter().filter(|d| display.is_context(d.body)).map(|d| SceneTri {
        p: d.p,
        normal: d.normal,
        color: display.context_color(d.body, p.geometry),
        normals: d.normals,
        plain: true,
        colors: None,
    })
}

/// For each body of the open design named in `bodies` (in the order of their surfaces): whether
/// the model has elements on it, and its colour in the design. Set on a [`DisplayMesh`]
/// (`meshed`, `colors`), it draws the bodies without elements beside the mesh in their own colours.
pub fn body_context(s: &Session, bodies: &[&str]) -> (Vec<bool>, Vec<Option<[u8; 3]>>) {
    let has_elements = |name: &str| !s.model.body_elements(name).is_empty();
    let color = |name: &str| s.design.as_ref().and_then(|d| d.body(name)).and_then(|b| b.color);
    (bodies.iter().map(|b| has_elements(b)).collect(), bodies.iter().map(|b| color(b)).collect())
}

/// A field drawn on a section's mesh caps: the nodal values, the legend's bands and their colours.
pub struct CapField<'a> {
    pub at: &'a dyn Fn(u32) -> f64,
    pub bands: &'a Bands,
    pub color: &'a dyn Fn(Option<u32>) -> Rgb,
}

/// Cut `scene` (built from `drawn` by [`build`], with `show`) by `plane` and close the cut: the
/// mesh's solid elements are sliced on the plane (coloured by kind, or banded by `field`), and
/// the bodies drawn as faces get caps in their own colour. Hidden elements are not sliced, nor,
/// in the model's view (no `field`), the elements of a body drawn as wireframe: a cap would hide
/// what lies behind it; a contour plot keeps them, as its bands do. A
/// surface a grid solve's result is sampled on has no elements: its cut is closed in the colour
/// of a missing value, as its inside has none.
pub fn cut_scene(scene: &mut Scene, s: &Session, drawn: &DisplayMesh, show: Show, plane: &Plane, field: Option<CapField<'_>>, p: &Palette) {
    clip_scene(scene, plane);
    let mesh_faces = show.mesh && drawn.covers_geometry();
    if show.mesh {
        let pos = |label: u32| drawn.node_position(label);
        let mut skipped = s.hidden_elements();
        if field.is_none() {
            skipped.extend(s.wire_elements());
        }
        let caps = mesh_caps(&s.model, &pos, &skipped, plane);
        match &field {
            Some(f) => {
                for c in &caps {
                    banded(c.positions(), c.values(&|l| (f.at)(l)), plane.normal, f.bands, &|b| (f.color)(b), &mut scene.tris);
                }
            }
            None => scene.tris.extend(caps.iter().map(|c| SceneTri::flat(c.positions(), plane.normal, p.element(c.kind)))),
        }
        let sampled = drawn.tris.iter().filter(|t| t.element >= crate::results::GRID_LABELS).map(|t| t.p);
        scene.tris.extend(
            surface_caps(sampled, plane).into_iter().map(|t| SceneTri { plain: true, ..SceneTri::flat(t, plane.normal, shade_cap(p.no_result)) }),
        );
    }
    if show.geometry {
        for body in 0..drawn.bodies {
            if !draws_faces(drawn, body, mesh_faces) {
                continue;
            }
            let color = surface_color(drawn, body, mesh_faces, p);
            let tris = drawn.surface_tris.iter().filter(|t| t.body == body).map(|t| t.p);
            scene
                .tris
                .extend(surface_caps(tris, plane).into_iter().map(|t| SceneTri { plain: true, ..SceneTri::flat(t, plane.normal, shade_cap(color)) }));
        }
    }
}

/// A cap's colour: its body's, a little darker, so the cut face reads apart from the faces it meets.
fn shade_cap(c: Rgb) -> Rgb {
    let d = |v: u8| ((f64::from(v) * CAP_SHADE).round()).clamp(0.0, 255.0) as u8;
    Rgb(d(c.0), d(c.1), d(c.2))
}

/// A cap's colour as a share of its body's.
const CAP_SHADE: f64 = 0.82;

/// The findings of a `geometry.check`, to draw over the design it checked.
#[derive(Clone, Debug, Default)]
pub struct GeometryMarks {
    /// The design checked: the marks are stale once another is open.
    pub design: std::sync::Weak<fieldcraft_geometry::Design>,
    pub marks: Vec<GeometryMark>,
}

/// One finding to draw: its faces, its edge and the point to look at.
#[derive(Clone, Debug, PartialEq)]
pub struct GeometryMark {
    /// The faces by body name and face index.
    pub faces: Vec<(String, u32)>,
    /// A short edge's polyline (empty for the other kinds).
    pub path: Vec<[f64; 3]>,
    pub at: [f64; 3],
    /// A small or sliver face, by body and persistent name: what `geometry.face.absorb`
    /// `from_check` absorbs.
    pub small: Option<(String, String)>,
}

/// The findings of the last `geometry.check`, while the design it checked is still open.
pub fn geometry_marks(s: &Session) -> Option<&GeometryMarks> {
    let marks = s.geometry_marks.as_deref()?;
    let design = s.design.as_ref()?;
    std::sync::Weak::ptr_eq(&marks.design, &std::sync::Arc::downgrade(design)).then_some(marks)
}

/// Marker line width, and the marker dot's diameter, in output pixels.
const MARK_WIDTH: f64 = 4.0;
const MARK_DOT: f64 = 12.0;

/// Draw `marks` over `scene` in `color`: the faces they name recoloured when `faces` (the
/// scene's triangles start with `display`'s surface triangles in order, as they do while no
/// element faces are drawn; `bodies` names the drawn surfaces in order), short edges as thick
/// lines and a dot at each finding's point, both over everything so a feature too small to see
/// at the zoom, or inside the mesh, still shows where it is.
pub fn draw_geometry_marks(scene: &mut Scene, display: &DisplayMesh, bodies: &[&str], marks: &GeometryMarks, faces: bool, color: Rgb) {
    if faces {
        let marked: std::collections::BTreeSet<(u32, u32)> = marks
            .marks
            .iter()
            .flat_map(|m| &m.faces)
            .filter_map(|(body, f)| bodies.iter().position(|b| b == body).and_then(|b| u32::try_from(b).ok()).map(|b| (b, *f)))
            .collect();
        for (t, d) in scene.tris.iter_mut().zip(&display.surface_tris) {
            if marked.contains(&(d.body, d.face)) {
                t.color = color;
            }
        }
    }
    // The marks are on the geometry, in millimetres.
    let point = |p: [f64; 3]| Vec3::from(crate::units::geometry_point(p));
    for m in &marks.marks {
        for w in m.path.windows(2) {
            if let [a, b] = w {
                scene.on_top.push(SceneLine { a: point(*a), b: point(*b), color, width: MARK_WIDTH });
            }
        }
        let at = point(m.at);
        scene.on_top.push(SceneLine { a: at, b: at, color, width: MARK_DOT });
    }
}

/// Draw the merged faces (`geometry.faces.merge`) of the drawn bodies (`bodies`, in the order of
/// their surfaces) in `color`, so each shows as one face in one colour. The scene's triangles
/// start with `display`'s surface triangles in order, as they do while no element faces are drawn.
pub fn draw_merged_faces(scene: &mut Scene, display: &DisplayMesh, s: &Session, bodies: &[&str], color: Rgb) {
    let Some(design) = s.design.as_deref() else { return };
    let merged: std::collections::BTreeSet<(u32, u32)> = bodies
        .iter()
        .enumerate()
        .filter_map(|(i, name)| Some((u32::try_from(i).ok()?, design.body(name)?)))
        .flat_map(|(i, b)| b.merged_faces().into_iter().map(move |(f, _)| (i, f)))
        .collect();
    if merged.is_empty() {
        return;
    }
    for (t, d) in scene.tris.iter_mut().zip(&display.surface_tris) {
        if merged.contains(&(d.body, d.face)) {
            t.color = color;
        }
    }
}

/// What a picture shows besides the image.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Shown {
    /// The solved step drawn, when the results display is on.
    pub step: Option<String>,
    /// The deformation scale factor drawn (0: undeformed).
    pub scale: f64,
    /// The contour field drawn, with its smallest and largest value and their nodes (a fluid
    /// step's: their cells).
    pub contour: Option<(String, (u32, f64), (u32, f64))>,
    /// The beam quantity drawn, its smallest and largest value and their unit (display units).
    pub beams: Option<(String, f64, f64, String)>,
    /// Its smallest and largest value as the display system shows them, and their unit (`contour`
    /// is in SI; a result read from a file has no units and leaves this out).
    pub contour_shown: Option<([f64; 2], Option<String>)>,
    /// Bodies that could not be tessellated for display.
    pub failed: Vec<String>,
    /// Definitions whose symbols are a sample (`Clamp: 400 of 12000 nodes`).
    pub sampled: Vec<String>,
}

/// A section along an axis, as pictures take it (`section: "y=2.5"`): the plane normal to X, Y or
/// Z through `at` (display units; `None`: the middle of the mesh, or of the model drawn), with the
/// half nearer the camera taken away ([`section_plane`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Section {
    /// 0, 1, 2: the plane is normal to X, Y, Z.
    pub axis: usize,
    /// Where the plane crosses the axis; `None` at the middle of the mesh, or of the geometry.
    pub at: Option<f64>,
}

impl Section {
    /// `x`, `y`, `z` (the middle of the mesh) or `x=12.5`.
    pub fn parse(s: &str) -> Option<Section> {
        let (axis, at) = match s.split_once('=') {
            Some((a, v)) => (a, Some(v.trim().parse::<f64>().ok().filter(|v| v.is_finite())?)),
            None => (s, None),
        };
        let axis = ["x", "y", "z"].iter().position(|n| n.eq_ignore_ascii_case(axis.trim()))?;
        Some(Section { axis, at })
    }
}

/// The plane a picture is cut by: `section` when given (in the display units, its near half to
/// the camera, which looks along `-toward`), else the session's own section (`view.section`).
/// An axis section defaults to the middle of the mesh, falling back to the displayed geometry.
pub fn section_plane(s: &Session, section: Option<Section>, display: &DisplayMesh, toward: Vec3) -> Option<Plane> {
    let Some(c) = section else { return s.section };
    let unit = [Vec3::X, Vec3::Y, Vec3::Z].get(c.axis).copied()?;
    axis_section(section_bounds(display), unit, c.at.map(|x| length_si(s, x)), unit.dot(toward) < 0.0)
}

pub(crate) fn section_bounds(display: &DisplayMesh) -> Aabb3 {
    if display.mesh_bounds.is_empty() { Show::DEFAULT.extent(display) } else { display.mesh_bounds }
}

pub(crate) fn axis_section(bounds: Aabb3, axis: Vec3, at: Option<f64>, flip: bool) -> Option<Plane> {
    let centre = if bounds.is_empty() { Vec3::ZERO } else { bounds.center() };
    let middle = centre.dot(axis);
    Plane::new(centre + axis * (at.unwrap_or(middle) - middle), if flip { -axis } else { axis })
}

/// The model's display data with the open design's bodies and the imported surfaces.
pub fn display(s: &Session) -> (DisplayMesh, Vec<String>) {
    let (d, failed, _) = display_parts(s);
    (d, failed)
}

/// [`display`], and the names of the bodies drawn in the order of their surfaces
/// ([`fieldcraft_render::SurfaceTri::body`]).
fn display_parts(s: &Session) -> (DisplayMesh, Vec<String>, Vec<String>) {
    let mut bodies = Vec::new();
    let hidden = s.hidden_elements();
    let mut d = DisplayMesh::from_model_view(&s.model, &hidden, &s.wire_elements());
    let mut failed = Vec::new();
    for body in s.design.iter().flat_map(|d| &d.bodies).filter(|b| s.shows(fieldcraft_io::ItemKind::Body, &b.name)) {
        // SolidCraft's display tessellation, each face in its own (u, v), with surface normals.
        match body.display_mesh() {
            Ok((mut m, normals)) => {
                // A merged face's B-rep faces were tessellated apart: their copies of the points
                // they share differ by up to the weld distance, and would draw as edges.
                if !body.merged_faces().is_empty() {
                    weld_points(&mut m.positions, m.weld_distance);
                }
                // The geometry is in millimetres, the model in metres.
                let positions: Vec<[f64; 3]> = m.positions.iter().map(|p| crate::units::geometry_point(*p)).collect();
                d.add_shaded_surface(&positions, &normals, &m.triangles, &m.tri_face);
                bodies.push(body.name.clone());
            }
            Err(e) => failed.push(format!("{}: {e}", body.name)),
        }
    }
    for surface in s.surfaces.iter().filter(|x| s.shows(fieldcraft_io::ItemKind::Surface, &x.name)) {
        let positions: Vec<[f64; 3]> = surface.mesh.positions.iter().map(|p| crate::units::geometry_point(*p)).collect();
        d.add_surface(&positions, &surface.mesh.triangles, &surface.mesh.tri_face);
        bodies.push(surface.name.clone());
    }
    let names: Vec<&str> = bodies.iter().map(String::as_str).collect();
    (d.meshed, d.colors) = body_context(s, &names);
    (d, failed, bodies)
}

/// Move every point within `distance` of an earlier one (in x order) onto it, so copies of one
/// point are identical.
fn weld_points(positions: &mut [[f64; 3]], distance: f64) {
    let mut order: Vec<usize> = (0..positions.len()).collect();
    order.sort_by(|&a, &b| positions.get(a).map_or(0.0, |p| p[0]).total_cmp(&positions.get(b).map_or(0.0, |p| p[0])));
    let close = |p: [f64; 3], q: [f64; 3]| (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>() <= distance * distance;
    for (k, &i) in order.iter().enumerate() {
        let Some(p) = positions.get(i).copied() else { continue };
        // The earliest point within reach, among those not far behind in x.
        let mut to = p;
        for &j in order.get(..k).unwrap_or_default().iter().rev() {
            let Some(q) = positions.get(j).copied() else { continue };
            if p[0] - q[0] > distance {
                break;
            }
            if close(p, q) {
                to = q;
            }
        }
        if let Some(slot) = positions.get_mut(i) {
            *slot = to;
        }
    }
}

/// The model drawn in the session's style (`view.style`; shaded with element edges by default).
fn model_scene(s: &Session, d: &DisplayMesh, p: &Palette) -> Scene {
    build(d, s.style, Show::DEFAULT, p)
}

/// The elements `mesh.quality.mark` marked (its set), drawn in the marker colour.
pub fn marked(s: &Session) -> std::collections::BTreeSet<u32> {
    s.model.set(crate::cmd::mesh::MARKED_SET).map(|set| set.elements.iter().copied().collect()).unwrap_or_default()
}

/// Colour the faces of the `marked` elements in `scene`, whose triangles start with the element
/// faces of `display` in order (as [`model_scene`] and the app's viewport build them), less the
/// wireframe bodies' faces, which [`build`] leaves out.
pub fn mark(scene: &mut Scene, display: &DisplayMesh, marked: &std::collections::BTreeSet<u32>, color: Rgb) {
    if marked.is_empty() {
        return;
    }
    for (t, d) in scene.tris.iter_mut().zip(display.tris.iter().filter(|d| !d.wire)) {
        if marked.contains(&d.element) {
            t.color = color;
        }
    }
}

/// The model part of a picture: the model or the results view's plot, the shape the symbols sit
/// on (the deformed one of a plot), the box around it and what it shows.
struct Picture {
    scene: Scene,
    drawn: DisplayMesh,
    bounds: Aabb3,
    extent: Aabb3,
    framing_bounds: Aabb3,
    shown: Shown,
    glyphs: Glyphs,
    colors: GlyphColors,
    /// The box around the datums drawn: inside the clipping radius, never framed (#295).
    datums: Aabb3,
    /// The bodies drawn, in the order of their surfaces.
    bodies: Vec<String>,
}

impl Picture {
    /// The setup's symbols at symbol unit `unit` ([`glyphs::symbol_unit`]), in a scene of their
    /// own; notes the definitions drawn with a sample. Returns the box around them.
    fn symbols(&mut self, unit: f64, into: &mut Scene) -> Aabb3 {
        let drawn = &self.drawn;
        let view = GlyphView { show: Show::DEFAULT.glyphs(), colors: &self.colors, unit, extent: self.extent, highlight: None };
        let d = self.glyphs.draw(|label| drawn.node_position(label), &view, into);
        self.shown.sampled = d.notes;
        d.bounds
    }
}

#[derive(Debug)]
pub(super) struct ExternalRange {
    generation: u64,
    field: String,
    association: crate::external_view::Association,
    component: crate::external_view::Component,
    bands: Option<Bands>,
}

impl Session {
    /// All frames of an imported series use the same contour scale for the selected component.
    pub fn external_bands(&self) -> Option<Bands> {
        let view = self.external_view.as_ref()?;
        let field = view.field.as_ref()?;
        let series = self.external_results()?;
        let mut cache = self.external_range.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(range) = cache.as_ref()
            && range.generation == self.external_generation()
            && range.field == *field
            && range.association == view.association
            && range.component == view.component
        {
            return range.bands;
        }
        let bands = view.bands(series);
        *cache = Some(ExternalRange {
            generation: self.external_generation(),
            field: field.clone(),
            association: view.association,
            component: view.component,
            bands,
        });
        bands
    }
}

fn picture(s: &Session, p: &Palette, section: Option<Section>, toward: Vec3) -> Picture {
    if let Some((frame, view)) = crate::external_view::visible(s) {
        let cut = section.map(|c| (Section { at: c.at.map(|x| length_si(s, x)), ..c }, toward));
        let (scene, drawn, shown) = crate::external_view::scene(frame, view, Style::ShadedEdges, Show::DEFAULT, p, s.external_bands(), cut);
        return Picture {
            scene,
            bounds: drawn.bounds,
            extent: Show::DEFAULT.extent(&drawn),
            framing_bounds: Show::DEFAULT.extent(&drawn),
            shown,
            drawn,
            glyphs: Glyphs::default(),
            colors: p.glyphs,
            datums: Aabb3::EMPTY,
            bodies: Vec::new(),
        };
    }
    let (base, failed, bodies) = display_parts(s);
    let extent = Show::DEFAULT.extent(&base);
    let plane = section_plane(s, section, &base, toward);
    let mut shown = Shown { failed, ..Shown::default() };
    // A result with nothing to draw (a grid solve's result on a hidden body) leaves the model.
    let plot = s.results_view.as_ref().and_then(|v| s.latest_result(&v.step).map(|(r, _)| (v, r))).filter(|(_, r)| r.drawn_in(s));
    // Over a results plot, the symbols of what its step used.
    let glyphs = s.glyphs(&base, plot.map(|(v, _)| v.step.as_str()));
    let anchors = |display, extent| glyphs.anchor_bounds(display, Show::DEFAULT.glyphs(), extent);
    let Some((view, result)) = plot else {
        let mut scene = model_scene(s, &base, p);
        mark(&mut scene, &base, &marked(s), p.marked);
        // `bodies` names the drawn surfaces in order.
        let drawn: Vec<&str> = bodies.iter().map(String::as_str).collect();
        if base.tris.is_empty() {
            draw_merged_faces(&mut scene, &base, s, &drawn, p.merged);
        }
        if let Some(marks) = geometry_marks(s) {
            draw_geometry_marks(&mut scene, &base, &drawn, marks, base.tris.is_empty(), p.marked);
        }
        let bounds = base.bounds;
        let mut framing_bounds = extent;
        framing_bounds.union(anchors(&base, extent));
        if let Some(plane) = &plane {
            cut_scene(&mut scene, s, &base, Show::DEFAULT, plane, None, p);
        }
        let shows = |n: &str| s.shows(fieldcraft_io::ItemKind::Datum, n);
        let datums = fieldcraft_render::glyphs::datums(&s.model, &extent, &shows, None, &p.glyphs, &mut scene);
        return Picture { scene, drawn: base, bounds, extent, framing_bounds, shown, glyphs, colors: p.glyphs, datums, bodies };
    };
    shown.step = Some(view.step.clone());
    let colors = p.glyphs.over_results(p.background.1);
    if matches!(result.kind(), Kind::Fluid(_)) {
        // The part as it is, with the flow drawn through and around it.
        let mut scene = model_scene(s, &base, p);
        let mut bounds = base.bounds;
        let mut framing_bounds = extent;
        framing_bounds.union(anchors(&base, extent));
        let names: Vec<&str> = bodies.iter().map(String::as_str).collect();
        if let Ok(fp) = crate::flow::plot_with_surfaces(view, result, &s.traced, s, &base, &names) {
            if let Some(c) = &fp.contour {
                let cell = |(k, v): (usize, f64)| (u32::try_from(k).unwrap_or(u32::MAX), v);
                shown.contour = Some((c.field.id().to_string(), cell(c.min), cell(c.max)));
                shown.contour_shown = Some(([c.min.1, c.max.1].map(|v| c.field.shown(result, v, s.units())), c.field.unit(result, s.units())));
            }
            crate::flow::draw(&fp, &mut scene, &crate::flow::FlowColors { stops: &p.contour, over: p.contour_over, plain: p.streamline });
            bounds.union(fp.bounds());
            framing_bounds.union(fp.bounds());
        }
        return Picture { scene, drawn: base, bounds, extent, framing_bounds, shown, glyphs, colors, datums: Aabb3::EMPTY, bodies };
    }
    // A grid solve's result is drawn on the surface it was sampled on, not on the model's mesh.
    let names: Vec<&str> = bodies.iter().map(String::as_str).collect();
    let own = result.own_display(&base, &names, |b| s.shows(fieldcraft_io::ItemKind::Body, b));
    let base = own.as_ref().unwrap_or(&base);
    let pick = view.pick();
    let nodes = result.nodes();
    let u = displacements(result, pick).unwrap_or(&[]);
    // Beams are bent by the sections they were solved with: those of a model changed since would bend them otherwise.
    let bends = s.latest_result(&view.step).is_some_and(|(_, current)| current);
    let scale = if !view.deformed {
        0.0
    } else {
        shown_scale(view, bends.then_some(&s.model), result, pick, Show::DEFAULT.extent(base).diagonal(), s.units())
    };
    shown.scale = scale;
    let factor = scale * deformation_unit(result, s.units());
    let mut drawn = base.displaced(|label| {
        let i = nodes.binary_search(&label).ok()?;
        u.get(i).map(|d| Vec3::from(*d) * factor)
    });
    if let Some(turns) = crate::beam_shape::rotations(result, pick).filter(|_| bends && factor != 0.0) {
        let motion = |label: u32| {
            let i = nodes.binary_search(&label).ok()?;
            Some([Vec3::from(*u.get(i)?) * factor, Vec3::from(*turns.get(i)?) * factor])
        };
        crate::beam_shape::bend(&mut drawn, base, &s.model, result, &motion, factor);
    }
    // The sampled surfaces are their bodies' too, for a camera target that names a body: as
    // the faces of a mesh, they are not drawn again as geometry (their bodies are no context
    // bodies).
    if let (Some(_), Some(grid)) = (&own, result.grid()) {
        // Each body of the result by its place among the bodies drawn.
        let places: Vec<Option<u32>> =
            grid.bodies.iter().map(|name| bodies.iter().position(|b| b == name).and_then(|place| u32::try_from(place).ok())).collect();
        let body = |t: &fieldcraft_render::DisplayTri| places.get(grid.face_of(t.nodes[0])?.body).copied().flatten();
        let sampled = drawn.tris.iter().filter_map(|t| Some(SurfaceTri { p: t.p, normal: t.normal, normals: None, body: body(t)?, face: u32::MAX }));
        drawn.surface_tris.extend(sampled.collect::<Vec<_>>());
    }
    // A finite-volume step's field is nodal, drawn on the mesh as any other; its slice and streamlines go over it. A
    // slice takes the faces of the cells it cuts away, which would hide it.
    let fv = match result.kind() {
        Kind::FluidFv(f) => Some(f),
        _ => None,
    };
    let flow = fv.and_then(|_| crate::flow::plot_fv(s, view, result, &s.traced).ok());
    let cut = flow.as_ref().and_then(|f| f.cut.as_ref());
    if let (Some(f), Some(_)) = (fv, cut) {
        drawn = drawn.without_elements(&f.cells);
    }
    let mut scene = model_scene(s, &drawn, p);
    // A flat flow model is shown in its own colours.
    let flat = fv.is_some_and(|f| f.normal.is_some());
    if flat {
        scene.lighting = Lighting::Unlit;
    }
    let mut diagrams = Aabb3::EMPTY;
    if let (Some(beams), Kind::Static(solved)) = (&view.beams, result.kind())
        && let Ok(plot) = crate::beam_plot::BeamPlot::new(s, solved, beams, view.bands, s.units())
    {
        let plot = plot.in_view(view, s.units());
        let size = Show::DEFAULT.extent(base).diagonal();
        let color = |band: Option<u32>| band.map_or(p.no_result, |k| bands_color(&p.contour, p.contour_over, &plot.bands, k));
        scene.lighting = Lighting::Contour;
        diagrams = plot.draw(&mut scene, &drawn, s.style, size, &color, p.mesh_edge);
        let labels = plot.labels(&drawn, size, p.glyphs.label, crate::beam_plot::short);
        scene.labels.extend(labels.into_iter().filter(|l| plane.is_none_or(|cut| cut.distance(l.p) <= 0.0)));
        shown.beams = Some((beams.quantity.id().to_string(), plot.min.value, plot.max.value, plot.unit));
    }
    let contour = view.contour.and_then(|field| {
        if field.needs_current_solve() && !s.latest_result(&view.step).is_some_and(|(_, current)| current) {
            return None;
        }
        let mut values = s.field_values(result, field, pick).ok()?;
        // The range (and the bands) follow what is drawn: the points of a grid result's hidden
        // body have no value.
        for (v, label) in values.iter_mut().zip(nodes) {
            if own.is_some() && base.node_position(*label).is_none() {
                *v = f64::NAN;
            }
        }
        let (min, max) = crate::results::plot_range(field, nodes, &values)?;
        Some((field, min, max, values))
    });
    let elements = scene.lines.len();
    // Before the section, which cuts the streamlines too.
    if let Some(f) = &flow {
        crate::flow::draw(f, &mut scene, &crate::flow::FlowColors { stops: &p.contour, over: p.contour_over, plain: p.streamline });
    }
    if let Some((field, min, max, mut values)) = contour {
        let extrema = if field == crate::results::Field::SafetyFactor {
            crate::results::safety_factor_extrema(nodes, &values).unwrap_or((min, max))
        } else if field.is_fatigue() {
            crate::results::fatigue_extrema(nodes, &values).unwrap_or((min, max))
        } else {
            (min, max)
        };
        shown.contour = Some((field.id().to_string(), extrema.0, extrema.1));
        // The automatic range of a finite-volume step leaves out its wall layer, whose shear dwarfs the flow off it.
        // The beams' von Mises stress, on their sections and in the same bands.
        let stress = match (field, result.kind()) {
            (crate::results::Field::VonMises, Kind::Static(solved)) => crate::beam_plot::BeamPlot::beside(
                s,
                solved,
                view.bands,
                &fieldcraft_model::DisplaySystem::new(fieldcraft_model::units::Preset::MKgS),
            ),
            _ => None,
        };
        // The beams' ends of the range are the picture's where they are further out.
        let (mut min, mut max, mut extrema) = (min, max, extrema);
        if let Some(b) = &stress {
            if b.min.value < min.1 {
                (min, extrema.0) = ((b.min.node, b.min.value), (b.min.node, b.min.value));
            }
            if b.max.value > max.1 {
                (max, extrema.1) = ((b.max.node, b.max.value), (b.max.node, b.max.value));
            }
            shown.contour = Some((field.id().to_string(), extrema.0, extrema.1));
        }
        let mut bands = match fv.map(|f| crate::fv::fields::wall_nodes(&s.model, f)).filter(|w| !w.is_empty()) {
            Some(wall) => {
                let (lo, hi) = fieldcraft_render::contour::layer_range(nodes, &values, &wall, field.is_signed()).range;
                view.bands(lo, hi)
            }
            None => view.bands(min.1, max.1),
        };
        shown.contour_shown = Some(([extrema.0.1, extrema.1.1].map(|v| field.shown(result, v, s.units())), field.unit(result, s.units())));
        if field == crate::results::Field::SafetyFactor {
            crate::results::safety_factor_plot_values(&mut values, &mut bands);
        } else if field.is_fatigue() {
            // After the extrema: the infinite nodes are drawn at the top of the scale.
            crate::results::fatigue_plot_values(&mut values, &bands);
        }
        let at = |label: u32| nodes.binary_search(&label).ok().and_then(|i| values.get(i).copied()).unwrap_or(f64::NAN);
        let color = |band: Option<u32>| band.map_or(p.no_result, |k| bands_color(&p.contour, p.contour_over, &bands, k));
        scene.lighting = if flat { Lighting::Unlit } else { Lighting::Contour };
        scene.tris.clear();
        for tri in &drawn.tris {
            banded(tri.p, tri.nodes.map(at), tri.normal, &bands, &color, &mut scene.tris);
        }
        contour_line_elements((&mut scene, elements), &drawn, field, &at, &bands, &color, stress.as_ref());
        scene.tris.extend(context_tris(&drawn, p));
        if let Some(cut) = cut {
            crate::flow::draw_cut(cut, &at, &bands, &color, &mut scene);
        }
        if let Some(plane) = &plane {
            cut_scene(&mut scene, s, &drawn, Show::DEFAULT, plane, Some(CapField { at: &at, bands: &bands, color: &color }), p);
        }
    } else if let Some(plane) = &plane {
        cut_scene(&mut scene, s, &drawn, Show::DEFAULT, plane, None, p);
    }
    let mut bounds = base.bounds;
    bounds.union(drawn.bounds);
    let extent = Show::DEFAULT.extent(&drawn);
    let mut framing_bounds = extent;
    framing_bounds.union(anchors(&drawn, extent));
    if let Some(f) = &flow {
        bounds.union(f.bounds());
        framing_bounds.union(f.bounds());
    }
    bounds.union(diagrams);
    framing_bounds.union(diagrams);
    Picture { scene, drawn, bounds, extent, framing_bounds, shown, glyphs, colors, datums: Aabb3::EMPTY, bodies }
}

/// The scene of the session (the model, or the results view's plot) with the setup's symbols
/// at the model's own symbol unit, the box around it, and what it shows.
pub fn scene(s: &Session, p: &Palette) -> (Scene, Aabb3, Shown) {
    let mut pic = picture(s, p, None, Vec3::Z);
    let mut symbols = Scene::default();
    let b = pic.symbols(f64::NAN, &mut symbols);
    let mut scene = pic.scene;
    scene.append(symbols);
    pic.framing_bounds.union(b);
    (scene, pic.framing_bounds, pic.shown)
}

/// A camera orientation from JSON, `{"yaw": …, "pitch": …, "distance"?: …}`: degrees, and the
/// distance from the target in the display units' length (converted where the session draws it) (the control channel's `ui.camera`, the MCP
/// `screenshot` tool's `camera`). Hostile input is refused or clamped
/// ([`Orientation::checked`]).
pub fn orientation(p: &Value) -> Result<Orientation> {
    let bad = |m: &str| EngineError::Params(format!("camera: {m}"));
    let o = p.as_object().ok_or_else(|| bad("an object {yaw, pitch, distance?} in degrees"))?;
    if let Some(k) = o.keys().find(|k| !matches!(k.as_str(), "yaw" | "pitch" | "distance")) {
        return Err(bad(&format!("unknown field `{}` (yaw, pitch, distance)", k.chars().take(40).collect::<String>())));
    }
    let number = |k: &str| o.get(k).filter(|v| !v.is_null()).map(|v| v.as_f64().ok_or_else(|| bad(&format!("`{k}` must be a number"))));
    let yaw = number("yaw").ok_or_else(|| bad("`yaw` (degrees) is required"))??;
    let pitch = number("pitch").ok_or_else(|| bad("`pitch` (degrees) is required"))??;
    let distance = number("distance").transpose()?;
    Orientation::checked(yaw, pitch, distance).ok_or_else(|| bad("`yaw` and `pitch` must be finite and `distance` finite and above 0"))
}

/// What a camera looks at: a point, or the centre of mass or of the bounding box of the bodies
/// named (every body drawn when `None`).
#[derive(Clone, Debug, PartialEq)]
pub enum Target {
    Point(Vec3),
    Mass(Option<Vec<String>>),
    Bbox(Option<Vec<String>>),
}

impl Target {
    /// The default: the centre of mass of the model drawn, so a sweep of yaws orbits it.
    pub const MODEL: Target = Target::Mass(None);

    fn bodies(&self) -> Option<&[String]> {
        match self {
            Target::Point(_) => None,
            Target::Mass(b) | Target::Bbox(b) => b.as_deref(),
        }
    }

    /// The JSON form [`camera`] reads.
    pub fn json(&self) -> Value {
        let center = |what: &str, bodies: &Option<Vec<String>>| match bodies {
            Some(b) => serde_json::json!({"center_of": what, "bodies": b}),
            None => serde_json::json!({"center_of": what}),
        };
        match self {
            Target::Point(p) => serde_json::json!([p.x, p.y, p.z]),
            Target::Mass(b) => center("mass", b),
            Target::Bbox(b) => center("bbox", b),
        }
    }
}

/// A camera aimed as agents give it ([`camera`]): an orientation, what it looks at, whether its
/// distance fits the target's bodies to the frame, and a perspective field of view.
#[derive(Clone, Debug, PartialEq)]
pub struct Aim {
    pub at: Orientation,
    /// `None` keeps the camera's target; a picture of its own aims at
    /// [`Target::MODEL`].
    pub target: Option<Target>,
    /// Without a distance: the target's bodies fill the frame from this direction. Otherwise the
    /// distance keeps the whole model in the frame from every direction, so a sweep keeps its
    /// size.
    pub fit: bool,
    /// Vertical field of view in degrees; 0 is orthographic.
    pub fov: Option<f64>,
    /// The roll about the line of sight in degrees, in (−180, 180] (0: upright, what a camera
    /// saved before the roll existed has).
    pub roll: f64,
    /// A box the picture fits, instead of a target and a distance: its centre is the target and the distance fits
    /// it to the frame at the viewport's aspect (the Fit path, [`Camera::fit_about`]).
    pub fit_box: Option<Aabb3>,
}

impl Aim {
    /// Largest field of view, in degrees.
    pub const MAX_FOV: f64 = 150.0;
    /// Most bodies a target names.
    pub const MAX_BODIES: usize = 1000;

    /// Looking from `at`, with the target left as it is.
    pub fn new(at: Orientation) -> Self {
        Aim { at, target: None, fit: false, fov: None, roll: 0.0, fit_box: None }
    }

    /// The same, aimed at [`Target::MODEL`] unless it names a target: as a picture of its own is.
    pub fn targeted(&self) -> Aim {
        Aim { target: Some(self.target.clone().unwrap_or(Target::MODEL)), ..self.clone() }
    }

    /// The JSON form [`camera`] reads.
    pub fn json(&self) -> Value {
        let mut v = serde_json::json!({"yaw": self.at.yaw, "pitch": self.at.pitch});
        if let Some(d) = self.at.distance {
            v["distance"] = d.into();
        }
        if let Some(t) = &self.target {
            v["target"] = t.json();
        }
        if self.fit {
            v["fit"] = true.into();
        }
        if let Some(f) = self.fov {
            v["fov"] = f.into();
        }
        if self.roll != 0.0 {
            v["roll"] = self.roll.into();
        }
        if let Some(b) = &self.fit_box {
            v["box"] = serde_json::json!({"min": [b.min.x, b.min.y, b.min.z], "max": [b.max.x, b.max.y, b.max.z]});
        }
        v
    }
}

/// A camera from JSON: [`orientation`]'s `{yaw, pitch, distance?}` and `target`: `[x, y, z]` or
/// `{"center_of": "mass" | "bbox", "bodies"?: [names]}`; `fit` (the target's bodies fill the
/// frame; not with a distance; with `bodies: [names]` it fits those bodies' box), `fov` (vertical, degrees, 0 orthographic) and `roll` (about the
/// line of sight, degrees, wrapped to (−180, 180]). Hostile input is refused or clamped.
pub fn camera(p: &Value) -> Result<Aim> {
    let bad = |m: &str| EngineError::Params(format!("camera: {m}"));
    let o = p.as_object().ok_or_else(|| bad("an object {yaw, pitch, distance?, target?, fit?, box?, fov?, roll?}"))?;
    if let Some(k) = o.keys().find(|k| !matches!(k.as_str(), "yaw" | "pitch" | "distance" | "target" | "fit" | "bodies" | "box" | "fov" | "roll")) {
        return Err(bad(&format!(
            "unknown field `{}` (yaw, pitch, distance, target, fit, bodies, box, fov, roll)",
            k.chars().take(40).collect::<String>()
        )));
    }
    let given = |k: &str| o.get(k).filter(|v| !v.is_null());
    let mut core = serde_json::Map::new();
    for k in ["yaw", "pitch", "distance"] {
        if let Some(v) = given(k) {
            core.insert(k.into(), v.clone());
        }
    }
    let at = orientation(&Value::Object(core))?;
    let mut target = given("target").map(target).transpose()?;
    let fit = match given("fit") {
        None => false,
        Some(v) => v.as_bool().ok_or_else(|| bad("`fit` must be true or false"))?,
    };
    if fit && at.distance.is_some() {
        return Err(bad("give `distance` or `fit`, not both"));
    }
    if let Some(b) = given("bodies") {
        if !fit {
            return Err(bad("`bodies` needs `fit: true`"));
        }
        if target.is_some() {
            return Err(bad("give `bodies` or `target`, not both"));
        }
        target = Some(Target::Bbox(Some(body_names(b).map_err(|m| bad(&m))?)));
    }
    let fit_box = given("box").map(box_of).transpose()?;
    if fit_box.is_some() && (at.distance.is_some() || target.is_some() || fit) {
        return Err(bad("give `box` alone, or `target` with `distance` or `fit`"));
    }
    let fov = match given("fov") {
        None => None,
        Some(v) => Some(
            v.as_f64()
                .filter(|f| f.is_finite() && (0.0..=Aim::MAX_FOV).contains(f))
                .ok_or_else(|| bad(&format!("`fov` must be a number of degrees from 0 (orthographic) to {}", Aim::MAX_FOV)))?,
        ),
    };
    let roll = match given("roll") {
        None => 0.0,
        Some(v) => {
            let r = v.as_f64().filter(|r| r.is_finite()).ok_or_else(|| bad("`roll` must be a finite number of degrees"))?;
            let r = r.rem_euclid(360.0);
            if r > 180.0 { r - 360.0 } else { r }
        }
    };
    Ok(Aim { at, target, fit, fov, roll, fit_box })
}

/// A camera's `box`: `{min: [x, y, z], max: [x, y, z]}`, each corner below the other in every axis.
fn box_of(v: &Value) -> Result<Aabb3> {
    let bad = |m: &str| EngineError::Params(format!("camera: box {m}"));
    let o = v.as_object().ok_or_else(|| bad("must be {min: [x, y, z], max: [x, y, z]}"))?;
    if let Some(k) = o.keys().find(|k| !matches!(k.as_str(), "min" | "max")) {
        return Err(bad(&format!("has an unknown field `{}` (min, max)", k.chars().take(40).collect::<String>())));
    }
    let corner = |k: &str| -> Result<Vec3> {
        let v = o.get(k).ok_or_else(|| bad(&format!("needs `{k}`")))?;
        match target(v)? {
            Target::Point(p) => Ok(p),
            _ => Err(bad(&format!("`{k}` must be [x, y, z]"))),
        }
    };
    let (min, max) = (corner("min")?, corner("max")?);
    if !(min.x < max.x && min.y < max.y && min.z < max.z) {
        return Err(bad("`min` must be below `max` in every axis"));
    }
    Ok(Aabb3 { min, max })
}

/// A list of 1 to [`Aim::MAX_BODIES`] body names.
fn body_names(v: &Value) -> std::result::Result<Vec<String>, String> {
    let a = v
        .as_array()
        .filter(|a| !a.is_empty() && a.len() <= Aim::MAX_BODIES)
        .ok_or_else(|| format!("bodies must be a list of 1 to {} names", Aim::MAX_BODIES))?;
    a.iter().map(|n| n.as_str().map(str::to_string).ok_or_else(|| "bodies must be names".to_string())).collect()
}

fn target(v: &Value) -> Result<Target> {
    let bad = |m: &str| EngineError::Params(format!("camera: target {m}"));
    if let Some(a) = v.as_array() {
        let c: Vec<f64> = a.iter().filter_map(Value::as_f64).filter(|x| x.is_finite() && x.abs() <= MAX_TARGET).collect();
        return match c[..] {
            [x, y, z] if a.len() == 3 => Ok(Target::Point(Vec3::new(x, y, z))),
            _ => Err(bad("must be [x, y, z] (finite numbers)")),
        };
    }
    let o = v.as_object().ok_or_else(|| bad("must be [x, y, z] or {center_of: mass | bbox, bodies?}"))?;
    if let Some(k) = o.keys().find(|k| !matches!(k.as_str(), "center_of" | "bodies")) {
        return Err(bad(&format!("has an unknown field `{}` (center_of, bodies)", k.chars().take(40).collect::<String>())));
    }
    let bodies = match o.get("bodies").filter(|v| !v.is_null()) {
        None => None,
        Some(b) => Some(body_names(b).map_err(|m| bad(&m))?),
    };
    match o.get("center_of").and_then(Value::as_str).unwrap_or("mass") {
        "mass" => Ok(Target::Mass(bodies)),
        "bbox" => Ok(Target::Bbox(bodies)),
        other => Err(bad(&format!("center_of `{}`: mass or bbox", other.chars().take(40).collect::<String>()))),
    }
}

/// The centre of mass of the solid a closed triangle surface bounds (the divergence theorem), or
/// the centre of area of an open one; `None` without triangles.
fn centre_of_mass<'a>(tris: impl Iterator<Item = &'a [Vec3; 3]>) -> Option<Vec3> {
    let (mut volume, mut moment, mut area, mut areal) = (0.0, Vec3::ZERO, 0.0, Vec3::ZERO);
    for [a, b, c] in tris {
        let v = a.dot(b.cross(*c)) / 6.0;
        volume += v;
        moment = moment + (*a + *b + *c) * (v / 4.0);
        let s = (*b - *a).cross(*c - *a).len() * 0.5;
        area += s;
        areal = areal + (*a + *b + *c) * (s / 3.0);
    }
    if !(area > 0.0) {
        return None;
    }
    // A closed surface's volume is well away from 0 compared with its area times its size;
    // an open one (a shell) has none worth the name.
    let size = area.sqrt();
    let c = if volume.abs() > ENCLOSES * area * size { moment * (1.0 / volume) } else { areal * (1.0 / area) };
    c.is_finite().then_some(c)
}

/// The point and box of the named bodies' surfaces.
fn named_target<'a>(target: &Target, names: &[&str], surfaces: impl Iterator<Item = (usize, &'a [Vec3; 3])>, extent: Aabb3) -> Result<(Vec3, Aabb3)> {
    let mut picked = Vec::new();
    for name in target.bodies().unwrap_or_default() {
        let i = names.iter().position(|&b| b == name.as_str()).ok_or_else(|| {
            EngineError::Params(format!(
                "camera: no body `{}` is drawn (drawn: {})",
                name.chars().take(80).collect::<String>(),
                if names.is_empty() { "none".into() } else { names.join(", ") }
            ))
        })?;
        picked.push(i);
    }
    let mut bounds = Aabb3::EMPTY;
    let surfaces = surfaces.filter(|(body, _)| picked.contains(body)).map(|(_, p)| p).inspect(|tri| {
        for &p in *tri {
            bounds.add(p);
        }
    });
    let mass = if matches!(target, Target::Mass(_)) {
        centre_of_mass(surfaces)
    } else {
        surfaces.for_each(drop);
        None
    };
    let centre = if bounds.is_empty() { extent.center() } else { bounds.center() };
    Ok((mass.unwrap_or(centre), bounds))
}

fn model_target(target: &Target, display: &DisplayMesh, show: Show, extent: Aabb3) -> Vec3 {
    match target {
        Target::Point(p) => *p,
        Target::Bbox(_) => extent.center(),
        Target::Mass(_) => {
            let centre = if show.mesh && !display.tris.is_empty() {
                centre_of_mass(display.tris.iter().map(|t| &t.p))
            } else if show.geometry {
                centre_of_mass(display.surface_tris.iter().map(|t| &t.p))
            } else {
                None
            };
            centre.unwrap_or_else(|| extent.center())
        }
    }
}

/// Turn the camera and, with a target, set its pivot and distance.
fn aimed(aim: &Aim, cam: Camera, aspect: f64, bounds: Aabb3, resolve: impl FnOnce(&Target) -> Result<(Vec3, Aabb3)>) -> Result<Camera> {
    let mut cam = aimed_upright(aim, cam, aspect, bounds, resolve)?;
    // Turning to an orientation stands the view upright; the roll comes last.
    cam.roll = aim.roll.to_radians();
    Ok(cam)
}

fn aimed_upright(aim: &Aim, mut cam: Camera, aspect: f64, bounds: Aabb3, resolve: impl FnOnce(&Target) -> Result<(Vec3, Aabb3)>) -> Result<Camera> {
    cam.orient(&Orientation { distance: None, ..aim.at });
    if let Some(f) = aim.fov {
        cam.fov = f.to_radians();
    }
    if let Some(b) = &aim.fit_box {
        cam.target = Vec3::new(0.5 * (b.min.x + b.max.x), 0.5 * (b.min.y + b.max.y), 0.5 * (b.min.z + b.max.z));
        cam.roll = aim.roll.to_radians();
        cam.fit_about(b, aspect);
        return Ok(cam);
    }
    let Some(target) = &aim.target else {
        cam.orient(&aim.at);
        return Ok(cam);
    };
    let (point, framed) = resolve(target)?;
    if !point.is_finite() {
        return Ok(cam);
    }
    cam.target = point;
    if aim.at.distance.is_some() {
        cam.orient(&aim.at);
    } else if aim.fit {
        // Fitted in the rolled frame, so a rolled picture keeps the bodies in it.
        cam.roll = aim.roll.to_radians();
        cam.fit_about(&framed, aspect);
    } else if !bounds.is_empty() {
        let aspect = if aspect.is_finite() && aspect > fieldcraft_render::ASPECT_RANGE.0 { aspect } else { 1.0 };
        let radius =
            bounds.corners().iter().map(|c| c.dist(point)).fold(fieldcraft_render::MIN_SIZE, f64::max) / (1.0 - 2.0 * fieldcraft_render::FIT_MARGIN);
        // The half height the sphere needs, then the distance that shows it.
        let half = radius / aspect.min(1.0);
        let d = if cam.fov > 0.0 {
            let half_angle = libm::atan(libm::tan(cam.fov * 0.5) * aspect.min(1.0));
            radius / libm::sin(half_angle).max(MIN_SINE)
        } else {
            half / Camera { distance: 1.0, ..cam }.half_height()
        };
        if d.is_finite() {
            cam.distance = d.clamp(Orientation::DISTANCE.0, Orientation::DISTANCE.1);
        }
    }
    Ok(cam)
}

/// Aim a camera using the session's headless display.
pub fn aim(s: &Session, request: &Aim, cam: Camera, aspect: f64) -> Result<Camera> {
    picture(s, &Palette::LIGHT, None, cam.back()).aim(&aim_si(s, request), cam, aspect)
}

impl Picture {
    fn aim(&self, aim: &Aim, cam: Camera, aspect: f64) -> Result<Camera> {
        aimed(aim, cam, aspect, self.framing_bounds, |target| {
            if target.bodies().is_some() {
                let names: Vec<&str> = self.bodies.iter().map(String::as_str).collect();
                return named_target(target, &names, self.drawn.surface_tris.iter().map(|t| (t.body as usize, &t.p)), self.extent);
            }
            Ok((model_target(target, &self.drawn, Show::DEFAULT, self.extent), self.framing_bounds))
        })
    }
}

impl Aim {
    /// Whether the distance depends on the extent of the whole display.
    pub fn needs_framing(&self) -> bool {
        self.fit_box.is_none() && self.at.distance.is_none() && self.target.as_ref().is_some_and(|target| !self.fit || target.bodies().is_none())
    }

    /// Whether resolving the pivot needs geometry.
    pub fn needs_display(&self) -> bool {
        self.fit_box.is_none() && matches!(self.target, Some(Target::Mass(_) | Target::Bbox(_)))
    }
}

/// Geometry displayed in a viewport, with its names and optional sampled results.
pub struct CameraDisplay<'a> {
    pub drawn: &'a DisplayMesh,
    pub base: &'a DisplayMesh,
    pub show: Show,
    pub bodies: &'a [&'a str],
    pub grid: Option<&'a crate::results::GridResult>,
}

/// Aim a viewport camera using its current display and framing bounds.
pub fn aim_in_view(s: &Session, request: &Aim, cam: Camera, aspect: f64, display: Option<CameraDisplay<'_>>, bounds: Aabb3) -> Result<Camera> {
    let aim = aim_si(s, request);
    aimed(&aim, cam, aspect, bounds, |target| {
        if let Target::Point(p) = target {
            return Ok((*p, bounds));
        }
        let Some(d) = display else {
            // Imported results own their display in the external renderer.
            if target.bodies().is_some() {
                return named_target(target, &[], std::iter::empty(), bounds);
            }
            let pic = picture(s, &Palette::LIGHT, None, cam.back());
            return Ok((model_target(target, &pic.drawn, Show::DEFAULT, pic.extent), bounds));
        };
        let extent = d.show.extent(d.drawn);
        if target.bodies().is_some() {
            let places: Vec<_> = d.grid.into_iter().flat_map(|g| &g.bodies).map(|name| d.bodies.iter().position(|&b| b == name.as_str())).collect();
            let sampled = d.grid.into_iter().flat_map(|grid| {
                let places = &places;
                d.drawn.tris.iter().filter_map(move |t| {
                    let body = grid.face_of(t.nodes[0])?.body;
                    Some((places.get(body).copied().flatten()?, &t.p))
                })
            });
            // CAD remains the named surface of ordinary mesh results. Grid results instead
            // supply sampled triangles at the current animation pose.
            let cad = d.base.surface_tris.iter().filter_map(|t| {
                let body = t.body as usize;
                (!places.contains(&Some(body))).then_some((body, &t.p))
            });
            return named_target(target, d.bodies, cad.chain(sampled), extent);
        }
        Ok((model_target(target, d.drawn, d.show, extent), bounds))
    })
}

/// A picture ready to draw: the scene (with its background and clipping radius), the setup's
/// symbols as a layer over it, and the camera.
pub struct Framed {
    pub scene: Scene,
    pub symbols: Scene,
    pub cam: Camera,
    pub shown: Shown,
}

/// The session seen from `at` in a `w` × `h` pixel picture: framing everything drawn but the
/// datums (they are drawn at the model's extent, and framing them would only add margin), or from
/// `at`'s distance when it has one. The symbols are sized for their default size on screen
/// ([`glyphs::DEFAULT_SIZE`] pixels) for that camera. The CPU rasterizer ([`render_png`]) and
/// the GPU (`fieldcraft-cli snapshot`) draw the same [`Framed`]. A `section` draws the mesh cut
/// ([`Section`]).
pub fn frame(s: &Session, at: &Orientation, w: usize, h: usize, p: &Palette, section: Option<Section>) -> Framed {
    let at = &orientation_si(s, at);
    let mut cam = Camera::default();
    cam.orient(at);
    let mut pic = picture(s, p, section, cam.back());
    let aspect = w as f64 / h.max(1) as f64;
    let unit = |cam: &Camera| glyphs::unit_for(cam, h as f64, glyphs::DEFAULT_SIZE, 1.0).unwrap_or(f64::NAN);
    // Framed on the model, then again with its symbols at that camera's size, which reach a
    // little beyond it.
    cam.orient(&Orientation { distance: None, ..*at });
    cam.fit_in(&pic.framing_bounds, aspect, fieldcraft_render::FULL_VIEW);
    let mut symbols = Scene::default();
    let mut framed = pic.framing_bounds;
    framed.union(pic.symbols(unit(&cam), &mut symbols));
    cam.fit_in(&framed, aspect, fieldcraft_render::FULL_VIEW);
    cam.orient(at);
    symbols = Scene::default();
    let mut bounds = pic.bounds;
    bounds.union(pic.symbols(unit(&cam), &mut symbols));
    bounds.union(pic.datums);
    pic.scene.radius =
        if bounds.is_empty() { 1.0 } else { (cam.target.dist(bounds.center()) + bounds.diagonal() * 0.5).max(fieldcraft_render::MIN_SIZE) };
    Framed { scene: pic.scene, symbols, cam, shown: pic.shown }
}

/// The session seen through `aim` ([`camera`]) in a `w` × `h` pixel picture, aimed at
/// [`Target::MODEL`] unless it names a target; the symbols at their default size on screen and
/// a `section` as [`frame`] draws them. An error names a body the target asks for that is not
/// drawn.
pub fn frame_at(s: &Session, aim: &Aim, w: usize, h: usize, p: &Palette, section: Option<Section>) -> Result<Framed> {
    let aim = aim_si(s, aim);
    let aim = Aim { target: Some(aim.target.clone().unwrap_or(Target::MODEL)), ..aim };
    let mut cam = Camera::default();
    cam.orient(&aim.at);
    let mut pic = picture(s, p, section, cam.back());
    let cam = pic.aim(&aim, Camera { fov: 0.0, ..cam }, w as f64 / h.max(1) as f64)?;
    let mut symbols = Scene::default();
    let mut bounds = pic.bounds;
    bounds.union(pic.symbols(glyphs::unit_for(&cam, h as f64, glyphs::DEFAULT_SIZE, 1.0).unwrap_or(f64::NAN), &mut symbols));
    bounds.union(pic.datums);
    pic.scene.radius =
        if bounds.is_empty() { 1.0 } else { (cam.target.dist(bounds.center()) + bounds.diagonal() * 0.5).max(fieldcraft_render::MIN_SIZE) };
    Ok(Framed { scene: pic.scene, symbols, cam, shown: pic.shown })
}

/// A length given in the session's display units, in metres (NaN when it cannot be one).
fn length_si(s: &Session, x: f64) -> f64 {
    s.units().to_si(fieldcraft_model::units::Quantity::Length, x).unwrap_or(f64::NAN)
}

/// `at` with its distance in metres (within [`Orientation::DISTANCE`]): it is given in the
/// display units.
fn orientation_si(s: &Session, at: &Orientation) -> Orientation {
    let (near, far) = Orientation::DISTANCE;
    Orientation { distance: at.distance.map(|d| length_si(s, d)).filter(|d| d.is_finite()).map(|d| d.clamp(near, far)), ..*at }
}

/// `aim` with its lengths (distance, target point) in metres: they are given in the display
/// units.
fn aim_si(s: &Session, aim: &Aim) -> Aim {
    let target = match &aim.target {
        Some(Target::Point(p)) => Some(Target::Point(Vec3::new(length_si(s, p.x), length_si(s, p.y), length_si(s, p.z)))),
        t => t.clone(),
    };
    let point = |p: Vec3| Vec3::new(length_si(s, p.x), length_si(s, p.y), length_si(s, p.z));
    let fit_box = aim.fit_box.map(|b| Aabb3 { min: point(b.min), max: point(b.max) });
    Aim { at: orientation_si(s, &aim.at), target, fit_box, ..aim.clone() }
}

/// The camera `cam` as an [`Aim`] in the session's display units: what `view.save` keeps of a
/// host's camera (the app's viewport, an MCP picture), looking at its own target from its own
/// distance.
pub fn aim_of(cam: &Camera, s: &Session) -> Aim {
    let length = |m: f64| s.units().express(fieldcraft_model::units::Quantity::Length, m).unwrap_or(f64::NAN);
    let at = Orientation {
        yaw: cam.yaw.to_degrees(),
        pitch: cam.pitch.to_degrees(),
        distance: Some(length(cam.distance)).filter(|d| d.is_finite() && *d > 0.0),
    };
    let target = Vec3::new(length(cam.target.x), length(cam.target.y), length(cam.target.z));
    Aim {
        at,
        target: target.is_finite().then_some(Target::Point(target)),
        fit: false,
        fov: Some(cam.fov.to_degrees()).filter(|f| f.is_finite() && *f > 0.0),
        roll: Some(cam.roll.to_degrees()).filter(|r| r.is_finite()).unwrap_or(0.0),
        fit_box: None,
    }
}

/// The camera `cam` as agents read it: its fields, with the distance and the target in the
/// session's display units (the camera itself works in metres).
pub fn camera_shown(cam: &Camera, s: &Session) -> Value {
    let mut v = serde_json::json!(cam);
    let length = |m: f64| s.units().express(fieldcraft_model::units::Quantity::Length, m).unwrap_or(f64::NAN);
    if let Some(o) = v.as_object_mut() {
        o.insert("distance".into(), serde_json::json!(length(cam.distance)));
        o.insert("target".into(), serde_json::json!({"x": length(cam.target.x), "y": length(cam.target.y), "z": length(cam.target.z)}));
    }
    v
}

/// What draws a framed picture into RGBA pixels, `w` × `h`: the pixels and what drew them (a GPU
/// adapter, or the CPU rasterizer and why).
pub type Drawer = dyn Fn(&Framed, u32, u32) -> std::result::Result<(Vec<u8>, String), String> + Send + Sync;

static DRAWER: std::sync::OnceLock<Box<Drawer>> = std::sync::OnceLock::new();

/// Register the process's picture drawer (an application does this once at start, with the
/// viewport's GPU pipeline; a second registration is ignored). Without one the CPU rasterizer
/// draws.
pub fn register_drawer(drawer: Box<Drawer>) {
    let _ = DRAWER.set(drawer);
}

/// `f` drawn into `w` × `h` RGBA pixels by the registered drawer, else the CPU rasterizer; with
/// what drew it.
pub fn draw_rgba(f: &Framed, w: u32, h: u32) -> Result<(Vec<u8>, String)> {
    match DRAWER.get() {
        Some(draw) => draw(f, w, h).map_err(|e| EngineError::Params(format!("render: {e}"))),
        None => {
            let c = fieldcraft_render::render_layers(&f.scene, &[&f.symbols], &f.cam, w as usize, h as usize)
                .map_err(|e| EngineError::Params(format!("render: {e}")))?;
            Ok((c.rgba, "cpu".into()))
        }
    }
}

/// A PNG of the session seen from `at`, `w` × `h` pixels ([`frame`]), drawn on the CPU.
pub fn render_png(s: &Session, at: &Orientation, w: usize, h: usize, p: &Palette) -> Result<(Vec<u8>, Shown)> {
    let f = frame(s, at, w, h, p, None);
    let png = fieldcraft_render::render_layers_png(&f.scene, &[&f.symbols], &f.cam, w, h).map_err(|e| EngineError::Params(format!("render: {e}")))?;
    Ok((png, f.shown))
}

#[cfg(test)]
mod tests {
    use fieldcraft_render::StandardView;

    /// A shaded beam has no section edges, and with edges a pipe has its ends' rims but not its facets.
    #[test]
    fn a_beams_section_edges_follow_the_style() {
        for (profile, sides, round) in [
            (json!({"type": "pipe", "radius": 50, "thickness": 5}), None, true),
            (json!({"type": "rectangle", "width": 60, "height": 90}), Some(4), false),
        ] {
            let mut s = Session::default();
            s.run_script(&json!([
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1000, 0, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
                {"command": "model.set.create", "params": {"name": "beam", "elements": [1]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": profile, "orientation": [0, 1, 0]}}}
            ]))
            .unwrap();
            let d = DisplayMesh::from_model(&s.model);
            let all = d.beam_edges.len();
            assert!(all > 0 && all.is_multiple_of(3) && sides.is_none_or(|n| all == 3 * n));
            let count = |style| beam_outlines(&d, style).count();
            assert_eq!([Style::Shaded, Style::ShadedEdges, Style::Wireframe].map(count), [0, if round { all * 2 / 3 } else { all }, all]);
            let p = Palette::LIGHT;
            for style in Style::ALL {
                let mut scene = build(&d, style, Show::DEFAULT, &p);
                let lines = scene.lines.len();
                drop_beam_sections(&mut scene, &d, style);
                assert_eq!(lines - scene.lines.len(), count(style), "{style:?}");
                assert_eq!(scene.lines.len(), d.lines.len(), "the line elements stay");
            }
        }
    }

    /// However a contour's face is turned, its colour is still closer to its own swatch in the
    /// legend than to any other, up to the most bands a legend has, in either colour map (distance
    /// in CIELAB, D65).
    #[test]
    fn a_shaded_contour_keeps_its_legends_colours() {
        let lab = |c: [f64; 3]| -> [f64; 3] {
            let [r, g, b] = c.map(|u| if u <= 0.04045 { u / 12.92 } else { ((u + 0.055) / 1.055).powf(2.4) });
            let f = |t: f64| if t > (6.0f64 / 29.0).powi(3) { t.cbrt() } else { t * (29.0f64 / 6.0).powi(2) / 3.0 + 4.0 / 29.0 };
            let x = f((0.4124 * r + 0.3576 * g + 0.1805 * b) / 0.95047);
            let y = f(0.2126 * r + 0.7152 * g + 0.0722 * b);
            let z = f((0.0193 * r + 0.1192 * g + 0.9505 * b) / 1.08883);
            [116.0 * y - 16.0, 500.0 * (x - y), 200.0 * (y - z)]
        };
        let apart = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt();
        let eye = Vec3::new(0.0, 0.0, 1.0);
        let p = Palette::LIGHT;
        let counts = crate::results::MIN_BANDS..=crate::results::MAX_BANDS;
        // A signed field gets one band more than asked for when its range is symmetric.
        let lows = [(0.0, false), (-1.0, true), (-0.5, true)];
        for (asked, (low, diverging)) in counts.flat_map(|n| lows.map(|low| (n, low))) {
            let mut bands = Bands::new(low, 1.0, asked);
            (bands.over, bands.clipped_below) = (true, diverging);
            if diverging {
                bands = bands.centred();
            }
            let count = bands.count;
            let part = |c: Rgb| [c.0, c.1, c.2].map(|v| f64::from(v) / 255.0);
            let swatches: Vec<[f64; 3]> =
                (0..=bands.under_band().unwrap_or(count)).map(|k| part(bands_color(&p.contour, p.contour_over, &bands, k))).collect();
            for (k, own) in swatches.iter().enumerate() {
                // From facing the eye to edge-on, as a pixel's whole levels hold it.
                for step in 0..=200 {
                    let facing = 1.0 - f64::from(step) / 200.0;
                    let n = Vec3::new((1.0 - facing * facing).sqrt(), 0.0, facing);
                    let drawn = lab(Lighting::Contour.color(n, eye, *own).map(|c| (c * 255.0).round() / 255.0));
                    let nearest =
                        (0..swatches.len()).min_by(|a, b| apart(drawn, lab(swatches[*a])).total_cmp(&apart(drawn, lab(swatches[*b])))).unwrap();
                    assert_eq!(nearest, k, "band {k} of {count} from {low}, facing {facing}");
                }
                // Facing the eye it is the swatch itself.
                assert_eq!(Lighting::Contour.color(eye, eye, *own), *own);
            }
        }
    }
    use serde_json::json;

    use super::*;

    #[test]
    fn snapshots_frame_legacy_planar_elements_without_orphan_nodes() {
        let mut s = Session::default();
        for (label, xyz) in [(1, [0., 0., 0.]), (2, [10., 0., 0.]), (3, [0., 10., 0.])] {
            s.model.set_node(label, xyz).unwrap();
        }
        s.model.set_element(1, fieldcraft_model::ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        s.model.add_load("Weight", fieldcraft_model::Load::Gravity { acceleration: [0., 0., -9.81], set: None }).unwrap();
        s.model.add_set("Plate", fieldcraft_model::Set { elements: vec![1], ..Default::default() }).unwrap();
        s.model.add_load("Body", fieldcraft_model::Load::BodyForce { set: "Plate".into(), vector: [1., 0., 0.] }).unwrap();
        s.model.add_datum("Axis", fieldcraft_model::Datum::Axis { point: [0.; 3], direction: [0., 1., 0.] }).unwrap();
        let at = Orientation::of(StandardView::Iso);
        let aim = camera(&json!({"yaw": 45, "pitch": 30, "fit": true})).unwrap();
        let default_frame = |s: &Session| frame(s, &at, 320, 200, &Palette::LIGHT, None);
        let aimed_frame = |s: &Session| frame_at(s, &aim, 320, 200, &Palette::LIGHT, None).unwrap();
        let clean = default_frame(&s);
        let clean_aimed = aimed_frame(&s);
        let explicit = camera(&json!({"yaw": 45, "pitch": 30, "target": {"center_of": "bbox"}, "fit": true})).unwrap();
        let direct = |s: &Session| super::aim(s, &explicit, Camera::default(), 1.6).unwrap();
        let clean_direct = direct(&s);
        let clean_symbols = super::scene(&s, &Palette::LIGHT).0.lines;
        let clean_unit = s.glyphs(&display(&s).0, None).model_unit();
        // Older planar meshes could save the triangulator's super-triangle as unused nodes.
        for (label, xyz) in [(4, [-195., -95., 0.]), (5, [205., -95., 0.]), (6, [5., 205., 0.])] {
            s.model.set_node(label, xyz).unwrap();
        }

        for (clean, legacy) in [(clean, default_frame(&s)), (clean_aimed, aimed_frame(&s))] {
            assert_eq!(legacy.cam.target, clean.cam.target);
            assert_eq!(legacy.cam.distance, clean.cam.distance);
            assert!(legacy.scene.radius > clean.scene.radius);
            assert_eq!(legacy.symbols.lines, clean.symbols.lines);
            assert_eq!(legacy.scene.lines, clean.scene.lines);
        }
        let legacy_direct = direct(&s);
        assert_eq!((legacy_direct.target, legacy_direct.distance), (clean_direct.target, clean_direct.distance));
        assert_eq!(super::scene(&s, &Palette::LIGHT).0.lines, clean_symbols);
        assert_eq!(s.glyphs(&display(&s).0, None).model_unit(), clean_unit);
        let plane = section_plane(&s, Some(Section { axis: 1, at: None }), &display(&s).0, Vec3::Y).unwrap();
        assert_eq!(plane.origin.y, 5.0);
        s.execute("view.section", &json!({"plane": "y"})).unwrap();
        assert_eq!(s.section.unwrap().origin, plane.origin);
        assert_eq!(s.model.nodes().len(), 6);
    }

    #[test]
    fn aimed_snapshots_frame_a_standalone_nodal_load() {
        use fieldcraft_model::{ElementKind, Load, Set, Target as ModelTarget};

        let mut s = Session::default();
        for (label, xyz) in [(1, [0., 0., 0.]), (2, [10., 0., 0.]), (3, [0., 10., 0.]), (4, [200., 0., 0.])] {
            s.model.set_node(label, xyz).unwrap();
        }
        s.model.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        s.model.add_set("Tip", Set { nodes: vec![4], ..Set::default() }).unwrap();
        let aimed = |s: &Session, aim: &Aim| frame_at(s, aim, 320, 200, &Palette::LIGHT, None).unwrap();
        let explicit = camera(&json!({"yaw": 45, "pitch": 30, "distance": 20})).unwrap();
        let before = aimed(&s, &explicit).cam;
        let bbox = camera(&json!({"yaw": 45, "pitch": 30, "target": {"center_of": "bbox"}, "distance": 20})).unwrap();
        let bbox_before = aimed(&s, &bbox).cam;
        assert_eq!(bbox_before.target, Vec3::new(5., 5., 0.));
        s.model
            .add_load("Push", Load::Force { target: ModelTarget::Set("Tip".into()), vector: [0., 0., -1.], distribution: Default::default() })
            .unwrap();

        let after = aimed(&s, &explicit).cam;
        assert_eq!(after.target, before.target);
        assert_eq!(after.distance, before.distance);
        let bbox_after = aimed(&s, &bbox).cam;
        assert_eq!((bbox_after.target, bbox_after.distance), (bbox_before.target, bbox_before.distance));
        for (target, expected) in [(Value::Null, before.target), (json!({"center_of": "bbox"}), bbox_before.target)] {
            for fit in [false, true] {
                let aim = camera(&json!({"yaw": 45, "pitch": 30, "fit": fit, "target": target})).unwrap();
                let f = aimed(&s, &aim);
                assert_eq!(f.cam.target, expected);
                let anchor = Vec3::new(200., 0., 0.);
                assert!(f.symbols.on_top.iter().any(|line| line.a == anchor || line.b == anchor));
                let projector = fieldcraft_render::pick::Projector::new(&f.cam, 320., 200., f.scene.radius);
                let [x, y, z] = projector.screen(anchor).unwrap();
                assert!((0. ..320.).contains(&x) && (0. ..200.).contains(&y) && (0. ..=1.).contains(&z), "{x}, {y}, {z}");
            }
        }
    }

    #[test]
    fn solved_fit_uses_the_deformed_extent_without_unused_nodes() {
        let mut s = Session::default();
        s.run_script(&crate::sample::cantilever_mesh()).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("results.deformed", &json!({"step": "Load", "show": true, "scale": "auto"})).unwrap();
        let request = camera(&json!({"yaw": 45, "pitch": 30, "target": {"center_of": "bbox"}, "fit": true})).unwrap();
        let fitted = |s: &Session| aim(s, &request, Camera::default(), 1.6).unwrap();
        let clean = fitted(&s);
        s.model.set_node(s.model.nodes().last_key_value().unwrap().0 + 1, [200., -100., 0.]).unwrap();
        let legacy = fitted(&s);
        assert_eq!((legacy.target, legacy.distance), (clean.target, clean.distance));
        assert_eq!(picture(&s, &Palette::LIGHT, None, Vec3::Z).shown.step.as_deref(), Some("Load"));
        s.execute("results.deformed", &json!({"step": "Load", "show": false})).unwrap();
        assert_ne!(fitted(&s).target, clean.target);
    }

    #[test]
    fn external_contour_range_tracks_the_series_and_component_across_pictures() {
        let example = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/recipes/vtu-bending-strip");
        let mut session = Session::default();
        session.execute("results.import.vtu", &json!({"path":example.join("bending.pvd")})).unwrap();
        session.execute("results.external.view", &json!({"field":"displacement","component":"z"})).unwrap();
        let full = session.external_bands().unwrap();
        assert_eq!((full.min, full.max), (0.0, 0.08));
        session.execute("results.external.view", &json!({"frame":1})).unwrap();
        let _ = picture(&session, &Palette::LIGHT, None, Vec3::Z);
        assert_eq!(session.external_bands(), Some(full));
        session.execute("results.external.view", &json!({"component":"x"})).unwrap();
        assert_eq!(session.external_bands().unwrap().max, 0.0);
        session.execute("results.external.view", &json!({"component":"z"})).unwrap();
        assert_eq!(session.external_bands(), Some(full));
        session.execute("results.import.vtu", &json!({"path":example.join("start.vtu")})).unwrap();
        session.execute("results.external.view", &json!({"field":"displacement","component":"z"})).unwrap();
        assert_eq!(session.external_bands().unwrap().max, 0.0);
    }

    #[test]
    fn renders_the_model_and_its_results() {
        let iso = Orientation::of(StandardView::Iso);
        let mut s = Session::default();
        let empty = render_png(&s, &iso, 32, 24, &Palette::LIGHT).unwrap();
        assert!(empty.0.starts_with(&[0x89, b'P', b'N', b'G']));
        s.run_script(&crate::sample::cantilever_mesh()).unwrap();
        let (model, shown) = render_png(&s, &iso, 64, 48, &Palette::LIGHT).unwrap();
        assert_eq!(shown, Shown::default());
        // The clamp's triangles and the push's arrows are drawn in their colours, as wireframes.
        let (scene, ..) = super::scene(&s, &Palette::LIGHT);
        assert!(scene.lines.iter().any(|l| l.color == Palette::LIGHT.glyphs.constraint));
        assert!(scene.lines.iter().any(|l| l.color == Palette::LIGHT.glyphs.load));
        assert!(!scene.tris.iter().any(|t| t.color == Palette::LIGHT.glyphs.constraint));
        // And in the picture: pixels of the clamp's colour.
        let (png, _) = render_png(&s, &iso, 320, 240, &Palette::LIGHT).unwrap();
        assert!(count_color(&png, Palette::LIGHT.glyphs.constraint) > 20);
        s.execute("solve.static", &json!({})).unwrap();
        let (plot, shown) = render_png(&s, &iso, 64, 48, &Palette::LIGHT).unwrap();
        assert_ne!(model, plot);
        // A static step first shows its contours on the undeformed shape.
        assert!(shown.scale == 0.0 && shown.step.is_some(), "{shown:?}");
        let (field, min, max) = shown.contour.unwrap();
        assert_eq!(field, "von_mises");
        assert!(max.1 > min.1);
        assert!(render_png(&s, &Orientation::of(StandardView::Top), 0, 48, &Palette::LIGHT).is_err());
        // Over the plot the symbols are muted.
        let (scene, ..) = super::scene(&s, &Palette::LIGHT);
        let muted = Palette::LIGHT.glyphs.over_results(Palette::LIGHT.background.1);
        assert!(scene.lines.iter().any(|l| l.color == muted.constraint));
        assert!(!scene.lines.iter().any(|l| l.color == Palette::LIGHT.glyphs.constraint));
    }

    /// A session of hex8 boxes `[min, max]`, one element each.
    fn boxes(b: &[([f64; 3], [f64; 3])]) -> Session {
        let mut s = Session::default();
        for (e, (lo, hi)) in b.iter().enumerate() {
            let e = e as u32;
            let corner = |i: usize| {
                let pick = |k: usize, bit: bool| if bit { hi[k] } else { lo[k] };
                let (x, y, z) = ([false, true, true, false][i % 4], [false, false, true, true][i % 4], i >= 4);
                [pick(0, x), pick(1, y), pick(2, z)]
            };
            for i in 0..8 {
                s.execute("mesh.node.add", &json!({"label": e * 8 + i as u32 + 1, "xyz": corner(i)})).unwrap();
            }
            s.execute("mesh.element.add", &json!({"label": e + 1, "kind": "hex8", "nodes": (1..=8).map(|i| e * 8 + i).collect::<Vec<_>>()})).unwrap();
        }
        s
    }

    /// RGBA pixels of a PNG.
    fn pixels(png: &[u8]) -> Vec<u8> {
        let mut r = png::Decoder::new(std::io::Cursor::new(png)).read_info().unwrap();
        let mut buf = vec![0; r.output_buffer_size().unwrap()];
        let info = r.next_frame(&mut buf).unwrap();
        buf.truncate(info.buffer_size());
        buf
    }

    /// The centroid of the pixels of `png` that differ from the empty picture `empty`, and how
    /// many there are.
    fn drawn_centroid(png: &[u8], empty: &[u8], w: usize) -> (f64, f64, usize) {
        let (a, b) = (pixels(png), pixels(empty));
        let (mut sx, mut sy, mut n) = (0.0, 0.0, 0usize);
        for (i, (p, q)) in a.chunks(4).zip(b.chunks(4)).enumerate() {
            if p.iter().zip(q).take(3).any(|(x, y)| x.abs_diff(*y) > 8) {
                sx += (i % w) as f64 + 0.5;
                sy += (i / w) as f64 + 0.5;
                n += 1;
            }
        }
        (sx / n.max(1) as f64, sy / n.max(1) as f64, n)
    }

    fn shot(s: &Session, aim: &Aim, w: usize, h: usize) -> Vec<u8> {
        let f = frame_at(s, aim, w, h, &Palette::LIGHT, None).unwrap();
        fieldcraft_render::render_layers_png(&f.scene, &[&f.symbols], &f.cam, w, h).unwrap()
    }

    /// A yaw sweep of a box far from the origin orbits it: the box stays at the picture's
    /// centre and keeps its size, from below and above, orthographic and in perspective (#467).
    #[test]
    fn a_yaw_sweep_orbits_the_model() {
        let s = boxes(&[([200.0, 40.0, 30.0], [260.0, 70.0, 50.0])]);
        let (w, h) = (240, 160);
        let empty = shot(&Session::default(), &camera(&json!({"yaw": 0, "pitch": 0})).unwrap(), w, h);
        for extra in [json!({}), json!({"fov": 40}), json!({"fit": true})] {
            for pitch in [25.0, -30.0] {
                let mut sizes = Vec::new();
                for yaw in (0..360).step_by(30) {
                    let mut p = json!({"yaw": yaw, "pitch": pitch});
                    p.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
                    let (x, y, n) = drawn_centroid(&shot(&s, &camera(&p).unwrap(), w, h), &empty, w);
                    assert!(n > 500, "{p}: {n} pixels");
                    // In perspective the near end of the box is drawn larger than the far end, which
                    // moves its silhouette's centroid off the centre of mass by a few percent of
                    // the width; the centre of mass itself projects to the centre (checked below).
                    let tolerance = if extra.get("fov").is_some() { 0.05 * w as f64 } else { 2.0 };
                    let off = (x - w as f64 / 2.0).abs().max((y - h as f64 / 2.0).abs());
                    assert!(off < tolerance, "{p}: centroid ({x:.1}, {y:.1})");
                    sizes.push(n);
                    let cam = frame_at(&s, &camera(&p).unwrap(), w, h, &Palette::LIGHT, None).unwrap().cam;
                    let (cx, cy, _) = cam.to_screen(Vec3::new(0.230, 0.055, 0.040), w as f64, h as f64, 100.0).unwrap();
                    assert!((cx - w as f64 / 2.0).abs() < 1e-6 && (cy - h as f64 / 2.0).abs() < 1e-6, "{p}");
                }
                // Without `fit` the distance is the same from every side; with it the box fills
                // the frame, so it is larger.
                if extra.get("fit").is_none() {
                    let (lo, hi) = (sizes.iter().min().unwrap(), sizes.iter().max().unwrap());
                    assert!(*hi < lo * 3, "{extra} {pitch}: {sizes:?}");
                }
            }
        }
    }

    /// A mode shape drawn at a fixed scale moves a node by the shape shown (mass-normalised in
    /// the display units, as the probe reads it) times the scale, in the display length: as
    /// large as before SI storage, and as large again in other display units' own terms.
    #[test]
    fn a_mode_drawn_at_a_fixed_scale_moves_by_the_shape_shown() {
        let mut s = Session::default();
        s.run_script(&crate::sample::cantilever_mesh()).unwrap();
        s.execute("solve.frequency", &json!({})).unwrap();
        s.execute("results.modes", &json!({"mode": 1})).unwrap();
        s.execute("results.deformed", &json!({"show": true, "scale": 5})).unwrap();
        let tip = *s.model.nodes().iter().find(|(_, n)| n.xyz == [0.1, 0.0, 0.0]).unwrap().0;
        for (system, length) in [("mm-t-s-N-MPa", 1e-3), ("m-kg-s-N-Pa", 1.0)] {
            s.execute("model.units", &json!({"system": system})).unwrap();
            let shape = s.execute("solve.probe", &json!({"step": "Modes", "nodes": [tip], "mode": 1})).unwrap()["nodes"][0]["shape"].clone();
            let shape: [f64; 3] = serde_json::from_value(shape).unwrap();
            let pic = picture(&s, &Palette::LIGHT, None, Vec3::Z);
            let moved = pic.drawn.node_position(tip).unwrap() - Vec3::new(0.1, 0.0, 0.0);
            let want = Vec3::from(shape) * (5.0 * length);
            assert!(moved.dist(want) <= 1e-12 * want.dist(Vec3::ZERO), "{system}: {moved:?} vs {want:?}");
        }
    }

    /// The target is the centre of mass by default, the bounding box's centre or a point when
    /// asked; bodies name what it frames, and a body not drawn is an error.
    #[test]
    fn camera_targets() {
        // An L: a long box and a short one on top of its end.
        let s = boxes(&[([0.0, 0.0, 0.0], [90.0, 10.0, 10.0]), ([0.0, 0.0, 10.0], [10.0, 10.0, 40.0])]);
        let pic = picture(&s, &Palette::LIGHT, None, Vec3::Z);
        let mass = model_target(&Target::MODEL, &pic.drawn, Show::DEFAULT, pic.extent);
        // Volumes 9000 and 3000: x = (45·9000 + 5·3000)/12000 = 35, z = (5·9000 + 25·3000)/12000 = 10.
        // (The scene is in metres.)
        assert!(mass.dist(Vec3::new(0.035, 0.005, 0.010)) < 1e-12, "{mass:?}");
        let bbox = model_target(&Target::Bbox(None), &pic.drawn, Show::DEFAULT, pic.extent);
        assert!(bbox.dist(Vec3::new(0.045, 0.005, 0.020)) < 1e-12, "{bbox:?}");
        let point = model_target(&Target::Point(Vec3::new(1.0, 2.0, 3.0)), &pic.drawn, Show::DEFAULT, pic.extent);
        assert_eq!(point, Vec3::new(1.0, 2.0, 3.0));
        // An open surface (one face of a box) has its centre of area.
        let face = [[Vec3::ZERO, Vec3::X, Vec3::new(1.0, 1.0, 0.0)], [Vec3::ZERO, Vec3::new(1.0, 1.0, 0.0), Vec3::Y]];
        assert!(centre_of_mass(face.iter()).unwrap().dist(Vec3::new(0.5, 0.5, 0.0)) < 1e-12);
        assert_eq!(centre_of_mass([].iter()), None);
        let err = frame_at(
            &s,
            &camera(&json!({"yaw": 0, "pitch": 0, "target": {"center_of": "mass", "bodies": ["Gear"]}})).unwrap(),
            64,
            48,
            &Palette::LIGHT,
            None,
        );
        assert!(err.is_err_and(|e| e.to_string().contains("no body `Gear`")));
        // The app's camera without a target keeps its own and only turns.
        let cam = Camera { target: Vec3::new(7.0, 8.0, 9.0), distance: 321.0, ..Camera::default() };
        let turned = aim(&s, &camera(&json!({"yaw": 90, "pitch": 10})).unwrap(), cam, 1.5).unwrap();
        assert_eq!((turned.target, turned.distance), (cam.target, cam.distance));
        // A point and a distance are given in the display units (mm here) and drawn in metres.
        let given = aim(&s, &camera(&json!({"yaw": 0, "pitch": 0, "target": [35, 5, 10], "distance": 200})).unwrap(), cam, 1.5).unwrap();
        assert!(given.target.dist(mass) < 1e-12 && (given.distance - 0.2).abs() < 1e-15, "{given:?}");
        let aimed = aim(&s, &camera(&json!({"yaw": 90, "pitch": 10, "target": {"center_of": "mass"}, "fit": true})).unwrap(), cam, 1.5).unwrap();
        assert!(aimed.target.dist(mass) < 1e-9 && aimed.distance != cam.distance);
        // Fitted with a quarter roll, the tall model lies along the wide side of the frame and
        // fits from closer.
        let rolled =
            aim(&s, &camera(&json!({"yaw": 90, "pitch": 10, "target": {"center_of": "mass"}, "fit": true, "roll": 90})).unwrap(), cam, 1.5).unwrap();
        assert!(rolled.distance < aimed.distance && (rolled.roll - std::f64::consts::FRAC_PI_2).abs() < 1e-12, "{rolled:?}");
        // A rolled camera keeps its roll through a saved view; one saved without a roll stands
        // upright.
        let rolled = Camera { roll: 0.5, ..given };
        let saved = aim_of(&rolled, &s);
        let back = aim(&s, &camera(&saved.json()).unwrap(), Camera::default(), 1.5).unwrap();
        assert!((back.roll - 0.5).abs() < 1e-12 && back.target.dist(rolled.target) < 1e-12, "{back:?}");
        assert_eq!(aim(&s, &camera(&json!({"yaw": 0, "pitch": 0})).unwrap(), rolled, 1.5).unwrap().roll, 0.0);
    }

    /// `fit` with `bodies` frames those bodies' box alone; unknown, orphan and oversize lists are refused.
    #[test]
    fn camera_fits_named_bodies() {
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [
                {"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "A"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 60, "body_name": "B", "operation": "new"}},
            ]})
            .to_string(),
        )
        .unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let pic = picture(&s, &Palette::LIGHT, None, Vec3::Z);
        assert_eq!(pic.bodies, ["A", "B"]);
        let cam = Camera::default();
        let one = aim(&s, &camera(&json!({"yaw": 0, "pitch": 0, "fit": true, "bodies": ["B"]})).unwrap(), cam, 1.5).unwrap();
        let all = aim(&s, &camera(&json!({"yaw": 0, "pitch": 0, "fit": true})).unwrap(), cam, 1.5).unwrap();
        let names: Vec<&str> = pic.bodies.iter().map(String::as_str).collect();
        let surfaces = pic.drawn.surface_tris.iter().map(|t| (t.body as usize, &t.p));
        let (centre, b) = named_target(&Target::Bbox(Some(vec!["B".into()])), &names, surfaces, pic.extent).unwrap();
        assert!(one.target.dist(centre) < 1e-12 && centre.dist(b.center()) < 1e-12, "{:?}", one.target);
        assert!((b.max.z - b.min.z - 0.06).abs() < 1e-9, "{b:?}");
        assert!(one.target.dist(all.target) > 1e-4 && one.distance != all.distance);
        for bad in [
            json!({"yaw": 0, "pitch": 0, "fit": true, "bodies": ["Nope"]}),
            json!({"yaw": 0, "pitch": 0, "fit": true, "bodies": []}),
            json!({"yaw": 0, "pitch": 0, "fit": true, "bodies": [1]}),
            json!({"yaw": 0, "pitch": 0, "bodies": ["A"]}),
            json!({"yaw": 0, "pitch": 0, "fit": true, "bodies": ["A"], "target": [0, 0, 0]}),
            json!({"yaw": 0, "pitch": 0, "fit": true, "bodies": vec!["A"; Aim::MAX_BODIES + 1]}),
        ] {
            let r = camera(&bad).and_then(|a| aim(&s, &a, cam, 1.5));
            assert!(r.is_err(), "{bad}");
        }
    }

    #[test]
    fn camera_json_is_checked() {
        let a = camera(&json!({"yaw": 10, "pitch": 20, "target": [1, 2, 3], "fov": 35})).unwrap();
        assert_eq!((a.target, a.fov, a.fit), (Some(Target::Point(Vec3::new(1.0, 2.0, 3.0))), Some(35.0), false));
        let a = camera(&json!({"yaw": 0, "pitch": 0, "target": {"center_of": "bbox", "bodies": ["A"]}, "fit": true})).unwrap();
        assert_eq!(camera(&a.json()).unwrap(), a);
        assert_eq!(a.target, Some(Target::Bbox(Some(vec!["A".into()]))));
        assert_eq!(camera(&json!({"yaw": 0, "pitch": 0, "target": {}})).unwrap().target, Some(Target::MODEL));
        assert_eq!(camera(&json!({"yaw": 0, "pitch": 0})).unwrap().roll, 0.0);
        assert_eq!(camera(&json!({"yaw": 0, "pitch": 0, "roll": 270})).unwrap().roll, -90.0);
        assert_eq!(camera(&json!({"yaw": 0, "pitch": 0, "roll": -180})).unwrap().roll, 180.0);
        let a = camera(&json!({"yaw": 0, "pitch": 0, "roll": 30})).unwrap();
        assert_eq!(camera(&a.json()).unwrap(), a);
        for bad in [
            json!({"yaw": 0, "pitch": 0, "target": [1, 2]}),
            json!({"yaw": 0, "pitch": 0, "target": [1, 2, "x"]}),
            json!({"yaw": 0, "pitch": 0, "target": [1, 2, 1e300]}),
            json!({"yaw": 0, "pitch": 0, "target": {"center_of": "gravity"}}),
            json!({"yaw": 0, "pitch": 0, "target": {"center_of": "mass", "bodies": []}}),
            json!({"yaw": 0, "pitch": 0, "target": {"center_of": "mass", "bodies": [3]}}),
            json!({"yaw": 0, "pitch": 0, "target": {"middle": 1}}),
            json!({"yaw": 0, "pitch": 0, "target": "mass"}),
            json!({"yaw": 0, "pitch": 0, "fit": true, "distance": 10}),
            json!({"yaw": 0, "pitch": 0, "fit": 1}),
            json!({"yaw": 0, "pitch": 0, "fov": -1}),
            json!({"yaw": 0, "pitch": 0, "fov": 179}),
            json!({"yaw": 0, "pitch": 0, "fov": "wide"}),
            json!({"yaw": 0, "pitch": 0, "zoom": 2}),
            json!({"yaw": 0, "pitch": 0, "roll": "left"}),
            json!({"pitch": 0}),
        ] {
            assert!(camera(&bad).is_err(), "{bad}");
        }
    }

    /// A fluid step draws the part with its faces coloured by the flow beside them, a coloured
    /// slice through the domain and streamlines (#193: the part vanished and nothing was drawn).
    #[test]
    fn a_fluid_step_draws_its_flow_around_the_part() {
        let mut s = crate::flow::tests::plate_in_a_tank();
        let p = Palette::LIGHT;
        let (base, ..) = display(&s);
        assert!(!base.surface_tris.is_empty());
        let part: Vec<Rgb> = model_scene(&s, &base, &p).tris.iter().map(|t| t.color).collect();
        let (scene, bounds, shown) = super::scene(&s, &p);
        let (field, min, max) = shown.contour.clone().unwrap();
        assert!(field == "velocity" && max.1 > min.1, "{shown:?}");
        assert!(scene.tris.len() > base.surface_tris.len(), "the slice is drawn");
        assert!(!scene.lines.is_empty(), "streamlines are drawn");
        // The tank, in metres.
        let tank = Aabb3 { min: Vec3::new(-0.02, -0.02, -0.02), max: Vec3::new(0.06, 0.05, 0.03) };
        assert!(bounds.min.dist(tank.min) < 1e-12 && bounds.max.dist(tank.max) < 1e-12, "the picture frames the tank: {bounds:?}");
        // The part is coloured by the flow; in its own colours without the surface colours.
        let in_part_colour = |scene: &Scene| scene.tris.iter().filter(|t| part.contains(&t.color)).count();
        assert!(in_part_colour(&scene) < base.surface_tris.len());
        s.execute("results.surface", &json!({"show": false})).unwrap();
        s.execute("results.slice", &json!({"axis": "none"})).unwrap();
        s.execute("results.streamlines", &json!({"show": false})).unwrap();
        let (scene, ..) = super::scene(&s, &p);
        assert_eq!((in_part_colour(&scene), scene.tris.len()), (base.surface_tris.len(), base.surface_tris.len()), "the part alone");
        let (png, _) = render_png(&s, &Orientation::of(StandardView::Iso), 160, 120, &p).unwrap();
        assert!(count_color(&png, p.background.0) < 160 * 120, "the part is in the picture");
    }

    /// Pixels of colour `c` (within a few levels) in a PNG.
    fn count_color(png: &[u8], c: Rgb) -> usize {
        let d = png::Decoder::new(std::io::Cursor::new(png));
        let mut r = d.read_info().unwrap();
        let mut buf = vec![0; r.output_buffer_size().unwrap()];
        let info = r.next_frame(&mut buf).unwrap();
        let close = |a: u8, b: u8| a.abs_diff(b) <= 6;
        buf[..info.buffer_size()].chunks(4).filter(|p| close(p[0], c.0) && close(p[1], c.1) && close(p[2], c.2)).count()
    }

    /// The symbols are as large on screen in a close-up as in a distant view.
    #[test]
    fn symbols_keep_their_size_in_pictures_at_any_distance() {
        let mut s = Session::default();
        s.run_script(&crate::sample::cantilever_mesh()).unwrap();
        let at = |d: f64| orientation(&json!({"yaw": -45, "pitch": 30, "distance": d})).unwrap();
        let clamp = |d: f64| count_color(&render_png(&s, &at(d), 400, 300, &Palette::LIGHT).unwrap().0, Palette::LIGHT.glyphs.constraint);
        let (near, far) = (clamp(120.0), clamp(1200.0));
        // Zoomed out ten times, the symbols are as large (a few overlap and thin out).
        assert!(far > 30 && far * 4 > near, "near {near}, far {far}");
    }

    #[test]
    fn camera_orientation_is_checked() {
        let o = orientation(&json!({"yaw": -45, "pitch": 30})).unwrap();
        assert_eq!((o.yaw, o.pitch, o.distance), (-45.0, 30.0, None));
        let o = orientation(&json!({"yaw": 400, "pitch": -400, "distance": 1e300})).unwrap();
        assert_eq!((o.yaw, o.pitch, o.distance), (40.0, -90.0, Some(Orientation::DISTANCE.1)));
        for hostile in [
            json!(null),
            json!([1, 2]),
            json!({}),
            json!({"yaw": 0}),
            json!({"pitch": 0}),
            json!({"yaw": "left", "pitch": 0}),
            json!({"yaw": 0, "pitch": 0, "distance": 0}),
            json!({"yaw": 0, "pitch": 0, "distance": -5}),
            json!({"yaw": 0, "pitch": 0, "distance": "far"}),
            json!({"yaw": 0, "pitch": 0, "roll": 3}),
            json!({"yaw": f64::INFINITY, "pitch": 0}),
        ] {
            assert!(orientation(&hostile).is_err(), "{hostile}");
        }
        // A picture from a chosen orientation and distance differs from the framed iso one.
        let mut s = Session::default();
        s.run_script(&crate::sample::cantilever_mesh()).unwrap();
        let iso = render_png(&s, &Orientation::of(StandardView::Iso), 64, 48, &Palette::LIGHT).unwrap().0;
        let side = render_png(&s, &orientation(&json!({"yaw": -80, "pitch": 10, "distance": 2000})).unwrap(), 64, 48, &Palette::LIGHT).unwrap().0;
        assert_ne!(iso, side);
    }

    fn area(t: &SceneTri) -> f64 {
        (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]).len() / 2.0
    }

    /// The triangles of `scene` lying on `plane` (within a millionth of `size`).
    fn on_plane<'a>(scene: &'a Scene, plane: &'a Plane, size: f64) -> impl Iterator<Item = &'a SceneTri> + 'a {
        scene.tris.iter().filter(move |t| t.p.iter().all(|p| plane.distance(*p).abs() <= 1e-6 * size))
    }

    /// A section takes away the side its normal points to and closes the cut with the element's
    /// cross-section, in the element's colour.
    #[test]
    fn a_section_cuts_the_mesh_and_caps_it() {
        let mut s = boxes(&[([0.0, 0.0, 0.0], [2.0, 1.0, 1.0])]);
        let whole: f64 = super::scene(&s, &Palette::LIGHT).0.tris.iter().map(area).sum();
        s.execute("view.section", &json!({"plane": "x", "at": 0.5})).unwrap();
        let plane = s.section.unwrap();
        let (scene, bounds, _) = super::scene(&s, &Palette::LIGHT);
        let size = bounds.diagonal();
        assert!(scene.tris.iter().flat_map(|t| t.p).all(|p| plane.distance(p) <= 1e-9 * size));
        // The skin of a 2 × 1 × 1 box is 10; the cap 1 of it, and the part kept 1/4 of the rest
        // but for its end face: 1 (end) + 4 · 0.5 (sides) + 1 (cap).
        let cap: f64 = on_plane(&scene, &plane, size).map(area).sum();
        assert!((cap / whole - 0.1).abs() < 1e-9, "{cap} of {whole}");
        let kept: f64 = scene.tris.iter().map(area).sum();
        assert!((kept / whole - 0.4).abs() < 1e-9, "{kept} of {whole}");
        assert!(on_plane(&scene, &plane, size).all(|t| t.color == Palette::LIGHT.hex));
        // Off, the model is whole again.
        s.execute("view.section", &json!({"off": true})).unwrap();
        let again: f64 = super::scene(&s, &Palette::LIGHT).0.tris.iter().map(area).sum();
        assert!((again - whole).abs() <= 1e-12 * whole);
    }

    #[test]
    fn default_sections_use_the_mesh_with_distant_context_geometry() {
        use fieldcraft_geometry::{SurfaceMesh, tagged_mesh::TaggedSurface};

        let mut s = boxes(&[([0., 0., 0.], [1000., 1000., 1000.])]);
        s.surfaces.push(std::sync::Arc::new(TaggedSurface {
            name: "Context".into(),
            file: String::new(),
            mesh: SurfaceMesh {
                positions: vec![[10000., 0., 0.], [11000., 0., 0.], [10000., 1000., 0.]],
                triangles: vec![[0, 1, 2]],
                tri_face: vec![0],
                ..Default::default()
            },
            faces: 1,
            original: None,
        }));
        let (d, _) = display(&s);
        assert!(Show::DEFAULT.extent(&d).center().x > 1.0);
        let plane = section_plane(&s, Some(Section { axis: 0, at: None }), &d, Vec3::X).unwrap();
        assert_eq!(plane.origin.x, 0.5);
        s.execute("view.section", &json!({"plane": "x"})).unwrap();
        assert_eq!(s.section.unwrap().origin, plane.origin);
    }

    /// Over a contour plot the cap carries the field in the legend's colours, not the elements'.
    #[test]
    fn a_section_of_a_contour_plot_carries_the_field_onto_the_plane() {
        let mut s = Session::default();
        s.run_script(&crate::sample::cantilever_mesh()).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("view.section", &json!({"plane": "y"})).unwrap();
        let plane = s.section.unwrap();
        let (scene, bounds, shown) = super::scene(&s, &Palette::LIGHT);
        assert!(shown.contour.is_some());
        let caps: Vec<&SceneTri> = on_plane(&scene, &plane, bounds.diagonal()).collect();
        assert!(!caps.is_empty());
        let p = Palette::LIGHT;
        let element = [p.hex, p.tet, p.wedge, p.pyramid];
        assert!(caps.iter().all(|t| !element.contains(&t.color)), "a cap in an element colour");
        // The field varies over the cut: more than one band.
        let colors: std::collections::BTreeSet<(u8, u8, u8)> = caps.iter().map(|t| (t.color.0, t.color.1, t.color.2)).collect();
        assert!(colors.len() > 1, "{colors:?}");
    }

    /// A body of the design with no elements draws beside the mesh in its own colour, with its
    /// outline, over results too, and a section caps it in its colour; a meshed body draws as its
    /// mesh only.
    #[test]
    fn unmeshed_bodies_draw_beside_the_mesh_in_their_colours() {
        // The mesh is in the model's millimetres: a metre cube.
        let s = boxes(&[([0.0, 0.0, 0.0], [1000.0, 1000.0, 1000.0])]);
        let mut d = DisplayMesh::from_model(&s.model);
        // Body 0 stands for the meshed part, body 1 for a closed box beside it.
        d.add_surface(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], &[[0, 1, 2]], &[0]);
        let corners: Vec<[f64; 3]> = (0..8).map(|i| [3.0 + f64::from(i & 1), f64::from((i >> 1) & 1), f64::from((i >> 2) & 1)]).collect();
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let tris: Vec<[u32; 3]> = quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect();
        // One face per quad, so the outline is drawn where faces meet.
        let faces: Vec<u32> = (0..tris.len() as u32).map(|t| t / 2).collect();
        d.add_surface(&corners, &tris, &faces);
        d.meshed = vec![true, false];
        d.colors = vec![Some([1, 2, 3]), Some([200, 100, 50])];
        let own = Rgb(200, 100, 50);
        let scene = build(&d, Style::ShadedEdges, Show::DEFAULT, &Palette::LIGHT);
        assert_eq!(scene.tris.iter().filter(|t| t.color == own).count(), 12);
        assert!(!scene.tris.iter().any(|t| t.color == Rgb(1, 2, 3)));
        assert!(scene.lines.iter().any(|l| l.a.x >= 3.0 && l.width == CONTEXT_EDGE_WIDTH));
        // A deformed or contoured plot keeps it, where it is.
        let moved = d.displaced(|_| Some(Vec3::new(0.0, 0.0, 1.0)));
        assert_eq!(moved.surface_tris.len(), 12);
        assert_eq!(context_tris(&moved, &Palette::LIGHT).filter(|t| t.color == own).count(), 12);
        // Cut through both: the box is capped in a darker shade of its colour.
        let plane = Plane::new(Vec3::new(0.0, 0.5, 0.0), Vec3::Y).unwrap();
        let mut cut = scene.clone();
        cut_scene(&mut cut, &s, &d, Show::DEFAULT, &plane, None, &Palette::LIGHT);
        let capped: f64 = on_plane(&cut, &plane, 5.0).filter(|t| t.color == shade_cap(own)).map(area).sum();
        assert!((capped - 1.0).abs() < 1e-12, "{capped}");
        let mesh_cap: f64 = on_plane(&cut, &plane, 5.0).filter(|t| t.color == Palette::LIGHT.hex).map(area).sum();
        assert!((mesh_cap - 1.0).abs() < 1e-12, "{mesh_cap}");
    }

    /// Beams and trusses take the colours of a contour, as the faces do: a displacement along
    /// both, von Mises on the beam's section, another stress on the truss alone, where the beam is grey. Neither keeps its own colour,
    /// which is also one of the legend's.
    #[test]
    fn a_contour_colours_the_line_elements() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1000, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1000, 0, 800]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "rod2", "nodes": [2, 3]}},
            {"command": "model.set.create", "params": {"name": "beam", "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "rod", "elements": [2]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "joint", "nodes": [2]}},
            {"command": "model.set.create", "params": {"name": "hook", "nodes": [3]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20, "height": 40}, "orientation": [0, 1, 0]}}},
            {"command": "model.section.create", "params": {"name": "rod", "set": "rod", "material": "Steel", "kind": {"type": "rod", "area": 10}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "hang", "type": "displacement", "target": {"set": "hook"}, "values": [0, 0, 0, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "joint"}, "vector": [0, 500, -500]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp", "hang"], "loads": ["push"]}}
        ]))
        .unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        let p = Palette::LIGHT;
        let bands = Bands::new(0.0, 1.0, 12);
        let band = |k: u32| bands_color(&p.contour, p.contour_over, &bands, k);
        let own = [ElementKind::Beam2, ElementKind::Rod2].map(|k| p.element(k));
        for (field, on_beam) in [("displacement", true), ("displacement_z", true), ("stress_zz", false)] {
            s.execute("results.contour", &json!({"field": field})).unwrap();
            let scene = super::scene(&s, &p).0;
            let lines: Vec<_> = scene.lines.iter().filter(|l| l.width == LINE_ELEMENT_WIDTH).collect();
            assert!(!lines.is_empty() && lines.iter().all(|l| !own.contains(&l.color)), "{field}");
            let (rod, beam): (Vec<SceneLine>, Vec<SceneLine>) = lines.iter().map(|l| **l).partition(|l| l.a.x == l.b.x);
            // The joint's displacement falls to 0 at both far ends: every band once along each.
            if on_beam {
                for (part, at) in [(&beam, (|q| q.x) as fn(Vec3) -> f64), (&rod, |q| 1.0 - q.z / 0.8)] {
                    assert_eq!(part.len(), 12, "{field}");
                    for l in part {
                        let share = at((l.a + l.b) * 0.5);
                        // A downward displacement_z has its smallest value at the joint.
                        let k = if field == "displacement" { share } else { 1.0 - share };
                        assert_eq!(l.color, band((k * 12.0) as u32), "{field} at {share}");
                    }
                }
            } else {
                assert!(beam.iter().all(|l| l.color == p.no_result) && rod.iter().all(|l| l.color != p.no_result), "{field}");
            }
            let section: Vec<_> = scene.tris.iter().map(|t| t.color).collect();
            assert!(!section.is_empty() && section.iter().all(|c| (*c != p.no_result) == on_beam && !own.contains(c)), "{field}");
        }
        // The beam bends: its section shows many bands, up to the largest: the sideways push bends it more than the truss is pulled.
        let r = s.execute("results.contour", &json!({"field": "von_mises"})).unwrap();
        let (scene, _, shown) = super::scene(&s, &p);
        let section: std::collections::BTreeSet<_> = scene.tris.iter().map(|t| (t.color.0, t.color.1, t.color.2)).collect();
        assert!(section.len() > 6 && scene.tris.iter().all(|t| t.color != p.no_result), "{} colours", section.len());
        let most = r["contour"]["beams"]["max"]["value"].as_f64().unwrap();
        let ([_, high], unit) = shown.contour_shown.unwrap();
        assert!((high / most - 1.0).abs() < 1e-9 && unit.as_deref() == Some("MPa"), "{high}, not {most}");
    }

    #[test]
    fn the_section_and_style_commands_are_checked() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let r = s.execute("view.section", &json!({"plane": "z", "at": 22})).unwrap();
        let z = r["origin"][2].as_f64().unwrap();
        assert!((z - 22.0).abs() < 1e-9, "{r}");
        let plane = s.section.unwrap();
        assert!((plane.origin.z - 0.022).abs() < 1e-12 && plane.normal == Vec3::Z, "the plane is kept in metres");
        s.execute("view.section", &json!({"plane": "x", "flip": true})).unwrap();
        assert_eq!(s.section.unwrap().normal, -Vec3::X);
        s.execute("view.section", &json!({"origin": [1, 2, 3], "normal": [0, 3, 4]})).unwrap();
        let n = s.section.unwrap().normal;
        assert!((n.y - 0.6).abs() < 1e-12 && (n.z - 0.8).abs() < 1e-12);
        let kept = s.section;
        for hostile in [
            json!(null),
            json!({}),
            json!({"plane": "w"}),
            json!({"plane": 3}),
            json!({"plane": "x", "at": "far"}),
            json!({"plane": "x", "at": 1e300}),
            json!({"plane": "x", "bogus": 1}),
            json!({"normal": [1, 0, 0]}),
            json!({"origin": [0, 0, 0], "normal": [0, 0, 0]}),
            json!({"origin": [0, 0], "normal": [0, 0, 1]}),
            json!({"origin": [1e300, 0, 0], "normal": [1, 0, 0]}),
            json!({"origin": [0, 0, 0], "normal": ["x", 0, 1]}),
        ] {
            assert!(s.execute("view.section", &hostile).is_err(), "{hostile}");
            assert_eq!(s.section, kept, "{hostile}");
        }
        s.execute("view.section", &json!({"off": true})).unwrap();
        assert_eq!(s.section, None);
        s.execute("view.style", &json!({"style": "shaded"})).unwrap();
        assert_eq!(s.style, Style::Shaded);
        assert!(s.execute("view.style", &json!({"style": "glossy"})).is_err());
        assert_eq!(s.style, Style::Shaded);
    }

    /// A marked element of a wireframe body leaves the scene's colours alone: `mark` pairs the
    /// scene's triangles with the shaded faces only, as `build` draws them (#1177).
    #[test]
    fn marking_skips_a_wireframe_bodys_faces() {
        let mut m = fieldcraft_model::Model::default();
        for (n, p) in
            [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]].into_iter().enumerate()
        {
            m.set_node(n as u32 + 1, p).unwrap();
            m.set_node(n as u32 + 11, [p[0] + 1.0, p[1], p[2]]).unwrap();
        }
        m.set_element(1, fieldcraft_model::ElementKind::Hex8, (1..=8).collect()).unwrap();
        m.set_element(2, fieldcraft_model::ElementKind::Hex8, (11..=18).collect()).unwrap();
        let mut d = DisplayMesh::from_model_view(&m, &Default::default(), &[1].into_iter().collect());
        // A body without elements beside the mesh: its faces follow the element faces in the scene.
        d.add_surface(&[[5.0, 0.0, 0.0], [6.0, 0.0, 0.0], [5.0, 1.0, 0.0]], &[[0, 1, 2]], &[0]);
        d.meshed = vec![false];
        let p = Palette::LIGHT;
        let mut scene = build(&d, Style::ShadedEdges, Show::DEFAULT, &p);
        assert_eq!(scene.tris.len(), 13, "the shaded cube's twelve and the context triangle");
        let before: Vec<Rgb> = scene.tris.iter().map(|t| t.color).collect();
        mark(&mut scene, &d, &[1].into_iter().collect(), Rgb(255, 0, 0));
        assert_eq!(scene.tris.iter().map(|t| t.color).collect::<Vec<_>>(), before, "the wire element's faces are not drawn");
        mark(&mut scene, &d, &[2].into_iter().collect(), Rgb(255, 0, 0));
        assert_eq!(scene.tris.iter().filter(|t| t.color == Rgb(255, 0, 0)).count(), 12, "the shaded element's faces are");
        assert_ne!(scene.tris[12].color, Rgb(255, 0, 0), "the context triangle keeps its colour");
        // In Shaded, every edge of the wire cube is drawn, the four on the face it shares too.
        let no_geometry = Show { geometry: false, ..Show::DEFAULT };
        let lines = build(&d, Style::Shaded, no_geometry, &p).lines;
        assert_eq!(lines.len(), 12, "{lines:?}");
        assert!(lines.iter().all(|l| l.color == p.hex), "in the wire colour");
        // With edges, the shaded cube's in the edge colour and the wire cube's in the wire colour.
        assert_ne!(p.hex, p.mesh_edge);
        let count = |lines: &[SceneLine], c: Rgb| lines.iter().filter(|l| l.color == c).count();
        let lines = build(&d, Style::ShadedEdges, no_geometry, &p).lines;
        assert_eq!((count(&lines, p.mesh_edge), count(&lines, p.hex)), (12, 12), "{lines:?}");
        // Cubes sharing a face: the four edges on it are drawn once, as the shaded cube's, in the
        // edge colour with its edges, in the wire colour in Shaded.
        let mut m = fieldcraft_model::Model::default();
        for (n, p) in (0..12).map(|n| (n as u32 + 1, [f64::from(n % 3), f64::from(n / 3 % 2), f64::from(n / 6)])) {
            m.set_node(n, p).unwrap();
        }
        m.set_element(1, fieldcraft_model::ElementKind::Hex8, vec![1, 2, 5, 4, 7, 8, 11, 10]).unwrap();
        m.set_element(2, fieldcraft_model::ElementKind::Hex8, vec![2, 3, 6, 5, 8, 9, 12, 11]).unwrap();
        let d = DisplayMesh::from_model_view(&m, &Default::default(), &[1].into_iter().collect());
        let lines = build(&d, Style::ShadedEdges, no_geometry, &p).lines;
        assert_eq!((count(&lines, p.mesh_edge), count(&lines, p.hex)), (12, 8), "{lines:?}");
        let lines = build(&d, Style::Shaded, no_geometry, &p).lines;
        assert_eq!((count(&lines, p.mesh_edge), count(&lines, p.hex)), (0, 12), "{lines:?}");
    }
}
