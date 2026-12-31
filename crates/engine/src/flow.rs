//! The display of a fluid step's result: its fields per cell drawn as a coloured slice through the
//! domain, on the obstacles' surfaces beside the fluid, and as streamlines coloured by speed or temperature
//! ([`fieldcraft_render::flow`]), as the results view's [`FlowView`] asks. The headless pictures
//! ([`crate::view`]) and the desktop viewport draw the same [`FlowPlot`]; the part stays drawn
//! (a fluid step does not deform it).
//!
//! A fluid step is first shown with velocity magnitude on a slice normal to the horizontal axis
//! across the flow (the slice holds the flow and the vertical: Z is up), on the symmetry plane
//! of the domain along that axis when the model's domain has one (else through its middle), on
//! the obstacles, and with streamlines seeded on the inlet face upstream of the obstacles.

use std::sync::{Arc, Mutex, Weak};

use fieldcraft_lbm::{FluidResult, Frame};
use fieldcraft_model::{BoxFace, FaceCondition, Model};
use fieldcraft_render::contour::{Bands, banded, bands_color};
use fieldcraft_render::flow::{self, CellGrid, Slice, Streamline};
use fieldcraft_render::section::Plane;
use fieldcraft_render::{Aabb3, Rgb, Scene, SceneLine, Vec3};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::results::{Field, Kind, Pick, ResultsView, magnitude};
use crate::{EngineError, Result, StepResult};

pub mod line;
pub mod wall;

/// Streamlines traced when no count is given, and the steps (half a cell each) each may take.
pub const DEFAULT_STREAMLINES: u32 = 64;
pub const DEFAULT_STREAMLINE_STEPS: u32 = 4_000;
/// Most streamlines and most steps of one, as commands accept them.
pub const MAX_STREAMLINES: u32 = flow::MAX_STREAMLINES as u32;
pub const MAX_STREAMLINE_STEPS: u32 = flow::MAX_STREAMLINE_STEPS as u32;
/// A streamline's width, in points.
pub const STREAMLINE_WIDTH: f64 = 1.5;

/// A coordinate axis: the normal of a slice.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Axis {
    X,
    Y,
    Z,
}

impl Axis {
    pub const ALL: [Axis; 3] = [Axis::X, Axis::Y, Axis::Z];

    /// 0, 1, 2.
    pub fn index(self) -> usize {
        match self {
            Axis::X => 0,
            Axis::Y => 1,
            Axis::Z => 2,
        }
    }

    pub fn id(self) -> &'static str {
        match self {
            Axis::X => "x",
            Axis::Y => "y",
            Axis::Z => "z",
        }
    }

    /// The extent of a box along the axis.
    pub fn span(self, b: &Aabb3) -> (f64, f64) {
        match self {
            Axis::X => (b.min.x, b.max.x),
            Axis::Y => (b.min.y, b.max.y),
            Axis::Z => (b.min.z, b.max.z),
        }
    }

    pub fn parse(id: &str) -> Option<Axis> {
        Axis::ALL.into_iter().find(|a| a.id().eq_ignore_ascii_case(id.trim()))
    }
}

/// A slice through the domain: normal to `axis` at `position` along it (`None`: the domain's
/// middle).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SliceView {
    pub axis: Axis,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub position: Option<f64>,
    /// A finite-volume step's plane of any direction, in place of the one normal to `axis`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oblique: Option<Oblique>,
}

/// A plane of any direction: a point on it and its unit normal.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Oblique {
    pub origin: [f64; 3],
    pub normal: [f64; 3],
}

impl SliceView {
    /// The slice normal to `axis` at `position`.
    pub fn normal_to(axis: Axis, position: Option<f64>) -> SliceView {
        SliceView { axis, position, oblique: None }
    }

    /// The plane a finite-volume step's cells, which fill `bounds`, are cut on; `None` for a box with no cells.
    pub fn plane(&self, bounds: &Aabb3) -> Option<Plane> {
        if bounds.is_empty() {
            return None;
        }
        if let Some(o) = self.oblique {
            return Plane::new(Vec3::from(o.origin), Vec3::from(o.normal));
        }
        let (lo, hi) = self.axis.span(bounds);
        let along = |x: f64| Vec3::from([0, 1, 2].map(|i| if i == self.axis.index() { x } else { 0.0 }));
        Plane::new(along(self.held(lo, hi)), along(1.0))
    }

    /// The position held between `lo` and `hi`; their middle without one.
    pub fn held(&self, lo: f64, hi: f64) -> f64 {
        self.position.filter(|p| p.is_finite()).unwrap_or(0.5 * (lo + hi)).clamp(lo.min(hi), hi.max(lo))
    }

    /// Where a finite-volume step's slice lies, in `display`, as `results.slice` takes it.
    pub fn report(&self, bounds: &Aabb3, display: &fieldcraft_model::DisplaySystem) -> Value {
        use crate::results::{Quantity, shown, shown_all};
        if let Some(o) = self.oblique {
            return json!({"origin": shown_all(Quantity::Length, o.origin, display), "normal": o.normal});
        }
        let (lo, hi) = self.axis.span(bounds);
        json!({"axis": self.axis, "position": shown(Quantity::Length, self.held(lo, hi), display)})
    }
}

/// Streamlines: from `seeds`, or (`None`) `count` seeds on the inlet face upstream of the
/// obstacles; each at most `max_steps` steps of half a cell.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StreamlineView {
    pub count: u32,
    pub max_steps: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seeds: Option<Vec<[f64; 3]>>,
}

impl Default for StreamlineView {
    fn default() -> Self {
        StreamlineView { count: DEFAULT_STREAMLINES, max_steps: DEFAULT_STREAMLINE_STEPS, seeds: None }
    }
}

/// What a fluid step's display shows besides the field's legend (the view's contour field:
/// velocity, pressure, temperature or wall heat flux; `None` draws no colours).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FlowView {
    /// The slice, `None` for none.
    pub slice: Option<SliceView>,
    /// The obstacles' surfaces coloured by the field in the fluid beside them.
    pub surface: bool,
    pub streamlines: Option<StreamlineView>,
}

impl FlowView {
    /// A fluid result's first look: a slice across the flow on its symmetry plane (`symmetry`, from
    /// [`symmetry_faces`]; else through the middle), the surfaces coloured, streamlines from the inlet.
    pub fn for_result(r: &FluidResult, symmetry: [bool; 6]) -> FlowView {
        let along = r.frames.last().map_or(Axis::X, |f| direction(r, f).0);
        // The slice holds the flow and the vertical (Z is up); for a flow along y, it is normal to x.
        let axis = if along == Axis::Y { Axis::X } else { Axis::Y };
        let position = symmetry_position(r, axis, symmetry);
        FlowView { slice: Some(SliceView::normal_to(axis, position)), surface: true, streamlines: Some(StreamlineView::default()) }
    }

    /// What `view` shows of fluid result `r`: its own settings, or the result's first look. A view
    /// without its own `flow` has no model at hand here, so its first look has no symmetry planes.
    pub fn of<'a>(view: &'a ResultsView, r: &FluidResult) -> std::borrow::Cow<'a, FlowView> {
        match &view.flow {
            Some(f) => std::borrow::Cow::Borrowed(f),
            None => std::borrow::Cow::Owned(FlowView::for_result(r, [false; 6])),
        }
    }
}

/// The result's grid of cells.
pub fn grid(r: &FluidResult) -> CellGrid {
    CellGrid { origin: r.grid.origin, spacing: r.grid.spacing, cells: r.grid.cells }
}

/// The index of the frame of a fluid result `pick` asks for (`None`: the last).
pub fn frame_index(r: &FluidResult, pick: Pick) -> Result<usize> {
    let last = r.frames.len().checked_sub(1).ok_or_else(|| EngineError::Params(format!("step `{}` has no frames", r.step)))?;
    let k = pick.frame.unwrap_or(last);
    if k > last {
        return Err(EngineError::Params(format!("step `{}` has frames 0 to {last}; there is no frame {k}", r.step)));
    }
    Ok(k)
}

/// The frame of a fluid result `pick` asks for (`None`: the last).
pub fn frame(r: &FluidResult, pick: Pick) -> Result<&Frame> {
    let k = frame_index(r, pick)?;
    r.frames.get(k).ok_or_else(|| EngineError::Params(format!("step `{}` has no frame {k}", r.step)))
}

/// The axis the flow mostly runs along in a frame (by its mean velocity over the fluid cells) and
/// whether it runs toward its high end; along +x when the fluid is at rest.
pub fn direction(r: &FluidResult, f: &Frame) -> (Axis, bool) {
    let mut sum = [0.0f64; 3];
    for (k, v) in f.velocity.iter().enumerate() {
        if !r.solid.get(k).copied().unwrap_or(false) {
            for (s, c) in sum.iter_mut().zip(v) {
                if c.is_finite() {
                    *s += f64::from(*c);
                }
            }
        }
    }
    let axis = Axis::ALL.into_iter().fold(Axis::X, |best, a| if sum[a.index()].abs() > sum[best.index()].abs() { a } else { best });
    (axis, sum[axis.index()] >= 0.0)
}

/// A cell field's value in every cell of a frame: velocity magnitude, pressure or temperature, NaN in the
/// solid cells.
pub fn cell_values(r: &FluidResult, field: Field, f: &Frame) -> Result<Vec<f64>> {
    let solid = |k: usize| r.solid.get(k).copied().unwrap_or(false);
    let values: Vec<f64> = match field {
        Field::Velocity => f.velocity.iter().map(|v| magnitude(v.map(f64::from))).collect(),
        Field::Pressure => f.pressure.iter().map(|p| f64::from(*p)).collect(),
        Field::Temperature if f.temperature.len() == r.grid.len() && !f.temperature.is_empty() => r.temperatures(f),
        Field::Temperature => {
            return Err(EngineError::Params(format!(
                "temperature is not available for fluid step `{}`: this frame has no complete temperature field (isothermal flow)",
                r.step
            )));
        }
        _ => {
            return Err(EngineError::Params(format!(
                "{} is not available for fluid step `{}` (velocity, pressure or temperature)",
                field.label(),
                r.step
            )));
        }
    };
    Ok(values.into_iter().enumerate().map(|(k, v)| if solid(k) || !v.is_finite() { f64::NAN } else { v }).collect())
}

/// The smallest and largest value over the interior fluid cells, with their cells: the
/// open-boundary (inlet and outlet) layers are excluded because a wake reaching a pressure outlet
/// distorts the last layer (#590), which would otherwise report a spurious peak there.
pub fn interior_range(r: &FluidResult, values: &[f64]) -> Option<((usize, f64), (usize, f64))> {
    let inner: Vec<f64> = values.iter().enumerate().map(|(k, v)| if r.in_open_layer(k) { f64::NAN } else { *v }).collect();
    cell_range(&inner).or_else(|| cell_range(values))
}

/// The smallest and largest value, with their cells.
pub fn cell_range(values: &[f64]) -> Option<((usize, f64), (usize, f64))> {
    let mut out: Option<((usize, f64), (usize, f64))> = None;
    for (k, &v) in values.iter().enumerate().filter(|(_, v)| v.is_finite()) {
        out = Some(match out {
            None => ((k, v), (k, v)),
            Some((lo, hi)) => (if v < lo.1 { (k, v) } else { lo }, if v > hi.1 { (k, v) } else { hi }),
        });
    }
    out
}

/// The centre of cell `k` of a result's grid.
pub fn cell_centre(r: &FluidResult, k: usize) -> [f64; 3] {
    let g = grid(r);
    let c = g.centre(g.coords(k));
    [c.x, c.y, c.z]
}

/// Which box faces of the fluid result's domain are symmetry planes, in `BoxFace::ALL` order, read
/// from the model as it is now (the result does not record them). A step or domain the model no
/// longer has gives none: the slice then goes through the middle.
pub fn symmetry_faces(model: &Model, r: &FluidResult) -> [bool; 6] {
    let domain = model.step(&r.step).and_then(|s| s.procedure.fluid_domain()).and_then(|name| model.fluid_domain(name));
    match domain {
        Some(d) => BoxFace::ALL.map(|f| matches!(d.faces.get(f), FaceCondition::Symmetry {})),
        None => [false; 6],
    }
}

/// The automatic position along `axis`: the first cell layer on the axis's symmetry face (the low one
/// when both are), the plane itself being the domain's face, where a slice would show only its outer
/// layer; `None` (the middle) when the axis has no symmetry face.
pub fn symmetry_position(r: &FluidResult, axis: Axis, symmetry: [bool; 6]) -> Option<f64> {
    let g = grid(r);
    let a = axis.index();
    let half = 0.5 * r.grid.spacing;
    let on_face = |max: bool| BoxFace::ALL.iter().zip(symmetry).any(|(f, s)| s && f.axis() == a && f.is_max() == max);
    if on_face(false) {
        Some(g.start(a) + half)
    } else if on_face(true) {
        Some(g.end(a) - half)
    } else {
        None
    }
}

/// Where a slice lies: its position, or the middle of the domain, held inside it.
pub fn slice_position(r: &FluidResult, s: &SliceView) -> f64 {
    let g = grid(r);
    let a = s.axis.index();
    let (lo, hi) = (g.start(a), g.end(a));
    s.held(lo, hi)
}

/// The seeds streamlines start from: the given ones, or `count` on the inlet face (where the
/// flow enters the domain) upstream of the obstacles.
pub fn seeds(r: &FluidResult, f: &Frame, s: &StreamlineView) -> Vec<Vec3> {
    match &s.seeds {
        Some(points) => points.iter().map(|p| Vec3::from(*p)).collect(),
        None => {
            let (axis, toward_high) = direction(r, f);
            flow::face_seeds(&grid(r), &r.solid, axis.index(), !toward_high, s.count as usize)
        }
    }
}

/// The streamlines a view asks for in a frame, and how many seeds they started from.
pub fn trace(r: &FluidResult, f: &Frame, s: &StreamlineView) -> (usize, Vec<Streamline>) {
    let seeds = seeds(r, f, s);
    (seeds.len(), flow::streamlines(&grid(r), &f.velocity, &r.solid, &seeds, s.max_steps as usize))
}

/// Streamlines traced once and shared: `results.streamlines` traces them for its reply, and the
/// plot drawn right after takes them from here instead of tracing them again (at the caps, a
/// trace is 2 000 000 points). One entry: the lines of one result, frame and settings, kept
/// while that result lives.
#[derive(Debug, Default)]
pub struct TraceCache(Mutex<Option<Traced>>);

#[derive(Clone, Debug)]
struct Traced {
    result: Weak<StepResult>,
    frame: usize,
    view: StreamlineView,
    seeds: usize,
    lines: Arc<Vec<Streamline>>,
}

impl Clone for TraceCache {
    fn clone(&self) -> Self {
        TraceCache(Mutex::new(self.lock().clone()))
    }
}

impl TraceCache {
    fn lock(&self) -> std::sync::MutexGuard<'_, Option<Traced>> {
        self.0.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    /// The streamlines `s` asks for in frame `k` of the fluid result `result`, and how many
    /// seeds they started from: the kept ones when they are those, else traced now and kept.
    pub fn trace(&self, result: &Arc<StepResult>, k: usize, s: &StreamlineView) -> Result<(usize, Arc<Vec<Streamline>>)> {
        let Kind::Fluid(r) = result.kind() else { return Err(EngineError::Params("streamlines are traced in fluid steps".into())) };
        let f = r.frames.get(k).ok_or_else(|| EngineError::Params(format!("step `{}` has no frame {k}", r.step)))?;
        self.kept_or(result, k, s, || Ok(trace(r, f, s)))
    }

    /// [`TraceCache::trace`] for a finite-volume step, whose cells `model` holds.
    pub fn trace_fv(&self, model: &Model, result: &Arc<StepResult>, k: usize, s: &StreamlineView) -> Result<(usize, Arc<Vec<Streamline>>)> {
        let Kind::FluidFv(r) = result.kind() else {
            return Err(EngineError::Params("finite-volume streamlines are traced in finite-volume steps".into()));
        };
        let f = r.frames.get(k).ok_or_else(|| EngineError::Params(format!("step `{}` has no frame {k}", r.step)))?;
        let given = s.seeds.as_deref();
        self.kept_or(result, k, s, || crate::fv::flow::trace(model, r, f, given, s.count as usize, s.max_steps as usize))
    }

    /// The kept trace when it is that of `result`'s frame `k` and settings `s`, else `trace` now, kept.
    fn kept_or(
        &self,
        result: &Arc<StepResult>,
        k: usize,
        s: &StreamlineView,
        trace: impl FnOnce() -> Result<(usize, Vec<Streamline>)>,
    ) -> Result<(usize, Arc<Vec<Streamline>>)> {
        if let Some(t) = self.lock().as_ref()
            && t.frame == k
            && t.view == *s
            && t.result.upgrade().is_some_and(|a| Arc::ptr_eq(&a, result))
        {
            return Ok((t.seeds, t.lines.clone()));
        }
        let (seeds, lines) = trace()?;
        let lines = Arc::new(lines);
        *self.lock() = Some(Traced { result: Arc::downgrade(result), frame: k, view: s.clone(), seeds, lines: lines.clone() });
        Ok((seeds, lines))
    }
}

/// The value of a lattice field at `p` for colouring a surface or a line (NaN without a grid).
fn sample_at(plot: &FlowPlot, values: &[f64], p: Vec3) -> f64 {
    plot.grid.as_ref().map_or(f64::NAN, |g| flow::sample(g, values, p))
}

/// The display of the finite-volume step `result` the view asks for: its slice (drawn by [`draw_cut`], as its field is
/// nodal) and its streamlines from `traced`, both on the cells of the session's
/// model (the slice on those the view shows), the lines coloured by speed when the view
/// shows velocity.
pub fn plot_fv(session: &crate::Session, view: &ResultsView, result: &Arc<StepResult>, traced: &TraceCache) -> Result<FlowPlot> {
    let model = &session.model;
    let Kind::FluidFv(r) = result.kind() else { return Err(EngineError::Params("the finite-volume display shows finite-volume steps".into())) };
    let (k, frame) = crate::fv::fields::pick_frame(r, view.pick())?;
    let fv = view.flow.clone().unwrap_or(FlowView { slice: None, surface: false, streamlines: None });
    let (seeds, streamlines) = match &fv.streamlines {
        Some(s) => traced.trace_fv(model, result, k, s)?,
        None => (0, Arc::default()),
    };
    let speed = if view.contour == Some(Field::Velocity) {
        let speeds: Vec<f64> = frame.velocity.iter().map(|v| magnitude(v.map(f64::from))).collect();
        cell_range(&speeds).map(|(lo, hi)| view.bands(lo.1, hi.1))
    } else {
        None
    };
    let extent = crate::fv::flow::bounds(model, r);
    // Without a field there is nothing to colour it by, as for a lattice step's.
    let plane = fv.slice.as_ref().filter(|_| view.contour.is_some()).and_then(|s| s.plane(&extent));
    let cut = plane.map(|p| crate::fv::flow::cut(model, r, p, &session.hidden_elements()));
    Ok(FlowPlot {
        grid: None,
        extent,
        contour: None,
        slice: None,
        cut,
        surface: false,
        streamlines,
        seeds,
        speed,
        view: fv,
        wall_values: Vec::new(),
        wall_positions: Vec::new(),
    })
}

/// A cell field ready to colour: its values, bands and extremes (with their cells).
#[derive(Clone, Debug, PartialEq)]
pub struct CellContour {
    pub field: Field,
    pub values: Vec<f64>,
    pub bands: Bands,
    pub min: (usize, f64),
    pub max: (usize, f64),
}

/// A fluid step's display, ready to draw ([`draw`]).
#[derive(Clone, Debug, PartialEq)]
pub struct FlowPlot {
    /// What it shows: the view's settings, or the result's first look.
    pub view: FlowView,
    /// The lattice's grid of cells; None for a finite-volume step, drawn on the model's own cells.
    pub grid: Option<CellGrid>,
    /// The box the drawn flow lives in.
    pub extent: Aabb3,
    /// The field coloured, when there is one.
    pub contour: Option<CellContour>,
    /// The slice (with its normal axis and position), when there is one and a field to colour it.
    pub slice: Option<(Axis, f64, Slice)>,
    /// A finite-volume step's slice: its cells cut on a plane.
    pub cut: Option<crate::fv::flow::Cut>,
    pub surface: bool,
    /// Shared with the [`TraceCache`] they came from.
    pub streamlines: Arc<Vec<Streamline>>,
    /// The seeds they were traced from (the given ones, or those the inlet face's grid fits).
    pub seeds: usize,
    /// The bands streamlines are coloured by speed over: the legend's when it shows velocity;
    /// `None` draws them in one colour (the legend shows another field).
    pub speed: Option<Bands>,
    /// Face-averaged heat values paired with the displayed geometry triangles.
    pub wall_values: Vec<([Vec3; 3], Option<f64>)>,
    /// A point on each recorded wall face for the legend's extreme markers.
    pub wall_positions: Vec<Option<Vec3>>,
}

impl FlowPlot {
    /// The box around what is drawn of the flow: the domain, with a slice or streamlines.
    pub fn bounds(&self) -> Aabb3 {
        if self.slice.is_some() || self.cut.is_some() || !self.streamlines.is_empty() { self.extent } else { Aabb3::EMPTY }
    }
}

/// The display of the fluid result `result` the view asks for, its streamlines from `traced`.
pub fn plot(view: &ResultsView, result: &Arc<StepResult>, traced: &TraceCache) -> Result<FlowPlot> {
    let Kind::Fluid(r) = result.kind() else { return Err(EngineError::Params("the flow display shows fluid steps".into())) };
    let k = frame_index(r, view.pick())?;
    let f = frame(r, view.pick())?;
    let fv = FlowView::of(view, r).into_owned();
    let contour = match view.contour.filter(|c| matches!(c, Field::Velocity | Field::Pressure | Field::Temperature)) {
        Some(field) => {
            let values = cell_values(r, field, f)?;
            interior_range(r, &values).map(|(min, max)| CellContour { field, bands: view.bands(min.1, max.1), min, max, values })
        }
        None => None,
    };
    let g = grid(r);
    let slice = match (&fv.slice, &contour) {
        (Some(s), Some(c)) => {
            let at = slice_position(r, s);
            flow::slice(&g, &c.values, s.axis.index(), at).map(|sl| (s.axis, at, sl))
        }
        _ => None,
    };
    let extent = g.bounds();
    let (seeds, streamlines) = match &fv.streamlines {
        Some(s) => traced.trace(result, k, s)?,
        None => (0, Arc::default()),
    };
    let speed = contour.as_ref().filter(|c| c.field == Field::Velocity).map(|c| c.bands);
    Ok(FlowPlot {
        grid: Some(g),
        extent,
        contour,
        slice,
        cut: None,
        surface: fv.surface,
        streamlines,
        seeds,
        speed,
        view: fv,
        wall_values: Vec::new(),
        wall_positions: Vec::new(),
    })
}

/// Add the obstacle face mapping shared by the desktop and headless views.
pub fn plot_with_surfaces(
    view: &ResultsView,
    result: &Arc<StepResult>,
    traced: &TraceCache,
    session: &crate::Session,
    base: &fieldcraft_render::DisplayMesh,
    bodies: &[&str],
) -> Result<FlowPlot> {
    if matches!(result.kind(), Kind::FluidFv(_)) {
        return plot_fv(session, view, result, traced);
    }
    let mut out = plot(view, result, traced)?;
    if view.contour == Some(Field::Temperature)
        && let Kind::Fluid(r) = result.kind()
    {
        // An obstacle face held at a temperature is drawn at it: sampling the fluid beside it
        // would mix in the cooler cells further out.
        let held = held_temperatures(session, r, base, bodies);
        if held.iter().any(Option::is_some) {
            if let Some(c) = &mut out.contour {
                // A held face beyond the fluid's range is the extreme: the legend, its Max/Min
                // lines and the viewport's marker all name it. Its label continues past the
                // cells, into `wall_positions` (see [`FlowPlot::wall_positions`]).
                let cells = c.values.len();
                for (t, v) in base.surface_tris.iter().zip(&held) {
                    let Some(v) = *v else { continue };
                    let at = || (t.p[0] + t.p[1] + t.p[2]) * (1.0 / 3.0);
                    if v > c.max.1 {
                        c.max = (cells + out.wall_positions.len(), v);
                        out.wall_positions.push(Some(at()));
                    } else if v < c.min.1 {
                        c.min = (cells + out.wall_positions.len(), v);
                        out.wall_positions.push(Some(at()));
                    }
                }
                c.bands = view.bands(c.min.1, c.max.1);
            }
            out.wall_values = base.surface_tris.iter().zip(held).map(|(t, v)| (t.p, v)).collect();
        }
    }
    if view.contour == Some(Field::WallHeatFlux) {
        let Kind::Fluid(r) = result.kind() else { return Ok(out) };
        let faces = wall::faces(session, r, view.pick())?;
        let positions: std::collections::BTreeMap<_, _> = base
            .surface_tris
            .iter()
            .filter_map(|t| bodies.get(t.body as usize).map(|name| ((*name, t.face), (t.p[0] + t.p[1] + t.p[2]) * (1.0 / 3.0))))
            .collect();
        out.wall_positions = faces.iter().map(|f| positions.get(&(f.body.as_str(), f.index)).copied()).collect();
        let values: Vec<f64> = faces.iter().map(|f| f.flux.unwrap_or(f64::NAN)).collect();
        out.contour =
            cell_range(&values).map(|(min, max)| CellContour { field: Field::WallHeatFlux, bands: view.bands(min.1, max.1), min, max, values });
        out.wall_values = base.surface_tris.iter().zip(wall::triangle_values(&faces, base, bodies)).map(|(t, v)| (t.p, v)).collect();
    }
    Ok(out)
}

/// Per displayed surface triangle, the temperature its obstacle face is held at, when the step's
/// domain holds that face at one and the result is of the current model.
fn held_temperatures(session: &crate::Session, r: &FluidResult, base: &fieldcraft_render::DisplayMesh, bodies: &[&str]) -> Vec<Option<f64>> {
    let faces = held_faces(session, r);
    let held: std::collections::BTreeMap<_, _> = faces.iter().map(|h| ((h.body.as_str(), h.index), h.value)).collect();
    base.surface_tris.iter().map(|t| bodies.get(t.body as usize).and_then(|name| held.get(&(*name, t.face)).copied())).collect()
}

/// An obstacle face the step's fluid domain holds at a temperature.
pub struct HeldFace {
    pub body: String,
    pub face: String,
    pub index: u32,
    pub value: f64,
}

/// The faces the step's fluid domain holds at a temperature, when the result is of the current
/// model (a stale result was solved with other conditions).
pub fn held_faces(session: &crate::Session, r: &FluidResult) -> Vec<HeldFace> {
    if session.latest_result(&r.step).is_some_and(|(_, current)| !current) {
        return Vec::new();
    }
    let Some(thermal) = session
        .model
        .step(&r.step)
        .and_then(|st| st.procedure.fluid_domain())
        .and_then(|d| session.model.fluid_domain(d))
        .and_then(|d| d.thermal.as_ref())
    else {
        return Vec::new();
    };
    let design = session.design.as_deref();
    let mut out = Vec::new();
    for sb in &thermal.surfaces {
        let (fieldcraft_model::ThermalCondition::Temperature { value }, fieldcraft_model::Entity::Face(face)) = (&sb.condition, &sb.face.entity)
        else {
            continue;
        };
        let index = design.and_then(|d| d.bodies.iter().find(|b| b.name == sb.face.body)).and_then(|b| b.face_index(face));
        if let Some(index) = index {
            out.push(HeldFace { body: sb.face.body.clone(), face: face.clone(), index, value: *value });
        }
    }
    out
}

/// The colours a flow plot is drawn in.
#[derive(Clone, Copy, Debug)]
pub struct FlowColors<'a> {
    /// The contour scale, low to high, and values above a clamped legend's maximum.
    pub stops: &'a [Rgb],
    pub over: Rgb,
    /// Streamlines when the legend shows neither velocity nor temperature.
    pub plain: Rgb,
}

/// Draw a finite-volume step's slice into `scene`: the nodal field `at` (by node label) interpolated onto the cut and
/// split into `bands`.
pub fn draw_cut(cut: &crate::fv::flow::Cut, at: &impl Fn(u32) -> f64, bands: &Bands, color: &impl Fn(Option<u32>) -> Rgb, scene: &mut Scene) {
    for c in &cut.caps {
        banded(c.positions(), c.values(at), cut.plane.normal, bands, color, &mut scene.tris);
    }
}

/// Draw `plot` into `scene`, which holds the model as drawn: its faces beside the fluid
/// coloured by the field (when the surface is shown), then the slice and the streamlines.
pub fn draw(plot: &FlowPlot, scene: &mut Scene, colors: &FlowColors) {
    if let Some(c) = &plot.contour {
        let color = |band: Option<u32>| band.map_or(colors.plain, |k| bands_color(colors.stops, colors.over, &c.bands, k));
        if plot.surface && c.field == Field::WallHeatFlux {
            // Only tagged geometry triangles can receive wall heat. A structural mesh or
            // hidden geometry must not accidentally inherit a face's value by index.
            if scene.tris.len() == plot.wall_values.len() {
                for (tri, (points, value)) in scene.tris.iter_mut().zip(&plot.wall_values) {
                    if tri.p == *points
                        && let Some(v) = value
                    {
                        tri.color = color(c.bands.band(*v));
                    }
                }
            }
        } else if plot.surface {
            let model = std::mem::take(&mut scene.tris);
            // Faces held at a temperature (`wall_values`, matched by position as for wall heat).
            let held = (c.field == Field::Temperature && model.len() == plot.wall_values.len()).then_some(&plot.wall_values);
            for (k, t) in model.into_iter().enumerate() {
                if let Some((points, Some(v))) = held.and_then(|h| h.get(k))
                    && t.p == *points
                {
                    banded(t.p, [*v; 3], t.normal, &c.bands, &color, &mut scene.tris);
                    continue;
                }
                let v = t.p.map(|p| sample_at(plot, &c.values, p));
                let (sum, known) = v.iter().filter(|x| !x.is_nan()).fold((0.0, 0u32), |(s, n), x| (s + x, n + 1));
                if known == 0 {
                    scene.tris.push(t);
                    continue;
                }
                let mean = sum / f64::from(known);
                banded(t.p, v.map(|x| if x.is_nan() { mean } else { x }), t.normal, &c.bands, &color, &mut scene.tris);
            }
        }
        if let Some((_, _, s)) = &plot.slice {
            for t in &s.tris {
                banded(t.p, t.v, s.normal, &c.bands, &color, &mut scene.tris);
            }
        }
    }
    for l in plot.streamlines.iter() {
        for (k, w) in l.points.windows(2).enumerate() {
            let (Some(&a), Some(&b)) = (w.first(), w.get(1)) else { continue };
            let speed = 0.5 * (l.speed.get(k).copied().unwrap_or(0.0) + l.speed.get(k + 1).copied().unwrap_or(0.0));
            let temperature = plot.contour.as_ref().filter(|c| c.field == Field::Temperature);
            let color = if let Some(c) = temperature {
                let value = sample_at(plot, &c.values, (a + b) * 0.5);
                c.bands.band(value).map(|k| bands_color(colors.stops, colors.over, &c.bands, k))
            } else {
                plot.speed.as_ref().and_then(|b| b.band(speed).map(|k| bands_color(colors.stops, colors.over, b, k)))
            }
            .unwrap_or(colors.plain);
            scene.lines.push(SceneLine { a, b, color, width: STREAMLINE_WIDTH });
        }
    }
}

/// What a fluid step's display shows, for the `results.*` replies: the field's range with the
/// cells (and their centres) of its extremes, the slice and the streamlines' settings.
pub fn report(view: &ResultsView, r: &FluidResult, display: &fieldcraft_model::DisplaySystem) -> Value {
    use crate::results::{Quantity, shown, shown_all, unit_of};
    let mut out = json!({});
    let Ok(f) = frame(r, view.pick()) else { return out };
    out["time"] = json!(shown(Quantity::Time, f.time, display));
    if let Some(field) = view.contour
        && let Ok(values) = cell_values(r, field, f)
    {
        let q = field.quantity();
        let value = |v: f64| q.map_or(v, |q| shown(q, v, display));
        let end = |(k, v): (usize, f64)| json!({"cell": k, "at": shown_all(Quantity::Length, cell_centre(r, k), display), "value": value(v)});
        let range = interior_range(r, &values).map(|(lo, hi)| json!({"min": end(lo), "max": end(hi)}));
        let unit = q.and_then(|q| unit_of(q, display));
        out["contour"] = json!({"field": field, "label": field.label(), "unit": unit, "range": range});
        if view.range_min.is_some() || view.range_max.is_some() {
            out["contour"]["legend"] = json!({"min": view.range_min.map(value), "max": view.range_max.map(value)});
        }
    }
    let fv = FlowView::of(view, r);
    out["slice"] = match fv.slice.as_ref().filter(|_| view.contour != Some(Field::WallHeatFlux)) {
        Some(s) => json!({"axis": s.axis, "position": shown(Quantity::Length, slice_position(r, s), display)}),
        None => Value::Null,
    };
    out["surface"] = json!(fv.surface);
    out["streamlines"] = match &fv.streamlines {
        Some(s) => {
            let mut v = json!({"count": s.count, "max_steps": s.max_steps});
            match &s.seeds {
                Some(points) => v["seeds"] = json!(points.len()),
                None => {
                    let (axis, high) = direction(r, f);
                    v["inlet"] = json!(format!("{}_{}", axis.id(), if high { "min" } else { "max" }));
                }
            }
            v
        }
        None => Value::Null,
    };
    out
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use fieldcraft_lbm::{FluidStats, Grid};

    /// A synthetic fluid result: a 10 × 4 × 4 grid of unit cells, a solid 2 × 2 × 2 block at
    /// x, y, z in [5, 7] × [1, 3] × [1, 3], the fluid moving along +x at the speed of its x and
    /// the pressure falling along x.
    pub(crate) fn channel() -> FluidResult {
        let grid = Grid { origin: [0.0; 3], spacing: 1.0, cells: [10, 4, 4] };
        let n = grid.len();
        let solid: Vec<bool> = (0..n).map(|c| matches!(grid.coords(c), [5 | 6, 1 | 2, 1 | 2])).collect();
        let velocity: Vec<[f32; 3]> = (0..n).map(|c| if solid[c] { [0.0; 3] } else { [grid.coords(c)[0] as f32 + 1.0, 0.0, 0.0] }).collect();
        let pressure: Vec<f32> = (0..n).map(|c| if solid[c] { 0.0 } else { 10.0 - grid.coords(c)[0] as f32 }).collect();
        let at_rest = Frame { time: 0.0, step: 0, velocity: vec![[0.0; 3]; n], pressure: vec![0.0; n], mass: 1.0, ..Frame::default() };
        let last = Frame { time: 1.0, step: 10, velocity, pressure, mass: 1.0, ..Frame::default() };
        let stats = FluidStats {
            validity: None,
            cells: n,
            fluid_cells: n - 8,
            steps: 10,
            time_step: 0.1,
            end_time: 1.0,
            tau_plus: 1.0,
            tau_minus: 1.0,
            magic: 0.25,
            collision: fieldcraft_model::Collision::Trt,
            shear_dependent_tau: None,
            velocity: 1.0,
            lattice_velocity: 0.1,
            mach: 0.1,
            cell_updates: 0,
            backend: "cpu".into(),
            tau_thermal: None,
            eddy_viscosity_ratio: None,
            frozen: None,
            free_surface: None,
            wall_links: None,
        };
        FluidResult {
            baffles: Box::default(),
            port_properties: None,
            step: "Flow".into(),
            grid,
            solid,
            open_faces: [false; 6],
            frames: vec![at_rest, last],
            history_times: Vec::new(),
            forces: Vec::new(),
            heat: Vec::new(),
            zones: Vec::new(),
            solids: Vec::new(),
            stats,
            warnings: Vec::new(),
            steady: None,
            temperature_reference: 0.0,
            surface: None,
        }
    }

    /// A 40 × 30 × 10 mm plate (the geometry sample) in a tank 20 mm larger on every side, of
    /// 5 mm cells, a liquid flowing along x past it: solved, so its result is shown.
    pub(crate) fn plate_in_a_tank() -> crate::Session {
        use fieldcraft_geometry::sample::Plate;
        let (_dir, path) = crate::tests::sample_design_file(&Plate::default());
        let mut s = crate::Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Tank", "material": "Water", "min": [-20, -20, -20], "max": [60, 50, 30], "spacing": 5, "obstacles": ["Body1"],
                "faces": {"x_min": {"type": "velocity", "velocity": [10, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}}}},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Tank", "steps": 60, "frames": 2}}},
        ]);
        s.run_script(&script).unwrap();
        s.execute("solve.fluid", &json!({})).unwrap();
        s
    }

    /// The plate's tank with its y_min face a symmetry plane, through commands: the first slice (along
    /// y, the flow being along x) lies on that face's first cell layer, and "auto" puts it back there.
    #[test]
    fn the_plate_slice_lies_on_the_symmetry_plane_through_commands() {
        use fieldcraft_geometry::sample::Plate;
        let (_dir, path) = crate::tests::sample_design_file(&Plate::default());
        let mut s = crate::Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Tank", "material": "Water", "min": [-20, -20, -20], "max": [60, 50, 30], "spacing": 5, "obstacles": ["Body1"],
                "faces": {"x_min": {"type": "velocity", "velocity": [10, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}, "y_min": {"type": "symmetry"}}}},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Tank", "steps": 60, "frames": 2}}},
        ]);
        s.run_script(&script).unwrap();
        s.execute("solve.fluid", &json!({})).unwrap();
        // The first cell layer's centre: −20 mm + half a 5 mm cell (the reply is in display mm).
        for p in [json!({"axis": "y"}), json!({"axis": "y", "position": "auto"})] {
            let r = s.execute("results.slice", &p).unwrap();
            let at = r["slice"]["position"].as_f64().unwrap();
            assert!((at + 17.5).abs() < 1e-9, "{r}");
        }
    }

    /// A water tank with a velocity inlet on x_min and a pressure outlet on x_max, and a fluid step in it.
    fn tank_session() -> crate::Session {
        let mut s = crate::Session::default();
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-9}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Tank", "material": "Water", "min": [0, 0, 0], "max": [10, 4, 4], "spacing": 1,
                "faces": {"x_min": {"type": "velocity", "velocity": [0.01, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}}}},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Tank", "steps": 10, "frames": 2}}},
        ]);
        s.run_script(&script).unwrap();
        s
    }

    #[test]
    fn absorbing_layer_command_sets_and_removes() {
        let mut s = tank_session();
        let set = json!({"domain": "Tank", "face": "x_max", "width": 2, "reflection": 0.01, "reference_velocity": [0.01, 0, 0]});
        assert_eq!(s.execute("model.fluid_domain.absorbing_layer", &set).unwrap(), json!({"domain": "Tank", "face": "x_max"}));
        let layers = &s.model.fluid_domain("Tank").unwrap().layers;
        assert_eq!(layers.len(), 1);
        // the command's lengths and velocities are in the display system (mm, mm/s); the model stores SI
        assert_eq!(layers[0].face, BoxFace::XMax);
        assert!((layers[0].width - 0.002).abs() < 1e-12 && layers[0].reflection == 0.01, "{:?}", layers[0]);
        let v = layers[0].reference_velocity.unwrap_or([f64::NAN; 3]);
        assert!((v[0] - 1e-5).abs() < 1e-15 && v[1] == 0.0 && v[2] == 0.0, "{v:?}");
        // a wall face takes no layer, and a bad reflection is refused
        assert!(
            s.execute("model.fluid_domain.absorbing_layer", &json!({"domain": "Tank", "face": "y_min", "width": 1, "reflection": 0.01})).is_err()
        );
        assert!(
            s.execute(
                "model.fluid_domain.absorbing_layer",
                &json!({"domain": "Tank", "face": "x_max", "width": 2, "reflection": 1, "reference_velocity": [0.01, 0, 0]})
            )
            .is_err()
        );
        assert_eq!(s.model.fluid_domain("Tank").unwrap().layers.len(), 1);
        s.execute("model.fluid_domain.absorbing_layer", &json!({"domain": "Tank", "face": "x_max", "remove": true})).unwrap();
        assert!(s.model.fluid_domain("Tank").unwrap().layers.is_empty());
    }

    #[test]
    fn a_fluid_solve_with_an_absorbing_layer_is_refused_not_supported_yet() {
        let mut s = tank_session();
        s.execute(
            "model.fluid_domain.absorbing_layer",
            &json!({"domain": "Tank", "face": "x_max", "width": 2, "reflection": 0.01, "reference_velocity": [0.01, 0, 0]}),
        )
        .unwrap();
        let e = s.execute("solve.fluid", &json!({})).unwrap_err().to_string();
        assert!(e.contains("not supported yet") && e.contains("absorbing layers"), "{e}");
    }

    #[test]
    fn a_domain_edit_through_its_form_keeps_the_absorbing_layers() {
        let mut s = tank_session();
        s.execute(
            "model.fluid_domain.absorbing_layer",
            &json!({"domain": "Tank", "face": "x_max", "width": 2, "reflection": 0.01, "reference_velocity": [0.01, 0, 0]}),
        )
        .unwrap();
        let before = s.model.fluid_domain("Tank").unwrap().layers.clone();
        assert_eq!(before.len(), 1);
        // The domain form submits the whole domain, its layers included, as its layers row shows them.
        s.execute(
            "model.fluid_domain.edit",
            &json!({"name": "Tank", "material": "Water", "min": [0, 0, 0], "max": [10, 4, 4], "spacing": 1,
                "faces": {"x_min": {"type": "velocity", "velocity": [0.01, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}},
                "layers": [{"face": "x_max", "width": 2, "reflection": 0.01, "reference_velocity": [0.01, 0, 0]}]}),
        )
        .unwrap();
        assert_eq!(s.model.fluid_domain("Tank").unwrap().layers, before);
    }

    #[test]
    fn actuator_disk_command_sets_solves_and_removes() {
        let mut s = tank_session();
        let set = json!({
            "domain": "Tank",
            "name": "Prop",
            "center": [5, 2, 2],
            "axis": [1, 0, 0],
            "radius": 1.5,
            "hub_radius": 0.2,
            "thickness": 2,
            "thrust": 1e-8,
            "torque": 1e-9,
        });
        assert_eq!(s.execute("model.fluid_domain.actuator_disk", &set).unwrap(), json!({"domain": "Tank", "name": "Prop"}));
        let disks = &s.model.fluid_domain("Tank").unwrap().actuator_disks;
        assert_eq!(disks.len(), 1);
        // Display system defaults to mm-t-s-N-MPa: lengths mm -> m, force N -> N, moment N·mm -> N·m.
        assert!((disks[0].radius - 1.5e-3).abs() < 1e-12, "{:?}", disks[0]);
        assert!((disks[0].hub_radius - 0.2e-3).abs() < 1e-12, "{:?}", disks[0]);
        assert!((disks[0].thickness - 2e-3).abs() < 1e-12, "{:?}", disks[0]);
        assert!((disks[0].thrust - 1e-8).abs() < 1e-20, "{:?}", disks[0]);
        assert!((disks[0].torque - 1e-12).abs() < 1e-24, "{:?}", disks[0]);

        // Solve reports the actuator disk in `zones` with `kind: "actuator_disk"`.
        let r = s.execute("solve.fluid", &json!({"step": "Flow"})).unwrap();
        let zones = r["zones"].as_array().unwrap();
        assert_eq!(zones.len(), 1);
        assert_eq!(zones[0]["name"], "Prop");
        assert_eq!(zones[0]["kind"], "actuator_disk");
        assert!(zones[0]["pressure_rise"]["final"].as_f64().is_some_and(|v| v > 0.0), "{zones:?}");

        // Replace by name, then remove.
        let mut updated = set.clone();
        updated["thrust"] = json!(2e-8);
        s.execute("model.fluid_domain.actuator_disk", &updated).unwrap();
        assert_eq!(s.model.fluid_domain("Tank").unwrap().actuator_disks.len(), 1);
        assert!((s.model.fluid_domain("Tank").unwrap().actuator_disks[0].thrust - 2e-8).abs() < 1e-20);

        s.execute("model.fluid_domain.actuator_disk", &json!({"domain": "Tank", "name": "Prop", "remove": true})).unwrap();
        assert!(s.model.fluid_domain("Tank").unwrap().actuator_disks.is_empty());
    }

    #[test]
    fn hostile_actuator_disk_params_never_panic() {
        let mut s = tank_session();
        let before = s.model.clone();
        for bad in [
            json!({}),
            json!({"domain": "Missing", "name": "R", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": 1, "thickness": 1, "thrust": 1}),
            json!({"domain": "Tank", "name": "  ", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": 1, "thickness": 1, "thrust": 1}),
            json!({"domain": "Tank", "name": "R", "center": [5, 2, 2], "axis": [0, 0, 0], "radius": 1, "thickness": 1, "thrust": 1}),
            json!({"domain": "Tank", "name": "R", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": 0, "thickness": 1, "thrust": 1}),
            json!({"domain": "Tank", "name": "R", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": -2, "thickness": 1, "thrust": 1}),
            json!({"domain": "Tank", "name": "R", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": 1, "hub_radius": 1, "thickness": 1, "thrust": 1}),
            json!({"domain": "Tank", "name": "R", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": 1, "hub_radius": -0.5, "thickness": 1, "thrust": 1}),
            json!({"domain": "Tank", "name": "R", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": 1, "thickness": 0, "thrust": 1}),
            json!({"domain": "Tank", "name": "R", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": 1, "thickness": 1, "thrust": "nan"}),
            json!({"domain": "Tank", "name": "R", "center": [5, 2, 2], "axis": [1, 0, 0], "radius": 1, "thickness": 1, "thrust": 1, "torque": "inf"}),
        ] {
            assert!(s.execute("model.fluid_domain.actuator_disk", &bad).is_err(), "{bad}");
            assert_eq!(s.model, before, "{bad}");
        }
    }

    /// Water in a box freezes on a face held at −10 °C, through commands: the phase change is
    /// typed in the display system (mm-t-s: mJ/t and °C) and stored in SI, the solve reports the
    /// share that froze, and a material without a specific heat, a liquidus below the solidus or a
    /// missing material are refused with the model unchanged.
    #[test]
    fn water_freezes_on_a_cold_face() {
        let mut s = crate::Session::default();
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-9},
                "thermal": {"conductivity": 0.6, "specific_heat": 4.2e9}}},
            {"command": "model.material.phase_change", "params": {"name": "Water", "phase_change": {"latent_heat": 3.34e11, "solidus": 0, "liquidus": 0}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Box", "material": "Water", "min": [0, 0, 0], "max": [10, 10, 10], "spacing": 2,
                "thermal": {"initial_temperature": 5, "faces": {"y_min": {"type": "temperature", "value": -10}}}}},
            {"command": "model.step.create", "params": {"name": "Cool", "procedure": {"type": "fluid", "domain": "Box", "steps": 200, "frames": 2}}},
        ]);
        s.run_script(&script).unwrap();
        let p = s.model.material("Water").and_then(|m| m.phase_change).unwrap();
        assert!((p.latent_heat - 3.34e5).abs() < 1e-6 && (p.solidus - 273.15).abs() < 1e-9 && p.liquidus == p.solidus, "{p:?}");
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        let frozen = r["frozen"].as_f64().unwrap();
        // a regression pin (measured 0.221611325): the front's accuracy is the lattice's tests'
        // and the oracle's (stefan-two-phase, frozen-channel-poiseuille)
        assert!((frozen / 0.221_611_325 - 1.0).abs() < 1e-6, "{r}");
        assert!(r["temperature"]["min"].as_f64().unwrap() < 0.0, "{r}");
        let before = s.model.clone();
        for bad in [
            json!({"name": "Water", "phase_change": {"latent_heat": 3.34e11, "solidus": 0, "liquidus": -1}}),
            json!({"name": "Water", "phase_change": {"latent_heat": -1, "solidus": 0, "liquidus": 0}}),
            json!({"name": "Water", "phase_change": {"latent_heat": 1, "solidus": 0}}),
            json!({"name": "Water"}),
            json!({"name": "Ice", "phase_change": null}),
        ] {
            assert!(s.execute("model.material.phase_change", &bad).is_err(), "{bad}");
        }
        let e = s.execute(
            "model.material.edit",
            &json!({"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-9},
            "thermal": {"conductivity": 0.6}, "phase_change": {"latent_heat": 3.34e11, "solidus": 0, "liquidus": 0}}),
        );
        assert!(e.unwrap_err().to_string().contains("specific heat"));
        assert_eq!(s.model, before);
        s.execute("model.material.phase_change", &json!({"name": "Water", "phase_change": null})).unwrap();
        assert!(s.execute("solve.fluid", &json!({})).unwrap()["frozen"].is_null());
    }

    /// The plate conducts heat and generates power in the tank's flow, through commands: the solve
    /// reports its temperatures, power and the heat its faces give the water; its faces take no
    /// thermal condition, its material must conduct, and a build without a GPU backend refuses
    /// `backend: "gpu"`.
    #[test]
    fn a_conducting_plate_reports_its_temperatures_and_heat() {
        let mut s = plate_in_a_tank();
        let face = s.design.as_ref().unwrap().bodies[0].faces()[0].name.clone();
        let script = json!([
            {"command": "model.material.edit", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}, "thermal": {"conductivity": 400, "specific_heat": 4e9}}},
            {"command": "model.material.create", "params": {"name": "Alu", "density": 2.7e-9, "thermal": {"conductivity": 237, "specific_heat": 9e8}}},
            {"command": "model.material.create", "params": {"name": "Steel", "density": 7.8e-9}},
        ]);
        s.run_script(&script).unwrap();
        let domain = |solids: Value| {
            json!({"name": "Tank", "material": "Water", "min": [-20, -20, -20], "max": [60, 50, 30], "spacing": 5, "obstacles": ["Body1"],
                "faces": {"x_min": {"type": "velocity", "velocity": [10, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}},
                "thermal": {"initial_temperature": 20, "solids": solids}})
        };
        s.execute("model.fluid_domain.edit", &domain(json!([{"body": "Body1", "material": "Alu", "power": 2e5}]))).unwrap();
        // typed in the display system (mm-t-s: mW), stored in SI (W); the reply converts back
        let stored = s.model.fluid_domain("Tank").and_then(|d| d.solids().next()).map(|c| c.power);
        assert!(stored.is_some_and(|p| (p - 200.0).abs() < 1e-9), "{stored:?}");
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        let solid = &r["solids"][0];
        assert_eq!(solid["body"], "Body1", "{r}");
        assert!(solid["cells"].as_u64().unwrap() > 0, "{solid}");
        assert!((solid["power"].as_f64().unwrap() - 2e5).abs() < 1e-6 * 2e5, "{solid}");
        let (t, given) = (&solid["temperature"], solid["heat_to_fluid"]["final"].as_f64().unwrap());
        let [lo, mean, hi] = ["min", "mean", "max"].map(|k| t[k].as_f64().unwrap());
        assert!(20.0 <= lo && lo <= mean && mean <= hi && hi > 20.0, "{solid}");
        assert!(given > 0.0, "the heated plate warms the water: {solid}");
        // no limit: a peak (this transient run's highest over its frames), no verdict
        let peak = solid["peak"].as_f64().unwrap();
        assert!(hi <= peak && solid["limit"].is_null() && solid["ok"].is_null() && r["components_ok"].is_null(), "{solid}");
        // A limit typed in the display system (°C), stored in kelvin, replied in °C; passing and
        // failing either side of the peak, the margin a temperature difference.
        for (limit, ok) in [(peak + 1.0, true), (peak - 1.0, false)] {
            s.execute("model.fluid_domain.edit", &domain(json!([{"body": "Body1", "material": "Alu", "power": 2e5, "limit": limit}]))).unwrap();
            let stored = s.model.fluid_domain("Tank").and_then(|d| d.solids().next()).and_then(|c| c.limit).unwrap();
            assert!((stored - (limit + 273.15)).abs() < 1e-9, "{stored}");
            let r = s.execute("solve.fluid", &json!({})).unwrap();
            let solid = &r["solids"][0];
            assert!((solid["limit"].as_f64().unwrap() - limit).abs() < 1e-9, "{solid}");
            assert!((solid["margin"].as_f64().unwrap() - (limit - solid["peak"].as_f64().unwrap())).abs() < 1e-9, "{solid}");
            assert_eq!((&solid["ok"], &r["components_ok"]), (&json!(ok), &json!(ok)), "{r}");
            assert_eq!((r["units"]["temperature"].as_str(), r["units"]["temperature_difference"].as_str()), (Some("°C"), Some("K")), "{r}");
        }
        // saved and read back: still kelvin (the file is SI)
        let back = fieldcraft_io::read(&s.file_bytes(None).unwrap()).unwrap();
        let kept = back.model.fluid_domain("Tank").and_then(|d| d.solids().next()).and_then(|c| c.limit).unwrap();
        assert!((kept - (peak - 1.0 + 273.15)).abs() < 1e-9, "{kept}");
        // the focused command sets and clears it; a body that is not a conducting solid has none
        s.execute("model.fluid_domain.limit", &json!({"domain": "Tank", "body": "Body1", "limit": "90 °C"})).unwrap();
        assert_eq!(s.model.fluid_domain("Tank").and_then(|d| d.solids().next()).and_then(|c| c.limit), Some(363.15));
        s.execute("model.fluid_domain.limit", &json!({"domain": "Tank", "body": "Body1"})).unwrap();
        assert_eq!(s.model.fluid_domain("Tank").and_then(|d| d.solids().next()).and_then(|c| c.limit), None);
        let e = s.execute("model.fluid_domain.limit", &json!({"domain": "Tank", "body": "Body2", "limit": 90})).unwrap_err().to_string();
        assert!(e.contains("`Body2` is not a conducting solid"), "{e}");
        assert!(s.execute("model.fluid_domain.limit", &json!({"domain": "Tank", "body": "Body1", "limit": "-300 °C"})).is_err());
        // radiation to the room (#839): the ambient typed in °C, stored in kelvin; the solve
        // reports what the plate radiates, power that does not reach the water
        let glow = json!([{"body": "Body1", "material": "Alu", "power": 2e5, "radiation": {"emissivity": 0.9, "ambient": 20}}]);
        s.execute("model.fluid_domain.edit", &domain(glow)).unwrap();
        let rad = s.model.fluid_domain("Tank").and_then(|d| d.solids().next()).and_then(|c| c.radiation).unwrap();
        assert!((rad.ambient - 293.15).abs() < 1e-9 && rad.emissivity == 0.9, "{rad:?}");
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        let radiated = r["solids"][0]["radiated"]["final"].as_f64().unwrap();
        assert!(radiated > 0.0 && radiated < 2e5, "the warm plate radiates part of its power: {}", r["solids"][0]);
        for bad in [
            json!({"emissivity": 0, "ambient": 20}),
            json!({"emissivity": 1.2, "ambient": 20}),
            json!({"emissivity": 0.5, "ambient": -300}),
            json!({"emissivity": 0.5}),
        ] {
            let d = domain(json!([{"body": "Body1", "material": "Alu", "radiation": bad}]));
            assert!(s.execute("model.fluid_domain.edit", &d).is_err(), "{bad}");
        }
        // a thermal condition on a conducting face, a material that does not conduct, the GPU
        assert!(
            s.execute(
                "model.fluid_domain.thermal_boundary",
                &json!({"domain": "Tank", "at": {"body": "Body1", "face": face}, "condition": {"type": "temperature", "value": 80}}),
            )
            .is_err()
        );
        assert!(s.execute("model.fluid_domain.edit", &domain(json!([{"body": "Body1", "material": "Steel"}]))).is_err());
        assert!(s.execute("model.fluid_domain.edit", &domain(json!([{"body": "Nope", "material": "Alu"}]))).is_err());
        assert!(s.execute("model.fluid_domain.edit", &domain(json!([{"body": "Body1", "material": "Alu", "power": "nan"}]))).is_err());
        // (this build registers no GPU backend; lbm-gpu's tests run the solids on the device)
        let e = s.execute("solve.fluid", &json!({"backend": "gpu"})).unwrap_err().to_string();
        assert!(e.contains("GPU") && e.contains("cpu"), "{e}");
        // a thermal contact's resistance, or its layer, typed in the display system (mm-t-s:
        // mm²·K/mW, mm, mW/(mm·K)) or with its unit, stored in SI: 1e-5 K·m²/W each time
        let two = |contact: Value| {
            let mut d = domain(json!([{"body": "Body1", "material": "Alu"}, {"body": "Lid", "material": "Alu"}]));
            d["obstacles"] = json!(["Body1", "Lid"]);
            d["thermal"]["contacts"] = json!([contact]);
            d
        };
        for contact in [
            json!({"bodies": ["Body1", "Lid"], "resistance": 0.01}),
            json!({"bodies": ["Body1", "Lid"], "resistance": "10 mm²·K/W"}),
            json!({"bodies": ["Lid", "Body1"], "thickness": 0.05, "conductivity": 5}),
        ] {
            s.execute("model.fluid_domain.edit", &two(contact.clone())).unwrap();
            let r = s.model.fluid_domain("Tank").and_then(|d| d.thermal.as_ref()).and_then(|t| t.contacts.first()).map(|c| c.resistance());
            assert!(r.is_some_and(|r| (r / 1e-5 - 1.0).abs() < 1e-12), "{contact}: {r:?}");
        }
        let e = s.execute("model.fluid_domain.edit", &two(json!({"bodies": ["Body1", "Lid"], "resistance": 0}))).unwrap_err().to_string();
        assert!(e.contains("thermal contact `Body1–Lid`") && e.contains("positive"), "{e}");
    }

    /// The refinement command sets, replaces and removes a level's box; the whole-domain edit keeps the boxes
    /// it is given. Lengths are in the default display units; the box is read back on its parent lattice.
    #[test]
    fn refine_command_sets_replaces_and_removes_a_level() {
        let mut s = crate::Session::default();
        s.run_script(&json!([
            {"command": "model.material.create", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Tank", "material": "Water", "min": [0, 0, 0], "max": [10, 2, 1], "spacing": 0.5,
                "faces": {"x_min": {"type": "velocity", "velocity": [1, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0},
                    "z_min": {"type": "periodic"}, "z_max": {"type": "periodic"}}}},
        ]))
        .unwrap();
        let refine = |s: &mut crate::Session, level: u32, min: [f64; 3], max: [f64; 3]| {
            s.execute("model.fluid_domain.refine", &json!({"domain": "Tank", "level": level, "min": min, "max": max}))
        };
        refine(&mut s, 1, [2.0, 0.0, 0.0], [5.0, 1.0, 1.0]).unwrap();
        let boxes = s.model.fluid_domain("Tank").unwrap().refinement_boxes().unwrap();
        assert_eq!(boxes.len(), 1);
        assert_eq!((boxes[0].lo, boxes[0].hi), ([4, 0, 0], [10, 2, 2]));
        // a second box replaces nothing; the same level again replaces its box
        refine(&mut s, 2, [2.5, 0.0, 0.0], [2.75, 0.25, 0.5]).unwrap();
        refine(&mut s, 2, [2.5, 0.0, 0.0], [2.75, 0.25, 0.25]).unwrap();
        assert_eq!(s.model.fluid_domain("Tank").unwrap().refinement.len(), 2);
        // level 1 cannot go while level 2 sits inside it
        assert!(s.execute("model.fluid_domain.refine", &json!({"domain": "Tank", "level": 1, "remove": true})).is_err());
        s.execute("model.fluid_domain.refine", &json!({"domain": "Tank", "level": 2, "remove": true})).unwrap();
        s.execute("model.fluid_domain.refine", &json!({"domain": "Tank", "level": 1, "remove": true})).unwrap();
        assert!(s.model.fluid_domain("Tank").unwrap().refinement.is_empty());
        // the whole-domain edit keeps a refinement given in its JSON
        s.execute(
            "model.fluid_domain.edit",
            &json!({"name": "Tank", "material": "Water", "min": [0, 0, 0], "max": [10, 2, 1], "spacing": 0.5,
                "faces": {"x_min": {"type": "velocity", "velocity": [1, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0},
                    "z_min": {"type": "periodic"}, "z_max": {"type": "periodic"}},
                "refinement": [{"level": 1, "min": [2, 0, 0], "max": [5, 1, 1]}]}),
        )
        .unwrap();
        assert_eq!(s.model.fluid_domain("Tank").unwrap().refinement.len(), 1);
        // a level beyond the cap is refused by the form's bounds, and a box off the lattice by the model
        assert!(refine(&mut s, 9, [2.0, 0.0, 0.0], [5.0, 1.0, 1.0]).is_err());
        assert!(refine(&mut s, 1, [2.25, 0.0, 0.0], [5.0, 1.0, 1.0]).is_err());
    }

    /// The plate (z 0..10 mm) conducting and generating 200 W in the tank, solved whole and as its
    /// lower half with a symmetry plane at z = 5 mm through the plate, both given the plate's
    /// whole power through commands: the half reports half the power generated with
    /// `power_share` ½, and its `whole_model` gives the power entered back and the whole tank's
    /// heat to the water. An obstacle the plane cuts off its middle is warned about.
    #[test]
    fn a_half_tank_gives_back_the_power_entered() {
        let mut s = plate_in_a_tank();
        let script = json!([
            {"command": "model.material.edit", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}, "thermal": {"conductivity": 400, "specific_heat": 4e9}}},
            {"command": "model.material.create", "params": {"name": "Alu", "density": 2.7e-9, "thermal": {"conductivity": 237, "specific_heat": 9e8}}},
        ]);
        s.run_script(&script).unwrap();
        let domain = |top: f64, faces: Value| {
            json!({"name": "Tank", "material": "Water", "min": [-20, -20, -20], "max": [60, 50, top], "spacing": 5, "obstacles": ["Body1"], "faces": faces,
                "thermal": {"initial_temperature": 20, "solids": [{"body": "Body1", "material": "Alu", "power": 2e5}]}})
        };
        let ends = json!({"x_min": {"type": "velocity", "velocity": [10, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}});
        s.execute("model.fluid_domain.edit", &domain(30.0, ends.clone())).unwrap();
        let whole = s.execute("solve.fluid", &json!({})).unwrap();
        let mut half_faces = ends.clone();
        half_faces["z_max"] = json!({"type": "symmetry"});
        s.execute("model.fluid_domain.edit", &domain(5.0, half_faces)).unwrap();
        let half = s.execute("solve.fluid", &json!({})).unwrap();
        let (w, h, wm) = (&whole["solids"][0], &half["solids"][0], &half["whole_model"]["solids"][0]);
        let num = |v: &Value| v.as_f64().unwrap();
        assert!(w["power_share"].is_null() && (num(&w["power"]) - 2e5).abs() < 1e-6 * 2e5, "{w}");
        assert_eq!(h["power_share"], 0.5, "{h}");
        assert!((num(&h["power"]) - 1e5).abs() < 1e-6 * 1e5, "half of the plate's power is in the half: {h}");
        assert!((num(&wm["power"]) - 2e5).abs() < 1e-6 * 2e5, "the whole model's is the power entered: {wm}");
        let (given, back) = (num(&w["heat_to_fluid"]["final"]), num(&wm["heat_to_fluid"]["final"]));
        assert!(given > 0.0 && (back - given).abs() < 1e-9 * given, "{given} {back}");
        assert!(!half["warnings"].to_string().contains("symmetry plane"), "{}", half["warnings"]);

        // The plane at y = 10 mm cuts the plate (y 0..30 mm) off its middle.
        let mut off = ends;
        off["y_max"] = json!({"type": "symmetry"});
        s.execute("model.fluid_domain.edit", &json!({"name": "Tank", "material": "Water", "min": [-20, -20, -20], "max": [60, 10, 30], "spacing": 5, "obstacles": ["Body1"], "faces": off})).unwrap();
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        assert!(r["warnings"].to_string().contains("symmetry plane y_max: it cuts obstacle `Body1` off its middle"), "{}", r["warnings"]);
    }

    /// Two fluids with a shared wall through commands: the conductance is typed with its unit and stored in SI, both steps are
    /// solved together and keep a result each, `solve.run` solves the pair once, a saved model opens again, editing one step
    /// makes the other's result stale, and `solve.fluid` refuses one side alone.
    #[test]
    fn two_domains_with_a_shared_wall_are_solved_together() {
        let mut s = crate::Session::default();
        let domain = |name: &str, material: &str, y: [i32; 2], held: Value| {
            json!({"command": "model.fluid_domain.create", "params": {"name": name, "material": material, "min": [0, y[0], 0], "max": [2, y[1], 2], "spacing": 1,
                "faces": {"x_min": {"type": "periodic"}, "x_max": {"type": "periodic"}, "z_min": {"type": "periodic"}, "z_max": {"type": "periodic"}},
                "thermal": {"initial_temperature": 50, "faces": held}}})
        };
        let material = |name: &str, density: f64, heat: Value| json!({"command": "model.material.create", "params": {"name": name, "density": density, "fluid": {"type": "newtonian", "viscosity": density}, "thermal": heat}});
        let step = |name: &str, steps: u32| json!({"name": name, "procedure": {"type": "fluid", "domain": name, "steps": steps, "time_step": 0.2, "frames": 2}});
        let script = json!([
            material("Water", 1e-9, json!({"conductivity": 0.6, "specific_heat": 4.2e9})),
            material("Oil", 0.8e-9, json!({"conductivity": 0.3, "specific_heat": 2e9})),
            // (the listing domain comes first in the saved file, before the one it names)
            domain("Hot", "Water", [8, 16], json!({"y_max": {"type": "temperature", "value": 80}})),
            domain("Cold", "Oil", [0, 8], json!({"y_min": {"type": "temperature", "value": 20}})),
            {"command": "model.step.create", "params": step("Hot", 200)},
            {"command": "model.step.create", "params": step("Cold", 200)},
        ]);
        s.run_script(&script).unwrap();
        assert!(s.execute("solve.fluid.coupled", &json!({})).unwrap_err().to_string().contains("shares a wall"));
        let wall = json!({"domain": "Cold", "face": "y_max", "with": "Hot", "conductance": "500 W/(m²·K)"});
        s.execute("model.fluid_domain.shared_wall", &wall).unwrap();
        let stored = s.model.fluid_domain("Cold").and_then(|d| d.thermal.as_ref()).and_then(|t| t.shared.first()).cloned().unwrap();
        assert!((stored.conductance - 500.0).abs() < 1e-9 && stored.with == "Hot", "{stored:?}");
        for step in ["Hot", "Cold"] {
            let e = s.execute("solve.fluid", &json!({"step": step})).unwrap_err().to_string();
            assert!(e.contains("solve.fluid.coupled"), "{e}");
        }
        assert!(s.execute("model.fluid_domain.delete", &json!({"name": "Hot"})).unwrap_err().to_string().contains("Cold"));

        // Each flow's frames fit in the cap, the two together do not: the estimate says so, as the solve would.
        let mut estimate = |p: Value| s.execute("solve.fluid.coupled", &p).unwrap();
        let free = estimate(json!({"estimate": true}));
        let frames = |k: usize| free["memory"][k]["frame_bytes"].as_u64().unwrap();
        assert_eq!(free["together"]["frame_bytes"].as_u64(), Some(frames(0) + frames(1)));
        assert!(free["together"]["problem"].is_null(), "{free}");
        let tight = estimate(json!({"estimate": true, "max_frame_bytes": frames(0).max(frames(1))}));
        assert!(tight["memory"][0]["problem"].is_null() && tight["memory"][1]["problem"].is_null(), "{tight}");
        assert!(tight["together"]["problem"].as_str().is_some_and(|p| p.contains("together")), "{tight}");

        let r = s.execute("solve.run", &json!({})).unwrap();
        let steps = r["steps"].as_array().unwrap();
        assert_eq!(steps.len(), 1, "the pair is solved once: {r}");
        let one = &steps[0]["summary"];
        assert_eq!(one["steps"], json!(["Cold", "Hot"]));
        let power = one["wall"]["power"].as_f64().unwrap();
        let [cold, hot] = [0, 1].map(|i| one["wall"]["temperature"][i].as_f64().unwrap());
        assert!(20.0 < cold && cold < hot && hot < 80.0 && power < 0.0, "{one}");
        // 500 W/(m²·K) is 0.5 mW/(mm²·K), over 2 mm × 2 mm
        assert!((power / (0.5 * 4.0 * (cold - hot)) - 1.0).abs() < 1e-9, "{one}");
        for (flow, face, sign) in [(0, "y_max", 1.0), (1, "y_min", -1.0)] {
            let heat = one["flows"][flow]["heat"].as_array().unwrap().iter().find(|h| h["name"] == face).unwrap();
            assert!((heat["final"].as_f64().unwrap() / (sign * power) - 1.0).abs() < 1e-9, "{heat}");
        }
        let direct = s.execute("solve.fluid.coupled", &json!({"step": "Hot"})).unwrap();
        assert_eq!(direct["wall"], one["wall"]);

        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("exchanger.fieldcraft");
        s.execute("file.save", &json!({"path": path})).unwrap();
        let mut again = crate::Session::default();
        again.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(again.model.fluid_domain("Cold"), s.model.fluid_domain("Cold"));
        let measure = json!({"step": "Hot"});
        assert_eq!(again.execute("results.fluid.measure", &measure).unwrap(), s.execute("results.fluid.measure", &measure).unwrap());
        // The cold side solved with another step: the hot side's result was of the flow that replaced.
        let later = json!({"name": "Later", "procedure": {"type": "fluid", "domain": "Hot", "steps": 200, "time_step": 0.2, "frames": 2}});
        s.execute("model.step.create", &later).unwrap();
        assert!(s.execute("results.fluid.measure", &measure).is_ok());
        s.execute("solve.fluid.coupled", &json!({"step": "Later", "with": "Cold"})).unwrap();
        assert!(s.execute("results.fluid.measure", &measure).unwrap_err().to_string().contains("stale"));
        s.execute("model.step.delete", &json!({"name": "Later"})).unwrap();
        s.execute("solve.fluid.coupled", &json!({})).unwrap();
        assert!(s.execute("results.fluid.measure", &measure).is_ok());
        s.execute("model.step.edit", &step("Cold", 100)).unwrap();
        assert!(s.execute("results.fluid.measure", &measure).unwrap_err().to_string().contains("stale"));
        assert!(s.execute("solve.fluid.coupled", &json!({})).unwrap_err().to_string().contains("same end time"));

        s.execute("model.rename", &json!({"kind": "fluid_domain", "from": "Hot", "to": "Coolant"})).unwrap();
        assert_eq!(s.model.fluid_domain("Cold").and_then(|d| d.thermal.as_ref()).and_then(|t| t.shared.first()).unwrap().with, "Coolant");
        for bad in [
            json!({"domain": "Cold", "face": "y_max", "with": "Cold", "conductance": 1}),
            json!({"domain": "Cold", "face": "y_max", "with": "None", "conductance": 1}),
            json!({"domain": "Cold", "face": "y_min", "with": "Coolant", "conductance": 1}),
            json!({"domain": "Cold", "face": "y_max", "with": "Coolant", "conductance": 0}),
            json!({"domain": "Cold", "face": "y_max", "with": "Coolant"}),
            json!({"domain": "Cold", "face": "z_max"}),
        ] {
            let before = s.model.clone();
            assert!(s.execute("model.fluid_domain.shared_wall", &bad).is_err(), "{bad}");
            assert_eq!(s.model, before);
        }
        // A second step on one side would solve the other side's again, over the first pair's result: nothing is solved.
        let second = json!({"name": "Later", "procedure": {"type": "fluid", "domain": "Coolant", "steps": 200, "time_step": 0.2, "frames": 2}});
        s.execute("model.step.create", &second).unwrap();
        let e = s.execute("solve.run", &json!({})).unwrap_err().to_string();
        assert!(e.contains("several steps") && e.contains("`Later`"), "{e}");
        s.execute("model.fluid_domain.shared_wall", &json!({"domain": "Cold", "face": "y_max"})).unwrap();
        assert!(s.model.shared_fluid_walls("Cold").is_empty());
    }

    /// A thin wall through commands: its position and conductance are typed in the display system
    /// (mm-t-s) or with their unit and stored in SI, the solve reports each side's temperature and
    /// heat flux in the display units (the side-to-side difference is the flux over the
    /// conductance), and hostile sheets are refused with the model unchanged.
    #[test]
    fn a_thin_wall_reports_both_sides() {
        let mut s = crate::Session::default();
        let domain = |baffles: Value| {
            json!({"name": "Box", "material": "Water", "min": [0, 0, 0], "max": [1, 10, 1], "spacing": 1,
                "faces": {"x_min": {"type": "periodic"}, "x_max": {"type": "periodic"}, "z_min": {"type": "periodic"}, "z_max": {"type": "periodic"}},
                "baffles": baffles,
                "thermal": {"initial_temperature": 50, "faces": {"y_min": {"type": "temperature", "value": 80}, "y_max": {"type": "temperature", "value": 20}}}})
        };
        let script = json!([
            {"command": "model.material.create", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-9},
                "thermal": {"conductivity": 0.6, "specific_heat": 4.2e9}}},
            {"command": "model.fluid_domain.create", "params": domain(json!([{"name": "Sheet", "axis": "y", "position": 5, "conductance": "500 W/(m²·K)"}]))},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Box", "steps": 200, "frames": 2}}},
        ]);
        s.run_script(&script).unwrap();
        let stored = s.model.fluid_domain("Box").and_then(|d| d.baffles.first()).cloned().unwrap();
        assert!((stored.position - 0.005).abs() < 1e-15 && (stored.conductance - 500.0).abs() < 1e-9, "{stored:?}");
        let r = s.execute("solve.fluid", &json!({})).unwrap();
        let b = &r["baffles"][0];
        assert_eq!(b["name"], "Sheet", "{r}");
        assert!((b["area"].as_f64().unwrap() - 1.0).abs() < 1e-12, "{b}");
        let [low, high] = [0, 1].map(|i| b["temperature"][i].as_f64().unwrap());
        let [into_low, into_high] = [0, 1].map(|i| b["heat_flux"][i].as_f64().unwrap());
        assert!(20.0 < high && high < low && low < 80.0, "{b}");
        // 500 W/(m²·K) is 0.5 mW/(mm²·K)
        assert!(into_low > 0.0 && into_low == -into_high && (into_low / (0.5 * (low - high)) - 1.0).abs() < 1e-9, "{b}");
        assert!(r["heat"].as_array().unwrap().iter().any(|h| h["name"] == "baffle/Sheet/low"), "{r}");
        let e = s.execute("solve.fluid", &json!({"backend": "gpu"})).unwrap_err().to_string();
        // refused for the sheets before a device backend is asked for (this build registers none)
        assert!(e.contains("baffles") && e.contains("GPU") && !e.contains("no GPU backend"), "{e}");
        let sheet = |position: Value, conductance: Value| json!({"name": "Sheet", "axis": "y", "position": position, "conductance": conductance});
        // part of the plane, in the display units, kept in SI; two sheets on one face leave a gap between them
        let part = |min: Value, max: Value| json!({"name": "Part", "axis": "y", "position": 5, "conductance": 1, "min": min, "max": max});
        let wide = |sheets: Value| {
            let mut d = domain(sheets);
            d["max"] = json!([4, 10, 1]);
            d
        };
        let mut right = part(json!([3, 5, 0]), json!([4, 5, 1]));
        right["name"] = json!("Right");
        s.execute("model.fluid_domain.edit", &wide(json!([part(json!([0, 5, 0]), json!([1, 5, 1])), right]))).unwrap();
        let stored = s.model.fluid_domain("Box").unwrap().clone();
        assert!((stored.baffles[1].min.unwrap()[0] - 0.003).abs() < 1e-15, "{stored:?}");
        assert_eq!(stored.sheet_cells(&stored.baffles[1]).unwrap(), [[3, 4], [5, 5], [0, 1]]);
        let overlapping = json!([part(json!([0, 5, 0]), json!([2, 5, 1])), {"name": "Other", "axis": "y", "position": 5, "conductance": 1, "min": [1, 5, 0], "max": [3, 5, 1]}]);
        for bad in [
            overlapping,
            json!([part(json!([0, 6, 0]), json!([1, 7, 1]))]),
            json!([part(json!([0.5, 5, 0]), json!([1, 5, 1]))]),
            json!([part(json!([1, 5, 0]), json!([1, 5, 1]))]),
            json!([part(json!([0, 5, 0]), json!([5, 5, 1]))]),
            json!([part(json!([0, 5, 0]), json!([1e300, 5, 1]))]),
            json!([part(json!([0, 5, 0]), Value::Null)]),
        ] {
            assert!(s.execute("model.fluid_domain.edit", &wide(bad.clone())).is_err(), "{bad}");
        }
        s.execute("model.fluid_domain.edit", &domain(json!([{"name": "Sheet", "axis": "y", "position": 5, "conductance": "500 W/(m²·K)"}]))).unwrap();
        let before = s.model.clone();
        let many: Vec<Value> = (0..65).map(|i| json!({"name": format!("S{i}"), "axis": "y", "position": 5, "conductance": 1})).collect();
        for bad in [
            json!([sheet(json!(5.5), json!(1))]),
            json!([sheet(json!(0), json!(1))]),
            json!([sheet(json!(10), json!(1))]),
            json!([sheet(json!(1e300), json!(1))]),
            json!([sheet(json!("nan"), json!(1))]),
            json!([sheet(json!(5), json!(-1))]),
            json!([sheet(json!(5), json!("inf"))]),
            json!([sheet(json!(5), json!(1)), sheet(json!(6), json!(1))]),
            json!([{"name": "A", "axis": "x", "position": 0.5, "conductance": 1}]),
            json!([{"name": "Sheet", "axis": "w", "position": 5, "conductance": 1}]),
            json!(many),
        ] {
            assert!(s.execute("model.fluid_domain.edit", &domain(bad.clone())).is_err(), "{bad}");
            assert_eq!(s.model, before, "{bad}");
        }
        let mut open = domain(json!([sheet(json!(5), json!(1))]));
        open["faces"]["y_min"] = json!({"type": "velocity", "velocity": [0, 1, 0]});
        assert!(s.execute("model.fluid_domain.edit", &open).is_err());
        assert_eq!(s.model, before);
    }

    /// A face held at a temperature is drawn at that temperature, and the legend reaches it,
    /// rather than at the mean of the fluid cells around it (which mixes in the cooler ones
    /// further out: an 80 °C bracket looked 50 °C).
    #[test]
    fn a_face_held_at_a_temperature_is_drawn_at_it() {
        let mut s = plate_in_a_tank();
        let face = s.design.as_ref().unwrap().bodies[0].faces()[0].name.clone();
        s.execute(
            "model.material.edit",
            &json!({"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}, "thermal": {"conductivity": 400, "specific_heat": 4e9}}),
        )
        .unwrap();
        s.execute(
            "model.fluid_domain.edit",
            &json!({"name": "Tank", "material": "Water", "min": [-20, -20, -20], "max": [60, 50, 30], "spacing": 5, "obstacles": ["Body1"],
                "faces": {"x_min": {"type": "velocity", "velocity": [10, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}},
                "thermal": {"initial_temperature": 20}}),
        )
        .unwrap();
        s.execute(
            "model.fluid_domain.thermal_boundary",
            &json!({"domain": "Tank", "at": {"body": "Body1", "face": face}, "condition": {"type": "temperature", "value": 80}}),
        )
        .unwrap();
        s.execute("solve.fluid", &json!({})).unwrap();
        s.execute("results.surface", &json!({"field": "temperature", "show": true})).unwrap();
        let (result, current) = s.latest_result("Flow").unwrap();
        assert!(current);
        let view = s.results_view.clone().unwrap();
        let base = crate::view::display(&s).0;
        let names: Vec<&str> = s.design.as_ref().unwrap().bodies.iter().map(|b| b.name.as_str()).collect();
        let fp = plot_with_surfaces(&view, result, &s.traced, &s, &base, &names).unwrap();
        let c = fp.contour.as_ref().unwrap();
        // The fluid never quite reaches the wall's 80 °C; the legend does, and its maximum is the
        // held face (a label past the cells, at a point on that face). The plot is in kelvin.
        let hot = fieldcraft_model::DisplaySystem::default().to_si(fieldcraft_model::units::Quantity::Temperature, 80.0).unwrap();
        assert!(c.values.iter().all(|t| t.is_nan() || *t < hot));
        assert_eq!((c.max.1, c.bands.max), (hot, hot), "{:?}", c.bands);
        let at = c.max.0.checked_sub(c.values.len()).and_then(|k| fp.wall_positions.get(k).copied().flatten());
        assert!(at.is_some(), "{:?}", c.max);
        let held: Vec<f64> = fp.wall_values.iter().filter_map(|(_, v)| *v).collect();
        assert!(!held.is_empty() && held.iter().all(|t| *t == hot), "{held:?}");
        // A script reads the same maximum as the app shows: the held face.
        let reply = s.results_report();
        assert_eq!(reply["contour"]["range"]["max"], json!({"body": "Body1", "face": face, "value": 80.0}), "{reply}");
        // The headless picture draws the held face in the top band's colour.
        let p = crate::view::Palette::LIGHT;
        let top = bands_color(&p.contour, p.contour_over, &c.bands, c.bands.band(hot).unwrap());
        let (scene, ..) = crate::view::scene(&s, &p);
        assert!(scene.tris.iter().any(|t| t.color == top));
    }

    #[test]
    fn a_fluid_result_is_first_shown_across_the_flow() {
        let r = channel();
        assert_eq!(direction(&r, &r.frames[1]), (Axis::X, true));
        let v = FlowView::for_result(&r, [false; 6]);
        assert_eq!(v.slice, Some(SliceView::normal_to(Axis::Y, None)));
        assert!(v.surface && v.streamlines.is_some());
        assert_eq!(slice_position(&r, v.slice.as_ref().unwrap()), 2.0);
        assert_eq!(slice_position(&r, &SliceView::normal_to(Axis::Z, Some(99.0))), 4.0);
        assert_eq!(slice_position(&r, &SliceView::normal_to(Axis::Z, Some(f64::NAN))), 2.0);
        // A flow along -y is sliced normal to x and seeded on the y_max face.
        let mut r = channel();
        for v in &mut r.frames[1].velocity {
            *v = [0.0, -v[0], 0.0];
        }
        assert_eq!(direction(&r, &r.frames[1]), (Axis::Y, false));
        assert_eq!(FlowView::for_result(&r, [false; 6]).slice.unwrap().axis, Axis::X);
        let s = seeds(&r, &r.frames[1], &StreamlineView { count: 4, ..StreamlineView::default() });
        assert!(s.iter().all(|p| p.y == 3.5), "{s:?}");
    }

    /// The six flags with the given faces symmetric, in `BoxFace::ALL` order.
    fn symmetric(on: &[BoxFace]) -> [bool; 6] {
        BoxFace::ALL.map(|f| on.contains(&f))
    }

    /// A model with a fluid domain `Tank` whose faces are `faces` and a step `Flow` solving in it.
    fn model_with_faces(faces: Value) -> fieldcraft_model::Model {
        let domain = json!({"material": "Water", "min": [0, 0, 0], "max": [10, 4, 4], "spacing": 1, "faces": faces});
        let step = json!({"name": "Flow", "procedure": {"type": "fluid", "domain": "Tank", "steps": 10, "frames": 2}, "output": []});
        let water = json!({"density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}});
        serde_json::from_value(json!({"materials": {"Water": water}, "fluid_domains": {"Tank": domain}, "steps": [step]})).unwrap()
    }

    #[test]
    fn the_first_slice_lies_on_a_symmetry_plane() {
        let r = channel();
        let first = |sym: [bool; 6]| slice_position(&r, FlowView::for_result(&r, sym).slice.as_ref().unwrap());
        // y_min is the first cell layer's centre, y_max the last one's.
        assert_eq!(first(symmetric(&[BoxFace::YMin])), grid(&r).start(1) + 0.5 * r.grid.spacing);
        assert_eq!(first(symmetric(&[BoxFace::YMax])), grid(&r).end(1) - 0.5 * r.grid.spacing);
        // Both: the low one. A symmetry face across the flow (x) does not move the slice.
        assert_eq!(first(symmetric(&[BoxFace::YMin, BoxFace::YMax])), grid(&r).start(1) + 0.5 * r.grid.spacing);
        assert_eq!(first(symmetric(&[BoxFace::XMin])), 2.0);
    }

    #[test]
    fn the_symmetry_faces_come_from_the_model_step_and_domain() {
        let r = channel();
        let symmetry = json!({"y_min": {"type": "symmetry"}});
        assert_eq!(symmetry_faces(&model_with_faces(symmetry), &r), symmetric(&[BoxFace::YMin]));
        // A step or domain the model no longer has gives no symmetry: the slice goes through the middle.
        assert_eq!(symmetry_faces(&fieldcraft_model::Model::default(), &r), [false; 6]);
        let other_step = model_with_faces(json!({"y_min": {"type": "symmetry"}}));
        assert_eq!(symmetry_faces(&other_step, &channel_named("Other")), [false; 6]);
        assert_eq!(slice_position(&r, FlowView::for_result(&r, [false; 6]).slice.as_ref().unwrap()), 2.0);
    }

    /// A fluid result of the channel named `step`.
    fn channel_named(step: &str) -> FluidResult {
        FluidResult { step: step.to_string(), ..channel() }
    }

    #[test]
    fn temperature_colours_cells_and_streamlines_and_masks_solids() {
        let mut r = channel();
        for f in &mut r.frames {
            f.temperature = (0..r.grid.len()).map(|k| 20.0 + 2.0 * r.grid.coords(k)[0] as f32).collect();
        }
        let values = cell_values(&r, Field::Temperature, &r.frames[1]).unwrap();
        assert_eq!(values.iter().filter(|v| v.is_nan()).count(), 8);
        assert_eq!(cell_range(&values).map(|(a, b)| (a.1, b.1)), Some((20.0, 38.0)));
        let result = Arc::new(crate::StepResult::Fluid(Box::new(r)));
        let mut view = ResultsView::for_result(&result, &Model::default());
        view.contour = Some(Field::Temperature);
        let p = plot(&view, &result, &TraceCache::default()).unwrap();
        let mut scene = Scene::default();
        let colors = FlowColors { stops: &[Rgb(0, 0, 255), Rgb(255, 0, 0)], over: Rgb(255, 255, 255), plain: Rgb(7, 7, 7) };
        draw(&p, &mut scene, &colors);
        assert!(!scene.tris.is_empty());
        assert!(!scene.lines.is_empty());
        assert!(scene.lines.iter().all(|l| l.color != colors.plain));
        assert!(scene.lines.windows(2).any(|l| l[0].color != l[1].color));
        let cold = channel();
        assert!(cell_values(&cold, Field::Temperature, &cold.frames[1]).unwrap_err().to_string().contains("isothermal"));
    }

    #[test]
    fn cell_fields_leave_the_solid_out() {
        let r = channel();
        let f = &r.frames[1];
        let speed = cell_values(&r, Field::Velocity, f).unwrap();
        assert_eq!(speed.iter().filter(|v| v.is_nan()).count(), 8);
        let ((lo, a), (hi, b)) = cell_range(&speed).unwrap();
        assert_eq!((a, b, r.grid.coords(lo)[0], r.grid.coords(hi)[0]), (1.0, 10.0, 0, 9));
        assert_eq!(cell_centre(&r, hi), [9.5, 0.5, 0.5]);
        let p = cell_values(&r, Field::Pressure, f).unwrap();
        assert_eq!(cell_range(&p).map(|(lo, hi)| (lo.1, hi.1)), Some((1.0, 10.0)));
        assert!(cell_values(&r, Field::VonMises, f).is_err());
        assert_eq!(cell_range(&[f64::NAN]), None);
        assert!(frame(&r, Pick { mode: 1, frame: Some(2) }).is_err());
        assert_eq!(frame(&r, Pick::default()).unwrap().time, 1.0);
    }

    /// A trace is kept for its result, frame and settings: the reply and the plot share one;
    /// another frame, other settings or another result trace anew.
    #[test]
    fn a_trace_is_shared_until_its_result_frame_or_settings_change() {
        let result = Arc::new(crate::StepResult::Fluid(Box::new(channel())));
        let view = ResultsView::for_result(&result, &Model::default());
        let traced = TraceCache::default();
        let s = StreamlineView::default();
        let (seeds, a) = traced.trace(&result, 1, &s).unwrap();
        assert!(seeds > 0 && !a.is_empty());
        let (_, b) = traced.trace(&result, 1, &s).unwrap();
        assert!(Arc::ptr_eq(&a, &b), "the same trace again");
        let p = plot(&view, &result, &traced).unwrap();
        assert!(Arc::ptr_eq(&a, &p.streamlines), "the plot draws the kept trace");
        let (_, c) = traced.trace(&result, 0, &s).unwrap();
        assert!(!Arc::ptr_eq(&a, &c), "another frame: another trace");
        let (_, d) = traced.trace(&result, 1, &StreamlineView { count: 3, ..s.clone() }).unwrap();
        assert!(!Arc::ptr_eq(&a, &d) && d.len() < a.len(), "other settings: another trace ({} lines, then {})", a.len(), d.len());
        let other = Arc::new(crate::StepResult::Fluid(Box::new(channel())));
        let (_, e) = traced.trace(&other, 1, &StreamlineView { count: 3, ..s.clone() }).unwrap();
        assert!(!Arc::ptr_eq(&d, &e), "another result");
        assert!(traced.trace(&result, 2, &s).is_err(), "no frame 2");
        let cloned = traced.clone();
        assert!(Arc::ptr_eq(&cloned.trace(&other, 1, &StreamlineView { count: 3, ..s }).unwrap().1, &e), "a clone keeps the trace");
        let solid = Arc::new(crate::StepResult::Fluid(Box::new(channel())));
        let mut v = view.clone();
        v.step = "Other".into();
        assert!(plot(&v, &solid, &traced).is_ok());
    }

    /// The plot colours the slice, the faces beside the fluid and the streamlines by speed.
    #[test]
    fn the_plot_draws_the_slice_surface_and_streamlines() {
        let r = channel();
        let result = Arc::new(crate::StepResult::Fluid(Box::new(r.clone())));
        let mut view = ResultsView::for_result(&result, &Model::default());
        assert_eq!(view.contour, Some(Field::Velocity));
        let traced = TraceCache::default();
        let p = plot(&view, &result, &traced).unwrap();
        let (axis, at, slice) = p.slice.as_ref().unwrap();
        assert_eq!((*axis, *at), (Axis::Y, 2.0));
        assert!(!slice.tris.is_empty());
        assert!(!p.streamlines.is_empty() && p.speed.is_some());
        assert_eq!(p.bounds(), p.extent);
        // A face of the block, at x = 5, and one far off the grid.
        let tri = |x: f64| fieldcraft_render::SceneTri {
            p: [Vec3::new(x, 1.0, 1.0), Vec3::new(x, 3.0, 1.0), Vec3::new(x, 1.0, 3.0)],
            normal: Vec3::X,
            color: Rgb(1, 2, 3),
            normals: None,
        };
        let mut scene = Scene { tris: vec![tri(5.0), tri(500.0)], ..Scene::default() };
        let stops = [Rgb(0, 0, 255), Rgb(255, 0, 0)];
        let colors = FlowColors { stops: &stops, over: Rgb(9, 9, 9), plain: Rgb(7, 7, 7) };
        draw(&p, &mut scene, &colors);
        assert!(scene.tris.iter().any(|t| t.color == Rgb(1, 2, 3)), "the face off the grid keeps its colour");
        let coloured = scene.tris.iter().filter(|t| t.color != Rgb(1, 2, 3)).count();
        assert!(coloured > slice.tris.len(), "the slice and the block's face are coloured");
        assert_eq!(scene.lines.len(), p.streamlines.iter().map(|l| l.points.len() - 1).sum::<usize>());
        assert!(scene.lines.iter().all(|l| l.color != colors.plain));
        // Pressure: streamlines in the plain colour; no field: no slice, no colours.
        view.contour = Some(Field::Pressure);
        let p = plot(&view, &result, &traced).unwrap();
        let mut scene = Scene::default();
        draw(&p, &mut scene, &colors);
        assert!(scene.lines.iter().all(|l| l.color == colors.plain));
        view.contour = None;
        let p = plot(&view, &result, &traced).unwrap();
        assert!(p.slice.is_none() && p.contour.is_none() && !p.streamlines.is_empty());
        view.flow = Some(FlowView { slice: None, surface: false, streamlines: None });
        view.contour = Some(Field::Velocity);
        let p = plot(&view, &result, &traced).unwrap();
        assert!(p.slice.is_none() && p.streamlines.is_empty() && p.bounds().is_empty());
    }
}
