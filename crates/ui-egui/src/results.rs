//! The results display in the viewport: what the engine's [`ResultsView`] asks for, drawn on the
//! model's display data. The deformed shape moves every element by its nodes' displacements
//! (or a mode shape) times the scale; contours split the faces into flat-coloured bands
//! ([`fieldcraft_render::contour`]); animation steps the deformation through a fixed number of
//! frames per cycle: linear static/modal contours follow their interpolated load/amplitude,
//! while explicit/fluid frames retain their recorded fields. Nonlinear increments retain
//! displacement, stress and contact state, with an explanation on frames that kept no stress (the
//! step's output requests none) or are past the step's field cap, which keep displacement only.
//! A plot of a stale result (the model changed since the solve) is drawn the same way and marked.
//! A fluid step draws the part as it is, with the engine's flow display
//! ([`fieldcraft_engine::flow`]: a slice, the obstacles coloured and streamlines) through it.

use std::sync::Arc;

use fieldcraft_engine::flow::FlowPlot;
use fieldcraft_engine::results::{Field, Kind, Pick, ResultsView, displacements, field_values, range};
use fieldcraft_engine::{Session, StepResult};
use fieldcraft_render::contour::{Bands, bands_color, layer_range};
use fieldcraft_render::section::Level;
use fieldcraft_render::{DisplayMesh, Scene, Vec3};

use crate::Style;
use crate::theme::{Tokens, rgb};

/// Animation frames per cycle, and the cycle's length in seconds.
pub const FRAMES: u64 = 24;
pub const PERIOD: f64 = 2.0;
/// Significant digits of the numbers the results show.
const DIGITS: i32 = 4;
/// A value below this fraction of the largest it is read with is round-off, shown as 0.
const ROUND_OFF: f64 = 1e-9; // unit-factors: relative to the largest value
/// Magnitudes written as plain decimals; others in scientific notation.
const PLAIN: std::ops::Range<f64> = 1e-3..1e6; // unit-factors: magnitudes of a written number

/// A contour plot: its field, bands, extremes and the value at every node.
#[derive(Clone, Debug, PartialEq)]
pub struct Contour {
    pub field: Field,
    pub bands: Bands,
    /// The smallest and largest value and their nodes (a fluid step's: their cells).
    pub min: (u32, f64),
    pub max: (u32, f64),
    /// The value at every node, in the result's node order (empty for a fluid step's cells).
    pub values: Vec<f64>,
    /// A finite-volume step's wall layer, left out of the automatic range: its extremes when they lie beyond it.
    pub wall: Option<(f64, f64)>,
}

impl Contour {
    /// The value at a node (NaN when it has none).
    pub fn at(&self, nodes: &[u32], label: u32) -> f64 {
        nodes.binary_search(&label).ok().and_then(|i| self.values.get(i).copied()).unwrap_or(f64::NAN)
    }

    /// The value a node is drawn at: [`Contour::at`], except that an infinite life or safety factor is
    /// drawn at the top of the colour scale ([`fieldcraft_engine::results::fatigue_plot_value`]), so the band
    /// interpolation of a face with finite and infinite corners has finite geometry. The probe reads
    /// [`Contour::at`].
    pub fn drawn_at(&self, nodes: &[u32], label: u32) -> f64 {
        let value = self.at(nodes, label);
        if self.field.is_fatigue() || self.field == Field::SafetyFactor {
            fieldcraft_engine::results::fatigue_plot_value(value, &self.bands)
        } else {
            value
        }
    }
}

/// A results plot ready to draw.
#[derive(Clone, Debug)]
pub struct Plot {
    pub view: ResultsView,
    pub result: Arc<StepResult>,
    /// Whether the model changed since the step was solved.
    pub stale: bool,
    /// The deformation scale factor, before animation: the view's or the automatic one, also
    /// while the view is undeformed (what ticking Deformed would draw it with).
    pub scale: f64,
    /// The elements as drawn (deformed at the current animation frame).
    pub display: DisplayMesh,
    pub contour: Option<Arc<Contour>>,
    /// A fluid step's slice, coloured obstacles and streamlines.
    pub flow: Option<Arc<FlowPlot>>,
    /// The mode and field frame drawn.
    pub pick: Pick,
    /// A proportional static load or normalised mode amplitude, interpolated for display;
    /// saved nonlinear/explicit/fluid frames have no multiplier.
    pub amplitude: Option<f64>,
    /// The selected nodal field was not recorded for this frame.
    pub unavailable: bool,
    /// The selected fatigue field is being calculated in the background.
    pub waiting: bool,
    /// Why the flow's slice or streamlines could not be drawn ([`Prepared::flow_error`]).
    pub flow_error: Option<Arc<str>>,
    /// The display units, which the numbers shown with the plot (the contour's too) are in.
    pub units: fieldcraft_model::DisplaySystem,
    /// A harmonic step's animation angle ωt (radians), while it plays: the drawn shape is
    /// X cos ωt − Y sin ωt, the motion at that point of the cycle.
    pub cycle: Option<f64>,
}

/// The part of a plot that does not change with the animation frame.
#[derive(Clone, Debug, Default)]
pub struct Prepared {
    pub scale: f64,
    pub contour: Option<Arc<Contour>>,
    pub flow: Option<Arc<FlowPlot>>,
    pub unavailable: bool,
    /// The field takes a background job, which draws it when it is done ([`crate::ModelApp::poll_loading`]).
    pub waiting: bool,
    /// Why the flow's slice or streamlines could not be drawn.
    pub flow_error: Option<Arc<str>>,
}

/// An SI frequency as `units` shows it: in the system's frequency unit, or with an `auto` one the
/// prefix that suits the value (1.637 kHz rather than 1637 Hz).
pub fn frequency_text(hz: f64, units: &fieldcraft_model::DisplaySystem) -> String {
    use fieldcraft_engine::results::Quantity;
    match units.shown(Quantity::Frequency, hz) {
        Ok((v, unit)) => with_unit(number(v), Some(unit.symbol())),
        Err(_) => with_unit(number(f64::NAN), Some(units.symbol(Quantity::Frequency))),
    }
}

/// A mode's value as the results show it: its frequency ([`frequency_text`]), or a buckling
/// mode's load factor.
pub fn mode_value(buckling: bool, eigenvalue: f64, frequency: f64, units: &fieldcraft_model::DisplaySystem) -> String {
    if buckling { format!("λ = {}", number(eigenvalue)) } else { frequency_text(frequency, units) }
}

impl Plot {
    /// A frequency or buckling step's mode shown, and its frequency (Hz) or load factor.
    pub fn mode(&self) -> Option<(usize, String)> {
        match self.result.kind() {
            Kind::Frequency(_) | Kind::Buckling(_) => {
                let modal = self.result.kind().modal()?;
                let m = modal.modes.get(self.pick.mode.checked_sub(1)?)?;
                Some((self.pick.mode, mode_value(modal.buckling, m.eigenvalue, m.frequency, &self.units)))
            }
            Kind::Cavity(c) => {
                c.modes.get(self.pick.mode.checked_sub(1)?).map(|m| (self.pick.mode, mode_value(false, 0.0, m.frequency, &self.units)))
            }
            Kind::Static(_)
            | Kind::Explicit(_)
            | Kind::Fluid(_)
            | Kind::FluidFv(_)
            | Kind::Heat(_)
            | Kind::Harmonic(_)
            | Kind::Magnetostatic(_)
            | Kind::Driven(_) => None,
        }
    }

    /// A harmonic step's frequency shown ([`frequency_text`]), its frame and the number of
    /// frequencies.
    pub fn frequency(&self) -> Option<(usize, String, usize)> {
        let Kind::Harmonic(h) = self.result.kind() else { return None };
        let n = h.frames.len();
        let k = self.pick.frame.unwrap_or(n.checked_sub(1)?);
        Some((k, frequency_text(h.frames.get(k)?.frequency, &self.units), n))
    }

    /// An explicit or transient heat step's frame shown, its time in the display units (a nonlinear static step's:
    /// its load factor) and the number of frames.
    pub fn frame(&self) -> Option<(usize, f64, usize)> {
        let (n, time): (usize, &dyn Fn(usize) -> Option<f64>) = match self.result.kind() {
            Kind::Explicit(e) => (e.frames.len(), &|k| e.frames.get(k).map(|f| f.time)),
            Kind::Static(r) if r.nonlinear.is_some() => {
                let frames = r.nonlinear.as_ref().map(|h| h.frames.as_slice()).unwrap_or_default();
                (frames.len(), &|k| frames.get(k).map(|f| f.load_factor))
            }
            Kind::Heat(h) if h.times.len() > 1 => (h.times.len(), &|k| h.times.get(k).copied()),
            Kind::Fluid(f) => (f.frames.len(), &|k| f.frames.get(k).map(|f| f.time)),
            Kind::FluidFv(f) => (f.frames.len(), &|k| f.frames.get(k).map(|f| f.time)),
            _ => return None,
        };
        let k = self.pick.frame.unwrap_or(n.checked_sub(1)?);
        let at = time(k)?;
        let at = if matches!(self.result.kind(), Kind::Static(_)) {
            at
        } else {
            fieldcraft_engine::results::shown(fieldcraft_engine::results::Quantity::Time, at, &self.units)
        };
        Some((k, at, n))
    }

    /// The node's position in the plot, if it is drawn.
    pub fn node_position(&self, label: u32) -> Option<Vec3> {
        self.display.node_position(label)
    }

    /// Where a contour extreme is: its node's position, or a fluid step's cell centre.
    pub fn extreme_position(&self, label: u32) -> Option<Vec3> {
        if self.view.contour == Some(Field::WallHeatFlux) {
            return self.flow.as_ref()?.wall_positions.get(label as usize).copied().flatten();
        }
        match self.result.kind() {
            Kind::Fluid(f) => {
                let label = usize::try_from(label).ok()?;
                // Past the cells: a face held at a temperature that is the field's extreme.
                match label.checked_sub(f.grid.len()) {
                    Some(k) => self.flow.as_ref()?.wall_positions.get(k).copied().flatten(),
                    None => Some(Vec3::from(fieldcraft_engine::flow::cell_centre(f, label))),
                }
            }
            _ => self.node_position(label),
        }
    }

    /// Whether it shows a fluid step (fields per cell, no deformation).
    pub fn is_fluid(&self) -> bool {
        matches!(self.result.kind(), Kind::Fluid(_))
    }
}

/// The 2D slab's normal of the shown finite-volume result; `None` without one, or for a 3D result.
pub fn shown_normal(session: &Session) -> Option<[f64; 3]> {
    let (_, r, _) = shown(session)?;
    match r.kind() {
        Kind::FluidFv(f) => f.normal,
        _ => None,
    }
}

/// The result the session's view shows, and whether it is current.
pub fn shown(session: &Session) -> Option<(&ResultsView, &Arc<StepResult>, bool)> {
    let view = session.results_view.as_ref()?;
    let (result, current) = session.latest_result(&view.step)?;
    Some((view, result, current))
}

/// Whether the Results panel has content: in the Results workspace ([`crate::ModelApp::results_drawn`]), a native plot,
/// a visible imported result or a running fluid solve's monitor.
pub fn panel_active(app: &crate::ModelApp) -> bool {
    app.results_drawn() && (shown(&app.session).is_some() || app.external_drawn().is_some() || crate::monitor::active(app))
}

/// The animation frame shown at time `now` (seconds), when something in the plot animates.
/// Mechanical deformation and proportional contours animate independently; recorded fluid,
/// explicit and nonlinear frames keep playing. Heat-only plots do not advance frames.
pub fn frame(view: &ResultsView, result: &StepResult, now: f64) -> Option<u64> {
    let plays = match result.kind() {
        // A temperature field and a cavity mode's field magnitude are drawn as they are.
        Kind::Heat(_) | Kind::Cavity(_) | Kind::Magnetostatic(_) | Kind::Driven(_) => false,
        Kind::Fluid(_) | Kind::FluidFv(_) => true,
        Kind::Explicit(_) => view.deformed || view.contour.is_some(),
        Kind::Static(r) if r.nonlinear.is_some() => view.deformed || view.contour.is_some(),
        Kind::Static(_) | Kind::Frequency(_) | Kind::Buckling(_) | Kind::Harmonic(_) => {
            view.deformed || view.contour.is_some_and(|f| !f.is_thermal())
        }
    };
    (view.animate && plays && now.is_finite()).then(|| ((now.max(0.0) / PERIOD * FRAMES as f64).floor() as u64) % FRAMES)
}

/// The deformation multiplier of an animation frame: a mode swings through ±1, a static step
/// grows from 0 to 1 and back; an explicit step's frames are drawn as they are. A harmonic
/// step's real part X is drawn times cos ωt (its imaginary part Y times −sin ωt, [`cycle`]).
pub fn swing(result: &StepResult, frame: Option<u64>) -> f64 {
    let Some(k) = frame else { return 1.0 };
    let a = std::f64::consts::TAU * k as f64 / FRAMES as f64;
    match result.kind() {
        Kind::Harmonic(_) => a.cos(),
        Kind::Frequency(_) | Kind::Buckling(_) => a.sin(),
        // A nonlinear step plays its increments' frames.
        Kind::Static(r) if r.nonlinear.is_some() => 1.0,
        Kind::Static(_) => 0.5 * (1.0 - a.cos()),
        Kind::Explicit(_) | Kind::Fluid(_) | Kind::FluidFv(_) | Kind::Heat(_) | Kind::Cavity(_) | Kind::Magnetostatic(_) | Kind::Driven(_) => 1.0,
    }
}

/// Only linear static and modal plots interpolate a solved field. Other procedures draw
/// their recorded frames, without an extra load multiplier; a harmonic step's contours (its
/// amplitudes, phases and parts) stay as solved while its shape goes round the cycle.
fn amplitude(result: &StepResult, frame: Option<u64>) -> Option<f64> {
    frame?;
    match result.kind() {
        Kind::Static(r) if r.nonlinear.is_none() => Some(swing(result, frame)),
        Kind::Frequency(_) | Kind::Buckling(_) => Some(swing(result, frame)),
        _ => None,
    }
}

/// A harmonic step's angle ωt (radians) at animation `frame`, while it plays.
pub fn cycle(result: &StepResult, frame: Option<u64>) -> Option<f64> {
    let k = frame?;
    matches!(result.kind(), Kind::Harmonic(_)).then(|| std::f64::consts::TAU * k as f64 / FRAMES as f64)
}

/// What is drawn at animation `frame`: the view's mode and field frame, an animated explicit
/// step running through its field frames once per cycle.
pub fn pick(view: &ResultsView, result: &StepResult, frame: Option<u64>) -> Pick {
    let mut p = view.pick();
    let frames = match result.kind() {
        Kind::Explicit(e) => e.frames.len(),
        Kind::Fluid(f) => f.frames.len(),
        Kind::FluidFv(f) => f.frames.len(),
        Kind::Static(r) => r.nonlinear.as_ref().map_or(0, |h| h.frames.len()),
        _ => 0,
    };
    if let (Some(k), Some(last)) = (frame, frames.checked_sub(1)) {
        p.frame = Some((k as usize * frames / FRAMES as usize).min(last));
    }
    p
}

/// A fluid step's flow at `pick`'s frame, or why it could not be drawn.
fn trace(
    session: &Session,
    view: &ResultsView,
    result: &Arc<StepResult>,
    pick: Pick,
    base: &DisplayMesh,
    bodies: &[&str],
) -> Result<FlowPlot, Arc<str>> {
    let mut view = view.clone();
    view.frame = pick.frame;
    fieldcraft_engine::flow::plot_with_surfaces(&view, result, &session.traced, session, base, bodies).map_err(|e| e.to_string().into())
}

/// The deformation scale factor: the view's, or automatic ([`auto_scale`]), whether or not the
/// view is deformed.
pub fn scale(view: &ResultsView, result: &StepResult, pick: Pick, base: &DisplayMesh, units: &fieldcraft_model::DisplaySystem) -> f64 {
    fieldcraft_engine::results::shown_scale(view, result, pick, crate::scene::Show::DEFAULT.extent(base).diagonal(), units)
}

type RangeKey = (Arc<StepResult>, Field, String);

thread_local! {
    /// The last finite-volume field range over all frames, in display units.
    static ALL_FRAMES: std::cell::RefCell<Option<(RangeKey, (f64, f64))>> = const { std::cell::RefCell::new(None) };
}

/// The colour range of `field` over every frame of a finite-volume result (display units), computed once per
/// result, field and unit system.
fn all_frames_range(session: &Session, result: &Arc<StepResult>, field: Field, pick: Pick, wall_nodes: &[u32]) -> (f64, f64) {
    let units = session.units();
    let key: RangeKey = (result.clone(), field, units.label().to_string());
    if let Some(range) =
        ALL_FRAMES.with(|c| c.borrow().as_ref().filter(|(k, _)| Arc::ptr_eq(&k.0, &key.0) && k.1 == key.1 && k.2 == key.2).map(|(_, r)| *r))
    {
        return range;
    }
    let frames = match result.kind() {
        Kind::FluidFv(f) => f.frames.len(),
        _ => 0,
    };
    let range = (0..frames)
        .filter_map(|k| {
            let values = field_values(&session.model, result, field, Pick { frame: Some(k), ..pick }).ok()?;
            let values: Vec<f64> = values.iter().map(|v| field.shown(result, *v, units)).collect();
            Some(layer_range(result.nodes(), &values, wall_nodes, field.is_signed()).range)
        })
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), (c, d)| (a.min(c), b.max(d)));
    ALL_FRAMES.with(|c| *c.borrow_mut() = Some((key, range)));
    range
}

/// The part of the session's results plot that depends on what is drawn (`pick`), not on the
/// animation's deformation multiplier: the deformation scale and the contour values.
pub fn prepare(session: &Session, base: &DisplayMesh, pick: Pick, bodies: &[&str]) -> Option<Prepared> {
    let (view, result, current) = shown(session).filter(|(_, r, _)| r.drawn_in(session))?;
    // A grid solve's result is on the surface it was sampled on, not on the model's mesh.
    let own = result.own_display(base, bodies, |b| session.shows(fieldcraft_engine::ItemKind::Body, b));
    let base = own.as_ref().unwrap_or(base);
    if matches!(result.kind(), Kind::Fluid(_)) {
        let (flow, flow_error) = match trace(session, view, result, pick, base, bodies) {
            Ok(flow) => (Some(flow), None),
            Err(error) => (None, Some(error)),
        };
        // The legend's numbers in the display units (the cells are coloured in SI: the same
        // bands, as the conversion keeps the order and the spacing of values).
        let units = session.units();
        let cell = |field: Field, (k, v): (usize, f64)| (u32::try_from(k).unwrap_or(u32::MAX), field.shown(result, v, units));
        let contour = flow.as_ref().and_then(|p| p.contour.as_ref()).map(|c| {
            let bands = Bands { min: c.field.shown(result, c.bands.min, units), max: c.field.shown(result, c.bands.max, units), ..c.bands };
            Arc::new(Contour { field: c.field, bands, min: cell(c.field, c.min), max: cell(c.field, c.max), values: Vec::new(), wall: None })
        });
        return Some(Prepared { scale: 0.0, contour, flow: flow.map(Arc::new), unavailable: false, waiting: false, flow_error });
    }
    let units = session.units();
    let mut unavailable = false;
    let waiting = view.contour.is_some_and(Field::is_fatigue) && session.fatigue_takes_long(&view.step);
    let contour = view.contour.filter(|_| !waiting).and_then(|field| {
        if field.needs_current_solve() && !current {
            unavailable = true;
            return None;
        }
        let mut values = match session.field_values(result, field, pick) {
            Ok(values) => values,
            Err(_) => {
                unavailable = true;
                return None;
            }
        };
        // In the display units, the legend's range too (stored in SI).
        for v in &mut values {
            *v = field.shown(result, *v, units);
        }
        // The range (and the bands) follow what is drawn: a hidden body's nodes have no value.
        for (v, label) in values.iter_mut().zip(result.nodes()) {
            if base.node_position(*label).is_none() {
                *v = f64::NAN;
            }
        }
        let (min, max) = fieldcraft_engine::results::plot_range(field, result.nodes(), &values)?;
        let shown = |v: Option<f64>| v.map(|v| field.shown(result, v, units));
        // Keep one colour scale throughout a proportional animation. Rescaling each frame
        // to its current extremes would make a growing stress field look constant again.
        let (lo, hi) = if view.animate && follows_the_swing(field) && amplitude(result, Some(0)).is_some() {
            if result.kind().modal().is_some() && !matches!(field, Field::Displacement | Field::VonMises) {
                let peak = min.1.abs().max(max.1.abs());
                (-peak, peak)
            } else {
                (min.1.min(0.0), max.1.max(0.0))
            }
        } else {
            (min.1, max.1)
        };
        // A finite-volume step's automatic range leaves out its wall layer, whose shear dwarfs the wake.
        let wall_nodes = match result.kind() {
            Kind::FluidFv(f) => fieldcraft_engine::fv::fields::wall_nodes(&session.model, f),
            _ => Vec::new(),
        };
        let layer = (!wall_nodes.is_empty()).then(|| layer_range(result.nodes(), &values, &wall_nodes, field.is_signed()));
        let (lo, hi) = layer.map_or((lo, hi), |l| l.range);
        // One colour scale across the frames, unless the view fixes the range itself.
        let (lo, hi) = match result.kind() {
            Kind::FluidFv(_) if view.range_min.is_none() || view.range_max.is_none() => {
                let (a, b) = all_frames_range(session, result, field, pick, &wall_nodes);
                (a.min(lo), b.max(hi))
            }
            _ => (lo, hi),
        };
        let bands = Bands::clamped(lo, hi, shown(view.range_min), shown(view.range_max), view.bands);
        let mut bands = if field.is_signed() { bands.centred() } else { bands };
        let (min, max) = if field == Field::SafetyFactor {
            let extrema = fieldcraft_engine::results::safety_factor_extrema(result.nodes(), &values).unwrap_or((min, max));
            // The values stay as they are: the infinite ones are drawn in the over band ([`Contour::drawn_at`]).
            bands.over |= values.contains(&f64::INFINITY);
            extrema
        } else if field.is_fatigue() {
            fieldcraft_engine::results::fatigue_extrema(result.nodes(), &values).unwrap_or((min, max))
        } else {
            (min, max)
        };
        let wall = layer.and_then(|l| l.beyond(bands.min, bands.max));
        Some(Arc::new(Contour { field, bands, min, max, values, wall }))
    });
    // A finite-volume step's field is nodal, coloured on the mesh; its streamlines go over it.
    let (flow, flow_error) = match matches!(result.kind(), Kind::FluidFv(_)).then(|| trace(session, view, result, pick, base, bodies)) {
        Some(Ok(flow)) => (Some(Arc::new(flow)), None),
        Some(Err(error)) => (None, Some(error)),
        None => (None, None),
    };
    Some(Prepared { scale: scale(view, result, pick, base, units), contour, flow, unavailable, waiting, flow_error })
}

/// Whether an animation's swing multiplies `field`'s values, as it does the load: not a
/// temperature, and not a safety factor or a fatigue field, which assess the solved load (and
/// its assessed history), not the illustrative deformation swing (a safety factor of 1.5 would
/// read 0.75 halfway).
fn follows_the_swing(field: Field) -> bool {
    !field.is_thermal() && field != Field::SafetyFactor && !field.is_fatigue()
}

/// The plot of the session's results view on the model's display data at animation `frame`,
/// with its [`prepare`]d part.
pub fn plot(session: &Session, base: &DisplayMesh, bodies: &[&str], frame: Option<u64>, prepared: &Prepared) -> Option<Plot> {
    // A result with nothing to draw (a grid solve's result on a hidden body): the model shows.
    let (view, result, current) = shown(session).filter(|(_, r, _)| r.drawn_in(session))?;
    let own = result.own_display(base, bodies, |b| session.shows(fieldcraft_engine::ItemKind::Body, b));
    let base = own.as_ref().unwrap_or(base);
    let nodes = result.nodes();
    let pick = pick(view, result, frame);
    let amplitude = amplitude(result, frame);
    let contour = prepared.contour.as_ref().map(|c| {
        let Some(factor) = amplitude.filter(|_| follows_the_swing(c.field)) else { return c.clone() };
        // A magnitude remains nonnegative when a mode swings through its negative shape.
        let factor = if matches!(c.field, Field::Displacement | Field::VonMises) { factor.abs() } else { factor };
        if factor == 1.0 {
            return c.clone();
        }
        let mut c = c.as_ref().clone();
        for v in &mut c.values {
            *v *= factor;
        }
        if let Some((min, max)) = range(nodes, &c.values) {
            (c.min, c.max) = (min, max);
        }
        Arc::new(c)
    });
    // The shown scale multiplies the shape as the display units show it.
    let unit = fieldcraft_engine::results::deformation_unit(result, session.units());
    let factor = if view.deformed { prepared.scale * unit * swing(result, frame) } else { 0.0 };
    let u = displacements(result, pick).unwrap_or(&[]);
    // A harmonic step moves as X cos ωt − Y sin ωt: its imaginary part Y, times −sin ωt.
    let cycle = cycle(result, frame);
    let (imag, lag): (&[[f64; 3]], f64) = match (result.kind(), cycle) {
        (Kind::Harmonic(h), Some(a)) if view.deformed => (
            fieldcraft_engine::results::harmonic::frame(h, pick).map(|f| f.displacement_imag.as_slice()).unwrap_or(&[]),
            -prepared.scale * unit * a.sin(),
        ),
        _ => (&[], 0.0),
    };
    // A fluid step does not move the part: it stays drawn as it is, geometry included.
    // A finite-volume step's slice takes the faces of its cells away, which would hide it.
    let cut = prepared.flow.as_ref().is_some_and(|f| f.cut.is_some());
    let mut display = if let (true, Kind::FluidFv(f)) = (cut, result.kind()) {
        base.without_elements(&f.cells)
    } else if result.kind().is_flow() {
        base.clone()
    } else {
        base.displaced(|label| {
            let i = nodes.binary_search(&label).ok()?;
            let d = u.get(i)?;
            Some(match imag.get(i) {
                Some(y) => Vec3::from([0, 1, 2].map(|c| d[c] * factor + y[c] * lag)),
                None => Vec3::from(*d) * factor,
            })
        })
    };
    // A plot colours a wireframe body's faces as any other, so they are drawn and picked here.
    for t in &mut display.tris {
        t.wire = false;
    }
    Some(Plot {
        view: view.clone(),
        result: result.clone(),
        stale: !current,
        scale: prepared.scale,
        display,
        contour,
        flow: prepared.flow.clone(),
        pick,
        amplitude,
        unavailable: prepared.unavailable,
        waiting: prepared.waiting,
        flow_error: prepared.flow_error.clone(),
        units: session.units().clone(),
        cycle,
    })
}

/// The scene of a plot: the deformed elements drawn as the model is ([`scene::build`]), with
/// their faces split into contour bands when a field is shown; a fluid step's part as it is with
/// the flow drawn through it ([`fieldcraft_engine::flow::draw`]). Over a plot, hiding the mesh
/// hides the element edges: the result itself never vanishes with them.
/// With `session`, its section (`view.section`) cuts the plot and its caps carry the field.
pub fn scene(plot: &Plot, style: Style, show: crate::scene::Show, t: &Tokens, session: Option<&fieldcraft_engine::Session>) -> Scene {
    let (style, show) = if show.mesh { (style, show) } else { (Style::Shaded, crate::scene::Show { mesh: true, ..show }) };
    let mut s = crate::scene::build(&plot.display, style, show, t);
    s.unlit = matches!(plot.result.kind(), Kind::FluidFv(f) if f.normal.is_some());
    // Before the section, which cuts a finite-volume step's streamlines too.
    let mesh_lines = s.lines.len();
    if let Some(flow) = &plot.flow {
        let stops = t.contour_stops();
        let colors = fieldcraft_engine::flow::FlowColors { stops: &stops, over: rgb(t.contour_over), plain: rgb(t.streamline) };
        fieldcraft_engine::flow::draw(flow, &mut s, &colors);
    }
    if !matches!(plot.result.kind(), Kind::Fluid(_)) {
        contour_scene(&mut s, plot, style, show, t, session, mesh_lines);
        let plane = session.and_then(|x| x.section);
        let level = plot.contour.as_ref().and_then(|c| Some((c, shown_level(plot, c)?)));
        let nodes = plot.result.nodes();
        let on = fieldcraft_engine::vectors::Plotted {
            pick: plot.pick,
            drawn: &plot.display,
            plane: plane.as_ref(),
            keeps: &|label| level.as_ref().is_none_or(|(c, level)| level.keeps(c.at(nodes, label))),
            swing: plot.amplitude.unwrap_or(1.0),
            turn: plot.cycle.map(|a| (a.cos(), a.sin())),
        };
        fieldcraft_engine::vectors::add(&mut s, session.map(|x| &x.model), &plot.result, &plot.view, &on, rgb(t.streamline));
    }
    s
}

/// The view's iso-surface level, which is stored in SI, in the display units the contour's values are in.
fn shown_level(plot: &Plot, c: &Contour) -> Option<Level> {
    plot.view.level.map(|l| Level { value: c.field.shown(&plot.result, l.value, &plot.units), ..l })
}

/// The plot's faces split into contour bands (and its section cut, its caps carrying the field) over the scene `s` of its
/// elements as drawn, whose first `mesh_lines` lines are theirs and the rest a flow's streamlines.
fn contour_scene(
    s: &mut Scene,
    plot: &Plot,
    style: Style,
    show: crate::scene::Show,
    t: &Tokens,
    session: Option<&fieldcraft_engine::Session>,
    mesh_lines: usize,
) {
    let section = session.and_then(|x| x.section.map(|p| (x, p)));
    let palette = t.palette();
    // A finite-volume step's slice, drawn before the section so that the section cuts it too.
    let slice = |s: &mut Scene| {
        if let (Some(cut), Some(c)) = (plot.flow.as_ref().and_then(|f| f.cut.as_ref()), &plot.contour) {
            let (nodes, stops) = (plot.result.nodes(), t.contour_stops());
            let color = |band: Option<u32>| band.map_or(rgb(t.no_result), |k| bands_color(&stops, rgb(t.contour_over), &c.bands, k));
            fieldcraft_engine::flow::draw_cut(cut, &|l| c.at(nodes, l), &c.bands, &color, s);
        }
    };
    // The wireframe has no faces to band, but the part an iso-surface leaves out is not drawn there either.
    let wireframe = style == Style::Wireframe;
    let Some(c) = plot.contour.as_ref().filter(|c| show.mesh && (!wireframe || shown_level(plot, c).is_some())) else {
        slice(s);
        if let Some((x, plane)) = &section {
            fieldcraft_engine::view::cut_scene(s, x, &plot.display, show, plane, None, &palette);
        }
        return;
    };
    let nodes = plot.result.nodes();
    let stops = t.contour_stops();
    let color = |band: Option<u32>| band.map_or(rgb(t.no_result), |k| bands_color(&stops, rgb(t.contour_over), &c.bands, k));
    let (at, raw) = (|l: u32| c.drawn_at(nodes, l), |l: u32| c.at(nodes, l));
    let level = shown_level(plot, c);
    let field = fieldcraft_engine::view::CapField { at: &at, raw: &raw, bands: &c.bands, color: &color, level };
    // The streamlines are no lines of the mesh's: they go over its field.
    let streamlines = s.lines.split_off(mesh_lines);
    match &field.level {
        Some(level) if wireframe => fieldcraft_engine::view::clip_lines(s, &plot.display, style, show, level, &raw),
        _ => fieldcraft_engine::view::field_scene(s, session, &plot.display, style, show, &field, &palette),
    }
    s.lines.extend(streamlines);
    slice(s);
    if let Some((x, plane)) = &section {
        fieldcraft_engine::view::cut_scene(s, x, &plot.display, show, plane, Some(field), &palette);
    }
}

/// A number as the results show it (legend, probe, reaction sums, solve summary): four
/// significant digits, thousands separators, scientific notation when very large or small.
pub fn number(v: f64) -> String {
    if v.is_infinite() {
        // A factor of safety where nothing is stressed.
        return if v > 0.0 { "∞" } else { "-∞" }.into();
    }
    if v.is_nan() {
        return "—".into();
    }
    let a = v.abs();
    if a == 0.0 {
        return "0".into();
    }
    if !PLAIN.contains(&a) {
        return format!("{:.*e}", (DIGITS - 1) as usize, v);
    }
    let decimals = (DIGITS - 1 - a.log10().floor() as i32).clamp(0, 6) as usize;
    let text = format!("{v:.decimals$}");
    // Rounding can make it -0.000.
    if text.trim_start_matches('-').chars().all(|c| c == '0' || c == '.') {
        return "0".into();
    }
    let (sign, digits) = text.strip_prefix('-').map_or(("", text.as_str()), |d| ("-", d));
    let (whole, fraction) = digits.split_once('.').map_or((digits, None), |(w, f)| (w, Some(f)));
    let grouped = fieldcraft_engine::grouped(whole);
    match fraction {
        Some(f) => format!("{sign}{grouped}.{f}"),
        None => format!("{sign}{grouped}"),
    }
}

/// `v` read among values as large as `scale` (the largest magnitude beside it): round-off below
/// a billionth of it is 0.
pub fn clean(v: f64, scale: f64) -> f64 {
    if scale.is_finite() && v.abs() <= ROUND_OFF * scale.abs() { 0.0 } else { v }
}

/// [`number`] of `v` [`clean`]ed against `scale`.
pub fn number_in(v: f64, scale: f64) -> String {
    number(clean(v, scale))
}

/// A count with thousands separators: `221,850,309`.
pub fn count(n: u64) -> String {
    fieldcraft_engine::grouped(&n.to_string())
}

/// A number with its unit: `0.1048 mm` (the number alone without one).
pub fn with_unit(text: String, unit: Option<&str>) -> String {
    match unit {
        Some(u) => format!("{text} {u}"),
        None => text,
    }
}

/// A vector's components, round-off among them (against the largest, or `scale` when larger)
/// shown as 0: `0, 0, -0.1048`.
pub fn components(v: &[f64], scale: f64) -> String {
    let largest = v.iter().map(|c| c.abs()).filter(|c| c.is_finite()).fold(scale.abs(), f64::max);
    v.iter().map(|c| number_in(*c, largest)).collect::<Vec<_>>().join(", ")
}

#[cfg(test)]
pub(crate) mod tests {
    use serde_json::json;

    use fieldcraft_engine::results::{AUTO_FRACTION, magnitude};
    use fieldcraft_render::contour::band_color;

    use super::*;

    fn plot_at(s: &Session, base: &DisplayMesh, frame: Option<u64>) -> Option<Plot> {
        let (view, result, _) = shown(s)?;
        let bodies: Vec<&str> = s.design.iter().flat_map(|d| &d.bodies).map(|b| b.name.as_str()).collect();
        plot(s, base, &bodies, frame, &prepare(s, base, pick(view, result, frame), &bodies)?)
    }

    /// The sample cantilever, solved (static step `Load`, frequency step `Modes`).
    pub(crate) fn solved_cantilever() -> Session {
        let mut s = Session::default();
        s.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("solve.frequency", &json!({})).unwrap();
        s
    }

    /// The arrows of the plot at animation `frame`: tail and vector.
    fn arrows_at(s: &Session, frame: u64) -> Vec<(Vec3, Vec3)> {
        let t = Tokens::get(false);
        let plot = plot_at(s, &DisplayMesh::from_model(&s.model), Some(frame)).unwrap();
        let scene = scene(&plot, Style::Shaded, crate::scene::Show::DEFAULT, &t, Some(s));
        let lines: Vec<_> = scene.on_top.iter().filter(|l| l.color == rgb(t.streamline)).collect();
        // An arrow's shaft is the first of its five lines.
        lines.iter().step_by(5).map(|l| (l.a, l.b - l.a)).collect()
    }

    /// A playing harmonic step's arrows go round the cycle with its shape, X cos ωt − Y sin ωt: turned about
    /// after half of it, and against one length throughout.
    #[test]
    fn harmonic_arrows_follow_the_cycle() {
        let mut s = solved_cantilever();
        let modes = s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let f = modes["modes"][0]["frequency"].as_f64().unwrap();
        let procedure = json!({"type": "harmonic", "start_hz": 0.9 * f, "stop_hz": f, "points": 5, "damping": {"structural": 0.02}});
        let step = json!({"name": "Shake", "procedure": procedure, "boundary_conditions": ["Clamp"], "loads": ["Push"]});
        s.execute("model.step.create", &step).unwrap();
        s.execute("solve.harmonic", &json!({"step": "Shake"})).unwrap();
        // Undeformed, so that every frame's arrows are at the same places.
        s.execute("results.deformed", &json!({"step": "Shake", "show": false})).unwrap();
        s.execute("results.vectors", &json!({"field": "displacement", "count": 5000})).unwrap();
        let [start, quarter, half] = [0, FRAMES / 4, FRAMES / 2].map(|k| arrows_at(&s, k));
        assert!(!start.is_empty() && start.len() == half.len() && start.len() == quarter.len());
        let nodes: Vec<Vec3> = s.model.nodes().values().map(|n| Vec3::from(n.xyz)).collect();
        let far = nodes.iter().flat_map(|a| nodes.iter().map(move |b| a.dist(*b))).fold(0.0, f64::max);
        let mut longest = 0.0_f64;
        for ((a, b), c) in start.iter().zip(&half).zip(&quarter) {
            assert!(a.0 == b.0 && a.0 == c.0);
            assert!((a.1 + b.1).len() <= 1e-9 * far, "{:?} against {:?}", a.1, b.1);
            // The largest |X cos ωt − Y sin ωt| of X and Y a quarter of the cycle apart.
            let (x, y) = (a.1.dot(a.1), c.1.dot(c.1));
            longest = longest.max((0.5 * (x + y) + (0.5 * (x - y)).hypot(a.1.dot(c.1))).sqrt());
        }
        assert!((longest / (0.1 * far) - 1.0).abs() < 1e-9, "{longest} of {far}");
    }

    /// The iso-surface takes the arrows off by the values drawn: at half the load no displacement is above
    /// three quarters of the solved largest.
    #[test]
    fn arrows_follow_the_animated_isosurface() {
        let mut s = solved_cantilever();
        s.execute("results.vectors", &json!({"step": "Load", "field": "displacement"})).unwrap();
        let r = s.execute("results.contour", &json!({"step": "Load", "field": "displacement"})).unwrap();
        let most = r["contour"]["range"]["max"]["value"].as_f64().unwrap();
        s.execute("results.isosurface", &json!({"value": 0.75 * most})).unwrap();
        assert!(!arrows_at(&s, FRAMES / 2).is_empty(), "the whole load");
        assert!(arrows_at(&s, FRAMES / 4).is_empty(), "half of it");
    }

    /// A linear static step's reactions grow with its load as it plays.
    #[test]
    fn reaction_arrows_follow_the_load() {
        let mut s = solved_cantilever();
        s.execute("results.deformed", &json!({"step": "Load", "show": false})).unwrap();
        s.execute("results.vectors", &json!({"step": "Load", "field": "reaction"})).unwrap();
        let (half, whole) = (arrows_at(&s, FRAMES / 4), arrows_at(&s, FRAMES / 2));
        assert!(!whole.is_empty() && half.len() == whole.len(), "{} and {}", half.len(), whole.len());
        for (a, b) in half.iter().zip(&whole) {
            assert!((a.1 * 2.0 - b.1).len() <= 1e-9 * b.1.len(), "{:?} against {:?}", a.1, b.1);
        }
    }

    /// The wireframe leaves out the edges of the part the iso-surface takes away.
    #[test]
    fn an_isosurface_cuts_the_wireframe() {
        let mut s = solved_cantilever();
        s.execute("results.contour", &json!({"step": "Load", "field": "displacement"})).unwrap();
        let edges = |s: &Session| {
            let plot = plot_at(s, &DisplayMesh::from_model(&s.model), Some(FRAMES / 2)).unwrap();
            let scene = scene(&plot, Style::Wireframe, crate::scene::Show::DEFAULT, &Tokens::get(false), Some(s));
            (scene.lines.len(), scene.tris.len())
        };
        let whole = edges(&s);
        s.execute("results.isosurface", &json!({"step": "Load"})).unwrap();
        let kept = edges(&s);
        assert!(0 < kept.0 && kept.0 < whole.0, "{kept:?} of {whole:?}");
        assert_eq!((kept.1, whole.1), (0, 0), "no faces");
        // A section along the bar: its cap ends at the iso-surface as well, whatever cuts it.
        let cap = |s: &mut Session, show: bool| {
            s.execute("results.isosurface", &json!({"step": "Load", "show": show})).unwrap();
            let plot = plot_at(s, &DisplayMesh::from_model(&s.model), Some(FRAMES / 2)).unwrap();
            let scene = scene(&plot, Style::Wireframe, crate::scene::Show::DEFAULT, &Tokens::get(false), Some(s));
            scene.tris.iter().map(|t| 0.5 * (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]).len()).sum::<f64>()
        };
        s.execute("view.section", &json!({"plane": "y"})).unwrap();
        let (all, part) = (cap(&mut s, false), cap(&mut s, true));
        assert!(0.0 < part && part < 0.95 * all, "{part} of {all}");
    }

    /// A 2D finite-volume channel (4 m × 2 m × 0.1 m, `divisions` hexes, inflow `left` 1 m/s, outflow `right`, no-slip
    /// `bottom`/`top`), solved on the CPU with vorticity shown.
    pub(crate) fn solved_fv_channel(divisions: [usize; 3]) -> Session {
        use fieldcraft_model::{Fluid, Material, Procedure, Step, steps::FluidFv};
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s.model
            .add_material("Air", Material { density: Some(1.2), fluid: Some(Fluid::Newtonian { viscosity: 1.8e-5 }), ..Material::default() })
            .unwrap();
        let corners = [[0., 0., 0.], [4., 0., 0.], [4., 2., 0.], [0., 2., 0.], [0., 0., 0.1], [4., 0., 0.1], [4., 2., 0.1], [0., 2., 0.1]];
        s.execute(
            "mesh.block",
            &json!({"body": "Wake", "kind": "hex8", "corners": corners, "divisions": divisions,
                    "faces": {"1": "front", "2": "back", "3": "bottom", "4": "right", "5": "top", "6": "left"}}),
        )
        .unwrap();
        let face = |f: &str| json!({"body": "Wake", "face": f});
        s.execute(
            "model.fluid_region.create",
            &json!({"name": "Wake", "material": "Air", "boundaries": [
                {"faces": [face("left")], "condition": {"type": "inflow", "velocity": [1.0, 0.0, 0.0]}},
                {"faces": [face("right")], "condition": {"type": "outflow", "pressure": 0}}]}),
        )
        .unwrap();
        let flow = FluidFv {
            domain: "Wake".into(),
            end_time: 1.0,
            time_step: None,
            frames: 10,
            frames_from: None,
            ramp: None,
            reference: None,
            probes: vec![],
            vorticity_range: None,
        };
        s.model.add_step(Step::new("Flow", Procedure::FluidFv(flow)), None).unwrap();
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        s.execute("results.contour", &json!({"field": "vorticity"})).unwrap();
        s
    }

    /// The vorticity of a solved finite-volume channel reaches the viewport as bands: a contour with a range, more than
    /// one colour drawn.
    #[test]
    fn fv_vorticity_contour_is_banded() {
        let s = solved_fv_channel([8, 4, 1]);
        let base = DisplayMesh::from_model(&s.model);
        let p = plot(&s, &base, &[], None, &prepare(&s, &base, Pick::default(), &[]).unwrap()).unwrap();
        let c = p.contour.as_ref().expect("a vorticity contour");
        assert!(c.min.1 < c.max.1 && c.bands.min < c.bands.max, "range {:?}..{:?}", c.min, c.max);
        let scene = scene(&p, Style::Shaded, crate::scene::Show::DEFAULT, &Tokens::get(false), Some(&s));
        let colours: std::collections::BTreeSet<_> = scene.tris.iter().map(|t| (t.color.0, t.color.1, t.color.2)).collect();
        assert!(colours.len() > 1, "one colour drawn: the plain mesh");
    }

    /// A finite-volume step's slice replaces the faces of its cells: every face drawn lies on the plane, in the legend's
    /// bands; hidden, the mesh is back.
    #[test]
    fn a_finite_volume_slice_replaces_the_faces_of_its_cells() {
        let mut s = solved_fv_channel([8, 4, 2]);
        let base = DisplayMesh::from_model(&s.model);
        let drawn = |s: &Session| {
            let p = plot(s, &base, &[], None, &prepare(s, &base, Pick::default(), &[]).unwrap()).unwrap();
            scene(&p, Style::ShadedEdges, crate::scene::Show::DEFAULT, &Tokens::get(false), Some(s))
        };
        s.execute("results.slice", &json!({"axis": "x", "position": 1.3})).unwrap();
        let cut = drawn(&s);
        assert!(!cut.tris.is_empty() && cut.tris.iter().flat_map(|t| t.p).all(|p| (p.x - 1.3).abs() < 1e-12));
        // A section cuts the slice too: what it keeps lies on one side of it.
        let middle = base.bounds.center().y;
        let spans = |c: &Scene| {
            c.tris
                .iter()
                .flat_map(|t| t.p)
                .filter(|p| (p.x - 1.3).abs() < 1e-12)
                .fold((false, false), |(a, b), p| (a || p.y < middle - 1e-9, b || p.y > middle + 1e-9))
        };
        assert_eq!(spans(&cut), (true, true));
        s.execute("results.streamlines", &json!({"count": 8})).unwrap();
        // And the streamlines, seeded on both sides of it.
        let width = fieldcraft_engine::flow::STREAMLINE_WIDTH;
        let sides = |c: &Scene| {
            let ends = c.lines.iter().filter(|l| l.width == width).flat_map(|l| [l.a.y, l.b.y]);
            ends.fold((false, false), |(a, b), y| (a || y < middle - 1e-9, b || y > middle + 1e-9))
        };
        assert_eq!(sides(&drawn(&s)), (true, true));
        s.execute("view.section", &json!({"plane": "y", "at": middle})).unwrap();
        let cut_through = drawn(&s);
        let (below, above) = spans(&cut_through);
        assert!(below != above, "both sides of the section are drawn");
        assert_eq!(sides(&cut_through), (below, above), "the streamlines are cut as the slice is");
        s.execute("results.streamlines", &json!({"show": false})).unwrap();
        s.execute("view.section", &json!({"off": true})).unwrap();
        s.execute("results.slice", &json!({"axis": "none"})).unwrap();
        let whole = drawn(&s);
        assert!(whole.tris.iter().flat_map(|t| t.p).any(|p| p.x == 0.0) && whole.lines.len() > cut.lines.len());
    }

    /// A finite-volume contour's automatic range leaves out the wall layer and the legend names its extremes; a range that
    /// holds them names none.
    #[test]
    fn a_finite_volume_contour_range_leaves_out_the_wall_layer() {
        let mut s = solved_fv_channel([8, 8, 1]);
        let base = DisplayMesh::from_model(&s.model);
        let p = plot(&s, &base, &[], None, &prepare(&s, &base, Pick::default(), &[]).unwrap()).unwrap();
        let c = p.contour.as_ref().unwrap();
        let (lo, hi) = c.wall.expect("the no-slip walls' shear lies beyond the interior's range");
        assert!(lo < c.bands.min || hi > c.bands.max, "{:?} against {}..{}", c.wall, c.bands.min, c.bands.max);
        assert!(c.min.1 <= lo && hi <= c.max.1, "the wall extremes are the field's own");
        s.execute("results.contour", &json!({"field": "vorticity", "range": {"min": c.min.1 - 1.0, "max": c.max.1 + 1.0}})).unwrap();
        let p = plot(&s, &base, &[], None, &prepare(&s, &base, Pick::default(), &[]).unwrap()).unwrap();
        assert_eq!(p.contour.as_ref().unwrap().wall, None);
    }

    /// The cylinder-wake sample's solve records its wall layer: the cells along the cylinder, whose nodes a contour's
    /// automatic range leaves out.
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
    fn the_sample_solve_records_its_wall_layer() {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cylinder-wake"})).unwrap();
        s.execute("model.step.edit", &json!({"name": "Flow", "procedure": {"type": "fluid_fv", "domain": "Wake", "end_time": 1e-3}})).unwrap();
        s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        let (_, result, _) = shown(&s).unwrap();
        let Kind::FluidFv(f) = result.kind() else { panic!("a finite-volume result") };
        let wall = fieldcraft_engine::fv::fields::wall_nodes(&s.model, f);
        assert!(
            !f.wall_cells.is_empty() && !wall.is_empty() && wall.len() < f.nodes.len(),
            "{} wall cells, {} wall nodes",
            f.wall_cells.len(),
            wall.len()
        );
    }

    /// The label of the node at `xyz`, given in millimetres (the model is in metres).
    pub(crate) fn node_at(s: &Session, xyz: [f64; 3]) -> u32 {
        let at = fieldcraft_engine::units::geometry_point(xyz);
        *s.model.nodes().iter().find(|(_, n)| n.xyz == at).unwrap().0
    }

    /// A point given in millimetres, in the scene's metres.
    pub(crate) fn mm(xyz: [f64; 3]) -> Vec3 {
        Vec3::from(fieldcraft_engine::units::geometry_point(xyz))
    }

    #[test]
    fn the_deformed_shape_moves_by_the_scaled_displacement() {
        let mut s = solved_cantilever();
        let base = DisplayMesh::from_model(&s.model);
        s.execute("results.clear", &json!({})).unwrap();
        assert!(plot_at(&s, &base, None).is_none(), "nothing shown after results.clear");
        s.execute("results.deformed", &json!({"scale": 2.0})).unwrap();
        let p = plot_at(&s, &base, None).unwrap();
        assert_eq!(p.scale, 2.0);
        // A tip corner moves twice its displacement.
        let tip = node_at(&s, [100.0, 0.0, 0.0]);
        let Kind::Static(r) = p.result.kind() else { panic!("a static result") };
        let u = r.displacement[r.nodes.binary_search(&tip).unwrap()];
        let at = p.node_position(tip).unwrap();
        assert!((at.z - 2.0 * u[2]).abs() < 1e-15 && u[2] < -0.2e-3, "{at:?} {u:?}");
        // Automatic: the largest displacement is a tenth of the model's size.
        s.execute("results.deformed", &json!({"scale": "auto"})).unwrap();
        let p = plot_at(&s, &base, None).unwrap();
        let largest = r.displacement.iter().map(|v| magnitude(*v)).fold(0.0, f64::max);
        let auto = AUTO_FRACTION * base.bounds.diagonal() / largest;
        assert!((p.scale / auto - 1.0).abs() < 1e-12, "{}", p.scale);
        // Undeformed, the plot still knows the scale ticking Deformed would draw (#325).
        s.execute("results.deformed", &json!({"show": false})).unwrap();
        let p = plot_at(&s, &base, None).unwrap();
        assert_eq!(p.display.tris, base.tris);
        assert!((p.scale / auto - 1.0).abs() < 1e-12, "{}", p.scale);
    }

    #[test]
    fn contours_colour_known_nodes_with_their_band() {
        let mut s = solved_cantilever();
        s.execute("results.contour", &json!({"field": "displacement_z", "bands": 4})).unwrap();
        s.execute("results.deformed", &json!({"show": false})).unwrap();
        let base = DisplayMesh::from_model(&s.model);
        let p = plot_at(&s, &base, None).unwrap();
        let legend = p.contour.clone().unwrap();
        // The tip moves most (lowest band), the clamped root not at all (highest band).
        assert!(legend.min.1 < -0.2 && legend.max.1.abs() < 1e-12, "{legend:?}");
        let t = Tokens::dark();
        let scene = scene(&p, Style::Shaded, crate::scene::Show::DEFAULT, &t, None);
        let stops = t.contour_stops();
        let (low, high) = (band_color(&stops, 0, 4), band_color(&stops, 3, 4));
        // Faces whose corners are all near the root are in the top band; near the tip, the bottom.
        // (The scene is in metres: the beam runs from x = 0 to 0.1.)
        let root_end = scene.tris.iter().filter(|tri| tri.p.iter().all(|q| q.x < 0.0005)).map(|tri| tri.color).collect::<Vec<_>>();
        assert!(!root_end.is_empty() && root_end.iter().all(|c| *c == high), "{root_end:?}");
        let tip_end = scene.tris.iter().filter(|tri| tri.p.iter().all(|q| q.x > 0.0995)).map(|tri| tri.color).collect::<Vec<_>>();
        assert!(!tip_end.is_empty() && tip_end.iter().all(|c| *c == low), "{tip_end:?}");
        // Every band appears, and the pieces still cover the faces (more triangles than before).
        for k in 0..4 {
            assert!(scene.tris.iter().any(|tri| tri.color == band_color(&stops, k, 4)), "band {k}");
        }
        assert!(scene.tris.len() > base.tris.len());
        // Hiding the mesh hides the element edges, not the contours (#317).
        let hidden = super::scene(&p, Style::ShadedEdges, crate::scene::Show { mesh: false, ..crate::scene::Show::DEFAULT }, &t, None);
        assert_eq!(hidden.tris, scene.tris);
        assert!(hidden.lines.iter().all(|l| l.color != rgb(t.mesh_edge)), "no element edges");
    }

    /// A 20 × 10 × 10 mm block of the open design, hanging from its end in gravity, with no mesh.
    pub(crate) fn hanging_block() -> Session {
        let recipe = r#"{"commands": [
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [20, 0], [20, 10], [0, 10]], "closed": true}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 10, "body_name": "Block"}}
        ]}"#;
        static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let n = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-grid-{}-{n}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("block.solidcraft");
        std::fs::write(&path, fieldcraft_geometry::script_design(recipe).unwrap()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let shape = s.design.as_deref().unwrap().body("Block").unwrap();
        let end = shape.faces().iter().find(|f| shape.face_centre(&f.name).unwrap()[0].abs() < 1e-6).unwrap().name.clone();
        s.run_script(&json!([
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Block"}]}},
            {"command": "model.set.create", "params": {"name": "end", "geometry": [{"body": "Block", "face": end}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}},
            {"command": "model.section.create", "params": {"name": "Solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "end"}}},
            {"command": "model.load.create", "params": {"name": "Weight", "type": "gravity", "acceleration": [0, 0, -9810]}},
            {"command": "model.step.create", "params": {"name": "Hang", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Weight"]}},
        ]))
        .unwrap();
        s
    }

    /// A grid solve's result is drawn on the surface it was sampled on, not on the model's mesh.
    #[test]
    fn a_grid_result_is_drawn_on_its_own_surface() {
        let mut s = hanging_block();
        s.execute("solve.static.grid", &json!({"cell_size": 5, "degree": 2, "max_dofs": 4000})).unwrap();
        s.execute("results.contour", &json!({"step": "Hang", "field": "von_mises"})).unwrap();
        s.execute("results.deformed", &json!({"show": false})).unwrap();
        let (base, _) = fieldcraft_engine::view::display(&s);
        let (result, _) = s.latest_result("Hang").unwrap();
        let surface = result.grid().unwrap().display.clone();
        let p = plot_at(&s, &base, None).unwrap();
        assert!(!surface.tris.is_empty() && p.display.tris == surface.tris);
        let legend = p.contour.clone().unwrap();
        assert!(legend.max.1 > legend.min.1, "{legend:?}");
        let scene = scene(&p, Style::Shaded, crate::scene::Show::DEFAULT, &Tokens::light(), None);
        assert!(scene.tris.len() >= surface.tris.len());
        // Deformed, the free end sags: by a tenth of the block's size at the automatic scale.
        s.execute("results.deformed", &json!({"show": true, "scale": "auto"})).unwrap();
        let p = plot_at(&s, &base, None).unwrap();
        let sag = AUTO_FRACTION * surface.bounds.diagonal();
        assert!(p.display.bounds.min.z < surface.bounds.min.z - 0.5 * sag, "{:?}", p.display.bounds);
        // With its body hidden, nothing of it is drawn: the model is shown.
        s.execute("view.hide", &json!({"items": [{"kind": "body", "name": "Block"}]})).unwrap();
        assert!(prepare(&s, &base, Pick::default(), &["Block"]).is_none());
        assert!(plot(&s, &base, &["Block"], None, &Prepared::default()).is_none());
    }

    /// A 40 × 30 × 10 mm plate in a tank of 5 mm cells, a liquid flowing past it along x, solved.
    fn plate_in_a_tank(thermal: bool) -> Session {
        use fieldcraft_geometry::sample::{Plate, plate_design};
        // A folder of its own per call: tests run in parallel, and one removing a shared folder
        // took the design from under another's `geometry.open`.
        static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let n = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-flow-{}-{n}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("plate.solidcraft");
        std::fs::write(&path, plate_design(&Plate::default()).unwrap()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let mut script = json!([
            {"command": "model.material.create", "params": {"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Tank", "material": "Water", "min": [-20, -20, -20], "max": [60, 50, 30], "spacing": 5, "obstacles": ["Body1"],
                "faces": {"x_min": {"type": "velocity", "velocity": [10, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}}}},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Tank", "steps": 60, "frames": 2}}},
        ]);
        if thermal {
            script[0]["params"]["thermal"] = json!({"conductivity": 1.0, "specific_heat": 1e8});
            let faces: Vec<_> = s.design.as_ref().unwrap().bodies[0]
                .faces()
                .iter()
                .map(|f| {
                    json!({
                        "face": {"body": "Body1", "face": f.name}, "condition": {"type": "temperature", "value": 60.0}
                    })
                })
                .collect();
            script[1]["params"]["thermal"] =
                json!({"initial_temperature": 20.0, "surfaces": faces, "faces": {"x_min": {"type": "temperature", "value": 20.0}}});
        }
        s.run_script(&script).unwrap();
        if thermal {
            s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        }
        s.execute("solve.fluid", &json!({})).unwrap();
        s
    }

    /// After a fluid solve the part stays drawn and the flow is drawn through it: velocity on a
    /// slice and on the part, with its legend, and streamlines (#193).
    #[test]
    fn a_fluid_step_keeps_the_part_and_draws_the_flow() {
        let mut s = plate_in_a_tank(false);
        let (base, _) = fieldcraft_engine::view::display(&s);
        assert!(!base.surface_tris.is_empty());
        let p = plot_at(&s, &base, None).unwrap();
        assert!(p.is_fluid() && p.flow.is_some());
        assert_eq!(p.display.surface_tris, base.surface_tris, "the part stays");
        let legend = p.contour.clone().unwrap();
        assert!(legend.field == Field::Velocity && legend.max.1 > legend.min.1, "{legend:?}");
        let at = p.extreme_position(legend.max.0).unwrap();
        assert!(at.x > -20.0 && at.x < 60.0, "{at:?}");
        assert_eq!(p.frame().map(|(k, _, n)| (k, n)), Some((2, 3)));
        let t = Tokens::light();
        let scene = scene(&p, Style::ShadedEdges, crate::scene::Show::DEFAULT, &t, None);
        assert!(scene.tris.len() > base.surface_tris.len(), "the slice is drawn");
        assert!(!scene.lines.is_empty(), "streamlines and the part's edges are drawn");
        // Pressure on the slice; the first frame. This plate_in_a_tank fixture sets no initial
        // velocity, so it starts at rest (unlike the flow-past sample's uniform inlet field).
        s.execute("results.slice", &json!({"field": "pressure", "frame": 0})).unwrap();
        let p = plot_at(&s, &base, None).unwrap();
        assert_eq!((p.contour.as_ref().map(|c| c.field), p.pick.frame), (Some(Field::Pressure), Some(0)));
    }

    /// Animating a fluid step plays its frames: the clock maps across the frames once per cycle,
    /// and results.animate turns it on without deforming the part (the flow start-up transient).
    #[test]
    fn a_fluid_step_animates_its_frames() {
        let mut s = plate_in_a_tank(false);
        let (base, _) = fieldcraft_engine::view::display(&s);
        s.execute("results.animate", &json!({})).unwrap();
        let view = s.results_view.as_ref().unwrap();
        let result = s.latest_result(&view.step).unwrap().0;
        assert!(view.animate && !view.deformed, "fluid animates its frames, not a deformation");
        // The animation clock runs even though the fluid step does not deform.
        assert_eq!(frame(view, result, 0.0), Some(0));
        assert_eq!(frame(view, result, PERIOD * 0.5), Some(FRAMES / 2));
        // The clock maps across the three frames: the plate_in_a_tank field, which starts at rest
        // (the fixture sets no initial velocity, unlike the flow-past sample), then the settled flow.
        let n = plot_at(&s, &base, None).unwrap().frame().unwrap().2;
        assert_eq!(n, 3);
        assert_eq!(plot_at(&s, &base, Some(0)).unwrap().pick.frame, Some(0));
        assert_eq!(plot_at(&s, &base, Some(FRAMES - 1)).unwrap().pick.frame, Some(n - 1));
    }

    #[test]
    fn heated_flow_fields_have_units_colours_and_face_markers() {
        let mut s = plate_in_a_tank(true);
        let (base, _) = fieldcraft_engine::view::display(&s);
        s.execute("results.slice", &json!({"field": "temperature"})).unwrap();
        let p = plot_at(&s, &base, None).unwrap();
        assert_eq!(p.contour.as_ref().unwrap().field, Field::Temperature);
        assert_eq!(Field::Temperature.title(&p.result, &p.units), "Temperature [°C]");
        assert!(Field::available(&p.result).any(|f| f == Field::Temperature));
        assert!(p.contour.as_ref().unwrap().max.1 > 20.0);
        let last = p.frame().unwrap().2 - 1;
        s.execute("results.frame", &json!({"frame": 0})).unwrap();
        let at_rest = plot_at(&s, &base, None).unwrap();
        let c = at_rest.contour.as_ref().unwrap();
        let cells = &at_rest.flow.as_ref().unwrap().contour.as_ref().unwrap().values;
        // The cells are coloured from SI (20 °C), the legend in the display units.
        assert!(cells.iter().filter(|t| t.is_finite()).all(|t| *t == 293.15), "the frame selector changes the temperature shown");
        // The faces are held at 60 °C from the start: the legend's maximum is a face, at a point on it.
        assert_eq!(c.max.1, 60.0);
        assert!(at_rest.extreme_position(c.max.0).is_some());
        s.execute("results.frame", &json!({"frame": last})).unwrap();
        s.execute("results.surface", &json!({"field": "wall_heat_flux"})).unwrap();
        let p = plot_at(&s, &base, None).unwrap();
        let c = p.contour.as_ref().unwrap();
        assert_eq!(c.field, Field::WallHeatFlux);
        assert_eq!(c.field.unit(&p.result, &p.units).as_deref(), Some("mW/mm²"));
        assert!(c.min.1 < 0.0, "hot wall gives heat to fluid");
        assert!(p.extreme_position(c.min.0).is_some());
        assert!(p.flow.as_ref().unwrap().slice.is_none());
        for t in [Tokens::light(), Tokens::dark()] {
            let scene = scene(&p, Style::ShadedEdges, crate::scene::Show::DEFAULT, &t, None);
            assert_eq!(scene.tris.len(), base.surface_tris.len());
            assert!(scene.tris.windows(2).any(|t| t[0].color != t[1].color));
        }
        s.execute("results.frame", &json!({"frame": 0})).unwrap();
        assert!(plot_at(&s, &base, None).unwrap().contour.is_none());
    }

    #[test]
    fn factor_of_safety_does_not_change_with_deformation_animation() {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        s.execute("model.material.strength", &json!({"name": "Steel", "yield": "235 MPa"})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s.execute("results.contour", &json!({"step": "Load", "field": "safety_factor"})).unwrap();
        s.execute("results.animate", &json!({})).unwrap();
        let base = DisplayMesh::from_model(&s.model);
        let a = plot_at(&s, &base, Some(0)).unwrap().contour.unwrap();
        let b = plot_at(&s, &base, Some(FRAMES / 2)).unwrap().contour.unwrap();
        assert_eq!(a.min, b.min);
        assert_eq!(a.max, b.max);
        assert_eq!(a.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), b.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>());
    }

    /// The fatigue fields assess the step's load under its fatigue assessment: the animation's
    /// swing does not scale them (a safety factor of 1.5 read 0.75 halfway), nor stretch their
    /// colour scale to zero. A life infinite at every node (below the endurance limit everywhere)
    /// is still drawn, in the top band.
    #[test]
    fn fatigue_fields_do_not_change_with_deformation_animation() {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let data = |endurance: f64| json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": 1000, "exponent": -0.1}, "endurance_limit": endurance}});
        s.execute("model.material.fatigue", &data(50.0)).unwrap();
        s.execute(
            "model.fatigue.set",
            &json!({"step": "Load", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "none"}),
        )
        .unwrap();
        s.execute("results.animate", &json!({})).unwrap();
        let base = DisplayMesh::from_model(&s.model);
        for field in ["fatigue_safety_factor", "fatigue_log_life", "fatigue_damage"] {
            s.execute("results.contour", &json!({"step": "Load", "field": field})).unwrap();
            let a = plot_at(&s, &base, Some(0)).unwrap().contour.unwrap();
            let b = plot_at(&s, &base, Some(FRAMES / 2)).unwrap().contour.unwrap();
            assert!(a.min.1.is_finite() && a.max.1 > a.min.1, "{field}: {:?} {:?}", a.min, a.max);
            assert_eq!((a.min, a.max), (b.min, b.max), "{field}");
            let bits = |c: &Contour| c.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(&a), bits(&b), "{field}");
            // The colour scale is the field's own range, not stretched to zero as a load's is.
            assert_eq!((a.bands.min, a.bands.max), (a.min.1, a.max.1), "{field}");
        }
        // Below the endurance limit everywhere: every life infinite, drawn in the top band.
        s.execute("model.material.fatigue", &data(500.0)).unwrap();
        s.execute("results.contour", &json!({"step": "Load", "field": "fatigue_log_life", "bands": 6})).unwrap();
        let c = plot_at(&s, &base, Some(0)).unwrap().contour.unwrap();
        assert!(c.values.iter().filter(|v| !v.is_nan()).all(|v| *v == f64::INFINITY) && c.values.contains(&f64::INFINITY));
        assert_eq!((c.min.1, c.max.1), (f64::INFINITY, f64::INFINITY), "no finite legend range");
        assert_eq!(c.bands.band(f64::INFINITY), Some(5));
    }

    /// The cantilever solved, with fatigue data (endurance limit 50 MPa) and a steady-state-free cycle from zero to its
    /// load read with Smith-Watson-Topper: a finite life (and safety factor) where the stress is tensile, an infinite
    /// one where it is not.
    fn mixed_fatigue_cantilever() -> Session {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let curve = json!({"curve": {"type": "basquin", "coefficient": 1000, "exponent": -0.1}, "endurance_limit": 50});
        s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": curve})).unwrap();
        let loading = json!({"type": "constant_amplitude", "max": 1, "min": 0});
        s.execute("model.fatigue.set", &json!({"step": "Load", "loading": loading, "measure": "signed_von_mises", "mean_stress": "swt"})).unwrap();
        s
    }

    /// A fatigue contour with a finite life (or safety factor) next to an infinite one is drawn with finite geometry, the
    /// infinite nodes in the top band, while the values the probe reads stay infinite.
    #[test]
    fn a_mixed_finite_and_infinite_fatigue_field_is_drawn_with_finite_geometry() {
        let mut s = mixed_fatigue_cantilever();
        let base = DisplayMesh::from_model(&s.model);
        for field in ["fatigue_log_life", "fatigue_safety_factor"] {
            s.execute("results.contour", &json!({"step": "Load", "field": field, "bands": 6})).unwrap();
            let p = plot_at(&s, &base, None).unwrap();
            let c = p.contour.clone().unwrap();
            assert!(c.values.contains(&f64::INFINITY) && c.values.iter().any(|v| v.is_finite()), "{field}");
            assert!(c.min.1.is_finite() && c.max.1.is_finite(), "{field}: the legend's range is the finite one");
            let nodes = p.result.nodes();
            for label in nodes.iter().copied().filter(|l| c.at(nodes, *l) == f64::INFINITY) {
                assert_eq!(c.bands.band(c.drawn_at(nodes, label)), Some(5), "{field}: node {label} in the top band");
                assert!(c.drawn_at(nodes, label).is_finite());
            }
            let t = Tokens::light();
            let scene = scene(&p, Style::Shaded, crate::scene::Show::DEFAULT, &t, None);
            assert!(scene.tris.iter().all(|t| t.p.iter().all(|q| q.x.is_finite() && q.y.is_finite() && q.z.is_finite())), "{field}: NaN geometry");
            let top = band_color(&t.contour_stops(), 5, 6);
            assert!(scene.tris.iter().any(|q| q.color == top), "{field}: something is in the top band");
        }
    }

    /// A solve-affecting edit (a section given another material) leaves the stored stresses behind the model's
    /// definitions: a fatigue contour is withheld (the plot says it is unavailable) as the safety factor is, and
    /// an edit of the assessment alone, which keeps the solve current, still redraws.
    #[test]
    fn a_fatigue_contour_is_withheld_while_the_solve_is_stale() {
        let mut s = mixed_fatigue_cantilever();
        let base = DisplayMesh::from_model(&s.model);
        let prepared = |s: &Session| {
            let bodies: Vec<&str> = s.design.iter().flat_map(|d| &d.bodies).map(|b| b.name.as_str()).collect();
            let (view, result, _) = shown(s).unwrap();
            prepare(s, &base, pick(view, result, None), &bodies).unwrap()
        };
        s.execute("results.contour", &json!({"step": "Load", "field": "fatigue_log_life"})).unwrap();
        assert!(prepared(&s).contour.is_some() && !prepared(&s).unavailable);
        let loading = json!({"type": "constant_amplitude", "max": 1, "min": 0});
        s.execute("model.fatigue.set", &json!({"step": "Load", "loading": loading, "measure": "signed_von_mises", "mean_stress": "none"})).unwrap();
        assert!(s.latest_result("Load").unwrap().1, "the assessment keeps the solve current");
        assert!(prepared(&s).contour.is_some(), "it redraws");
        s.run_script(&json!([
            {"command": "model.material.create", "params": {"name": "Alt", "elastic": {"type": "isotropic", "young": 100000, "poisson": 0.3}, "density": 7.85e-9}},
            {"command": "model.material.fatigue", "params": {"name": "Alt", "fatigue": {"curve": {"type": "basquin", "coefficient": 1000, "exponent": -0.1}, "endurance_limit": 50}}},
            {"command": "model.section.edit", "params": {"name": "Beam", "set": "beam", "material": "Alt", "kind": {"type": "solid"}}},
        ]))
        .unwrap();
        assert!(!s.latest_result("Load").unwrap().1, "the solve is stale");
        let p = prepared(&s);
        assert!(p.contour.is_none() && p.unavailable, "withheld");
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        assert!(prepared(&s).contour.is_some());
    }

    #[test]
    fn modes_swing_and_static_steps_grow_when_animated() {
        let mut s = solved_cantilever();
        s.execute("results.modes", &json!({"mode": 1})).unwrap();
        s.execute("results.animate", &json!({})).unwrap();
        let base = DisplayMesh::from_model(&s.model);
        let view = s.results_view.clone().unwrap();
        let result = s.latest_result(&view.step).unwrap().0;
        assert_eq!(frame(&view, result, 0.0), Some(0));
        assert_eq!(frame(&view, result, PERIOD * 0.25), Some(FRAMES / 4));
        assert_eq!(frame(&view, result, PERIOD * 1.25), Some(FRAMES / 4));
        // Animate on but Deformed off, and not a fluid step: nothing to animate, so it stays still.
        let mut still = view.clone();
        still.deformed = false;
        still.contour = None;
        assert_eq!(frame(&still, result, PERIOD * 0.25), None);
        assert!((swing(result, Some(FRAMES / 4)) - 1.0).abs() < 1e-12);
        assert!((swing(result, Some(3 * FRAMES / 4)) + 1.0).abs() < 1e-12);
        // At frame 0 a mode is undeformed; a quarter cycle later fully deformed.
        let p0 = plot_at(&s, &base, Some(0)).unwrap();
        let p1 = plot_at(&s, &base, Some(FRAMES / 4)).unwrap();
        assert_eq!(p0.display.tris, base.tris);
        assert_ne!(p1.display.tris, base.tris);
        assert_eq!(p1.mode().map(|(m, _)| m), Some(1));
        s.execute("results.deformed", &json!({"step": "Load"})).unwrap();
        let (_, bend, _) = shown(&s).unwrap();
        assert_eq!(swing(bend, Some(0)), 0.0);
        assert!((swing(bend, Some(FRAMES / 2)) - 1.0).abs() < 1e-12);
        assert_eq!(swing(bend, None), 1.0);
    }

    /// A buckling step's result is a result of its own (#174), drawn as a mode is (it swings when
    /// animated) and listed by its load factor, not by a frequency.
    #[test]
    fn a_buckling_mode_swings_and_is_listed_by_its_load_factor() {
        let mut s = Session::default();
        s.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "Beam", "set": "beam", "material": "Steel", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.load.create", "params": {"name": "Squeeze", "type": "force", "target": {"set": "tip"}, "vector": [-1000, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Buckle", "procedure": {"type": "buckle", "modes": 2}, "boundary_conditions": ["Clamp"], "loads": ["Squeeze"]}},
        ])).unwrap();
        s.execute("solve.buckle", &json!({"step": "Buckle"})).unwrap();
        s.execute("results.modes", &json!({"step": "Buckle", "mode": 1})).unwrap();
        s.execute("results.animate", &json!({})).unwrap();
        let base = DisplayMesh::from_model(&s.model);
        let view = s.results_view.clone().unwrap();
        let result = s.latest_result(&view.step).unwrap().0;
        assert!(matches!(result.kind(), Kind::Buckling(_)));
        assert!(view.deformed);
        assert_eq!(frame(&view, result, PERIOD * 0.25), Some(FRAMES / 4));
        assert!((swing(result, Some(FRAMES / 4)) - 1.0).abs() < 1e-12);
        let p0 = plot_at(&s, &base, Some(0)).unwrap();
        let p1 = plot_at(&s, &base, Some(FRAMES / 4)).unwrap();
        assert_eq!(p0.display.tris, base.tris);
        assert_ne!(p1.display.tris, base.tris);
        let (mode, label) = p1.mode().unwrap();
        assert_eq!(mode, 1);
        assert!(label.starts_with("λ = "), "{label}");
    }

    #[test]
    fn animated_mode_components_reverse_but_magnitudes_and_temperatures_do_not() {
        let mut s = solved_cantilever();
        s.execute("results.modes", &json!({"mode": 1})).unwrap();
        s.execute("results.animate", &json!({})).unwrap();
        let base = DisplayMesh::from_model(&s.model);
        for field in ["displacement", "displacement_z"] {
            s.execute("results.contour", &json!({"field": field})).unwrap();
            let positive = plot_at(&s, &base, Some(FRAMES / 4)).unwrap();
            let negative = plot_at(&s, &base, Some(3 * FRAMES / 4)).unwrap();
            let (a, b) = (positive.contour.unwrap(), negative.contour.unwrap());
            assert_eq!(a.bands, b.bands, "fixed scale through both halves of a mode");
            for (a, b) in a.values.iter().zip(&b.values) {
                assert_eq!(*a, if field == "displacement" { *b } else { -*b });
            }
            assert_eq!((a.min, a.max), if field == "displacement" { (b.min, b.max) } else { ((b.max.0, -b.max.1), (b.min.0, -b.min.1)) });
        }
        // Absolute temperatures are not a proportional displacement/stress field. Even in
        // a coupled linear step, animating the mechanical display must not cool 35 °C to 0 °C.
        s.execute("results.contour", &json!({"step": "Load", "field": "von_mises"})).unwrap();
        s.execute("results.animate", &json!({})).unwrap();
        let mut prepared = prepare(&s, &base, Pick::default(), &[]).unwrap();
        let values = vec![35.0; shown(&s).unwrap().1.nodes().len()];
        prepared.contour = Some(Arc::new(Contour {
            field: Field::Temperature,
            bands: Bands::new(20.0, 50.0, 6),
            min: (1, 35.0),
            max: (1, 35.0),
            values,
            wall: None,
        }));
        let p = plot(&s, &base, &[], Some(0), &prepared).unwrap();
        assert!(Arc::ptr_eq(p.contour.as_ref().unwrap(), prepared.contour.as_ref().unwrap()));
        let mut view = shown(&s).unwrap().0.clone();
        for step in ["Load", "Modes"] {
            let result = s.latest_result(step).unwrap().0;
            view.contour = Some(Field::Temperature);
            view.deformed = true;
            assert_eq!(frame(&view, result, PERIOD * 0.25), Some(FRAMES / 4), "geometry still moves under an invariant contour");
            view.deformed = false;
            assert_eq!(frame(&view, result, PERIOD * 0.25), None, "an invariant contour alone does not animate");
        }
    }

    #[test]
    fn numbers_read_well() {
        assert_eq!(number(0.0), "0");
        // An unstressed node's factor of safety is infinite, not missing.
        assert_eq!(number(f64::INFINITY), "∞");
        assert_eq!(number_in(f64::INFINITY, f64::INFINITY), "∞");
        assert_eq!(number(f64::NEG_INFINITY), "-∞");
        assert_eq!(number(f64::NAN), "—");
        assert_eq!(number(1.23456), "1.235");
        assert_eq!(number(-4.024), "-4.024");
        assert_eq!(number(123.456), "123.5");
        assert_eq!(number(1.5e-6), "1.500e-6");
        assert_eq!(number(2.5e7), "2.500e7");
        assert_eq!(number(f64::NAN), "—");
        assert_eq!(number(123_456.7), "123,457");
        assert_eq!(number(-4_321.06), "-4,321");
        assert_eq!(number(-0.000_000_4), "-4.000e-7");
        assert_eq!(count(221_850_309), "221,850,309");
        assert_eq!(count(945), "945");
        // Round-off beside larger values is 0.
        assert_eq!(number_in(-3.16e-11, 1000.0), "0");
        assert_eq!(number_in(4.34e-9, 1e5), "0");
        assert_eq!(number_in(0.5, 1000.0), "0.5000");
        assert_eq!(components(&[9.497e-17, -3.463e-14, -0.2415], 0.0), "0, 0, -0.2415");
        assert_eq!(with_unit(number(0.1048), Some("mm")), "0.1048 mm");
    }
}

#[cfg(test)]
mod frequency_tests {
    use super::frequency_text;
    use fieldcraft_engine::results::Quantity;
    use fieldcraft_model::DisplaySystem;
    use fieldcraft_model::units::{AUTO, Preset};

    #[test]
    fn a_frequency_follows_the_display_unit_auto_included() {
        // A fixed unit is kept whatever the value: kHz in mm-kg-ms, so 0.5 Hz is 0.0005 kHz.
        let khz = DisplaySystem::new(Preset::MmKgMs);
        assert_eq!(frequency_text(0.5, &khz), format!("{} kHz", super::number(0.0005)));
        assert_eq!(frequency_text(1637.0, &DisplaySystem::default()), format!("{} Hz", super::number(1637.0)));
        // Auto takes the prefix each value reaches one in.
        let auto = khz.with_override(Quantity::Frequency, AUTO).unwrap();
        for (hz, value, unit) in [(0.5, 0.5, "Hz"), (1637.0, 1.637, "kHz"), (2.9e8, 290.0, "MHz"), (1.6e9, 1.6, "GHz"), (2.5e12, 2.5, "THz")] {
            assert_eq!(frequency_text(hz, &auto), format!("{} {unit}", super::number(value)), "{hz}");
        }
    }
}
