//! The section forces of beams drawn on them: diagrams along the members, the members in the
//! colours of the legend, and the values at the peaks.
//!
//! **Members and signs** are those of the table (`results.beam.diagram`, [`crate::cmd::beam_diagram`]).
//! A bending moment is drawn on the side it pulls on: M_y towards +z where it is positive, M_z
//! towards −y. The other quantities are drawn towards the section's +z (V_y: +y) where they are
//! positive. The axes are those along the member, whichever way its elements are numbered.
//!
//! **Size.** The largest magnitude is drawn [`DEFAULT_SIZE`] of the model's size, as the automatic
//! deformation scale draws the largest displacement; [`BeamView::size`] changes it.
//!
//! **Colours.** Bands from the smallest to the largest value with 0 always among them, split
//! exactly along their boundaries on the drawn curve, which follows a parabola in
//! [`CURVE`] pieces and meets its peak.

use std::sync::{Arc, Mutex};

use fieldcraft_fem::beam_stress::{Fibre, Fibres};
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{DisplaySystem, Model};
use fieldcraft_render::contour::{Bands, banded, clip};
use fieldcraft_render::{Aabb3, DisplayMesh, DisplayTri, Rgb, Scene, SceneLabel, SceneLine, SceneTri, Vec3};
use fieldcraft_solver::{BeamResult, StaticResult};
use serde::{Deserialize, Serialize};

use crate::cmd::beam_diagram::{Cuts, Part, members};
use crate::cmd::beam_stress::{Assessed, BEYOND, LEFT_OUT, STATIONS, assessed, notes, shear_note};
use crate::{EngineError, Result, Session};

/// The largest value's height as a share of the model's size: the automatic deformation scale's.
pub const DEFAULT_SIZE: f64 = 0.1;
/// The sizes `results.beam.show` takes.
pub const SIZES: std::ops::RangeInclusive<f64> = 0.01..=1.0;
/// Pieces a curved diagram is drawn in per element.
const CURVE: usize = 16;
/// How far from straight a piece of a coloured surface may be, as a share of a band, and how
/// often a triangle is split into four for it.
const STRAIGHT: f64 = 1.0 / 16.0;
const SPLITS: u32 = 5;
/// Most pieces the coloured sections are split into altogether, about: past it each side is split less often.
const PIECES: usize = 2_000_000;
/// Sides of sections one thread colours at a time.
const BLOCK: usize = 512;
/// Most elements drawn: more is a picture of nothing, and slow.
pub const MAX_BEAMS: usize = 20_000;
/// Most labels drawn, those of the largest values.
pub const MAX_LABELS: usize = 40;
/// A value below this share of the largest is round-off: it gets no label.
const ROUND_OFF: f64 = 1e-9; // unit-factors: relative to the largest value
/// Magnitudes a label writes as plain decimals.
const PLAIN: std::ops::Range<f64> = 1e-3..1e6; // unit-factors: magnitudes of a written number
/// Line widths, in points: the diagram's outline and a member drawn as a line.
const OUTLINE: f64 = 1.5;
const MEMBER: f64 = 5.0;

/// A section force of a beam.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BeamQuantity {
    #[serde(rename = "N")]
    N,
    #[serde(rename = "V_y")]
    Vy,
    #[serde(rename = "V_z")]
    Vz,
    #[serde(rename = "T")]
    T,
    #[serde(rename = "M_y")]
    My,
    #[serde(rename = "M_z")]
    Mz,
    /// The normal stress from N, M_y and M_z on the sections' surfaces ([`crate::cmd::beam_stress`]).
    #[serde(rename = "stress")]
    Stress,
    /// Von Mises' stress from all six section forces, on the sections' surfaces.
    #[serde(rename = "von_mises")]
    VonMises,
    /// Von Mises' stress over the yield strength: at its largest, one over the safety factor.
    #[serde(rename = "utilisation")]
    Utilisation,
}

impl BeamQuantity {
    /// The stresses, then the section forces they come from.
    pub const ALL: [BeamQuantity; 9] = [Self::VonMises, Self::Stress, Self::Utilisation, Self::N, Self::Vy, Self::Vz, Self::T, Self::My, Self::Mz];

    /// Whether it is a stress of the sections, drawn on the members only, and not a section force.
    pub fn is_stress(self) -> bool {
        matches!(self, Self::Stress | Self::VonMises | Self::Utilisation)
    }

    /// Whether it is von Mises' stress, or follows from it: never negative, with shear and torsion in it.
    pub fn is_equivalent(self) -> bool {
        matches!(self, Self::VonMises | Self::Utilisation)
    }

    pub fn id(self) -> &'static str {
        match self {
            Self::N => "N",
            Self::Vy => "V_y",
            Self::Vz => "V_z",
            Self::T => "T",
            Self::My => "M_y",
            Self::Mz => "M_z",
            Self::Stress => "stress",
            Self::VonMises => "von_mises",
            Self::Utilisation => "utilisation",
        }
    }

    pub fn parse(id: &str) -> Option<BeamQuantity> {
        Self::ALL.into_iter().find(|q| q.id() == id)
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::N => "Axial force N",
            Self::Vy => "Shear force V_y",
            Self::Vz => "Shear force V_z",
            Self::T => "Torque T",
            Self::My => "Bending moment M_y",
            Self::Mz => "Bending moment M_z",
            Self::Stress => "Normal stress",
            Self::VonMises => "Von Mises stress",
            Self::Utilisation => "Von Mises stress / yield",
        }
    }

    /// The sign convention in short lines, with where the diagram is drawn when `diagram`.
    pub fn convention(self, diagram: bool) -> Vec<&'static str> {
        let sign: &[&str] = match self {
            Self::N => &["Positive: tension"],
            Self::Vy => &["Positive: along +y on the cut", "facing along the member"],
            Self::Vz => &["Positive: along +z on the cut", "facing along the member"],
            Self::T => &["Positive: right-hand turn on the cut", "facing along the member"],
            Self::My => &["Positive: pulls on the section's +z side"],
            Self::Mz => &["Positive: pulls on the section's -y side"],
            Self::Stress => &["From axial force and bending", "Positive: tension"],
            Self::VonMises => &["From axial force, bending, shear and torsion"],
            Self::Utilisation => &["From axial force, bending, shear and torsion", "Yield is reached at 1"],
        };
        let drawn = match self {
            Self::My | Self::Mz => "Drawn on the tension side",
            Self::Vy => "Drawn towards the section's +y",
            _ => "Drawn towards the section's +z",
        };
        sign.iter().copied().chain((diagram && !self.is_stress()).then_some(drawn)).collect()
    }

    fn index(self) -> usize {
        self as usize
    }

    /// What it is measured in; `None` for a ratio.
    pub fn quantity(self) -> Option<Quantity> {
        match self {
            Self::N | Self::Vy | Self::Vz => Some(Quantity::Force),
            Self::T | Self::My | Self::Mz => Some(Quantity::Moment),
            Self::Stress | Self::VonMises => Some(Quantity::Pressure),
            Self::Utilisation => None,
        }
    }

    /// `v` in `units`.
    fn shown(self, v: f64, units: &DisplaySystem) -> Result<f64> {
        self.quantity().map_or(Ok(v), |q| units.express(q, v).map_err(|e| EngineError::Params(e.to_string())))
    }

    /// Where a positive value is drawn, in the section's axes (x, y, z).
    fn side(self, [_, y, z]: [[f64; 3]; 3]) -> Vec3 {
        match self {
            Self::Vy => Vec3::from(y),
            Self::Mz => -Vec3::from(y),
            _ => Vec3::from(z),
        }
    }
}

/// What `results.beam.show` shows.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BeamView {
    pub quantity: BeamQuantity,
    /// Only this set's beams; every beam without one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub set: Option<String>,
    /// Draw the diagrams.
    pub diagram: bool,
    /// Colour the members.
    pub members: bool,
    /// Write the peak values.
    pub labels: bool,
    /// The largest value's height as a share of the model's size.
    pub size: f64,
}

impl BeamView {
    /// Von Mises' stress on every beam's section: a stress's first look.
    pub fn von_mises() -> BeamView {
        BeamView { quantity: BeamQuantity::VonMises, set: None, diagram: true, members: false, labels: true, size: DEFAULT_SIZE }
    }
}

/// One element's part of a diagram, read along its member.
#[derive(Clone, Debug, PartialEq)]
struct Curve {
    element: u32,
    /// Its nodes along the member: two ends, and a three-node beam's middle one between them.
    nodes: Vec<u32>,
    /// Where a positive value is drawn.
    side: Vec3,
    /// The value at fractions 0..=1 of the way, straight between them (a stress: the largest in
    /// the section).
    samples: Vec<(f64, f64)>,
    stress: Option<Surface>,
}

/// The stress on an element's section, whose value differs round it.
#[derive(Clone, Debug, PartialEq)]
struct Surface {
    fibres: Fibres,
    cuts: Cuts,
    /// Von Mises' stress, not the normal one.
    equivalent: bool,
    /// Shown units per Pa (over the yield strength, for a utilisation).
    unit: f64,
    /// The animated share of the load: 1 for the solved one.
    load: f64,
    /// At each sample: the smallest value, and where the largest and the smallest are from the
    /// axis.
    low: Vec<f64>,
    places: Vec<[Vec3; 2]>,
}

impl Surface {
    /// The shown stress at the fraction `t` and the offset `from` the axis.
    fn at(&self, t: f64, from: Vec3) -> f64 {
        self.load * self.solved(t, from)
    }

    /// [`Surface::at`] under the solved load.
    fn solved(&self, t: f64, from: Vec3) -> f64 {
        let [_, y, z] = self.cuts.axes(t).map(Vec3::from);
        let forces = self.cuts.along(t);
        let at = if self.equivalent { Fibres::von_mises } else { Fibres::at };
        self.unit * at(&self.fibres, forces, from.dot(y), from.dot(z))
    }
}

/// A value and where it is: at the fraction `t` along `element`, nearest to `node`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    pub value: f64,
    pub element: u32,
    pub node: u32,
    curve: usize,
    t: f64,
    /// From the axis to where a stress acts.
    from: Vec3,
}

/// The diagrams of a static step, ready to draw. Values are in the display units.
#[derive(Clone, Debug, PartialEq)]
pub struct BeamPlot {
    pub view: BeamView,
    pub unit: String,
    pub bands: Bands,
    pub min: Peak,
    pub max: Peak,
    /// The labelled values, the largest magnitude first.
    pub peaks: Vec<Peak>,
    /// What a stress leaves out: said wherever it is shown.
    pub notes: Vec<String>,
    /// The least yield strength over a von Mises stress.
    pub safety_factor: Option<f64>,
    curves: Vec<Curve>,
    kept: Kept,
}

/// The coloured sections' pieces under the solved load, shared by a plot's [`BeamPlot::scaled`] copies: an animation
/// splits them once, then only moves and recolours them. They are no part of what the plot says.
#[derive(Clone, Debug, Default)]
struct Kept(Arc<Mutex<Option<Arc<Pieces>>>>);

impl PartialEq for Kept {
    fn eq(&self, _: &Kept) -> bool {
        true
    }
}

/// How the sides of bent beams are split for their colours, and the stresses there.
#[derive(Debug)]
struct Pieces {
    /// What they were split for: each side's element and its corners' places ([`fieldcraft_render::BentBeams::tris`]), and the width
    /// of a colour band.
    elements: Vec<u32>,
    sides: Vec<[(f64, Vec3); 3]>,
    interval: f64,
    /// The pieces of each side, in blocks of [`BLOCK`] sides.
    blocks: Vec<Vec<Vec<Piece>>>,
}

impl Pieces {
    fn are_of(&self, drawn: &DisplayMesh, sides: &[[(f64, Vec3); 3]], interval: f64) -> bool {
        self.interval == interval && self.sides == sides && self.elements.iter().copied().eq(drawn.beam_tris.iter().map(|t| t.element))
    }

    fn of(&self, side: usize) -> Option<&[Piece]> {
        self.blocks.get(side / BLOCK)?.get(side % BLOCK).map(Vec::as_slice)
    }
}

/// A piece of a side: how far its corners are along the side's first and last edge, from the corner they share, and the stresses
/// there under the solved load.
#[derive(Clone, Copy, Debug)]
struct Piece {
    at: [[f32; 2]; 3],
    solved: [f64; 3],
}

impl Piece {
    /// Its corners on the side drawn at `p`.
    fn on(&self, [a, b, c]: [Vec3; 3]) -> [Vec3; 3] {
        self.at.map(|[u, v]| a + (b - a) * f64::from(u) + (c - a) * f64::from(v))
    }
}

impl BeamPlot {
    /// The diagrams of `view` for `r`, a result of `s`, with `bands` colour bands: of the beams that are not hidden. A
    /// stress takes the sections and materials of the model as it is, so it needs a result solved on that.
    pub fn new(s: &Session, r: &StaticResult, view: &BeamView, bands: u32, units: &DisplaySystem) -> Result<BeamPlot> {
        let model = &s.model;
        if view.quantity.is_stress() && !s.latest_result(&r.step).is_some_and(|(_, current)| current) {
            return Err(EngineError::Params("the stress in beams requires a current static result; solve again".into()));
        }
        let hidden = s.hidden_elements();
        let mut beams: Vec<&BeamResult> = match &view.set {
            None => r.beams.iter().collect(),
            Some(name) => {
                let within: std::collections::BTreeSet<u32> = model.resolve_set(name)?.elements.into_iter().collect();
                r.beams.iter().filter(|b| within.contains(&b.label)).collect()
            }
        };
        // With every one hidden the legend stays as it is with them shown.
        if beams.iter().any(|b| !hidden.contains(&b.label)) {
            beams.retain(|b| !hidden.contains(&b.label));
        }
        if beams.len() > MAX_BEAMS {
            return Err(EngineError::invalid("set", format!("{} beams are more than the {MAX_BEAMS} drawn at once: name a set", beams.len())));
        }
        let stress = view.quantity.is_stress();
        let sections = if stress { assessed(model)? } else { Default::default() };
        let members = members(model, &beams)?;
        let mut notes = if stress {
            let parts: Vec<_> = members.iter().flatten().collect();
            notes(model, &r.beams, &parts, &sections, view.quantity.is_equivalent(), view.quantity == BeamQuantity::Utilisation)?
        } else {
            Vec::new()
        };
        let (mut curves, mut peaks) = (Vec::new(), Vec::new());
        let (mut min, mut max): (Option<Peak>, Option<Peak>) = (None, None);
        for member in &members {
            let first = curves.len();
            for part in member {
                curves.extend(if stress {
                    stress_curve(model, part, view.quantity, &sections, units)?
                } else {
                    Some(curve(model, part, view.quantity, units)?)
                });
            }
            let (lo, hi) = extremes(curves.get(first..).unwrap_or_default(), first);
            let (Some(lo), Some(hi)) = (lo, hi) else { continue };
            if min.is_none_or(|m| lo.value < m.value) {
                min = Some(lo);
            }
            if max.is_none_or(|m| hi.value > m.value) {
                max = Some(hi);
            }
            // Of a von Mises stress only the largest matters.
            let lo = if view.quantity.is_equivalent() { hi } else { lo };
            peaks.extend(labelled(lo, hi, curves.get(first..).unwrap_or_default(), first));
        }
        let (Some(min), Some(max)) = (min, max) else {
            if !notes.is_empty() {
                return Err(EngineError::Params(format!("no beam has a {}: {}", view.quantity.label().to_lowercase(), notes.join("; "))));
            }
            return Err(EngineError::Params(match &view.set {
                Some(name) => format!("set `{name}` has no beams with section forces"),
                None => format!("step `{}` has no beams with section forces", r.step),
            }));
        };
        let largest = min.value.abs().max(max.value.abs());
        peaks.retain(|p| p.value.abs() > ROUND_OFF * largest);
        peaks.sort_by(|a, b| b.value.abs().total_cmp(&a.value.abs()));
        // Members that meet carry one moment to each other: said once. A value in the middle of a member is its own.
        let at_end = |p: &Peak| p.t == 0.0 || p.t == 1.0;
        let mut said: Vec<Peak> = Vec::new();
        for p in peaks {
            if said.len() < MAX_LABELS
                && !said.iter().any(|q| {
                    q.node == p.node && at_end(q) && at_end(&p) && q.from == p.from && (q.value.abs() - p.value.abs()).abs() <= ROUND_OFF * largest
                })
            {
                said.push(p);
            }
        }
        let bands = Bands::new(min.value.min(0.0), max.value.max(0.0), bands);
        let unit = view.quantity.quantity().map_or(String::new(), |q| units.symbol(q).to_string());
        let safety_factor = (view.quantity == BeamQuantity::Utilisation).then(|| 1.0 / max.value);
        if view.quantity.is_equivalent() {
            notes.insert(0, BEYOND.to_string());
        } else if stress {
            notes.splice(0..0, std::iter::once(LEFT_OUT.to_string()).chain(shear_note(model, &beams, &sections)?));
        }
        Ok(BeamPlot { view: view.clone(), unit, bands, min, max, peaks: said, notes, safety_factor, curves, kept: Kept::default() })
    }

    /// The von Mises stress of a result's beams beside a contour of the other elements'; `None` when no beam has one.
    pub fn beside(s: &Session, r: &StaticResult, bands: u32, units: &DisplaySystem) -> Option<BeamPlot> {
        if r.beams.is_empty() {
            return None;
        }
        BeamPlot::new(s, r, &BeamView::von_mises(), bands, units).ok()
    }

    /// The same diagrams with the legend `view` gives: a stress's over its range, where one is set, and smooth or in bands.
    pub fn in_view(mut self, view: &crate::results::ResultsView, units: &DisplaySystem) -> BeamPlot {
        if self.view.quantity.is_stress() && (view.range_min.is_some() || view.range_max.is_some()) {
            let quantity = self.view.quantity.quantity();
            let shown = |v: f64| quantity.map_or(v, |q| crate::results::shown(q, v, units));
            self.bands = Bands::clamped(self.bands.min, self.bands.max, view.range_min.map(shown), view.range_max.map(shown), self.bands.count);
        }
        self.with_smooth(view.smooth)
    }

    /// The same diagrams with their colours running into each other where `smooth`.
    pub fn with_smooth(mut self, smooth: bool) -> BeamPlot {
        if smooth {
            self.bands = self.bands.smoothed();
        }
        self
    }

    /// The same diagrams times `factor`, in the same bands (a proportional load, animated). A utilisation assesses the
    /// solved load, as the safety factor beside it, and stays.
    pub fn scaled(&self, factor: f64) -> BeamPlot {
        let mut out = self.clone();
        if self.view.quantity == BeamQuantity::Utilisation {
            return out;
        }
        for c in &mut out.curves {
            for (_, v) in &mut c.samples {
                *v *= factor;
            }
            if let Some(s) = &mut c.stress {
                s.load *= factor;
                s.low.iter_mut().for_each(|v| *v *= factor);
            }
        }
        for p in [&mut out.min, &mut out.max].into_iter().chain(&mut out.peaks) {
            p.value *= factor;
        }
        out
    }

    /// Whether the curves are drawn: a stress has none.
    fn diagram(&self) -> bool {
        self.view.diagram && !self.view.quantity.is_stress()
    }

    /// The model length one unit of value is drawn with, in a model of `extent`. It follows the
    /// solved values' range, so an animated diagram grows.
    fn height(&self, extent: f64) -> f64 {
        let largest = self.bands.min.abs().max(self.bands.max.abs());
        if largest > 0.0 && extent.is_finite() { self.view.size * extent / largest } else { 0.0 }
    }

    /// The point at `t` along `curve` as `drawn`, and the diagram's edge over it for `value`.
    fn at(curve: &Curve, drawn: &DisplayMesh, t: f64, value: f64, height: f64) -> Option<[Vec3; 2]> {
        if let Some((first, axis)) = drawn.bent.as_ref().and_then(|b| b.axes.get(&curve.element)) {
            let own = if curve.nodes.first() == Some(first) { t } else { 1.0 - t };
            let k = axis.partition_point(|(s, ..)| *s < own).clamp(1, axis.len().checked_sub(1)?);
            let (&(s0, a, _), &(s1, b, _)) = (axis.get(k - 1)?, axis.get(k)?);
            let p = a + (b - a) * ((own - s0) / (s1 - s0)).clamp(0.0, 1.0);
            return Some([p, p + curve.side * (value * height)]);
        }
        let base = match *curve.nodes.as_slice() {
            [a, b] => (drawn.node_position(a)?, drawn.node_position(b)?, t),
            // Drawn as two straight halves.
            [a, m, _] if t <= 0.5 => (drawn.node_position(a)?, drawn.node_position(m)?, 2.0 * t),
            [_, m, b] => (drawn.node_position(m)?, drawn.node_position(b)?, 2.0 * t - 1.0),
            _ => return None,
        };
        let p = base.0 + (base.1 - base.0) * base.2;
        Some([p, p + curve.side * (value * height)])
    }

    /// The samples of `curve`, with one at each point its bent axis is drawn through.
    fn samples(curve: &Curve, drawn: &DisplayMesh) -> Vec<(f64, f64)> {
        let mut out = curve.samples.clone();
        let Some((first, axis)) = drawn.bent.as_ref().and_then(|b| b.axes.get(&curve.element)) else { return out };
        let own = |s: f64| if curve.nodes.first() == Some(first) { s } else { 1.0 - s };
        for w in curve.samples.windows(2) {
            let [(t0, v0), (t1, v1)] = *w else { continue };
            out.extend(axis.iter().map(|(s, ..)| own(*s)).filter(|t| t0 < *t && *t < t1).map(|t| (t, v0 + (v1 - v0) * (t - t0) / (t1 - t0))));
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        out
    }

    /// Where `peak`'s label goes: the diagram's edge, or the member without one.
    pub fn position(&self, peak: &Peak, drawn: &DisplayMesh, extent: f64) -> Option<Vec3> {
        let height = if self.diagram() { self.height(extent) } else { 0.0 };
        let curve = self.curves.get(peak.curve)?;
        // A stress's place turns with the section.
        let turn = drawn.bent.as_ref().and_then(|b| b.axes.get(&curve.element)).and_then(|(first, axis)| {
            let own = if curve.nodes.first() == Some(first) { peak.t } else { 1.0 - peak.t };
            axis.iter().min_by(|a, b| (a.0 - own).abs().total_cmp(&(b.0 - own).abs())).map(|(_, _, turn)| *turn)
        });
        let from = peak.from + turn.unwrap_or(Vec3::ZERO).cross(peak.from);
        Self::at(curve, drawn, peak.t, peak.value, height).map(|[_, tip]| tip + from)
    }

    /// The box around the diagrams as [`Self::draw`] draws them.
    pub fn bounds(&self, drawn: &DisplayMesh, extent: f64) -> Aabb3 {
        let mut bounds = Aabb3::EMPTY;
        let height = if self.diagram() { self.height(extent) } else { 0.0 };
        for c in &self.curves {
            for p in Self::samples(c, drawn).iter().filter_map(|(t, v)| Self::at(c, drawn, *t, *v, height)).flatten() {
                bounds.add(p);
            }
        }
        bounds
    }

    /// Draw into `scene`, which [`crate::view::build`] has just made of `drawn`, a model of size
    /// `extent`, in `style`: the members in their bands' colours, or in the grey of no value (their own
    /// colour could be read as one of the legend's), and the diagrams outlined in `edge`. With
    /// diagrams the members are drawn as their axes: the curves start there, and a section around
    /// it would hide the small values.
    /// Returns the box around the diagrams.
    pub fn draw(
        &self,
        scene: &mut Scene,
        drawn: &DisplayMesh,
        style: crate::view::Style,
        extent: f64,
        color: &(impl Fn(Option<u32>) -> Rgb + Sync),
        edge: Rgb,
    ) -> Aabb3 {
        if self.diagram() {
            crate::view::drop_beam_sections(scene, drawn, style);
        }
        self.color_members(scene, drawn, color);
        let mut bounds = Aabb3::EMPTY;
        if !self.diagram() {
            return bounds;
        }
        let height = self.height(extent);
        for c in &self.curves {
            let points: Vec<([Vec3; 2], f64)> =
                crossed(&Self::samples(c, drawn)).iter().filter_map(|(t, v)| Some((Self::at(c, drawn, *t, *v, height)?, *v))).collect();
            for ([base, tip], _) in &points {
                bounds.add(*base);
                bounds.add(*tip);
            }
            for w in points.windows(2) {
                let [([a, ta], va), ([b, tb], vb)] = w else { continue };
                let normal = (*b - *a).cross(c.side).normalized().unwrap_or(Vec3::Z);
                banded([*a, *b, *tb], [*va, *vb, *vb], normal, &self.bands, color, &mut scene.tris);
                banded([*a, *tb, *ta], [*va, *vb, *va], normal, &self.bands, color, &mut scene.tris);
                scene.lines.push(SceneLine { a: *ta, b: *tb, color: edge, width: OUTLINE });
            }
            for ([base, tip], _) in points.first().into_iter().chain(points.last()) {
                scene.lines.push(SceneLine { a: *base, b: *tip, color: edge, width: OUTLINE });
            }
        }
        bounds
    }

    /// The labels of the peaks, each its value as `text` writes it.
    pub fn labels(&self, drawn: &DisplayMesh, extent: f64, color: Rgb, text: impl Fn(f64) -> String) -> Vec<SceneLabel> {
        let shown = if self.view.labels { self.peaks.as_slice() } else { &[] };
        shown.iter().filter_map(|p| Some(SceneLabel { p: self.position(p, drawn, extent)?, text: text(p.value), color })).collect()
    }

    /// The members' extruded sections and lines in their bands' colours, or grey. A shaded scene's
    /// triangles start with the drawn element faces, then the beams' sections; its lines end
    /// with the line elements.
    fn color_members(&self, scene: &mut Scene, drawn: &DisplayMesh, color: &(impl Fn(Option<u32>) -> Rgb + Sync)) {
        let faces = drawn.tris.iter().filter(|t| !t.wire).count();
        let end = faces + drawn.beam_tris.len();
        let sections = !self.diagram() && scene.tris.len() >= end && !drawn.beam_tris.is_empty();
        if sections {
            scene.tris.splice(faces..end, self.sections(drawn, &self.bands, color));
        }
        let Some(first) = scene.lines.len().checked_sub(drawn.lines.len()) else { return };
        let own = scene.lines.split_off(first);
        self.axes(drawn, |i| own.get(i).copied(), sections, &self.bands, color, &mut scene.lines);
    }

    /// The curves of the members to colour, by element.
    fn colored(&self) -> std::collections::HashMap<u32, &Curve> {
        let colored = if self.view.members || self.view.quantity.is_stress() { self.curves.as_slice() } else { &[] };
        colored.iter().map(|c| (c.element, c)).collect()
    }

    /// The members' extruded sections as `drawn`, in the colours of `bands`, or grey.
    pub(crate) fn sections(&self, drawn: &DisplayMesh, bands: &Bands, color: &(impl Fn(Option<u32>) -> Rgb + Sync)) -> Vec<SceneTri> {
        let at = self.colored();
        let fraction = |c: &Curve, n: u32| {
            let k = c.nodes.iter().position(|m| *m == n)?;
            Some(k as f64 / (c.nodes.len().max(2) - 1) as f64)
        };
        // On a bent beam each piece says where it lies, from the element's first node.
        let bent = drawn.bent.as_ref();
        let along = |c: &Curve, own: f64| {
            let (first, _) = bent?.axes.get(&c.element)?;
            Some(if c.nodes.first() == Some(first) { own } else { 1.0 - own })
        };
        let splits = splits(drawn.beam_tris.len());
        let interval = bands.legend().level(1) - bands.min;
        // The curve a side belongs to and its corners' fractions along it.
        let place = |i: usize, tri: &DisplayTri| {
            let c: &Curve = at.get(&tri.element)?;
            let [a, b, d] = match bent.and_then(|b| b.tris.get(i)) {
                Some(on) => on.map(|(own, _)| along(c, own)),
                None => tri.nodes.map(|n| fraction(c, n)),
            };
            Some((c, [a?, b?, d?]))
        };
        let blocks = drawn.beam_tris.len().div_ceil(BLOCK);
        let block = |b: usize| (b * BLOCK..).zip(drawn.beam_tris.iter().skip(b * BLOCK).take(BLOCK));
        // Under another share of the load the pieces stay straight enough: an animation's are split once.
        let split_once = |sides: &[[(f64, Vec3); 3]]| {
            let pieces_of = |i: usize, tri: &DisplayTri| {
                let mut pieces = Vec::new();
                if let Some(((c, t), on)) = place(i, tri).zip(sides.get(i))
                    && let Some(s) = &c.stress
                {
                    let [a, b, d] = on.map(|(_, from)| from);
                    let corners = [(Vec3::ZERO, t[0], a), (Vec3::X, t[1], b), (Vec3::Y, t[2], d)].map(|(p, t, from)| Corner { p, t, from });
                    let value = |c: &Corner| s.solved(c.t, c.from);
                    split(corners, &value, interval, splits, &mut |corners| {
                        pieces.push(Piece { at: corners.map(|c| [c.p.x as f32, c.p.y as f32]), solved: corners.map(|c| value(&c)) });
                    });
                }
                pieces
            };
            Pieces {
                elements: drawn.beam_tris.iter().map(|t| t.element).collect(),
                sides: sides.to_vec(),
                interval,
                blocks: fieldcraft_parallel::map(blocks, |b| block(b).map(|(i, tri)| pieces_of(i, tri)).collect()),
            }
        };
        let animated = self.curves.iter().any(|c| c.stress.as_ref().is_some_and(|s| s.load != 1.0));
        let kept = bent.and_then(|bent| {
            let mut kept = self.kept.0.lock().ok()?;
            if !kept.as_ref().is_some_and(|k| k.are_of(drawn, &bent.tris, interval)) {
                *kept = animated.then(|| Arc::new(split_once(&bent.tris)));
            }
            kept.clone()
        });
        let colored = fieldcraft_parallel::map(blocks, |b| {
            let mut out = Vec::with_capacity(BLOCK);
            for (i, tri) in block(b) {
                let Some((c, t)) = place(i, tri) else {
                    out.push(SceneTri::flat(tri.p, tri.normal, color(None)));
                    continue;
                };
                // A stress varies along the member and round the section.
                if let Some(s) = &c.stress {
                    if let Some(pieces) = kept.as_ref().and_then(|k| k.of(i)) {
                        for piece in pieces {
                            banded(piece.on(tri.p), piece.solved.map(|v| s.load * v), tri.normal, bands, color, &mut out);
                        }
                        continue;
                    }
                    // Where a corner is in the undeformed section.
                    let from = |k: usize| match bent.and_then(|b| b.tris.get(i)) {
                        Some(on) => on[k].1,
                        None => Self::at(c, drawn, t[k], 0.0, 0.0).map_or(Vec3::ZERO, |[axis, _]| tri.p[k] - axis),
                    };
                    let corners = [0, 1, 2].map(|k| Corner { p: tri.p[k], t: t[k], from: from(k) });
                    let value = |c: &Corner| s.at(c.t, c.from);
                    split(corners, &value, interval, splits, &mut |corners| {
                        banded(corners.map(|c| c.p), corners.map(|c| value(&c)), tri.normal, bands, color, &mut out);
                    });
                    continue;
                }
                for w in c.samples.windows(2) {
                    let [(t0, v0), (t1, v1)] = *w else { continue };
                    let corners: Vec<(Vec3, f64)> = tri.p.into_iter().zip(t).collect();
                    let piece = clip(&clip(&corners, t0, true), t1, false);
                    let value = |t: f64| v0 + (v1 - v0) * (t - t0) / (t1 - t0);
                    for k in 1..piece.len().saturating_sub(1) {
                        if let (Some(&(a, ta)), Some(&(b, tb)), Some(&(d, td))) = (piece.first(), piece.get(k), piece.get(k + 1)) {
                            banded([a, b, d], [value(ta), value(tb), value(td)], tri.normal, bands, color, &mut out);
                        }
                    }
                }
            }
            out
        });
        colored.into_iter().flatten().collect()
    }

    /// The members' axes among the line elements `drawn`, in the colours of `bands`, or grey. `own` is how each line
    /// is drawn without them, as the other line elements stay; `None` leaves it out. With the `sections` drawn, a
    /// member whose section carries its stress has no line: the line's colour is the largest of the section, and
    /// it would show through a web whose stress is another.
    pub(crate) fn axes(
        &self,
        drawn: &DisplayMesh,
        own: impl Fn(usize) -> Option<SceneLine>,
        sections: bool,
        bands: &Bands,
        color: &(impl Fn(Option<u32>) -> Rgb + Sync),
        out: &mut Vec<SceneLine>,
    ) {
        let at = self.colored();
        let fraction = |c: &Curve, n: u32| {
            let k = c.nodes.iter().position(|m| *m == n)?;
            Some(k as f64 / (c.nodes.len().max(2) - 1) as f64)
        };
        let bent = drawn.bent.as_ref();
        let along = |c: &Curve, own: f64| {
            let (first, _) = bent?.axes.get(&c.element)?;
            Some(if c.nodes.first() == Some(first) { own } else { 1.0 - own })
        };
        let profiled: std::collections::HashSet<u32> =
            drawn.beam_tris.iter().filter(|_| sections).map(|t| t.element).filter(|e| at.get(e).is_some_and(|c| c.stress.is_some())).collect();
        for (i, line) in drawn.lines.iter().enumerate() {
            let Some(own) = own(i).filter(|_| !profiled.contains(&line.element)) else { continue };
            let ends = at.get(&line.element).and_then(|c| match bent.and_then(|b| b.lines.get(i)) {
                Some(&[from, to]) => Some((*c, along(c, from)?, along(c, to)?)),
                None => Some((*c, fraction(c, line.nodes[0])?, fraction(c, line.nodes[1])?)),
            });
            let Some((c, from, to)) = ends.filter(|(_, from, to)| from != to) else {
                let color = if line.kind.is_beam() { color(None) } else { own.color };
                out.push(SceneLine { color, ..own });
                continue;
            };
            let place = |t: f64| line.a + (line.b - line.a) * ((t - from) / (to - from));
            let (lo, hi) = (from.min(to), from.max(to));
            // A stress as a line shows the larger of its two sides.
            let mut samples = c.samples.clone();
            for ((_, v), low) in samples.iter_mut().zip(c.stress.iter().flat_map(|s| &s.low)) {
                *v = if low.abs() > v.abs() { *low } else { *v };
            }
            for w in samples.windows(2) {
                let [(t0, v0), (t1, v1)] = *w else { continue };
                let (a, b) = (t0.max(lo), t1.min(hi));
                if a >= b {
                    continue;
                }
                let value = |t: f64| v0 + (v1 - v0) * (t - t0) / (t1 - t0);
                // Where the value crosses a band's boundary.
                let mut cuts = vec![a, b];
                if v0 != v1 {
                    cuts.extend(
                        (1..bands.count + u32::from(bands.over))
                            .map(|k| t0 + (bands.level(k) - v0) / (v1 - v0) * (t1 - t0))
                            .filter(|t| a < *t && *t < b),
                    );
                    cuts.sort_by(f64::total_cmp);
                }
                for w in cuts.windows(2) {
                    let [a, b] = *w else { continue };
                    let band = bands.band(value(0.5 * (a + b)));
                    out.push(SceneLine { a: place(a), b: place(b), color: color(band), width: MEMBER });
                }
            }
        }
    }
}

/// A corner of a coloured surface: where it is drawn, its fraction along the member and its place
/// in the section, from the axis.
#[derive(Clone, Copy)]
struct Corner {
    p: Vec3,
    t: f64,
    from: Vec3,
}

/// How often each of `sides` triangles may be split into four within [`PIECES`].
fn splits(sides: usize) -> u32 {
    (1..=SPLITS).rev().find(|n| sides.saturating_mul(4usize.saturating_pow(*n)) <= PIECES).unwrap_or(1)
}

/// Split a triangle of points at fractions along a member until `value` is linear over each piece
/// to a share [`STRAIGHT`] of a colour band (checked at the quarters of its edges), at most `left`
/// times into four.
fn split(corners: [Corner; 3], value: &impl Fn(&Corner) -> f64, band: f64, left: u32, out: &mut impl FnMut([Corner; 3])) {
    let [a, b, c] = corners;
    let middle = |p: Corner, q: Corner| Corner { p: (p.p + q.p) * 0.5, t: 0.5 * (p.t + q.t), from: (p.from + q.from) * 0.5 };
    let straight = |p: Corner, q: Corner| {
        let m = middle(p, q);
        let (from, to) = (value(&p), value(&q));
        [(m, 0.5), (middle(p, m), 0.25), (middle(m, q), 0.75)].iter().all(|(c, t)| (value(c) - from - (to - from) * t).abs() <= STRAIGHT * band)
    };
    if left == 0 || (straight(a, b) && straight(b, c) && straight(c, a)) {
        return out(corners);
    }
    let (ab, bc, ca) = (middle(a, b), middle(b, c), middle(c, a));
    for piece in [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]] {
        split(piece, value, band, left - 1, out);
    }
}

/// One element's curve of `quantity` along its member.
fn curve(model: &Model, part: &Part<'_>, quantity: BeamQuantity, units: &DisplaySystem) -> Result<Curve> {
    let label = part.beam.label;
    let (forces, long, cuts) = (part.forces(), part.length(model)?, part.cuts(model)?);
    let element = model.element(label).ok_or_else(|| EngineError::Params(format!("beam element {label} is no longer in the model")))?;
    let [a, b] = part.ends;
    let c = quantity.index();
    let (nodes, ts) = match element.nodes.get(2) {
        // A three-node beam has its end values: straight between them.
        Some(&middle) => (vec![a, middle, b], vec![0.0, 1.0]),
        None => {
            // The shear whose change bends this moment's line into a parabola.
            let shear = match quantity {
                BeamQuantity::My => Some(2),
                BeamQuantity::Mz => Some(1),
                _ => None,
            };
            let curved = shear.is_some_and(|k| forces.ends[0].get(k) != forces.ends[1].get(k));
            let pieces = if curved || cuts.turn() { CURVE } else { 1 };
            let mut ts: Vec<f64> = (0..=pieces).map(|k| k as f64 / pieces as f64).collect();
            let [peak_y, peak_z] = forces.moment_peaks(long);
            ts.extend(if quantity == BeamQuantity::My { peak_y } else { peak_z }.filter(|_| curved));
            ts.sort_by(f64::total_cmp);
            ts.dedup();
            (vec![a, b], ts)
        }
    };
    let samples = ts
        .into_iter()
        .map(|t| {
            let v = cuts.along(t).get(c).copied().unwrap_or(f64::NAN);
            Ok((t, quantity.shown(v, units)?))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(Curve { element: label, nodes, side: quantity.side(forces.axes[0]), samples, stress: None })
}

/// One element's stress along its member; `None` without an outline or, for the utilisation, a
/// yield strength.
fn stress_curve(
    model: &Model,
    part: &Part<'_>,
    quantity: BeamQuantity,
    sections: &std::collections::BTreeMap<u32, Assessed>,
    units: &DisplaySystem,
) -> Result<Option<Curve>> {
    let label = part.beam.label;
    let Some((own, fibres)) = sections.get(&label).and_then(|a| Some((a, a.fibres.clone()?))) else { return Ok(None) };
    let samples = own.along(model, part, STATIONS)?;
    let [a, b] = part.ends;
    let nodes = match model.element(label).and_then(|e| e.nodes.get(2)) {
        Some(&middle) => vec![a, middle, b],
        None => vec![a, b],
    };
    let cuts = part.cuts(model)?;
    let place = |t: f64, f: &Fibre| {
        let [_, y, z] = cuts.axes(t).map(Vec3::from);
        y * f.y + z * f.z
    };
    let side = quantity.side(part.forces().axes[0]);
    // What a pascal shows as.
    let unit = if quantity == BeamQuantity::Utilisation {
        let Some(strength) = own.strength(part.beam) else { return Ok(None) };
        1.0 / strength
    } else {
        quantity.shown(1.0, units)?
    };
    // The largest and the smallest value in each section.
    let ends = samples
        .iter()
        .map(|s| if quantity.is_equivalent() { s.von_mises } else { Some([s.max, s.min]) }.map(|ends| (s.t, ends)))
        .collect::<Option<Vec<_>>>();
    let Some(ends) = ends else { return Ok(None) };
    let surface = Surface {
        fibres,
        equivalent: quantity.is_equivalent(),
        unit,
        load: 1.0,
        low: ends.iter().map(|(_, [_, least])| unit * least.stress).collect(),
        places: ends.iter().map(|(t, [most, least])| [place(*t, most), place(*t, least)]).collect(),
        cuts,
    };
    let samples = ends.iter().map(|(t, [most, _])| (*t, unit * most.stress)).collect();
    Ok(Some(Curve { element: label, nodes, side, samples, stress: Some(surface) }))
}

/// The smallest and largest value of `curves`, the first of which is number `first`.
fn extremes(curves: &[Curve], first: usize) -> (Option<Peak>, Option<Peak>) {
    let (mut lo, mut hi): (Option<Peak>, Option<Peak>) = (None, None);
    for (k, c) in curves.iter().enumerate() {
        for (i, &(t, value)) in c.samples.iter().enumerate().filter(|(_, (_, v))| v.is_finite()) {
            let near = if t <= 0.5 { c.nodes.first() } else { c.nodes.last() };
            let peak =
                |value: f64, from: Vec3| Peak { value, element: c.element, node: near.copied().unwrap_or_default(), curve: first + k, t, from };
            let (high, low) = match c.stress.as_ref().and_then(|s| Some((s.places.get(i)?, s.low.get(i)?))) {
                Some(([a, b], low)) => (peak(value, *a), peak(*low, *b)),
                None => (peak(value, Vec3::ZERO), peak(value, Vec3::ZERO)),
            };
            if lo.is_none_or(|p| low.value < p.value) {
                lo = Some(low);
            }
            if hi.is_none_or(|p| high.value > p.value) {
                hi = Some(high);
            }
        }
    }
    (lo, hi)
}

/// The values of a member to write: its largest and smallest, or one at the middle of a member
/// whose value does not change.
fn labelled(lo: Peak, hi: Peak, curves: &[Curve], first: usize) -> Vec<Peak> {
    if hi.value - lo.value > ROUND_OFF * hi.value.abs().max(lo.value.abs()) {
        return vec![hi, lo];
    }
    if hi.value != lo.value || curves.iter().flat_map(|c| &c.samples).any(|(_, v)| (v - hi.value).abs() > ROUND_OFF * hi.value.abs()) {
        return vec![hi];
    }
    let k = curves.len() / 2;
    // The middle of the middle element, or the joint of two.
    let t = if curves.len().is_multiple_of(2) { 0.0 } else { 0.5 };
    let node = |c: &Curve| c.nodes.first().copied().unwrap_or(hi.node);
    curves.get(k).map(|c| Peak { element: c.element, node: node(c), curve: first + k, t, ..hi }).into_iter().collect()
}

/// A label's number: four significant figures, as a power of ten from a million up.
pub(crate) fn short(v: f64) -> String {
    if v == 0.0 || PLAIN.contains(&v.abs()) { crate::cmd::render::number(v) } else { format!("{v:.3e}") }
}

/// `samples` with a point where the value passes through zero, so a diagram changes side there.
fn crossed(samples: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(samples.len() + 1);
    for (k, &(t, v)) in samples.iter().enumerate() {
        if let Some(&(t0, v0)) = k.checked_sub(1).and_then(|k| samples.get(k))
            && v0 * v < 0.0
        {
            out.push((t0 + (t - t0) * v0 / (v0 - v), 0.0));
        }
        out.push((t, v));
    }
    out
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use super::*;
    use crate::Session;
    use crate::results::Kind;
    use crate::view::{Palette, Show};

    /// Two bays and two storeys of steel frame in space, 40 beams, their elements numbered both
    /// ways: line loads on the girders, a force along X on the near side.
    fn frame() -> Session {
        let mut label = std::collections::BTreeMap::new();
        let (mut nodes, mut elements) = (Vec::new(), Vec::new());
        let mut line = |a: [i32; 3], b: [i32; 3], pieces: i32| {
            for k in 0..pieces {
                let at = |k: i32| [0, 1, 2].map(|c| a[c] + (b[c] - a[c]) * k / pieces);
                let mut ends = [at(k), at(k + 1)].map(|p| {
                    let next = label.len() + 1;
                    *label.entry(p).or_insert_with(|| {
                        nodes.push(json!({"command": "mesh.node.add", "params": {"label": next, "xyz": p}}));
                        next
                    })
                });
                let e = elements.len() + 1;
                if e.is_multiple_of(3) {
                    ends.reverse();
                }
                elements.push(json!({"command": "mesh.element.add", "params": {"label": e, "kind": "beam2", "nodes": ends}}));
            }
        };
        for x in [0, 5000, 10000] {
            for y in [0, 6000] {
                line([x, y, 0], [x, y, 3500], 1);
                line([x, y, 3500], [x, y, 7000], 1);
            }
        }
        for z in [3500, 7000] {
            for y in [0, 6000] {
                line([0, y, z], [5000, y, z], 2);
                line([5000, y, z], [10000, y, z], 2);
            }
            for x in [0, 5000, 10000] {
                line([x, 0, z], [x, 6000, z], 2);
            }
        }
        let count = elements.len();
        let at = |f: &dyn Fn(&[i32; 3]) -> bool| label.iter().filter(|(p, _)| f(p)).map(|(_, l)| *l).collect::<Vec<_>>();
        let (feet, near) = (at(&|p| p[2] == 0), at(&|p| p[0] == 0 && p[2] > 0 && p[1] % 6000 == 0));
        let section = |name: &str, o: [i32; 3]| json!({"command": "model.section.create", "params": {"name": name, "set": name, "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 150, "height": 300}, "orientation": o}}});
        let script: Vec<Value> = nodes
            .into_iter()
            .chain(elements)
            .chain([
                json!({"command": "model.set.create", "params": {"name": "columns", "elements": (1..=12).collect::<Vec<_>>()}}),
                json!({"command": "model.set.create", "params": {"name": "girders", "elements": (13..=count).collect::<Vec<_>>()}}),
                json!({"command": "model.set.create", "params": {"name": "feet", "nodes": feet}}),
                json!({"command": "model.set.create", "params": {"name": "near", "nodes": near}}),
                json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}}),
                section("columns", [0, 1, 0]),
                section("girders", [-1, 1, 0]),
                json!({"command": "model.boundary_condition.create", "params": {"name": "fix", "type": "fixed", "target": {"set": "feet"}}}),
                json!({"command": "model.load.create", "params": {"name": "floor", "type": "body_force", "set": "girders", "vector": [0, 0, -0.0005]}}),
                json!({"command": "model.load.create", "params": {"name": "wind", "type": "force", "target": {"set": "near"}, "vector": [60000, 5000, 0]}}),
                json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["fix"], "loads": ["floor", "wind"]}}),
            ])
            .collect();
        let mut s = Session::default();
        s.run_script(&Value::Array(script)).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s
    }

    fn end(c: &Curve, mesh: &DisplayMesh, t: f64) -> Vec3 {
        BeamPlot::at(c, mesh, t, 0.0, 0.0).unwrap()[0]
    }

    fn plot(s: &Session) -> BeamPlot {
        let v = s.results_view.as_ref().unwrap();
        let (r, _) = s.latest_result(&v.step).unwrap();
        let Kind::Static(r) = r.kind() else { panic!("static") };
        BeamPlot::new(s, r, v.beams.as_ref().unwrap(), v.bands, s.units()).unwrap()
    }

    /// The model as drawn, its size, and the drawn scene with every band in a colour of its own.
    fn drawn(s: &Session, p: &BeamPlot) -> (DisplayMesh, f64, Scene) {
        let (mesh, _) = crate::view::display(s);
        let size = Show::DEFAULT.extent(&mesh).diagonal();
        let mut scene = crate::view::build(&mesh, s.style, Show::DEFAULT, &Palette::LIGHT);
        p.draw(&mut scene, &mesh, s.style, size, &|b| b.map_or(Rgb(9, 9, 9), |k| Rgb(k as u8, 200, 100)), Rgb(0, 0, 0));
        (mesh, size, scene)
    }

    /// The legend's ends and the labels are the table's: every quantity's smallest and largest
    /// value over all members, those between the nodes of an element included, and each label a
    /// member's own.
    #[test]
    fn the_drawn_peaks_are_the_tables() {
        let mut s = frame();
        let table = s.execute("results.beam.diagram", &json!({"stations": 2})).unwrap();
        let members = table["members"].as_array().unwrap();
        let mut between = 0;
        for q in BeamQuantity::ALL.into_iter().filter(|q| !q.is_stress()) {
            let shown = s.execute("results.beam.show", &json!({"quantity": q.id()})).unwrap();
            let p = plot(&s);
            let ends = |side: &'static str| members.iter().map(move |m| m["extremes"][q.id()][side]["value"].as_f64().unwrap());
            let (lo, hi) = (ends("min").fold(f64::MAX, f64::min), ends("max").fold(f64::MIN, f64::max));
            let near = |a: f64, b: f64| (a - b).abs() <= 1e-9 * lo.abs().max(hi.abs());
            assert!(near(p.min.value, lo) && near(p.max.value, hi), "{}: {:?} {:?}, not {lo} {hi}", q.id(), p.min, p.max);
            assert_eq!(shown["beams"]["range"]["max"]["value"].as_f64(), Some(p.max.value), "{shown}");
            assert!(!p.peaks.is_empty() && p.peaks.len() <= MAX_LABELS);
            for peak in &p.peaks {
                let m = members.iter().find(|m| m["elements"].as_array().unwrap().contains(&json!(peak.element))).unwrap();
                let own = ["min", "max"].map(|side| m["extremes"][q.id()][side]["value"].as_f64().unwrap());
                assert!(own.iter().any(|v| near(*v, peak.value)), "{}: {peak:?}, not one of {own:?}", q.id());
                between += usize::from(peak.t > 0.0 && peak.t < 1.0 && matches!(q, BeamQuantity::My | BeamQuantity::Mz));
            }
        }
        assert!(between > 0, "no moment peaks between nodes: the frame does not test that");
    }

    /// Simply supported, L = 6000 under q = 10 per length in three elements: the curve's lowest
    /// point is q L²/8 at midspan, inside the middle element, a tenth of the model's size below
    /// the beam (where it pulls), and `size` doubles it.
    #[test]
    fn a_sagging_beam_is_drawn_below_with_its_peak_at_midspan() {
        let mut s = Session::default();
        let mut script: Vec<Value> = [0, 1500, 4500, 6000]
            .iter()
            .enumerate()
            .map(|(i, x)| json!({"command": "mesh.node.add", "params": {"label": i + 1, "xyz": [x, 0, 0]}}))
            .collect();
        script.extend((1..4).map(
            |e| json!({"command": "mesh.element.add", "params": {"label": e, "kind": "beam2", "nodes": if e == 2 { [3, 2] } else { [e, e + 1] }}}),
        ));
        script.extend([
            json!({"command": "model.set.create", "params": {"name": "beam", "elements": [1, 2, 3]}}),
            json!({"command": "model.set.create", "params": {"name": "a", "nodes": [1]}}),
            json!({"command": "model.set.create", "params": {"name": "b", "nodes": [4]}}),
            json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}}),
            json!({"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 150, "height": 300}, "orientation": [0, 1, 0]}}}),
            json!({"command": "model.boundary_condition.create", "params": {"name": "pin", "type": "displacement", "target": {"set": "a"}, "values": [0, 0, 0, 0, null, 0]}}),
            json!({"command": "model.boundary_condition.create", "params": {"name": "roll", "type": "displacement", "target": {"set": "b"}, "values": [null, 0, 0, null, null, null]}}),
            json!({"command": "model.load.create", "params": {"name": "q", "type": "body_force", "set": "beam", "vector": [0, 0, -10.0 / 45000.0]}}),
            json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["pin", "roll"], "loads": ["q"]}}),
        ]);
        s.run_script(&Value::Array(script)).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        for size in [DEFAULT_SIZE, 2.0 * DEFAULT_SIZE] {
            s.execute("results.beam.show", &json!({"quantity": "M_y", "size": size, "members": true})).unwrap();
            let p = plot(&s);
            let (mesh, extent, scene) = drawn(&s, &p);
            let [peak] = p.peaks.as_slice() else { panic!("{:?}", p.peaks) };
            assert!((peak.value + 45e6).abs() < 1.0 && peak.element == 2, "{peak:?}");
            let at = p.position(peak, &mesh, extent).unwrap();
            assert!((at - Vec3::new(3.0, 0.0, -size * extent)).len() < 1e-9 * extent, "{at:?}");
            // Nothing is drawn lower, and the outline passes through it.
            let lowest = scene.lines.iter().flat_map(|l| [l.a, l.b]).fold(f64::MAX, |z, p| z.min(p.z));
            assert!((lowest - at.z).abs() < 1e-9 * extent);
            // Every coloured piece, the diagram's and the member's, lies in its value's band.
            let band = |x: f64| p.bands.band(-10.0 * (1e3 * x) * (6000.0 - 1e3 * x) / 2.0).unwrap();
            let mut seen = std::collections::BTreeSet::new();
            for t in scene.tris.iter().filter(|t| t.color.1 == 200) {
                let x = (t.p[0].x + t.p[1].x + t.p[2].x) / 3.0;
                // The parabola's chords stay within 1/256 of an element's rise below it.
                let near = [x - 0.02, x, x + 0.02].map(|x| band(x.clamp(0.0, 6.0)));
                assert!(near.contains(&u32::from(t.color.0)), "at {x}: band {}, not {near:?}", t.color.0);
                seen.insert(t.color.0);
            }
            assert_eq!(seen.len(), p.bands.count as usize);
        }
    }

    /// What is not coloured is grey, never a colour of its own that the legend could have; a set
    /// narrows the beams drawn.
    #[test]
    fn members_without_a_value_are_grey() {
        let mut s = frame();
        s.execute("results.beam.show", &json!({"quantity": "N", "set": "columns", "members": true, "diagram": false})).unwrap();
        let p = plot(&s);
        let (mesh, _, scene) = drawn(&s, &p);
        assert!(p.curves.iter().all(|c| c.element <= 12) && p.curves.len() == 12);
        let own = Palette::LIGHT.element(fieldcraft_model::ElementKind::Beam2);
        assert!(!mesh.beam_tris.is_empty() && scene.tris.iter().all(|t| t.color != own));
        assert!(scene.lines.iter().all(|l| l.color != own));
        assert!(scene.tris.iter().any(|t| t.color == Rgb(9, 9, 9)) && scene.tris.iter().any(|t| t.color.1 == 200));
    }

    /// The stress in colour: the legend's ends and the safety factor are the table's, their labels
    /// sit on the section's surface where the table puts them, and every coloured piece has the
    /// band of N/A + M_y z/I_y − M_z y/I_z where it is. Both views say what is left out.
    #[test]
    fn the_drawn_stress_is_the_tables_and_says_what_is_left_out() {
        let mut s = frame();
        let e = s.execute("results.beam.show", &json!({"quantity": "utilisation"})).unwrap_err().to_string();
        assert!(e.contains("no yield strength for Steel"), "{e}");
        s.execute("model.material.strength", &json!({"name": "Steel", "yield": 235})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let table = s.execute("results.beam.stress", &json!({})).unwrap();
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs();
        let number = |v: &Value| v.as_f64().unwrap();
        let r = s.execute("results.beam.show", &json!({"quantity": "stress"})).unwrap();
        assert_eq!((&r["beams"]["unit"], &r["beams"]["notes"]), (&json!("MPa"), &json!([LEFT_OUT])), "{r}");
        let p = plot(&s);
        let (mesh, size, scene) = drawn(&s, &p);
        for (peak, side) in [(&p.max, "max"), (&p.min, "min")] {
            assert!(near(peak.value, number(&table[side]["value"])), "{peak:?}, not {}", table[side]);
            let at = p.position(peak, &mesh, size).unwrap();
            let xyz = [0, 1, 2].map(|k| 1e-3 * number(&table[side]["xyz"][k]));
            assert!((at - Vec3::from(xyz)).len() < 1e-9 * size, "{at:?}, not {xyz:?}");
        }
        let colored: Vec<_> = scene.tris.iter().filter(|t| t.color.1 == 200).collect();
        let mut checked = 0;
        for t in &colored {
            let middle = (t.p[0] + t.p[1] + t.p[2]) * (1.0 / 3.0);
            // The member it is on: the one whose axis is within the section's half diagonal.
            let on = |c: &&Curve| {
                let [a, b] = [end(c, &mesh, 0.0), end(c, &mesh, 1.0)];
                let along = (middle - a).dot(b - a) / (b - a).dot(b - a);
                (0.0..=1.0).contains(&along) && (middle - a - (b - a) * along).len() < 0.17
            };
            let mut on = p.curves.iter().filter(on);
            // Beside a joint a piece may be near two: skipped.
            let (Some(c), None) = (on.next(), on.next()) else { continue };
            let [a, b] = [end(c, &mesh, 0.0), end(c, &mesh, 1.0)];
            let along = (middle - a).dot(b - a) / (b - a).dot(b - a);
            let want = c.stress.as_ref().unwrap().at(along, middle - a - (b - a) * along);
            let slack = 2.0 * STRAIGHT * (p.bands.level(1) - p.bands.level(0));
            let bands = [want - slack, want, want + slack].map(|v| p.bands.band(v).unwrap());
            assert!(bands.contains(&u32::from(t.color.0)), "{middle:?}: band {}, not {bands:?}", t.color.0);
            checked += 1;
        }
        assert!(checked > colored.len() / 2 && checked > 1000, "{checked} of {}", colored.len());

        let r = s.execute("results.beam.show", &json!({"quantity": "utilisation"})).unwrap();
        let factor = number(&table["safety_factor"]["value"]);
        assert!(near(number(&r["beams"]["safety_factor"]), factor) && near(plot(&s).max.value, 1.0 / factor), "{r}");
        assert_eq!(r["beams"]["notes"], json!([BEYOND]));
        assert_eq!(plot(&s).max.element, table["safety_factor"]["element"]);
        // One label a member, its largest.
        let least = |m: &Value| 1.0 / number(&m["safety_factor"]["value"]);
        let members = table["members"].as_array().unwrap();
        assert!(plot(&s).peaks.len() <= members.len() && plot(&s).peaks.iter().all(|q| members.iter().any(|m| near(q.value, least(m)))));
    }

    /// Von Mises' stress is drawn at every point of the profile, not once a cross-section: each piece of an I's
    /// surface has the band of its own value, the flanges of a bent beam others than its web, and the largest is the
    /// table's.
    #[test]
    fn von_mises_is_drawn_over_the_profile() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1000, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 7, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "beam", "elements": [7]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [2]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "i", "height": 200, "width": 100, "web": 6, "flange": 10}, "orientation": [0, 1, 0]}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -9000]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push"]}}
        ]))
        .unwrap();
        let solved = s.execute("solve.static", &json!({})).unwrap();
        let table = s.execute("results.beam.stress", &json!({})).unwrap();
        let p = plot(&s);
        assert_eq!(p.view.quantity, BeamQuantity::VonMises);
        let most = table["von_mises"]["value"].as_f64().unwrap();
        assert!((p.max.value / most - 1.0).abs() < 1e-9 && p.max.element == 7, "{:?}, not {most}", p.max);
        assert!((solved["max_beam_von_mises"]["value"].as_f64().unwrap() / most - 1.0).abs() < 1e-9, "{solved}");
        let (mesh, _, scene) = drawn(&s, &p);
        // By hand at a cut x: bending 9 x' z/I_y with the shear flow of 9 kN, in MPa.
        let inertia = (100.0 * 8.0e6 - 94.0 * 5_832_000.0) / 12.0;
        let by_hand = |x: f64, y: f64, z: f64| {
            let bending = 9000.0 * (1000.0 - x) * z / inertia;
            let shear = if z.abs() > 90.0 + 1e-6 {
                9000.0 * 95.0 * (50.0 - y.abs()) / inertia
            } else {
                9000.0 * (100.0 * 10.0 * 95.0 + 3.0 * (8100.0 - z * z)) / (inertia * 6.0)
            };
            (bending * bending + 3.0 * shear * shear).sqrt()
        };
        let band = p.bands.level(1) - p.bands.level(0);
        let (mut flange, mut web) = (std::collections::BTreeSet::new(), std::collections::BTreeSet::new());
        for t in scene.tris.iter().filter(|t| t.color.1 == 200) {
            let m = (t.p[0] + t.p[1] + t.p[2]) * (1000.0 / 3.0);
            let on_web = m.z.abs() < 89.0;
            // The joint of web and flange and the undersides beside it are the taper's.
            if m.z.abs() < 99.9 && !on_web || (!on_web && m.y.abs() < 3.0) {
                continue;
            }
            let want = by_hand(m.x, m.y, m.z);
            let slack = 2.0 * STRAIGHT * band;
            let bands = [want - slack, want, want + slack].map(|v| p.bands.band(v).unwrap());
            assert!(bands.contains(&u32::from(t.color.0)), "{m:?}: band {}, not {bands:?} for {want}", t.color.0);
            if m.x < 100.0 {
                if on_web {
                    web.insert(t.color.0)
                } else {
                    flange.insert(t.color.0)
                };
            }
        }
        assert!(web.len() >= 4 && flange.iter().max() > web.iter().min(), "flange {flange:?}, web {web:?}");
        // Smooth colours are the same plot blended: the same extremes and legend, every corner in its value's colour.
        let smooth = p.clone().with_smooth(true);
        assert_eq!((smooth.max, smooth.min, smooth.bands.legend()), (p.max, p.min, p.bands));
        let blue = |b: Option<u32>| Rgb(b.map_or(0, |k| 7 * k as u8), 200, 100);
        for t in smooth.sections(&mesh, &smooth.bands, &blue).iter().filter(|t| t.colors.is_some()) {
            for (q, c) in t.p.iter().zip(t.colors.unwrap()) {
                let m = *q * 1000.0;
                if m.z.abs() < 89.0 {
                    let want = smooth.bands.color_at(by_hand(m.x, m.y, m.z), &blue);
                    assert!(c.0.abs_diff(want.0) <= 7, "{m:?}: {c:?}, not {want:?}");
                }
            }
        }
        // The axis has one value a cut: over the section it would show a stress the web hasn't. Without it, it stays.
        let axis = |scene: &Scene| scene.lines.iter().filter(|l| l.color.1 == 200).count();
        assert_eq!(axis(&scene), 0);
        s.style = crate::view::Style::Wireframe;
        let (_, _, scene) = drawn(&s, &p);
        assert!(axis(&scene) > 0);
    }

    /// A stress's legend is clamped to a range as a field's is: in display units, kept while the stress shows and with
    /// saved views, the values themselves left as they are. Forces have none, as their diagrams' size follows the legend.
    #[test]
    fn a_stress_legend_can_be_limited() {
        let mut s = frame();
        s.execute("model.material.strength", &json!({"name": "Steel", "yield": 235})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let free = s.execute("results.contour", &json!({"field": "von_mises"})).unwrap();
        let most = free["beams"]["range"]["max"]["value"].as_f64().unwrap();
        let limit = (0.6 * most).round();
        let near = |v: &Value, want: f64| (v.as_f64().unwrap() - want).abs() <= 1e-9 * most;
        let r = s.execute("results.contour", &json!({"field": "von_mises", "range": {"max": limit}})).unwrap();
        assert!(near(&r["beams"]["legend"]["max"], limit) && near(&r["beams"]["legend"]["min"], 0.0), "{r}");
        assert_eq!(r["beams"]["range"], free["beams"]["range"], "the values are what they were");
        assert!((s.results_view.as_ref().unwrap().range_max.unwrap() - limit * 1e6).abs() < 1.0, "kept in Pa");
        let p = plot(&s).in_view(s.results_view.as_ref().unwrap(), s.units());
        assert!(p.bands.over && p.bands.is_over(p.bands.band(p.max.value).unwrap()), "{:?}", p.bands);
        // Kept with the other settings, and told apart from a change of quantity.
        let r = s.execute("results.beam.show", &json!({"smooth": true, "labels": false})).unwrap();
        assert!(near(&r["beams"]["legend"]["max"], limit), "{r}");
        let r = s.execute("results.beam.show", &json!({"range": {"min": 2, "max": "auto"}})).unwrap();
        assert!(near(&r["beams"]["legend"]["min"], 2.0) && near(&r["beams"]["legend"]["max"], most), "{r}");
        let r = s.execute("results.beam.show", &json!({"quantity": "stress"})).unwrap();
        assert_eq!(s.results_view.as_ref().map(|v| (v.range_min, v.range_max)), Some((None, None)), "{r}");
        let r = s.execute("results.beam.show", &json!({"quantity": "utilisation", "range": {"max": 0.5}})).unwrap();
        assert!(near(&r["beams"]["legend"]["max"], 0.5), "{r}");
        let r = s.execute("results.beam.show", &json!({"range": "auto"})).unwrap();
        assert!(!near(&r["beams"]["legend"]["max"], 0.5), "{r}");
        for (params, about) in [
            (json!({"quantity": "M_y", "range": {"max": 5}}), "stress"),
            (json!({"quantity": "von_mises", "range": {"min": 5, "max": 5}}), "below"),
            (json!({"quantity": "von_mises", "range": 5}), "range"),
            (json!({"quantity": "von_mises", "range": {"max": "high"}}), "range"),
        ] {
            let e = s.execute("results.beam.show", &params).unwrap_err().to_string();
            assert!(e.contains(about), "{params}: {e}");
        }
        let e = s.execute("results.contour", &json!({"field": "safety_factor", "range": {"max": 4}})).unwrap_err().to_string();
        assert!(e.contains("utilisation"), "{e}");
    }

    /// The straight frame bent by nothing, its sections in pieces along it, and how often a beam's axis was asked for.
    fn bent(s: &Session) -> (DisplayMesh, usize) {
        let (base, _) = crate::view::display(s);
        let asked = std::cell::Cell::new(0);
        let axis = |label: u32, t: f64| {
            asked.set(asked.get() + 1);
            let nodes = &s.model.element(label)?.nodes;
            let [a, b] = [nodes[0], nodes[1]].map(|n| base.node_position(n));
            Some(fieldcraft_render::AxisPoint { at: a? + (b? - a?) * t, shift: Vec3::ZERO, turn: Vec3::ZERO })
        };
        let mut drawn = base.clone();
        drawn.bend(&base, 16, &axis);
        (drawn, asked.get())
    }

    /// An animation splits the coloured sections once: its frames move and recolour the same pieces, and at the solved
    /// load they are those of a still picture.
    #[test]
    fn an_animation_splits_the_sections_once() {
        let s = frame();
        let (r, _) = s.latest_result("Load").unwrap();
        let Kind::Static(r) = r.kind() else { panic!("static") };
        let plot = || BeamPlot::new(&s, r, &BeamView::von_mises(), 9, s.units()).unwrap();
        let (mesh, _) = bent(&s);
        let color = |b: Option<u32>| b.map_or(Rgb(9, 9, 9), |k| Rgb(k as u8, 200, 100));
        for smooth in [false, true] {
            let (still, moving) = (plot().with_smooth(smooth), plot().with_smooth(smooth));
            let kept = |p: &BeamPlot| p.kept.0.lock().unwrap().clone();
            let direct = still.sections(&mesh, &still.bands, &color);
            assert!(kept(&still).is_none(), "a still picture keeps nothing");
            let half = moving.scaled(0.5);
            half.sections(&mesh, &half.bands, &color);
            let first = kept(&moving).unwrap();
            let frames = [0.0, -0.5, 0.25].map(|f| moving.scaled(f).sections(&mesh, &moving.bands, &color).len());
            assert!(frames.iter().all(|n| *n >= mesh.beam_tris.len()), "{frames:?}");
            let full = moving.scaled(1.0).sections(&mesh, &moving.bands, &color);
            assert!(Arc::ptr_eq(&first, &kept(&moving).unwrap()), "split once");
            assert_eq!(full.len(), direct.len());
            for (a, b) in full.iter().zip(&direct) {
                assert!(a.p.iter().zip(b.p).all(|(p, q)| p.dist(q) < 1e-9) && a.color == b.color && a.colors == b.colors, "{a:?} {b:?}");
            }
            // Another mesh is split again.
            let mut other = mesh.clone();
            let bent = other.bent.as_mut().unwrap();
            bent.tris.truncate(mesh.beam_tris.len() / 2);
            other.beam_tris.truncate(mesh.beam_tris.len() / 2);
            half.sections(&other, &half.bands, &color);
            assert!(!Arc::ptr_eq(&first, &kept(&moving).unwrap()));
        }
    }

    /// The sides of a section stand on the same points of its axis, which are worked out once.
    #[test]
    fn a_bent_beams_axis_is_worked_out_once_for_its_sides() {
        let s = frame();
        let (mesh, asked) = bent(&s);
        let beams = mesh.bent.as_ref().unwrap().axes.len();
        assert!(asked <= beams * (2 * 17 + 2), "{asked} points for {beams} beams");
    }

    /// A saved view keeps the diagrams as they were set, and one saved without them shows none.
    #[test]
    fn a_saved_view_keeps_the_diagrams() {
        let mut s = frame();
        let camera = json!({"yaw": 30, "pitch": 20});
        s.execute("results.contour", &json!({"field": "displacement"})).unwrap();
        s.execute("view.save", &json!({"name": "Plain", "camera": camera})).unwrap();
        s.execute("results.beam.show", &json!({"quantity": "V_z", "set": "girders", "size": 0.25, "labels": false, "bands": 8})).unwrap();
        s.execute("view.save", &json!({"name": "Shear", "camera": camera})).unwrap();
        let shown = s.results_view.clone();
        s.execute("view.restore", &json!({"name": "Plain"})).unwrap();
        assert!(s.results_view.as_ref().is_some_and(|v| v.beams.is_none() && v.contour.is_some()));
        let r = s.execute("view.restore", &json!({"name": "Shear"})).unwrap();
        assert_eq!((r["warnings"].as_array().map(Vec::len), &s.results_view), (Some(0), &shown), "{r}");
        let text = serde_json::to_string(&s.view.views).unwrap();
        assert_eq!(serde_json::from_str::<Vec<fieldcraft_io::views::SavedView>>(&text).unwrap(), s.view.views);
    }

    /// A stress's legend limits are kept by a saved view, in the units of the picture, and a utilisation's, which has none.
    /// One saved with nothing shown brings nothing back, also from another step's view.
    #[test]
    fn a_saved_view_keeps_a_stress_legends_limits() {
        let mut s = frame();
        s.execute("model.material.strength", &json!({"name": "Steel", "yield": 235})).unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let camera = json!({"yaw": 30, "pitch": 20});
        for (quantity, max) in [("von_mises", 42.0), ("utilisation", 0.5)] {
            s.execute("results.beam.show", &json!({"quantity": quantity, "range": {"max": max}})).unwrap();
            s.execute("view.save", &json!({"name": quantity, "camera": camera})).unwrap();
            let limited = plot(&s).in_view(s.results_view.as_ref().unwrap(), s.units()).bands;
            assert!((limited.max - max).abs() < 1e-9 * max, "{limited:?}");
            let shown = s.results_view.clone().unwrap();
            s.execute("results.contour", &json!({"field": "displacement"})).unwrap();
            let r = s.execute("view.restore", &json!({"name": quantity})).unwrap();
            let back = s.results_view.as_ref().unwrap();
            assert_eq!((r["warnings"].as_array().map(Vec::len), &back.beams), (Some(0), &shown.beams), "{r}");
            assert!((back.range_max.unwrap() / shown.range_max.unwrap() - 1.0).abs() < 1e-12 && back.range_min.is_none());
        }
        s.execute("results.beam.show", &json!({"quantity": "none"})).unwrap();
        s.execute("view.save", &json!({"name": "Bare", "camera": camera})).unwrap();
        s.results_view = None;
        s.execute("view.restore", &json!({"name": "Bare"})).unwrap();
        assert!(s.results_view.as_ref().is_some_and(|v| v.beams.is_none() && v.contour.is_none()));
    }

    /// A stress is of the sections and materials the model has: after an edit it is withheld until the step is solved
    /// again. The forces of the old solve are still shown, as its displacements are.
    #[test]
    fn a_stress_needs_a_current_solve() {
        let mut s = frame();
        s.execute("results.beam.show", &json!({"quantity": "von_mises"})).unwrap();
        s.execute("model.material.strength", &json!({"name": "Steel", "yield": 235})).unwrap();
        let r = s.results_report();
        assert!(r["beams"].is_null() && r["beams_unavailable"].as_str().is_some_and(|e| e.contains("solve again")), "{r}");
        for quantity in ["von_mises", "stress", "utilisation"] {
            let e = s.execute("results.beam.show", &json!({"quantity": quantity})).unwrap_err().to_string();
            assert!(e.contains("solve again"), "{e}");
        }
        s.execute("results.beam.show", &json!({"quantity": "M_y"})).unwrap();
        assert!(s.results_report()["beams"]["range"].is_object());
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s.execute("results.beam.show", &json!({"quantity": "utilisation"})).unwrap();
        // At any moment of an animation it is the solved load's, as the safety factor beside it.
        let p = plot(&s);
        let half = p.scaled(0.5);
        assert!(half.max == p.max && (half.safety_factor.unwrap() * half.max.value - 1.0).abs() < 1e-12);
    }

    /// Solved again with a section no stress can be drawn on, a view of the stress shows what there is; switching the
    /// contour off takes the stress off too, and leaves a diagram.
    #[test]
    fn a_stress_view_goes_with_its_sections() {
        let mut s = frame();
        s.execute("results.contour", &json!({"field": "von_mises"})).unwrap();
        assert!(s.results_view.as_ref().unwrap().beams.is_some());
        s.execute("results.contour", &json!({"field": "none"})).unwrap();
        assert!(s.results_view.as_ref().unwrap().beams.is_none());
        s.execute("results.beam.show", &json!({"quantity": "N"})).unwrap();
        s.execute("results.contour", &json!({"field": "none"})).unwrap();
        assert!(s.results_view.as_ref().unwrap().beams.is_some());
        s.execute("results.beam.show", &json!({"quantity": "von_mises"})).unwrap();
        let general = json!({"type": "general", "area": 45000, "iy": 3.375e8, "iz": 8.4375e7, "torsion": 2.3e8, "shear_y": 37500, "shear_z": 37500});
        for (name, o) in [("columns", [0, 1, 0]), ("girders", [-1, 1, 0])] {
            let kind = json!({"type": "beam", "profile": general, "orientation": o});
            s.execute("model.section.edit", &json!({"name": name, "set": name, "material": "Steel", "kind": kind})).unwrap();
        }
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let v = s.results_view.as_ref().unwrap();
        assert!(v.beams.is_none() && v.contour.is_some(), "{v:?}");
    }

    /// Lines drawn after the model's own, such as streamlines, stay where the line elements are drawn again in colours.
    #[test]
    fn recoloured_line_elements_leave_later_lines() {
        let s = frame();
        let (mesh, _) = crate::view::display(&s);
        let mut scene = crate::view::build(&mesh, s.style, Show::DEFAULT, &Palette::LIGHT);
        let elements = scene.lines.len();
        let later = SceneLine { a: Vec3::ZERO, b: Vec3::X, color: Rgb(1, 2, 3), width: 1.0 };
        scene.lines.extend([later; 3]);
        let bands = Bands::new(0.0, 1.0, 9);
        let field = crate::results::Field::Displacement;
        crate::view::contour_line_elements((&mut scene, elements), &mesh, field, &|_| 0.5, &bands, &|_| Rgb(7, 7, 7), None);
        assert_eq!(scene.lines.iter().filter(|l| l.color == later.color).count(), 3);
        let first = elements - mesh.lines.len();
        assert!(scene.lines[first..scene.lines.len() - 3].iter().all(|l| l.color == Rgb(7, 7, 7)));
    }

    /// Under a diagram the members are their axes: nothing hides a small value beside them. In
    /// colour alone they keep their sections, and everything else in the scene stays as built.
    #[test]
    fn a_diagram_is_not_hidden_by_the_sections() {
        let mut s = frame();
        for (style, diagram) in [("shaded_edges", true), ("shaded", true), ("wireframe", true), ("shaded_edges", false)] {
            s.execute("view.style", &json!({"style": style})).unwrap();
            s.execute("results.beam.show", &json!({"quantity": "N", "diagram": diagram, "members": true})).unwrap();
            let mut p = plot(&s);
            p.view.size = 0.0; // The curves flat on the axes: what is left is the members.
            let (mesh, size, scene) = drawn(&s, &p);
            let built = crate::view::build(&mesh, s.style, Show::DEFAULT, &Palette::LIGHT);
            let axis = |q: Vec3| mesh.lines.iter().map(|l| ((q - l.a).cross(l.b - l.a)).len() / (l.b - l.a).len()).fold(f64::MAX, f64::min);
            let widest = scene.tris.iter().flat_map(|t| t.p).chain(scene.lines.iter().flat_map(|l| [l.a, l.b])).map(axis).fold(0.0, f64::max);
            assert_eq!(widest < 1e-9 * size, diagram, "{style}: {widest}");
            if !diagram {
                assert!(scene.tris.len() >= built.tris.len() && widest > 0.1);
            }
        }
    }

    /// Without the diagrams a results view is what it was: its reply names no beams, and a field
    /// takes their place.
    #[test]
    fn a_contour_and_the_diagrams_take_turns() {
        let mut s = frame();
        // Beams alone show von Mises on their sections first, and again when a contour of it is asked for.
        let first = s.results_report();
        assert_eq!(
            (&first["beams"]["quantity"], &first["beams"]["unit"], &first["view"]["contour"]),
            (&json!("von_mises"), &json!("MPa"), &Value::Null)
        );
        s.execute("results.contour", &json!({"field": "displacement"})).unwrap();
        assert!(s.results_report().get("beams").is_none() && s.results_report()["view"].get("beams").is_none());
        assert_eq!(s.execute("results.contour", &json!({"field": "von_mises"})).unwrap(), first);
        let r = s.execute("results.beam.show", &json!({"quantity": "V_z"})).unwrap();
        assert!(r["view"]["contour"].is_null() && r["beams"]["quantity"] == "V_z" && r["beams"]["unit"] == "N", "{r}");
        // What is left out stays.
        s.execute("results.beam.show", &json!({"size": 0.3, "labels": false})).unwrap();
        let r = s.execute("results.beam.show", &json!({"diagram": true})).unwrap();
        assert_eq!(
            (&r["view"]["beams"]["size"], &r["view"]["beams"]["labels"], &r["beams"]["quantity"]),
            (&json!(0.3), &json!(false), &json!("V_z"))
        );
        let r = s.execute("results.contour", &json!({"field": "displacement"})).unwrap();
        assert!(r.get("beams").is_none() && r["contour"]["field"] == "displacement", "{r}");
        s.execute("results.beam.show", &json!({})).unwrap();
        let r = s.execute("results.beam.show", &json!({"quantity": "none"})).unwrap();
        assert!(r.get("beams").is_none(), "{r}");
        for bad in [
            json!({"quantity": "M"}),
            json!({"size": 0}),
            json!({"size": 2}),
            json!({"bands": 1}),
            json!({"set": "feet"}),
            json!({"set": "nope"}),
            json!({"diagram": false, "members": false}),
        ] {
            assert!(s.execute("results.beam.show", &bad).is_err(), "{bad}");
        }
        let mut solid = Session::default();
        solid.run_script(&crate::sample::cantilever_mesh()).unwrap();
        solid.execute("solve.static", &json!({})).unwrap();
        let before = crate::view::scene(&solid, &Palette::LIGHT).0;
        assert!(solid.execute("results.beam.show", &json!({})).is_err());
        assert_eq!(crate::view::scene(&solid, &Palette::LIGHT).0, before);
    }

    #[test]
    fn label_numbers_are_short() {
        for (v, text) in [(-45e6, "-4.500e7"), (1234.5, "1234"), (0.25, "0.25"), (-999999.4, "-999999"), (0.0, "0")] {
            assert_eq!(short(v), text);
        }
    }
}
