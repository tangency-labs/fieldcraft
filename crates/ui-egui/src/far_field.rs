//! Radiation pattern cuts: what `results.far_field` answered, drawn as polar plots in the reply's card (RFC 0001 §3.5).
//! A cut is the directions solved in one plane through the z axis (φ held, θ running) or on one cone round it (θ held, φ
//! running), as antenna patterns are read (C. A. Balanis, *Antenna Theory*, 4th ed., 2016, §2.2). Only the directions the
//! reply holds are drawn: nothing is interpolated between them but the line.
//!
//! A pattern solved over a grid of directions can also be drawn in the view as a [`Surface`]: the card makes it, and
//! [`crate::ModelApp::overlay`] draws it round the model for as long as the card is open.

use egui::{Align2, FontId, Pos2, Stroke, pos2, vec2};
use fieldcraft_engine::results::{Quantity, unit_of};
use fieldcraft_model::DisplaySystem;
use fieldcraft_render::contour::{Bands, band_color, banded};
use fieldcraft_render::{Scene, SceneFill, SceneLabel, SceneLine, Vec3};
use serde_json::Value;
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

use crate::results::{frequency_text, number, with_unit};
use crate::theme::Tokens;

/// The command whose reply this draws.
pub(crate) const COMMAND: &str = "results.far_field";
/// The polar plot's widest side, points.
const SIDE: f32 = 360.0;
/// The levels a plot spans, dB, in rings [`RING`] dB apart: weaker directions sit at its centre.
const SPAN: f64 = 40.0;
const RING: f64 = 10.0;
/// Fewest directions a cut has.
const MIN_DIRECTIONS: usize = 3;
/// How many colours the pattern in the view has over [`SPAN`].
const BANDS: u32 = 8;
/// How opaque they are: the levels read by their colours, and the model still shows through two layers of them.
const PATTERN_ALPHA: f64 = 0.6;
/// The most places a grid of the pattern's θ and φ may have for each direction solved. It bounds the search for cells by
/// the size of the pattern, where scattered directions would make a grid of its square; a grid is drawn with up to
/// three quarters of it left out. One of [`SMALL_GRID`] places costs nothing to search, and always is.
const PLACES_PER_DIRECTION: usize = 4;
const SMALL_GRID: usize = 64;
/// Two directions' angles closer than this (degrees) are one: they are the angles asked for, in radians and back.
const SAME_ANGLE: f64 = 1e-6; // unit-factors: degrees, a tolerance

/// What a plot draws of each direction, as a level in dB.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    /// The directivity, dBi.
    Directivity,
    /// |E_θ| and |E_φ|, relative to the largest of either at this frequency.
    Theta,
    Phi,
    /// The bistatic cross-section, relative to its largest at this frequency.
    CrossSection,
}

impl Part {
    const ALL: [Part; 4] = [Part::Directivity, Part::Theta, Part::Phi, Part::CrossSection];

    fn label(self) -> &'static str {
        match self {
            Part::Directivity => "Directivity (dBi)",
            Part::Theta => "E_θ (dB, relative)",
            Part::Phi => "E_φ (dB, relative)",
            Part::CrossSection => "Cross-section (dB, relative)",
        }
    }
}

/// One direction of the pattern: its angles in degrees, and its level for each [`Part`] (`None`: not given, or none).
#[derive(Debug, Clone, PartialEq)]
struct Direction {
    theta: f64,
    phi: f64,
    levels: [Option<f64>; 4],
}

/// A cut: its name and its directions as (angle round the plot in degrees, index into the pattern), in the angle's order.
/// Of a plane through z the angle is θ, negative on the side φ + 180°; of a cone it is φ.
#[derive(Debug, Clone, PartialEq)]
struct Cut {
    name: String,
    plane: bool,
    /// The angle it holds: φ of a plane (in 0..180), θ of a cone.
    held: f64,
    directions: Vec<(f64, usize)>,
}

fn level(power: f64, largest: f64) -> Option<f64> {
    let l = 10.0 * (power / largest).log10();
    l.is_finite().then_some(l)
}

/// The level of a field's magnitude: the powers' is that of its square, which a small or large field would lose.
fn field_level(magnitude: f64, largest: f64) -> Option<f64> {
    level(magnitude, largest).map(|l| 2.0 * l)
}

/// The pattern of a point of the reply, those without finite angles left out.
fn pattern(point: &Value) -> Vec<Direction> {
    let given = |d: &Value, key: &str| d.get(key).and_then(Value::as_f64).filter(|x| x.is_finite());
    // Halved, so that no finite field overflows: the levels are relative.
    let magnitude = |d: &Value, key: &str| {
        let part = |k: usize| d.get(key).and_then(|e| e.get(k)).and_then(Value::as_f64);
        Some((0.5 * part(0)?).hypot(0.5 * part(1)?))
    };
    let raw: Vec<(f64, f64, [Option<f64>; 4])> = point["pattern"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|d| {
            let all = [given(d, "directivity_db"), magnitude(d, "e_theta"), magnitude(d, "e_phi"), given(d, "cross_section")];
            Some((given(d, "theta")?, given(d, "phi")?, all))
        })
        .collect();
    let largest = |ks: &[usize]| raw.iter().flat_map(|r| ks.iter().filter_map(move |&k| r.2.get(k).copied().flatten())).fold(0.0, f64::max);
    let (field, section) = (largest(&[1, 2]), largest(&[3]));
    raw.into_iter()
        .map(|(theta, phi, [d, t, p, c])| {
            let relative = |x: Option<f64>| x.and_then(|x| field_level(x, field));
            Direction { theta, phi, levels: [d, relative(t), relative(p), c.and_then(|c| level(c, section))] }
        })
        .collect()
}

/// `a` as an angle in 0..360 degrees, a hair under 360 being 0.
fn turn(a: f64) -> f64 {
    let a = a.rem_euclid(360.0);
    if 360.0 - a < SAME_ANGLE { 0.0 } else { a }
}

/// The same direction with θ in 0..180 and φ in 0..360: θ = −30° at φ is θ = 30° at φ + 180°.
fn on_sphere(theta: f64, phi: f64) -> (f64, f64) {
    let theta = turn(theta);
    if theta > 180.0 + SAME_ANGLE { (360.0 - theta, turn(phi + 180.0)) } else { (theta, turn(phi)) }
}

/// Whether a polar angle, whole turns in it or not, is at a pole, which every plane through z passes.
fn is_pole(theta: f64) -> bool {
    let theta = turn(theta);
    theta.abs() <= SAME_ANGLE || (theta.abs() - 180.0).abs() <= SAME_ANGLE
}

/// The angle φ of the plane through z a direction at `phi` lies in: in 0..180.
fn plane_of(phi: f64) -> f64 {
    let phi = turn(phi);
    if phi >= 180.0 - SAME_ANGLE { turn(phi - 180.0) } else { phi }
}

/// Whether `d` is a pole that plane `cut` borrows from another φ. Its E_θ and E_φ are components by its own φ and say
/// nothing of this plane's.
fn borrowed(cut: &Cut, d: &Direction) -> bool {
    cut.plane && is_pole(d.theta) && (plane_of(d.phi) - cut.held).abs() > SAME_ANGLE
}

/// The pattern's directions at one pole, by the plane each was asked for in.
struct Pole {
    theta: f64,
    /// Of one plane the first listed only.
    by_plane: Vec<(f64, usize)>,
    first: Option<usize>,
}

impl Pole {
    fn of(pattern: &[Direction], theta: f64) -> Pole {
        let at = |d: &Direction| is_pole(d.theta) && (on_sphere(d.theta, d.phi).0 - theta).abs() <= SAME_ANGLE;
        let mut by_plane: Vec<(f64, usize)> = pattern.iter().enumerate().filter(|(_, d)| at(d)).map(|(i, d)| (plane_of(d.phi), i)).collect();
        let first = by_plane.first().map(|p| p.1);
        by_plane.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        by_plane.dedup_by(|a, b| a.0 - b.0 <= SAME_ANGLE);
        Pole { theta, by_plane, first }
    }

    /// The direction asked for in the plane at `phi` itself.
    fn own(&self, phi: f64) -> Option<usize> {
        let from = self.by_plane.partition_point(|p| p.0 < phi - SAME_ANGLE);
        self.by_plane.get(from).filter(|p| p.0 <= phi + SAME_ANGLE).map(|p| p.1)
    }

    /// The direction for the plane at `phi`: its own, else the first listed.
    fn on(&self, phi: f64) -> Option<(f64, usize)> {
        self.own(phi).or(self.first).map(|i| (self.theta, i))
    }
}

/// The cuts of `pattern` with [`MIN_DIRECTIONS`] directions or more, a pole asked for in another plane not counted: the planes by their φ in 0..180, then the cones by θ.
fn cuts(pattern: &[Direction]) -> Vec<Cut> {
    let mut found: Vec<(bool, f64, Vec<(f64, usize)>)> = Vec::new();
    let poles = [Pole::of(pattern, 0.0), Pole::of(pattern, 180.0)];
    for plane in [true, false] {
        // Each direction's held angle and its angle round the plot.
        let mut all: Vec<(f64, f64, usize)> = pattern
            .iter()
            .enumerate()
            // The planes borrow the poles below; a cone at one is a single direction, whatever its φ.
            .filter(|(_, d)| !is_pole(d.theta))
            .map(|(i, d)| {
                let (theta, phi) = on_sphere(d.theta, d.phi);
                match (plane, phi >= 180.0 - SAME_ANGLE) {
                    (true, true) => (plane_of(phi), -theta, i),
                    (true, false) => (plane_of(phi), theta, i),
                    (false, _) => (theta, phi, i),
                }
            })
            .collect();
        all.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)).then(a.2.cmp(&b.2)));
        let from = found.len();
        for (held, angle, i) in all {
            match found.last_mut().filter(|c| c.0 == plane && held - c.1 <= SAME_ANGLE) {
                Some(cut) => cut.2.push((angle, i)),
                None => found.push((plane, held, vec![(angle, i)])),
            }
        }
        for cut in found.iter_mut().skip(from) {
            // Directions within the tolerance of one held angle came in its order, not the running angle's. The sort
            // is stable, so of two at one angle the first listed stays.
            cut.2.sort_by(|a, b| a.0.total_cmp(&b.0));
            cut.2.dedup_by(|a, b| (a.0 - b.0).abs() <= SAME_ANGLE);
            if let (Some(a), Some(b)) = (cut.2.first(), cut.2.last())
                && b.0 - a.0 >= 360.0 - SAME_ANGLE
            {
                cut.2.pop();
            }
        }
    }
    found.retain(|(plane, held, directions)| {
        let own = poles.iter().filter(|pole| *plane && pole.own(*held).is_some()).count();
        directions.len() + own >= MIN_DIRECTIONS
    });
    for (_, held, directions) in found.iter_mut().filter(|c| c.0) {
        directions.extend(poles.iter().filter_map(|pole| pole.on(*held)));
        directions.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    found
        .into_iter()
        .map(|(plane, held, directions)| Cut { name: format!("{} = {}°", if plane { "φ" } else { "θ" }, degrees(held)), plane, held, directions })
        .collect()
}

/// Where a cut's angle points in the plot, right and up: θ from the top round to the right (z up), φ from the right round
/// to the left (x right, y up).
fn way(plane: bool, angle: f64) -> [f64; 2] {
    let (sin, cos) = angle.to_radians().sin_cos();
    if plane { [sin, cos] } else { [cos, sin] }
}

/// The level a plot's rim stands for: the first ring at or over `largest`.
fn rim(largest: f64) -> f64 {
    RING * (largest / RING).ceil()
}

/// The level of part `part` of direction `d` as `cut` shows it: none of E_θ and E_φ at a pole it borrows.
fn level_on(cut: &Cut, d: &Direction, part: usize) -> Option<f64> {
    let field = matches!(Part::ALL.get(part), Some(Part::Theta | Part::Phi));
    if field && borrowed(cut, d) { None } else { d.levels.get(part).copied().flatten() }
}

/// Of `angles` (degrees, in order), the first past the arc that was not solved: the widest gap round the turn, the one from
/// the last to the first included, when no other is as wide. `None`: the whole turn was, not a sector or a half.
fn sector_start(angles: &[f64]) -> Option<usize> {
    let gap = |(k, a): (usize, &f64)| match angles.get(k + 1) {
        Some(next) => (next - a, k + 1),
        None => (angles.first().map_or(0.0, |first| first + 360.0 - a), 0),
    };
    let (mut widest, mut second) = ((0.0, 0), 0.0);
    for found in angles.iter().enumerate().map(gap) {
        if found.0 > widest.0 {
            (second, widest) = (widest.0, found);
        } else {
            second = f64::max(second, found.0);
        }
    }
    (widest.0 > second + SAME_ANGLE).then_some(widest.1)
}

/// The line through a cut's directions: broken where one has no level, closed when they go round the whole turn, and else
/// from one end of their sector to the other.
fn lines(cut: &Cut, pattern: &[Direction], part: usize) -> Vec<Vec<(f64, f64)>> {
    let points: Vec<(f64, Option<f64>)> = cut.directions.iter().map(|&(a, i)| (a, pattern.get(i).and_then(|d| level_on(cut, d, part)))).collect();
    let start = sector_start(&cut.directions.iter().map(|d| d.0).collect::<Vec<_>>());
    let ends = points.first().zip(points.last());
    let closes = start.is_none() && ends.is_some_and(|(a, b)| a.1.is_some() && b.1.is_some());
    let mut out: Vec<Vec<(f64, f64)>> = vec![Vec::new()];
    let (before, from) = points.split_at_checked(start.unwrap_or(0)).unwrap_or_default();
    for (angle, level) in from.iter().chain(before).chain(points.first().filter(|_| closes)) {
        match (level, out.last_mut()) {
            (Some(l), Some(line)) => line.push((*angle, *l)),
            _ => out.push(Vec::new()),
        }
    }
    out.retain(|l| !l.is_empty());
    out
}

/// A pattern as a surface round the origin: each direction as far out as its level, 1 at the largest and 0 at [`SPAN`] dB
/// under it or less (a direction with no level is a null).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Surface {
    points: Vec<([f64; 3], f64)>,
    /// The cells between neighbouring directions, their corners in order round each, as indices into `points`.
    cells: Vec<[usize; 4]>,
    /// The largest directivity, in words, and its point.
    peak: Option<(usize, String)>,
}

/// `values` in order, those within [`SAME_ANGLE`] of the one before left out.
fn distinct(mut values: Vec<f64>) -> Vec<f64> {
    values.sort_by(f64::total_cmp);
    values.dedup_by(|next, kept| *next - *kept <= SAME_ANGLE);
    values
}

/// The surface of a pattern's `part` (`k`, its place in [`Direction::levels`]): a cell between each pair of neighbouring
/// θ and of neighbouring φ solved at all four corners. `None` when the directions make no cell.
fn surface(pattern: &[Direction], part: Part, k: usize) -> Option<Surface> {
    let solved: Vec<(usize, f64, f64)> = pattern
        .iter()
        .enumerate()
        .filter(|(_, d)| d.theta.is_finite() && d.phi.is_finite())
        .map(|(i, d)| {
            let (theta, phi) = on_sphere(d.theta, d.phi);
            (i, theta, phi)
        })
        .collect();
    let thetas = distinct(solved.iter().map(|d| d.1).collect());
    // A pole's φ says nothing of the grid's.
    let phis = distinct(solved.iter().filter(|d| !is_pole(d.1)).map(|d| d.2).collect());
    // Scattered directions have a θ and a φ each: a large grid with next to nothing in it.
    if thetas.len() < 2
        || phis.len() < 2
        || thetas.len().saturating_mul(phis.len()) > solved.len().saturating_mul(PLACES_PER_DIRECTION).max(SMALL_GRID)
    {
        return None;
    }
    let place = |all: &[f64], x: f64| all.partition_point(|a| *a <= x + SAME_ANGLE).checked_sub(1);
    let mut at: std::collections::BTreeMap<(usize, usize), usize> = std::collections::BTreeMap::new();
    let mut shared = std::collections::BTreeSet::new();
    for &(i, theta, phi) in &solved {
        let Some(row) = place(&thetas, theta) else { continue };
        if is_pole(theta) && matches!(part, Part::Directivity | Part::CrossSection) {
            // The first listed fills the row: a grid may ask for the pole at every φ.
            if !shared.insert(row) {
                continue;
            }
            // One direction whatever its φ, and these do not depend on φ there, so it stands at every one. The parts of
            // the field do: their θ and φ directions turn with φ.
            for column in 0..phis.len() {
                at.entry((row, column)).or_insert(i);
            }
        } else if let Some(column) = place(&phis, phi).filter(|&c| phis.get(c).is_some_and(|p| (p - phi).abs() <= SAME_ANGLE)) {
            at.entry((row, column)).or_insert(i);
        }
    }
    // Closed round z as a cone's line is, two half planes apart.
    let open = sector_start(&phis).or((phis.len() == 2).then_some(0));
    let mut cells = Vec::new();
    for row in 0..thetas.len() - 1 {
        for column in 0..phis.len() {
            let next = (column + 1) % phis.len();
            if open == Some(next) {
                continue;
            }
            let corner = |r: usize, c: usize| at.get(&(r, c)).copied();
            if let (Some(a), Some(b), Some(c), Some(d)) = (corner(row, column), corner(row + 1, column), corner(row + 1, next), corner(row, next)) {
                cells.push([a, b, c, d]);
            }
        }
    }
    let level = |d: &Direction| d.levels.get(k).copied().flatten();
    let top = pattern.iter().filter_map(level).fold(f64::NEG_INFINITY, f64::max);
    if cells.is_empty() || !top.is_finite() {
        return None;
    }
    let points = pattern
        .iter()
        .map(|d| {
            let share = level(d).map_or(0.0, |l| ((l - top + SPAN) / SPAN).clamp(0.0, 1.0));
            let ((st, ct), (sp, cp)) = (d.theta.to_radians().sin_cos(), d.phi.to_radians().sin_cos());
            ([st * cp * share, st * sp * share, ct * share], share)
        })
        .collect();
    let peak = pattern.iter().position(|d| level(d) == Some(top)).filter(|_| part == Part::Directivity);
    Some(Surface { points, cells, peak: peak.map(|i| (i, format!("{} dBi", number(top)))) })
}

impl Surface {
    /// Draw it round `center`, the largest level `radius` away: translucent, so the model inside stays visible, coloured by
    /// level on the contour scale, with its lines of θ and φ.
    pub(crate) fn draw(&self, s: &mut Scene, center: Vec3, radius: f64, t: &Tokens) {
        let stops = t.palette().contour;
        let bands = Bands::new(0.0, 1.0, BANDS);
        let color = |k: Option<u32>| band_color(&stops, k.unwrap_or(0), BANDS);
        let line = crate::theme::rgb(t.text_dim);
        let point = |i: usize| self.points.get(i).map(|&([x, y, z], share)| (center + Vec3 { x, y, z } * radius, share));
        let mut tris = Vec::new();
        // The edges drawn: neighbouring cells share theirs.
        let mut drawn = std::collections::BTreeSet::new();
        for cell in &self.cells {
            let [Some(a), Some(b), Some(c), Some(d)] = cell.map(point) else { continue };
            for tri in [[a, b, c], [a, c, d]] {
                // A pole's corner or a null's is a point twice over, and the triangle none.
                let p = tri.map(|c| c.0);
                if let Some(normal) = (p[1] - p[0]).cross(p[2] - p[0]).normalized() {
                    banded(p, tri.map(|c| c.1), normal, &bands, &color, &mut tris);
                }
            }
            let [i, j, k, l] = *cell;
            for ((i, from), (j, to)) in [((i, a), (j, b)), ((j, b), (k, c)), ((k, c), (l, d)), ((l, d), (i, a))] {
                if from.0 != to.0 && drawn.insert((i.min(j), i.max(j))) {
                    s.lines.push(SceneLine { a: from.0, b: to.0, color: line, width: 1.0 });
                }
            }
        }
        s.fills.extend(tris.into_iter().map(|tri| SceneFill { tri, alpha: PATTERN_ALPHA }));
        if let Some((p, words)) = self.peak.as_ref().and_then(|(i, words)| Some((point(*i)?.0, words))) {
            s.labels.push(SceneLabel { p, text: words.clone(), color: crate::theme::rgb(t.overlay_text) });
        }
    }
}

/// The polar plot of `cut`; the pointer reads the solved direction nearest it round the plot.
fn polar(ui: &mut egui::Ui, t: &Tokens, cut: &Cut, pattern: &[Direction], part: Part, k: usize) {
    let largest = pattern.iter().filter_map(|d| d.levels.get(k).copied().flatten()).fold(f64::NEG_INFINITY, f64::max);
    if !largest.is_finite() {
        kit::status_line(ui, "Nothing radiates in these directions", kit::StatusTone::Dim);
        return;
    }
    let top = rim(largest);
    let side = ui.available_width().min(SIDE);
    let (rect, response) = ui.allocate_exact_size(vec2(side, side), egui::Sense::hover());
    let painter = ui.painter_at(rect);
    let small = FontId::proportional(solidcraft_theme::Tokens::get().font_micro);
    // Room for the angles round the rim.
    let radius = 0.5 * side - 18.0;
    let at = |angle: f64, level: f64| -> Pos2 {
        let r = ((level - top + SPAN) / SPAN).clamp(0.0, 1.0) as f32 * radius;
        let [x, y] = way(cut.plane, angle);
        pos2(rect.center().x + x as f32 * r, rect.center().y - y as f32 * r)
    };
    let grid = Stroke::new(1.0, t.border.gamma_multiply(0.5));
    let rings = (SPAN / RING) as usize;
    for ring in 1..=rings {
        let level = top - SPAN + RING * ring as f64;
        painter.circle_stroke(rect.center(), at(0.0, level).distance(rect.center()), grid);
        painter.text(at(45.0, level), Align2::CENTER_CENTER, number(level), small.clone(), t.text_dim);
    }
    for spoke in 0..12 {
        let angle = 30.0 * f64::from(spoke);
        painter.line_segment([rect.center(), at(angle, top)], grid);
        if spoke % 3 == 0 {
            // θ runs both ways from the top.
            let shown = if cut.plane && angle > 180.0 { 360.0 - angle } else { angle };
            let [x, y] = way(cut.plane, angle);
            let label = pos2(rect.center().x + x as f32 * (radius + 9.0), rect.center().y - y as f32 * (radius + 9.0));
            painter.text(label, Align2::CENTER_CENTER, format!("{}°", degrees(shown)), small.clone(), t.text_dim);
        }
    }
    for line in lines(cut, pattern, k) {
        let points: Vec<Pos2> = line.iter().map(|&(a, l)| at(a, l)).collect();
        if let [p] = points.as_slice() {
            painter.circle_filled(*p, 2.5, t.accent);
        }
        painter.add(egui::Shape::line(points, Stroke::new(1.5, t.accent)));
    }
    let Some(pointer) = response.hover_pos() else { return };
    let d = pointer - rect.center();
    let along = |angle: f64| {
        let [x, y] = way(cut.plane, angle);
        x as f32 * d.x - y as f32 * d.y
    };
    let nearest = cut.directions.iter().filter_map(|&(a, i)| pattern.get(i).map(|x| (a, x))).max_by(|a, b| along(a.0).total_cmp(&along(b.0)));
    if let Some((angle, x)) = nearest {
        let level = level_on(cut, x, k);
        if let Some(l) = level {
            painter.circle_stroke(at(angle, l), 4.0, Stroke::new(1.0, t.text));
        }
        response.backing_on_hover_text(format!("θ = {}°, φ = {}°\n{}: {}", degrees(x.theta), degrees(x.phi), part.label(), text(level)));
    }
}

/// An angle to a hundredth of a degree, without trailing zeros.
fn degrees(a: f64) -> String {
    format!("{}", (a * 100.0).round() / 100.0 + 0.0)
}

fn text(level: Option<f64>) -> String {
    number(level.unwrap_or(f64::NAN))
}

/// What the card has chosen: the app's own, so that a capture drawn by another egui context shows the same.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct View {
    at: usize,
    chosen: usize,
    kept: usize,
    in_view: bool,
}

/// The parts some direction of `pattern` has, each with its place in [`Direction::levels`].
fn parts(pattern: &[Direction]) -> Vec<(usize, Part)> {
    Part::ALL.into_iter().enumerate().filter(|(k, _)| pattern.iter().any(|d| d.levels.get(*k).is_some_and(Option::is_some))).collect()
}

/// The pattern of the reply `v` that the card draws in the view, as `view` has it chosen: what [`show`] returns, for a
/// picture taken before the card is drawn with a new reply.
pub(crate) fn in_view(v: &Value, view: &View) -> Option<Surface> {
    let points = v["points"].as_array().filter(|_| view.in_view)?;
    let pattern = pattern(points.get(view.at.min(points.len().checked_sub(1)?))?);
    let parts = parts(&pattern);
    let &(k, part) = parts.iter().find(|p| p.0 == view.kept).or(parts.first())?;
    surface(&pattern, part, k)
}

/// The cuts and the table of the reply `v`; returns the pattern to draw in the view, when that is on.
pub(crate) fn show(ui: &mut egui::Ui, t: &Tokens, v: &Value, units: &DisplaySystem, view: &mut View) -> Option<Surface> {
    let points = v["points"].as_array().map(Vec::as_slice).unwrap_or_default();
    if points.is_empty() {
        kit::status_line(ui, "The reply has no far field", kit::StatusTone::Dim);
        return None;
    }
    if v["stale"] == true {
        kit::status_line(ui, "The model has changed since this step was solved: solve it again", kit::StatusTone::Warning);
    }
    // The quantity is kept as which one it is: a frequency may lack one before it in the list.
    let View { mut at, mut chosen, mut kept, mut in_view } = *view;
    let frequency = |p: &Value| {
        let hertz = p["frequency"].as_f64().and_then(|f| units.to_si(Quantity::Frequency, f).ok());
        frequency_text(hertz.unwrap_or(f64::NAN), units)
    };
    at = at.min(points.len() - 1);
    if points.len() > 1 {
        let names: Vec<String> = points.iter().map(frequency).collect();
        pick(ui, "Frequency", "fc_far_field_frequency", &names, &mut at);
    }
    let point = points.get(at)?;
    let pattern = pattern(point);
    if points.len() == 1 {
        kit::row(ui, "Frequency", |ui| kit::text(ui, &frequency(point), kit::Text::Cell));
    }
    if let Some(power) = point["power"].as_f64() {
        kit::row(ui, "Radiated power", |ui| kit::text(ui, &with_unit(number(power), unit_of(Quantity::Power, units).as_deref()), kit::Text::Cell));
    }
    let peak = &point["peak"];
    if let (Some(d), Some(theta), Some(phi)) = (peak["directivity_db"].as_f64(), peak["theta"].as_f64(), peak["phi"].as_f64()) {
        kit::row(ui, "Peak", |ui| {
            let words = format!("{} dBi at θ = {}°, φ = {}°", number(d), degrees(theta), degrees(phi));
            kit::text(ui, &words, kit::Text::Cell).backing_on_hover_text("The largest directivity among the directions asked for")
        });
    }
    let parts = parts(&pattern);
    let cuts = cuts(&pattern);
    if parts.is_empty() || pattern.is_empty() {
        // The frequency chosen stays so, and what was asked for shows.
        view.at = at;
        kit::status_line(ui, "Nothing radiates in these directions", kit::StatusTone::Dim);
        let rows: Vec<Vec<String>> = pattern.iter().take(crate::reply::MAX_ROWS).map(|d| vec![degrees(d.theta), degrees(d.phi)]).collect();
        kit::text(ui, "Directions", kit::Text::Heading("fc_far_field_table"));
        crate::reply::text_table(ui, "fc_far_field_rows", &["θ (°)", "φ (°)"], &rows);
        crate::reply::more(ui, t, pattern.len());
        return None;
    }
    let mut part = parts.iter().position(|p| p.0 == kept).unwrap_or(0);
    pick(ui, "Quantity", "fc_far_field_quantity", &parts.iter().map(|p| p.1.label().to_string()).collect::<Vec<_>>(), &mut part);
    let &(k, quantity) = parts.get(part)?;
    kept = k;
    let surface = surface(&pattern, quantity, k);
    if surface.is_some() {
        kit::row(ui, "In the view", |ui| {
            kit::checkbox(ui, "", &mut in_view).backing_on_hover_text(format!(
                "Draw the pattern round the model: the largest level furthest out, {} dB under it at the centre",
                number(SPAN)
            ))
        });
    }
    // What the table lists: the cut's directions, or all of them when they make no cut.
    let mut shown = None;
    let listed: Vec<usize> = if cuts.is_empty() {
        kit::status_line(
            ui,
            "These directions make no cut to draw: ask for three or more at one φ or one θ in solve.driven's far_field",
            kit::StatusTone::Dim,
        );
        (0..pattern.len()).collect()
    } else {
        chosen = chosen.min(cuts.len() - 1);
        pick(ui, "Cut", "fc_far_field_cut", &cuts.iter().map(|c| c.name.clone()).collect::<Vec<_>>(), &mut chosen);
        let cut = cuts.get(chosen)?;
        polar(ui, t, cut, &pattern, quantity, k);
        shown = Some(cut);
        cut.directions.iter().map(|d| d.1).collect()
    };
    *view = View { at, chosen, kept, in_view };
    let rows: Vec<Vec<String>> = listed
        .iter()
        .take(crate::reply::MAX_ROWS)
        .filter_map(|&i| pattern.get(i))
        .map(|d| vec![degrees(d.theta), degrees(d.phi), text(shown.map_or_else(|| d.levels.get(k).copied().flatten(), |cut| level_on(cut, d, k)))])
        .collect();
    kit::text(ui, "Directions", kit::Text::Heading("fc_far_field_table"));
    crate::reply::text_table(ui, "fc_far_field_rows", &["θ (°)", "φ (°)", quantity.label()], &rows);
    crate::reply::more(ui, t, listed.len());
    surface.filter(|_| in_view)
}

/// A row choosing one of `names`.
fn pick(ui: &mut egui::Ui, label: &str, id: &str, names: &[String], chosen: &mut usize) {
    kit::row(ui, label, |ui| {
        let shown = names.get(*chosen).map_or("", String::as_str);
        kit::bounded_dropdown_menu(ui, id, shown, ui.available_width(), |ui| {
            for (k, name) in names.iter().enumerate() {
                if ui.selectable_label(k == *chosen, name).clicked() {
                    *chosen = k;
                }
            }
        })
    });
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    /// A short dipole along z: E_θ ∝ sin θ, directivity 1.5 sin²θ, asked for in the plane φ = 0°/180° and on θ = 90°.
    fn dipole() -> Value {
        let direction = |theta: f64, phi: f64| {
            let s = theta.to_radians().sin();
            let d = 1.5 * s * s;
            let db = (s > 1e-9).then(|| 10.0 * d.log10());
            json!({"theta": theta, "phi": phi, "e_theta": [0.0, 3.0 * s], "e_phi": [0.0, 0.0], "directivity": d, "directivity_db": db, "cross_section": null})
        };
        let mut all: Vec<Value> = (0..=6).map(|k| direction(30.0 * f64::from(k), 0.0)).collect();
        all.extend((1..6).map(|k| direction(30.0 * f64::from(k), 180.0)));
        all.extend((1..4).filter(|k| *k != 2).map(|k| direction(90.0, 90.0 * f64::from(k))));
        json!({"step": "Radiate", "stale": false, "points": [{"frequency": 1.0e9, "power": 2.0, "pattern": all,
            "peak": {"theta": 90.0, "phi": 0.0, "directivity": 1.5, "directivity_db": 1.761}}]})
    }

    /// The plane takes both its halves, θ negative on the far one, and the cone every φ at θ = 90°; two directions are no cut.
    #[test]
    fn directions_make_planes_and_cones() {
        let p = pattern(&dipole()["points"][0]);
        assert_eq!(p.len(), 14);
        let cuts = cuts(&p);
        let named: Vec<(&str, usize)> = cuts.iter().map(|c| (c.name.as_str(), c.directions.len())).collect();
        assert_eq!(named, [("φ = 0°", 12), ("θ = 90°", 4)]);
        let angles: Vec<f64> = cuts[0].directions.iter().map(|d| d.0).collect();
        assert_eq!(angles, [-150.0, -120.0, -90.0, -60.0, -30.0, 0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 180.0]);
        // The level at broadside is the dipole's 1.76 dBi, and E_θ's largest is 0 dB; along the axis there is none.
        let broadside = p.iter().find(|d| d.theta == 90.0).unwrap();
        assert!((broadside.levels[0].unwrap() - 10.0 * 1.5_f64.log10()).abs() < 1e-12);
        assert_eq!((broadside.levels[1], broadside.levels[2], broadside.levels[3]), (Some(0.0), None, None));
        assert_eq!(p[0].levels[0], None);
        // The axis splits the plane's line in two, and the cone's closes.
        assert_eq!(lines(&cuts[0], &p, 0).len(), 2);
        let ring = lines(cuts.iter().find(|c| !c.plane).unwrap(), &p, 0);
        assert_eq!((ring.len(), ring[0].len()), (1, 5));
        assert_eq!((degrees(90.000_000_001), degrees(-0.001), degrees(22.5)), ("90".into(), "0".into(), "22.5".into()));
        assert_eq!(rim(1.76), 10.0);
        assert_eq!(rim(-3.0), 0.0);
    }

    /// The levels do not depend on how large the field is, nor the cuts on whole turns in the angles.
    #[test]
    fn levels_have_no_scale_and_angles_no_turns() {
        for size in [1.0, 1e-170, 1e154, 1.7e308] {
            let p = pattern(&json!({"pattern": [{"theta": 90.0, "phi": 0.0, "e_theta": [size, 0.0], "e_phi": [0.0, 0.5 * size]}]}));
            assert_eq!(p[0].levels[1], Some(0.0), "{size}");
            assert!((p[0].levels[2].unwrap() + 20.0 * 2f64.log10()).abs() < 1e-9, "{size}: {p:?}");
        }
        let at = |theta: f64, phi: f64| Direction { theta, phi, levels: [Some(1.0); 4] };
        let cone = cuts(&[at(60.0, 0.0), at(420.0, 120.0), at(-300.0, 240.0)]);
        assert_eq!(cone.iter().map(|c| (c.name.as_str(), c.directions.len())).collect::<Vec<_>>(), [("θ = 60°", 3)]);
        // θ = 360° is the pole: no cone, and one of a plane's directions.
        assert!(cuts(&[0.0, 120.0, 240.0].map(|phi| at(360.0, phi))).is_empty());
        let plane = cuts(&[at(360.0, 0.0), at(30.0, 0.0), at(-30.0, 0.0)]);
        assert_eq!(plane[0].directions, [(-30.0, 2), (0.0, 0), (30.0, 1)]);
    }

    /// A plane borrows a pole asked for at another φ, for all but its E_θ and E_φ; its own is taken first. A cone with an
    /// arc wider than its steps left unsolved stays open.
    #[test]
    fn poles_are_shared_and_unsolved_arcs_stay_open() {
        let at = |theta: f64, phi: f64| Direction { theta, phi, levels: [Some(1.0), Some(-3.0), Some(-6.0), Some(0.0)] };
        let mut p = vec![at(0.0, 0.0), at(180.0, 270.0), at(180.0, 0.0)];
        p.extend([30.0, 60.0, 90.0].map(|theta| at(theta, 90.0)));
        let plane = cuts(&p).into_iter().find(|c| c.plane).unwrap();
        assert_eq!((plane.name.as_str(), &plane.directions[..]), ("φ = 90°", &[(0.0, 0), (30.0, 3), (60.0, 4), (90.0, 5), (180.0, 1)][..]));
        assert_eq!((level_on(&plane, &p[0], 0), level_on(&plane, &p[0], 1), level_on(&plane, &p[1], 1)), (Some(1.0), None, Some(-3.0)));

        // Its own poles count towards a plane's directions, another's do not.
        let meridian = |phi: f64| cuts(&[at(0.0, 0.0), at(90.0, phi), at(180.0, 0.0)]).iter().map(|c| c.directions.len()).collect::<Vec<_>>();
        assert_eq!((meridian(0.0), meridian(90.0)), (vec![3], vec![]));

        let cone = |phis: &[f64]| {
            let p: Vec<Direction> = phis.iter().map(|&phi| at(90.0, phi)).collect();
            let cut = cuts(&p).into_iter().find(|c| !c.plane).unwrap();
            lines(&cut, &p, 0).iter().map(Vec::len).collect::<Vec<_>>()
        };
        assert_eq!(cone(&[0.0, 100.0, 200.0]), [3]);
        assert_eq!(cone(&[0.0, 120.0, 240.0]), [4]);
        // One direction asked for at three φ is no cone.
        assert!(cuts(&[at(0.0, 0.0), at(0.0, 120.0), at(0.0, 240.0)]).iter().all(|c| c.plane));
        // A sector over φ = 0 is one line from end to end, not one across what was not solved.
        let p: Vec<Direction> = [0.0, 10.0, 350.0].map(|phi| at(90.0, phi)).to_vec();
        let cut = cuts(&p).into_iter().find(|c| !c.plane).unwrap();
        assert_eq!(lines(&cut, &p, 0).iter().map(|l| l.iter().map(|x| x.0).collect::<Vec<_>>()).collect::<Vec<_>>(), [[350.0, 0.0, 10.0]]);
    }

    /// The dipole over a whole grid, its poles given once.
    fn dipole_grid(phis: std::ops::Range<i32>) -> Vec<Direction> {
        let direction = |theta: f64, phi: f64| {
            let s = theta.to_radians().sin();
            json!({"theta": theta, "phi": phi, "e_theta": [s, 0.0], "e_phi": [0.0, 0.0], "directivity_db": (s > 1e-9).then(|| 10.0 * (1.5 * s * s).log10())})
        };
        let mut all = vec![direction(0.0, 0.0), direction(180.0, 0.0)];
        all.extend((1..6).flat_map(|i| phis.clone().map(move |j| (30.0 * f64::from(i), 30.0 * f64::from(j)))).map(|(a, b)| direction(a, b)));
        pattern(&json!({"pattern": all}))
    }

    /// The dipole's doughnut: a cell between every pair of neighbours, broadside furthest out, each direction at its level
    /// on its own ray, the axis at the centre.
    #[test]
    fn a_grid_of_directions_makes_a_surface() {
        let p = dipole_grid(0..12);
        let whole = surface(&p, Part::Directivity, 0).unwrap();
        assert_eq!((whole.points.len(), whole.cells.len()), (62, 72));
        for (d, (at, share)) in p.iter().zip(&whole.points) {
            let sin = d.theta.to_radians().sin();
            let expected = if sin < 1e-9 { 0.0 } else { (1.0 + 20.0 * sin.log10() / SPAN).max(0.0) };
            assert!((share - expected).abs() < 1e-12, "{d:?}: {share}");
            let ray = [sin * d.phi.to_radians().cos(), sin * d.phi.to_radians().sin(), d.theta.to_radians().cos()];
            assert!((0..3).all(|k| (at[k] - ray[k] * share).abs() < 1e-12), "{d:?}: {at:?}");
        }
        assert_eq!(whole.peak.as_ref().map(|p| p.1.as_str()), Some("1.761 dBi"));
        // Half a turn stays open. Without the poles' own φ, the field's parts have no cell there.
        assert_eq!(surface(&dipole_grid(0..7), Part::Directivity, 0).unwrap().cells.len(), 36);
        // So does a sector over φ = 0, across what was not solved.
        let at = |theta: f64, phi: f64| Direction { theta, phi, levels: [Some(1.0); 4] };
        let over: Vec<Direction> = [30.0, 60.0].into_iter().flat_map(|theta| [350.0, 0.0, 10.0].map(|phi| at(theta, phi))).collect();
        let over = surface(&over, Part::Directivity, 0).unwrap();
        assert_eq!(over.cells, [[1, 4, 5, 2], [0, 3, 4, 1]]);
        let theta = surface(&p, Part::Theta, 1).unwrap();
        assert_eq!((theta.cells.len(), theta.peak), (48, None));
        // The same directions with θ negative, and the poles asked for at every φ.
        let back = [at(-60.0, 0.0), at(-60.0, 90.0), at(-30.0, 0.0), at(-30.0, 90.0)];
        assert_eq!(surface(&back, Part::Directivity, 0).unwrap().cells.len(), 1);
        let ringed: Vec<Direction> = (0..12).flat_map(|j| [0.0, 90.0, 180.0].map(|theta| at(theta, 30.0 * f64::from(j)))).collect();
        assert_eq!(surface(&ringed, Part::Directivity, 0).unwrap().cells.len(), 24);
        // Two cuts, scattered directions, and a pattern with no level make none.
        assert_eq!(surface(&pattern(&dipole()["points"][0]), Part::Directivity, 0), None);
        let scattered: Vec<Direction> =
            (1..40).map(|i| Direction { theta: 4.0 * f64::from(i), phi: 7.0 * f64::from(i), levels: [Some(1.0); 4] }).collect();
        assert_eq!(surface(&scattered, Part::Directivity, 0), None);
        assert_eq!(surface(&p, Part::CrossSection, 3), None);
        assert_eq!(surface(&[], Part::Directivity, 0), None);
    }

    /// A reply is drawn as the card has it chosen before the card is drawn with it, and only when it is on.
    #[test]
    fn a_new_reply_is_in_the_view_at_once() {
        let direction = |theta: f64, phi: f64, db: f64| json!({"theta": theta, "phi": phi, "directivity_db": db});
        let reply = |db: f64| json!({"points": [{"pattern": [direction(30.0, 0.0, db), direction(30.0, 90.0, 0.0), direction(60.0, 0.0, 0.0), direction(60.0, 90.0, 0.0)]}]});
        let on = View { in_view: true, ..View::default() };
        let (a, b) = (in_view(&reply(1.0), &on).unwrap(), in_view(&reply(2.0), &on).unwrap());
        assert_ne!(a, b);
        assert_eq!((in_view(&reply(1.0), &View::default()), in_view(&json!({"points": []}), &on)), (None, None));
    }

    /// Drawn round a centre, the surface reaches the radius and no further, and keeps its colours translucent.
    #[test]
    fn the_surface_is_drawn_to_its_radius() {
        let mut s = Scene::default();
        let center = Vec3 { x: 1.0, y: 2.0, z: 3.0 };
        surface(&dipole_grid(0..12), Part::Directivity, 0).unwrap().draw(&mut s, center, 2.0, &Tokens::get(false));
        let furthest = s.fills.iter().flat_map(|f| f.tri.p).map(|p| p.dist(center)).fold(0.0, f64::max);
        assert!((furthest - 2.0).abs() < 1e-9, "{furthest}");
        assert!(s.tris.is_empty() && s.fills.iter().all(|f| f.alpha < 1.0 && f.tri.normal.is_finite()));
        assert_eq!((s.lines.len(), s.labels.len()), (132, 1));
        assert!((s.labels[0].p.dist(center) - 2.0).abs() < 1e-9);
    }

    /// θ = 0 points up and θ = 90° right (left on the far half); φ = 0 points right and φ = 90° up.
    #[test]
    fn angles_point_where_patterns_are_read() {
        let near = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]) < 1e-12;
        assert!(near(way(true, 0.0), [0.0, 1.0]) && near(way(true, 90.0), [1.0, 0.0]) && near(way(true, -90.0), [-1.0, 0.0]));
        assert!(near(way(false, 0.0), [1.0, 0.0]) && near(way(false, 90.0), [0.0, 1.0]));
    }

    /// The card draws the dipole's cut with its numbers; replies without a pattern, or malformed, never panic.
    #[test]
    fn the_card_draws_a_pattern_and_survives_a_bad_one() {
        let ctx = egui::Context::default();
        let texts = |v: &Value| {
            let mut texts = Vec::new();
            for _ in 0..2 {
                let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                    show(ui, &Tokens::get(false), v, &DisplaySystem::default(), &mut View::default());
                });
                out.textures_delta.clear();
                texts = crate::components::test_support::texts(&out.shapes.into_iter().map(|c| c.shape).collect::<Vec<_>>());
            }
            texts
        };
        let drawn = texts(&dipole());
        for words in ["φ = 0°", "Directivity (dBi)", "1.761 dBi at θ = 90°, φ = 0°"] {
            assert!(drawn.iter().any(|x| x.contains(words)), "{words}: {drawn:?}");
        }
        let one = json!({"points": [{"frequency": 1.0e9, "pattern": [{"theta": 10.0, "phi": 0.0, "directivity_db": 2.0}]}]});
        assert!(texts(&one).iter().any(|x| x.contains("make no cut")));
        for v in [json!({}), json!(null), json!({"points": [{}]}), json!({"points": [{"pattern": [{"theta": "x"}, 3]}]})] {
            texts(&v);
        }
    }
}
