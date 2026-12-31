//! The solve monitor: what a running fluid solve is doing. The Results panel shows it while the
//! solve runs (header with Cancel, simulated time, steps, speed, health, forces, warnings, the stop
//! reason), the status line over the view carries its one-line summary, and the viewport draws the
//! latest vorticity preview on the model. It reads the job's live record ([`Live`]), so a record
//! read from a remote host ([`Live::from_wire`]) draws the same rows as a local one.

use std::sync::{Arc, Mutex};

use egui::{Align2, Color32, Pos2, Rect, Stroke, pos2, vec2};
use fieldcraft_engine::results::{Field, Quantity, StopReason, shown, unit_of};
use fieldcraft_model::DisplaySystem;
use fieldcraft_model::progress::{Fact, Live, Series, Stop};
use fieldcraft_model::units::Unit;
use fieldcraft_render::Scene;
use fieldcraft_render::contour::{Bands, LayerRange, banded, bands_color, layer_range, min_max};
use solidcraft_ui_kit as kit;

use crate::ModelApp;
use crate::Style;
use crate::results::{count, number, with_unit};
use crate::results_panel::{Line, line_plot};
use crate::scene::Show;
use crate::theme::{Tokens, rgb};

/// The commands whose live record is a fluid solve's monitor (a solve with no fluid step reports no steps).
const FLUID_SOLVES: [&str; 2] = ["solve.run", "solve.fluid"];
/// The series the Forces plot draws (their names start with these, one per wall group).
const DRAG: &str = "c_d:";
const LIFT: &str = "c_l:";
/// The series of the Forces section's Strouhal number.
const STROUHAL: &str = "strouhal";
/// The sparkline's height (points).
const SPARK_HEIGHT: f32 = 16.0;
/// The sparkline's width (points).
const SPARK_WIDTH: f32 = 72.0;
/// Contour bands of the live vorticity preview (the results view's default).
const PREVIEW_BANDS: u32 = fieldcraft_engine::results::DEFAULT_BANDS;
/// Seconds in a minute and an hour, for a clock reading.
const MINUTE: u64 = 60;
const HOUR: u64 = 3600;

/// Throughput and time left, from the host's clock: what `job.status` and the status line show.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pace {
    pub cell_steps_per_second: Option<f64>,
    pub ns_per_cell_step: Option<f64>,
    pub eta: Option<f64>,
}

/// The pace of a run that has taken `elapsed` seconds (set-up included): none until a step and a cell are reported.
pub fn pace(live: &Live, elapsed: f64) -> Pace {
    let cell_steps = live.cells as f64 * live.steps as f64;
    let rate = (cell_steps > 0.0 && elapsed > 0.0).then(|| cell_steps / elapsed);
    let eta = (live.steps > 0 && live.total_steps >= live.steps).then(|| elapsed * (live.total_steps - live.steps) as f64 / live.steps as f64);
    let ns = Unit::parse("ns").ok();
    let ns_per_cell_step = rate.zip(ns).and_then(|(r, ns)| Quantity::Time.express(1.0 / r, &ns).ok());
    Pace { cell_steps_per_second: rate, ns_per_cell_step, eta }
}

/// Whether the job `command` with live record `live` is a fluid solve: its steps are the monitor's.
pub fn is_fluid_run(command: &str, live: &Live) -> bool {
    FLUID_SOLVES.contains(&command) && live.total_steps > 0
}

/// A number in the results' significant figures, its fraction without trailing zeros (`0.75`, `5.945e-6`).
fn figures(v: f64) -> String {
    let text = number(v);
    let (mantissa, exponent) = match text.find('e') {
        Some(at) => text.split_at(at),
        None => (text.as_str(), ""),
    };
    let trimmed = if mantissa.contains('.') { mantissa.trim_end_matches('0').trim_end_matches('.') } else { mantissa };
    format!("{trimmed}{exponent}")
}

/// A value of `quantity` (SI) in the display units, with its unit (`12.3 s`).
fn quantity(si: f64, quantity: Quantity, units: &DisplaySystem) -> String {
    with_unit(figures(shown(quantity, si, units)), unit_of(quantity, units).as_deref())
}

/// The simulated time reached and the run's end: `12.3 s of 150 s`.
fn sim_time(live: &Live, units: &DisplaySystem) -> String {
    format!("{} of {}", quantity(live.time, Quantity::Time, units), quantity(live.end_time, Quantity::Time, units))
}

/// `m:ss`, or `h:mm:ss` from an hour.
fn clock(seconds: f64) -> String {
    let s = seconds.max(0.0).round() as u64;
    if s >= HOUR { format!("{}:{:02}:{:02}", s / HOUR, s % HOUR / MINUTE, s % MINUTE) } else { format!("{}:{:02}", s / MINUTE, s % MINUTE) }
}

/// The device's kind as the summary names it: `GPU` for `gpu: <adapter>`, `CPU` for `cpu`.
fn device_kind(device: &str) -> String {
    device.split(':').next().unwrap_or_default().trim().to_uppercase()
}

/// The one-line summary over the view: `Solving Flow · 12.3 s of 150 s · GPU · 38 ns/cell-step · 1:20 left`.
pub fn status_line(step: Option<&str>, live: &Live, elapsed: f64, units: &DisplaySystem) -> String {
    let pace = pace(live, elapsed);
    let mut parts = vec![match step.filter(|s| !s.is_empty()) {
        Some(step) => format!("Solving {step}"),
        None => "Solving".to_string(),
    }];
    parts.push(sim_time(live, units));
    let kind = device_kind(&live.device);
    if !kind.is_empty() {
        parts.push(kind);
    }
    if let Some(ns) = pace.ns_per_cell_step {
        parts.push(format!("{:.0} ns/cell-step", ns));
    }
    if let Some(eta) = pace.eta {
        parts.push(format!("{} left", clock(eta)));
    }
    parts.join(" · ")
}

/// How a run stopped, in words: `Completed after 1200 steps`, `Cancelled at step 40`,
/// `Unstable at step 40: detail`, `Limit reached: detail`.
pub fn stop_text(reason: &str, steps: u64, detail: Option<&str>) -> String {
    let with = |text: String| match detail {
        Some(d) => format!("{text}: {d}"),
        None => text,
    };
    match reason {
        "completed" => format!("Completed after {steps} steps"),
        "cancelled" => format!("Cancelled at step {steps}"),
        "unstable" => with(format!("Unstable at step {steps}")),
        "limit" => with("Limit reached".to_string()),
        other => with(format!("Stopped ({other})")),
    }
}

/// A clean finish reads dim; any other stop ends the run with a warning.
fn stop_tone(completed: bool) -> kit::StatusTone {
    if completed { kit::StatusTone::Dim } else { kit::StatusTone::Warning }
}

/// A stop's line with the time it happened: the stop reason's words, then the simulated time.
fn stop_line(stop: &Stop, steps: u64, units: &DisplaySystem) -> String {
    format!("{} · t = {}", stop_text(&stop.reason, steps, stop.detail.as_deref()), quantity(stop.time, Quantity::Time, units))
}

/// A series a force plot draws (its coefficients) or the Strouhal number: not a health row.
fn is_force(id: &str) -> bool {
    id.starts_with(DRAG) || id.starts_with(LIFT) || id == STROUHAL
}

/// The latest value of a series, as its quantity shows it.
fn latest(series: &Series) -> Option<f64> {
    series.points.last().map(|p| p[1])
}

/// A value of `si` in the unit that suits `scale` (SI magnitude): the display unit, or when it leaves `scale` outside
/// `READABLE`, the SI unit's prefixed form that suits it (`8.6 nJ` for a display unit of mJ). Values sharing a `scale`
/// share a unit.
fn readable(si: f64, scale: f64, q: Quantity, units: &DisplaySystem) -> String {
    let in_display = shown(q, scale, units);
    if !in_display.is_finite() || READABLE.contains(&in_display.abs()) || scale == 0.0 {
        return quantity(si, q, units);
    }
    let candidates = SI_PREFIXES.iter().find_map(|prefix| {
        let symbol = format!("{prefix}{}", q.si_symbol());
        let unit = Unit::parse(&symbol).ok()?;
        READABLE.contains(&q.express(scale, &unit).ok()?.abs()).then_some((symbol, unit))
    });
    match candidates {
        Some((symbol, unit)) => with_unit(figures(q.express(si, &unit).unwrap_or(f64::NAN)), Some(&symbol)),
        None => with_unit(figures(si), Some(q.si_symbol())),
    }
}

/// The magnitudes a number reads well in: engineering notation, one SI prefix step (10³, SI Brochure 9th ed. §3) wide.
const READABLE: std::ops::Range<f64> = 1.0..1000.0; // unit-factors: one SI prefix step of magnitudes, not a conversion

/// The SI prefixes tried, smallest first (those the unit table names).
const SI_PREFIXES: [&str; 6] = ["n", "µ", "m", "", "k", "M"];

/// The value of one fact or series in the display units; a whole number without a quantity is a count (`91`).
fn value_text(si: f64, quantity_name: Option<&str>, units: &DisplaySystem) -> String {
    value_in(si, si, quantity_name, units)
}

/// [`value_text`] in the unit that suits `scale`: a value and its limit pass the larger of the two.
fn value_in(si: f64, scale: f64, quantity_name: Option<&str>, units: &DisplaySystem) -> String {
    match quantity_name.and_then(Quantity::from_name) {
        Some(q) => readable(si, scale.abs(), q, units),
        None if si.fract() == 0.0 && si.abs() < COUNT_LIMIT => count(si as u64),
        None => figures(si),
    }
}

/// Above this magnitude a whole number is not shown as a count (a float's whole part stays exact below 2^mantissa digits).
const COUNT_LIMIT: f64 = (1u64 << f64::MANTISSA_DIGITS) as f64;

/// Whether a value is past its bound (a magnitude above the limit: the bounds are of magnitudes).
fn past(value: f64, limit: f64) -> bool {
    value.abs() > limit.abs()
}

/// Draw the monitor's rows for `live`: the run's numbers, health, forces, warnings and the stop. Its header (the
/// progress line with Cancel) is the caller's, so the Results panel and a test draw the same rows.
pub fn draw(ui: &mut egui::Ui, live: &Live, elapsed: f64, units: &DisplaySystem, t: &Tokens) {
    let pace = pace(live, elapsed);
    kit::scope(ui, |ui| {
        kit::value_row(ui, "Simulated time", &sim_time(live, units));
        kit::value_row(ui, "Steps", &format!("{} of {}", count(live.steps), count(live.total_steps)));
        kit::value_row(ui, "Device", if live.device.is_empty() { "Starting" } else { live.device.as_str() });
        let speed = match (pace.ns_per_cell_step, pace.cell_steps_per_second) {
            (Some(ns), Some(rate)) => format!("{:.0} ns per cell-step · {} cell-steps/s", ns, figures(rate)),
            _ => "Starting".to_string(),
        };
        kit::value_row(ui, "Speed", &speed);
        kit::value_row(ui, "Time left", &pace.eta.map_or_else(|| "—".to_string(), clock));
    });
    health(ui, live, units, t);
    forces(ui, live, units, t);
    warnings(ui, live, units);
    if let Some(stop) = &live.stop {
        kit::status_line(ui, &stop_line(stop, live.steps, units), stop_tone(stop.reason == "completed"));
    }
}

/// The run's facts and the latest value of each health series, with a sparkline of its history.
fn health(ui: &mut egui::Ui, live: &Live, units: &DisplaySystem, t: &Tokens) {
    let rows: Vec<&Series> = live.series.iter().filter(|s| !is_force(&s.id)).collect();
    if live.facts.is_empty() && rows.is_empty() {
        return;
    }
    kit::text(ui, "Health", kit::Text::Heading("fc_monitor_health"));
    kit::scope(ui, |ui| {
        for Fact { label, value, quantity: q, .. } in &live.facts {
            kit::value_row(ui, label, &value_text(*value, q.as_deref(), units));
        }
        for series in rows {
            let Some(value) = latest(series) else { continue };
            let scale = series.limit.map_or(value.abs(), |l| value.abs().max(l.abs()));
            let shown = value_in(value, scale, series.quantity.as_deref(), units);
            let over = series.limit.is_some_and(|limit| past(value, limit));
            kit::row(ui, &series.label, |ui| {
                ui.horizontal(|ui| {
                    spark(ui, series, t.accent);
                    if over {
                        ui.label(egui::RichText::new(&shown).color(t.error));
                    } else {
                        kit::text(ui, &shown, kit::Text::Cell);
                    }
                });
            });
            // The bound on its own line, so the value is whole: the record carries it, a new one shows with no change here.
            if let Some(limit) = series.limit {
                kit::value_row(ui, "  limit", &value_in(limit, scale, series.quantity.as_deref(), units));
            }
        }
    });
}

/// A series' history as a polyline in a small box (no axes): its own range, drawn in `color`.
fn spark(ui: &mut egui::Ui, series: &Series, color: Color32) {
    let (rect, _) = ui.allocate_exact_size(vec2(SPARK_WIDTH, SPARK_HEIGHT), egui::Sense::hover());
    let finite = || series.points.iter().filter(|p| p[0].is_finite() && p[1].is_finite());
    let (Some((t0, t1)), Some((v0, v1))) = (min_max(finite().map(|p| p[0])), min_max(finite().map(|p| p[1]))) else { return };
    if t0 >= t1 {
        return;
    }
    let (span_t, span_v) = (t1 - t0, if v1 > v0 { v1 - v0 } else { 1.0 });
    let at = |p: &[f64; 2]| -> Pos2 {
        let x = rect.left() + ((p[0] - t0) / span_t) as f32 * rect.width();
        let y = rect.bottom() - ((p[1] - v0) / span_v) as f32 * rect.height();
        pos2(x, y)
    };
    let points: Vec<Pos2> = finite().map(at).collect();
    ui.painter().add(egui::Shape::line(points, Stroke::new(1.5, color)));
}

/// The coefficient histories as they come in: C_d and C_l each on its own plot (their scales differ), each titled by its
/// name and latest value with its colour key; then St (or settling).
fn forces(ui: &mut egui::Ui, live: &Live, units: &DisplaySystem, t: &Tokens) {
    let strouhal = live.series.iter().find(|s| s.id == STROUHAL).and_then(latest);
    let drag: Vec<&Series> = live.series.iter().filter(|s| s.id.starts_with(DRAG)).collect();
    let lift: Vec<&Series> = live.series.iter().filter(|s| s.id.starts_with(LIFT)).collect();
    if drag.is_empty() && lift.is_empty() && strouhal.is_none() {
        return;
    }
    kit::text(ui, "Forces", kit::Text::Heading("fc_monitor_forces"));
    let time_unit = unit_of(Quantity::Time, units);
    let time = |s: f64| shown(Quantity::Time, s, units);
    let now = time(live.time);
    for (name, group, color) in [("C_d", &drag, t.accent), ("C_l", &lift, t.warm)] {
        if group.is_empty() {
            continue;
        }
        let latest_value = group.iter().find_map(|s| latest(s));
        kit::scope(ui, |ui| {
            kit::row(ui, name, |ui| {
                let k = solidcraft_theme::Tokens::get();
                let (key, _) = ui.allocate_exact_size(vec2(k.space_14, k.space_10), egui::Sense::hover());
                ui.painter().line_segment([key.left_center(), key.right_center()], Stroke::new(2.0, color));
                kit::text(ui, &latest_value.map_or_else(|| "settling".to_string(), figures), kit::Text::Cell);
            });
        });
        let lines: Vec<Line> = group.iter().map(|s| Line { color, points: s.points.iter().map(|p| (time(p[0]), p[1])).collect() }).collect();
        line_plot(ui, &lines, "t", time_unit.as_deref(), Some(now), t);
    }
    kit::scope(ui, |ui| {
        kit::value_row(ui, "Strouhal number", &strouhal.map_or_else(|| "settling".to_string(), figures));
    });
}

/// The warnings as they arrived, each with its time.
fn warnings(ui: &mut egui::Ui, live: &Live, units: &DisplaySystem) {
    for w in &live.warnings {
        kit::status_line(ui, &format!("t = {} · {}", quantity(w.time, Quantity::Time, units), w.text), kit::StatusTone::Warning);
    }
}

/// The header of a running fluid solve in the Results panel: the status on its own line (never cut), then the progress
/// meter beside Cancel. `true` when Cancel was clicked.
pub fn header(ui: &mut egui::Ui, live: &Live, units: &DisplaySystem) -> bool {
    let (name, status) = header_text(live, units);
    let fraction = if live.end_time > 0.0 { (live.time / live.end_time).clamp(0.0, 1.0) } else { 0.0 };
    kit::status_line(ui, &format!("{name} · {status}"), kit::StatusTone::Dim);
    meter_and_cancel(ui, "fc_monitor", fraction as f32)
}

/// A progress meter with Cancel at its end, across the width of `ui`; whether Cancel was clicked.
pub fn meter_and_cancel(ui: &mut egui::Ui, key: &str, fraction: f32) -> bool {
    ui.horizontal(|ui| {
        // Cancel keeps its whole label; the meter takes what is left.
        let k = solidcraft_theme::Tokens::get();
        let cancel_width = ui.painter().layout_no_wrap("Cancel".to_owned(), egui::FontId::proportional(k.font_label), k.form_ink).size().x
            + 2.0 * ui.spacing().button_padding.x;
        let meter = (ui.available_width() - cancel_width - ui.spacing().item_spacing.x).max(0.0);
        ui.allocate_ui_with_layout(vec2(meter, k.control_height), egui::Layout::left_to_right(egui::Align::Center), |ui| {
            kit::progress(ui, key, fraction)
        });
        ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
        kit::button(ui, "Cancel", kit::Button::Normal).clicked()
    })
    .inner
}

/// The header's name and status: the name is the command (`Solving`), the status the simulated time, short enough for the
/// Results card's width (the device is in the rows).
pub fn header_text(live: &Live, units: &DisplaySystem) -> (String, String) {
    ("Solving".to_string(), sim_time(live, units))
}

/// Whether the strip over the view shows: a fluid run whose Results card does not show the monitor (the card's Cancel is
/// the one then).
pub fn strip_shown(monitored: bool, card_open: bool) -> bool {
    monitored && !card_open
}

/// The Results panel's stop line for a finished fluid solve (the solve stores its result after it).
pub fn finished_banner(ui: &mut egui::Ui, reason: &StopReason, steps: u64) {
    kit::status_line(ui, &stop_text(reason.name(), steps, reason.detail()), stop_tone(matches!(reason, StopReason::Completed {})));
}

/// Whether the monitor takes the Results panel and the viewport's overlay: a fluid solve is running.
pub fn active(app: &ModelApp) -> bool {
    app.loading.as_ref().is_some_and(|l| l.progress.with_live(|live| is_fluid_run(l.command, live)))
}

/// The Results panel's monitor for the running fluid solve: its header and rows. Returns the
/// height its rows need (the card sizes to it; past the room they scroll).
pub fn body(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens) -> f32 {
    let Some(l) = app.loading.as_ref() else { return 0.0 };
    let elapsed = l.started.elapsed().as_secs_f64();
    let units = app.session.units();
    let k = solidcraft_theme::Tokens::get();
    let mut cancel = false;
    let needed = l.progress.with_live(|live| {
        let scroll = egui::ScrollArea::vertical().id_salt("fc_monitor_scroll").min_scrolled_height(0.0).auto_shrink([false, false]).show(ui, |ui| {
            egui::Frame::NONE.inner_margin(crate::context::panel_body_margin(&k)).show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = k.form_gap_y;
                cancel = header(ui, live, units);
                draw(ui, live, elapsed, units, t);
            });
        });
        scroll.content_size.y
    });
    if cancel {
        app.cancel_loading();
    }
    needed
}

/// The slab's unit normal of the running fluid solve, when it is two-dimensional (the view opens looking along it).
pub fn normal(app: &ModelApp) -> Option<[f64; 3]> {
    app.loading.as_ref().and_then(|l| l.progress.with_live(|live| live.normal))
}

/// The vorticity preview's revision (0 with none): the viewport rebuilds its scene when it changes.
pub fn revision(app: &ModelApp) -> u64 {
    app.loading.as_ref().and_then(|l| l.progress.with_live(|live| live.preview.as_ref().map(|p| p.revision))).unwrap_or(0)
}

/// What the live preview derives from one preview of the running solve: its nodes, their values and the colour range.
struct Derived {
    labels: Arc<Vec<u32>>,
    values: Arc<Vec<f32>>,
    walls: Arc<Vec<u32>>,
    field: Field,
    /// The nodes of the preview's elements, sorted, and the preview's value at each.
    nodes: Arc<Vec<u32>>,
    node_values: Vec<f64>,
    /// The automatic range over the cells not next to a wall (symmetric about zero for a signed field).
    layer: LayerRange,
}

/// The [`Derived`] of the latest preview, kept until the next one: the legend and the scene read it every frame.
#[derive(Default)]
pub struct PreviewCache(Mutex<Option<Arc<Derived>>>);

/// The preview's arrays and field, taken from the record without holding it.
struct Snapshot {
    field: String,
    labels: Arc<Vec<u32>>,
    values: Arc<Vec<f32>>,
    walls: Arc<Vec<u32>>,
}

impl Derived {
    fn of(&self, snap: &Snapshot) -> bool {
        Arc::ptr_eq(&self.labels, &snap.labels) && Arc::ptr_eq(&self.values, &snap.values) && Arc::ptr_eq(&self.walls, &snap.walls)
    }

    /// The preview's bands in SI: its automatic range, with zero mid-band for a signed field.
    fn bands(&self) -> Bands {
        let bands = Bands::new(self.layer.range.0, self.layer.range.1, PREVIEW_BANDS);
        if self.field.is_signed() { bands.centred() } else { bands }
    }
}

/// The derived data of the running solve's latest preview; `None` with no preview or outside the Results workspace. Computed once per preview (the node
/// list once per label set), whatever the frame rate.
fn derived(app: &ModelApp) -> Option<Arc<Derived>> {
    if !app.results_drawn() {
        return None;
    }
    let progress = &app.loading.as_ref()?.progress;
    let mut slot = app.preview_cache.0.lock().ok()?;
    let kept = slot.clone();
    let snap = progress.with_live(|live| {
        let p = live.preview.as_ref()?;
        let snap = Snapshot { field: p.field.clone(), labels: p.labels.clone(), values: p.values.clone(), walls: live.wall_cells.clone() };
        Some(snap)
    })?;
    if let Some(d) = kept.as_ref().filter(|d| d.of(&snap)) {
        return Some(d.clone());
    }
    let field = Field::parse(&snap.field)?;
    let model = &app.session.model;
    let nodes = match kept.filter(|d| Arc::ptr_eq(&d.labels, &snap.labels)) {
        Some(d) => d.nodes.clone(),
        None => {
            let mut nodes: Vec<u32> = snap.labels.iter().filter_map(|e| model.element(*e)).flat_map(|e| e.nodes.iter().copied()).collect();
            nodes.sort_unstable();
            nodes.dedup();
            Arc::new(nodes)
        }
    };
    let cells: Vec<f64> = snap.values.iter().map(|v| f64::from(*v)).collect();
    let node_values = fieldcraft_engine::fv::fields::cell_to_node(model, &snap.labels, &nodes, &cells);
    let layer = layer_range(&snap.labels, &cells, &snap.walls, field.is_signed());
    let d = Arc::new(Derived { labels: snap.labels, values: snap.values, walls: snap.walls, field, nodes, node_values, layer });
    *slot = Some(d.clone());
    Some(d)
}

/// The live preview's colour legend: its frame, title and bands (the range in the display unit).
struct PreviewLegend {
    frame: Rect,
    title: String,
    bands: Bands,
    /// The wall layer's extremes beyond the range, as a line under the swatches.
    wall: Option<String>,
    /// One swatch's height: squeezed when the legend would run onto the navigation bar.
    swatch_h: f32,
    /// The frame's height before the swatches are fitted to the room.
    natural_h: f32,
}

const LEGEND_SWATCH: egui::Vec2 = vec2(18.0, 9.0);
const LEGEND_PAD: f32 = 10.0;
const LEGEND_LINE: f32 = 18.0;

fn preview_legend(app: &ModelApp, painter: &egui::Painter, content: Rect) -> Option<PreviewLegend> {
    let d = derived(app)?;
    let field = d.field;
    let units = app.session.units();
    let quantity = field.quantity();
    let in_display = |v: f64| quantity.map_or(v, |q| shown(q, v, units));
    let si = d.bands();
    let bands = Bands { min: in_display(si.min), max: in_display(si.max), ..si };
    let (lo, hi) = (bands.min, bands.max);
    let wall = d.layer.wall().map(|(a, b)| format!("wall layer beyond range: {} … {}", number(in_display(a)), number(in_display(b))));
    let unit = quantity.and_then(|q| unit_of(q, units)).map(|u| format!("({u})"));
    let title = with_unit(field.label().to_string(), unit.as_deref());
    let k = solidcraft_theme::Tokens::get();
    let font = egui::FontId::proportional(k.font_body);
    let text_w = |t: &str| painter.layout_no_wrap(t.to_owned(), font.clone(), k.form_ink).size().x;
    let beside = LEGEND_SWATCH.x + LEGEND_PAD + text_w(&format!("max {}", number(hi))).max(text_w(&format!("min {}", number(lo))));
    let width = text_w(&title).max(beside).max(wall.as_deref().map_or(0.0, text_w)) + 2.0 * LEGEND_PAD;
    let height = 2.0 * LEGEND_PAD + LEGEND_LINE + LEGEND_SWATCH.y * bands.count as f32 + if wall.is_some() { LEGEND_LINE } else { 0.0 };
    let view = app.viewport.rect.unwrap_or(content);
    let avoid = crate::viewport::legend_avoid(app, painter.ctx(), content);
    let frame = app.ui.legend_anchor.frame(content, view, vec2(width, height), &avoid, LEGEND_PAD);
    let nav = crate::navigation::bar_rect(view, content);
    let fixed = height - LEGEND_SWATCH.y * bands.count as f32;
    let (frame, swatch_h) = fit_above_nav(frame, nav, content, fixed, bands.count);
    Some(PreviewLegend { frame, title, bands, wall, swatch_h, natural_h: height })
}

/// The preview legend's frame and swatch height with the swatches squeezed (down to one point) so it ends above the
/// navigation bar `nav` where it stands over it, and within `content` elsewhere; moved up when its top is already too low.
/// `fixed` is the height without the swatches.
fn fit_above_nav(frame: Rect, nav: Rect, content: Rect, fixed: f32, count: u32) -> (Rect, f32) {
    let n = count.max(1) as f32;
    let over_nav = frame.left() < nav.right() && frame.right() > nav.left();
    let limit = if over_nav { nav.top() - LEGEND_PAD } else { content.bottom() };
    let top = frame.top().min(limit - fixed - n).max(content.top());
    let swatch = ((limit - top - fixed) / n).clamp(1.0, LEGEND_SWATCH.y);
    (Rect::from_min_size(pos2(frame.left(), top), vec2(frame.width(), fixed + n * swatch)), swatch)
}

/// The legend's frame during a monitored solve (the view frames clear of it); `None` with no preview.
pub fn legend_rect(app: &ModelApp, painter: &egui::Painter, content: Rect) -> Option<Rect> {
    preview_legend(app, painter, content).map(|l| l.frame)
}

/// Draw the live preview's legend: the field and its unit, the band colours, the largest value above and the smallest below.
/// Returns its frame and its height before fitting.
pub fn draw_legend(app: &ModelApp, painter: &egui::Painter, content: Rect, t: &Tokens) -> Option<(Rect, f32)> {
    let PreviewLegend { frame, title, bands, wall, swatch_h, natural_h } = preview_legend(app, painter, content)?;
    let k = solidcraft_theme::Tokens::get();
    let font = egui::FontId::proportional(k.font_body);
    painter.rect_filled(frame, k.radius_sm, t.overlay);
    painter.text(
        frame.left_top() + vec2(LEGEND_PAD, LEGEND_PAD * 0.6),
        Align2::LEFT_TOP,
        title,
        egui::FontId::proportional(k.font_heading),
        t.overlay_text,
    );
    let stops = t.contour_stops();
    let over = rgb(t.contour_over);
    let left = frame.left() + LEGEND_PAD;
    let top = frame.top() + LEGEND_PAD + LEGEND_LINE;
    for band in 0..bands.count {
        let at = top + (bands.count - 1 - band) as f32 * swatch_h;
        let c = bands_color(&stops, over, &bands, band);
        painter.rect_filled(Rect::from_min_size(pos2(left, at), vec2(LEGEND_SWATCH.x, swatch_h)), 0.0, Color32::from_rgb(c.0, c.1, c.2));
    }
    // The range beside the ends of the swatch column.
    let x = left + LEGEND_SWATCH.x + LEGEND_PAD;
    let bottom = top + bands.count as f32 * swatch_h;
    painter.text(pos2(x, top), Align2::LEFT_TOP, format!("max {}", number(bands.max)), font.clone(), t.overlay_text);
    painter.text(pos2(x, bottom), Align2::LEFT_BOTTOM, format!("min {}", number(bands.min)), font.clone(), t.overlay_text);
    if let Some(wall) = wall {
        painter.text(pos2(left, bottom + 2.0), Align2::LEFT_TOP, wall, font, t.text_dim);
    }
    Some((frame, natural_h))
}

/// The viewport's scene for the live preview: the model's elements banded by the preview's value at their nodes, over
/// the model's display data. `None` with no preview, or when the scene shows no field (wireframe, mesh hidden).
pub fn preview_scene(app: &ModelApp, style: Style, show: Show, t: &Tokens) -> Option<Scene> {
    if style == Style::Wireframe || !show.mesh {
        return None;
    }
    let d = derived(app)?;
    let bands = d.bands();
    let display = &app.display.1;
    let mut s = crate::scene::build(display, style, show, t);
    let stops = t.contour_stops();
    let over = rgb(t.contour_over);
    let color = |band: Option<u32>| band.map_or(rgb(t.no_result), |k| bands_color(&stops, over, &bands, k));
    let at = |label: u32| d.nodes.binary_search(&label).ok().and_then(|i| d.node_values.get(i).copied()).unwrap_or(f64::NAN);
    s.tris.clear();
    for tri in &display.tris {
        banded(tri.p, tri.nodes.map(at), tri.normal, &bands, &color, &mut s.tris);
    }
    let palette = t.palette();
    s.tris.extend(fieldcraft_engine::view::context_tris(display, &palette));
    Some(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::Rect;
    use fieldcraft_model::progress::LIVE_FORMAT;

    fn units() -> DisplaySystem {
        DisplaySystem::default()
    }

    /// A run 20 s into 150 s: 1000 of 5000 steps on 526 000 cells (38 ns per cell-step), on a GPU, with C_d, C_l, a Strouhal
    /// number, a health series, one fact, a warning and the stop.
    fn running() -> Live {
        let mut live = Live {
            format: LIVE_FORMAT,
            time: 12.3,
            end_time: 150.0,
            steps: 1000,
            total_steps: 5000,
            cells: 526_000,
            device: "gpu: Test adapter".into(),
            ..Live::default()
        };
        let mut cd = Series::new("c_d:Cylinder", "C_d Cylinder", None);
        let mut cl = Series::new("c_l:Cylinder", "C_l Cylinder", None);
        for k in 0..4 {
            cd.push(f64::from(k), 1.3 + 0.01 * f64::from(k));
            cl.push(f64::from(k), 0.1 * f64::from(k));
        }
        let mut st = Series::new("strouhal", "Strouhal number", None);
        st.push(12.0, 0.165);
        let mut ke = Series::new("kinetic_energy", "Kinetic energy", Some("energy"));
        ke.push(0.0, 1.0e-6);
        ke.push(1.0, 2.0e-6);
        live.series = vec![cd, cl, st, ke];
        live.facts = vec![Fact { id: "line_bound".into(), label: "Line bound ρ".into(), value: 0.97, quantity: None }];
        live.warnings = vec![fieldcraft_model::progress::Warning { time: 3.0, text: "the convective number 0.6 is above 0.5".into() }];
        live
    }

    /// A value and its limit read in one unit, the one the larger of the two picks.
    /// The status line over the view: a golden string from a live record and its elapsed time (20 s).
    #[test]
    fn a_value_and_its_limit_share_a_unit() {
        let (value, limit): (f64, f64) = (2.436e-8, 1.31e-5);
        let scale = value.abs().max(limit.abs());
        for si in [value, limit] {
            let text = value_in(si, scale, Some("energy"), &units());
            assert!(text.ends_with("µJ"), "{text}");
        }
    }

    #[test]
    fn the_status_line_names_the_step_time_device_speed_and_time_left() {
        let live = running();
        assert_eq!(status_line(Some("Flow"), &live, 20.0, &units()), "Solving Flow · 12.3 s of 150 s · GPU · 38 ns/cell-step · 1:20 left");
    }

    /// A stop reads as its reason, its step and its detail.
    #[test]
    fn a_stop_reads_as_a_sentence() {
        assert_eq!(stop_text("completed", 1200, None), "Completed after 1200 steps");
        assert_eq!(stop_text("cancelled", 40, None), "Cancelled at step 40");
        assert_eq!(stop_text("unstable", 40, Some("the pressure solve diverged")), "Unstable at step 40: the pressure solve diverged");
        assert_eq!(stop_text("limit", 0, Some("the cell cap")), "Limit reached: the cell cap");
    }

    /// Only a fluid solve's command with steps takes the monitor.
    #[test]
    fn only_a_fluid_solve_takes_the_monitor() {
        let live = running();
        assert!(is_fluid_run("solve.run", &live));
        assert!(is_fluid_run("solve.fluid", &live));
        assert!(!is_fluid_run("mesh.hex.generate", &live));
        assert!(!is_fluid_run("solve.run", &Live::default()));
    }

    /// The pace is the one `job.status` shows: cell-steps over the elapsed time, and the time left at that rate.
    #[test]
    fn the_pace_is_cell_steps_over_elapsed_time() {
        let p = pace(&running(), 20.0);
        let want = 20.0e9 / (526_000.0 * 1000.0);
        assert!((p.ns_per_cell_step.unwrap_or(f64::NAN) - want).abs() < 1e-9);
        assert_eq!(p.eta, Some(80.0));
        assert_eq!(pace(&Live::default(), 20.0).ns_per_cell_step, None);
    }

    /// The panel draws the rows of a live record; the same record read from its wire form draws the same rows.
    #[test]
    fn the_monitor_draws_the_same_rows_from_a_wire_record() {
        let live = running();
        let wire = Live::from_wire(&serde_json::to_string(&live).unwrap_or_default()).unwrap_or_default();
        let (texts, shapes) = draw_texts(&live);
        let (wire_texts, wire_shapes) = draw_texts(&wire);
        assert_eq!(texts, wire_texts);
        assert_eq!(shapes, wire_shapes);
        for want in ["Simulated time", "Line bound ρ", "C_d", "C_l", "Strouhal number", "0.165", "Kinetic energy", "the convective number"] {
            assert!(texts.iter().any(|t| t.contains(want)), "{want} is drawn in {texts:?}");
        }
    }

    /// A run with no Strouhal estimate yet says so, and a stop shows as its sentence.
    #[test]
    fn strouhal_settles_and_the_stop_is_one_line() {
        let mut live = running();
        live.series.retain(|s| s.id != "strouhal");
        live.stop = Some(Stop { reason: "completed".into(), time: 150.0, detail: None });
        let (texts, _) = draw_texts(&live);
        assert!(texts.iter().any(|t| t == "settling"), "{texts:?}");
        assert!(texts.iter().any(|t| t.starts_with("Completed after 1000 steps")), "{texts:?}");
    }

    /// The app with the cylinder-wake sample on the Properties tab and its fluid solve running (its monitor is active), and
    /// the context it was driven with.
    fn running_fluid_solve() -> (crate::ModelApp, egui::Context) {
        let mut app = crate::ModelApp::new(fieldcraft_engine::Session::default());
        app.run("file.sample", serde_json::json!({"name": "cylinder-wake"})).unwrap();
        app.ui.select_tab(fieldcraft_engine::catalogue::Tab::Materials);
        let ctx = egui::Context::default();
        app.start_job("solve.fluid", serde_json::json!({"step": "Flow", "backend": "cpu"})).unwrap();
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(60);
        while !active(&app) {
            assert!(std::time::Instant::now() < deadline, "the solve never reported its steps");
            app.logic(&ctx);
            std::thread::sleep(std::time::Duration::from_millis(20));
        }
        (app, ctx)
    }

    /// A preview legend anchored far down (top left, offset [500, 16384]) ends above the navigation bar, from any corner.
    #[test]
    fn the_preview_legend_stays_above_the_navigation_bar() {
        let content = Rect::from_min_max(pos2(0.0, 100.0), pos2(1000.0, 700.0));
        let nav = crate::navigation::bar_rect(content, content);
        let size = vec2(180.0, 2.0 * LEGEND_PAD + LEGEND_LINE + LEGEND_SWATCH.y * 12.0);
        for corner in
            [crate::shell::Corner::TopLeft, crate::shell::Corner::TopRight, crate::shell::Corner::BottomLeft, crate::shell::Corner::BottomRight]
        {
            let anchor = crate::shell::LegendAnchor { corner, offset: [500.0, crate::shell::LegendAnchor::MAX_OFFSET] };
            let placed = anchor.frame(content, content, size, &[], LEGEND_PAD);
            let (frame, swatch) = fit_above_nav(placed, nav, content, size.y - LEGEND_SWATCH.y * 12.0, 12);
            assert!(
                content.contains_rect(frame) && (frame.bottom() <= nav.top() || frame.right() <= nav.left() || frame.left() >= nav.right()),
                "{corner:?}: {frame:?} over {nav:?}"
            );
            assert!((1.0..=LEGEND_SWATCH.y).contains(&swatch));
        }
    }

    /// A horizontal-only drag of a fitted preview legend keeps its top, bottom and swatch height.
    #[test]
    fn a_horizontal_drag_keeps_the_fitted_preview_legend_where_it_is() {
        let content = Rect::from_min_max(pos2(0.0, 100.0), pos2(1000.0, 700.0));
        let nav = crate::navigation::bar_rect(content, content);
        let (natural, fixed) = (2.0 * LEGEND_PAD + LEGEND_LINE + LEGEND_SWATCH.y * 40.0, 2.0 * LEGEND_PAD + LEGEND_LINE);
        let show = |anchor: crate::shell::LegendAnchor| {
            let placed = anchor.frame(content, content, vec2(180.0, natural), &[], LEGEND_PAD);
            fit_above_nav(placed, nav, content, fixed, 40)
        };
        let before = crate::shell::LegendAnchor { corner: crate::shell::Corner::TopLeft, offset: [400.0, 300.0] };
        let (frame, swatch) = show(before);
        assert!(frame.height() < natural, "fitted: {frame:?}");
        let moved = crate::shell::LegendAnchor::of(frame.translate(vec2(80.0, 0.0)), content, natural);
        let (after, swatch_after) = show(moved);
        assert_eq!((after.top(), after.bottom(), swatch_after), (frame.top(), frame.bottom(), swatch));
    }

    /// A fluid solve brings the Results tab up, so its monitor is seen while the solve runs.
    #[test]
    fn a_fluid_solve_brings_up_the_results_tab() {
        let (mut app, ctx) = running_fluid_solve();
        app.logic(&ctx);
        assert_eq!(app.ui.tab, fieldcraft_engine::catalogue::Tab::View);
        app.cancel_loading();
    }

    /// The Results panel has content while a fluid solve runs, so its card opens with the monitor.
    #[test]
    fn the_results_panel_is_active_during_a_fluid_solve() {
        let (mut app, ctx) = running_fluid_solve();
        // The solve brings the Results workspace up, where its monitor is drawn.
        app.logic(&ctx);
        assert!(crate::results::panel_active(&app));
        app.cancel_loading();
    }

    /// Figures drop the zeros of a fraction, a whole number without a quantity is a count, and a header is short.
    #[test]
    fn figures_are_short_and_counts_are_whole() {
        assert_eq!(figures(0.75), "0.75");
        assert_eq!(figures(5.945e-6), "5.945e-6");
        assert_eq!(value_text(91.0, None, &units()), "91");
        assert_eq!(header_text(&running(), &units()), ("Solving".to_string(), "12.3 s of 150 s".to_string()));
    }

    /// The strip shows for a fluid run only while the Results card does not show its monitor.
    #[test]
    fn the_strip_gives_way_to_the_card() {
        assert!(strip_shown(true, false));
        assert!(!strip_shown(true, true));
        assert!(!strip_shown(false, false));
    }

    /// A health row shows its bound on its own line under the value; the drawn rows name C_d and C_l on their own plots.
    #[test]
    fn a_health_row_shows_its_limit_and_forces_are_split() {
        let mut live = running();
        let mut drift = Series::new("mass_drift", "Mass drift", None);
        drift.push(0.0, 7.5e-5);
        drift.limit = Some(1e-4);
        live.series.push(drift);
        let (texts, _) = draw_texts(&live);
        assert!(texts.iter().any(|t| t == "7.5e-5") && texts.iter().any(|t| t == "1e-4"), "{texts:?}");
        assert!(texts.iter().any(|t| t == "C_d") && texts.iter().any(|t| t == "C_l"), "{texts:?}");
    }

    fn draw_texts(live: &Live) -> (Vec<String>, usize) {
        let ctx = egui::Context::default();
        let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(420.0, 1400.0))), ..Default::default() };
        let t = Tokens::get(false);
        let mut out = ctx.run_ui(raw, |ui| draw(ui, live, 20.0, &units(), &t));
        let mut texts = Vec::new();
        for clipped in &out.shapes {
            collect(&clipped.shape, &mut texts);
        }
        let count = out.shapes.len();
        out.textures_delta.clear();
        (texts, count)
    }

    fn collect(shape: &egui::Shape, out: &mut Vec<String>) {
        match shape {
            egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
            egui::Shape::Vec(v) => v.iter().for_each(|s| collect(s, out)),
            _ => {}
        }
    }
}
