//! The S-parameter chart: what `results.sparameters` answered, drawn over frequency in the reply's card (RFC 0001 §3.5).
//! |S| in dB, its phase, or the Smith chart (P. H. Smith, *Transmission line calculator*, Electronics 12(1):29–31, 1939;
//! D. M. Pozar, *Microwave Engineering*, 4th ed., 2012, §2.4), of one S-parameter or of every one a port drives, and the
//! same numbers in a table. Only what the reply holds is drawn.

use egui::{Color32, Pos2, Stroke, pos2, vec2};
use fieldcraft_engine::results::{Quantity, unit_of, with_unit as titled};
use fieldcraft_model::DisplaySystem;
use serde_json::Value;
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

use crate::results::{number, number_in, with_unit};
use crate::results_panel::{Line, line_plot};
use crate::theme::Tokens;

/// Most S-parameters drawn at once: one for each line colour.
const MAX_LINES: usize = 4;

/// The Smith chart's widest side, points.
const SMITH_SIDE: f32 = 360.0;

/// The normalised resistances and reactances the Smith chart draws circles for.
const CIRCLES: [f64; 5] = [0.2, 0.5, 1.0, 2.0, 5.0];
/// Points along one of its circles.
const CIRCLE_POINTS: usize = 64;

/// What the chart draws of an S-parameter.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
enum View {
    #[default]
    Level,
    Phase,
    Smith,
}

impl View {
    const ALL: [View; 3] = [View::Level, View::Phase, View::Smith];

    fn label(self) -> &'static str {
        match self {
            View::Level => "|S| (dB)",
            View::Phase => "Phase (°)",
            View::Smith => "Smith chart",
        }
    }
}

/// One S-parameter over the sweep: its name, and its value (real, imaginary), level (dB) and phase (degrees) at each
/// frequency, not a number where the reply has none (a level of zero power).
#[derive(Debug, Clone, PartialEq)]
struct Curve {
    name: String,
    s: Vec<[f64; 2]>,
    db: Vec<f64>,
    phase: Vec<f64>,
}

/// A port, or one of a port's several modes.
#[derive(Debug, Clone, PartialEq)]
struct Drive {
    port: u64,
    /// The mode's number and name, for a port of several.
    mode: Option<(u64, String)>,
}

impl Drive {
    /// `2`, or `2:1` for a port's first mode of several.
    fn index(&self) -> String {
        match &self.mode {
            Some((n, _)) => format!("{}:{n}", self.port),
            None => self.port.to_string(),
        }
    }

    /// The rows of the reply `v`; `mode_numbers` is there when a port has several modes.
    fn all(v: &Value) -> Option<Vec<Drive>> {
        let ports: Vec<u64> = v["ports"].as_array()?.iter().filter_map(Value::as_u64).collect();
        let several = |port: u64| ports.iter().filter(|p| **p == port).count() > 1;
        let mode = |k: usize| Some((v["mode_numbers"].get(k)?.as_u64()?, v["modes"].get(k)?.as_str()?.to_string()));
        Some(ports.iter().enumerate().map(|(k, &port)| Drive { port, mode: several(port).then(|| mode(k)).flatten() }).collect())
    }
}

/// A reply's S-matrix over frequency.
#[derive(Debug, Clone, PartialEq)]
struct Sweep {
    /// What drives each column of S, and each row's port: the port's number and, where it has several, its mode's.
    ports: Vec<Drive>,
    /// The frequencies, in `unit`.
    frequency: Vec<f64>,
    unit: Option<String>,
    /// S_qp at `q * ports.len() + p`.
    curves: Vec<Curve>,
}

impl Sweep {
    /// The reply `v`, its frequencies in the unit `units` settles their largest to; `None` when it has no ports or points.
    fn of(v: &Value, units: &DisplaySystem) -> Option<Sweep> {
        let ports = Drive::all(v)?;
        let points = v["points"].as_array()?;
        if ports.is_empty() || points.is_empty() {
            return None;
        }
        let float = |x: Option<&Value>| x.and_then(Value::as_f64).unwrap_or(f64::NAN);
        let hertz: Vec<f64> = points.iter().map(|p| units.to_si(Quantity::Frequency, float(p.get("frequency"))).unwrap_or(f64::NAN)).collect();
        let settled = units.settled(Quantity::Frequency, hertz.iter().copied().filter(|f| f.is_finite()).fold(0.0, f64::max));
        let frequency = hertz.iter().map(|&f| settled.express(Quantity::Frequency, f).unwrap_or(f64::NAN)).collect();
        let part = |key: &str, q: usize, p: usize| -> Vec<f64> {
            points.iter().map(|x| float(x.get(key).and_then(|m| m.get(q)).and_then(|row| row.get(p)))).collect()
        };
        let value = |q: usize, p: usize| -> Vec<[f64; 2]> {
            let at = |x: &Value| x.get("s").and_then(|m| m.get(q)).and_then(|row| row.get(p)).cloned().unwrap_or_default();
            points.iter().map(at).map(|z| [float(z.get(0_usize)), float(z.get(1_usize))]).collect()
        };
        let n = ports.len();
        let curves = (0..n * n)
            .map(|k| {
                let (q, p) = (k / n, k % n);
                Curve { name: name(&ports, q, p), s: value(q, p), db: part("db", q, p), phase: part("phase", q, p) }
            })
            .collect();
        Some(Sweep { ports, frequency, unit: unit_of(Quantity::Frequency, &settled), curves })
    }

    /// What the chart offers, each with the curves it draws: all a port drives, where there are colours for them, then
    /// each S-parameter.
    fn choices(&self) -> Vec<(String, Vec<usize>)> {
        let n = self.ports.len();
        let mut out = Vec::new();
        if (2..=MAX_LINES).contains(&n) {
            let named = |d: &Drive| match &d.mode {
                Some((_, mode)) => format!("All from port {} ({mode})", d.index()),
                None => format!("All from port {}", d.index()),
            };
            out.extend(self.ports.iter().enumerate().map(|(p, d)| (named(d), (0..n).map(|q| q * n + p).collect())));
        }
        out.extend(self.curves.iter().enumerate().map(|(k, c)| (c.name.clone(), vec![k])));
        out
    }
}

/// S_qp by the ports' own numbers, a comma between them where one has two digits or a mode number: S21, S12,1, S2:1,1:2.
fn name(ports: &[Drive], q: usize, p: usize) -> String {
    let port = |i: usize| ports.get(i).map(Drive::index).unwrap_or_default();
    let comma = if ports.iter().any(|d| d.port > 9 || d.mode.is_some()) { "," } else { "" };
    format!("S{}{comma}{}", port(q), port(p))
}

/// The lines `ys` makes over `xs`: broken where a value is missing and, for a phase, where it wraps round from −180° to
/// 180°, which is not a change of that size.
fn pieces(xs: &[f64], ys: &[f64], phase: bool) -> Vec<Vec<(f64, f64)>> {
    let mut out: Vec<Vec<(f64, f64)>> = Vec::new();
    let mut open = false;
    for (&x, &y) in xs.iter().zip(ys) {
        if !(x.is_finite() && y.is_finite()) {
            open = false;
            continue;
        }
        match out.last_mut() {
            Some(line) if open && !(phase && line.last().is_some_and(|(_, before)| (y - before).abs() > 180.0)) => line.push((x, y)),
            _ => out.push(vec![(x, y)]),
        }
        open = true;
    }
    out
}

/// The reflection coefficient of the normalised impedance r + jx: (z − 1)/(z + 1).
fn reflection(r: f64, x: f64) -> [f64; 2] {
    let d = (r + 1.0) * (r + 1.0) + x * x;
    [(r * r - 1.0 + x * x) / d, 2.0 * x / d]
}

/// The normalised impedance (1 + Γ)/(1 − Γ) of a reflection coefficient; `None` at an open circuit.
fn impedance([re, im]: [f64; 2]) -> Option<[f64; 2]> {
    let d = (1.0 - re) * (1.0 - re) + im * im;
    let z = [(1.0 - re * re - im * im) / d, 2.0 * im / d];
    (z[0].is_finite() && z[1].is_finite()).then_some(z)
}

/// The Smith chart's grid in the reflection-coefficient plane: the unit circle and the real axis, the circles of constant
/// resistance and the arcs of constant reactance ([`CIRCLES`]).
fn smith_grid() -> Vec<Vec<[f64; 2]>> {
    // A coordinate from 0 to infinity, short of its end by one step: the end is the open circuit, [1, 0].
    let run = |f: &dyn Fn(f64) -> [f64; 2]| -> Vec<[f64; 2]> {
        let step = |k: usize| k as f64 / (CIRCLE_POINTS - k) as f64;
        (0..CIRCLE_POINTS).map(|k| f(step(k))).chain([[1.0, 0.0]]).collect()
    };
    let mut out = vec![run(&|r| reflection(r, 0.0))];
    for r in std::iter::once(0.0).chain(CIRCLES) {
        out.push(run(&|x| reflection(r, x)));
        out.push(run(&|x| reflection(r, -x)));
    }
    for x in CIRCLES {
        out.push(run(&|r| reflection(r, x)));
        out.push(run(&|r| reflection(r, -x)));
    }
    out
}

/// The Smith chart of `curves`; the pointer reads the nearest solved point: its frequency (`frequencies`, in `unit`), its
/// value and, for a reflection (`reflects`), the impedance it is, normalised as the port is.
fn smith(ui: &mut egui::Ui, t: &Tokens, curves: &[(&Curve, Color32)], frequencies: &[f64], unit: Option<&str>, reflects: &dyn Fn(&Curve) -> bool) {
    let side = ui.available_width().min(SMITH_SIDE);
    let (rect, response) = ui.allocate_exact_size(vec2(side, side), egui::Sense::hover());
    let painter = ui.painter_at(rect);
    let known = |s: &[f64; 2]| s[0].is_finite() && s[1].is_finite();
    // The unit circle fills the chart; a sample outside it (below cutoff, say) makes room.
    let reach = curves.iter().flat_map(|(c, _)| c.s.iter()).filter(|s| known(s)).fold(1.0, |m: f64, s| m.max(s[0].hypot(s[1])));
    // A hair over the unit circle, so its line is whole.
    let radius = f64::from(0.5 * side - 2.0);
    // Scaled before it is rounded: a coefficient too large for an f32 still has its place.
    let at = |s: [f64; 2]| -> Pos2 {
        let [x, y] = s.map(|c| (c / reach * radius) as f32);
        pos2(rect.center().x + x, rect.center().y - y)
    };
    for line in smith_grid() {
        painter.add(egui::Shape::line(line.into_iter().map(at).collect(), Stroke::new(1.0, t.border.gamma_multiply(0.5))));
    }
    for (c, color) in curves {
        // The sweep's start.
        if let Some(first) = c.s.first().filter(|s| known(s)) {
            painter.circle_filled(at(*first), 2.5, *color);
        }
        // Broken where a value is missing; a value alone between gaps is a dot.
        for run in c.s.split(|s| !known(s)) {
            match run {
                [] => {}
                [one] => {
                    painter.circle_filled(at(*one), 1.5, *color);
                }
                _ => {
                    painter.add(egui::Shape::line(run.iter().map(|s| at(*s)).collect(), Stroke::new(1.5, *color)));
                }
            }
        }
    }
    let Some(pointer) = response.hover_pos() else { return };
    let nearest = curves
        .iter()
        .flat_map(|(c, _)| c.s.iter().enumerate().filter(|(_, s)| known(s)).map(move |(k, s)| (*c, k, *s)))
        .min_by(|a, b| at(a.2).distance_sq(pointer).total_cmp(&at(b.2).distance_sq(pointer)));
    if let Some((c, k, s)) = nearest {
        painter.add(egui::Shape::circle_stroke(at(s), 4.0, Stroke::new(1.0, t.text)));
        let mut text = vec![format!("f = {}", with_unit(number(value_at(frequencies, k)), unit)), format!("{} = {}", c.name, complex(s))];
        if let Some(z) = impedance(s).filter(|_| reflects(c)) {
            text.push(format!("z = {} (normalised to the port)", complex(z)));
        }
        response.backing_on_hover_text(text.join("\n"));
    }
}

/// A complex number as text: `0.5 − 0.25j`.
fn complex([re, im]: [f64; 2]) -> String {
    if !(re.is_finite() && im.is_finite()) {
        return number(f64::NAN);
    }
    format!("{} {} {}j", number(re), if im < 0.0 { "−" } else { "+" }, number(im.abs()))
}

/// The curves `shown` over frequency: their phase, or their level.
fn level_or_phase(ui: &mut egui::Ui, t: &Tokens, sweep: &Sweep, shown: &[(&Curve, Color32)], phase: bool, unit: &str) {
    let values = |c: &Curve| if phase { c.phase.clone() } else { c.db.clone() };
    let lines: Vec<Line> = shown
        .iter()
        .flat_map(|(c, color)| pieces(&sweep.frequency, &values(c), phase).into_iter().map(|points| Line { color: *color, points }))
        .collect();
    let (response, axes) = line_plot(ui, &lines, "f", sweep.unit.as_deref(), None, t);
    // Hover reads every curve at the nearest frequency solved.
    if let Some(at) = response.hover_pos().filter(|p| axes.rect.contains(*p)).map(|p| axes.x_of(p.x))
        && let Some((k, f)) =
            sweep.frequency.iter().enumerate().filter(|(_, f)| f.is_finite()).min_by(|a, b| (a.1 - at).abs().total_cmp(&(b.1 - at).abs()))
    {
        let mut text = vec![format!("f = {}", with_unit(number(*f), sweep.unit.as_deref()))];
        text.extend(shown.iter().map(|(c, _)| format!("{} {}", c.name, with_unit(number(value_at(&values(c), k)), Some(unit)))));
        response.backing_on_hover_text(text.join("\n"));
    }
}

/// The chart and the table of the reply `v`.
pub(crate) fn show(ui: &mut egui::Ui, t: &Tokens, v: &Value, units: &DisplaySystem) {
    let Some(sweep) = Sweep::of(v, units) else {
        kit::status_line(ui, "The reply has no S-parameters", kit::StatusTone::Dim);
        return;
    };
    if let Some(step) = v["step"].as_str() {
        kit::row(ui, "Step", |ui| kit::text(ui, step, kit::Text::Cell));
    }
    if v["stale"] == true {
        kit::status_line(ui, "The model has changed since this step was solved: solve it again", kit::StatusTone::Warning);
    }
    // What is drawn: kept while the app runs, for a reply that still offers it.
    let id = egui::Id::unique("fc_sparameters");
    // The choice is kept by its name: another reply's ports put it elsewhere in the list.
    let (name, mut view): (String, View) = ui.data(|d| d.get_temp(id)).unwrap_or_default();
    let choices = sweep.choices();
    let mut chosen = choices.iter().position(|c| c.0 == name).unwrap_or(0);
    kit::row(ui, "S-parameter", |ui| {
        let shown = choices.get(chosen).map_or("", |c| c.0.as_str());
        kit::bounded_dropdown_menu(ui, "fc_sparameters_which", shown, ui.available_width(), |ui| {
            for (k, (label, _)) in choices.iter().enumerate() {
                if ui.selectable_label(k == chosen, label).clicked() {
                    chosen = k;
                }
            }
        })
    });
    kit::row(ui, "Quantity", |ui| {
        kit::bounded_dropdown_menu(ui, "fc_sparameters_quantity", view.label(), ui.available_width(), |ui| {
            for other in View::ALL {
                if ui.selectable_label(other == view, other.label()).clicked() {
                    view = other;
                }
            }
        })
    });
    let name = choices.get(chosen).map_or_else(String::new, |c| c.0.clone());
    ui.data_mut(|d| d.insert_temp(id, (name, view)));
    let colors = [t.accent, t.ok, t.warm, t.error];
    let shown: Vec<(&Curve, Color32)> = choices.get(chosen).into_iter().flat_map(|c| &c.1).filter_map(|&k| sweep.curves.get(k)).zip(colors).collect();
    // A Smith chart's curves are summed up by their levels.
    let phase = view == View::Phase;
    let values = |c: &Curve| if phase { c.phase.clone() } else { c.db.clone() };
    let unit = if phase { "°" } else { "dB" };
    if view == View::Smith {
        let n = sweep.ports.len();
        let reflects = |c: &Curve| (0..n).any(|p| sweep.curves.get(p * n + p).is_some_and(|own| own.name == c.name));
        smith(ui, t, &shown, &sweep.frequency, sweep.unit.as_deref(), &reflects);
    } else {
        level_or_phase(ui, t, &sweep, &shown, phase, unit);
    }
    // Each line's colour beside its name, with the curve's range.
    let k = solidcraft_theme::Tokens::get();
    for (c, color) in &shown {
        kit::row(ui, &c.name, |ui| {
            let (key, _) = ui.allocate_exact_size(vec2(k.space_14, k.space_10), egui::Sense::hover());
            ui.painter().line_segment([key.left_center(), key.right_center()], Stroke::new(2.0, *color));
            let ys = values(c);
            let (lo, hi) = ys.iter().filter(|y| y.is_finite()).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &y| (lo.min(y), hi.max(y)));
            let range = if lo > hi {
                "—".to_string()
            } else {
                let scale = lo.abs().max(hi.abs());
                format!("{} to {}", number_in(lo, scale), with_unit(number_in(hi, scale), Some(unit)))
            };
            kit::text(ui, &range, kit::Text::Cell);
        });
    }
    let first = titled("Frequency", sweep.unit.as_deref());
    let headings: Vec<&str> = std::iter::once(first.as_str()).chain(shown.iter().map(|(c, _)| c.name.as_str())).collect();
    let columns: Vec<Vec<String>> = shown
        .iter()
        .map(|(c, _)| {
            let shown = crate::reply::MAX_ROWS;
            if view == View::Smith {
                c.s.iter().take(shown).map(|s| complex(*s)).collect()
            } else {
                values(c).into_iter().take(shown).map(number).collect()
            }
        })
        .collect();
    let rows: Vec<Vec<String>> = sweep
        .frequency
        .iter()
        .enumerate()
        .take(crate::reply::MAX_ROWS)
        .map(|(k, f)| std::iter::once(number(*f)).chain(columns.iter().map(|c| c.get(k).cloned().unwrap_or_default())).collect())
        .collect();
    kit::text(ui, if view == View::Smith { "Value" } else { view.label() }, kit::Text::Heading("fc_sparameters_table"));
    crate::reply::text_table(ui, "fc_sparameters_rows", &headings, &rows);
    crate::reply::more(ui, t, sweep.frequency.len());
}

fn value_at(v: &[f64], k: usize) -> f64 {
    v.get(k).copied().unwrap_or(f64::NAN)
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    /// A two-port's reply at three frequencies, as `results.sparameters` gives it: S12 has no power at the first.
    fn two_port() -> Value {
        let point = |f: f64, db: [[Option<f64>; 2]; 2], phase: [[f64; 2]; 2]| json!({"frequency": f, "db": db, "phase": phase});
        json!({"step": "Sweep", "stale": false, "ports": [1, 2], "modes": ["TE10", "TE10"], "points": [
            point(8.0e9, [[Some(-10.0), None], [Some(-0.5), Some(-10.0)]], [[10.0, 0.0], [-170.0, 20.0]]),
            point(9.0e9, [[Some(-20.0), Some(-0.1)], [Some(-0.1), Some(-20.0)]], [[15.0, 175.0], [175.0, 25.0]]),
            point(1.0e10, [[Some(-30.0), Some(-0.2)], [Some(-0.2), Some(-30.0)]], [[20.0, 160.0], [160.0, 30.0]]),
        ]})
    }

    /// Each curve is the reply's own numbers under the ports' names: S21 is the wave leaving port 2 when port 1 is driven.
    #[test]
    fn the_curves_are_the_replys_numbers() {
        let s = Sweep::of(&two_port(), &DisplaySystem::default()).unwrap();
        let names: Vec<&str> = s.curves.iter().map(|c| c.name.as_str()).collect();
        assert_eq!(names, ["S11", "S12", "S21", "S22"]);
        assert_eq!(s.curves[2].db, [-0.5, -0.1, -0.2]);
        assert_eq!(s.curves[2].phase, [-170.0, 175.0, 160.0]);
        assert!(s.curves[1].db[0].is_nan(), "no power has no level");
        assert_eq!(s.frequency.len(), 3);
        assert!((s.frequency[2] / s.frequency[0] - 1.25).abs() < 1e-12, "{:?}", s.frequency);
        let choices = s.choices();
        assert_eq!(choices[0], ("All from port 1".to_string(), vec![0, 2]));
        assert_eq!(choices[1], ("All from port 2".to_string(), vec![1, 3]));
        assert_eq!(choices.len(), 6);
        let one = |port: u64| Drive { port, mode: None };
        assert_eq!(name(&[one(1), one(12)], 1, 0), "S12,1");
    }

    /// A port of two modes beside one of one: every curve and choice has a name of its own, for both are found by it.
    #[test]
    fn two_modes_of_a_port_have_their_own_curves() {
        let m = json!([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]]);
        let v = json!({"ports": [1, 1, 2], "mode_numbers": [1, 2, 1], "modes": ["TEM even", "TEM odd", "TEM"],
            "points": [{"frequency": 1.0e9, "db": m, "phase": m}]});
        let s = Sweep::of(&v, &DisplaySystem::default()).unwrap();
        let names: Vec<&str> = s.curves.iter().map(|c| c.name.as_str()).collect();
        assert_eq!(names, ["S1:1,1:1", "S1:1,1:2", "S1:1,2", "S1:2,1:1", "S1:2,1:2", "S1:2,2", "S2,1:1", "S2,1:2", "S2,2"]);
        assert_eq!(s.curves[3].db, [4.0]);
        let choices = s.choices();
        assert_eq!(choices[1], ("All from port 1:2 (TEM odd)".to_string(), vec![1, 4, 7]));
        assert_eq!(choices[2].0, "All from port 2");
        // A malformed reply without the numbers still draws.
        let v = json!({"ports": [1, 1], "mode_numbers": "x", "points": [{"frequency": 1.0e9, "db": m}]});
        assert_eq!(Sweep::of(&v, &DisplaySystem::default()).unwrap().curves[1].name, "S11");
    }

    /// The chart's plane: a matched load at the centre, a short and an open at its ends, an inductive load above, and the
    /// impedance read back; the grid keeps to the unit disc and its constant-r circles have Smith's centres and radii.
    #[test]
    fn the_smith_chart_maps_impedances() {
        assert_eq!(reflection(1.0, 0.0), [0.0, 0.0]);
        assert_eq!(reflection(0.0, 0.0), [-1.0, 0.0]);
        assert_eq!(reflection(0.0, 1.0), [0.0, 1.0]);
        assert_eq!(impedance([1.0, 0.0]), None);
        for z in [[0.5, -2.0], [3.0, 0.25], [0.0, 1.0]] {
            let back = impedance(reflection(z[0], z[1])).unwrap();
            assert!((back[0] - z[0]).abs() < 1e-12 && (back[1] - z[1]).abs() < 1e-12, "{z:?} {back:?}");
        }
        for r in CIRCLES {
            for x in [-3.0, 0.1, 7.0] {
                let [u, v] = reflection(r, x);
                assert!(((u - r / (1.0 + r)).hypot(v) - 1.0 / (1.0 + r)).abs() < 1e-12, "r {r} x {x}");
            }
        }
        let grid = smith_grid();
        assert_eq!(grid.len(), 1 + 2 * (1 + CIRCLES.len()) + 2 * CIRCLES.len());
        assert!(grid.iter().flatten().all(|p| p[0].hypot(p[1]) <= 1.0 + 1e-12));
        assert_eq!(complex([0.5, -0.25]), "0.5000 − 0.2500j");
    }

    /// The Smith chart draws from the reply's complex values, a missing or malformed one left out.
    #[test]
    fn the_smith_chart_draws_a_reply() {
        let v = json!({"ports": [1], "points": [{"frequency": 1.0e10, "s": [[[0.3, -0.4]]], "db": [[-6.02]], "phase": [[-53.1]]}, {"frequency": 1.1e10, "s": 4}]});
        assert_eq!(Sweep::of(&v, &DisplaySystem::default()).unwrap().curves[0].s[0], [0.3, -0.4]);
        let ctx = egui::Context::default();
        ctx.data_mut(|d| d.insert_temp(egui::Id::unique("fc_sparameters"), ("S11".to_string(), View::Smith)));
        let mut texts = Vec::new();
        for _ in 0..2 {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| show(ui, &Tokens::get(false), &v, &DisplaySystem::default()));
            out.textures_delta.clear();
            texts = crate::components::test_support::texts(&out.shapes.into_iter().map(|c| c.shape).collect::<Vec<_>>());
        }
        assert!(texts.iter().any(|x| x.contains("0.3000 − 0.4000j")), "{texts:?}");
    }

    /// A line breaks where a value is missing and where the phase wraps, not where a level jumps.
    #[test]
    fn lines_break_at_gaps_and_wraps() {
        let xs = [1.0, 2.0, 3.0];
        assert_eq!(pieces(&xs, &[-170.0, 175.0, 160.0], true), [vec![(1.0, -170.0)], vec![(2.0, 175.0), (3.0, 160.0)]]);
        assert_eq!(pieces(&xs, &[-200.0, 0.0, -1.0], false), [vec![(1.0, -200.0), (2.0, 0.0), (3.0, -1.0)]]);
        assert_eq!(pieces(&xs, &[1.0, f64::NAN, 3.0], false), [vec![(1.0, 1.0)], vec![(3.0, 3.0)]]);
    }

    /// A reply with no ports, no points or the wrong shape draws a line of text, never a panic.
    #[test]
    fn hostile_replies_never_panic() {
        let short = json!({"ports": [1, 2], "points": [{"frequency": "x", "db": [[1.0]], "phase": 3}]});
        assert!(Sweep::of(&short, &DisplaySystem::default()).is_some_and(|s| s.curves[3].db[0].is_nan()));
        let ctx = egui::Context::default();
        for v in [json!({}), json!(null), json!({"ports": [], "points": []}), short] {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| show(ui, &Tokens::get(false), &v, &DisplaySystem::default()));
            out.textures_delta.clear();
        }
    }
}
