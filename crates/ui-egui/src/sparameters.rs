//! The S-parameter chart: what `results.sparameters` answered, drawn over frequency in the reply's card (RFC 0001 §3.5).
//! |S| in dB or its phase, of one S-parameter or of every one a port drives, and the same numbers in a table. Only what
//! the reply holds is drawn.

use egui::{Color32, Stroke, vec2};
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

/// One S-parameter over the sweep: its name, and its level (dB) and phase (degrees) at each frequency, not a number where
/// the reply has none (a level of zero power).
#[derive(Debug, Clone, PartialEq)]
struct Curve {
    name: String,
    db: Vec<f64>,
    phase: Vec<f64>,
}

/// A reply's S-matrix over frequency.
#[derive(Debug, Clone, PartialEq)]
struct Sweep {
    ports: Vec<u64>,
    /// The frequencies, in `unit`.
    frequency: Vec<f64>,
    unit: Option<String>,
    /// S_qp at `q * ports.len() + p`.
    curves: Vec<Curve>,
}

impl Sweep {
    /// The reply `v`, its frequencies in the unit `units` settles their largest to; `None` when it has no ports or points.
    fn of(v: &Value, units: &DisplaySystem) -> Option<Sweep> {
        let ports: Vec<u64> = v["ports"].as_array()?.iter().filter_map(Value::as_u64).collect();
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
        let n = ports.len();
        let curves = (0..n * n)
            .map(|k| {
                let (q, p) = (k / n, k % n);
                Curve { name: name(&ports, q, p), db: part("db", q, p), phase: part("phase", q, p) }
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
            out.extend(self.ports.iter().enumerate().map(|(p, port)| (format!("All from port {port}"), (0..n).map(|q| q * n + p).collect())));
        }
        out.extend(self.curves.iter().enumerate().map(|(k, c)| (c.name.clone(), vec![k])));
        out
    }
}

/// S_qp by the ports' own numbers, a comma between them where one has two digits.
fn name(ports: &[u64], q: usize, p: usize) -> String {
    let port = |i: usize| ports.get(i).copied().unwrap_or_default();
    let comma = if ports.iter().any(|&n| n > 9) { "," } else { "" };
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
    let (name, mut phase): (String, bool) = ui.data(|d| d.get_temp(id)).unwrap_or_default();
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
    let quantity = |phase: bool| if phase { "Phase (°)" } else { "|S| (dB)" };
    kit::row(ui, "Quantity", |ui| {
        kit::bounded_dropdown_menu(ui, "fc_sparameters_quantity", quantity(phase), ui.available_width(), |ui| {
            for other in [false, true] {
                if ui.selectable_label(other == phase, quantity(other)).clicked() {
                    phase = other;
                }
            }
        })
    });
    let name = choices.get(chosen).map_or_else(String::new, |c| c.0.clone());
    ui.data_mut(|d| d.insert_temp(id, (name, phase)));
    let colors = [t.accent, t.ok, t.warm, t.error];
    let shown: Vec<(&Curve, Color32)> = choices.get(chosen).into_iter().flat_map(|c| &c.1).filter_map(|&k| sweep.curves.get(k)).zip(colors).collect();
    let values = |c: &Curve| if phase { c.phase.clone() } else { c.db.clone() };
    let lines: Vec<Line> = shown
        .iter()
        .flat_map(|(c, color)| pieces(&sweep.frequency, &values(c), phase).into_iter().map(|points| Line { color: *color, points }))
        .collect();
    let (response, axes) = line_plot(ui, &lines, "f", sweep.unit.as_deref(), None, t);
    let unit = if phase { "°" } else { "dB" };
    // Hover reads every curve at the nearest frequency solved.
    if let Some(at) = response.hover_pos().filter(|p| axes.rect.contains(*p)).map(|p| axes.x_of(p.x))
        && let Some((k, f)) =
            sweep.frequency.iter().enumerate().filter(|(_, f)| f.is_finite()).min_by(|a, b| (a.1 - at).abs().total_cmp(&(b.1 - at).abs()))
    {
        let mut text = vec![format!("f = {}", with_unit(number(*f), sweep.unit.as_deref()))];
        text.extend(shown.iter().map(|(c, _)| format!("{} {}", c.name, with_unit(number(value_at(&values(c), k)), Some(unit)))));
        response.backing_on_hover_text(text.join("\n"));
    }
    // Each line's colour beside its name, with the curve's largest value.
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
    let columns: Vec<Vec<f64>> = shown.iter().map(|(c, _)| values(c)).collect();
    let rows: Vec<Vec<String>> = sweep
        .frequency
        .iter()
        .enumerate()
        .take(crate::reply::MAX_ROWS)
        .map(|(k, f)| std::iter::once(number(*f)).chain(columns.iter().map(|c| number(value_at(c, k)))).collect())
        .collect();
    kit::text(ui, quantity(phase), kit::Text::Heading("fc_sparameters_table"));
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
        assert_eq!(name(&[1, 12], 1, 0), "S12,1");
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
