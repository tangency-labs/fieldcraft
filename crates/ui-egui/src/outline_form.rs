//! The Outline Section form's picture (`model.section.outline.create` and `.edit`): the shape the form's parameters give,
//! to scale, with its size, centroid, shear centre and axes, before anything is made. It is the reply of
//! `model.section.outline.preview`, asked quietly as the form changes (`ModelApp::outline_preview`).

use egui::{Align2, FontId, Pos2, Shape, Stroke, pos2, vec2};
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{DisplaySystem, Model};
use serde_json::{Map, Value, json};
use solidcraft_ui_kit as kit;

use crate::beam_section::shown;
use crate::results::number;
use crate::theme::Tokens;

pub(crate) const CREATE: &str = "model.section.outline.create";
pub(crate) const EDIT: &str = "model.section.outline.edit";

/// What `model.section.outline.preview` replied for the open form, or why there is no such section.
pub(crate) type Previewed = Result<Value, String>;

/// The largest height of the picture and the room round the section in it.
const HEIGHT: f32 = 220.0;
const MARGIN: f32 = 22.0;
/// Points nearer than this on the screen, in points, are drawn as one.
const APART: f32 = 0.5;
/// Principal axes turned by less than this (the sine of twice the angle) are the section's own, and not drawn.
const TURNED: f64 = 1e-6; // unit-factors: a sine

/// Whether `command`'s form has the picture.
pub(crate) fn is_outline(command: &str) -> bool {
    [CREATE, EDIT].contains(&command)
}

/// The parameters of the preview, from the form's; `None` until it has a sketch, a drawing or three whole points.
pub(crate) fn query(params: &Map<String, Value>) -> Option<Value> {
    let form = fieldcraft_engine::find_command("model.section.outline.preview").and_then(|c| c.form)?;
    let given = |k: &str| params.get(k).filter(|v| !v.is_null());
    let whole =
        |v: &Value| v.as_array().is_some_and(|l| l.len() >= 3 && l.iter().all(|p| p.as_array().is_some_and(|p| !p.iter().any(Value::is_null))));
    let named = |v: &Value| v.as_str().is_some_and(|s| !s.trim().is_empty());
    let sources = [given("outline").map(whole), given("sketch").map(named), given("dxf").map(named)];
    let drawn = sources.iter().any(Option::is_some) && sources.iter().flatten().all(|ready| *ready);
    // A hole being typed waits like the outline.
    let holes = given("holes").and_then(Value::as_array).is_none_or(|h| h.iter().all(whole));
    (drawn && holes).then(|| form.iter().filter_map(|f| Some((f.key.to_string(), given(f.key)?.clone()))).collect::<Map<_, _>>().into())
}

/// The form's parameters with the drawing at `path` as its shape, in place of the one it had.
pub(crate) fn with_drawing(mut params: Map<String, Value>, path: &str) -> Map<String, Value> {
    params.retain(|k, _| !["outline", "holes", "sketch", "curves"].contains(&k.as_str()));
    params.insert("dxf".into(), json!(path));
    params
}

/// The edit command's parameters for section `name` as the model holds it, in SI; `None` for a section without an outline.
pub(crate) fn edit_params(m: &Model, name: &str) -> Option<Value> {
    let outline = m.section_outline(name)?;
    let section = m.section(name)?;
    let fieldcraft_model::SectionKind::Beam { orientation, .. } = &section.kind else { return None };
    let (outer, holes) = outline.loops.split_first()?;
    let mut params = json!({
        "name": name,
        "set": section.set,
        "material": section.material,
        "orientation": orientation,
        "outline": outer,
        "size": outline.size,
        "beam_theory": section.formulation.beam_theory,
    });
    if !holes.is_empty() {
        params["holes"] = json!(holes);
    }
    Some(params)
}

/// A (y, z) point of the reply.
fn point(v: &Value) -> Option<[f64; 2]> {
    Some([v[0].as_f64()?, v[1].as_f64()?])
}

/// The rows under the picture: a name and its text.
fn rows(v: &Value, units: &DisplaySystem) -> Vec<(&'static str, String)> {
    let length = |x: f64| shown(x, Quantity::Length, units);
    let at = |v: &Value| point(v).map(|[y, z]| format!("y {}, z {}", number(y), length(z)));
    let mut out = Vec::new();
    let mut push = |name: &'static str, text: Option<String>| out.extend(text.map(|t| (name, t)));
    push("Size", v["width"].as_f64().zip(v["height"].as_f64()).map(|(w, h)| format!("{} × {}", number(w), length(h))));
    push("Area", v["area"].as_f64().map(|a| shown(a, Quantity::Area, units)));
    push("Centroid", at(&v["centroid"]));
    push("Shear centre", at(&v["shear_centre"]));
    push("Principal axes", turned(v).and_then(|_| v["principal"]["angle"].as_f64()).map(|a| shown(a, Quantity::Angle, units)));
    push("Element size", v["size"].as_f64().map(length));
    out
}

/// The angle from y to the major principal axis, in radians, where it is not one of the section's own axes.
fn turned(v: &Value) -> Option<f64> {
    let [iy, iz, iyz] = ["iy", "iz", "iyz"].map(|k| v[k].as_f64());
    let (across, along) = (-2.0 * iyz?, iy? - iz?);
    // A square or a round section has none of its own either: no direction to show.
    let (size, all) = (across.hypot(along), iy? + iz?);
    (size > TURNED * all && across.abs() > TURNED * size).then(|| 0.5 * across.atan2(along))
}

/// The picture and its rows, or why there is none.
pub(crate) fn show(ui: &mut egui::Ui, t: &Tokens, previewed: &Previewed, units: &DisplaySystem) {
    let v = match previewed {
        Ok(v) => v,
        Err(e) => {
            kit::status_line(ui, e, kit::StatusTone::Warning);
            return;
        }
    };
    picture(ui, t, v);
    for (name, text) in rows(v, units) {
        kit::row(ui, name, |ui| kit::text(ui, &text, kit::Text::Cell));
    }
    if v["shear_centre"].is_array() {
        kit::status_line(ui, "Both centres are marked. The shear centre is from the centroid, on a coarse mesh.", kit::StatusTone::Dim);
    }
    if let Some(note) = v["note"].as_str() {
        kit::status_line(ui, note, kit::StatusTone::Dim);
    }
    if let Some(n) = v["skipped"].as_array().map(|s| s.len() as u64).filter(|n| *n > 0) {
        kit::status_line(ui, &left_out(v, n), kit::StatusTone::Warning);
    }
}

/// What of the sketch or the drawing is no part of the section: how many kinds, and the first with its reason.
fn left_out(v: &Value, n: u64) -> String {
    let first = &v["skipped"][0];
    let named = first["curve"].as_str().zip(first["why"].as_str()).map(|(curve, why)| format!(": {curve}, {why}")).unwrap_or_default();
    format!("Left out of the section, {}{named}", crate::message::count(n, "item"))
}

/// The outline to scale in its own axes, y to the right and z up, as Inspect Beam draws a cut.
fn picture(ui: &mut egui::Ui, t: &Tokens, v: &Value) {
    let loops: Vec<Vec<[f64; 2]>> =
        v["loops"].as_array().into_iter().flatten().map(|l| l.as_array().into_iter().flatten().filter_map(point).collect()).collect();
    let shear_centre = point(&v["shear_centre"]);
    // All that is marked is in the picture: the shear centre of a channel is outside its outline.
    let (mut lo, mut hi) = ([0.0f64; 2], [0.0f64; 2]);
    for p in loops.iter().flatten().chain(&shear_centre) {
        for k in [0, 1] {
            (lo[k], hi[k]) = (lo[k].min(p[k]), hi[k].max(p[k]));
        }
    }
    let [wide, high] = [hi[0] - lo[0], hi[1] - lo[1]];
    if !(wide > 0.0 && high > 0.0 && wide.is_finite() && high.is_finite()) {
        return;
    }
    let width = ui.available_width();
    let room = vec2((width - 2.0 * MARGIN).max(40.0), HEIGHT - 2.0 * MARGIN);
    let scale = (f64::from(room.x) / wide).min(f64::from(room.y) / high);
    let (rect, _) = ui.allocate_exact_size(vec2(width, (high * scale) as f32 + 2.0 * MARGIN), egui::Sense::hover());
    let painter = ui.painter_at(rect);
    let middle = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
    let place = |[y, z]: [f64; 2]| rect.center() + vec2(((y - middle[0]) * scale) as f32, ((middle[1] - z) * scale) as f32);
    let centroid = place([0.0; 2]);
    if let Some(angle) = turned(v) {
        let reach = f64::from(rect.width() + rect.height());
        for a in [angle, angle + std::f64::consts::FRAC_PI_2] {
            let to = vec2((reach * a.cos()) as f32, (-reach * a.sin()) as f32);
            // From the centroid outwards, no farther than the picture.
            let ends = [centroid - to, centroid + to].map(|p| clipped(centroid, p, rect));
            painter.extend(Shape::dashed_line(&ends, Stroke::new(1.0, t.text_dim), 6.0, 4.0));
        }
    }
    for l in &loops {
        let mut line: Vec<Pos2> = Vec::with_capacity(l.len());
        for p in l {
            let at = place(*p);
            if line.last().is_none_or(|last| last.distance(at) >= APART) {
                line.push(at);
            }
        }
        painter.add(Shape::closed_line(line, Stroke::new(1.5, t.text)));
    }
    let small = FontId::proportional(solidcraft_theme::Tokens::get().font_body);
    for (to, name) in [(vec2(22.0, 0.0), "y"), (vec2(0.0, -22.0), "z")] {
        painter.arrow(centroid, to, Stroke::new(1.0, t.accent));
        painter.text(centroid + to * 1.35, Align2::CENTER_CENTER, name, small.clone(), t.text);
    }
    painter.circle_filled(centroid, 3.0, t.accent);
    if let Some(at) = shear_centre.map(place) {
        // A cross in a ring, apart from the centroid's dot where the two are one.
        painter.circle_stroke(at, 5.0, Stroke::new(1.5, t.warm));
        for d in [vec2(5.0, 5.0), vec2(5.0, -5.0)] {
            painter.line_segment([at - d, at + d], Stroke::new(1.0, t.warm));
        }
    }
}

/// The point from `from` (in `rect`) towards `to` where the line leaves `rect`.
fn clipped(from: Pos2, to: Pos2, rect: egui::Rect) -> Pos2 {
    let d = to - from;
    let share = |from: f32, d: f32, lo: f32, hi: f32| match d {
        d if d > 0.0 => (hi - from) / d,
        d if d < 0.0 => (lo - from) / d,
        _ => 1.0,
    };
    let s = share(from.x, d.x, rect.left(), rect.right()).min(share(from.y, d.y, rect.top(), rect.bottom())).clamp(0.0, 1.0);
    pos2(from.x + s * d.x, from.y + s * d.y)
}

#[cfg(test)]
mod tests {
    use fieldcraft_engine::Session;

    use super::*;
    use crate::ModelApp;
    use crate::browser::Def;

    fn angle() -> Value {
        json!([[0, 0], [60, 0], [60, 6], [6, 6], [6, 100], [0, 100]])
    }

    /// A beam with a section of a typed angle.
    fn with_angle() -> ModelApp {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1000, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "rails", "elements": [1]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": CREATE, "params": {"name": "rail", "set": "rails", "material": "Steel", "orientation": [0, 1, 0], "outline": angle(), "beam_theory": "euler_bernoulli"}},
            {"command": "model.section.create", "params": {"name": "plain", "set": "rails", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "circle", "radius": 5}, "orientation": [0, 1, 0]}}}
        ]))
        .unwrap();
        app
    }

    #[test]
    fn the_preview_waits_for_a_shape() {
        let ask = |v: Value| query(v.as_object().unwrap());
        for waits in [
            json!({"name": "rail"}),
            json!({"sketch": ""}),
            json!({"dxf": " "}),
            json!({"outline": [[0, 0], [1, 0]]}),
            json!({"outline": [[0, 0], [1, 0], [1, null]]}),
            json!({"outline": [[0, 0], [1, 0], [1, 1]], "holes": [[[0, null]]]}),
        ] {
            assert_eq!(ask(waits.clone()), None, "{waits}");
        }
        assert_eq!(ask(json!({"name": "rail", "sketch": "Bar", "size": null, "outline": null})), Some(json!({"sketch": "Bar"})));
        assert_eq!(ask(json!({"dxf": "rail.dxf", "chord_tolerance": 0.1})), Some(json!({"dxf": "rail.dxf", "chord_tolerance": 0.1})));
        let typed = json!({"outline": [[0, 0], ["1 in", 0], [1, 1]], "size": 2, "material": "Steel"});
        assert_eq!(ask(typed), Some(json!({"outline": [[0, 0], ["1 in", 0], [1, 1]], "size": 2})));
    }

    /// The open form shows its shape, and why there is none, without a trace in the model.
    #[test]
    fn the_form_previews_its_shape_and_makes_nothing() {
        let mut app = with_angle();
        app.open_form(CREATE, json!({"outline": angle()}));
        let before = (app.session.revision(), app.session.journal.len(), app.session.undo_depth(), app.feed.newest().count());
        let seen = app.outline_preview().unwrap();
        assert_eq!((app.session.revision(), app.session.journal.len(), app.session.undo_depth(), app.feed.newest().count()), before);
        assert!(std::sync::Arc::ptr_eq(&seen, &app.outline_preview().unwrap()), "solved once for the same form");
        let v = seen.as_ref().as_ref().unwrap();
        let rows = rows(v, app.session.units());
        for name in ["Size", "Area", "Centroid", "Shear centre", "Principal axes", "Element size"] {
            assert!(rows.iter().any(|(n, _)| *n == name), "{name}: {rows:?}");
        }
        assert!(rows.iter().any(|(n, text)| *n == "Size" && text == "60.00 × 100.0 mm"), "{rows:?}");
        // The angle drawn is the reply's.
        let drawn = turned(v).unwrap();
        let principal = app.session.units().to_si(Quantity::Angle, v["principal"]["angle"].as_f64().unwrap()).unwrap();
        assert!((drawn - principal).sin().abs() < 1e-9, "{drawn} {principal}");
        app.open_form(CREATE, json!({"outline": [[0, 0], [10, 10], [10, 0], [0, 10]]}));
        let refused = app.outline_preview().unwrap();
        assert!(refused.as_ref().as_ref().unwrap_err().contains("cross"), "{refused:?}");
        app.open_form("model.section.create", json!({}));
        assert!(app.outline_preview().is_none());
    }

    /// Any reply is drawn or left out, never a panic.
    #[test]
    fn the_picture_takes_any_reply() {
        let app = with_angle();
        let good = fieldcraft_engine::cmd::section_outline_preview(&app.session, &json!({"outline": angle()})).unwrap();
        let ctx = egui::Context::default();
        let t = Tokens::get(false);
        for (reply, drawn) in [
            (Ok(good), true),
            (Ok(json!(null)), false),
            (Ok(json!({"loops": [[[0, 0]]], "shear_centre": null, "note": "why"})), false),
            (Ok(json!({"loops": [[[0, 0], [1, "x"], [1, 1]], "none"], "skipped": [1]})), true),
            (Err("the outline crosses itself".to_string()), false),
        ] {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| show(ui, &t, &reply, app.session.units()));
            out.textures_delta.clear();
            let closed = out.shapes.iter().any(|s| matches!(&s.shape, Shape::Path(p) if p.closed));
            assert_eq!(closed, drawn, "{reply:?}");
        }
    }

    /// Edit on a section with an outline opens its own form on the shape kept, and OK without a change keeps it.
    #[test]
    fn edit_and_duplicate_open_the_outline_form() {
        for system in ["default", "in-lbf-s-psi"] {
            let mut app = with_angle();
            app.run("model.units", json!({"system": system})).unwrap();
            let m = &app.session.model;
            assert_eq!(Def::Section.edit_command(m, "rail").as_deref(), Some(EDIT));
            assert_eq!(Def::Section.edit_command(m, "plain").as_deref(), Some("model.section.edit"));
            let (section, outline) = (m.section("rail").cloned().unwrap(), m.section_outline("rail").cloned().unwrap());
            let (command, params) = app.def_edit(Def::Section, "rail").unwrap();
            assert_eq!(command, EDIT);
            app.open_form(&command, params);
            assert!(app.outline_preview().unwrap().is_ok());
            app.run_dialog().unwrap();
            let same = |name: &str, app: &ModelApp| {
                let kept = app.session.model.section_outline(name).unwrap();
                assert_eq!(kept.loops.len(), outline.loops.len());
                let apart = kept.loops.iter().flatten().zip(outline.loops.iter().flatten()).map(|(a, b)| (a[0] - b[0]).hypot(a[1] - b[1]));
                assert!(apart.fold(0.0, f64::max) < 1e-12 && (kept.size - outline.size).abs() < 1e-12, "{system}: {kept:?}");
                let now = app.session.model.section(name).unwrap();
                assert_eq!((&now.set, &now.material, &now.formulation), (&section.set, &section.material, &section.formulation));
            };
            same("rail", &app);
            let (command, params) = crate::menu::duplicate_form(&app, Def::Section, "rail").unwrap();
            assert_eq!((command.as_str(), params["name"].as_str()), (CREATE, Some("rail_copy")));
            app.open_form(&command, params);
            app.run_dialog().unwrap();
            same("rail_copy", &app);
            assert_eq!(app.selected, Some((Def::Section, "rail_copy".to_string())), "what the form made is selected");
            assert_eq!(crate::menu::duplicate_form(&app, Def::Section, "plain").unwrap().0, "model.section.create");
        }
    }
}
