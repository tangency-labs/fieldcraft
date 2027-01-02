//! Inspect Beam: the reply of `results.beam.section` as a picture of the cut, to scale and filled with its stress, a
//! slider that moves the cut along the member and the numbers there; and where the cut is, in the viewport.
//!
//! The slider and the choices run the command again with other parameters, so the panel, a script and MCP read the same
//! numbers.

use egui::{Align2, Color32, FontId, Pos2, Rect, Stroke, pos2, vec2};
use fieldcraft_engine::results::DEFAULT_BANDS;
use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::Quantity;
use fieldcraft_render::contour::{Bands, bands_color};
use fieldcraft_render::{Rgb, Vec3};
use serde_json::{Value, json};
use solidcraft_ui_kit::{self as kit, BackingTooltipExt as _};

use crate::ModelApp;
use crate::results::{Plot, number};
use crate::theme::Tokens;

/// How far outside a triangle a point still counts as in it, in barycentric coordinates.
const ROUND_OFF: f64 = 1e-9; // unit-factors: a share of the triangle

pub(crate) const COMMAND: &str = "results.beam.section";

/// The stresses the panel can show: the command's name, and the panel's.
const QUANTITIES: [(&str, &str); 4] = [("von_mises", "Von Mises"), ("normal", "Normal"), ("shear", "Shear"), ("utilisation", "Utilisation")];
/// The largest height of the picture, the room round the section in it and the width of its colour bar with the labels.
const HEIGHT: f32 = 260.0;
const MARGIN: f32 = 16.0;
const BAR: f32 = 12.0;
const LABELS: f32 = 58.0;

/// A cut this near a joint, as a share of the member's length, is at it.
const AT_JOINT: f64 = 1e-9; // unit-factors: a share of the length

/// The section as its reply has it.
struct Cut {
    points: Vec<[f64; 2]>,
    triangles: Vec<[u32; 3]>,
    normal: Vec<f64>,
    shear: Vec<[f64; 2]>,
    /// Empty for a pipe under pressure and an I with a thick web.
    von_mises: Vec<f64>,
    /// The stress at utilisation 1, where there is a yield strength.
    strength: Option<f64>,
}

fn numbers(v: &Value) -> Vec<f64> {
    v.as_array().into_iter().flatten().filter_map(Value::as_f64).collect()
}

impl Cut {
    /// `None` without a mesh (a `general` profile), or from a reply that does not hold together.
    fn read(v: &Value) -> Option<Cut> {
        let mesh = v.get("mesh")?;
        let points: Vec<[f64; 2]> = serde_json::from_value(mesh.get("points")?.clone()).ok()?;
        let triangles: Vec<[u32; 3]> = serde_json::from_value(mesh.get("triangles")?.clone()).ok()?;
        let normal = numbers(&mesh["normal"]);
        let shear: Vec<[f64; 2]> = numbers(&mesh["shear_y"]).into_iter().zip(numbers(&mesh["shear_z"])).map(|(y, z)| [y, z]).collect();
        let von_mises = numbers(&mesh["von_mises"]);
        let n = points.len();
        let fits = normal.len() == n && [shear.len(), von_mises.len()].iter().all(|of| [0, n].contains(of));
        let inside = triangles.iter().flatten().all(|k| (*k as usize) < n);
        let strength = v["yield_strength"].as_f64();
        (n > 0 && fits && inside).then_some(Cut { points, triangles, normal, shear, von_mises, strength })
    }

    /// Whether `quantity` can be shown.
    fn has(&self, quantity: &str) -> bool {
        match quantity {
            "von_mises" => !self.von_mises.is_empty(),
            "shear" => !self.shear.is_empty(),
            "utilisation" => !self.von_mises.is_empty() && self.strength.is_some(),
            _ => true,
        }
    }

    /// The values of `quantity` at the points.
    fn values(&self, quantity: &str) -> Vec<f64> {
        match quantity {
            "normal" => self.normal.clone(),
            "shear" => self.shear.iter().map(|[y, z]| (y * y + z * z).sqrt()).collect(),
            "utilisation" => self.von_mises.iter().map(|v| v / self.strength.unwrap_or(f64::INFINITY)).collect(),
            _ => self.von_mises.clone(),
        }
    }

    /// The legend of `values`: a normal stress about zero; von Mises and the utilisation up to the member's worst cut
    /// `worst`, so that the colours mean the same at every cut.
    fn bands(&self, quantity: &str, values: &[f64], worst: Option<f64>) -> Bands {
        let largest = values.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let worst = worst.unwrap_or(0.0);
        let bands = match quantity {
            "normal" => Bands::new(-largest, largest, DEFAULT_BANDS).centred(),
            "von_mises" => Bands::new(0.0, largest.max(worst), DEFAULT_BANDS),
            "utilisation" => Bands::new(0.0, largest.max(self.strength.map_or(0.0, |s| worst / s)), DEFAULT_BANDS),
            _ => Bands::new(0.0, largest, DEFAULT_BANDS),
        };
        bands.smoothed()
    }

    /// The corners' shares at a point (y, z) of the section, and the corners; `None` beside the material.
    fn find(&self, [y, z]: [f64; 2]) -> Option<([usize; 3], [f64; 3])> {
        self.triangles.iter().find_map(|t| {
            let t = t.map(|k| k as usize);
            let [a, b, c] = t.map(|k| self.points.get(k).copied().unwrap_or([f64::NAN; 2]));
            let side = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
            let area = side(a, b, c);
            let w = [side(b, c, [y, z]) / area, side(c, a, [y, z]) / area, side(a, b, [y, z]) / area];
            w.iter().all(|w| *w >= -ROUND_OFF).then_some((t, w))
        })
    }
}

/// A value with its unit.
pub(crate) fn shown(v: f64, q: Quantity, units: &DisplaySystem) -> String {
    let text = number(v);
    match fieldcraft_engine::results::unit_of(q, units) {
        Some(u) => format!("{text} {u}"),
        None => text,
    }
}

/// The rows under the picture: a name and its text.
fn rows(v: &Value, units: &DisplaySystem) -> Vec<(String, String)> {
    let of = |v: &Value, q: Quantity| v.as_f64().map(|x| shown(x, q, units));
    let mut out = Vec::new();
    let mut push = |name: &str, text: Option<String>| out.extend(text.map(|t| (name.to_string(), t)));
    push("Element", v["element"].as_u64().map(|e| e.to_string()));
    for (name, q) in [
        ("N", Quantity::Force),
        ("V_y", Quantity::Force),
        ("V_z", Quantity::Force),
        ("T", Quantity::Moment),
        ("M_y", Quantity::Moment),
        ("M_z", Quantity::Moment),
    ] {
        push(name, of(&v["forces"][name], q));
    }
    for (name, key) in [("Von Mises", "von_mises"), ("Most tensile", "tension"), ("Most compressive", "compression")] {
        push(name, of(&v["largest"][key]["value"], Quantity::Pressure));
    }
    let factor = &v["safety_factor"];
    push("Safety factor", factor.as_f64().map(number).or_else(|| factor.as_str().map(|_| "no stress".to_string())));
    out
}

/// The reply's one-line summary.
pub(crate) fn summary(v: &Value, units: &DisplaySystem) -> Option<String> {
    let at = shown(v["s"].as_f64()?, Quantity::Length, units);
    Some(match v["largest"]["von_mises"]["value"].as_f64() {
        Some(most) => format!("{} von Mises at {at}, in element {}", shown(most, Quantity::Pressure, units), v["element"]),
        None => format!("cut at {at}, in element {}", v["element"]),
    })
}

/// `params`, which the cut `v` was made with, with these changed: a null one is left out.
fn changed(params: &Value, v: &Value, changes: &[(&str, Value)]) -> Value {
    let mut p = params.as_object().cloned().unwrap_or_default();
    // Of the step this cut is of, also when another is shown since.
    p.insert("step".into(), v["step"].clone());
    p.extend(changes.iter().map(|(key, value)| (key.to_string(), value.clone())));
    p.retain(|_, value| !value.is_null());
    Value::Object(p)
}

/// The joint of the member the cut is at, if it is at one.
fn joint(v: &Value) -> Option<f64> {
    let (at, length) = (v["s"].as_f64()?, v["length"].as_f64()?);
    numbers(&v["joints"]).into_iter().find(|s| (s - at).abs() <= AT_JOINT * length)
}

/// The panel's content. Returns the parameters to cut with next, when something was moved or chosen.
pub(crate) fn show(ui: &mut egui::Ui, t: &Tokens, params: &Value, v: &Value, units: &DisplaySystem) -> Option<Value> {
    let mut next: Option<Value> = None;
    let with = |changes: &[(&str, Value)]| changed(params, v, changes);
    let quantity = v["quantity"].as_str().unwrap_or("von_mises");
    let cut = Cut::read(v);
    // What this section does not have is not offered.
    let has = |id: &str| cut.as_ref().is_some_and(|c| c.has(id));
    let quantity = if has(quantity) { quantity } else { "normal" };
    if let Some(cut) = &cut {
        kit::row(ui, "Stress", |ui| {
            let label = QUANTITIES.iter().find(|(id, _)| *id == quantity).map_or("", |(_, label)| label);
            kit::bounded_dropdown_menu(ui, "fc_beam_section_quantity", label, ui.available_width(), |ui| {
                for (id, label) in QUANTITIES.iter().filter(|(id, _)| has(id)) {
                    if ui.selectable_label(quantity == *id, *label).clicked() {
                        next = Some(with(&[("quantity", json!(id))]));
                    }
                }
            })
        });
        picture(ui, t, cut, quantity, v, units);
    }
    let (at, length) = (v["s"].as_f64().unwrap_or(0.0), v["length"].as_f64().unwrap_or(0.0));
    kit::row(ui, "Cut at", |ui| {
        let mut s = at;
        // The value is written below, with its unit.
        let slider = kit::Slider { show_value: false, ..Default::default() };
        if length > 0.0 && kit::slider(ui, &mut s, 0.0..=length, slider).backing_on_hover_text("Move the cut along the member").changed() {
            next = Some(with(&[("s", json!(s.clamp(0.0, length))), ("side", Value::Null)]));
        }
    });
    // A load at a joint makes the forces jump there: either side can be looked at.
    let joints = numbers(&v["joints"]);
    if !joints.is_empty() {
        kit::row(ui, "Joint", |ui| {
            let next_joint = joints.iter().copied().find(|s| *s > at + AT_JOINT * length).or(joints.first().copied());
            if let Some(s) = next_joint
                && kit::button(ui, "Next", kit::Button::Normal).backing_on_hover_text("Cut at the next joint of two elements").clicked()
            {
                next = Some(with(&[("s", json!(s)), ("side", Value::Null)]));
            }
        });
        // A row of its own: beside Next there is no room for both in a narrow panel.
        if let Some(s) = joint(v) {
            kit::row(ui, "Side", |ui| {
                for (side, label) in [("before", "Before"), ("after", "After")] {
                    if ui.selectable_label(v["side"] == side, label).on_hover_text("The element whose forces are shown").clicked() {
                        next = Some(with(&[("s", json!(s)), ("side", json!(side))]));
                    }
                }
            });
        }
    }
    kit::row(ui, "Distance", |ui| kit::text(ui, &format!("{} of {}", number(at), shown(length, Quantity::Length, units)), kit::Text::Cell));
    let worst = &v["worst"];
    if let Some(s) = worst["s"].as_f64()
        && (s != at || worst["side"] != v["side"])
        && kit::button(ui, "Go to the largest", kit::Button::Normal)
            .backing_on_hover_text("The cut with the member's largest von Mises stress")
            .clicked()
    {
        next = Some(with(&[("s", json!(s)), ("side", worst["side"].clone())]));
    }
    ui.add_space(4.0);
    for (name, text) in rows(v, units) {
        kit::row(ui, &name, |ui| kit::text(ui, &text, kit::Text::Cell));
    }
    for line in v["warnings"].as_array().into_iter().flatten().chain(v.get("left_out")).filter_map(Value::as_str) {
        kit::status_line(ui, line, kit::StatusTone::Dim);
    }
    next
}

/// The section to scale in its own axes, y to the right and z up, as seen from the member's end.
fn picture(ui: &mut egui::Ui, t: &Tokens, cut: &Cut, quantity: &str, v: &Value, units: &DisplaySystem) {
    let values = cut.values(quantity);
    let bands = cut.bands(quantity, &values, v["worst"]["value"].as_f64());
    let (stops, over) = (t.contour_stops(), crate::theme::rgb(t.contour_over));
    let band = |k: Option<u32>| k.map_or(crate::theme::rgb(t.no_result), |k| bands_color(&stops, over, &bands, k));
    let color = |v: f64| {
        let Rgb(r, g, b) = bands.color_at(v, &band);
        Color32::from_rgb(r, g, b)
    };
    let (mut y, mut z) = (0.0f64, 0.0f64);
    for p in &cut.points {
        (y, z) = (y.max(p[0].abs()), z.max(p[1].abs()));
    }
    if !(y > 0.0 && z > 0.0 && y.is_finite() && z.is_finite()) {
        return;
    }
    let width = ui.available_width();
    let room = vec2((width - LABELS - BAR - 2.0 * MARGIN).max(40.0), HEIGHT - 2.0 * MARGIN);
    let scale = (f64::from(room.x) / (2.0 * y)).min(f64::from(room.y) / (2.0 * z));
    let (rect, response) = ui.allocate_exact_size(vec2(width, (2.0 * z * scale) as f32 + 2.0 * MARGIN), egui::Sense::hover());
    let painter = ui.painter_at(rect);
    let centre = pos2(rect.left() + MARGIN + room.x / 2.0, rect.center().y);
    let place = |[y, z]: [f64; 2]| centre + vec2((y * scale) as f32, (-z * scale) as f32);
    let mut mesh = egui::Mesh::default();
    for (p, v) in cut.points.iter().zip(&values) {
        mesh.colored_vertex(place(*p), color(*v));
    }
    for [a, b, c] in &cut.triangles {
        mesh.add_triangle(*a, *b, *c);
    }
    painter.add(egui::Shape::mesh(mesh));
    let small = FontId::proportional(solidcraft_theme::Tokens::get().font_body);
    // The section's axes, from its centre.
    let axis = Stroke::new(1.0, t.text_dim);
    for (to, name) in [(vec2(22.0, 0.0), "y"), (vec2(0.0, -22.0), "z")] {
        painter.arrow(centre, to, axis);
        painter.text(centre + to * 1.35, Align2::CENTER_CENTER, name, small.clone(), t.text);
    }
    // The largest value, at its point.
    let largest = match quantity {
        "von_mises" | "utilisation" => Some(&v["largest"]["von_mises"]),
        "normal" => ["tension", "compression"]
            .map(|k| &v["largest"][k])
            .into_iter()
            .max_by(|a, b| a["value"].as_f64().unwrap_or(0.0).abs().total_cmp(&b["value"].as_f64().unwrap_or(0.0).abs())),
        _ => None,
    };
    let largest = largest.and_then(|l| Some((l["y"].as_f64()?, l["z"].as_f64()?)));
    // The reply names no point for the shear stress alone: the largest of the picture's.
    let of_picture = || cut.points.iter().zip(&values).filter(|(_, v)| **v > 0.0).max_by(|a, b| a.1.total_cmp(b.1)).map(|(p, _)| (p[0], p[1]));
    if let Some((y, z)) = if quantity == "shear" { of_picture() } else { largest } {
        let at = place([y, z]);
        painter.circle_stroke(at, 5.0, Stroke::new(3.0, t.panel));
        painter.circle_stroke(at, 5.0, Stroke::new(1.5, t.text));
    }
    // The colour bar with the ends of its range, and zero of a signed one.
    let bar = Rect::from_min_max(pos2(rect.right() - LABELS - BAR, rect.top() + MARGIN), pos2(rect.right() - LABELS, rect.bottom() - MARGIN));
    painter.add(crate::results_panel::gradient(bar, &|share| bands.color_at(bands.min * (1.0 - share) + bands.max * share, &band)));
    painter.rect_stroke(bar, 0.0, Stroke::new(1.0, t.border), egui::StrokeKind::Outside);
    let mut ticks = vec![(bar.top(), bands.max), (bar.bottom(), bands.min)];
    if bands.min < 0.0 {
        ticks.push((bar.center().y, 0.0));
    }
    for (at, value) in ticks {
        painter.text(pos2(bar.right() + 4.0, at), Align2::LEFT_CENTER, number(crate::describe::sig3(value)), small.clone(), t.text_dim);
    }
    // The stress under the pointer.
    let under = response.hover_pos().and_then(|p| cut.find([f64::from(p.x - centre.x) / scale, f64::from(centre.y - p.y) / scale]));
    if let Some((corners, w)) = under {
        let at = |values: &dyn Fn(usize) -> f64| corners.iter().zip(w).map(|(k, w)| values(*k) * w).sum::<f64>();
        let normal = at(&|k| cut.normal.get(k).copied().unwrap_or(f64::NAN));
        let [ty, tz] = [0, 1].map(|c| at(&|k| cut.shear.get(k).map_or(f64::NAN, |s| s[c])));
        response.on_hover_ui_at_pointer(|ui| {
            let mut line = |name: &str, v: f64| ui.label(format!("{name} {}", shown(v, Quantity::Pressure, units)));
            line("Normal", normal);
            if !cut.shear.is_empty() {
                line("Shear along y", ty);
                line("Shear along z", tz);
            }
            if !cut.von_mises.is_empty() {
                line("Von Mises", at(&|k| cut.von_mises.get(k).copied().unwrap_or(f64::NAN)));
            }
        });
    }
}

/// Where the cut of the open panel is: a frame round the member there, drawn over the plot of the same step.
pub(crate) fn mark(app: &ModelApp, plot: &Plot, painter: &egui::Painter, t: &Tokens) {
    // A clean capture is the picture alone.
    if !app.chrome_drawn() {
        return;
    }
    if let Some(frame) = frame(app, plot) {
        let points: Option<Vec<Pos2>> = frame.iter().map(|p| crate::viewport::to_screen(app, *p)).collect();
        if let Some(points) = points {
            painter.add(egui::Shape::convex_polygon(points.clone(), t.accent.gamma_multiply(0.25), Stroke::NONE));
            // Edge by edge: seen along the cut its corners are sharp, and a closed line's mitres would be spikes.
            for stroke in [Stroke::new(4.0, t.overlay), Stroke::new(2.0, t.accent)] {
                for (a, b) in points.iter().zip(points.iter().cycle().skip(1)) {
                    painter.line_segment([*a, *b], stroke);
                }
            }
        }
    }
}

/// Half the frame's side round a beam whose section has no outline, as a share of the model's size.
const FRAME: f64 = 0.02;

/// The corners of that frame: a rectangle in the plane of the cut, half as large again as the section, on the beam as it is
/// drawn, bent or straight.
fn frame(app: &ModelApp, plot: &Plot) -> Option<[Vec3; 4]> {
    let v = &app.reply.as_ref().filter(|r| r.command == COMMAND)?.value;
    if v["step"].as_str() != Some(plot.view.step.as_str()) {
        return None;
    }
    let node = |k: usize| v["nodes"][k].as_u64().and_then(|n| u32::try_from(n).ok()).and_then(|n| plot.node_position(n));
    let (a, b, share) = (node(0)?, node(1)?, v["fraction"].as_f64()?);
    let axes: [[f64; 3]; 3] = serde_json::from_value(v["axes"].clone()).ok()?;
    let half = match serde_json::from_value::<Vec<[f64; 2]>>(v["mesh"]["points"].clone()) {
        Ok(points) => {
            let length = |v: f64| app.session.units().to_si(Quantity::Length, v).ok();
            let most = |k: usize| points.iter().fold(0.0f64, |m, p| m.max(p[k].abs()));
            [1.5 * length(most(0))?, 1.5 * length(most(1))?]
        }
        Err(_) => [FRAME * plot.size; 2],
    };
    // A bent beam's axis and how its section turns, at the cut; its own fractions run from its first node.
    let bent = || {
        let element = v["element"].as_u64().and_then(|e| u32::try_from(e).ok())?;
        let (first, axis) = plot.display.bent.as_ref()?.axes.get(&element)?;
        let own = if v["nodes"][0].as_u64() == Some(u64::from(*first)) { share } else { 1.0 - share };
        let k = axis.partition_point(|(s, ..)| *s < own).clamp(1, axis.len().checked_sub(1)?);
        let (&(s0, p0, t0), &(s1, p1, t1)) = (axis.get(k - 1)?, axis.get(k)?);
        let u = ((own - s0) / (s1 - s0)).clamp(0.0, 1.0);
        Some((p0 + (p1 - p0) * u, t0 + (t1 - t0) * u))
    };
    let (at, turn) = bent().unwrap_or((a + (b - a) * share, Vec3::ZERO));
    let [y, z] = [(axes[1], half[0]), (axes[2], half[1])].map(|(axis, half)| {
        let axis = Vec3::from(axis);
        (axis + turn.cross(axis)) * half
    });
    Some([at - y - z, at + y - z, at + y + z, at - y + z])
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_engine::Session;

    /// A cantilever of two elements under a sideways and a downward force, solved and shown.
    fn cantilever() -> ModelApp {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [500, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1000, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": [2, 3]}},
            {"command": "model.set.create", "params": {"name": "beam", "elements": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [3]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "beam", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "i", "height": 200, "width": 100, "web": 6, "flange": 10}, "orientation": [0, 1, 0]}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "P", "type": "force", "target": {"set": "tip"}, "vector": [0, 500, -9000]}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["P"]}}
        ]))
        .unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        ModelApp::new(s)
    }

    /// The command's reply opens the panel; the picture has the section's values and only what it can show.
    #[test]
    fn the_panel_shows_the_cut_of_its_reply() {
        let mut app = cantilever();
        app.run(COMMAND, json!({"element": 2, "s": 250})).unwrap();
        let reply = app.reply.clone().expect("the cut opens in the panel");
        assert_eq!(reply.command, COMMAND);
        let cut = Cut::read(&reply.value).unwrap();
        assert!(cut.has("von_mises") && cut.has("normal") && !cut.has("utilisation"), "no yield strength");
        let most = reply.value["largest"]["von_mises"]["value"].as_f64().unwrap();
        let values = cut.values("von_mises");
        let top = values.iter().copied().fold(0.0, f64::max);
        assert!(top <= 1.003 * most && top > 0.97 * most);
        // The colours run to the member's worst cut, at the clamp, a third above the one here.
        let worst = reply.value["worst"]["value"].as_f64().unwrap();
        assert!(worst > 1.2 * most && cut.bands("von_mises", &values, Some(worst)).max == worst);
        let signed = cut.bands("normal", &cut.values("normal"), Some(worst));
        assert!(signed.diverging && signed.min == -signed.max);
        // In the web's middle there is a point; beside the web there is none.
        let (corners, w) = cut.find([0.0, 10.0]).unwrap();
        assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-9 && corners.iter().all(|k| cut.points[*k][0].abs() <= 3.0 + 1e-9));
        assert!(cut.find([30.0, 0.0]).is_none());
        let rows = rows(&reply.value, app.session.units());
        assert!(rows.iter().any(|(k, v)| k == "V_z" && v.ends_with('N')) && !rows.iter().any(|(k, _)| k == "Safety factor"), "{rows:?}");
        assert!(summary(&reply.value, app.session.units()).unwrap().contains("in element 1"));
    }

    /// The cut's frame stands across the member where the cut is, and only over the plot of its step.
    #[test]
    fn the_cut_is_marked_on_the_member() {
        let mut app = cantilever();
        app.run("results.beam.show", json!({"quantity": "von_mises"})).unwrap();
        app.run(COMMAND, json!({"element": 2, "s": 750})).unwrap();
        let plot = app.plot().expect("a plot");
        let corners = frame(&app, &plot).unwrap();
        for c in corners {
            assert!((c.x - 0.75).abs() < 1e-12 && (c.y.abs() - 0.075).abs() < 1e-12 && (c.z.abs() - 0.15).abs() < 1e-12, "{c:?}");
        }
        app.reply = None;
        assert!(frame(&app, &plot).is_none());
    }

    /// What the slider, the joint's sides and the stress change is a cut the command makes, of the same step.
    #[test]
    fn a_change_in_the_panel_is_a_cut() {
        let mut app = cantilever();
        app.run(COMMAND, json!({"element": 2, "s": 500, "side": "before"})).unwrap();
        let (params, v) = (json!({"element": 2, "s": 500, "side": "before"}), app.reply.clone().unwrap().value);
        assert_eq!((v["side"].as_str(), v["element"].as_u64(), joint(&v)), (Some("before"), Some(1), Some(500.0)));
        for (changes, side, element, s) in [
            (vec![("s", json!(620.0)), ("side", Value::Null)], "after", 2, 620.0),
            (vec![("s", json!(500.0)), ("side", json!("after"))], "after", 2, 500.0),
            (vec![("quantity", json!("shear"))], "before", 1, 500.0),
        ] {
            let p = changed(&params, &v, &changes);
            assert!(p.as_object().unwrap().values().all(|v| !v.is_null()) && p["step"] == "Load", "{p}");
            app.run(COMMAND, p).unwrap();
            let cut = app.reply.clone().unwrap().value;
            assert_eq!((cut["side"].as_str(), cut["element"].as_u64(), cut["s"].as_f64()), (Some(side), Some(element), Some(s)), "{cut}");
        }
    }

    /// With a yield strength the utilisation stays on offer where nothing is stressed.
    #[test]
    fn an_unstressed_cut_has_a_utilisation() {
        let mesh = json!({"points": [[0, 0], [1, 0], [0, 1]], "triangles": [[0, 1, 2]], "normal": [0, 0, 0], "shear_y": [0, 0, 0], "shear_z": [0, 0, 0], "von_mises": [0, 0, 0]});
        let cut = Cut::read(&json!({"mesh": mesh, "yield_strength": 235, "safety_factor": "infinity"})).unwrap();
        assert!(cut.has("utilisation") && cut.values("utilisation") == [0.0; 3]);
    }

    /// An I with a thick web offers its normal stress alone.
    #[test]
    fn a_cut_without_shear_offers_the_normal_stress() {
        let mesh = json!({"points": [[0, 0], [1, 0], [0, 1]], "triangles": [[0, 1, 2]], "normal": [1, 2, 3], "shear_y": null, "shear_z": null, "von_mises": null});
        let cut = Cut::read(&json!({"mesh": mesh, "yield_strength": null})).unwrap();
        assert!(cut.has("normal") && ["shear", "von_mises", "utilisation"].iter().all(|q| !cut.has(q)));
    }

    /// A reply that does not hold together is drawn as no picture, never a panic.
    #[test]
    fn a_broken_reply_has_no_picture() {
        for mesh in [
            json!(null),
            json!({"points": [[0, 0]], "triangles": [[0, 1, 2]], "normal": [1], "shear_y": [0], "shear_z": [0]}),
            json!({"points": [[0, 0]], "triangles": [], "normal": [], "shear_y": [], "shear_z": []}),
            json!({"points": "none"}),
        ] {
            assert!(Cut::read(&json!({"mesh": mesh})).is_none());
        }
    }
}
