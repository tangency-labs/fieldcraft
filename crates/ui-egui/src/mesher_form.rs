//! What a mesher's form on the ribbon (Hex, Tet, Surface, Octree) draws in place of its size,
//! body and order fields: the Size box (the size the mesher will use, and where to change it), a
//! Bodies row (every body, or the picked ones), an Order row, and an Advanced fold for the tuning
//! fields. The mesher's `size` is left out, so it meshes at the global size (Seed › Global Size),
//! refined by seeds and local sizes.

use egui::{Id, RichText};
use fieldcraft_engine::schema::{Field, Kind};
use serde_json::{Map, Value, json};
use solidcraft_ui_kit as kit;

use crate::ModelApp;

/// Whether command `id` is a mesher whose form this module draws.
pub(crate) fn is_mesher(id: &str) -> bool {
    matches!(id, "mesh.hex.generate" | "mesh.tet.generate" | "mesh.shell" | "mesh.hex.octree")
}

/// The fields the card draws itself: the size (the Size box), the bodies and the order (rows).
const OWN: [&str; 4] = ["size", "body", "bodies", "order"];

/// The fields that stay in the form's body: how the mesh is built, not how it is tuned.
const MAIN: [&str; 3] = ["method", "quality", "kind"];

/// The tuning fields of `fields`, folded under Advanced.
fn advanced(fields: &'static [Field]) -> Vec<&'static str> {
    fields.iter().map(|f| f.key).filter(|k| !k.is_empty() && !OWN.contains(k) && !MAIN.contains(k)).collect()
}

/// The fields the form's body hides: the card's own and the Advanced ones.
pub(crate) fn hidden_main(fields: &'static [Field]) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = OWN.to_vec();
    out.extend(advanced(fields));
    out
}

/// The fields the Advanced fold hides: every one but the tuning fields.
pub(crate) fn hidden_advanced(fields: &'static [Field]) -> Vec<&'static str> {
    let tuning = advanced(fields);
    fields.iter().map(|f| f.key).filter(|k| !tuning.contains(k)).collect()
}

/// What the Size box says: the global size in the display units, and what refines it.
pub(crate) struct SizeLine {
    /// "Global 5 mm"; `None`: no global size.
    pub global: Option<String>,
    /// "refined by 3 edge seeds and 1 local size", when anything refines it.
    pub refined: Option<String>,
    /// The model has edge or face seeds (a size for the edges they cover).
    pub seeded: bool,
}

/// `n` `thing`s: the plural takes an s.
fn count(n: usize, thing: &str) -> String {
    format!("{n} {thing}{}", if n == 1 { "" } else { "s" })
}

pub(crate) fn size_line(app: &ModelApp) -> SizeLine {
    let m = &app.session.model;
    let global =
        m.global_size().and_then(|g| fieldcraft_model::units::Quantity::Length.format(g, app.session.units()).ok()).map(|g| format!("Global {g}"));
    let (seeds, locals) = (m.seeds().len(), m.size_controls().len());
    let parts: Vec<String> = [(seeds, "edge seed"), (locals, "local size")].into_iter().filter(|(n, _)| *n > 0).map(|(n, t)| count(n, t)).collect();
    let refined = (!parts.is_empty()).then(|| format!("refined by {}", parts.join(" and ")));
    SizeLine { global, refined, seeded: seeds > 0 }
}

/// The Size box, bordered: the size line and its link in the `accent` ("Change in Seed ›", or
/// "Set a global size ›" when none is set); returns whether the link was clicked.
pub(crate) fn size_box(ui: &mut egui::Ui, line: &SizeLine, accent: egui::Color32) -> bool {
    let k = solidcraft_theme::Tokens::get();
    crate::set_form::small_label(ui, "Size");
    let frame = egui::Frame::new()
        .fill(k.control_fill)
        .stroke(egui::Stroke::new(1.0, k.control_border))
        .corner_radius(k.radius_md)
        .inner_margin(egui::Margin::same(k.space_8 as i8));
    let mut clicked = false;
    let shown = frame.show(ui, |ui| {
        ui.set_width(ui.available_width());
        let (text, link) = match &line.global {
            Some(g) => (g.as_str(), "Change in Seed ›"),
            None => ("Not set", "Set a global size ›"),
        };
        ui.label(RichText::new(text).strong().color(k.form_ink));
        if let Some(refined) = &line.refined {
            ui.add(egui::Label::new(RichText::new(refined).size(k.font_small).color(k.text_dim)).wrap());
        }
        let response = ui
            .add(egui::Label::new(RichText::new(link).size(k.font_small).color(accent)).sense(egui::Sense::click()))
            .on_hover_cursor(egui::CursorIcon::PointingHand);
        solidcraft_ui_registry::publish_target("form:size:link", response.rect);
        clicked = response.clicked();
    });
    solidcraft_ui_registry::publish_target("form:size", shown.response.rect);
    ui.add_space(k.space_6);
    clicked
}

/// The Bodies row: Every body, or Picked (the picks flow in, `ModelApp::follow_form_picks`).
/// Returns whether `params` changed.
pub(crate) fn bodies_row(ui: &mut egui::Ui, params: &mut Map<String, Value>) -> bool {
    let picked = ["body", "bodies"].iter().any(|k| params.get(*k).is_some_and(|v| !v.is_null()));
    let index = usize::from(picked);
    let Some(chosen) = crate::pick_form::options_row(ui, "Bodies", &["Every body", "Picked"], &["form:bodies:every", "form:bodies:picked"], index)
    else {
        return false;
    };
    params.remove("body");
    params.remove("bodies");
    if chosen == 1 {
        // An empty list holds the choice until a body is picked.
        params.insert("bodies".into(), json!([]));
    }
    true
}

/// The Order row: Linear or Quadratic, written as the mesher's own `order` field takes it (a
/// choice of names, or 1 and 2). Nothing for a mesher without one. Returns whether `params`
/// changed.
pub(crate) fn order_row(ui: &mut egui::Ui, fields: &[Field], params: &mut Map<String, Value>) -> bool {
    let Some(field) = fields.iter().find(|f| f.key == "order") else { return false };
    let values = match field.kind {
        Kind::Choice(_) => [json!("linear"), json!("quadratic")],
        _ => [json!(1), json!(2)],
    };
    let now = params.get("order");
    let index = usize::from(now.is_some_and(|v| *v == values[1]));
    let Some(chosen) = crate::pick_form::options_row(ui, "Order", &["Linear", "Quadratic"], &["form:order:linear", "form:order:quadratic"], index)
    else {
        return false;
    };
    let Some(value) = values.get(chosen) else { return false };
    params.insert("order".into(), value.clone());
    true
}

/// The Advanced fold's header, closed by default and kept per opening (`form`); returns whether
/// it is open.
pub(crate) fn advanced_fold(ui: &mut egui::Ui, form: Id) -> bool {
    let k = solidcraft_theme::Tokens::get();
    let id = form.with("advanced_open");
    let mut open = ui.data(|d| d.get_temp::<bool>(id)).unwrap_or(false);
    let (rect, response) = ui.allocate_exact_size(egui::vec2(ui.available_width(), kit::row_height()), egui::Sense::click());
    kit::disclosure(ui.painter(), egui::pos2(rect.left() + k.space_8, rect.center().y), open, k.text_dim);
    ui.painter().text(
        egui::pos2(rect.left() + 2.0 * k.space_8, rect.center().y),
        egui::Align2::LEFT_CENTER,
        "Advanced",
        egui::FontId::proportional(k.font_label),
        k.form_ink,
    );
    solidcraft_ui_registry::publish_target("form:advanced", rect);
    if response.clicked() {
        open = !open;
        ui.data_mut(|d| d.insert_temp(id, open));
    }
    open
}

/// The plain line Run waits with: the picks while Bodies is on Picked, then a size, when there is
/// no global size and no seed to size the edges.
pub(crate) fn waits(params: &Map<String, Value>, line: &SizeLine) -> Option<&'static str> {
    let empty =
        |k: &str| params.get(k).is_none_or(|v| v.is_null() || v.as_str().is_some_and(str::is_empty) || v.as_array().is_some_and(Vec::is_empty));
    let picked = ["body", "bodies"].iter().any(|k| params.get(*k).is_some_and(|v| !v.is_null()));
    if picked && empty("body") && empty("bodies") {
        Some("Click the bodies to mesh in the view.")
    } else if line.global.is_none() && !line.seeded {
        Some("Set a global size in Seed, or seed every edge.")
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The tet form keeps its method-free main fields in the body, folds its tuning fields under
    /// Advanced, and draws size, bodies and order itself; Run waits for a size or the picks.
    #[test]
    fn the_mesher_form_splits_its_fields() {
        let Some(tet) = fieldcraft_engine::find_command("mesh.tet.generate").and_then(|c| c.form) else { panic!("the tet form") };
        let main = hidden_main(tet);
        let fold = hidden_advanced(tet);
        for key in ["size", "body", "bodies", "order", "tolerance", "weld", "weld_distance", "feature_angle"] {
            assert!(main.contains(&key), "{key} is not in the body");
        }
        assert!(!main.contains(&"quality") && fold.contains(&"quality"));
        assert!(!fold.contains(&"tolerance") && fold.contains(&"size"));
        let none = SizeLine { global: None, refined: None, seeded: false };
        let set = SizeLine { global: Some("Global 5 mm".into()), refined: None, seeded: false };
        let empty = Map::new();
        assert_eq!(waits(&empty, &none), Some("Set a global size in Seed, or seed every edge."));
        assert_eq!(waits(&empty, &set), None);
        let picking = json!({"bodies": []}).as_object().cloned().unwrap_or_default();
        assert_eq!(waits(&picking, &set), Some("Click the bodies to mesh in the view."));
        assert_eq!(count(1, "edge seed"), "1 edge seed");
        assert_eq!(count(3, "local size"), "3 local sizes");
    }
}
