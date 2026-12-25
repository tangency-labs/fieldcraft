//! What a mesher's form on the ribbon (Hex, Tet, Surface, Octree) draws in place of its size,
//! body and order fields: the Size box (the size the mesher will use, and where to change it), a
//! Bodies row (every body, or the picked ones), an Order row, and an Advanced fold for the tuning
//! fields. The mesher's `size` is left out, so it meshes at the global size (Seed › Global Size),
//! refined by seeds and local sizes.
//!
//! The Hex form's methods show what they use before it runs (`mesh.hex.detect`, [`hex_card`]):
//! a box per thing each method is held to, found from the part or picked in the view, said why
//! when it does not fit (Run then waits); the same is lit on the model (`ModelApp::hex_overlay`).
//! Extrude shows the grid it starts from and the layers it stacks (the detection's `grid`): the
//! Source face, Layers and Target boxes say them, Run says the hexes it makes, and when the
//! extrusion keeps a 2D mesh on the source or ends on a picked surface it runs as
//! `mesh.hex.extrude` ([`run_as`]).

use egui::{Color32, Id, RichText};
use fieldcraft_engine::schema::{Field, Kind};
use fieldcraft_geometry::places::along;
use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::{Quantity, format_number};
use serde_json::{Map, Value, json};
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

use crate::ModelApp;
use crate::selection::Slot;

/// Whether command `id` is a mesher whose form this module draws.
pub(crate) fn is_mesher(id: &str) -> bool {
    matches!(id, "mesh.hex.generate" | "mesh.tet.generate" | "mesh.shell" | "mesh.hex.octree")
}

/// Whether command `id` is a tool of the ribbon's Seed group (edge and face seeds, local and
/// global sizes, size growth), which a mesher's form stays under.
pub(crate) fn is_seed_tool(id: &str) -> bool {
    fieldcraft_engine::catalogue::find(id).is_some_and(|c| c.panel == "Seed")
}

/// The fields the card draws itself: the size (the Size box), the bodies and the order (rows),
/// what a hex method is held to (its boxes) and a mapped sphere's ratio (Mapped › Sphere).
const OWN: [&str; 13] =
    ["size", "body", "bodies", "order", "source", "target", "direction", "axis", "sphere_cube_ratio", "layers", "bias", "segments", "to_surface"];

/// What a hex method is held to by picks: what a pick or "Open as" fills in and Clear empties.
pub(crate) const HELD: [&str; 5] = ["source", "target", "direction", "axis", "to_surface"];

/// Everything one method takes and another does not: the picks and the counts.
const TAKEN: [&str; 8] = ["source", "target", "direction", "axis", "to_surface", "layers", "bias", "segments"];

/// The fields that stay in the form's body: how the mesh is built, not how it is tuned.
const MAIN: [&str; 4] = ["method", "meshing", "quality", "kind"];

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

/// The fields the Advanced fold hides: every one but the tuning fields that `given` uses.
pub(crate) fn hidden_advanced(fields: &'static [Field], given: &Map<String, Value>) -> Vec<&'static str> {
    let tuning = advanced(fields);
    fields.iter().map(|f| f.key).filter(|k| !tuning.contains(k) || unused(k, given)).collect()
}

/// Whether the choices made leave the tuning field `key` nothing to do: how round faces are meshed is a matter of
/// the fast method's quadrilaterals.
fn unused(key: &str, given: &Map<String, Value>) -> bool {
    let is = |key: &str, value: &str| given.get(key).and_then(Value::as_str) == Some(value);
    key == "round_faces" && (!is("kind", "quad4") || is("method", "field"))
}

/// What the Size box says: the global size in the display units, or the automatic size the
/// mesher takes without one, and what refines it.
pub(crate) struct SizeLine {
    /// "Global 5 mm"; `None`: no global size.
    pub global: Option<String>,
    /// Without a global size, what the mesher meshes at ("Automatic: 4.1 mm") and where it comes
    /// from ("from the part's size").
    pub automatic: (String, Option<&'static str>),
    /// "refined by 3 edge seeds and 1 local size", when anything refines it.
    pub refined: Option<String>,
    /// The one size every body meshes at ("4.1 mm"), global or automatic; `None` when it differs
    /// between bodies or is not known.
    pub each: Option<String>,
}

/// `n` `thing`s: the plural takes an s.
fn count(n: usize, thing: &str) -> String {
    format!("{n} {thing}{}", if n == 1 { "" } else { "s" })
}

pub(crate) fn size_line(app: &ModelApp) -> SizeLine {
    let m = &app.session.model;
    let units = app.session.units();
    let global_size = m.global_size().and_then(|g| fieldcraft_model::units::Quantity::Length.format(g, units).ok());
    let global = global_size.as_ref().map(|g| format!("Global {g}"));
    let (seeds, locals) = (m.seeds().len(), m.size_controls().len());
    let parts: Vec<String> = [(seeds, "edge seed"), (locals, "local size")].into_iter().filter(|(n, _)| *n > 0).map(|(n, t)| count(n, t)).collect();
    let refined = (!parts.is_empty()).then(|| format!("refined by {}", parts.join(" and ")));
    let command = app.dialog.as_ref().map(|d| d.command);
    let auto = if global.is_none() { app.automatic_size() } else { None };
    let automatic = automatic_text(command, auto, units);
    let one = auto.and_then(|(lo, hi)| Some((shown_length(lo, units)?, shown_length(hi, units)?))).filter(|(lo, hi)| lo == hi).map(|(lo, _)| lo);
    SizeLine { each: global_size.or(one), global, automatic, refined }
}

/// A length in SI shown in `units` to three significant figures: "4.1 mm".
fn shown_length(si: f64, units: &DisplaySystem) -> Option<String> {
    let v = units.express(Quantity::Length, si).ok()?;
    Some(format!("{} {}", crate::describe::quantity(crate::describe::sig3(v)), units.symbol(Quantity::Length)))
}

/// What mesher `command` meshes at without a global size, in words, and where that comes from:
/// `size` (SI, smallest and largest over the bodies; `None` when unknown) to three significant
/// figures in the display units, as the panels write lengths; for the tet mesher, its base size,
/// which it refines at curves and thin walls.
fn automatic_text(command: Option<&str>, size: Option<(f64, f64)>, units: &DisplaySystem) -> (String, Option<&'static str>) {
    let tet = command == Some("mesh.tet.generate");
    let finer = if tet { ", finer at curves and thin walls" } else { "" };
    match size.map(|(lo, hi)| (shown_length(lo, units), shown_length(hi, units))) {
        Some((Some(lo), Some(hi))) if lo == hi => (format!("Automatic: {lo}{finer}"), Some("from the part's size")),
        Some((Some(lo), Some(hi))) => (format!("Automatic: {lo} to {hi}{finer}"), Some("from each part's size")),
        _ if tet => ("Automatic: follows curvature and thin walls".into(), None),
        _ => ("Automatic".into(), Some("from the part's size")),
    }
}

/// A box as the Size box draws it: `title` above it in `title_ink`, then a bordered frame the
/// width of the form holding `add`'s rows (its border in `border`, else the controls'),
/// published as `target`.
pub(crate) fn bordered<R>(
    ui: &mut egui::Ui,
    title: &str,
    title_ink: Color32,
    border: Option<Color32>,
    target: &str,
    add: impl FnOnce(&mut egui::Ui) -> R,
) -> R {
    bordered_sensing(ui, title, title_ink, border, target, egui::Sense::hover(), add).0
}

/// [`bordered`], the box itself sensing `sense` under the widgets in it (a click on its padding
/// or between its lines is the box's), with its response.
fn bordered_sensing<R>(
    ui: &mut egui::Ui,
    title: &str,
    title_ink: Color32,
    border: Option<Color32>,
    target: &str,
    sense: egui::Sense,
    add: impl FnOnce(&mut egui::Ui) -> R,
) -> (R, egui::Response) {
    let k = solidcraft_theme::Tokens::get();
    ui.label(RichText::new(title).size(k.font_small).color(title_ink));
    let frame = egui::Frame::new()
        .fill(k.control_fill)
        .stroke(egui::Stroke::new(1.0, border.unwrap_or(k.control_border)))
        .corner_radius(k.radius_md)
        .inner_margin(egui::Margin::same(k.space_8 as i8));
    let shown = ui.scope_builder(egui::UiBuilder::new().sense(sense), |ui| {
        frame
            .show(ui, |ui| {
                ui.set_width(ui.available_width());
                add(ui)
            })
            .inner
    });
    solidcraft_ui_registry::publish_target(target, shown.response.rect);
    ui.add_space(k.space_6);
    (shown.inner, shown.response)
}

/// The Size box, bordered: the size line and its link in the `accent` ("Change in Seed ›", or
/// "Set a global size ›" under the automatic size); returns whether the link was clicked.
pub(crate) fn size_box(ui: &mut egui::Ui, line: &SizeLine, accent: Color32) -> bool {
    let k = solidcraft_theme::Tokens::get();
    bordered(ui, "Size", k.text_dim, None, "form:size", |ui| {
        let (text, from, link) = match &line.global {
            Some(g) => (g.as_str(), None, "Change in Seed ›"),
            None => (line.automatic.0.as_str(), line.automatic.1, "Set a global size ›"),
        };
        ui.label(RichText::new(text).strong().color(k.form_ink));
        for dim in from.into_iter().chain(line.refined.as_deref()) {
            ui.add(egui::Label::new(RichText::new(dim).size(k.font_small).color(k.text_dim)).wrap());
        }
        let response = ui
            .add(egui::Label::new(RichText::new(link).size(k.font_small).color(accent)).sense(egui::Sense::click()))
            .on_hover_cursor(egui::CursorIcon::PointingHand);
        solidcraft_ui_registry::publish_target("form:size:link", response.rect);
        response.clicked()
    })
}

fn paired(params: &Map<String, Value>) -> bool {
    params.get("meshing").and_then(|mode| mode.get("type")).and_then(Value::as_str) == Some("together")
}

/// Without explicit picks, paired Tet4 uses only the bodies in its interface rows.
/// Returns whether `params` changed.
pub(crate) fn bodies_row(ui: &mut egui::Ui, params: &mut Map<String, Value>) -> bool {
    let picked = ["body", "bodies"].iter().any(|k| params.get(*k).is_some_and(|v| !v.is_null()));
    let index = usize::from(picked);
    let default = if paired(params) { "From pairs" } else { "Every body" };
    let Some(chosen) = crate::pick_form::options_row(ui, "Bodies", &[default, "Picked"], &["form:bodies:every", "form:bodies:picked"], index) else {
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
/// it is open. While `keep_open`, a click does not close it.
pub(crate) fn advanced_fold(ui: &mut egui::Ui, form: Id, keep_open: bool) -> bool {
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
    if response.clicked() && !(open && keep_open) {
        open = !open;
        ui.data_mut(|d| d.insert_temp(id, open));
    }
    open
}

/// The plain line Run waits with: the picks while Bodies is on Picked. Without a global size the
/// mesher runs at its automatic size.
pub(crate) fn waits(params: &Map<String, Value>) -> Option<&'static str> {
    if paired(params) && params.get("order").and_then(Value::as_str) == Some("quadratic") {
        return Some("Choose Linear for paired Tet4 interfaces.");
    }
    let empty =
        |k: &str| params.get(k).is_none_or(|v| v.is_null() || v.as_str().is_some_and(str::is_empty) || v.as_array().is_some_and(Vec::is_empty));
    let picked = ["body", "bodies"].iter().any(|k| params.get(*k).is_some_and(|v| !v.is_null()));
    (picked && empty("body") && empty("bodies")).then_some("Click the bodies to mesh in the view.")
}

/// What `mesh.hex.detect` replied for the open Hex form, or why it could not look.
pub(crate) type Detected = Result<Value, String>;

/// How far the target face's tint moves the accent toward white: the board's target colour
/// (#A98BE6 over the accent #7349CD) is about 40 % of the way there.
const TARGET_TINT: f32 = 0.4;

/// The light tint of `colour` a target face (and a mapped block's second side of a pair) is lit
/// in, beside the source's full colour.
pub(crate) fn target_tint(colour: Color32) -> Color32 {
    crate::theme::mix(colour, Color32::WHITE, TARGET_TINT)
}

/// The query the Hex form's detection runs: its parameters without what does not change what
/// the methods find (the method, the order, a sphere's ratio) or is unset, and under Extrude the
/// grid it starts from; `None` while Picked has no body yet (Run waits for the picks).
pub(crate) fn detect_params(params: &Map<String, Value>) -> Option<Map<String, Value>> {
    let no_body = params.get("body").is_none_or(Value::is_null);
    if no_body && params.get("bodies").and_then(Value::as_array).is_some_and(Vec::is_empty) {
        return None;
    }
    let mut out = params.clone();
    out.retain(|k, v| !v.is_null() && !matches!(k.as_str(), "method" | "order" | "sphere_cube_ratio"));
    if SWEPT.contains(&chosen(params)) {
        out.insert("grid".into(), json!(true));
    }
    Some(out)
}

/// The methods the detection previews as a grid (`mesh.hex.detect`'s `grid`).
const SWEPT: [&str; 3] = ["extrude", "sweep", "revolve"];

/// The method the Hex form has chosen: its `method`, Automatic by default.
pub(crate) fn chosen(params: &Map<String, Value>) -> &str {
    params.get("method").and_then(Value::as_str).unwrap_or("auto")
}

/// What `method` found on `body` (a detection reply's body), or why it does not fit.
fn found<'a>(body: &'a Value, method: &str) -> Result<&'a Value, String> {
    match body.get("methods").and_then(|m| m.get(method)) {
        Some(v) => match v.get("why").and_then(Value::as_str) {
            Some(why) => Err(why.to_string()),
            None => Ok(v),
        },
        None => Err(format!("{method} is not a hex method")),
    }
}

/// The method `chosen` uses on `body` and what it found there: itself, or for Automatic (and a
/// script's Any sweep) the first that fits; `None` when it uses none.
pub(crate) fn used<'a>(body: &'a Value, chosen: &'a str) -> Option<(&'a str, &'a Value)> {
    let used = match chosen {
        "auto" => body.get("automatic").and_then(Value::as_str)?,
        "swept" => ["extrude", "sweep", "revolve"].into_iter().find(|m| found(body, m).is_ok())?,
        m => m,
    };
    found(body, used).ok().map(|v| (used, v))
}

/// The face an extrusion starts from, as (body, face): the one `params` hold, else the first the
/// detection `reply` found (on the held body, else on the first body).
pub(crate) fn extrusion_source(reply: Option<&Value>, params: &Map<String, Value>) -> Option<(String, String)> {
    let body = params.get("body").and_then(Value::as_str);
    if let (Some(b), Some(f)) = (body, params.get("source").and_then(Value::as_str)) {
        return Some((b.to_string(), f.to_string()));
    }
    let found = bodies(reply?).iter().find(|x| body.is_none_or(|b| x.get("body").and_then(Value::as_str) == Some(b)))?;
    let face = found.pointer("/methods/extrude/source/0")?.as_str()?;
    Some((found.get("body")?.as_str()?.to_string(), face.to_string()))
}

/// The reply's bodies.
pub(crate) fn bodies(reply: &Value) -> &[Value] {
    reply.get("bodies").and_then(Value::as_array).map_or(&[][..], Vec::as_slice)
}

/// A method's name in the form.
fn label(method: &str) -> &str {
    match method {
        "extrude" => "Extrude",
        "sweep" => "Sweep",
        "revolve" => "Revolve",
        "mapped" => "Mapped",
        "decompose" => "Decompose",
        other => other,
    }
}

/// One box of a hex method: what it is held to, as found or picked.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct HexBox {
    pub title: &'static str,
    /// The title's colour: what it is lit in on the model.
    pub lit: Lit,
    /// "F3:bottom", "Along Z, 30 mm, 3 levels", or "Not found".
    pub value: String,
    /// Where it came from, or why it does not fit.
    pub note: Option<String>,
    /// What a click on the model does, in the accent ("Click a face to change").
    pub hint: Option<&'static str>,
    /// Picked in the view: the box offers Clear, back to what the part gives.
    pub picked: bool,
    /// The persistent names behind a face's words, for the value's tooltip.
    pub raw: Option<String>,
    /// The pick box it is: a click on it, or on its hint, makes it the one the view's picks go to.
    pub slot: Option<Slot>,
    pub extra: Extra,
}

/// What a box holds beyond its text.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Extra {
    None,
    /// Clear empties these keys only, not every pick.
    Clears(&'static [&'static str]),
    /// Links that open other tools: (label, command).
    Links(&'static [(&'static str, &'static str)]),
    /// A count box (Layers, Segments) for the parameter `key`: the count held (with its field in
    /// the box, Extrude's `bias` beside it, and "From the size ›"), else the count the grid
    /// makes ("Set a count ›" starts from it).
    Count {
        key: &'static str,
        held: Option<u64>,
        bias: Option<f64>,
        shown: Option<u64>,
    },
}

/// The colour a box's title takes: the one its thing is lit in on the model.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Lit {
    /// Not lit: the dim title.
    Dim,
    /// The source face, an axis, a mapped block's sides.
    Accent,
    /// The target face.
    Tint,
}

/// The Hex form's method boxes, under its Method row.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct HexCard {
    pub boxes: Vec<HexBox>,
    /// Automatic's choice: "Open as Extrude ›" switches to it with its faces filled in.
    pub open_as: Option<String>,
    /// Mapped's Shape row: whether the part is a sphere.
    pub sphere: Option<bool>,
    /// Mapped on bodies of both shapes: each body and whether it is a sphere (the Sides box lists
    /// them, and there is no Shape row).
    pub shapes: Vec<(String, bool)>,
    /// The line Run waits with while the chosen method does not fit.
    pub waits: Option<&'static str>,
    /// Run's label when it says what it makes ("Mesh 192 hexes").
    pub run_label: Option<String>,
}

/// The faces `v` names under `key`: in `word`s, and their persistent names, each joined.
fn faces(v: &Value, key: &str, word: &dyn Fn(&str) -> String) -> (String, String) {
    let names: Vec<&str> = v.get(key).and_then(Value::as_array).into_iter().flatten().filter_map(Value::as_str).collect();
    if names.is_empty() {
        return ("—".into(), String::new());
    }
    (names.iter().map(|n| word(n)).collect::<Vec<_>>().join(", "), names.join(", "))
}

/// Faces in words by body and persistent name ([`face_word`]).
pub(crate) type FaceWords = std::collections::BTreeMap<(String, String), String>;

/// A face in words: "Face 3 · bottom" (`index`, 0-based, its place among the body's faces), or
/// "Face 3" when where it lies says nothing.
pub(crate) fn face_word(index: usize, place: Option<&str>) -> String {
    match place {
        Some(p) => format!("Face {} · {p}", index + 1),
        None => format!("Face {}", index + 1),
    }
}

/// An edge or a vertex of `body` in words, by the faces its persistent `name` joins
/// (`F2:top|F6:end`, a repeat's `~k` left out), each as `words` names it ([`face_word`]):
/// "Edge between Face 2 · top and Face 6 · end", "Corner of Face 1 · bottom, Face 2 · side and
/// Face 6 · end". An edge's `length` follows, after a comma.
pub(crate) fn joined_word(words: &FaceWords, body: &str, vertex: bool, name: &str, length: Option<&str>) -> String {
    let joined = name.rsplit_once('~').map_or(name, |(base, _)| base);
    let faces: Vec<String> = joined
        .split('|')
        .filter(|f| !f.is_empty())
        .map(|f| words.get(&(body.to_string(), f.to_string())).cloned().unwrap_or_else(|| f.to_string()))
        .collect();
    let listed = match faces.as_slice() {
        [] => String::new(),
        [one] => one.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    };
    let mut out = match (vertex, faces.len()) {
        (true, 0) => "Corner".to_string(),
        (true, _) => format!("Corner of {listed}"),
        (false, 0) => "Edge".to_string(),
        (false, 1) => format!("Edge of {listed}"),
        (false, _) => format!("Edge between {listed}"),
    };
    if let Some(length) = length {
        out.push_str(", ");
        out.push_str(length);
    }
    out
}

/// The length of `d`.
fn norm(d: [f64; 3]) -> f64 {
    d.iter().map(|c| c * c).sum::<f64>().sqrt()
}

/// A direction in words: "Z", "−X", else its unit vector "(0.6, 0, 0.8)".
fn direction_text(d: [f64; 3]) -> String {
    match along(d) {
        Some((i, flipped)) => format!("{}{}", if flipped { "−" } else { "" }, ["X", "Y", "Z"].get(i).copied().unwrap_or("?")),
        None => {
            let n = norm(d);
            let u: Vec<String> = d.iter().map(|c| format_number(if n > 0.0 { c / n } else { *c })).collect();
            format!("({})", u.join(", "))
        }
    }
}

/// `[x, y, z]` from a reply.
fn vector(v: Option<&Value>) -> Option<[f64; 3]> {
    let a = v?.as_array()?;
    match a.as_slice() {
        [x, y, z] => Some([x.as_f64()?, y.as_f64()?, z.as_f64()?]),
        _ => None,
    }
}

/// An extrusion's direction line: "Along Z, 30 mm, 3 levels" (the length in the display units
/// the reply is in).
fn direction_line(v: &Value, units: &DisplaySystem) -> String {
    let mut parts = vec![format!("Along {}", vector(v.get("direction")).map_or("—".into(), direction_text))];
    if let Some(l) = v.get("length").and_then(Value::as_f64) {
        parts.push(format!("{} {}", format_number(l), units.symbol(Quantity::Length)));
    }
    if let Some(n) = v.get("levels").and_then(Value::as_u64) {
        parts.push(count(usize::try_from(n).unwrap_or(usize::MAX), "level"));
    }
    parts.join(", ")
}

/// A revolution's axis line: "Z through 0, 0 mm · full turn" (on an axis of the frame, the point's
/// other two coordinates).
fn axis_line(v: &Value, units: &DisplaySystem) -> String {
    let dir = vector(v.pointer("/axis/direction"));
    let point = vector(v.pointer("/axis/point"));
    let mut out = dir.map_or("—".into(), direction_text);
    if let Some(p) = point {
        let shown: Vec<String> = match dir.and_then(along) {
            Some((i, _)) => (0..3).filter(|&j| j != i).filter_map(|j| p.get(j)).map(|c| format_number(*c)).collect(),
            None => p.iter().map(|c| format_number(*c)).collect(),
        };
        out.push_str(&format!(" through {} {}", shown.join(", "), units.symbol(Quantity::Length)));
    }
    let turn = if v.get("full_turn").and_then(Value::as_bool).unwrap_or(false) { "full turn" } else { "part of a turn" };
    format!("{out} · {turn}")
}

/// Whether `params` hold `key` (picked in the view, or filled in by "Open as").
fn held(params: &Map<String, Value>, key: &str) -> bool {
    params.get(key).is_some_and(|v| !v.is_null() && v.as_str().is_none_or(|s| !s.is_empty()))
}

/// What `params` hold under `key`, in words.
fn held_text(params: &Map<String, Value>, key: &str) -> String {
    match params.get(key) {
        Some(Value::String(s)) => s.clone(),
        Some(v) => vector(Some(v)).map_or_else(|| v.to_string(), direction_text),
        None => "—".into(),
    }
}

/// A face box (`slot`: the source or the target) for what a method found (or why it does not
/// fit), the faces in `word`s.
fn face_box(
    title: &'static str,
    lit: Lit,
    slot: Slot,
    found: &Result<&Value, String>,
    params: &Map<String, Value>,
    word: &dyn Fn(&str) -> String,
) -> HexBox {
    let key = slot.key();
    let picked = held(params, key);
    match found {
        Ok(v) => {
            let (value, raw) = faces(v, key, word);
            HexBox {
                title,
                lit,
                value,
                note: Some(if picked { "chosen" } else { "found from the part" }.into()),
                hint: Some("Click a face to change"),
                picked,
                raw: Some(raw).filter(|r| !r.is_empty()),
                slot: Some(slot),
                extra: Extra::None,
            }
        }
        Err(why) => {
            let held = params.get(key).and_then(Value::as_str).filter(|_| picked);
            HexBox {
                title,
                lit,
                value: held.map_or_else(|| "Not found".into(), word),
                note: Some(why.clone()),
                hint: Some(if picked { "Click a face to change" } else { "Click a face to choose" }),
                picked,
                raw: held.map(str::to_string),
                slot: Some(slot),
                extra: Extra::None,
            }
        }
    }
}

/// A box that waits for the source face (a method that does not fit).
fn waiting(title: &'static str, lit: Lit, slot: Option<Slot>) -> HexBox {
    HexBox { title, lit, value: "Waits for the source face".into(), note: None, hint: None, picked: false, raw: None, slot, extra: Extra::None }
}

/// Automatic's choice in words: what it is, and what it uses (its faces in `word`s).
fn will_use(method: &str, v: &Value, units: &DisplaySystem, word: &dyn Fn(&str) -> String) -> (String, String) {
    let faces = |key: &str| faces(v, key, word).0;
    let levels = v.get("levels").and_then(Value::as_u64).map(|n| count(usize::try_from(n).unwrap_or(usize::MAX), "level"));
    match method {
        "extrude" => {
            let d = vector(v.get("direction")).map_or("—".into(), direction_text);
            (format!("Extrude along {d}"), [Some(format!("source {}", faces("source"))), levels].into_iter().flatten().collect::<Vec<_>>().join(", "))
        }
        "sweep" => {
            let linking = v.get("linking").and_then(Value::as_u64).map_or(0, |n| usize::try_from(n).unwrap_or(usize::MAX));
            (format!("Sweep from {} to {}", faces("source"), faces("target")), count(linking, "linking face"))
        }
        "revolve" => (format!("Revolve about {}", axis_line(v, units)), levels.unwrap_or_default()),
        _ if v.get("sphere").and_then(Value::as_bool).unwrap_or(false) => ("Mapped sphere".into(), "one spherical face".into()),
        _ => ("Mapped block".into(), "6 sides, 4 edges each".into()),
    }
}

/// The Hex form's method boxes from the detection (`None`: none run yet) for its parameters,
/// in `units` (the reply's display units), faces in `words` (by body and persistent name; the
/// persistent name when it has none), the model's edge seeds `seeded` (body, edge), at the element
/// `size` every body meshes at when it is one.
/// Several bodies: Automatic, and Mapped on bodies of both shapes, list every body; the other
/// boxes show the first whose method does not fit, else the first, its name in their notes.
pub(crate) fn hex_card(
    detected: Option<&Detected>,
    params: &Map<String, Value>,
    units: &DisplaySystem,
    words: &FaceWords,
    seeded: &[(String, String)],
    size: Option<&str>,
) -> HexCard {
    let Some(detected) = detected else { return HexCard::default() };
    let chosen = chosen(params);
    let (body, several) = match detected {
        Ok(reply) => {
            let all = bodies(reply);
            (all.iter().find(|b| used(b, chosen).is_none()).or(all.first()), all.len() > 1)
        }
        Err(_) => (None, false),
    };
    let body_name = body.and_then(|b| b.get("body")).and_then(Value::as_str).unwrap_or_default();
    let word = |face: &str| words.get(&(body_name.to_string(), face.to_string())).cloned().unwrap_or_else(|| face.to_string());
    let face_count = words.keys().filter(|(b, _)| b == body_name).count();
    // A method that does not fit says so in one sentence of what it needs.
    let plan = |method: &str| match (detected, body) {
        (Ok(_), Some(b)) => found(b, method).map_err(|_| refusal(method, params, face_count, &word)),
        (Err(e), _) => Err(e.clone()),
        (Ok(_), None) => Err(String::from("the part has no body to mesh")),
    };
    let fits = |method: &str| match detected {
        Ok(reply) => bodies(reply).iter().all(|b| found(b, method).is_ok()),
        Err(_) => false,
    };
    let mut card = HexCard::default();
    let all = match detected {
        Ok(reply) => bodies(reply),
        Err(_) => &[][..],
    };
    // A box that lists every body names them itself.
    let mut listed = false;
    match chosen {
        "extrude" => {
            let f = plan("extrude");
            let grid = f.as_ref().ok().and_then(|v| v.get("grid"));
            let mut source = face_box("Source face", Lit::Accent, Slot::Source, &f, params, &word);
            // A refusal of the picked target is said in the Target box: one the engine places
            // there, or one that names a face picked as the target.
            let picked_target = |why: &str| {
                params
                    .get("to_surface")
                    .and_then(Value::as_array)
                    .into_iter()
                    .flatten()
                    .filter_map(|r| r.get("face")?.as_str())
                    .any(|f| why.contains(&format!("`{f}`")))
            };
            let at_target = grid.is_some_and(|g| {
                g.get("slot").and_then(Value::as_str) == Some(Slot::Surface.key()) || g.get("why").and_then(Value::as_str).is_some_and(picked_target)
            });
            if let Some(g) = grid.filter(|_| !at_target) {
                source.note = Some(grid_note(g));
            }
            card.boxes.push(source);
            card.boxes.push(match &f {
                Ok(v) => {
                    let along = seeded.iter().any(|(b, edge)| b == body_name && runs_along(v, edge));
                    layers_box(v, grid, params, units, along)
                }
                Err(_) => waiting("Layers", Lit::Dim, None),
            });
            let mut target = match &f {
                Ok(v) => target_box(v, params, words, body_name),
                Err(_) => waiting("Target", Lit::Tint, Some(Slot::Surface)),
            };
            if let Some(g) = grid.filter(|_| at_target) {
                target.note = Some(grid_note(g));
            }
            card.boxes.push(target);
            card.waits = if !fits("extrude") {
                Some("Pick the source face, or choose another method.")
            } else if grid.is_some_and(|g| g.get("why").is_some()) {
                Some(if at_target {
                    "The extrusion cannot be made as set: the Target box says why."
                } else {
                    "The extrusion cannot be made as set: the Source face box says why."
                })
            } else {
                None
            };
            card.run_label = run_label(detected, "extrude");
        }
        "sweep" => {
            let f = plan("sweep");
            card.boxes.push(face_box("Source face", Lit::Accent, Slot::Source, &f, params, &word));
            card.boxes.push(match &f {
                Err(_) if !held(params, "source") => waiting("Target face", Lit::Tint, Some(Slot::Target)),
                // The Source box says why once.
                Err(_) => HexBox { note: None, ..face_box("Target face", Lit::Tint, Slot::Target, &f, params, &word) },
                Ok(_) => face_box("Target face", Lit::Tint, Slot::Target, &f, params, &word),
            });
            if let Ok(v) = &f {
                let seeded = seeded.iter().any(|(b, edge)| b == body_name && runs_along(v, edge));
                card.boxes.push(count_box("Layers", "layers", "from source to target", v.get("grid"), params, seeded));
            }
            if let Ok(v) = &f {
                let n = v.get("linking").and_then(Value::as_u64).map_or(0, |n| usize::try_from(n).unwrap_or(usize::MAX));
                card.boxes.push(HexBox {
                    title: "Linking faces",
                    lit: Lit::Dim,
                    value: format!("{}, all four-sided ✓", count(n, "face")),
                    note: None,
                    hint: None,
                    picked: false,
                    raw: None,
                    slot: None,
                    extra: Extra::None,
                });
            }
            card.waits = if !fits("sweep") {
                Some("Pick the source face, or choose another method.")
            } else if grid_refused(detected, "sweep") {
                Some("The sweep cannot be made as set: the Layers box says why.")
            } else {
                None
            };
            card.run_label = run_label(detected, "sweep");
        }
        "revolve" => {
            let picked = held(params, "axis");
            card.boxes.push(match plan("revolve") {
                Ok(v) => HexBox {
                    title: "Axis",
                    lit: Lit::Accent,
                    value: axis_line(v, units),
                    note: Some(if picked { "chosen" } else { "found from the part" }.into()),
                    hint: Some("Pick an edge or line to change"),
                    picked,
                    raw: None,
                    slot: Some(Slot::Axis),
                    extra: Extra::None,
                },
                Err(why) => HexBox {
                    title: "Axis",
                    lit: Lit::Accent,
                    value: if picked { held_text(params, "axis") } else { "Not found".into() },
                    note: Some(why),
                    hint: Some(if picked { "Pick an edge or line to change" } else { "Pick an edge or line to choose" }),
                    picked,
                    raw: None,
                    slot: Some(Slot::Axis),
                    extra: Extra::None,
                },
            });
            if let Ok(v) = plan("revolve") {
                card.boxes.push(count_box("Segments", "segments", "round the axis", v.get("grid"), params, false));
            }
            card.waits = if !fits("revolve") {
                Some("Pick the axis, or choose another method.")
            } else if grid_refused(detected, "revolve") {
                Some("The revolution cannot be made as set: the Segments box says why.")
            } else {
                None
            };
            card.run_label = run_label(detected, "revolve");
        }
        "mapped" => {
            let f = plan("mapped");
            card.sphere = Some(f.as_ref().is_ok_and(|v| v.get("sphere").and_then(Value::as_bool).unwrap_or(false)));
            let shapes: Vec<(String, bool)> = all
                .iter()
                .filter_map(|b| {
                    let v = found(b, "mapped").ok()?;
                    Some((b.get("body")?.as_str()?.to_string(), v.get("sphere").and_then(Value::as_bool).unwrap_or(false)))
                })
                .collect();
            if shapes.len() == all.len() && shapes.iter().any(|(_, s)| *s) && shapes.iter().any(|(_, s)| !*s) {
                listed = true;
                card.sphere = Some(true);
                let lines: Vec<String> = all
                    .iter()
                    .filter_map(|b| {
                        let name = b.get("body")?.as_str()?;
                        Some(format!("{name}: {}", mapped_line(found(b, "mapped").ok()?)))
                    })
                    .collect();
                card.shapes = shapes;
                card.boxes.push(HexBox {
                    title: "Sides",
                    lit: Lit::Accent,
                    value: lines.join("\n"),
                    note: Some("found from each body".into()),
                    hint: None,
                    picked: false,
                    raw: None,
                    slot: None,
                    extra: Extra::None,
                });
            } else {
                card.boxes.push(match &f {
                    Ok(_) if card.sphere == Some(true) => HexBox {
                        title: "Sides",
                        lit: Lit::Accent,
                        value: "One spherical face ✓".into(),
                        note: Some("found from the part".into()),
                        hint: None,
                        picked: false,
                        raw: None,
                        slot: None,
                        extra: Extra::None,
                    },
                    Ok(v) => HexBox {
                        title: "Sides",
                        lit: Lit::Accent,
                        value: format!("{} sides, 4 edges each ✓", v.get("sides").and_then(Value::as_array).map_or(0, Vec::len)),
                        note: Some("found from the part".into()),
                        hint: None,
                        picked: false,
                        raw: None,
                        slot: None,
                        extra: Extra::None,
                    },
                    Err(why) => HexBox {
                        title: "Sides",
                        lit: Lit::Accent,
                        value: "Not found".into(),
                        note: Some(why.clone()),
                        hint: None,
                        picked: false,
                        raw: None,
                        slot: None,
                        extra: Extra::None,
                    },
                });
            }
            card.waits = (!fits("mapped")).then_some("Choose another method.");
        }
        "decompose" => {
            card.boxes.push(HexBox {
                title: "Method",
                lit: Lit::Dim,
                value: "Automatic 3D decomposition".into(),
                note: Some("Recognised crossing and boolean bodies; refuses with a reason if no template fits.".into()),
                hint: None,
                picked: false,
                raw: None,
                slot: None,
                extra: Extra::None,
            });
        }
        // Automatic, or a script's Any sweep: one line per body when there are several.
        _ if all.len() > 1 => {
            listed = true;
            let lines: Vec<String> = all
                .iter()
                .map(|b| {
                    let name = b.get("body").and_then(Value::as_str).unwrap_or_default();
                    match used(b, chosen) {
                        Some((m, v)) => format!("{name}: {}", body_line(m, v, size)),
                        None => format!("{name}: no single hex method fits"),
                    }
                })
                .collect();
            let fit = all.iter().all(|b| used(b, chosen).is_some());
            card.boxes.push(HexBox {
                title: "Will use",
                lit: Lit::Dim,
                value: lines.join("\n"),
                note: (!fit).then(|| NO_FIT.into()),
                hint: None,
                picked: false,
                raw: None,
                slot: None,
                extra: if fit { Extra::None } else { Extra::Links(&NO_FIT_TOOLS) },
            });
            card.waits = (!fit).then_some("Run waits for a hex method that fits.");
        }
        _ => {
            let shown = body.and_then(|b| used(b, chosen));
            card.open_as = shown.map(|(m, _)| m.to_string());
            let will = match (shown, detected) {
                (Some((m, v)), _) => {
                    let (value, note) = will_use(m, v, units, &word);
                    let raw =
                        ["source", "target"].map(|k| faces(v, k, &word).1).into_iter().filter(|r| !r.is_empty()).collect::<Vec<_>>().join(" → ");
                    HexBox {
                        title: "Will use",
                        lit: Lit::Dim,
                        value,
                        note: Some(note),
                        hint: None,
                        picked: false,
                        raw: Some(raw).filter(|r| !r.is_empty()),
                        slot: None,
                        extra: Extra::None,
                    }
                }
                (None, Err(e)) => HexBox {
                    title: "Will use",
                    lit: Lit::Dim,
                    value: "Not found".into(),
                    note: Some(e.clone()),
                    hint: None,
                    picked: false,
                    raw: None,
                    slot: None,
                    extra: Extra::None,
                },
                (None, Ok(_)) => HexBox {
                    title: "Will use",
                    lit: Lit::Dim,
                    value: "No single hex method fits this part.".into(),
                    note: Some(NO_FIT.into()),
                    hint: None,
                    picked: false,
                    raw: None,
                    slot: None,
                    extra: Extra::Links(&NO_FIT_TOOLS),
                },
            };
            card.boxes.push(will);
            let all = match detected {
                Ok(reply) => bodies(reply).iter().all(|b| used(b, chosen).is_some()),
                Err(_) => false,
            };
            card.waits = (!all).then_some("Run waits for a hex method that fits.");
        }
    }
    // Engine text reads with the faces and edges in words.
    for b in &mut card.boxes {
        b.note = b.note.take().map(|n| in_words(&n, body_name, words));
    }
    if several
        && !listed
        && let Some(name) = body.and_then(|b| b.get("body")).and_then(Value::as_str)
    {
        for b in &mut card.boxes {
            b.note = Some(match b.note.take() {
                Some(n) => format!("{name}: {n}"),
                None => name.to_string(),
            });
        }
    }
    card
}

/// A mapped block's sides in words, or a sphere's face.
fn mapped_line(v: &Value) -> String {
    if v.get("sphere").and_then(Value::as_bool).unwrap_or(false) {
        "one spherical face ✓".into()
    } else {
        format!("{} sides, 4 edges each ✓", v.get("sides").and_then(Value::as_array).map_or(0, Vec::len))
    }
}

/// What one body of several is meshed with, `v` what `method` found on it: the method, then its
/// levels (an extrusion's, a revolution's) or the element `size` ("Mapped block, 4.1 mm").
fn body_line(method: &str, v: &Value, size: Option<&str>) -> String {
    let levels = v.get("levels").and_then(Value::as_u64).map(|n| count(usize::try_from(n).unwrap_or(usize::MAX), "level"));
    let (what, then) = match method {
        "extrude" => (format!("Extrude along {}", vector(v.get("direction")).map_or("—".into(), direction_text)), levels),
        "revolve" => (format!("Revolve about {}", vector(v.pointer("/axis/direction")).map_or("—".into(), direction_text)), levels),
        "sweep" => ("Sweep".to_string(), size.map(str::to_string)),
        _ if v.get("sphere").and_then(Value::as_bool).unwrap_or(false) => ("Mapped sphere".to_string(), size.map(str::to_string)),
        _ => ("Mapped block".to_string(), size.map(str::to_string)),
    };
    match then {
        Some(t) => format!("{what}, {t}"),
        None => what,
    }
}

/// Why `method` does not fit the body, in one sentence of what it needs: the body has
/// `faces` faces (0: not known), and the pick `params` hold is named in `word`s.
fn refusal(method: &str, params: &Map<String, Value>, faces: usize, word: &dyn Fn(&str) -> String) -> String {
    let source = params.get("source").and_then(Value::as_str).filter(|s| !s.is_empty()).map(word);
    match method {
        "extrude" => match source {
            Some(s) => format!("Extrude: {s} is not one cross-section carried straight through the part."),
            None => "Extrude: no cross-section is carried straight through this part.".into(),
        },
        "sweep" => match source {
            Some(s) => format!("Sweep: no face is joined to {s} by four-sided side faces."),
            None => "Sweep: no two faces are joined by four-sided side faces.".into(),
        },
        "revolve" if held(params, "axis") => "Revolve: the part does not turn about this axis.".into(),
        "revolve" => "Revolve: no axis this part turns about.".into(),
        "mapped" => match faces {
            0 => "Mapped: needs six four-sided faces, or one spherical face.".into(),
            6 => "Mapped: needs six four-sided faces; not every face of this part has four sides.".into(),
            n => format!("Mapped: needs six four-sided faces; this part has {}.", count(n, "face")),
        },
        "decompose" => "Decompose: no automatic 3D decomposition fits this part.".into(),
        other => format!("{other} is not a hex method"),
    }
}

/// Engine `text` about `body` with the persistent names it gives in `words`: a face or an edge
/// (the faces it joins) in backticks, or after the body's name (`Body:F2:side|F2:top`). A name
/// not of the body's faces stays as it is.
pub(crate) fn in_words(text: &str, body: &str, words: &FaceWords) -> String {
    let face = |f: &str| words.get(&(body.to_string(), f.to_string())).cloned();
    let joined = |name: &str| {
        let base = name.rsplit_once('~').map_or(name, |(b, _)| b);
        let parts: Vec<&str> = base.split('|').collect();
        (parts.len() > 1 && parts.iter().all(|p| face(p).is_some())).then(|| joined_word(words, body, parts.len() > 2, name, None))
    };
    let named = |n: &str| face(n).or_else(|| joined(n));
    let text = crate::message::plain(text, &named);
    let prefix = format!("{body}:");
    let (mut out, mut rest) = (String::with_capacity(text.len()), text.as_str());
    while let Some(i) = rest.find(&prefix) {
        out.push_str(&rest[..i]);
        let after = &rest[i + prefix.len()..];
        let end = after.find(char::is_whitespace).unwrap_or(after.len());
        let token = &after[..end];
        match named(token) {
            Some(w) => out.push_str(&w),
            None => {
                out.push_str(&prefix);
                out.push_str(token);
            }
        }
        rest = &after[end..];
    }
    out.push_str(rest);
    out
}

/// What the extrusion's `grid` says of the source face: its quad grid, kept from a 2D mesh or
/// from the size (and too fine to draw), or why it cannot be made.
fn grid_note(g: &Value) -> String {
    if let Some(why) = g.get("why").and_then(Value::as_str) {
        return why.to_string();
    }
    let quads = count(g.get("quads").and_then(Value::as_u64).map_or(0, |n| usize::try_from(n).unwrap_or(usize::MAX)), "quad");
    let mut note = match g.get("section").and_then(Value::as_str) {
        Some("mesh") => format!("your 2D mesh: {quads}, kept"),
        _ => format!("{quads} from the size · edge seeds change it"),
    };
    if g.get("drawn").and_then(Value::as_bool) == Some(false) {
        note.push_str(" · too fine to draw");
    }
    note
}

/// A length of the reply (in `units`) as the panels write it: "4.1 mm".
pub(crate) fn length_text(l: f64, units: &DisplaySystem) -> String {
    format!("{} {}", crate::describe::quantity(crate::describe::sig3(l)), units.symbol(Quantity::Length))
}

/// Whether `edge` (named by the faces it joins) runs along the extrusion `v`: it joins none of
/// its source and target caps, so it lies between two side faces.
fn runs_along(v: &Value, edge: &str) -> bool {
    let caps: Vec<&str> = ["source", "target"].iter().flat_map(|k| v.get(*k).and_then(Value::as_array)).flatten().filter_map(Value::as_str).collect();
    let base = edge.rsplit_once('~').map_or(edge, |(b, _)| b);
    let faces: Vec<&str> = base.split('|').collect();
    faces.len() > 1 && !faces.iter().any(|f| caps.contains(f))
}

/// Extrude's Layers box: how many layers along which axis and how long (from the size, or from
/// an edge seed on an edge `seeded` along it), or the count and bias held, from the extrusion
/// `v` found and its `grid`.
fn layers_box(v: &Value, grid: Option<&Value>, params: &Map<String, Value>, units: &DisplaySystem, seeded: bool) -> HexBox {
    let along = vector(v.get("direction")).map_or("—".into(), direction_text);
    let held_count = params.get("layers").and_then(Value::as_u64);
    let bias = params.get("bias").and_then(Value::as_f64).filter(|b| *b != 1.0);
    let number = |key: &str| grid.and_then(|g| g.get(key));
    let shown = number("layers").and_then(Value::as_u64).or(held_count);
    let each = number("layer_size").and_then(Value::as_f64);
    let length = number("length").and_then(Value::as_f64).or_else(|| v.get("length").and_then(Value::as_f64));
    let value = match (shown, bias, length) {
        (Some(n), Some(b), _) => format!("{n} along {along} · bias {}", format_number(b)),
        (Some(n), None, Some(l)) if held_count.is_none() => format!("{n} along {along}, {}", length_text(l, units)),
        (Some(n), None, _) => format!("{n} along {along}"),
        (None, ..) => direction_line(v, units),
    };
    let from = if seeded { "from the edge seed" } else { "from the size" };
    let note = match (held_count, bias, each) {
        (_, Some(b), _) => format!("graded: the last layer {} × the first", format_number(b)),
        (Some(_), None, Some(e)) => format!("a count, {} each", length_text(e, units)),
        (Some(_), None, None) => "a count".into(),
        (None, None, Some(e)) => format!("{from}, {} each", length_text(e, units)),
        (None, None, None) => from.into(),
    };
    let bias = Some(params.get("bias").and_then(Value::as_f64).unwrap_or(1.0));
    HexBox {
        title: "Layers",
        lit: Lit::Dim,
        value,
        note: Some(note),
        hint: None,
        picked: false,
        raw: None,
        slot: None,
        extra: Extra::Count { key: "layers", held: held_count, bias, shown },
    }
}

/// Sweep's Layers and Revolve's Segments box for the count `key` of the method's `grid`: the
/// count (`along` says where it runs) and where it comes from (typed, an edge seed along the
/// sweep when `seeded`, or the size), or why the grid cannot be made as set.
fn count_box(title: &'static str, key: &'static str, along: &str, grid: Option<&Value>, params: &Map<String, Value>, seeded: bool) -> HexBox {
    let held = params.get(key).and_then(Value::as_u64);
    let shown = grid.and_then(|g| g.get(key)).and_then(Value::as_u64).or(held);
    let note = match grid.and_then(|g| g.get("why")).and_then(Value::as_str) {
        Some(why) => why.to_string(),
        None if held.is_some() => "a count".into(),
        None if seeded => "from the edge seed".into(),
        None => "from the size".into(),
    };
    HexBox {
        title,
        lit: Lit::Dim,
        value: shown.map_or_else(|| "—".into(), |n| format!("{n} {along}")),
        note: Some(note),
        hint: None,
        picked: false,
        raw: None,
        slot: None,
        extra: Extra::Count { key, held, bias: None, shown },
    }
}

/// Whether the grid of `method` cannot be made as set on a body of the detection.
fn grid_refused(detected: &Detected, method: &str) -> bool {
    detected.as_ref().is_ok_and(|reply| bodies(reply).iter().any(|b| b.pointer(&format!("/methods/{method}/grid/why")).is_some()))
}

/// Run's label when the grids of `method` say the hexes it makes: "Mesh 192 hexes".
fn run_label(detected: &Detected, method: &str) -> Option<String> {
    let n = hexes(detected.as_ref().ok()?, method)?;
    Some(format!("Mesh {} {}", crate::describe::quantity(n as f64), if n == 1 { "hex" } else { "hexes" }))
}

/// Extrude's Target box: the opposite faces the extrusion `v` found on `body`, or the surfaces
/// picked (`to_surface`, on any body), in `words`.
fn target_box(v: &Value, params: &Map<String, Value>, words: &FaceWords, body: &str) -> HexBox {
    let word = |b: &str, f: &str| words.get(&(b.to_string(), f.to_string())).cloned().unwrap_or_else(|| f.to_string());
    let picked: Vec<(&str, &str)> = params
        .get("to_surface")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|r| Some((r.get("body")?.as_str()?, r.get("face")?.as_str()?)))
        .collect();
    if picked.is_empty() {
        let (value, raw) = faces(v, "target", &|f| word(body, f));
        return HexBox {
            title: "Target",
            lit: Lit::Tint,
            value,
            note: Some("the opposite face, found".into()),
            hint: Some("Click a surface to extrude up to it"),
            picked: false,
            raw: Some(raw).filter(|r| !r.is_empty()),
            slot: Some(Slot::Surface),
            extra: Extra::None,
        };
    }
    let value = picked.iter().map(|(b, f)| if *b == body { word(b, f) } else { format!("{b}: {}", word(b, f)) }).collect::<Vec<_>>().join(", ");
    HexBox {
        title: "Target",
        lit: Lit::Tint,
        value,
        note: Some("picked: every node runs straight to it".into()),
        hint: Some("Clear to use the opposite face"),
        picked: true,
        raw: Some(picked.iter().map(|(b, f)| format!("{b}.{f}")).collect::<Vec<_>>().join(", ")),
        slot: Some(Slot::Surface),
        extra: Extra::Clears(&["to_surface"]),
    }
}

/// The hexes `method` makes on every body of the detection `reply`, when each has its grid.
fn hexes(reply: &Value, method: &str) -> Option<u64> {
    bodies(reply).iter().map(|b| b.pointer(&format!("/methods/{method}/grid/hexes")).and_then(Value::as_u64)).sum()
}

/// The command the open Hex form runs instead of `mesh.hex.generate`, and its parameters: under
/// Extrude, the `mesh.hex.extrude` of the detection's grid when the extrusion keeps a 2D mesh on
/// its source or ends on a picked surface (one body), with the form's own tolerance.
pub(crate) fn run_as(detected: &Value, params: &Map<String, Value>) -> Option<(&'static str, Value)> {
    if chosen(params) != "extrude" {
        return None;
    }
    let [body] = bodies(detected) else { return None };
    let run = body.pointer("/methods/extrude/grid/run")?;
    let command = fieldcraft_engine::find_command(run.get("command")?.as_str()?)?.id;
    let mut out = run.get("params")?.clone();
    if let (Some(o), Some(t)) = (out.as_object_mut(), params.get("tolerance").filter(|t| !t.is_null())) {
        o.insert("tolerance".into(), t.clone());
    }
    Some((command, out))
}

/// `params` switched to Automatic's choice `method` with the faces it found filled in (a
/// sweep's source and target, an extrusion's source), on its body when the part has several.
pub(crate) fn open_as(detected: &Value, params: &mut Map<String, Value>, method: &str) {
    let all = bodies(detected);
    let Some(body) = all.iter().find(|b| used(b, "auto").is_some_and(|(m, _)| m == method)) else { return };
    for k in TAKEN {
        params.remove(k);
    }
    params.insert("method".into(), json!(method));
    let first = |key: &str| found(body, method).ok().and_then(|v| v.get(key)).and_then(Value::as_array).and_then(|a| a.first()).cloned();
    // The faces it found; an extrusion's direction follows its source, its target is the opposite face.
    let keys: Vec<&str> = takes(method).iter().copied().filter(|k| matches!(*k, "source" | "target")).collect();
    for &key in &keys {
        if let Some(face) = first(key) {
            params.insert(key.into(), face);
        }
    }
    if all.len() > 1 && !keys.is_empty() {
        params.remove("bodies");
        params.insert("body".into(), body.get("body").cloned().unwrap_or(Value::Null));
    }
}

/// What the Hex form's chosen method is held to: the keys of [`HELD`] it takes.
fn takes(method: &str) -> &'static [&'static str] {
    match method {
        "extrude" => &["source", "to_surface", "layers", "bias"],
        "sweep" => &["source", "target", "layers"],
        "revolve" => &["axis", "segments"],
        _ => &[],
    }
}

/// `params` without what the method they now choose does not take, after the method changed
/// from `was`; returns whether anything went.
pub(crate) fn method_changed(params: &mut Map<String, Value>, was: &str) -> bool {
    let now = chosen(params).to_string();
    if now == was {
        return false;
    }
    let before = params.len();
    params.retain(|k, _| !TAKEN.contains(&k.as_str()) || takes(&now).contains(&k.as_str()));
    params.len() != before
}

/// The label at the middle of the line the model draws from the source face to the target:
/// "Extrude · 100 mm · 24 layers" (the length in the display units the reply is in; its levels
/// without a grid), or "Sweep".
pub(crate) fn sweep_label(method: &str, v: &Value, units: &DisplaySystem) -> String {
    match (method, v.get("length").and_then(Value::as_f64)) {
        ("extrude", Some(l)) => {
            let whole = |key: &str| v.pointer(key).and_then(Value::as_u64).map(|n| usize::try_from(n).unwrap_or(usize::MAX));
            let steps = match whole("/grid/layers") {
                Some(n) => count(n, "layer"),
                None => count(whole("/levels").unwrap_or(0), "level"),
            };
            format!("Extrude · {} · {steps}", length_text(l, units))
        }
        ("extrude", None) => "Extrude".into(),
        _ => match v.pointer("/grid/layers").and_then(Value::as_u64) {
            Some(n) => format!("Sweep · {}", count(usize::try_from(n).unwrap_or(usize::MAX), "layer")),
            None => "Sweep".into(),
        },
    }
}

/// What to do with a part no single hex method fits, and the tools it names.
const NO_FIT: &str = "Partition it into cells (Geometry › Partition) and mesh them with Partitioned, or mesh it with Tet or Octree.";
const NO_FIT_TOOLS: [(&str, &str); 4] =
    [("Partition ›", "geometry.partition"), ("Partitioned ›", "mesh.cells"), ("Tet ›", "mesh.tet.generate"), ("Octree ›", "mesh.hex.octree")];

/// What a click on the Hex form's boxes asks for.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct HexClicks {
    /// Clear: these keys go, back to what the part gives.
    pub clear: Option<&'static [&'static str]>,
    /// A count box's count (its key) or bias changed, or went back to the size.
    pub count: Option<(&'static str, CountEdit)>,
    /// "Open as …" was clicked.
    pub open_as: bool,
    /// A pick box (or its link) was clicked: the view's picks go to it.
    pub slot: Option<Slot>,
    /// A link to another tool was clicked: its command.
    pub start: Option<&'static str>,
}

/// A change in a count box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum CountEdit {
    /// The count, with Extrude's bias (`None` in a box without one).
    Held(u64, Option<f64>),
    /// Back to the count the size gives.
    FromSize,
}

impl CountEdit {
    /// `params` with the edit made to the count `key`.
    pub(crate) fn apply(self, key: &str, params: &mut Map<String, Value>) {
        match self {
            CountEdit::Held(n, bias) => {
                params.insert(key.into(), json!(n));
                match bias.filter(|b| *b != 1.0) {
                    Some(b) => params.insert("bias".into(), json!(b)),
                    None => params.remove("bias"),
                };
            }
            CountEdit::FromSize => {
                params.remove(key);
                params.remove("bias");
            }
        }
    }
}

/// The bounds the Hex form's schema gives its field `key`.
fn field_range(key: &str) -> Option<(f64, f64)> {
    let fields = fieldcraft_engine::find_command("mesh.hex.generate")?.form?;
    match fields.iter().find(|f| f.key == key)?.kind {
        Kind::Integer { min, max } => Some((min as f64, max as f64)),
        Kind::Number { min: Some(lo), max: Some(hi), .. } => Some((lo, hi)),
        _ => None,
    }
}

/// A count box's link ("Set a count ›" or "From the size ›", published as
/// `form:hex:<key>:link`) and, while a count of `key` is held, its Count field (and Extrude's
/// Bias); returns the change made.
fn count_controls(ui: &mut egui::Ui, key: &str, held: Option<u64>, bias: Option<f64>, shown: Option<u64>, accent_ink: Color32) -> Option<CountEdit> {
    let k = solidcraft_theme::Tokens::get();
    let mut edit = None;
    if let Some(n) = held {
        let (mut count, mut grade) = (n, bias);
        let (lo, hi) = field_range(key).unwrap_or((1.0, 1.0));
        let (bias_lo, bias_hi) = field_range("bias").unwrap_or((1.0, 1.0));
        ui.horizontal(|ui| {
            ui.label(RichText::new("Count").size(k.font_small).color(k.text_dim));
            if kit::number_field(ui, &mut count, lo as u64..=hi as u64, 1.0, "").changed() {
                edit = Some(CountEdit::Held(count, grade));
            }
            if let Some(g) = grade.as_mut() {
                ui.label(RichText::new("Bias").size(k.font_small).color(k.text_dim));
                if kit::number_field(ui, g, bias_lo..=bias_hi, 0.01, "").changed() {
                    edit = Some(CountEdit::Held(count, grade));
                }
            }
        });
    }
    let link = if held.is_some() { "From the size ›" } else { "Set a count ›" };
    let response = ui
        .add(egui::Label::new(RichText::new(link).size(k.font_small).color(accent_ink)).sense(egui::Sense::click()))
        .on_hover_cursor(egui::CursorIcon::PointingHand);
    solidcraft_ui_registry::publish_target(&format!("form:hex:{key}:link"), response.rect);
    if response.clicked() {
        edit = Some(match held {
            Some(_) => CountEdit::FromSize,
            None => CountEdit::Held(shown.unwrap_or(1).max(1), bias.map(|_| 1.0)),
        });
    }
    edit
}

/// Mapped's Shape row (Six sides or Sphere), when the card has one: the user's choice, kept per
/// opening `form`, else what the part is. Returns the shape shown (`true`: Sphere, whose ratio
/// the form draws next) and whether it was just chosen.
pub(crate) fn shape_row(ui: &mut egui::Ui, card: &HexCard, form: Id) -> Option<(bool, bool)> {
    let found = card.sphere?;
    // Bodies of both shapes: the Sides box says which is which, and the sphere's ratio shows.
    if !card.shapes.is_empty() {
        return Some((true, false));
    }
    let id = form.with("hex_sphere");
    let sphere = ui.data(|d| d.get_temp::<bool>(id)).unwrap_or(found);
    match crate::pick_form::options_row(ui, "Shape", &["Six sides", "Sphere"], &["form:shape:sides", "form:shape:sphere"], usize::from(sphere)) {
        Some(chosen) => {
            ui.data_mut(|d| d.insert_temp(id, chosen == 1));
            Some((chosen == 1, true))
        }
        None => Some((sphere, false)),
    }
}

/// The Hex form's boxes ([`hex_card`]), titles in what they are lit in (`accent`, and its
/// target tint), links in `accent_ink`; the `active` pick box bordered in the accent, with
/// `refusal`'s words when the last pick aimed at it was refused.
pub(crate) fn hex_boxes(
    ui: &mut egui::Ui,
    card: &HexCard,
    active: Option<Slot>,
    refusal: Option<&(Slot, String)>,
    accent: Color32,
    accent_ink: Color32,
) -> HexClicks {
    let k = solidcraft_theme::Tokens::get();
    let mut clicks = HexClicks::default();
    for (i, b) in card.boxes.iter().enumerate() {
        let title_ink = match b.lit {
            Lit::Dim => k.text_dim,
            Lit::Accent => accent_ink,
            Lit::Tint => target_tint(accent),
        };
        let target = format!("form:hex:{i}");
        let border = (b.slot.is_some() && b.slot == active).then_some(accent);
        // A click anywhere on a pick box makes it the one the picks go to.
        let sense = if b.slot.is_some() { egui::Sense::click() } else { egui::Sense::hover() };
        let refused = refusal.filter(|(slot, _)| b.slot == Some(*slot)).map(|(_, why)| why.as_str());
        let ((), response) = bordered_sensing(ui, b.title, title_ink, border, &target, sense, |ui| {
            ui.horizontal(|ui| {
                ui.vertical(|ui| {
                    let value = ui.add(egui::Label::new(RichText::new(&b.value).strong().color(k.form_ink)).wrap().sense(sense));
                    let mut chose = value.clicked();
                    if let Some(raw) = &b.raw {
                        value.backing_on_hover_text(raw);
                    }
                    if let Some(why) = refused {
                        chose |= ui.add(egui::Label::new(RichText::new(why).size(k.font_small).color(k.error)).wrap().sense(sense)).clicked();
                    }
                    if let Some(note) = &b.note {
                        chose |= ui.add(egui::Label::new(RichText::new(note).size(k.font_small).color(k.text_dim)).wrap().sense(sense)).clicked();
                    }
                    if let Some(hint) = b.hint {
                        let link = ui
                            .add(egui::Label::new(RichText::new(hint).size(k.font_small).color(accent_ink)).sense(sense))
                            .on_hover_cursor(egui::CursorIcon::PointingHand);
                        solidcraft_ui_registry::publish_target(&format!("{target}:link"), link.rect);
                        chose |= link.clicked();
                    }
                    if chose {
                        clicks.slot = b.slot;
                    }
                    if let Extra::Count { key, held, bias, shown } = &b.extra {
                        clicks.count = count_controls(ui, key, *held, *bias, *shown, accent_ink).map(|e| (*key, e)).or(clicks.count);
                    }
                    if let Extra::Links(links) = &b.extra {
                        ui.horizontal_wrapped(|ui| {
                            for (text, command) in *links {
                                let link = ui
                                    .add(egui::Label::new(RichText::new(*text).size(k.font_small).color(accent_ink)).sense(egui::Sense::click()))
                                    .on_hover_cursor(egui::CursorIcon::PointingHand);
                                solidcraft_ui_registry::publish_target(&format!("form:hex:start:{command}"), link.rect);
                                if link.clicked() {
                                    clicks.start = Some(*command);
                                }
                            }
                        });
                    }
                    if let Some(m) = &card.open_as {
                        let response = ui
                            .add(
                                egui::Label::new(RichText::new(format!("Open as {} ›", label(m))).size(k.font_small).color(accent_ink))
                                    .sense(egui::Sense::click()),
                            )
                            .on_hover_cursor(egui::CursorIcon::PointingHand);
                        solidcraft_ui_registry::publish_target("form:hex:open_as", response.rect);
                        clicks.open_as |= response.clicked();
                    }
                });
                if b.picked {
                    let keys: &'static [&'static str] = match &b.extra {
                        Extra::Clears(keys) => keys,
                        _ => &HELD,
                    };
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Min), |ui| {
                        if kit::text_button(ui, "Clear", true).clicked() {
                            clicks.clear = Some(keys);
                        }
                    });
                }
            });
        });
        if b.slot.is_some() && response.on_hover_cursor(egui::CursorIcon::PointingHand).clicked() {
            clicks.slot = b.slot;
        }
    }
    clicks
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An edge or a vertex reads as the faces it joins, a face without words by its name.
    #[test]
    fn edges_and_vertices_read_as_the_faces_they_join() {
        let key = |f: &str| ("Plate".to_string(), f.to_string());
        let words = FaceWords::from([
            (key("F1:bottom"), face_word(0, Some("bottom"))),
            (key("F2:top"), face_word(1, Some("top"))),
            (key("F6:end"), face_word(5, Some("end"))),
        ]);
        assert_eq!(joined_word(&words, "Plate", false, "F2:top|F6:end~1", Some("10 mm")), "Edge between Face 2 · top and Face 6 · end, 10 mm");
        assert_eq!(joined_word(&words, "Plate", true, "F1:bottom|F2:top|F6:end", None), "Corner of Face 1 · bottom, Face 2 · top and Face 6 · end");
        assert_eq!(joined_word(&words, "Plate", false, "F9", None), "Edge of F9");
        assert_eq!(joined_word(&words, "Plate", true, "", None), "Corner");
    }

    /// Engine text names faces and edges in words, in backticks or after the body's name.
    #[test]
    fn engine_text_names_faces_and_edges_in_words() {
        let key = |f: &str| ("LPrism".to_string(), f.to_string());
        let words = FaceWords::from([(key("F1:top"), face_word(0, Some("top"))), (key("F2:side:l1"), face_word(1, Some("side")))]);
        assert_eq!(
            in_words("the exact edge seed LPrism:F2:side:l1|F1:top (30 exact) is not one curve of the swept cross-section", "LPrism", &words),
            "the exact edge seed Edge between Face 2 · side and Face 1 · top (30 exact) is not one curve of the swept cross-section"
        );
        assert_eq!(in_words("`F1:top` is curved; LPrism:F9 stays", "LPrism", &words), "Face 1 · top is curved; LPrism:F9 stays");
    }

    /// How round faces are meshed is asked for the fast method's quadrilaterals only, and the choice reaches `mesh.shell`:
    /// the ends of a drum with a small bore follow the field by default, and are rings and radii when asked.
    #[test]
    fn round_faces_are_asked_for_fast_quadrilaterals_and_reach_the_mesher() {
        let Some(shell) = fieldcraft_engine::find_command("mesh.shell").and_then(|c| c.form) else { panic!("the shell form") };
        let shown = |given: Value| !hidden_advanced(shell, given.as_object().unwrap()).contains(&"round_faces");
        assert!(shown(json!({"kind": "quad4"})) && shown(json!({"kind": "quad4", "method": "fast"})));
        assert!(!shown(json!({})) && !shown(json!({"kind": "tri3"})) && !shown(json!({"kind": "quad4", "method": "field"})));
        let drum = json!([
            {"command": "solid.cylinder", "params": {"diameter": 600, "height": 200, "base": [0, 0, 0], "body_name": "Drum"}},
            {"command": "solid.cylinder", "params": {"diameter": 60, "height": 200, "base": [0, 0, 0], "operation": "cut", "targets": ["Drum"]}},
        ]);
        let dir = std::env::temp_dir().join(format!("fieldcraft-round-faces-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("drum.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::script_design(&drum.to_string()).unwrap()).unwrap();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        for (choice, faces) in [(None, 2), (Some("radial"), 0)] {
            app.start("mesh.shell.quad").unwrap();
            let form = app.dialog.as_mut().unwrap();
            let mut given: Map<String, Value> = serde_json::from_str(&form.text).unwrap();
            given.insert("size".into(), json!(30));
            given.extend(choice.map(|c| ("round_faces".to_string(), json!(c))));
            form.text = Value::Object(given).to_string();
            let r = app.run_dialog().unwrap();
            assert_eq!(r["field_faces"], faces, "{choice:?}: {r}");
        }
    }

    /// The tet form keeps its method-free main fields in the body, folds its tuning fields under
    /// Advanced, and draws size, bodies and order itself; Run waits for a size or the picks.
    #[test]
    fn the_mesher_form_splits_its_fields() {
        let Some(tet) = fieldcraft_engine::find_command("mesh.tet.generate").and_then(|c| c.form) else { panic!("the tet form") };
        assert_eq!(crate::pick_form::chosen("mesh.tet.generate", &Map::new()), ["meshing"]);
        let main = hidden_main(tet);
        let fold = hidden_advanced(tet, &Map::new());
        for key in ["size", "body", "bodies", "order", "tolerance", "weld", "weld_distance", "feature_angle"] {
            assert!(main.contains(&key), "{key} is not in the body");
        }
        for key in ["meshing", "quality"] {
            assert!(!main.contains(&key) && fold.contains(&key));
        }
        assert!(!fold.contains(&"tolerance") && fold.contains(&"size"));
        assert_eq!(waits(&Map::new()), None, "without a global size the mesher runs at its automatic size");
        let mut joint = json!({"meshing":{"type":"together"},"order":"quadratic"}).as_object().cloned().unwrap_or_default();
        assert_eq!(waits(&joint), Some("Choose Linear for paired Tet4 interfaces."));
        joint.insert("order".into(), json!("linear"));
        assert_eq!(waits(&joint), None);
        let picking = json!({"bodies": []}).as_object().cloned().unwrap_or_default();
        assert_eq!(waits(&picking), Some("Click the bodies to mesh in the view."));
        let mm = DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS);
        let text = |c: &str, size| automatic_text(Some(c), size, &mm);
        assert_eq!(text("mesh.hex.generate", Some((0.00409878, 0.00409878))), ("Automatic: 4.1 mm".into(), Some("from the part's size")));
        assert_eq!(text("mesh.hex.octree", Some((0.002, 0.004))), ("Automatic: 2 mm to 4 mm".into(), Some("from each part's size")));
        assert_eq!(text("mesh.shell", None), ("Automatic".into(), Some("from the part's size")));
        assert_eq!(
            text("mesh.tet.generate", Some((0.0051, 0.0051))),
            ("Automatic: 5.1 mm, finer at curves and thin walls".into(), Some("from the part's size"))
        );
        assert_eq!(text("mesh.tet.generate", None), ("Automatic: follows curvature and thin walls".into(), None));
        assert_eq!(count(1, "edge seed"), "1 edge seed");
        assert_eq!(count(3, "local size"), "3 local sizes");
    }

    /// A detection reply for one body: the plate extrudes along Z; the others do not fit.
    fn plate() -> Detected {
        Ok(json!({"bodies": [{"body": "Plate", "automatic": "extrude", "methods": {
            "extrude": {"source": ["F1:bottom"], "target": ["F1:top"], "levels": 3, "direction": [0.0, 0.0, 1.0], "length": 30.0},
            "sweep": {"why": "no two faces are joined by four-sided faces"},
            "revolve": {"why": "no axis of revolution"},
            "mapped": {"why": "the hole leaves no six sides"},
        }}]}))
    }

    fn params(p: Value) -> Map<String, Value> {
        p.as_object().cloned().unwrap_or_default()
    }

    /// Each method's boxes say what it found, from the part or picked, in the board's words;
    /// one that does not fit says why and Run waits; Automatic names its choice.
    #[test]
    fn the_hex_card_says_what_each_method_uses() {
        let mm = DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS);
        let none = FaceWords::new();
        let auto = hex_card(Some(&plate()), &params(json!({})), &mm, &none, &[], None);
        assert_eq!(auto.boxes.len(), 1);
        assert_eq!((auto.boxes[0].value.as_str(), auto.boxes[0].note.as_deref()), ("Extrude along Z", Some("source F1:bottom, 3 levels")));
        assert_eq!((auto.open_as.as_deref(), auto.waits), (Some("extrude"), None));
        let extrude = hex_card(Some(&plate()), &params(json!({"method": "extrude"})), &mm, &none, &[], None);
        let values: Vec<&str> = extrude.boxes.iter().map(|b| b.value.as_str()).collect();
        assert_eq!(values, ["F1:bottom", "Along Z, 30 mm, 3 levels", "F1:top"]);
        assert_eq!(extrude.boxes[0].note.as_deref(), Some("found from the part"));
        assert!(!extrude.boxes[0].picked && extrude.boxes[0].lit == Lit::Accent);
        let picked = hex_card(Some(&plate()), &params(json!({"method": "extrude", "body": "Plate", "source": "F1:bottom"})), &mm, &none, &[], None);
        assert!(picked.boxes[0].picked && picked.boxes[0].note.as_deref() == Some("chosen"));
        let sweep = hex_card(Some(&plate()), &params(json!({"method": "sweep"})), &mm, &none, &[], None);
        assert_eq!(sweep.boxes[0].value, "Not found");
        assert_eq!(sweep.boxes[0].note.as_deref(), Some("Sweep: no two faces are joined by four-sided side faces."));
        assert_eq!((sweep.boxes[0].hint, sweep.boxes[1].value.as_str()), (Some("Click a face to choose"), "Waits for the source face"));
        assert_eq!(sweep.waits, Some("Pick the source face, or choose another method."));
        // A sweep that fits says its layers, from the size or from an edge seed along it.
        let duct = |grid: Value| -> Detected {
            Ok(json!({"bodies": [{"body": "Duct", "automatic": "sweep", "methods": {
                "sweep": {"source": ["F1:in"], "target": ["F2:out"], "linking": 4, "grid": grid},
            }}]}))
        };
        let sized = duct(json!({"quads": 10, "layers": 2, "hexes": 20, "drawn": true}));
        let sweep = params(json!({"method": "sweep"}));
        let swept = hex_card(Some(&sized), &sweep, &mm, &none, &[], None);
        assert_eq!((swept.boxes[2].title, swept.boxes[2].value.as_str()), ("Layers", "2 from source to target"));
        assert_eq!((swept.boxes[2].note.as_deref(), swept.run_label.as_deref()), (Some("from the size"), Some("Mesh 20 hexes")));
        let seeded = [("Duct".to_string(), "F3:wall|F4:wall".to_string())];
        assert_eq!(hex_card(Some(&sized), &sweep, &mm, &none, &seeded, None).boxes[2].note.as_deref(), Some("from the edge seed"));
        let typed = params(json!({"method": "sweep", "body": "Duct", "layers": 2}));
        let card = hex_card(Some(&sized), &typed, &mm, &none, &seeded, None);
        assert_eq!(
            (card.boxes[2].note.as_deref(), &card.boxes[2].extra),
            (Some("a count"), &Extra::Count { key: "layers", held: Some(2), bias: None, shown: Some(2) })
        );
        let refused = duct(json!({"why": "the exact seed on F3:wall|F4:wall sets 4 layers, not 2"}));
        let card = hex_card(Some(&refused), &typed, &mm, &none, &[], None);
        assert_eq!(card.boxes[2].note.as_deref(), Some("the exact seed on F3:wall|F4:wall sets 4 layers, not 2"));
        assert_eq!(card.waits, Some("The sweep cannot be made as set: the Layers box says why."));
        // A revolution's Segments box, held to a count.
        let flange = Ok(json!({"bodies": [{"body": "Flange", "automatic": "revolve", "methods": {
            "revolve": {"axis": {"point": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, 1.0]}, "full_turn": true, "levels": 1,
                "grid": {"quads": 6, "segments": 24, "hexes": 144, "drawn": true}},
        }}]}));
        let turned = hex_card(Some(&flange), &params(json!({"method": "revolve"})), &mm, &none, &[], None);
        assert_eq!((turned.boxes[1].title, turned.boxes[1].value.as_str()), ("Segments", "24 round the axis"));
        assert_eq!(turned.run_label.as_deref(), Some("Mesh 144 hexes"));
        let mut p = params(json!({"method": "revolve"}));
        CountEdit::Held(24, None).apply("segments", &mut p);
        assert_eq!(p, params(json!({"method": "revolve", "segments": 24})));
        assert_eq!(detect_params(&p), Some(params(json!({"segments": 24, "grid": true}))));
        assert!(!method_changed(&mut p, "revolve"));
        p.insert("method".into(), json!("sweep"));
        assert!(method_changed(&mut p, "revolve"));
        assert_eq!(p, params(json!({"method": "sweep"})), "a revolution's segments are not a sweep's");
        let mapped = hex_card(Some(&plate()), &params(json!({"method": "mapped"})), &mm, &none, &[], None);
        assert_eq!((mapped.sphere, mapped.waits), (Some(false), Some("Choose another method.")));
        // One sentence per method, of what it needs; the engine's paragraph is not shown.
        let five = FaceWords::from_iter((0..5).map(|i| (("Plate".to_string(), format!("F{i}")), face_word(i, None))));
        let mapped = hex_card(Some(&plate()), &params(json!({"method": "mapped"})), &mm, &five, &[], None);
        assert_eq!(mapped.boxes[0].note.as_deref(), Some("Mapped: needs six four-sided faces; this part has 5 faces."));
        let revolve = hex_card(Some(&plate()), &params(json!({"method": "revolve"})), &mm, &none, &[], None);
        assert_eq!(revolve.boxes[0].note.as_deref(), Some("Revolve: no axis this part turns about."));
        let picked_sweep =
            hex_card(Some(&plate()), &params(json!({"method": "sweep", "body": "Plate", "source": "F1:bottom"})), &mm, &none, &[], None);
        assert_eq!(picked_sweep.boxes[0].note.as_deref(), Some("Sweep: no face is joined to F1:bottom by four-sided side faces."));
        assert_eq!(picked_sweep.boxes[1].note, None, "said once, in the Source box");
        let broken = hex_card(
            Some(&Err("edge `E1` is not straight: pick a straight edge".into())),
            &params(json!({"method": "revolve", "axis": "E1"})),
            &mm,
            &none,
            &[],
            None,
        );
        assert_eq!((broken.boxes[0].value.as_str(), broken.boxes[0].picked), ("E1", true));
        assert!(broken.waits.is_some());
        assert_eq!(hex_card(None, &params(json!({"bodies": []})), &mm, &none, &[], None), HexCard::default());
        // Nothing fits: what to do instead, with the tools to do it.
        let bracket = Ok(json!({"bodies": [{"body": "Bracket", "automatic": null, "methods": {
            "extrude": {"why": "-"}, "sweep": {"why": "-"}, "revolve": {"why": "-"}, "mapped": {"why": "-"},
        }}]}));
        let none_fit = hex_card(Some(&bracket), &params(json!({})), &mm, &none, &[], None);
        assert_eq!(none_fit.boxes[0].value, "No single hex method fits this part.");
        assert_eq!(none_fit.boxes[0].note.as_deref(), Some(NO_FIT));
        assert_eq!(none_fit.boxes[0].extra, Extra::Links(&NO_FIT_TOOLS));
        assert!(NO_FIT_TOOLS.iter().all(|(_, c)| fieldcraft_engine::find_command(c).is_some()));
        assert!(none_fit.waits.is_some() && none_fit.open_as.is_none());
        // Faces in words, with their persistent names behind them.
        let words = FaceWords::from([(("Plate".to_string(), "F1:bottom".to_string()), face_word(2, Some("bottom")))]);
        let named = hex_card(Some(&plate()), &params(json!({"method": "extrude"})), &mm, &words, &[], None);
        assert_eq!((named.boxes[0].value.as_str(), named.boxes[0].raw.as_deref()), ("Face 3 · bottom", Some("F1:bottom")));
        assert_eq!(face_word(0, None), "Face 1");
        let Ok(reply) = plate() else { panic!("the plate") };
        let extrusion = &reply["bodies"][0]["methods"]["extrude"];
        assert_eq!(sweep_label("extrude", extrusion, &mm), "Extrude · 30 mm · 3 levels");
        assert_eq!(sweep_label("sweep", &json!({}), &mm), "Sweep");
    }

    /// Extrude's boxes say the source face's grid, the layers and the target, and Run the hexes it
    /// makes; a kept 2D mesh or a picked surface runs as mesh.hex.extrude, with the form's tolerance.
    #[test]
    fn the_extrude_card_shows_its_grid_layers_and_target() {
        let mm = DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS);
        let none = FaceWords::new();
        let reply = |grid: Value| -> Detected {
            Ok(json!({"bodies": [{"body": "Beam", "automatic": "extrude", "methods": {"extrude": {
                "source": ["F6:end"], "target": ["F1:start"], "levels": 2, "direction": [1.0, 0.0, 0.0], "length": 100.0, "grid": grid,
            }}}]}))
        };
        let sized = reply(json!({"section": "size", "quads": 8, "layers": 24, "hexes": 192, "length": 100.0, "layer_size": 4.1, "drawn": true}));
        let extrude = params(json!({"method": "extrude"}));
        let card = hex_card(Some(&sized), &extrude, &mm, &none, &[], None);
        let text: Vec<(&str, Option<&str>)> = card.boxes.iter().map(|b| (b.value.as_str(), b.note.as_deref())).collect();
        assert_eq!(
            text,
            [
                ("F6:end", Some("8 quads from the size · edge seeds change it")),
                ("24 along X, 100 mm", Some("from the size, 4.1 mm each")),
                ("F1:start", Some("the opposite face, found")),
            ]
        );
        assert_eq!(card.run_label.as_deref(), Some("Mesh 192 hexes"));
        assert!(matches!(card.boxes[1].extra, Extra::Count { key: "layers", held: None, bias: Some(1.0), shown: Some(24) }));
        // A seed on an edge along the extrusion gives the count; one on a cap's edge does not.
        let along = [("Beam".to_string(), "F2:side|F3:side".to_string())];
        let seeded = hex_card(Some(&sized), &extrude, &mm, &none, &along, None);
        assert_eq!(seeded.boxes[1].note.as_deref(), Some("from the edge seed, 4.1 mm each"));
        let across = [("Beam".to_string(), "F2:side|F6:end".to_string())];
        assert_eq!(hex_card(Some(&sized), &extrude, &mm, &none, &across, None).boxes[1].note.as_deref(), Some("from the size, 4.1 mm each"));
        assert_eq!((card.boxes[2].slot, card.boxes[2].hint), (Some(Slot::Surface), Some("Click a surface to extrude up to it")));
        let Ok(r) = &sized else { panic!("the reply") };
        assert_eq!(run_as(r, &extrude), None, "the size's grid runs as mesh.hex.generate");
        let kept = reply(json!({"section": "mesh", "quads": 36, "layers": 10, "hexes": 360, "length": 100.0, "layer_size": 10.0, "drawn": true,
            "run": {"command": "mesh.hex.extrude", "params": {"source": [{"body": "Beam", "face": "F6:end"}], "layers": 10}}}));
        let p =
            params(json!({"method": "extrude", "body": "Beam", "layers": 10, "tolerance": 0.1, "to_surface": [{"body": "Wall", "face": "F9:wall"}]}));
        let card = hex_card(Some(&kept), &p, &mm, &none, &[], None);
        assert_eq!(card.boxes[0].note.as_deref(), Some("your 2D mesh: 36 quads, kept"));
        assert_eq!((card.boxes[1].value.as_str(), card.boxes[1].note.as_deref()), ("10 along X", Some("a count, 10 mm each")));
        assert_eq!((card.boxes[2].value.as_str(), card.boxes[2].picked), ("Wall: F9:wall", true));
        assert_eq!(card.boxes[2].extra, Extra::Clears(&["to_surface"]));
        let Ok(r) = &kept else { panic!("the reply") };
        let (command, run) = run_as(r, &p).unwrap();
        assert_eq!((command, run["tolerance"].clone(), run["layers"].clone()), ("mesh.hex.extrude", json!(0.1), json!(10)));
        // A count with a bias, then back to the size.
        let mut p = extrude.clone();
        CountEdit::Held(24, Some(2.0)).apply("layers", &mut p);
        assert_eq!(p, params(json!({"method": "extrude", "layers": 24, "bias": 2.0})));
        CountEdit::FromSize.apply("layers", &mut p);
        assert_eq!(p, extrude);
        assert_eq!(detect_params(&extrude), Some(params(json!({"grid": true}))));
        // Too fine to draw; a grid that cannot be made holds Run.
        let fine = reply(json!({"section": "size", "quads": 30000, "layers": 2, "hexes": 60000, "drawn": false}));
        let note = hex_card(Some(&fine), &extrude, &mm, &none, &[], None).boxes[0].note.clone();
        assert_eq!(note.as_deref(), Some("30000 quads from the size · edge seeds change it · too fine to draw"));
        let along = reply(
            json!({"why": "`F2:side` runs along the extrusion, so the layers never reach it: pick a face across the direction", "slot": "to_surface"}),
        );
        let words = FaceWords::from([(("Beam".to_string(), "F2:side".to_string()), face_word(1, Some("top")))]);
        let refused = hex_card(Some(&along), &extrude, &mm, &words, &[], None);
        assert_eq!(refused.boxes[0].note.as_deref(), Some("found from the part"), "the source is fine");
        assert_eq!(
            refused.boxes[2].note.as_deref(),
            Some("Face 2 · top runs along the extrusion, so the layers never reach it: pick a face across the direction")
        );
        assert!(refused.waits.is_some());
        // A target picked on the source face is refused in the Target box.
        let onto_source = params(json!({"method": "extrude", "body": "Beam", "to_surface": [{"body": "Beam", "face": "F6:end"}]}));
        let both = reply(json!({"why": "face `F6:end` of body `Beam` is both a target and a source or side face"}));
        let card = hex_card(Some(&both), &onto_source, &mm, &none, &[], None);
        assert_eq!(
            (card.boxes[0].note.as_deref(), card.boxes[2].note.as_deref().is_some_and(|n| n.contains("both a target"))),
            (Some("found from the part"), true)
        );
        let broken =
            hex_card(Some(&reply(json!({"why": "the path of section node 3 does not reach the target surface"}))), &extrude, &mm, &none, &[], None);
        assert!(broken.waits.is_some() && broken.run_label.is_none(), "{broken:?}");
        assert_eq!(broken.boxes[0].note.as_deref(), Some("the path of section node 3 does not reach the target surface"));
    }

    /// A block and a sphere: Automatic lists both bodies, each with its method and size, and
    /// Mapped's Sides box says which is which, with no one Shape row for both.
    #[test]
    fn several_bodies_are_listed_each_with_its_method() {
        let mm = DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS);
        let none = FaceWords::new();
        let sides: Vec<String> = (1..=6).map(|i| format!("F{i}")).collect();
        let reply: Detected = Ok(json!({"bodies": [
            {"body": "Block", "automatic": "mapped", "methods": {"mapped": {"sides": sides, "sphere": false}, "extrude": {"why": "-"}}},
            {"body": "Ball", "automatic": "mapped", "methods": {"mapped": {"sides": [], "sphere": true}, "extrude": {"why": "-"}}},
            {"body": "Bar", "automatic": "extrude", "methods": {"extrude": {"source": ["F1"], "target": ["F2"], "levels": 2, "direction": [0.0, 0.0, 1.0]}}},
        ]}));
        let auto = hex_card(Some(&reply), &params(json!({})), &mm, &none, &[], Some("4.1 mm"));
        assert_eq!(auto.boxes.len(), 1);
        assert_eq!(auto.boxes[0].value, "Block: Mapped block, 4.1 mm\nBall: Mapped sphere, 4.1 mm\nBar: Extrude along Z, 2 levels");
        assert_eq!((auto.boxes[0].note.as_deref(), auto.waits, auto.open_as.as_deref()), (None, None, None));
        let two = Ok(json!({"bodies": reply.as_ref().unwrap()["bodies"].as_array().unwrap()[..2].to_vec()}));
        let mapped = hex_card(Some(&two), &params(json!({"method": "mapped"})), &mm, &none, &[], None);
        assert_eq!(mapped.boxes[0].value, "Block: 6 sides, 4 edges each ✓\nBall: one spherical face ✓");
        assert_eq!(mapped.shapes, [("Block".to_string(), false), ("Ball".to_string(), true)]);
        assert_eq!((mapped.sphere, mapped.waits), (Some(true), None));
    }

    /// The query leaves out what does not change what the methods find, and waits for a picked
    /// body; "Open as" switches to Automatic's choice with its faces filled in.
    #[test]
    fn the_hex_form_queries_once_per_state_and_opens_as_its_choice() {
        let p = params(json!({"method": "sweep", "order": 2, "sphere_cube_ratio": 0.5, "source": null, "tolerance": 0.1}));
        assert_eq!(detect_params(&p), Some(params(json!({"tolerance": 0.1, "grid": true}))));
        assert_eq!(detect_params(&params(json!({"bodies": []}))), None);
        let Ok(reply) = plate() else { panic!("the plate") };
        let mut p = params(json!({"method": "auto", "direction": "E1"}));
        open_as(&reply, &mut p, "extrude");
        assert_eq!(p, params(json!({"method": "extrude", "source": "F1:bottom"})));
        p.insert("method".into(), json!("sweep"));
        assert!(!method_changed(&mut p, "extrude") && p.contains_key("source"), "a sweep takes the source too");
        p.insert("method".into(), json!("auto"));
        assert!(method_changed(&mut p, "sweep") && !p.contains_key("source"), "Automatic is held to nothing picked");
        assert_eq!(direction_text([0.0, -2.0, 0.0]), "−Y");
        assert_eq!(direction_text([3.0, 0.0, 4.0]), "(0.6, 0, 0.8)");
        assert_eq!(target_tint(Color32::from_rgb(0x73, 0x49, 0xCD)), Color32::from_rgb(0xAB, 0x92, 0xE1));
    }
}
