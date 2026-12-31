//! The Midsurface form (`geometry.midsurface`): it opens on the walls of its solid, found by the
//! quiet proposal (`ModelApp::midsurface_proposal`): a Solid box, a Walls box (how many, their
//! thicknesses and area, where they lie) with "Choose walls ›" listing each wall to keep or leave
//! out, and a Not covered box saying in plain words which faces no surface stands for, why and
//! what to do. The name is given and the largest thickness is under Advanced; Run says how many
//! surfaces it makes. The walls are lit on the model by thickness and the uncovered faces in the
//! warning tint (`ModelApp::midsurface_overlay`).

use egui::{Color32, Id, RichText};
use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::Quantity;
use serde_json::{Map, Value, json};
use solidcraft_ui_kit as kit;

use crate::mesher_form::{FaceWords, bordered, length_text};
use crate::message::count;

/// The command whose form this is.
pub(crate) const COMMAND: &str = "geometry.midsurface";

/// The fields the card draws itself (the walls in its boxes, the solid in its Solid box), and
/// `review`, which the walls' checklist stands for.
const OWN: [&str; 3] = ["body", "walls", "review"];

/// The fields under the Advanced fold.
const ADVANCED: [&str; 2] = ["max_thickness", "name"];

/// The faces the Not covered box names before it counts the rest.
const LISTED_FACES: usize = 6;

/// What `geometry.midsurface.propose` replied for the open form, or why it could not look.
pub(crate) type Proposed = Result<Value, String>;

/// The fields the form's body hides: the card's own and the Advanced ones.
pub(crate) fn hidden_main() -> Vec<&'static str> {
    OWN.into_iter().chain(ADVANCED).collect()
}

/// The fields the Advanced fold hides: every one but the largest thickness and the name.
pub(crate) fn hidden_advanced(fields: &[fieldcraft_engine::schema::Field]) -> Vec<&'static str> {
    fields.iter().map(|f| f.key).filter(|k| !ADVANCED.contains(k)).collect()
}

/// The proposal the form asks for: its solid and largest thickness; `None` without a solid.
pub(crate) fn query(params: &Map<String, Value>) -> Option<Value> {
    let body = params.get("body").and_then(Value::as_str).filter(|b| !b.is_empty())?;
    let mut q = json!({"body": body});
    if let Some(t) = params.get("max_thickness").filter(|t| t.is_number()) {
        q["max_thickness"] = t.clone();
    }
    Some(q)
}

/// One wall the proposal found.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct WallRow {
    /// Its two faces, by persistent name.
    pub a: String,
    pub b: String,
    /// Its faces in words: "Face 1 · bottom and Face 7 · bottom".
    pub faces: String,
    /// Where it lies: "bottom", "side", "round wall", "wall".
    pub place: String,
    /// In the reply's (display) units.
    pub thickness: f64,
    pub area: f64,
    /// Nothing about it needs a decision.
    pub clear: bool,
    /// Its checklist line: "bottom · 2 mm · 1,200 mm²".
    pub detail: String,
    /// What needs a decision, in plain words.
    pub notes: Vec<String>,
    /// It is built: listed in `walls`, else clear (or every wall with `review`).
    pub chosen: bool,
}

/// A face no surface stands for.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct UncoveredFace {
    /// By persistent name.
    pub face: String,
    /// In words: "Face 7 · top".
    pub word: String,
    /// Why, in plain words.
    pub why: String,
}

/// What the form's boxes say.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct MidCard {
    /// The solid the proposal is of.
    pub body: String,
    pub walls: Vec<WallRow>,
    pub uncovered: Vec<UncoveredFace>,
    /// "6 walls, all 2 mm · 4,768 mm²".
    pub headline: String,
    /// "bottom, 4 sides, top: every one clear".
    pub places: String,
    /// What to do about the uncovered faces.
    pub advice: Option<&'static str>,
    /// Why the walls could not be found.
    pub error: Option<String>,
    /// The line Run waits with.
    pub waits: Option<&'static str>,
    /// "Make 6 surfaces".
    pub run_label: Option<String>,
}

/// The walls `params` list, as pairs of faces; `None` when they list none (every clear wall).
fn listed(params: &Map<String, Value>) -> Option<Vec<(String, String)>> {
    let walls = params.get("walls")?.as_array()?;
    Some(walls.iter().filter_map(|w| Some((w.get("a")?.as_str()?.to_string(), w.get("b")?.as_str()?.to_string()))).collect())
}

/// Where a face lies, from its words ("Face 3 · bottom" lies at the bottom).
fn place_of(word: &str) -> Option<&str> {
    word.split_once(" · ").map(|(_, p)| p)
}

/// Why a face is in no wall, in plain words: `reason` as the proposal gives it, `gap` the
/// distance to the face across from it (in `units`).
fn why(reason: &str, gap: Option<f64>, units: &DisplaySystem) -> String {
    let across = gap.map(|g| length_text(g, units));
    match (reason, across) {
        ("out_of_range", Some(g)) => format!("{g} thick, more than the largest thickness"),
        ("out_of_range", None) => "thicker than the largest thickness".into(),
        ("too_thin", Some(g)) => format!("{g} across, too thin for a surface"),
        ("too_thin", None) => "too thin for a surface".into(),
        ("no_facing_face", _) => "faces nothing across the material".into(),
        ("no_overlap", _) => "does not overlap the face across from it".into(),
        ("too_steep", _) => "meets the face across from it at too steep an angle".into(),
        ("not_plane_or_cylinder", _) => "not flat or cylindrical".into(),
        ("unchecked", _) => "not looked at".into(),
        ("rim", _) => "the rim of a wall left out".into(),
        ("root_fillet", _) => "a root fillet the walls beside it cover".into(),
        ("wall_not_chosen", _) => "its wall is left out".into(),
        (other, _) => other.replace('_', " "),
    }
}

/// `places` in order of first appearance, each counted: "bottom, 4 sides, top".
fn places_line(places: &[&str]) -> String {
    let mut seen: Vec<(&str, u64)> = Vec::new();
    for p in places {
        match seen.iter_mut().find(|(q, _)| q == p) {
            Some((_, n)) => *n += 1,
            None => seen.push((p, 1)),
        }
    }
    seen.iter().map(|(p, n)| if *n == 1 { (*p).to_string() } else { count(*n, p) }).collect::<Vec<_>>().join(", ")
}

/// A built midsurface's properties from its summary (`midsurface_summary`, in the display units
/// it names): its solid, its walls by where they lie, their thickness and their area.
pub(crate) fn summary_rows(v: &Value) -> Vec<(String, String)> {
    let unit = |q: &str| v.pointer(&format!("/units/{q}")).and_then(Value::as_str).map(|u| format!(" {u}")).unwrap_or_default();
    let number = |x: f64| crate::describe::quantity(crate::describe::sig3(x));
    let sheets = v.get("sheets").and_then(Value::as_array).map_or(&[][..], Vec::as_slice);
    let places: Vec<&str> = sheets.iter().map(|w| w.get("place").and_then(Value::as_str).unwrap_or("round wall")).collect();
    let thickness: Vec<f64> = sheets.iter().filter_map(|w| w.get("thickness").and_then(Value::as_f64)).collect();
    let (lo, hi) = (thickness.iter().copied().reduce(f64::min), thickness.iter().copied().reduce(f64::max));
    let mut rows = vec![("Solid".to_string(), v.get("solid").and_then(Value::as_str).unwrap_or_default().to_string())];
    rows.push(("Walls".into(), format!("{}: {}", count(sheets.len() as u64, "wall"), places_line(&places))));
    if let (Some(lo), Some(hi)) = (lo, hi) {
        let range = if number(lo) == number(hi) { number(lo) } else { format!("{}–{}", number(lo), number(hi)) };
        rows.push(("Thickness".into(), format!("{range}{}", unit("length"))));
    }
    if let Some(a) = v.get("area").and_then(Value::as_f64) {
        rows.push(("Area".into(), format!("{}{}", number(a), unit("area"))));
    }
    rows
}

/// The form's boxes from the proposal (`None`: none asked yet, as without a solid) for its
/// parameters, in `units` (the reply's display units), faces in `words` (by body and persistent
/// name; the persistent name when it has none).
pub(crate) fn card(proposed: Option<&Proposed>, params: &Map<String, Value>, units: &DisplaySystem, words: &FaceWords) -> MidCard {
    let reply = match proposed {
        None => return MidCard::default(),
        Some(Err(e)) => {
            return MidCard {
                error: Some(crate::message::plain(e, &|_| None)),
                waits: Some("The walls could not be found: the Walls box says why."),
                ..MidCard::default()
            };
        }
        Some(Ok(r)) => r,
    };
    let body = reply.get("body").and_then(Value::as_str).unwrap_or_default().to_string();
    let word = |face: &str| words.get(&(body.clone(), face.to_string())).cloned();
    let listed = listed(params);
    let review = params.get("review").and_then(Value::as_bool).unwrap_or(false);
    let number = |w: &Value, key: &str| w.get(key).and_then(Value::as_f64).unwrap_or(0.0);
    let area_text = |a: f64| format!("{} {}", crate::describe::quantity(crate::describe::sig3(a)), units.symbol(Quantity::Area));
    let walls: Vec<WallRow> = reply
        .get("walls")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|w| {
            let (a, b) = (w.get("a")?.as_str()?.to_string(), w.get("b")?.as_str()?.to_string());
            let clear = w.get("clear").and_then(Value::as_bool).unwrap_or(false);
            let (wa, wb) = (word(&a), word(&b));
            let round = w.get("round").and_then(Value::as_bool).unwrap_or(false);
            let place = match wa.as_deref().and_then(place_of).or_else(|| wb.as_deref().and_then(place_of)) {
                Some(p) => p.to_string(),
                None if round => "round wall".into(),
                None => "wall".into(),
            };
            let chosen = match &listed {
                Some(l) => l.iter().any(|(x, y)| (*x == a && *y == b) || (*x == b && *y == a)),
                None => clear || review,
            };
            let notes = w
                .get("notes")
                .and_then(Value::as_array)
                .into_iter()
                .flatten()
                .filter_map(Value::as_str)
                .map(|n| crate::message::plain(n, &word))
                .collect();
            let (thickness, area) = (number(w, "thickness"), number(w, "area"));
            Some(WallRow {
                faces: format!("{} and {}", wa.unwrap_or_else(|| a.clone()), wb.unwrap_or_else(|| b.clone())),
                detail: format!("{place} · {} · {}", length_text(thickness, units), area_text(area)),
                place,
                thickness,
                area,
                clear,
                notes,
                chosen,
                a,
                b,
            })
        })
        .collect();
    let uncovered: Vec<UncoveredFace> = reply
        .get("uncovered")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|u| {
            let face = u.get("face")?.as_str()?.to_string();
            let why = why(u.get("reason").and_then(Value::as_str).unwrap_or_default(), u.get("gap").and_then(Value::as_f64), units);
            Some(UncoveredFace { word: word(&face).unwrap_or_else(|| face.clone()), face, why })
        })
        .collect();
    let thicker = reply.get("uncovered").and_then(Value::as_array).is_some_and(|u| u.iter().any(|u| u["reason"] == "out_of_range"));
    let advice = match (uncovered.is_empty(), thicker) {
        (true, _) => None,
        (false, true) => Some("Raise Largest thickness under Advanced to take the thicker ones in, or model them as a beam or a solid apart."),
        (false, false) => Some("Model them as a beam or a solid apart."),
    };
    let chosen: Vec<&WallRow> = walls.iter().filter(|w| w.chosen).collect();
    let n = chosen.len() as u64;
    let shown = |t: f64| length_text(t, units);
    let lo = chosen.iter().map(|w| w.thickness).reduce(f64::min);
    let hi = chosen.iter().map(|w| w.thickness).reduce(f64::max);
    let area: f64 = chosen.iter().map(|w| w.area).sum();
    let area = area_text(area);
    let headline = match (lo, hi) {
        (Some(lo), Some(hi)) if n == 1 || shown(lo) == shown(hi) => {
            format!("{}, {}{} · {area}", count(n, "wall"), if n == 1 { "" } else { "all " }, shown(lo))
        }
        (Some(lo), Some(hi)) => {
            let number = |t: f64| crate::describe::quantity(crate::describe::sig3(t));
            format!("{}, {}–{} {} · {area}", count(n, "wall"), number(lo), number(hi), units.symbol(Quantity::Length))
        }
        _ if walls.is_empty() => "No walls found".into(),
        _ => "No wall chosen".into(),
    };
    let deciding = walls.iter().filter(|w| !w.clear).count() as u64;
    let places = places_line(&chosen.iter().map(|w| w.place.as_str()).collect::<Vec<_>>());
    let places = match (n, deciding) {
        (0, _) if walls.is_empty() => reply.get("summary").and_then(Value::as_str).map(|s| crate::message::plain(s, &word)).unwrap_or_default(),
        (0, _) => "Choose walls to make surfaces of".into(),
        (1, 0) => format!("{places}: clear"),
        (_, 0) => format!("{places}: every one clear"),
        (_, 1) => format!("{places}; 1 wall needs a decision"),
        (_, d) => format!("{places}; {} need a decision", count(d, "wall")),
    };
    MidCard {
        body,
        walls,
        uncovered,
        headline,
        places,
        advice,
        error: None,
        waits: (n == 0).then_some("No wall to make a surface of: choose walls, or raise Largest thickness under Advanced."),
        run_label: (n > 0).then(|| format!("Make {}", count(n, "surface"))),
    }
}

/// `params` with wall `index` of `card` kept or left out: the walls chosen as a list, or none
/// when they are the clear ones (the command's own default).
pub(crate) fn toggle(card: &MidCard, index: usize, params: &mut Map<String, Value>) {
    let chosen: Vec<&WallRow> = card.walls.iter().enumerate().filter(|(i, w)| w.chosen != (*i == index)).map(|(_, w)| w).collect();
    params.remove("review");
    let default = card.walls.iter().filter(|w| w.clear).count() == chosen.len() && chosen.iter().all(|w| w.clear);
    if default {
        params.remove("walls");
    } else {
        params.insert("walls".into(), chosen.iter().map(|w| json!({"a": w.a, "b": w.b})).collect());
    }
}

/// The colour a wall of `thickness` is lit in: the thinnest to the thickest of `range` along
/// `stops` (the contour scale), or `one` when all are one thickness.
pub(crate) fn thickness_colour(thickness: f64, range: (f64, f64), stops: &[Color32], one: Color32) -> Color32 {
    let (lo, hi) = range;
    let last = stops.len().saturating_sub(1);
    if !(hi > lo) || last == 0 {
        return one;
    }
    let at = ((thickness - lo) / (hi - lo)).clamp(0.0, 1.0) * last as f64;
    let below = (at.floor() as usize).min(last.saturating_sub(1));
    let (a, b) = (stops.get(below).copied().unwrap_or(one), stops.get(below + 1).copied().unwrap_or(one));
    crate::theme::mix(a, b, (at - below as f64) as f32)
}

/// What a click on the form's boxes asks for.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct MidClicks {
    /// This wall is kept or left out.
    pub toggled: Option<usize>,
    /// The uncovered faces are shown on the model (the pointer is on "Show them ›", or it was
    /// clicked on).
    pub show_uncovered: bool,
}

/// A small link in `ink`, published as `target`; whether it was clicked, and hovered.
fn link(ui: &mut egui::Ui, text: &str, ink: Color32, target: &str) -> (bool, bool) {
    let k = solidcraft_theme::Tokens::get();
    let response = ui
        .add(egui::Label::new(RichText::new(text).size(k.font_small).color(ink)).sense(egui::Sense::click()))
        .on_hover_cursor(egui::CursorIcon::PointingHand);
    solidcraft_ui_registry::publish_target(target, response.rect);
    (response.clicked(), response.hovered())
}

/// A dim line that wraps.
fn dim(ui: &mut egui::Ui, text: &str) {
    let k = solidcraft_theme::Tokens::get();
    ui.add(egui::Label::new(RichText::new(text).size(k.font_small).color(k.text_dim)).wrap());
}

/// The Solid, Walls and Not covered boxes for `card` (the solid `body` the form holds), links in
/// `accent_ink`, the uncovered faces' title in `warm`; the checklist's and Show them's state kept
/// per opening (`form`).
pub(crate) fn boxes(ui: &mut egui::Ui, card: &MidCard, body: Option<&str>, form: Id, accent_ink: Color32, warm: Color32) -> MidClicks {
    let k = solidcraft_theme::Tokens::get();
    let mut clicks = MidClicks::default();
    bordered(ui, "Solid", k.text_dim, None, "form:mid:solid", |ui| match body {
        Some(b) => {
            ui.label(RichText::new(b).strong().color(k.form_ink));
            dim(ui, "Click another solid to change");
        }
        None => {
            ui.label(RichText::new("Not picked").strong().color(k.form_ink));
            dim(ui, "Click the solid in the view");
        }
    });
    if body.is_none() {
        return clicks;
    }
    let choosing_id = form.with("mid_choose_walls");
    let mut choosing = ui.data(|d| d.get_temp::<bool>(choosing_id)).unwrap_or(false);
    bordered(ui, "Walls", accent_ink, None, "form:mid:walls", |ui| {
        if let Some(e) = &card.error {
            ui.label(RichText::new("Not found").strong().color(k.form_ink));
            dim(ui, e);
            return;
        }
        ui.add(egui::Label::new(RichText::new(&card.headline).strong().color(k.form_ink)).wrap());
        if !card.places.is_empty() {
            dim(ui, &card.places);
        }
        if card.walls.is_empty() {
            return;
        }
        let text = if choosing { "Done choosing ›" } else { "Choose walls ›" };
        if link(ui, text, accent_ink, "form:mid:choose").0 {
            choosing = !choosing;
            ui.data_mut(|d| d.insert_temp(choosing_id, choosing));
        }
        if choosing {
            for (i, w) in card.walls.iter().enumerate() {
                ui.add_space(k.space_4);
                let mut on = w.chosen;
                let response = kit::checkbox(ui, &w.faces, &mut on);
                solidcraft_ui_registry::publish_target(&format!("form:mid:wall:{i}"), response.rect);
                if response.changed() {
                    clicks.toggled = Some(i);
                }
                dim(ui, &w.detail);
                for note in &w.notes {
                    ui.add(egui::Label::new(RichText::new(note).size(k.font_small).color(warm)).wrap());
                }
            }
        }
    });
    let show_id = form.with("mid_show_uncovered");
    let mut show = ui.data(|d| d.get_temp::<bool>(show_id)).unwrap_or(false);
    let title_ink = if card.uncovered.is_empty() { k.text_dim } else { warm };
    bordered(ui, "Not covered", title_ink, None, "form:mid:uncovered", |ui| {
        if card.uncovered.is_empty() {
            ui.label(RichText::new("Nothing").strong().color(k.form_ink));
            dim(ui, "every face is a wall or its rim");
            return;
        }
        ui.label(RichText::new(count(card.uncovered.len() as u64, "face")).strong().color(k.form_ink));
        for u in card.uncovered.iter().take(LISTED_FACES) {
            dim(ui, &format!("{}: {}", u.word, u.why));
        }
        let more = card.uncovered.len().saturating_sub(LISTED_FACES);
        if more > 0 {
            dim(ui, &format!("and {more} more"));
        }
        if let Some(advice) = card.advice {
            dim(ui, advice);
        }
        let (clicked, hovered) = link(ui, if show { "Hide them ›" } else { "Show them ›" }, accent_ink, "form:mid:show");
        if clicked {
            show = !show;
            ui.data_mut(|d| d.insert_temp(show_id, show));
        }
        clicks.show_uncovered = show || hovered;
    });
    clicks
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(p: Value) -> Map<String, Value> {
        p.as_object().cloned().unwrap_or_default()
    }

    fn mm() -> DisplaySystem {
        DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS)
    }

    /// A proposal for a box of 2 mm walls: the bottom, two sides and a chunky 5 mm lid that needs
    /// a decision; a post's top too thick and its side facing nothing.
    fn proposal() -> Proposed {
        let wall = |a: &str, b: &str, t: f64, clear: bool, notes: Value| json!({"a": a, "b": b, "thickness": t, "area": 1000.0, "round": false, "clear": clear, "notes": notes});
        Ok(json!({"body": "Case", "walls": [
            wall("F1", "F7", 2.0, true, json!([])),
            wall("F2", "F8", 2.0, true, json!([])),
            wall("F3", "F9", 2.0, true, json!([])),
            wall("F6", "F12", 5.0, false, json!(["`F6` spans about 2.0 times its thickness, below 5.0: chunky"])),
        ], "uncovered": [
            {"face": "F13", "reason": "out_of_range", "gap": 7.0},
            {"face": "F14", "reason": "no_facing_face", "gap": null},
        ], "summary": "4 walls on `Case`"}))
    }

    fn words() -> FaceWords {
        let w = |f: &str, i: usize, p: Option<&str>| (("Case".to_string(), f.to_string()), crate::mesher_form::face_word(i, p));
        FaceWords::from([
            w("F1", 0, Some("bottom")),
            w("F7", 6, Some("bottom")),
            w("F2", 1, Some("side")),
            w("F3", 2, Some("side")),
            w("F6", 5, Some("top")),
            w("F13", 12, Some("top")),
            w("F14", 13, None),
        ])
    }

    /// The Walls box counts the clear walls with their thickness and area and where they lie; the
    /// one that needs a decision is left out with its note in words; the Not covered box says
    /// why each face is in no wall and what to do; Run makes a surface per wall.
    #[test]
    fn the_card_says_the_walls_and_what_it_cannot_cover() {
        let card = card(Some(&proposal()), &params(json!({"name": "Mid", "body": "Case"})), &mm(), &words());
        assert_eq!(card.headline, "3 walls, all 2 mm · 3,000 mm²");
        assert_eq!(card.places, "bottom, 2 sides; 1 wall needs a decision");
        assert_eq!(card.run_label.as_deref(), Some("Make 3 surfaces"));
        assert_eq!(card.waits, None);
        let lid = &card.walls[3];
        assert!(!lid.chosen && lid.faces == "Face 6 · top and F12" && lid.detail == "top · 5 mm · 1,000 mm²", "{lid:?}");
        assert_eq!(lid.notes, ["Face 6 · top spans about 2.0 times its thickness, below 5.0: chunky"]);
        let why: Vec<(&str, &str)> = card.uncovered.iter().map(|u| (u.word.as_str(), u.why.as_str())).collect();
        assert_eq!(why, [("Face 13 · top", "7 mm thick, more than the largest thickness"), ("Face 14", "faces nothing across the material")]);
        assert!(card.advice.is_some_and(|a| a.starts_with("Raise Largest thickness")));
        assert_eq!(query(&params(json!({"name": "Mid", "body": "Case", "max_thickness": 3}))), Some(json!({"body": "Case", "max_thickness": 3})));
        assert_eq!(query(&params(json!({"name": "Mid"}))), None);
        assert_eq!(super::card(None, &params(json!({})), &mm(), &words()), MidCard::default());
    }

    /// Choosing walls writes them as a list; back to the clear ones, the list goes; with none
    /// left Run waits.
    #[test]
    fn choosing_walls_writes_the_list() {
        let mut p = params(json!({"name": "Mid", "body": "Case"}));
        let first = card(Some(&proposal()), &p, &mm(), &words());
        toggle(&first, 3, &mut p);
        assert_eq!(p["walls"].as_array().map(Vec::len), Some(4));
        let all = card(Some(&proposal()), &p, &mm(), &words());
        assert_eq!((all.headline.as_str(), all.run_label.as_deref()), ("4 walls, 2–5 mm · 4,000 mm²", Some("Make 4 surfaces")));
        toggle(&all, 3, &mut p);
        assert!(!p.contains_key("walls"), "the clear walls are the command's own default: {p:?}");
        for i in 0..3 {
            let now = card(Some(&proposal()), &p, &mm(), &words());
            toggle(&now, i, &mut p);
        }
        let none = card(Some(&proposal()), &p, &mm(), &words());
        assert_eq!((none.run_label, none.headline.as_str()), (None, "No wall chosen"));
        assert!(none.waits.is_some());
        let refused = card(Some(&Err("the open design has no body `Nope`".into())), &p, &mm(), &words());
        assert_eq!(refused.error.as_deref(), Some("the open design has no body Nope"));
    }

    /// One thickness is lit in the accent; several run along the scale from the thinnest.
    #[test]
    fn a_built_midsurface_reads_by_its_walls() {
        let v = json!({"solid": "Case", "area": 3572.4, "units": {"length": "mm", "area": "mm²"}, "sheets": [
            {"place": "side", "thickness": 2.0}, {"place": "end", "thickness": 2.0}, {"place": "side", "thickness": 2.0},
            {"place": "end", "thickness": 2.0}, {"place": "bottom", "thickness": 2.0},
        ]});
        let rows = summary_rows(&v);
        let text: Vec<(&str, &str)> = rows.iter().map(|(k, v)| (k.as_str(), v.as_str())).collect();
        assert_eq!(text, [("Solid", "Case"), ("Walls", "5 walls: 2 sides, 2 ends, bottom"), ("Thickness", "2 mm"), ("Area", "3,570 mm²")]);
    }

    #[test]
    fn walls_are_coloured_by_thickness() {
        let (red, green, blue) = (Color32::RED, Color32::GREEN, Color32::BLUE);
        let stops = [red, green, blue];
        assert_eq!(thickness_colour(2.0, (2.0, 2.0), &stops, Color32::WHITE), Color32::WHITE);
        assert_eq!(thickness_colour(2.0, (2.0, 4.0), &stops, Color32::WHITE), red);
        assert_eq!(thickness_colour(3.0, (2.0, 4.0), &stops, Color32::WHITE), green);
        assert_eq!(thickness_colour(4.0, (2.0, 4.0), &stops, Color32::WHITE), blue);
    }
}
