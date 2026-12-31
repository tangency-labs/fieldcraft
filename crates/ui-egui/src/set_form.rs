//! The New Set and Edit Set form: a selector (what a pick catches), the pick method, the filters
//! and the picked members, then the name, each under a small label. The selector, method and
//! filters are the view's own pick state ([`crate::PickState`]): while the form is open the
//! Select bar is one line naming them and the count. The members are the selection; Create runs `model.set.create` (Apply `model.set.edit`)
//! with them as its member lists.

use egui::{Rect, RichText, Vec2};
use serde_json::{Value, json};
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

use crate::ModelApp;
use crate::selection::tools::{By, PLANNED, Part, grows, parse_ids};
use crate::selection::{self, Filter, Item, Mode};
use crate::theme::Tokens;

/// Whether command `id` opens this form.
pub(crate) fn is_set_form(id: &str) -> bool {
    matches!(id, "model.set.create" | "model.set.edit")
}

/// Most typed labels the form lists as not in the mesh.
const MISSING_SHOWN: usize = 8;

/// The Select bar's filters menu ([`crate::UiState::menu`]).
const FILTERS_MENU: &str = "selection_filters";

/// Most bodies the picked box names.
const BODIES_SHOWN: usize = 3;
/// Design faces the picked box names in words before it only counts them.
const FACES_NAMED: usize = 4;

/// The open set form's members follow the selection: once per opening ([`load`]), members it
/// opened with become the selection; from then on the selection is written into its parameters.
pub(crate) fn sync(app: &mut ModelApp) {
    let Some(d) = app.dialog.as_ref().filter(|d| is_set_form(d.command)) else { return };
    if app.pick.tool.loaded != Some(d.opening) {
        load(app);
    }
    let Some(d) = app.dialog.as_ref() else { return };
    let given: Value = serde_json::from_str(&d.text).ok().filter(Value::is_object).unwrap_or_else(|| json!({}));
    let filled = selection::with_members(&given, &app.pick.selection);
    if filled != given
        && let Some(d) = app.dialog.as_mut()
    {
        d.text = serde_json::to_string_pretty(&filled).unwrap_or_else(|_| filled.to_string());
    }
}

/// The open set form's parameters as given (an edited set's, the selection a "Create set"
/// carried, or `ui.dialog`'s): the members they hold become the selection, and a set without a
/// name takes a fresh one, so Create waits only for the picks.
pub(crate) fn load(app: &mut ModelApp) {
    let Some(d) = app.dialog.as_ref().filter(|d| is_set_form(d.command)) else { return };
    app.pick.tool.loaded = Some(d.opening);
    let mut params: Value = serde_json::from_str(&d.text).ok().filter(Value::is_object).unwrap_or_else(|| json!({}));
    let unnamed = params.get("name").and_then(Value::as_str).is_none_or(|n| n.trim().is_empty());
    if unnamed
        && let Some(map) = params.as_object_mut()
        && let Some(d) = app.dialog.as_mut()
    {
        map.insert("name".into(), json!(selection::fresh_set_name(&app.session.model, "Set-1")));
        d.text = serde_json::to_string_pretty(&params).unwrap_or_else(|_| params.to_string());
    }
    if let Ok(items) = selection::items_from_params(&params)
        && !items.is_empty()
    {
        app.select(items, Mode::Replace);
    }
}

/// Why Create waits: the set needs a name and something picked, and typed Ids that read as labels.
pub(crate) fn waits(app: &ModelApp) -> Option<&'static str> {
    let d = app.dialog.as_ref()?;
    if app.pick.tool.by == By::Ids && app.pick.tool.ids_error.is_some() {
        return Some("Type the Ids as labels and ranges");
    }
    let params: Value = serde_json::from_str(&d.text).unwrap_or(Value::Null);
    let named = params.get("name").and_then(Value::as_str).is_some_and(|n| !n.trim().is_empty());
    let geometry = |i: &Item| matches!(i, Item::Geometry(_));
    match (named, app.pick.selection.is_empty()) {
        // Labels alone would go stale at the next remesh again.
        _ if app.pick.tool.rebuild == Some(d.opening) && !app.pick.selection.items().iter().any(geometry) => {
            Some("Pick the faces, edges or bodies the set is on")
        }
        (_, true) => Some("Pick what the set holds"),
        (false, false) => Some("Name the set"),
        (true, false) => None,
    }
}

/// Choose what picks catch; Ids picks only mesh kinds, so a geometry kind leaves it for Click.
pub(crate) fn set_filter(app: &mut ModelApp, filter: Filter) {
    app.pick.filter = filter;
    if app.pick.tool.by == By::Ids {
        if filter.geometry() {
            app.pick.tool.by = By::Click;
        } else {
            let text = app.pick.tool.ids.clone();
            set_ids(app, &text);
        }
    }
}

/// Pick the labels typed in `text` (the current kind): those in the mesh, narrowed by the part
/// and set filters as every pick is, become the selection; the others are kept to list.
pub(crate) fn set_ids(app: &mut ModelApp, text: &str) {
    app.pick.tool.ids = text.to_string();
    match parse_ids(&app.session.model, app.pick.filter, text) {
        Ok((items, missing)) => {
            app.pick.tool.ids_missing = missing;
            app.pick.tool.ids_error = None;
            let items = app.pick.tool.narrow(&app.session.model, items);
            app.select(items, Mode::Replace);
        }
        Err(e) => {
            app.pick.tool.ids_missing.clear();
            app.pick.tool.ids_error = Some(e);
        }
    }
}

/// A row of selector segments: `kinds`, with the current filter's highlighted.
fn kinds_row(app: &mut ModelApp, ui: &mut egui::Ui, kinds: [Filter; 4], targets: &[&str; 4]) {
    let labels = kinds.map(Filter::short_label);
    let mut index = kinds.iter().position(|f| *f == app.pick.filter).unwrap_or(kinds.len());
    let enabled = [true; 4];
    let config = kit::Segments { targets, enabled: &enabled, small: true, intrinsic: true, ..Default::default() };
    if ui.push_id(targets[0], |ui| kit::segmented(ui, &mut index, &labels, config)).inner
        && let Some(f) = kinds.get(index)
    {
        set_filter(app, *f);
    }
}

/// The pick method's segments (Click, Box, Lasso, and Ids when `with_ids`); the unavailable ones
/// stay greyed with their reason.
pub(crate) fn by_segment(app: &mut ModelApp, ui: &mut egui::Ui, with_ids: bool) -> egui::Response {
    let methods: Vec<By> = By::ALL.into_iter().filter(|b| with_ids || *b != By::Ids).collect();
    // A planned method carries its milestone.
    let labels: Vec<String> =
        methods.iter().map(|b| if *b == By::Lasso { format!("{} {PLANNED}", b.label()) } else { b.label().to_string() }).collect();
    let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
    let reasons: Vec<Option<String>> = methods.iter().map(|b| b.unavailable(app.pick.filter)).collect();
    let reasons: Vec<Option<&str>> = reasons.iter().map(Option::as_deref).collect();
    let enabled: Vec<bool> = reasons.iter().map(Option::is_none).collect();
    let targets: Vec<&str> = methods
        .iter()
        .map(|b| match (with_ids, b) {
            (true, By::Click) => "set_form:by:click",
            (true, By::Box) => "set_form:by:box",
            (true, By::Lasso) => "set_form:by:lasso",
            (true, By::Ids) => "set_form:by:ids",
            (false, By::Click) => "selection_bar:by:click",
            (false, By::Box) => "selection_bar:by:box",
            (false, _) => "selection_bar:by:lasso",
        })
        .collect();
    // Ids picks like Click in the view; the bar, which has no Ids, shows Click.
    let shown = if !with_ids && app.pick.tool.by == By::Ids { By::Click } else { app.pick.tool.by };
    let mut index = methods.iter().position(|b| *b == shown).unwrap_or(0);
    let config =
        kit::Segments { targets: &targets, enabled: &enabled, disabled_reasons: &reasons, small: true, intrinsic: true, ..Default::default() };
    let response = ui.push_id(targets.first().copied().unwrap_or("by"), |ui| kit::segmented(ui, &mut index, &labels, config));
    if response.inner
        && let Some(b) = methods.get(index)
    {
        app.pick.tool.by = *b;
        if *b == By::Ids {
            let text = app.pick.tool.ids.clone();
            set_ids(app, &text);
        }
    }
    response.response
}

/// The part rows picks can be limited to: parts and part instances that have bodies.
fn part_choices(app: &ModelApp) -> Vec<(String, Part)> {
    crate::browser::parts_of(app)
        .nodes
        .into_iter()
        .filter(|n| matches!(n.kind, crate::parts::Kind::Part | crate::parts::Kind::Instance) && !n.bodies.is_empty())
        .map(|n| (n.key, Part { label: n.label, bodies: n.bodies }))
        .collect()
}

/// The filter chips: visible only or through, one part, an existing set, grow, and Facing
/// (planned).
pub(crate) fn filter_chips(app: &mut ModelApp, ui: &mut egui::Ui) {
    ui.horizontal_wrapped(|ui| {
        // The chips wrap within the form's column, in the form and in the Select bar's pop-up.
        ui.set_max_width(crate::context::inner_width());
        let through = app.pick.tool.through;
        let (label, tip) = if through {
            ("Through", "A box picks through the model, hidden items too (click: Visible only)")
        } else {
            ("Visible only", "A box picks only what is visible (click: Through)")
        };
        if kit::choice_chip(ui, "set_form:visible", label, true).backing_on_hover_text(tip).clicked() {
            app.pick.tool.through = !through;
        }
        // Part.
        let part_label = app.pick.tool.part.as_ref().map_or_else(|| "All parts".to_string(), |p| format!("Part: {}", p.label));
        let chip = kit::choice_chip(ui, "set_form:part", &part_label, app.pick.tool.part.is_some()).backing_on_hover_text("Limit picks to one part");
        let parts = part_choices(app);
        let mut items = vec![kit::Item::action("all", "All parts", "").checked(app.pick.tool.part.is_none())];
        items.extend(parts.iter().map(|(key, p)| kit::Item::action(key, &p.label, "").checked(app.pick.tool.part.as_ref() == Some(p))));
        if let Some(picked) = kit::Menu::button_items(&chip, &items) {
            app.pick.tool.part = parts.into_iter().find(|(key, _)| *key == picked.id).map(|(_, p)| p);
        }
        // Grow, on the kind a pick is made of (faces, for nodes picked on faces).
        let can_grow = grows(app.pick_filter());
        let grow_label = if app.pick.tool.grow {
            format!("Grow ≤ {}°", crate::fields::format_number(app.pick.tool.grow_angle.to_degrees()))
        } else {
            "Grow".to_string()
        };
        let chip = ui
            .add_enabled_ui(can_grow, |ui| kit::choice_chip(ui, "set_form:grow", &grow_label, app.pick.tool.grow && can_grow))
            .inner
            .backing_on_hover_text(
                "Grow a pick across edges where the surface turns by at most the angle (faces, element faces), or along edges that run on (edges)",
            )
            .on_disabled_hover_text("Grow widens picks of faces, element faces and edges");
        if chip.clicked() {
            app.pick.tool.grow = !app.pick.tool.grow;
        }
        // In set.
        let sets: Vec<String> = app.session.model.sets().keys().cloned().collect();
        let set_label = app.pick.tool.in_set.as_ref().map_or_else(|| "In set…".to_string(), |s| format!("In {s}"));
        let chip = ui
            .add_enabled_ui(!sets.is_empty(), |ui| kit::choice_chip(ui, "set_form:in_set", &set_label, app.pick.tool.in_set.is_some()))
            .inner
            .backing_on_hover_text("Keep only picks that are members of an existing set")
            .on_disabled_hover_text("The model has no sets yet");
        let mut items = vec![kit::Item::action("", "Any set", "").checked(app.pick.tool.in_set.is_none())];
        items.extend(sets.iter().map(|s| kit::Item::action(s, s, "").checked(app.pick.tool.in_set.as_deref() == Some(s.as_str()))));
        if let Some(picked) = kit::Menu::button_items(&chip, &items) {
            app.pick.tool.in_set = sets.into_iter().find(|s| *s == picked.id);
        }
        // On geometry.
        let can_on = !app.pick.filter.geometry();
        let word = on_geometry_word(app);
        let chip = ui
            .add_enabled_ui(can_on, |ui| kit::choice_chip(ui, "set_form:on_geometry", &word, app.pick.tool.on_geometry.is_some() && can_on))
            .inner
            .backing_on_hover_text(ON_GEOMETRY_TIP)
            .on_disabled_hover_text(ON_GEOMETRY_OFF);
        if can_on {
            on_geometry_menu(app, &chip);
        }
        // Facing (planned).
        ui.add_enabled_ui(false, |ui| kit::choice_chip(ui, "set_form:facing", &format!("Facing… {PLANNED}"), false))
            .inner
            .on_disabled_hover_text(format!("Picking by facing direction is planned ({PLANNED})"));
    });
    grow_angle_row(app, ui);
}

/// The hover text of the On geometry filter, and while the filter is a geometry kind.
const ON_GEOMETRY_TIP: &str =
    "Pick a body, face or edge and select the mesh on it of the kind picked: its nodes, elements, element faces or element edges";
const ON_GEOMETRY_OFF: &str = "Select on geometry picks the mesh on a body, face or edge: pick a mesh kind first";

/// The On geometry filter's word: the geometry kind mesh picks are made on, or off.
fn on_geometry_word(app: &ModelApp) -> String {
    match app.pick.tool.on_geometry {
        Some(f) => format!("On {}", f.label().to_lowercase()),
        None => "On geometry…".to_string(),
    }
}

/// The geometry kinds Select on geometry picks.
const ON_GEOMETRY: [Filter; 3] = [Filter::Bodies, Filter::Faces, Filter::Edges];

/// The On geometry filter's choices, opened from `response`: off, or the geometry kind to pick.
fn on_geometry_menu(app: &mut ModelApp, response: &egui::Response) {
    let on = app.pick.tool.on_geometry;
    let mut items = vec![kit::Item::action("off", "Off: pick the mesh itself", "").checked(on.is_none())];
    items.extend(ON_GEOMETRY.map(|f| kit::Item::action(f.label(), &format!("On {}", f.label().to_lowercase()), "").checked(on == Some(f))));
    if let Some(picked) = kit::Menu::button_items(response, &items) {
        app.pick.tool.on_geometry = ON_GEOMETRY.into_iter().find(|f| f.label() == picked.id);
    }
}

/// The form's filter line, as the design draws it: "Visible only · All parts · Grow · In set…",
/// each a word that toggles or opens its choices; Facing is greyed with its milestone until it is
/// built. The line wraps within the card at the text's own line height, and a word that starts a
/// line takes no separator before it.
fn filter_line(app: &mut ModelApp, ui: &mut egui::Ui) {
    let k = solidcraft_theme::Tokens::get();
    let t = Tokens::get(app.ui.dark);
    let font = egui::FontId::proportional(k.font_label);
    let through = app.pick.tool.through;
    let can_grow = grows(app.pick_filter());
    let can_on = !app.pick.filter.geometry();
    let sets: Vec<String> = app.session.model.sets().keys().cloned().collect();
    let words = [
        if through { "Through".to_string() } else { "Visible only".to_string() },
        app.pick.tool.part.as_ref().map_or_else(|| "All parts".to_string(), |p| format!("Part: {}", p.label)),
        if app.pick.tool.grow {
            format!("Grow ≤ {}°", crate::fields::format_number(app.pick.tool.grow_angle.to_degrees()))
        } else {
            "Grow".to_string()
        },
        app.pick.tool.in_set.as_ref().map_or_else(|| "In set…".to_string(), |s| format!("In {s}")),
        on_geometry_word(app),
        format!("Facing… {PLANNED}"),
    ];
    let targets = ["set_form:visible", "set_form:part", "set_form:grow", "set_form:in_set", "set_form:on_geometry", "set_form:facing"];
    let on = [
        true,
        app.pick.tool.part.is_some(),
        app.pick.tool.grow && can_grow,
        app.pick.tool.in_set.is_some(),
        app.pick.tool.on_geometry.is_some() && can_on,
        false,
    ];
    let enabled = [true, true, can_grow, !sets.is_empty(), can_on, false];
    let tips = [
        if through {
            "A box picks through the model, hidden items too (click: Visible only)".to_string()
        } else {
            "A box picks only what is visible (click: Through)".to_string()
        },
        "Limit picks to one part".to_string(),
        if can_grow {
            "Grow a pick across edges where the surface turns by at most the angle (faces, element faces), or along edges that run on (edges)"
                .to_string()
        } else {
            "Grow widens picks of faces, element faces and edges".to_string()
        },
        if sets.is_empty() { "The model has no sets yet".to_string() } else { "Keep only picks that are members of an existing set".to_string() },
        if can_on { ON_GEOMETRY_TIP.to_string() } else { ON_GEOMETRY_OFF.to_string() },
        format!("Picking by facing direction is planned ({PLANNED})"),
    ];
    let width = |ui: &egui::Ui, text: &str| ui.painter().layout_no_wrap(text.to_owned(), font.clone(), t.text).size().x;
    let mut responses: Vec<egui::Response> = Vec::new();
    ui.horizontal_wrapped(|ui| {
        let gap = k.space_4;
        ui.spacing_mut().item_spacing = egui::vec2(gap, 0.0);
        // A wrapped row is as tall as its text, not the interactive minimum.
        ui.spacing_mut().interact_size.y = ui.painter().layout_no_wrap("·".to_owned(), font.clone(), t.text).size().y;
        for (i, word) in words.iter().enumerate() {
            if i > 0 {
                // The room left on this row (a wrapping row's `available_width` is the whole row).
                if ui.available_size_before_wrap().x < width(ui, "·") + gap + width(ui, word) {
                    ui.end_row();
                } else {
                    ui.add(egui::Label::new(RichText::new("·").font(font.clone()).color(t.text_dim)).extend());
                }
            }
            let live = enabled.get(i).copied().unwrap_or(false);
            let colour = if !live {
                t.text_dim
            } else if on.get(i).copied().unwrap_or(false) {
                t.accent_ink
            } else {
                t.text
            };
            let sense = if live { egui::Sense::click() } else { egui::Sense::hover() };
            // Unbroken, so the row's width decides where a word goes and the label never wraps itself
            // onto a row of its own after a separator.
            let response = ui.add(egui::Label::new(RichText::new(word.as_str()).font(font.clone()).color(colour)).extend().sense(sense));
            // Named as the kit names a choice chip, so scripts reach the word the way they reached the chip.
            if let Some(target) = targets.get(i) {
                solidcraft_ui_registry::publish_target(&format!("dialog:list:{target}"), response.rect);
            }
            let response = response.backing_on_hover_text(tips.get(i).cloned().unwrap_or_default());
            responses.push(if live { response.on_hover_cursor(egui::CursorIcon::PointingHand) } else { response });
        }
    });
    if responses.first().is_some_and(egui::Response::clicked) {
        app.pick.tool.through = !through;
    }
    if let Some(part) = responses.get(1) {
        let parts = part_choices(app);
        let mut items = vec![kit::Item::action("all", "All parts", "").checked(app.pick.tool.part.is_none())];
        items.extend(parts.iter().map(|(key, p)| kit::Item::action(key, &p.label, "").checked(app.pick.tool.part.as_ref() == Some(p))));
        if let Some(picked) = kit::Menu::button_items(part, &items) {
            app.pick.tool.part = parts.into_iter().find(|(key, _)| *key == picked.id).map(|(_, p)| p);
        }
    }
    if can_grow && responses.get(2).is_some_and(egui::Response::clicked) {
        app.pick.tool.grow = !app.pick.tool.grow;
    }
    if let Some(in_set) = responses.get(3).filter(|_| !sets.is_empty()) {
        let mut items = vec![kit::Item::action("", "Any set", "").checked(app.pick.tool.in_set.is_none())];
        items.extend(sets.iter().map(|s| kit::Item::action(s, s, "").checked(app.pick.tool.in_set.as_deref() == Some(s.as_str()))));
        if let Some(picked) = kit::Menu::button_items(in_set, &items) {
            app.pick.tool.in_set = sets.into_iter().find(|s| *s == picked.id);
        }
    }
    if let Some(on_geometry) = responses.get(4).filter(|_| can_on) {
        on_geometry_menu(app, on_geometry);
    }
    grow_angle_row(app, ui);
}

/// The grow angle, while Grow is on for a kind it widens.
fn grow_angle_row(app: &mut ModelApp, ui: &mut egui::Ui) {
    if app.pick.tool.grow && grows(app.pick_filter()) {
        ui.horizontal(|ui| {
            kit::text(ui, "Grow up to", kit::Text::Inline);
            let degrees = app.pick.tool.grow_angle.to_degrees();
            let id = egui::Id::unique("set_form:grow_angle");
            if let crate::fields::NumberEdit::Set(Some(v)) = crate::fields::number(ui, id, Some(degrees), "20", false, 64.0, Some("°"))
                && (0.0..=180.0).contains(&v)
            {
                app.pick.tool.grow_angle = v.to_radians();
            }
        });
    }
}

/// The Select bar's Filter button: the active filters in a few words; it opens the chips.
pub(crate) fn filter_button(app: &mut ModelApp, ui: &mut egui::Ui) -> egui::Response {
    let tool = &app.pick.tool;
    let narrowed = tool.through
        || tool.part.is_some()
        || tool.in_set.is_some()
        || (tool.grow && grows(tool.picks(app.pick.filter)))
        || (tool.on_geometry.is_some() && !app.pick.filter.geometry());
    let summary = tool.summary(app.pick.filter);
    let chip = kit::choice_chip(ui, "selection_bar:filters", &summary, narrowed).backing_on_hover_text("Filters: what narrows or widens a pick");
    if chip.clicked() {
        app.toggle_menu(FILTERS_MENU);
    }
    crate::frame::settings_menu(app, ui, FILTERS_MENU, chip.rect, filter_chips);
    chip
}

/// The bodies of the picked items (geometry by name, mesh entities by their elements' bodies).
fn picked_bodies(app: &ModelApp) -> Vec<String> {
    let c = app.session.model.classification();
    let mut out: Vec<String> = Vec::new();
    for item in app.pick.selection.items() {
        let element = match item {
            Item::Element(e) => Some(*e),
            Item::Face(f) => Some(f.element),
            Item::Edge(e) => Some(e.element),
            Item::Geometry(_) | Item::Node(_) => None,
        };
        let body = match item {
            Item::Geometry(g) => Some(&g.body),
            _ => element.and_then(|e| c.elements().get(&e)).and_then(|t| t.region).and_then(|r| c.entity(r)).map(|g| &g.body),
        };
        if let Some(b) = body
            && !out.contains(b)
        {
            out.push(b.clone());
        }
    }
    out
}

/// What the picked box says under its count: where, and what a remesh does to it.
fn picked_note(app: &ModelApp) -> String {
    let bodies = picked_bodies(app);
    let mut parts = Vec::new();
    // A few design faces are named in words.
    let items = app.pick.selection.items();
    let faces: Vec<(&str, &str)> = items
        .iter()
        .filter_map(|i| match i {
            Item::Geometry(g) if matches!(g.entity, fieldcraft_model::Entity::Face(_)) => Some((g.body.as_str(), g.entity.name()?)),
            _ => None,
        })
        .collect();
    if !faces.is_empty() && faces.len() == items.len() && faces.len() <= FACES_NAMED {
        let words = app.face_words();
        let named: Vec<String> =
            faces.iter().map(|(b, f)| words.get(&((*b).to_string(), (*f).to_string())).cloned().unwrap_or_else(|| (*f).to_string())).collect();
        parts.push(named.join(", "));
    }
    if !bodies.is_empty() {
        let mut on = bodies.iter().take(BODIES_SHOWN).cloned().collect::<Vec<_>>().join(", ");
        if bodies.len() > BODIES_SHOWN {
            on.push_str(&format!(" and {} more", bodies.len() - BODIES_SHOWN));
        }
        parts.push(format!("on {on}"));
    }
    let mesh = app.pick.selection.items().iter().any(|i| !matches!(i, Item::Geometry(_)));
    parts.push(if mesh { "tied to this mesh: a remesh empties it".to_string() } else { "follows remeshes".to_string() });
    parts.join(" · ")
}

/// How picks are made, by method and kind: the slim Select bar's tooltip.
pub(crate) fn pick_hint(app: &ModelApp) -> String {
    let picked = app.pick_filter();
    let what = if picked == app.pick.filter {
        app.pick.filter.label().to_lowercase()
    } else {
        format!("{} to select the {} on them", picked.label().to_lowercase(), app.pick.filter.label().to_lowercase())
    };
    let how = match app.pick.tool.by {
        By::Box => format!("Drag a box around {what}."),
        _ => format!("Click {what}."),
    };
    format!("{how} Shift adds, Cmd or Ctrl toggles; Esc clears the picks, then closes the form.")
}

/// The picked box's lines: the count (with the cap when reached) and where the picks are and
/// what a remesh does to them.
pub(crate) fn picked_lines(app: &ModelApp) -> (String, String) {
    let mut count = app.pick.selection.summary();
    if app.pick.selection.capped() {
        count.push_str(&format!(" (at most {})", selection::MAX_SELECTION));
    }
    (count, picked_note(app))
}

/// The picked box with `lines` ([`picked_lines`]), published as `target`; returns whether its
/// Clear was clicked.
pub(crate) fn picked_frame(ui: &mut egui::Ui, lines: &(String, String), target: &str) -> bool {
    let k = solidcraft_theme::Tokens::get();
    let frame = egui::Frame::new()
        .fill(k.selected_bg)
        .stroke(egui::Stroke::new(1.0, k.form_primary))
        .corner_radius(k.radius_md)
        .inner_margin(egui::Margin::same(k.space_8 as i8));
    let mut clear = false;
    let shown = frame.show(ui, |ui| {
        ui.set_width(ui.available_width());
        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                ui.label(RichText::new(&lines.0).strong().color(k.form_ink));
                ui.add(egui::Label::new(RichText::new(&lines.1).size(k.font_small).color(k.text_dim)).wrap());
            });
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                clear = kit::text_button(ui, "Clear", true).clicked();
            });
        });
    });
    solidcraft_ui_registry::publish_target(target, shown.response.rect);
    ui.add_space(k.space_6);
    clear
}

/// The picked box: the count, where and what a remesh does, with Clear. Nothing while no pick is
/// made: the slim Select bar over the view says what to pick.
fn picked_box(app: &mut ModelApp, ui: &mut egui::Ui) {
    if app.pick.selection.is_empty() {
        return;
    }
    let lines = picked_lines(app);
    if picked_frame(ui, &lines, "set_form:picked") {
        app.clear_selection();
    }
}

/// `3 ids not in the mesh: 210, 211, 212`, listing at most [`MISSING_SHOWN`].
pub(crate) fn missing_line(missing: &[String]) -> String {
    let mut listed = missing.iter().take(MISSING_SHOWN).cloned().collect::<Vec<_>>().join(", ");
    if missing.len() > MISSING_SHOWN {
        listed.push_str(", …");
    }
    let ids = if missing.len() == 1 { "id" } else { "ids" };
    format!("{} {ids} not in the mesh: {listed}", missing.len())
}

/// Which kinds the model has to pick: geometry (a design's bodies, or a mesh tagged with
/// geometry) and the mesh. A kind the model lacks is not offered.
pub(crate) fn kinds_on_offer(app: &ModelApp) -> (bool, bool) {
    let m = &app.session.model;
    (!app.pick.names.is_empty() || !m.classification().entities().is_empty(), !m.nodes().is_empty())
}

/// The pick kind, moved to its counterpart when the model has nothing of its own kind.
pub(crate) fn offered_filter(app: &mut ModelApp) {
    let (geometry, mesh) = kinds_on_offer(app);
    let here = if app.pick.filter.geometry() { geometry } else { mesh };
    let there = if app.pick.filter.geometry() { mesh } else { geometry };
    if !here && there {
        app.pick.filter = app.pick.filter.counterpart();
    }
}

/// A row's small label, on its own line above the row.
pub(crate) fn small_label(ui: &mut egui::Ui, text: &str) {
    let k = solidcraft_theme::Tokens::get();
    ui.label(RichText::new(text).size(k.font_small).color(k.text_dim));
}

/// The Shell side row (#1358), in a model with shells: which face of each picked shell element a
/// pressure or traction on the set acts on, drawn by the command's own `side` field, and under it
/// what the side loads (the view marks it with arrows) or why it cannot be decided. Returns the
/// new side (`None`: removed) and the edited paths when it was changed, and how many of its fields
/// hold text that is not a value yet (OK waits for them).
#[allow(clippy::too_many_arguments)]
fn side_row(
    app: &ModelApp,
    ui: &mut egui::Ui,
    t: &Tokens,
    form: Option<&'static [fieldcraft_engine::schema::Field]>,
    params: &Value,
    salt: egui::Id,
    touched: &std::collections::BTreeSet<String>,
    attempted: bool,
    units: &fieldcraft_model::DisplaySystem,
) -> (Option<(Option<Value>, Vec<String>)>, usize) {
    let Some(fields) = form else { return (None, 0) };
    // Only a model with shells (or a set that already names a side) has a side to choose.
    let sided = params.get("side").is_some_and(|v| !v.is_null());
    if !fields.iter().any(|f| f.key == "side") || !(sided || app.has_shells()) {
        return (None, 0);
    }
    let hidden: Vec<&str> = fields.iter().map(|f| f.key).filter(|k| *k != "side").collect();
    let mut obj = params.as_object().cloned().unwrap_or_default();
    let problems: Vec<(String, String)> = crate::form::messages(fields, &obj).into_iter().filter(|(path, _)| path.starts_with("side")).collect();
    let cx = crate::form::Context {
        units,
        names: &|_| Vec::new(),
        salt: salt.with("side"),
        touched,
        attempted,
        refused: None,
        problems: &problems,
        picked: crate::form::Picked::default(),
        selection: None,
        browse_path: None,
        allow_create: false,
        hidden: &hidden,
        chosen: &[],
    };
    let out = crate::form::show(ui, t, &cx, fields, &mut obj);
    let k = solidcraft_theme::Tokens::get();
    match app.set_side_preview() {
        Some(Ok(faces)) => {
            let shells = faces.iter().filter(|f| app.session.model.element(f.element).is_some_and(|e| e.kind.dimension() == 2)).count();
            let line = if shells == 0 {
                "No shell elements picked: the side changes nothing".to_string()
            } else {
                let plural = if shells == 1 { "" } else { "s" };
                format!("Loads {shells} shell face{plural} on this side: the arrows in the view point onto them")
            };
            ui.add(egui::Label::new(RichText::new(line).size(k.font_small).color(k.text_dim)).wrap());
        }
        Some(Err(why)) => {
            kit::status_line(ui, &why, kit::StatusTone::Error);
        }
        None => {}
    }
    (out.changed.then(|| (obj.get("side").filter(|v| !v.is_null()).cloned(), out.touched)), out.invalid)
}

/// Draw the form in the left column `bounds`, filling it with its buttons at its foot; returns
/// where it was drawn.
pub(crate) fn show(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens, bounds: Rect, anchor: egui::Pos2) -> Option<Rect> {
    sync(app);
    let d = app.dialog.as_ref()?;
    let spec = fieldcraft_engine::find_command(d.command)?;
    let editing = d.edit_index.is_some() || spec.id == "model.set.edit";
    let title = crate::context::form_title(d).unwrap_or_default();
    let form_id = egui::Id::unique(("fc_set_form", spec.id, d.opening));
    let mut params: Value = serde_json::from_str(&d.text).ok().filter(Value::is_object).unwrap_or_else(|| json!({}));
    let error = d.error.clone();
    let (touched, attempted) = (d.touched.clone(), d.attempted);
    let units = app.session.units().clone();
    let running = app.busy().map(str::to_string);
    let waits = waits(app);
    let escape_elsewhere = app.ui.menu.is_some() || app.ui.palette;
    let ctx = ui.ctx().clone();
    let side = kit::frame::Side::Left;
    let frame = kit::Panel::feature_frame(&ctx, kit::LayoutMode::current(&ctx), side);
    // The card fills the column: a longer form scrolls its
    // body above the buttons.
    let card = kit::Panel::new(&title, egui::Id::unique(crate::context::FORM), anchor, bounds, side, frame)
        .width(crate::context::FORM_WIDTH)
        .body_height(Some(bounds.height()))
        .actions(crate::context::action_label(spec.id, editing), "Cancel");
    let heading = kit::FeatureOptions { icon: spec.id, title: &title, drag_key: "", moved: Vec2::ZERO, docked: anchor, apply_label: None };
    let style = crate::form::style(t, crate::fields::label_width(ui, "Ids", false, false));
    let mut out = (false, kit::Action::None);
    let mut renamed = None;
    let mut sided: Option<(Option<Value>, Vec<String>)> = None;
    // Side fields holding text that is not a value yet: OK waits for them.
    let mut side_invalid = 0;
    let shown = crate::context::docked_card(&ctx, &card, egui::Id::unique(crate::context::FORM), bounds, |ui| {
        out = card.feature(ui, heading, false, waits.is_none(), |ui| {
            // The rows lay out within the card's width: a wide row wraps or elides, never widens it.
            ui.set_max_width(crate::context::inner_width());
            offered_filter(app);
            let (geometry, mesh) = kinds_on_offer(app);
            if geometry {
                small_label(ui, "Geometry");
                kinds_row(
                    app,
                    ui,
                    Filter::GEOMETRY,
                    &["set_form:pick:bodies", "set_form:pick:faces", "set_form:pick:edges", "set_form:pick:vertices"],
                );
            }
            if mesh {
                small_label(ui, "Mesh");
                kinds_row(
                    app,
                    ui,
                    Filter::MESH,
                    &["set_form:pick:nodes", "set_form:pick:elements", "set_form:pick:element_faces", "set_form:pick:element_edges"],
                );
            }
            small_label(ui, "By");
            // The bar places its segment by the response; the form needs no rect of it.
            let _ = by_segment(app, ui, true);
            if app.pick.tool.by == By::Ids {
                let mut text = app.pick.tool.ids.clone();
                let hint = if matches!(app.pick.filter, Filter::ElementFaces | Filter::ElementEdges) { "1-20:3, 25:1" } else { "1-40, 77, 80-96" };
                let changed = crate::fields::row(ui, &style, "Ids", false, "", |ui| kit::text_field(ui, &mut text, hint).1);
                if changed {
                    set_ids(app, &text);
                }
                if let Some(e) = &app.pick.tool.ids_error {
                    crate::fields::note(ui, &style, e, style.error);
                } else if !app.pick.tool.ids_missing.is_empty() {
                    // Beside the field, so typed Ids none of which is in the mesh still say so.
                    crate::fields::note(ui, &style, &missing_line(&app.pick.tool.ids_missing), style.dim);
                }
            }
            small_label(ui, "Filter");
            filter_line(app, ui);
            ui.add_space(solidcraft_theme::Tokens::get().space_6);
            picked_box(app, ui);
            let mut name = params.get("name").and_then(Value::as_str).unwrap_or_default().to_string();
            let fresh = crate::selection::fresh_set_name(&app.session.model, "Set-1");
            small_label(ui, "Name");
            ui.add_enabled_ui(!editing, |ui| {
                if kit::text_field(ui, &mut name, &fresh).1 {
                    renamed = Some(name.clone());
                }
            });
            (sided, side_invalid) = side_row(app, ui, t, spec.form, &params, form_id, &touched, attempted, &units);
            if let Some(e) = &error {
                kit::status_line(ui, e, kit::StatusTone::Error);
            }
            kit::ComputeStatus {
                text: running.as_ref().map(|job| format!("{job} is running")),
                busy: running.is_some(),
                applying: running.is_some() || side_invalid > 0,
            }
        });
        if let Some(why) = waits
            && let Some(ok) = solidcraft_ui_registry::rect_of("dialog:ok")
        {
            ui.interact(ok, form_id.with("ok_waits"), egui::Sense::hover()).backing_on_hover_text(why);
        }
    });
    if let Some(name) = renamed
        && let Some(obj) = params.as_object_mut()
        && let Some(d) = app.dialog.as_mut()
    {
        obj.insert("name".into(), json!(name));
        d.text = serde_json::to_string_pretty(&params).unwrap_or_else(|_| params.to_string());
        d.error = None;
    }
    if let Some((new_side, paths)) = sided
        && let Some(obj) = params.as_object_mut()
        && let Some(d) = app.dialog.as_mut()
    {
        match new_side {
            Some(v) => obj.insert("side".into(), v),
            None => obj.remove("side"),
        };
        d.text = serde_json::to_string_pretty(&params).unwrap_or_else(|_| params.to_string());
        d.touched.extend(paths);
        d.error = None;
        d.refused = None;
    }
    // Ids typed this frame changed the picks after the top's `sync`: OK waits on them as they are.
    let waits = self::waits(app);
    let (closed, action) = out;
    let escape = ui.input(|i| i.key_pressed(egui::Key::Escape));
    if closed || (action == kit::Action::Cancel && !(escape && escape_elsewhere)) {
        app.close_dialog();
    } else if action == kit::Action::Ok && waits.is_none() && running.is_none() && side_invalid == 0 {
        app.submit_dialog();
    }
    shown.map(|r| r.response.rect)
}

#[cfg(test)]
mod tests;
