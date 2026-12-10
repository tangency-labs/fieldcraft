//! The New Set and Edit Set form: a selector (what a pick catches), the pick method, the filters
//! and the picked members, then the name. The selector, method and filters are the view's own
//! pick state ([`crate::PickState`]): the Select bar above the view shows and changes the same
//! state. The members are the selection; Create runs `model.set.create` (Apply `model.set.edit`)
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

/// The open set form's members follow the selection: once per opening, members it opened with
/// (an edited set's, or the selection a "Create set" carried) become the selection; from then on
/// the selection is written into its parameters.
pub(crate) fn sync(app: &mut ModelApp) {
    let Some(d) = app.dialog.as_ref().filter(|d| is_set_form(d.command)) else { return };
    let opening = d.opening;
    let given: Value = serde_json::from_str(&d.text).ok().filter(Value::is_object).unwrap_or_else(|| json!({}));
    let mut params = given.clone();
    if app.pick.tool.loaded != Some(opening) {
        app.pick.tool.loaded = Some(opening);
        // A new set opens named, so Create waits only for the picks.
        let unnamed = params.get("name").and_then(Value::as_str).is_none_or(|n| n.trim().is_empty());
        if unnamed && let Some(map) = params.as_object_mut() {
            map.insert("name".into(), json!(selection::fresh_set_name(&app.session.model, "Set-1")));
        }
        if let Ok(items) = selection::items_from_params(&params)
            && !items.is_empty()
        {
            app.select(items, Mode::Replace);
        }
    }
    let filled = selection::with_members(&params, &app.pick.selection);
    if filled != given
        && let Some(d) = app.dialog.as_mut()
    {
        d.text = serde_json::to_string_pretty(&filled).unwrap_or_else(|_| filled.to_string());
    }
}

/// Why Create waits: the set needs a name and something picked.
pub(crate) fn waits(app: &ModelApp) -> Option<&'static str> {
    let d = app.dialog.as_ref()?;
    let params: Value = serde_json::from_str(&d.text).unwrap_or(Value::Null);
    let named = params.get("name").and_then(Value::as_str).is_some_and(|n| !n.trim().is_empty());
    match (named, app.pick.selection.is_empty()) {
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

/// Pick the labels typed in `text` (the current kind): those in the mesh become the selection,
/// the others are kept to list.
pub(crate) fn set_ids(app: &mut ModelApp, text: &str) {
    app.pick.tool.ids = text.to_string();
    match parse_ids(&app.session.model, app.pick.filter, text) {
        Ok((items, missing)) => {
            app.pick.tool.ids_missing = missing;
            app.pick.tool.ids_error = None;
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
        // Grow.
        let can_grow = grows(app.pick.filter);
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
        // Facing (planned).
        ui.add_enabled_ui(false, |ui| kit::choice_chip(ui, "set_form:facing", &format!("Facing… {PLANNED}"), false))
            .inner
            .on_disabled_hover_text(format!("Picking by facing direction is planned ({PLANNED})"));
    });
    if app.pick.tool.grow && grows(app.pick.filter) {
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
    let narrowed = tool.through || tool.part.is_some() || tool.in_set.is_some() || (tool.grow && grows(app.pick.filter));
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

/// The hint in the empty picked box, by method and kind.
fn pick_hint(app: &ModelApp) -> String {
    let what = app.pick.filter.label().to_lowercase();
    let how = match app.pick.tool.by {
        By::Box => format!("Drag a box around {what}."),
        _ => format!("Click {what}."),
    };
    format!("{how} Shift adds, Cmd or Ctrl toggles, Esc clears.")
}

/// The picked box: the count, where and what a remesh does, with Clear; dashed "Pick in the view"
/// while empty.
fn picked_box(app: &mut ModelApp, ui: &mut egui::Ui) {
    let k = solidcraft_theme::Tokens::get();
    let empty = app.pick.selection.is_empty();
    let (fill, stroke) = if empty { (k.control_fill, k.control_border) } else { (k.selected_bg, k.form_primary) };
    let frame = egui::Frame::new().fill(fill).corner_radius(k.radius_md).inner_margin(egui::Margin::same(k.space_8 as i8));
    let frame = if empty { frame } else { frame.stroke(egui::Stroke::new(1.0, stroke)) };
    let shown = frame.show(ui, |ui| {
        ui.set_width(ui.available_width());
        if empty {
            ui.label(RichText::new("Pick in the view").strong().color(k.form_ink));
            ui.label(RichText::new(pick_hint(app)).size(k.font_small).color(k.text_dim));
            return;
        }
        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                let mut count = app.pick.selection.summary();
                if app.pick.selection.capped() {
                    count.push_str(&format!(" (at most {})", selection::MAX_SELECTION));
                }
                ui.label(RichText::new(count).strong().color(k.form_ink));
                ui.add(egui::Label::new(RichText::new(picked_note(app)).size(k.font_small).color(k.text_dim)).wrap());
                if app.pick.tool.by == By::Ids && !app.pick.tool.ids_missing.is_empty() {
                    ui.add(egui::Label::new(RichText::new(missing_line(&app.pick.tool.ids_missing)).size(k.font_small).color(k.text_dim)).wrap());
                }
            });
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if kit::text_button(ui, "Clear", true).clicked() {
                    app.clear_selection();
                }
            });
        });
    });
    if empty {
        let rect = shown.response.rect;
        let corners = [rect.left_top(), rect.right_top(), rect.right_bottom(), rect.left_bottom(), rect.left_top()];
        let dash = egui::Stroke::new(1.0, stroke);
        ui.painter().extend(kit::dashed_line(&corners, rect, dash, k.space_4, k.space_4));
    }
    solidcraft_ui_registry::publish_target("set_form:picked", shown.response.rect);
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

/// Draw the form; returns where it was drawn.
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

pub(crate) fn show(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens, bounds: Rect, anchor: egui::Pos2) -> Option<Rect> {
    sync(app);
    let d = app.dialog.as_ref()?;
    let spec = fieldcraft_engine::find_command(d.command)?;
    let editing = d.edit_index.is_some() || spec.id == "model.set.edit";
    let title = match d.edit_index {
        Some(index) => format!("Edit {} (Step {})", spec.label.trim_start_matches("Edit "), index + 1),
        None => spec.label.to_string(),
    };
    let form_id = egui::Id::unique(("fc_set_form", spec.id, d.opening));
    let mut params: Value = serde_json::from_str(&d.text).ok().filter(Value::is_object).unwrap_or_else(|| json!({}));
    let error = d.error.clone();
    let running = app.busy().map(str::to_string);
    let waits = waits(app);
    let escape_elsewhere = app.ui.menu.is_some() || app.ui.palette;
    let ctx = ui.ctx().clone();
    let side = kit::frame::Side::Left;
    let frame = kit::Panel::feature_frame(&ctx, kit::LayoutMode::current(&ctx), side);
    let card = kit::Panel::new(&title, egui::Id::unique(crate::context::FORM), anchor, bounds, side, frame)
        .width(crate::context::WIDTH)
        .actions(crate::context::action_label(spec.id, editing), "Cancel");
    let heading = kit::FeatureOptions { icon: spec.id, title: &title, drag_key: "", moved: Vec2::ZERO, docked: anchor, apply_label: None };
    let style = crate::form::style(
        t,
        ["Geometry", "Mesh", "By", "Ids", "Name"].iter().map(|l| crate::fields::label_width(ui, l, false, false)).fold(0.0, f32::max),
    );
    let mut out = (false, kit::Action::None);
    let mut renamed = None;
    let shown = card.window(&ctx).show(&ctx, |ui| {
        out = card.feature(ui, heading, false, waits.is_none(), |ui| {
            kit::section_heading(ui, "Pick");
            offered_filter(app);
            let (geometry, mesh) = kinds_on_offer(app);
            if geometry {
                crate::fields::row(ui, &style, "Geometry", false, "", |ui| {
                    kinds_row(
                        app,
                        ui,
                        Filter::GEOMETRY,
                        &["set_form:pick:bodies", "set_form:pick:faces", "set_form:pick:edges", "set_form:pick:vertices"],
                    )
                });
            }
            if mesh {
                crate::fields::row(ui, &style, "Mesh", false, "", |ui| {
                    kinds_row(
                        app,
                        ui,
                        Filter::MESH,
                        &["set_form:pick:nodes", "set_form:pick:elements", "set_form:pick:element_faces", "set_form:pick:element_edges"],
                    )
                });
            }
            crate::fields::row(ui, &style, "By", false, "", |ui| by_segment(app, ui, true));
            if app.pick.tool.by == By::Ids {
                let mut text = app.pick.tool.ids.clone();
                let hint = if matches!(app.pick.filter, Filter::ElementFaces | Filter::ElementEdges) { "1-20:3, 25:1" } else { "1-40, 77, 80-96" };
                let changed = crate::fields::row(ui, &style, "Ids", false, "", |ui| kit::text_field(ui, &mut text, hint).1);
                if changed {
                    set_ids(app, &text);
                }
                if let Some(e) = &app.pick.tool.ids_error {
                    crate::fields::note(ui, &style, e, style.error);
                }
            }
            kit::section_heading(ui, "Filter");
            filter_chips(app, ui);
            ui.add_space(solidcraft_theme::Tokens::get().space_6);
            picked_box(app, ui);
            ui.add_space(solidcraft_theme::Tokens::get().space_6);
            let mut name = params.get("name").and_then(Value::as_str).unwrap_or_default().to_string();
            let fresh = crate::selection::fresh_set_name(&app.session.model, "Set-1");
            crate::fields::row(ui, &style, "Name", true, "", |ui| {
                ui.add_enabled_ui(!editing, |ui| {
                    if kit::text_field(ui, &mut name, &fresh).1 {
                        renamed = Some(name.clone());
                    }
                });
            });
            if let Some(e) = &error {
                kit::status_line(ui, e, kit::StatusTone::Error);
            }
            kit::ComputeStatus { text: running.as_ref().map(|job| format!("{job} is running")), busy: running.is_some(), applying: running.is_some() }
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
    let (closed, action) = out;
    let escape = ui.input(|i| i.key_pressed(egui::Key::Escape));
    if closed || (action == kit::Action::Cancel && !(escape && escape_elsewhere)) {
        app.close_dialog();
    } else if action == kit::Action::Ok && waits.is_none() && running.is_none() {
        app.submit_dialog();
    }
    shown.map(|r| r.response.rect)
}

#[cfg(test)]
mod tests;
