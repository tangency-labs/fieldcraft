//! The Study card (top right, [`WIDTH`] wide, as tall as what it shows; it folds to its header):
//! the results while there are any, what the commands did, what the model still needs and the
//! journal, as the design's Study tabs. Results holds the results controls and the action that
//! clears them; Activity shows the last command run as an event card with the next stage's action
//! and the ones before it as command rows under it; Checks shows the setup's stages and the model
//! check's findings as check rows; History lists the journal, and a click rolls the model to a
//! command. Its foot, the ask box, opens the command search.

use std::collections::VecDeque;
use std::sync::Arc;

use fieldcraft_engine::progress::{Stage, Status};
use fieldcraft_model::{Diagnostic, Severity};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use solidcraft_ui_kit::{self as kit, BackingTooltipExt as _};
use web_time::Instant;

use crate::ModelApp;
use crate::components::{self, FeedAction, FeedEvent, Tone};
use crate::theme::Tokens;

/// The card's width (the design's compact Study card).
pub const WIDTH: f32 = 260.0;
/// Most commands the feed keeps (the oldest drop first).
pub const MAX_FEED: usize = 64;
/// Command rows shown under the latest event (older ones stay in the feed, not on screen).
const SHOWN_ROWS: usize = 12;
/// Check rows shown from the model check before "… n more".
const SHOWN_CHECKS: usize = 40;

/// One command that finished: its id, label, the line it left and its tone (a failure is an
/// error; a result that needs a look, a warning).
#[derive(Clone, Debug, PartialEq)]
pub struct Entry {
    pub command: String,
    pub label: String,
    pub line: String,
    pub tone: Tone,
    pub follow: Follow,
    pub at: Instant,
    /// Its number in the feed, from 1 ([`Feed::push`] gives it).
    pub id: u64,
}

/// What the event card offers after a command: nothing after a query or a failure, the next
/// stage (Remesh while the mesh is out of date) after a change, Merge Nodes after a duplicate
/// check found coincident nodes and no cracks, a repair for cracked faces, and the tool a thing
/// just made is for ([`MADE_FOR`]): the quad surface mesh after a midsurface, Partition after a
/// datum plane. A datum axis or point is an input to other datums: nothing follows it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Follow {
    Nothing,
    Stage,
    MergeNodes,
    /// The checked model's revision and the element labels of all reported crack faces,
    /// empty when the list is incomplete. A later mesh can reuse the labels.
    Cracks {
        revision: u64,
        elements: Arc<[u32]>,
    },
    /// The catalogue entry of the tool the command's result is made for.
    Tool(&'static str),
}

impl Follow {
    /// What follows `command`'s reply `v` at `revision`, `changed` when it changed the model.
    pub fn after(command: &str, v: &Value, changed: bool, revision: u64) -> Follow {
        let found = |key: &str| v.pointer(&format!("/counts/{key}")).and_then(Value::as_u64).is_some_and(|n| n > 0);
        if command == MERGE_CHECK && found("cracks") {
            let labels = v["cracks"]
                .as_array()
                .filter(|faces| Some(faces.len() as u64) == v["counts"]["cracks"].as_u64())
                .and_then(|faces| faces.iter().map(|face| u32::try_from(face["element"].as_u64()?).ok()).collect::<Option<Arc<[u32]>>>());
            Follow::Cracks { revision, elements: labels.unwrap_or_default() }
        } else if command == MERGE_CHECK && found("coincident") {
            Follow::MergeNodes
        } else if let Some((_, tool)) = MADE_FOR.iter().find(|(made, _)| changed && *made == command) {
            Follow::Tool(tool)
        } else if changed && DATUM_INPUTS.contains(&command) {
            Follow::Nothing
        } else if changed {
            Follow::Stage
        } else {
            Follow::Nothing
        }
    }
}

/// The check whose findings Merge Nodes joins, and Merge Nodes.
const MERGE_CHECK: &str = "mesh.check.duplicates";
const MERGE: &str = "mesh.node.merge";
/// A midsurface, and the surface mesh its surfaces are made for: the catalogue's quad entry.
const MIDSURFACE: &str = "geometry.midsurface";
const QUAD_SURFACE: &str = "mesh.shell.quad";
/// What a command makes, and the tool (a catalogue entry) it is made for.
const MADE_FOR: [(&str, &str); 2] = [(MIDSURFACE, QUAD_SURFACE), ("geometry.datum", "geometry.partition")];
/// The datums made to build other datums from.
const DATUM_INPUTS: [&str; 2] = ["geometry.datum.axis", "geometry.datum.point"];

/// The event card's action.
#[derive(Clone, Debug, PartialEq)]
enum Next {
    /// Start a command (its form, when it has parameters), named by `label`.
    Start {
        command: &'static str,
        label: &'static str,
    },
    /// Repeat the operation selected by the engine.
    Remesh,
    CrackRemesh(fieldcraft_engine::CrackRemesh),
}

impl Next {
    fn action(&self, app: &ModelApp) -> (String, Option<String>) {
        match self {
            Next::Start { label, .. } => (format!("Next: {label} →"), None),
            Next::CrackRemesh(run) => {
                let group = &run.bodies;
                if let Some(action) =
                    app.session.outdated_meshes().iter().find(|d| d.remesh.as_deref() == Some(group.as_slice())).and_then(remesh_action)
                {
                    return (action.0, Some(action.1));
                }
                (format!("Remesh {}", body_label(group)), Some(group.join(", ")))
            }
            Next::Remesh => app
                .session
                .outdated_meshes()
                .iter()
                .find_map(remesh_action)
                .map(|(label, tip)| (label, Some(tip)))
                .unwrap_or_else(|| ("Next: Remesh →".into(), None)),
        }
    }
}

fn body_label(group: &[String]) -> String {
    match group {
        [one] => one.clone(),
        [a, b] => format!("{a} and {b}"),
        [first, others @ ..] => format!("{first} + {} others", others.len()),
        [] => String::new(),
    }
}

fn remesh_action(d: &fieldcraft_engine::OutdatedMesh) -> Option<(String, String)> {
    let group = d.remesh.as_deref()?;
    let bodies = body_label(group);
    if let Some(plan) = &d.updated_plan {
        let tip =
            format!("Remesh {} using the current saved plan “{plan}”. This may change existing partitions and mesh settings.", group.join(", "));
        Some((format!("Apply updated plan to {bodies}"), tip))
    } else {
        Some((format!("Remesh {bodies}"), format!("{}\n{}", group.join(", "), d.message)))
    }
}

/// The latest command's next action ([`Follow`]).
fn next(app: &mut ModelApp) -> Option<Next> {
    let follow = &app.feed.newest().next()?.follow;
    match follow {
        Follow::Cracks { revision, elements } if *revision == app.session.revision() => app.session.crack_remesh(elements).map(Next::CrackRemesh),
        Follow::Nothing | Follow::Cracks { .. } => None,
        Follow::MergeNodes => Some(Next::Start { command: MERGE, label: crate::command_label(MERGE) }),
        Follow::Tool(tool) => fieldcraft_engine::catalogue::find(tool).map(|c| Next::Start { command: c.id, label: c.label }),
        Follow::Stage => {
            let stages = app.setup_stages();
            let outdated = stages.iter().any(|s| s.stage == Stage::Mesh && s.status == Status::Outdated);
            if outdated {
                return app.session.outdated_meshes().iter().any(|d| d.remesh.is_some()).then_some(Next::Remesh);
            }
            stages.iter().find(|s| s.status == Status::Next).map(|s| Next::Start { command: s.command, label: s.label })
        }
    }
}

/// The commands run, oldest first, at most [`MAX_FEED`], and when the Activity card last drew
/// the newest.
#[derive(Clone, Debug, Default)]
pub struct Feed {
    entries: VecDeque<Entry>,
    pushed: u64,
    card_pass: Option<u64>,
}

impl Feed {
    /// Keep `entry` as the newest, numbered after the one before; its number.
    pub fn push(&mut self, mut entry: Entry) -> u64 {
        self.pushed += 1;
        entry.id = self.pushed;
        if self.entries.len() >= MAX_FEED {
            self.entries.pop_front();
        }
        self.entries.push_back(entry);
        self.pushed
    }

    /// The Activity tab drew in UI pass `pass`: its card shows the newest entry.
    pub fn card_drawn(&mut self, pass: u64) {
        self.card_pass = Some(pass);
    }

    /// Whether the Activity card shows entry `id` in UI pass `pass`: it is the newest, and the
    /// card drew in this pass or the one before (the view, and its toast, draw before the cards).
    pub fn card_shows(&self, id: u64, pass: u64) -> bool {
        self.entries.back().is_some_and(|e| e.id == id) && self.card_pass.is_some_and(|p| pass.saturating_sub(p) <= 1)
    }

    /// Newest first.
    pub fn newest(&self) -> impl Iterator<Item = &Entry> {
        self.entries.iter().rev()
    }
}

/// The panel's tabs, in the order they show.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Tab {
    /// Shown only while there is a result to show ([`crate::results::panel_active`]).
    Results,
    #[default]
    Activity,
    Checks,
    History,
}

impl Tab {
    const ALL: [Tab; 4] = [Tab::Results, Tab::Activity, Tab::Checks, Tab::History];

    fn label(self) -> &'static str {
        match self {
            Tab::Results => "Results",
            Tab::Activity => "Activity",
            Tab::Checks => "Checks",
            Tab::History => "History",
        }
    }

    fn target(self) -> &'static str {
        match self {
            Tab::Results => "study:results",
            Tab::Activity => "study:activity",
            Tab::Checks => "study:checks",
            Tab::History => "study:history",
        }
    }
}

/// The tabs shown now: Results first while there is a result, then the others.
pub fn tabs(app: &ModelApp) -> Vec<Tab> {
    let results = crate::results::panel_active(app);
    Tab::ALL.into_iter().filter(|t| *t != Tab::Results || results).collect()
}

/// The tab shown: the chosen one, or Activity while the chosen one is hidden.
pub fn shown_tab(app: &ModelApp) -> Tab {
    if tabs(app).contains(&app.ui.study_tab) { app.ui.study_tab } else { Tab::Activity }
}

/// Clear what the Results tab shows: the solver's plot, or an imported result's view.
pub(crate) fn clear_results(app: &mut ModelApp) {
    let (command, params) =
        if app.plot().is_some() { ("results.clear", serde_json::json!({})) } else { ("results.external.view", serde_json::json!({"show": false})) };
    // An error shows in the status bar.
    let _ = app.run(command, params);
}

/// The model check's findings for the model's current revision (one check per change).
fn diagnostics(app: &mut ModelApp) -> Arc<Vec<Diagnostic>> {
    let revision = app.session.revision();
    if app.study_checks.0 != Some(revision) {
        app.study_checks = (Some(revision), Arc::new(app.session.model.check()));
    }
    Arc::clone(&app.study_checks.1)
}

/// The narrowest the header's title slot gets: the panel's name alone.
pub const HEADER_MIN_WIDTH: f32 = 80.0;

/// The panel header's `ContentSlot::Title`: the panel's name on the left and its tabs at the
/// right, as one strip of tight segments so all of them read in full on the compact card. The
/// name gives way when the header has no room for it beside the tabs.
pub(crate) fn header_title(app: &mut ModelApp, ui: &mut egui::Ui) {
    let k = solidcraft_theme::Tokens::get();
    let t = Tokens::get(app.ui.dark);
    let rect = ui.max_rect();
    if !rect.is_positive() {
        return;
    }
    let shown = tabs(app);
    let current = shown_tab(app);
    let font = egui::FontId::proportional(k.font_small);
    let labels: Vec<std::sync::Arc<egui::Galley>> =
        shown.iter().map(|s| ui.painter().layout_no_wrap(s.label().to_owned(), font.clone(), t.text)).collect();
    let pad = k.space_4;
    let strip_width: f32 = labels.iter().map(|g| g.size().x + 2.0 * pad).sum();
    let height = k.control_height - k.space_4;
    let title = ui.painter().layout_no_wrap(solidcraft_ui_text::tr("panel.study").into(), kit::type_face::semibold(k.font_heading), k.form_ink);
    if title.size().x + k.space_8 + strip_width <= rect.width() {
        ui.painter().galley(egui::pos2(rect.left(), rect.center().y - title.size().y / 2.0), title, k.form_ink);
    }
    let strip = egui::Rect::from_min_size(egui::pos2(rect.right() - strip_width, rect.center().y - height / 2.0), egui::vec2(strip_width, height));
    ui.painter().rect_filled(strip, k.control_radius, k.control_fill);
    let mut x = strip.left();
    for (tab, galley) in shown.iter().zip(labels) {
        let cell = egui::Rect::from_min_size(egui::pos2(x, strip.top()), egui::vec2(galley.size().x + 2.0 * pad, height));
        x = cell.right();
        let response = ui.interact(cell, egui::Id::unique(("fc_study_tab", tab.target())), egui::Sense::click());
        response.widget_info(|| egui::WidgetInfo::selected(egui::Role::Tab, true, *tab == current, tab.label()));
        solidcraft_ui_registry::publish_target(tab.target(), cell);
        let selected = *tab == current;
        if selected {
            ui.painter().rect_filled(cell.shrink(1.0), k.control_radius, t.accent_soft);
        } else if response.hovered() {
            ui.painter().rect_filled(cell.shrink(1.0), k.control_radius, t.hover);
        }
        let ink = if selected { t.accent_ink } else { t.text };
        ui.painter().galley_with_override_text_color(egui::pos2(cell.left() + pad, cell.center().y - galley.size().y / 2.0), galley, ink);
        if response.clicked() {
            app.ui.study_tab = *tab;
        }
    }
}

/// The panel's body: the shown tab's contents and the command field at the foot (the tabs are in
/// the header, [`header_title`]). Returns the height they need, which the card follows.
pub fn body(app: &mut ModelApp, ui: &mut egui::Ui) -> f32 {
    let k = solidcraft_theme::Tokens::get();
    let t = Tokens::get(app.ui.dark);
    let margin = crate::context::panel_body_margin(&k);
    let tab = shown_tab(app);
    let foot = k.control_height + f32::from(margin.top) + f32::from(margin.bottom);
    let room = egui::vec2(ui.available_width(), (ui.available_height() - foot).max(0.0));
    let shown = ui
        .allocate_ui_with_layout(room, egui::Layout::top_down(egui::Align::Min), |ui| {
            ui.set_min_size(room);
            if tab == Tab::Results {
                results(app, ui, &t, margin)
            } else {
                let scroll = egui::ScrollArea::vertical().id_salt(("fc_study", tab.target())).auto_shrink([false, false]).show(ui, |ui| {
                    egui::Frame::NONE.inner_margin(margin).show(ui, |ui| {
                        ui.spacing_mut().item_spacing.y = k.space_8;
                        match tab {
                            Tab::Activity | Tab::Results => activity(app, ui),
                            Tab::Checks => checks(app, ui),
                            Tab::History => history(app, ui),
                        }
                    });
                });
                scroll.content_size.y
            }
        })
        .inner;
    egui::Frame::NONE.inner_margin(margin).show(ui, |ui| ask_field(app, ui, &t));
    shown + foot
}

/// The foot's field: "Ask, or type a command…" with the search's shortcut; a click opens the
/// command search, from the next frame (as the ribbon's search field opens it).
fn ask_field(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens) {
    let k = solidcraft_theme::Tokens::get();
    let (rect, ask) = ui.allocate_exact_size(egui::vec2(ui.available_width(), k.control_height), egui::Sense::click());
    let key = crate::appbar::shortcut("K");
    if ui.is_rect_visible(rect) {
        let p = ui.painter();
        let border = if ask.hovered() { t.accent } else { t.border };
        p.rect(rect, egui::CornerRadius::same(k.control_radius), t.field, egui::Stroke::new(1.0, border), egui::StrokeKind::Inside);
        let font = egui::FontId::proportional(k.font_small);
        p.text(rect.left_center() + egui::vec2(k.space_8, 0.0), egui::Align2::LEFT_CENTER, ASK, font.clone(), t.text_dim);
        p.text(rect.right_center() - egui::vec2(k.space_8, 0.0), egui::Align2::RIGHT_CENTER, &key, font, t.text_dim);
    }
    ask.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, ASK));
    app.place("study:ask", rect);
    if ask.on_hover_cursor(egui::CursorIcon::Text).backing_on_hover_text(format!("Search commands ({key})")).clicked() {
        app.search_opening = true;
        ui.ctx().request_repaint();
    }
}

/// The foot field's placeholder.
const ASK: &str = "Ask, or type a command…";

/// The results controls, under the action that clears them; returns the height they need, which
/// the card sizes to (the controls fill the card's room and scroll in it).
fn results(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens, margin: egui::Margin) -> f32 {
    let clear = egui::Frame::NONE.inner_margin(egui::Margin { bottom: 0, ..margin }).show(ui, |ui| {
        let clear = kit::button(ui, "Clear results", kit::Button::Normal);
        app.place("study:clear_results", clear.rect);
        if clear.clicked() {
            clear_results(app);
        }
    });
    clear.response.rect.height() + ui.spacing().item_spacing.y + crate::results_panel::body(app, ui, t)
}

/// The latest command as an event with what follows it ([`next`]), then the ones before it.
fn activity(app: &mut ModelApp, ui: &mut egui::Ui) {
    // Noted before the feed is read: the newest entry, however new, is what the card shows.
    app.feed.card_drawn(ui.ctx().cumulative_pass_nr());
    let next = next(app);
    let Some(latest) = app.feed.newest().next() else {
        let t = Tokens::get(app.ui.dark);
        ui.label(egui::RichText::new("Nothing run yet: what each command does shows here.").color(t.text_dim));
        return;
    };
    let action = next.as_ref().map(|n| n.action(app));
    let repair = match &latest.follow {
        Follow::Cracks { revision, .. } if *revision != app.session.revision() => Some("Model changed. Run Check Duplicates again.".to_owned()),
        Follow::Cracks { .. } if next.is_none() => Some(format!("{}\nChoose a repair for the cracked interface.", latest.line)),
        _ => None,
    };
    let actions: Vec<FeedAction> = action.iter().map(|(label, tip)| FeedAction { label, tooltip: tip.as_deref(), primary: true }).collect();
    let event = FeedEvent {
        tone: latest.tone,
        title: &latest.label,
        time: &crate::files::ago(latest.at.elapsed().as_secs()),
        detail: repair.as_deref().unwrap_or(&latest.line),
        actions: &actions,
    };
    let clicked = components::feed_event(ui, &event);
    let event_rect = ui.min_rect();
    for e in app.feed.newest().skip(1).take(SHOWN_ROWS) {
        components::command_row(ui, e.tone, &e.label, &crate::files::ago(e.at.elapsed().as_secs()));
    }
    app.place("study:event", event_rect);
    let started = match (clicked, next) {
        (Some(0), Some(Next::Start { command, .. })) => app.start_button(command),
        (Some(0), Some(Next::Remesh)) => app.remesh(None),
        (Some(0), Some(Next::CrackRemesh(run))) => app.run_mesher(&run.command, run.params),
        _ => Ok(()),
    };
    if let Err(e) = started {
        app.set_status(e, true);
    }
}

/// The setup's stages, then the model check's findings, as check rows.
fn checks(app: &mut ModelApp, ui: &mut egui::Ui) {
    let stages = app.setup_stages();
    let mut remesh = None;
    for s in stages.iter().filter(|s| s.status != Status::Optional) {
        let (tone, word) = match s.status {
            Status::Done => (Tone::Ok, "done"),
            Status::Outdated => (Tone::Warning, "out of date"),
            Status::Blocked => (Tone::Error, "blocked"),
            Status::Next => (Tone::Warning, "next"),
            Status::Todo | Status::Optional => (Tone::Warning, "to do"),
        };
        let row = components::check_row(ui, tone, s.label, word);
        if let Some(detail) = &s.detail {
            row.on_hover_text(detail);
        }
        if s.stage == Stage::Mesh && s.status == Status::Outdated {
            // A shared operation appears on every member's warning. Offer it once.
            let actions = app.session.outdated_meshes().iter().filter(|d| d.remesh.as_ref().is_none_or(|g| g.first() == Some(&d.body)));
            for d in actions.take(SHOWN_CHECKS) {
                if let Some((label, tip)) = remesh_action(d) {
                    if kit::button(ui, label, kit::Button::Normal).on_hover_text(tip).clicked() {
                        remesh = Some(d.body.clone());
                    }
                } else {
                    ui.label(&d.message);
                }
            }
        }
    }
    if let Some(body) = remesh
        && let Err(e) = app.remesh(Some(&body))
    {
        app.set_status(e, true);
    }
    let found = diagnostics(app);
    for d in found.iter().take(SHOWN_CHECKS) {
        let tone = match d.severity {
            Severity::Error => Tone::Error,
            Severity::Warning => Tone::Warning,
        };
        components::check_row(ui, tone, &d.message, &d.subject);
    }
    if found.len() > SHOWN_CHECKS {
        let t = Tokens::get(app.ui.dark);
        ui.label(egui::RichText::new(format!("… {} more", found.len() - SHOWN_CHECKS)).color(t.text_dim));
    }
}

/// The journal as the dock's History lane holds it, one row per run of a command, the undone ones
/// greyed; a click rolls the model to just after the row's commands.
fn history(app: &mut ModelApp, ui: &mut egui::Ui) {
    let (items, done) = crate::timeline::cached_items(app);
    if items.is_empty() {
        let t = Tokens::get(app.ui.dark);
        ui.label(egui::RichText::new("Nothing run yet: each command joins the history.").color(t.text_dim));
        return;
    }
    let mut roll = None;
    for (i, item) in items.iter().enumerate() {
        let count = if item.count() > 1 { format!("× {}", item.count()) } else { String::new() };
        let handle = format!("study:history:{i}");
        let row = kit::Row {
            icon: crate::timeline::icon(item),
            label: crate::command_label(&item.command),
            handle: Some(&handle),
            dim: item.start >= done,
            count: &count,
            ..Default::default()
        };
        // The kit publishes the row as `row:study:history:<i>`.
        if kit::tree_row(ui, ui.make_persistent_id(("fc_study_history", i)), &row).clicked {
            roll = Some(item.end);
        }
    }
    if let Some(target) = roll {
        app.roll_to(target);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::test_support::{click, flat, frame, texts};
    use serde_json::json;

    /// The feed keeps the newest [`MAX_FEED`] commands, newest first.
    #[test]
    fn the_feed_keeps_the_newest_commands() {
        let mut feed = Feed::default();
        let at = Instant::now();
        for i in 0..MAX_FEED + 3 {
            feed.push(Entry {
                command: format!("c{i}"),
                label: String::new(),
                line: String::new(),
                tone: Tone::Ok,
                follow: Follow::Nothing,
                at,
                id: 0,
            });
        }
        assert_eq!(feed.newest().count(), MAX_FEED);
        assert_eq!(feed.newest().next().map(|e| e.command.as_str()), Some(format!("c{}", MAX_FEED + 2).as_str()));
    }

    /// A command run lands in the feed with the line it left, and the Study panel shows it as an
    /// event with the next stage's action; Checks lists the stages.
    #[test]
    fn the_panel_shows_the_last_command_and_the_checks() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        app.run("model.check", json!({})).unwrap();
        let last = app.feed.newest().next().cloned().unwrap();
        assert_eq!(last.command, "model.check");
        assert_ne!(last.tone, Tone::Error);
        assert!(!last.line.is_empty());
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let mut texts_seen = Vec::new();
        for tab in [Tab::Activity, Tab::Checks] {
            app.ui.study_tab = tab;
            for _ in 0..3 {
                let shapes = frame(&ctx, 320.0, vec![], |ui| {
                    body(&mut app, ui);
                });
                texts_seen = texts(&shapes);
            }
            match tab {
                Tab::Activity => assert!(texts_seen.contains(&last.label), "{texts_seen:?}"),
                _ => assert!(texts_seen.iter().any(|t| t == "Mesh") && texts_seen.iter().any(|t| t == "done"), "{texts_seen:?}"),
            }
        }
    }

    fn two_boxes(name: &str) -> (std::path::PathBuf, fieldcraft_engine::Session) {
        let recipe = json!({"commands":[
            {"command":"solid.box","params":{"body_name":"Box","length":20,"width":10,"height":10}},
            {"command":"solid.split_body","params":{"body":"Box","plane":{"origin":[10,0,0],"normal":[1,0,0]}}}
        ]});
        open_boxes(name, recipe)
    }

    fn open_boxes(name: &str, recipe: Value) -> (std::path::PathBuf, fieldcraft_engine::Session) {
        let dir = crate::files::tests::temp(name);
        let path = dir.join("boxes.solidcraft");
        std::fs::write(&path, fieldcraft_geometry::script_design(&recipe.to_string()).unwrap()).unwrap();
        let mut s = fieldcraft_engine::Session::default();
        s.execute("geometry.open", &json!({"path":path})).unwrap();
        (dir, s)
    }

    #[test]
    fn cracks_between_blocks_leave_bar_remesh_in_checks() {
        for outdated in [false, true] {
            let (dir, mut s) = open_boxes(
                "block-cracks",
                json!({"commands":[
                    {"command":"solid.box","params":{"body_name":"Bar","length":20,"width":10,"height":10,"corner":[100,0,0]}}
                ]}),
            );
            s.execute("mesh.hex.generate", &json!({"body":"Bar","size":5})).unwrap();
            for (body, x) in [("A", 0), ("B", 1)] {
                let corners = [[x, 0, 0], [x + 1, 0, 0], [x + 1, 1, 0], [x, 1, 0], [x, 0, 1], [x + 1, 0, 1], [x + 1, 1, 1], [x, 1, 1]];
                s.execute("mesh.block", &json!({"body":body,"kind":"hex8","corners":corners,"divisions":[1,1,1],"merge":0})).unwrap();
            }
            if outdated {
                s.execute("mesh.size.set", &json!({"name":"Fine","size":2.5,"bodies":["Bar"]})).unwrap();
            }
            let mut app = ModelApp::new(s);
            let report = app.run(MERGE_CHECK, json!({})).unwrap();
            assert_eq!(report["counts"]["cracks"], 2);
            let ctx = egui::Context::default();
            crate::theme::apply(&ctx, true);
            let shapes = frame(&ctx, WIDTH, vec![], |ui| activity(&mut app, ui));
            let drawn = texts(&shapes);
            assert!(!drawn.iter().any(|t| t.contains("Remesh")), "{drawn:?}");
            assert!(drawn.iter().any(|t| t.contains("Choose a repair")), "{drawn:?}");
            if outdated {
                let before = ["A", "B"].map(|body| app.session.model.body_mesh(body));
                click_action(&mut app, &ctx, checks, "Remesh Bar");
                assert!(app.session.outdated_meshes().is_empty());
                assert_eq!(["A", "B"].map(|body| app.session.model.body_mesh(body)), before);
                assert_eq!(app.session.model.body_elements("Bar").len(), 128);
            }
            let _ = std::fs::remove_dir_all(dir);
        }
    }

    fn joint_cracks(name: &str) -> (std::path::PathBuf, fieldcraft_engine::Session) {
        let (dir, mut s) = open_boxes(
            name,
            json!({"commands":[
                {"command":"solid.box","params":{"body_name":"A","length":10,"width":10,"height":10}},
                {"command":"solid.box","params":{"body_name":"B","length":10,"width":10,"height":10,"corner":[20,0,0],"operation":"new"}},
                {"command":"solid.box","params":{"body_name":"Bar","length":20,"width":10,"height":10,"corner":[100,0,0],"operation":"new"}}
            ]}),
        );
        s.execute("mesh.hex.generate", &json!({"bodies":["A","B"],"size":5})).unwrap();
        let nodes = s.model.body_mesh("B").nodes;
        s.execute("mesh.node.move", &json!({"nodes":nodes,"by":[-10,0,0],"on_geometry":false})).unwrap();
        (dir, s)
    }

    #[test]
    fn cracks_do_not_follow_reused_element_labels() {
        let (dir, s) = joint_cracks("reused-labels");
        let mut app = ModelApp::new(s);
        let report = app.run(MERGE_CHECK, json!({})).unwrap();
        assert_eq!(report["counts"]["cracks"], 8);
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let draw = |app: &mut ModelApp| texts(&frame(&ctx, WIDTH, vec![], |ui| activity(app, ui)));
        // A read-only script leaves the report current.
        app.run_script(&json!([{"command":"mesh.quality","params":{}}])).unwrap();
        assert!(draw(&mut app).iter().any(|t| t == "Remesh A and B"));

        // A script changes the model without replacing the check in Activity.
        app.run_script(&json!([
            {"command":"mesh.clear","params":{"bodies":["A","B"]}},
            {"command":"mesh.hex.generate","params":{"body":"Bar","size":5}}
        ]))
        .unwrap();
        assert_eq!(app.feed.newest().next().unwrap().command, MERGE_CHECK);
        let bar = app.session.model.body_elements("Bar");
        let cracks = report["cracks"].as_array().unwrap();
        assert_eq!(cracks.len(), 8);
        assert!(cracks.iter().all(|face| bar.contains(&u32::try_from(face["element"].as_u64().unwrap()).unwrap())));
        let drawn = draw(&mut app);
        assert!(!drawn.iter().any(|t| t.contains("Remesh")), "{drawn:?}");
        assert!(!drawn.iter().any(|t| t.contains("crack faces")), "{drawn:?}");
        assert!(drawn.iter().any(|t| t.contains("Run Check Duplicates again")), "{drawn:?}");

        assert_eq!(app.run(MERGE_CHECK, json!({})).unwrap()["counts"]["cracks"], 0);
        assert!(!draw(&mut app).iter().any(|t| t.contains("Run Check Duplicates again")));
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn crack_action_replays_the_joint_mesh_despite_unrelated_warnings() {
        for warning in ["none", "outdated", "blocked"] {
            let (dir, mut s) = joint_cracks("joint-cracks");
            if warning == "blocked" {
                s.execute("mesh.shell", &json!({"body":"Bar","size":5})).unwrap();
                let face = s.design.as_ref().unwrap().body("Bar").unwrap().faces()[0].name.clone();
                s.execute("mesh.seed.face", &json!({"faces":[{"body":"Bar","face":face}],"count":4})).unwrap();
            } else {
                s.execute("mesh.hex.generate", &json!({"body":"Bar","size":5})).unwrap();
                if warning == "outdated" {
                    s.execute("mesh.size.set", &json!({"name":"Fine","size":2.5,"bodies":["Bar"]})).unwrap();
                }
            }
            let bar = s.model.body_mesh("Bar");
            let warnings = s.outdated_meshes().to_vec();
            assert_eq!(warnings.len(), usize::from(warning != "none"));
            assert_eq!(warnings.first().is_some_and(|d| d.remesh.is_none()), warning == "blocked");
            let mut app = ModelApp::new(s);
            assert_eq!(app.run(MERGE_CHECK, json!({})).unwrap()["counts"]["cracks"], 8);
            let ctx = egui::Context::default();
            crate::theme::apply(&ctx, true);
            click_action(&mut app, &ctx, activity, "Remesh A and B");
            assert_eq!(app.session.journal.last().unwrap().1["bodies"], json!(["A", "B"]));
            assert_eq!(app.session.model.body_mesh("Bar"), bar);
            assert_eq!(app.session.outdated_meshes(), warnings);
            assert_eq!(app.run(MERGE_CHECK, json!({})).unwrap()["counts"]["cracks"], 0);
            let _ = std::fs::remove_dir_all(dir);
        }
    }

    fn click_action(app: &mut ModelApp, ctx: &egui::Context, draw: fn(&mut ModelApp, &mut egui::Ui), label: &str) {
        let shapes = frame(ctx, WIDTH, vec![], |ui| draw(app, ui));
        let at = flat(&shapes)
            .into_iter()
            .find_map(|s| match s {
                egui::Shape::Text(t) if t.galley.text() == label => Some(t.pos + t.galley.size() / 2.),
                _ => None,
            })
            .unwrap_or_else(|| panic!("expected {label} in {:?}", texts(&shapes)));
        frame(ctx, WIDTH, click(at), |ui| draw(app, ui));
        app.wait_loaded();
    }

    #[test]
    fn both_study_tabs_identify_the_updated_plan_before_applying_it() {
        let (dir, mut s) = two_boxes("updated-plan");
        let plan = |size| json!({"body":"Box.1","name":"Fine","size":size});
        s.execute("mesh.plan", &plan(5)).unwrap();
        s.execute("mesh.plan.apply", &json!({"plan":"Fine"})).unwrap();
        let mut app = ModelApp::new(s);
        app.run("mesh.plan", plan(2)).unwrap();
        let (label, tip) = next(&mut app).unwrap().action(&app);
        assert_eq!(label, "Apply updated plan to Box.1");
        assert!(tip.unwrap().contains("“Fine”"));
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        for tab in [Tab::Activity, Tab::Checks] {
            app.ui.study_tab = tab;
            let shapes = frame(&ctx, WIDTH, vec![], |ui| {
                body(&mut app, ui);
            });
            assert!(texts(&shapes).contains(&label), "{:?}", texts(&shapes));
        }
        app.remesh(Some("Box.1")).unwrap();
        app.wait_loaded();
        assert!(app.session.outdated_meshes().is_empty());
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn activity_remeshes_the_affected_body_and_offers_the_next_one() {
        let (dir, mut s) = two_boxes("remesh");
        s.execute("mesh.hex.generate", &json!({"body":"Box.1","size":5})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body":"Box.2","size":5})).unwrap();
        let other = s.model.body_mesh("Box.2");
        let mut app = ModelApp::new(s);
        app.run("mesh.size.set", json!({"name":"Fine","size":2.5,"bodies":["Box.1","Box.2"]})).unwrap();
        assert_eq!(next(&mut app).unwrap().action(&app).0, "Remesh Box.1");
        app.remesh(None).unwrap();
        app.wait_loaded();
        assert_eq!(app.session.journal.last().unwrap().0, "mesh.hex.generate");
        assert_eq!(app.session.model.body_mesh("Box.2"), other);
        assert_eq!(next(&mut app).unwrap().action(&app).0, "Remesh Box.2");
        app.remesh(Some("Box.2")).unwrap();
        app.wait_loaded();
        assert!(app.session.outdated_meshes().is_empty());
        let _ = std::fs::remove_dir_all(dir);
    }

    /// Next follows what happened: Remesh after a size change with a mesh present, which runs the
    /// last mesher again; nothing after a query or a failure; Merge Nodes after duplicates are found.
    #[test]
    fn next_follows_what_happened() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        app.run("mesh.size.set", json!({"name": "Fine", "size": 2.5, "bodies": ["Beam"]})).unwrap();
        assert_eq!(next(&mut app), Some(Next::Remesh));
        let before = app.session.model.elements().len();
        app.remesh(None).unwrap();
        app.wait_loaded();
        assert!(app.session.mesh_outdated().is_none() && app.session.model.elements().len() > before, "the remesh honours the finer size");
        assert_ne!(next(&mut app), Some(Next::Remesh));
        app.run("mesh.quality", json!({})).unwrap();
        assert_eq!(next(&mut app), None, "no Next after a query");
        assert!(app.run("mesh.node.add", json!({"label": 0, "xyz": [0, 0, 0]})).is_err());
        assert_eq!(next(&mut app), None, "no Next after a failure");
        let found = json!({"counts": {"coincident": 2, "cracks": 0, "duplicate_elements": 0, "free_edges": 0}});
        let revision = app.session.revision();
        assert_eq!(Follow::after(MERGE_CHECK, &found, false, revision), Follow::MergeNodes);
        let clean = json!({"counts": {"coincident": 0, "cracks": 0, "duplicate_elements": 0, "free_edges": 0}});
        assert_eq!(Follow::after(MERGE_CHECK, &clean, false, revision), Follow::Nothing);
        let mut cracked = json!({"counts": {"coincident": 20, "cracks": 36}, "cracks": [{"element":7,"face":2},{"element":9,"face":1}]});
        assert_eq!(Follow::after(MERGE_CHECK, &cracked, false, revision), Follow::Cracks { revision, elements: Arc::default() });
        cracked["counts"]["cracks"] = json!(2);
        assert_eq!(Follow::after(MERGE_CHECK, &cracked, false, revision), Follow::Cracks { revision, elements: Arc::from([7, 9]) });
        assert_eq!(Follow::after(MIDSURFACE, &json!({}), true, revision), Follow::Tool(QUAD_SURFACE));
        assert!(fieldcraft_engine::catalogue::find(QUAD_SURFACE).is_some_and(|c| c.command() == Some("mesh.shell")));
        // A datum plane is made to partition by; an axis or a point to make other datums.
        app.run("geometry.datum", json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 15}})).unwrap();
        assert_eq!(next(&mut app), Some(Next::Start { command: "geometry.partition", label: "Partition" }));
        app.run("geometry.datum.point", json!({"name": "P", "by": {"type": "coordinates", "point": [0, 0, 0]}})).unwrap();
        assert_eq!(next(&mut app), None);
        for (made, tool) in MADE_FOR {
            assert!(fieldcraft_engine::catalogue::find(tool).is_some(), "{made} → {tool}");
        }
    }

    /// The header holds the panel's name and its tabs; the foot is the ask field with the search's shortcut.
    #[test]
    fn the_header_holds_the_tabs_and_the_foot_asks() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let header = texts(&frame(&ctx, 320.0, vec![], |ui| header_title(&mut app, ui)));
        for want in ["Study", "Activity", "Checks", "History"] {
            assert!(header.iter().any(|t| t == want), "{want} in {header:?}");
        }
        let body_texts = texts(&frame(&ctx, 320.0, vec![], |ui| {
            body(&mut app, ui);
        }));
        assert!(!body_texts.iter().any(|t| t == "Checks"), "no tabs in the body: {body_texts:?}");
        assert!(body_texts.iter().any(|t| t == ASK) && body_texts.contains(&crate::appbar::shortcut("K")), "{body_texts:?}");
        let ask = app.layout.get("study:ask").copied().expect("the ask field is placed");
        frame(&ctx, 320.0, click(ask.center()), |ui| {
            body(&mut app, ui);
        });
        assert!(app.search_opening, "a click opens the command search");
    }

    /// In History, a click on an earlier command rolls the journal to just after it, as a dock chip click does.
    #[test]
    fn history_tab_rolls() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("mesh.node.add", json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        app.run("model.reference_point.create", json!({"name": "RP1", "xyz": [0, 0, 1]})).unwrap();
        app.ui.study_tab = Tab::History;
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        for _ in 0..2 {
            frame(&ctx, 320.0, vec![], |ui| {
                body(&mut app, ui);
            });
        }
        let (done, depth) = (app.session.journal.len(), app.session.undo_depth());
        assert_eq!(done, 2);
        let first = solidcraft_ui_registry::handle_at("row:study:history:0").expect("the first command's row");
        frame(&ctx, 320.0, click(first), |ui| {
            body(&mut app, ui);
        });
        assert_eq!(app.session.journal.len(), 1, "the click rolls to just after the first command");
        assert_ne!(app.session.undo_depth(), depth);
    }
}
