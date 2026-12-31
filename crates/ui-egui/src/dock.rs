//! The dock: one card along the window's bottom, or under the top cards (Settings › General ›
//! History position), in lanes. The Stages lane always shows: the study's stages as chips (a click
//! starts the stage's command), the next one, and how many are done. The History lane
//! ([`crate::timeline::lane`]) shows the journal only while open (`UiState::history_open`);
//! folded, History is a pill on the Stages lane naming the last command done.

use egui::{Align2, FontId, Rect, Sense, Vec2, pos2, vec2};
use fieldcraft_engine::progress::{Stage, StageState, Status};
use solidcraft_ui_kit::{self as kit, BackingTooltipExt as _};

use crate::ModelApp;
use crate::components::STAGE_CHIP;
use crate::shell::HistoryDock;
use crate::theme::Tokens;

/// One lane's height (the design's dock rows).
pub const LANE: f32 = 42.0;
/// A square control's side on the dock: the History controls and the fold chevron (the design's
/// 22 pt transport buttons).
pub const CONTROL: f32 = 22.0;
/// The stages the dock leaves out: the optional seeds, and the sets made along the way.
const HIDDEN: [Stage; 2] = [Stage::Prepare, Stage::Sets];
/// The icon of a stage whose command has no catalogue entry.
const FALLBACK_ICON: &str = "ui.views";
/// Where the Stages lane publishes its pill.
pub const PILL: &str = "dock:history_pill";
/// Where the dock's grip is published (it drags the card between the docks).
pub(crate) const GRIP: &str = "timeline:grip";

/// The grip column the card starts with: the kit's grip between a panel title's insets.
pub fn grip_width() -> f32 {
    let k = solidcraft_theme::Tokens::get();
    2.0 * k.space_12 + k.space_10
}

/// The dock's height: one lane folded, two open.
pub fn height(open: bool) -> f32 {
    if open { 2.0 * LANE } else { LANE }
}

/// The stages the dock shows, in order.
fn shown(stages: &[StageState]) -> impl Iterator<Item = &StageState> {
    stages.iter().filter(|s| !HIDDEN.contains(&s.stage))
}

/// A stage's name on the dock: boundary conditions read "Supports", as the design names them.
fn name(s: &StageState) -> &'static str {
    if s.stage == Stage::BoundaryConditions { "Supports" } else { s.label }
}

fn stage_tip(s: &StageState, session: &fieldcraft_engine::Session) -> String {
    let action = match s.block_steps.as_slice() {
        [] => s.place.clone(),
        [index] => session.journal.get(*index).and_then(|(_, p)| p["body"].as_str()).map_or_else(|| s.place.clone(), |body| format!("Edit {body}")),
        _ => "Choose a block to edit".into(),
    };
    let mut tip = format!("{} · {action}", name(s));
    if s.stage == Stage::Mesh
        && let Some(detail) = &s.detail
    {
        tip.push('\n');
        tip.push_str(detail);
    }
    tip
}

/// A lane's heading at `x` on the line `y` (12 pt semibold); returns its right edge.
pub(crate) fn heading(p: &egui::Painter, x: f32, y: f32, text: &str, t: &Tokens) -> f32 {
    let k = solidcraft_theme::Tokens::get();
    p.text(pos2(x, y), Align2::LEFT_CENTER, text, kit::type_face::semibold(k.font_body), t.text).right()
}

/// A square chevron button `at`, pointing up (`up`) or down; its response.
pub(crate) fn chevron(ui: &egui::Ui, at: Rect, id: &str, up: bool, tip: &str) -> egui::Response {
    let t = Tokens::get(ui.visuals().dark_mode);
    let k = solidcraft_theme::Tokens::get();
    let response = ui.interact(at, ui.scope_id().with(id), Sense::click());
    solidcraft_ui_registry::publish_handle(id, at.center());
    if response.hovered() {
        ui.painter().rect_filled(at, k.radius_sm, t.hover);
    }
    paint_chevron(ui.painter(), at, up, t.text_dim);
    response.on_hover_cursor(egui::CursorIcon::PointingHand).backing_on_hover_text(tip)
}

fn paint_chevron(p: &egui::Painter, at: Rect, up: bool, ink: egui::Color32) {
    let k = solidcraft_theme::Tokens::get();
    let icon = Rect::from_center_size(at.center(), Vec2::splat(k.font_small));
    if up { kit::icons::paint_ink_flipped(p, icon, "chevron", ink) } else { kit::icons::paint_ink(p, icon, "chevron", ink) }
}

/// The dock's lanes in `rect`, the `card` less its grip: the Stages lane on top and, open, the
/// History lane under a rule across the card. The pill and the History lane's chevron flip
/// `UiState::history_open`; the card takes its new height at the next frame.
pub(crate) fn contents(app: &mut ModelApp, ui: &mut egui::Ui, card: Rect, rect: Rect, floating: bool) {
    let open = app.ui.history_open;
    let stages = Rect::from_min_size(rect.min, vec2(rect.width(), LANE.min(rect.height())));
    app.place("dock:stages", stages);
    if stages_lane(app, ui, stages, !open) {
        app.ui.history_open = true;
    }
    let history = Rect::from_min_max(pos2(rect.left(), stages.bottom()), rect.right_bottom());
    if !open || history.height() <= 0.0 {
        return;
    }
    let k = solidcraft_theme::Tokens::get();
    k.secondary_hline(ui.painter(), card.x_range(), stages.bottom(), k.dialog_rule);
    app.place("dock:history", history);
    if crate::timeline::lane(app, ui, history, floating) {
        app.ui.history_open = false;
    }
}

/// The Stages lane in `lane`: its heading, a chip per shown stage, the next stage, and at the right
/// the count done and, with History folded (`pill`), the History pill. A chip's click starts its
/// stage's command; returns whether the pill was clicked.
fn stages_lane(app: &mut ModelApp, ui: &mut egui::Ui, lane: Rect, pill: bool) -> bool {
    let t = Tokens::get(app.ui.dark);
    let k = solidcraft_theme::Tokens::get();
    let all = app.setup_stages();
    let y = lane.center().y;
    let p = ui.painter_at(lane);
    // The right end first, so the left group gives way to it in a narrow window.
    let mut right = lane.right() - k.space_12;
    let mut opened = false;
    if pill {
        let r = history_pill(app, ui, right, y);
        app.place(PILL, r.rect);
        opened = r.clicked();
        right = r.rect.left() - k.space_10;
    }
    let done = shown(&all).filter(|s| s.status == Status::Done).count();
    let count = format!("{done} of {} stages", shown(&all).count());
    right = p.text(pos2(right, y), Align2::RIGHT_CENTER, count, FontId::proportional(k.font_small), t.text_dim).left() - k.space_10;
    let mut left = ui.new_child(
        egui::UiBuilder::new().id_salt("fc_dock_stages").max_rect(Rect::from_x_y_ranges(lane.left()..=right.max(lane.left()), lane.y_range())),
    );
    let lp = left.painter().clone();
    let mut x = heading(&lp, lane.left(), y, "Stages", &t) + k.space_10;
    let mut start = None;
    for s in shown(&all) {
        let at = Rect::from_min_size(pos2(x, y - STAGE_CHIP / 2.0), Vec2::splat(STAGE_CHIP));
        let icon = fieldcraft_engine::catalogue::entry_of(s.command).map_or(FALLBACK_ICON, |c| c.id);
        let tip = stage_tip(s, &app.session);
        let mut chip = left.new_child(egui::UiBuilder::new().id_salt(("fc_dock_stage", s.label)).max_rect(at));
        let r = crate::components::stage_chip(&mut chip, icon, s.status, &tip);
        solidcraft_ui_registry::publish_handle(&format!("dock:stage:{}", s.label), r.rect.center());
        x = at.right() + k.space_6;
        if let [index] = s.block_steps.as_slice() {
            if r.clicked() {
                app.open_journal_step_edit(*index);
            }
        } else if !s.block_steps.is_empty() {
            if !r.clicked() && !kit::Menu::response_is_open(&r) {
                continue;
            }
            let items: Vec<_> = s
                .block_steps
                .iter()
                .filter_map(|&index| {
                    let (_, params) = app.session.journal.get(index)?;
                    let body = params["body"].as_str()?;
                    Some(kit::Item::action(&index.to_string(), &format!("Edit {body} · Step {}", index + 1), ""))
                })
                .collect();
            if let Some(index) = kit::Menu::button_items(&r, &items).and_then(|item| item.id.parse().ok()) {
                app.open_journal_step_edit(index);
            }
        } else if r.clicked() {
            start = Some(s.command);
        }
    }
    let next = shown(&all).find(|s| s.status == Status::Next).map_or_else(|| "All stages done".to_string(), |s| format!("Next: {}", name(s)));
    lp.text(pos2(x - k.space_6 + k.space_10, y), Align2::LEFT_CENTER, next, kit::type_face::semibold(k.font_body), t.accent_ink);
    if let Some(command) = start
        && let Err(e) = app.start(command)
    {
        app.set_status(e, true);
    }
    opened
}

/// The folded History pill ending at `right` on the line `y`: "History", the last command done and
/// how many are undone, and an up chevron; a click opens the History lane.
fn history_pill(app: &ModelApp, ui: &egui::Ui, right: f32, y: f32) -> egui::Response {
    let t = Tokens::get(app.ui.dark);
    let k = solidcraft_theme::Tokens::get();
    let undone = app.session.undo_depth().1;
    let last = app.session.journal.last().map_or("none", |(command, _)| crate::command_label(command));
    let p = ui.painter();
    let head = p.layout_no_wrap("History".into(), kit::type_face::semibold(k.font_small), t.text);
    let tail = p.layout_no_wrap(format!("last: {last} · {undone} undone"), FontId::proportional(k.font_small), t.text_dim);
    let chevron = k.font_small;
    let inner = vec2(head.size().x + k.space_6 + tail.size().x + k.space_6 + chevron, head.size().y.max(tail.size().y));
    let size = inner + 2.0 * vec2(k.space_8, k.space_3);
    let rect = Rect::from_min_size(pos2(right - size.x, y - size.y / 2.0), size);
    let response = ui.interact(rect, ui.scope_id().with(PILL), Sense::click());
    solidcraft_ui_registry::publish_handle(PILL, rect.center());
    let fill = if response.hovered() { t.hover } else { t.field };
    p.rect(rect, k.radius_md, fill, egui::Stroke::new(1.0, t.border), egui::StrokeKind::Inside);
    let mut x = rect.left() + k.space_8;
    p.galley(pos2(x, y - head.size().y / 2.0), head.clone(), t.text);
    x += head.size().x + k.space_6;
    p.galley(pos2(x, y - tail.size().y / 2.0), tail.clone(), t.text_dim);
    x += tail.size().x + k.space_6;
    paint_chevron(p, Rect::from_min_size(pos2(x, y - chevron / 2.0), Vec2::splat(chevron)), true, t.text_dim);
    response.on_hover_cursor(egui::CursorIcon::PointingHand).backing_on_hover_text("Show History")
}

/// Where the dock sits at the bottom of `available` (the viewport below the application bar): the
/// kit's shared bottom strip, a shell gap from the edges.
pub(crate) fn bottom_rect(available: Rect, open: bool) -> Rect {
    kit::Container::floating_card(kit::Surface::Panel).bottom_strip_rect(available, height(open))
}

/// Where the top-docked dock sits when `history_dock == HistoryDock::Top`.
pub(crate) fn top_rect(available: Rect, cards: &[Rect], open: bool) -> Option<Rect> {
    let bottom = bottom_rect(available, open);
    if !bottom.is_finite() || bottom.width() < 1.0 || bottom.height() < height(open) - 1.0 {
        return None;
    }
    Some(top_dock(bottom, cards, available))
}

/// The top dock: the card at the `bottom` dock moved up to a shell gap under the top `cards` (the
/// top of `available` without any), never below the bottom dock in a short window.
fn top_dock(bottom: Rect, cards: &[Rect], available: Rect) -> Rect {
    let under_cards = cards.iter().fold(available.top(), |top, card| top.max(card.bottom())) + kit::SHELL_GAP;
    Rect::from_min_size(pos2(bottom.left(), under_cards.min(bottom.top())), bottom.size())
}

/// The top-docked dock, used when `history_dock == HistoryDock::Top` while History is in the
/// bottom zone: its own card with the grip, then the lanes.
pub(crate) fn top_contents(app: &mut ModelApp, ui: &mut egui::Ui, available: Rect, cards: &[Rect]) {
    let t = Tokens::get(app.ui.dark);
    let open = app.ui.history_open;
    let bottom = bottom_rect(available, open);
    let Some(top) = top_rect(available, cards, open) else {
        return;
    };
    app.shell.record_top_dock(top);
    app.place("timeline", top);
    app.place("dock", top);
    let container = kit::Container::new(ui.ctx(), kit::Surface::Panel);
    let frame = container.frame(ui.ctx(), t.timeline, kit::frame::Side::Left);
    let dock = container
        .area(egui::Id::unique("fc_dock_top_card"))
        .fixed_pos(top.min)
        .show(ui.ctx(), |ui| {
            let (card, _) = ui.allocate_exact_size(top.size(), Sense::hover());
            kit::Container::paint_panel_frame(ui.painter(), frame, card);
            let mut child = ui.new_child(egui::UiBuilder::new().id_salt("fc_dock_top").max_rect(card));
            child.set_clip_rect(card);
            let handle = Rect::from_min_size(card.min, vec2(grip_width(), card.height()));
            let mut grip_ui =
                child.new_child(egui::UiBuilder::new().max_rect(handle).layout(egui::Layout::centered_and_justified(egui::Direction::LeftToRight)));
            kit::panel_grip(&mut grip_ui);
            let grip = child.interact(handle, child.scope_id().with(GRIP), Sense::drag());
            solidcraft_ui_registry::publish_handle(GRIP, handle.center());
            let lanes = Rect::from_min_max(pos2(handle.right(), card.top()), card.right_bottom());
            contents(app, &mut child, card, lanes, true);
            follow_grip(ui, &grip, top, top, bottom)
        })
        .inner;
    if let Some(dock) = dock
        && dock != app.ui.history_dock
    {
        app.set_history_dock(dock);
    }
}

/// The grip's drag between the docks `top` and `bottom` of the card drawn `at` one of them: while
/// dragged, the card's graphics follow the pointer up and down between the docks (egui's
/// drag-and-drop preview, `transform_layer_shapes`: nothing is remembered); released, the dock
/// nearer the pointer is returned. Called once the card is drawn.
fn follow_grip(ui: &egui::Ui, grip: &egui::Response, at: Rect, top: Rect, bottom: Rect) -> Option<HistoryDock> {
    if !(grip.dragged() || grip.drag_stopped()) {
        if grip.hovered() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::Grab);
        }
        return None;
    }
    ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
    // The grip sits on the card's middle line, so the pointer's height is the card's middle.
    let y = ui.input(|i| i.pointer.latest_pos()).map_or(at.center().y, |p| p.y);
    if grip.drag_stopped() {
        let nearer_top = (y - top.center().y).abs() < (y - bottom.center().y).abs();
        return Some(if nearer_top { HistoryDock::Top } else { HistoryDock::Bottom });
    }
    let dy = kit::within(y - at.center().y, top.top() - at.top(), bottom.top() - at.top());
    ui.ctx().transform_layer_shapes(ui.layer_id(), egui::emath::TSTransform::from_translation(vec2(0.0, dy)));
    None
}

#[cfg(test)]
mod tests {
    use egui::{Pos2, Rect, vec2};
    use fieldcraft_engine::Session;
    use fieldcraft_engine::progress::{Stage, Status};
    use serde_json::json;

    use crate::ModelApp;

    const SIZE: egui::Vec2 = vec2(1400.0, 900.0);

    /// One frame of the app; every text drawn inside `within`.
    fn frame(ctx: &egui::Context, app: &mut ModelApp, events: Vec<egui::Event>) -> Vec<(String, Rect)> {
        let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, SIZE)), events, ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
        out.textures_delta.clear();
        fn walk(shape: &egui::Shape, out: &mut Vec<(String, Rect)>) {
            match shape {
                egui::Shape::Text(t) => out.push((t.galley.text().to_string(), shape.visual_bounding_rect())),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let mut texts = Vec::new();
        out.shapes.iter().for_each(|c| walk(&c.shape, &mut texts));
        texts
    }

    fn settle(ctx: &egui::Context, app: &mut ModelApp) -> Vec<(String, Rect)> {
        frame(ctx, app, Vec::new());
        frame(ctx, app, Vec::new());
        frame(ctx, app, Vec::new())
    }

    fn click(ctx: &egui::Context, app: &mut ModelApp, at: Pos2) {
        let press = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        frame(ctx, app, vec![egui::Event::PointerMoved(at)]);
        frame(ctx, app, vec![press(true)]);
        frame(ctx, app, vec![press(false)]);
        settle(ctx, app);
    }

    fn region(app: &ModelApp, key: &str) -> Rect {
        app.layout.get(key).copied().unwrap_or_else(|| panic!("`{key}` is drawn"))
    }

    /// A fresh app draws the dock one lane high with History folded into a pill; the pill opens
    /// History as a second lane and its chevron folds it again.
    #[test]
    fn the_dock_folds_history_into_a_pill() {
        let mut app = ModelApp::new(Session::default());
        app.run("mesh.node.add", json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        let ctx = egui::Context::default();
        settle(&ctx, &mut app);
        let dock = region(&app, "dock");
        assert!((dock.height() - 42.0).abs() < 0.5, "folded, the dock is one lane: {dock:?}");
        let stages = region(&app, "dock:stages");
        let pill = region(&app, "dock:history_pill");
        assert!(dock.contains_rect(stages) && stages.contains_rect(pill), "{dock:?} {stages:?} {pill:?}");
        assert!(solidcraft_ui_registry::rect_of("timeline:marker").is_none(), "no History strip while folded");
        click(&ctx, &mut app, pill.center());
        let open = region(&app, "dock");
        assert!((open.height() - 84.0).abs() < 0.5, "open, the dock is two lanes: {open:?}");
        assert!((open.bottom() - dock.bottom()).abs() < 0.5, "it grows upwards: {open:?} {dock:?}");
        assert_eq!(open.x_range(), dock.x_range(), "it keeps the row's width");
        assert!(solidcraft_ui_registry::rect_of("timeline:marker").is_some(), "the strip is drawn");
        assert!(!app.layout.contains_key("dock:history_pill"), "the pill gives way to the lane");
        let fold = solidcraft_ui_registry::handle_at("dock:history_fold").expect("the History lane's chevron");
        click(&ctx, &mut app, fold);
        assert!((region(&app, "dock").height() - 42.0).abs() < 0.5);
        assert!(solidcraft_ui_registry::rect_of("timeline:marker").is_none());
    }

    /// On the cantilever sample the Stages lane shows the design's nine stages, counts the done
    /// ones, and a click on the first one not done starts its command: its form opens, or a
    /// command with nothing to fill in runs and the stage is done.
    #[test]
    fn the_stages_lane_shows_the_designs_nine() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let ctx = egui::Context::default();
        let texts = settle(&ctx, &mut app);
        let chips = solidcraft_ui_registry::handles("dock:stage:");
        assert_eq!(chips.len(), 9, "{chips:?}");
        let stages = app.setup_stages();
        let shown: Vec<_> = stages.iter().filter(|s| !matches!(s.stage, Stage::Prepare | Stage::Sets)).collect();
        let done = shown.iter().filter(|s| s.status == Status::Done).count();
        let count = format!("{done} of 9 stages");
        let lane = region(&app, "dock:stages");
        assert!(texts.iter().any(|(t, r)| *t == count && lane.intersects(*r)), "`{count}` in the lane: {texts:?}");
        let first = shown.iter().find(|s| s.status != Status::Done).expect("a stage not done");
        let at = chips.iter().find(|(name, _)| name.ends_with(first.label)).map(|(_, at)| *at).expect("its chip");
        assert!(app.dialog.is_none());
        click(&ctx, &mut app, at);
        if app.loading.is_some() {
            app.wait_loaded();
        }
        let opened = app.dialog.as_ref().is_some_and(|d| d.command == first.command);
        let ran = app.setup_stages().iter().any(|s| s.stage == first.stage && s.status == Status::Done);
        assert!(opened || ran, "a click starts {}: {:?}", first.command, app.status.as_ref().map(|s| s.text.clone()));
    }

    #[test]
    fn mesh_stage_tip_shows_the_block_action_and_why_the_mesh_is_outdated() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        let corners = [[200, 0, 0], [204, 0, 0], [204, 2, 0], [200, 2, 0]];
        app.run("mesh.block", json!({"body": "Plate", "kind": "quad4", "corners": corners, "divisions": [4, 2]})).unwrap();
        app.run("mesh.size.global", json!({"size": 4})).unwrap();
        let stages = app.setup_stages();
        let mesh = stages.iter().find(|s| s.stage == Stage::Mesh).unwrap();
        assert_eq!(mesh.status, Status::Outdated);
        let tip = super::stage_tip(mesh, &app.session);
        assert!(tip.starts_with("Mesh · Edit Plate\n"), "{tip}");
        assert!(tip.ends_with(&app.session.mesh_outdated().unwrap()), "{tip}");
    }

    #[test]
    fn mesh_stage_edits_the_existing_plate() {
        let mut app = ModelApp::new(Session::default());
        let corners = [[0., 0., 0.], [4., 0., 0.], [4., 2., 0.], [0., 2., 0.]];
        let plate = json!({"body": "Plate", "kind": "quad4", "corners": corners, "divisions": [4, 2]});
        app.run("mesh.block", plate.clone()).unwrap();
        let ctx = egui::Context::default();
        settle(&ctx, &mut app);
        let at = solidcraft_ui_registry::handle_at("dock:stage:Mesh").unwrap();
        click(&ctx, &mut app, at);
        let dialog = app.dialog.as_ref().unwrap_or_else(|| panic!("Mesh click: {:?}", app.status.as_ref().map(|s| &s.text)));
        assert_eq!(dialog.command, "mesh.block");
        assert_eq!(dialog.edit_index, Some(0));
        let shown: serde_json::Value = serde_json::from_str(&dialog.text).unwrap();
        for key in ["corners", "kind", "divisions"] {
            assert_eq!(shown[key], plate[key]);
        }
        let mut edited = shown;
        edited["divisions"] = json!([6, 2]);
        app.dialog.as_mut().unwrap().text = edited.to_string();
        app.run_dialog().unwrap();
        if app.loading.is_some() {
            app.wait_loaded();
        }
        assert_eq!(app.session.journal.len(), 1);
        assert_eq!(app.session.model.elements().len(), 12);
    }

    #[test]
    fn mesh_stage_lets_the_user_choose_a_block() {
        let mut app = ModelApp::new(Session::default());
        for (body, x) in [("Left", 0), ("Right", 1)] {
            let corners = [[x, 0, 0], [x + 1, 0, 0], [x + 1, 1, 0], [x, 1, 0]];
            app.run("mesh.block", json!({"body": body, "kind": "quad4", "corners": corners, "divisions": [1, 1]})).unwrap();
        }
        let ctx = egui::Context::default();
        settle(&ctx, &mut app);
        click(&ctx, &mut app, solidcraft_ui_registry::handle_at("dock:stage:Mesh").unwrap());
        let texts = settle(&ctx, &mut app);
        let (_, row) = texts.iter().find(|(text, _)| text.contains("Edit Left")).expect("block choice");
        click(&ctx, &mut app, row.center());
        assert_eq!(app.dialog.as_ref().unwrap().edit_index, Some(0));
    }

    /// The History lane's chips are icons only: no chip draws its command's name, and a run still
    /// draws its count.
    #[test]
    fn history_chips_are_icons_only() {
        let mut app = ModelApp::new(Session::default());
        for l in 1..=3 {
            app.run("mesh.node.add", json!({"label": l, "xyz": [l, 0, 0]})).unwrap();
        }
        let mut ui = serde_json::to_value(&app.ui).unwrap();
        ui["history_open"] = json!(true);
        app.ui = serde_json::from_value(ui).unwrap();
        let ctx = egui::Context::default();
        let texts = settle(&ctx, &mut app);
        let run = solidcraft_ui_registry::handle_at("timeline:run:0").expect("the run's chip");
        let chip = Rect::from_center_size(run, vec2(80.0, 26.0));
        let label = crate::command_label("mesh.node.add");
        assert!(!texts.iter().any(|(t, r)| t.contains(label) && region(&app, "timeline").intersects(*r)), "no `{label}` drawn: {texts:?}");
        assert!(texts.iter().any(|(t, r)| t == "3" && chip.intersects(*r)), "the run draws its count: {texts:?}");
    }
}
