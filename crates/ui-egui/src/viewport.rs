//! The 3D viewport: the model drawn on the GPU (or on the CPU without one), camera navigation,
//! the navigation bar (bottom centre) and the orientation gizmo (top right), as in SolidCraft.
//!
//! Navigation ([`crate::navigation`] presets, chosen in the display menu): by default a left click
//! picks and a left drag draws a selection box (or orbits, pans or zooms: the navigation bar's
//! modes), middle drag orbits, right or Shift + middle drag pans, Ctrl + left drag from empty
//! space orbits. An orbit turns about the model point
//! under the press (marked while orbiting), or the centre of what is drawn from empty space. The
//! wheel or a pinch zooms toward the model point under the cursor; a double click or F frames
//! the model. The gizmo's axis tips turn the view to look along them. The bar and the gizmo
//! follow SolidCraft's `viewport.rs` (MIT OR Apache-2.0), see ATTRIBUTION.md.
//!
//! On the desktop a 3D mouse (SpaceMouse) moves the model as if held in the hand, while the window
//! has focus ([`crate::spacemouse`]): push to pan, pull or push to zoom, twist and tilt to turn
//! it about the selection, the model point at the view centre or the centre of what is drawn.
//!
//! Selection ([`crate::selection`]): what a click would pick is highlighted under the pointer; a
//! click selects it (Shift adds, Cmd/Ctrl adds or removes, a click on nothing clears), Escape
//! clears. The selection bar (top centre) chooses what is picked and turns on box selection,
//! where a left drag selects the visible nodes, element faces or elements inside the box. A
//! right click offers a set made from the selection, and on a datum or a partition's cut face
//! that item's menu ([`crate::menu`]), as its browser row does.

use egui::{Color32, Pos2, Rect, Sense, Stroke, Vec2, pos2, vec2};
use fieldcraft_render::{StandardView, Vec3};

use crate::browser::Def;
use crate::gpu::{Frame, GpuScene, ViewportCallback};
use crate::menu::{self, Target};
use crate::navigation::{self, NavButton};
use crate::orbit;
use crate::selection::area;
use crate::selection::tools::By;
use crate::selection::{Filter, Mode};
use crate::theme::Tokens;
use crate::{Drag, ModelApp, NavMode};
use solidcraft_ui_kit as kit;

/// Wheel zoom per point scrolled.
const ZOOM_PER_POINT: f64 = 0.0015;
/// The smallest pinch factor a zoom divides by.
const MIN_PINCH: f64 = 1e-3; // unit-factors: a zoom ratio
/// A zoom factor this close to 1 is no zoom.
const NO_ZOOM: f64 = 1e-9; // unit-factors: a zoom ratio

pub fn show(app: &mut ModelApp, ui: &mut egui::Ui) {
    let rect = ui.available_rect_before_wrap();
    // A resize that cuts off a model that was framed frames it again (a model already partly out
    // of view, zoomed in on purpose, is left as it is).
    let resized = app.viewport.rect.is_some_and(|old| (old.size() - rect.size()).length() > 0.5);
    let t = Tokens::get(app.ui.dark);
    // The view runs under the cards; its overlays keep to the part clear of them. A card that
    // takes or gives back room (a form docking in the left column) narrows the part as a resize
    // does, and a model that was framed is framed again if it is now cut off.
    let content = beside_card(app, rect);
    let narrowed = app.viewport.content.is_some_and(|old| (old.min - content.min).length() > 0.5 || (old.max - content.max).length() > 0.5);
    // Asked of the last frame's view, whose overlays these still are, before it takes the new size.
    let was_framed = (resized || narrowed) && app.framed();
    app.viewport.rect = Some(rect);
    app.place("viewport", rect);
    app.viewport.content = Some(content);
    if was_framed {
        app.viewport.recheck = crate::framing::RECHECK_FRAMES;
    }
    // The selection bar (an area of its own) is laid out before the overlays are measured, so a
    // model framed this frame keeps clear of it from the first frame on.
    let empty = app.display().bounds.is_empty() && app.busy().is_none();
    let external = app.external_drawn().is_some();
    if !empty && !external && app.chrome_drawn() {
        match picking_line(app) {
            Some(line) => picking_bar(app, ui, rect, content, &line),
            None => selection_bar(app, ui, rect, content),
        }
    }
    // A clean capture is framed over the whole viewport: its hidden cards reserve nothing.
    app.viewport.overlays = if app.chrome_drawn() { overlays(app, ui, rect, content, &t) } else { Vec::new() };
    // The overlays settle a frame or two after a resize or another step: the model is checked
    // again until they have.
    if app.viewport.recheck > 0 {
        app.viewport.recheck -= 1;
        app.reframe = crate::framing::Reframe::merge(app.reframe, crate::framing::Reframe::IfOffscreen);
        ui.ctx().request_repaint();
    }
    // The 3D mouse moves the camera before the mouse does (and drops a framing still waiting).
    // An offscreen capture (`ui.capture`) draws the camera as it is: the live device queue is
    // left for the window's next real frame.
    #[cfg(not(target_arch = "wasm32"))]
    if !app.capturing {
        app.spacemouse_frame(ui.ctx());
    }
    // A device button may have opened the 3D mouse menu.
    #[cfg(not(target_arch = "wasm32"))]
    crate::spacemouse::menu(app, ui);
    app.apply_reframe();
    let response = ui.allocate_rect(rect, Sense::click_and_drag());
    let box_tool = !external && matches!(app.pick.tool.by, By::Box | By::Lasso);
    if !external {
        node_drag(app, ui, &response, box_tool);
    }
    // The Box or Lasso tool's drag, or Select's, draws a box or an outline; a Move Nodes drag that took the press does not.
    let boxing = box_tool || (!external && app.nav == crate::BarMode::Select && app.node_drag.is_none());
    navigate(app, ui, &response, rect, boxing);
    if boxing && app.viewport.drag.is_none() {
        area_drag(app, ui, &response);
    }
    if !external
        && !app.viewport.chorded
        && response.clicked()
        && let Some(at) = response.interact_pointer_pos()
    {
        click(app, at, rect, mode(ui.input(|i| i.modifiers)));
    }
    if !external && !app.capturing {
        hover(app, &response);
    }
    if !external {
        context_menu(app, &response);
    }
    let painter = ui.painter_at(rect);
    gradient(&painter, rect, t.viewport_top, t.viewport_bottom);
    if app.viewport.gpu.is_some() {
        paint_gpu(app, ui, &painter, rect);
    } else {
        paint_cpu(app, ui, &painter, rect);
    }
    labels(app, &painter, &t);
    if !external {
        hex_marks(app, &painter, &t);
        hover_label(app, &painter, &t);
    }
    pivot_marker(app, &painter, &t);
    if let (Some((_, b)), [first, ..]) = (app.pick.dragging, app.pick.outline.as_slice()) {
        // To the pointer, and dashed back to the start, which the release joins.
        let stroke = Stroke::new(1.0, t.pick_selected);
        painter.extend(egui::Shape::dashed_line(&[b, *first], stroke, LASSO_DASH, LASSO_DASH));
        painter.line(app.pick.outline.iter().copied().chain([b]).collect(), stroke);
    } else if let Some((a, b)) = app.pick.dragging {
        let r = Rect::from_two_pos(a, b);
        painter.rect(r, 0.0, t.pick_selected.gamma_multiply(0.12), Stroke::new(1.0, t.pick_selected), egui::StrokeKind::Inside);
    }
    crate::results_panel::show(app, ui, rect, &t);
    if !external {
        crate::path_panel::overlay(app, &painter, rect, &t);
    }
    if app.chrome_drawn() {
        axis_view(app, ui, content);
        navigation::bar(app, ui, content);
        status_toast(app, ui, content);
    }
}

/// The free part of the view the toasts stand in: `content` above the navigation bar.
fn toast_room(app: &ModelApp, content: Rect) -> Rect {
    let k = solidcraft_theme::Tokens::get();
    let nav = navigation::bar_rect(app.viewport.rect.unwrap_or(content), content);
    Rect::from_min_max(content.min, pos2(content.right(), nav.top().min(content.bottom()))).shrink(k.space_8)
}

/// The refusal's toast ([`status_toast`]); `false` when no command is refused.
fn refusal_toast(app: &mut ModelApp, ui: &egui::Ui, content: Rect) -> bool {
    let Some(u) = app.refused.clone() else { return false };
    let providers: Vec<&'static str> = u.missing.iter().map(|fieldcraft_engine::requirement::Missing(r)| r.provider()).collect();
    let labels: Vec<String> = providers.iter().map(|id| format!("{}…", crate::command_label(id))).collect();
    let actions: Vec<(&str, kit::toast::Action)> = labels
        .iter()
        .enumerate()
        .map(|(i, label)| (label.as_str(), if i == 0 { kit::toast::Action::Primary } else { kit::toast::Action::Secondary }))
        .collect();
    let extras = kit::toast::Extras { close: Some("toast:status:close"), ..Default::default() };
    let text = crate::refusal_text(&u);
    if let Some(toast) =
        kit::toast::show(ui, toast_room(app, content), kit::toast::Place::Corner, text, kit::toast::Lead::Dot(true), &actions, extras)
    {
        app.place("toast", toast.rect);
        if toast.closed {
            app.refused = None;
            app.status = None;
        } else if let Some(command) = toast.clicked.and_then(|i| providers.get(i)) {
            app.refused = None;
            app.status = None;
            let _ = app.start_button(command);
        }
    }
    true
}

/// How long an information message stays in the view (seconds), SolidCraft's six.
const STATUS_TOAST_SECONDS: f64 = 6.0;

/// The status message as the kit's view toast, above the navigation bar in the view's content, as
/// SolidCraft's (`viewport.rs` `transient_messages`). Information goes by itself after
/// [`STATUS_TOAST_SECONDS`], its countdown ring shrinking round the ×; an error stays until its ×
/// is clicked. A command's line shows here only while the Study card's Activity event does not
/// show it. A command that cannot run yet ([`ModelApp::refused`]) is this toast too, with a
/// button for the command that provides each missing piece; it stays until its × or until it can
/// run.
fn status_toast(app: &mut ModelApp, ui: &egui::Ui, content: Rect) {
    if refusal_toast(app, ui, content) {
        return;
    }
    let Some(status) = app.status.clone() else { return };
    let shown_for = app.now - status.at;
    // A clock that went back, or no clock (headless tests), shows it as new.
    let shown_for = if shown_for.is_finite() && shown_for >= 0.0 { shown_for } else { 0.0 };
    // An error or a result that needs a look stays until closed, led by the red dot.
    let stays = status.error || status.warning;
    if !stays && shown_for >= STATUS_TOAST_SECONDS {
        app.status = None;
        return;
    }
    // The Activity card in view holds this command's line: a toast would repeat it.
    if status.feed.is_some_and(|id| app.feed.card_shows(id, ui.ctx().cumulative_pass_nr())) {
        return;
    }
    let free = toast_room(app, content);
    let countdown = (!stays).then(|| (kit::toast::countdown_left(0.0, shown_for, STATUS_TOAST_SECONDS), STATUS_TOAST_SECONDS));
    let extras = kit::toast::Extras { close: Some("toast:status:close"), countdown, ..Default::default() };
    let lead = kit::toast::Lead::Dot(stays);
    if let Some(toast) = kit::toast::show(ui, free, kit::toast::Place::Corner, status.text, lead, &[], extras) {
        app.place("toast", toast.rect);
        if toast.closed {
            app.status = None;
        }
    }
    if !stays {
        // One frame when it is due to go, not a frame every half second while it shows.
        ui.ctx().request_repaint_after(std::time::Duration::from_secs_f64(STATUS_TOAST_SECONDS - shown_for + 0.01));
    }
}

/// The part of the viewport `rect` clear of the cards over it, a shell gap from each: below the
/// top cards, between the left column (the browser, or the form in its place) and the right
/// cards, and clear of History (above it at
/// the bottom dock, below it at the top), as SolidCraft's `shell::content`. The overlays (the
/// legend, the selection bar, the compass, the navigation bar and the sampled-symbols note) keep
/// to it; all of `rect` without cards.
pub(crate) fn beside_card(app: &ModelApp, rect: Rect) -> Rect {
    let gap = kit::SHELL_GAP;
    let mut content = rect;
    for card in app.shell.cards.iter().filter(|c| c.intersects(rect)) {
        content.min.y = kit::within(card.bottom() + gap, content.top(), content.bottom());
    }
    if let Some(top) = app.shell.top_dock_bottom {
        content.min.y = kit::within(top + gap, content.top(), content.bottom());
    }
    if let Some(bottom) = app.shell.bottom_dock_top {
        content.max.y = kit::within(bottom - gap, content.top(), content.bottom());
    }
    if let Some(left) = app.shell.left_column_right {
        content.min.x = kit::within(left + gap, content.left(), content.right());
    }
    if let Some(right) = app.shell.right_dock_left {
        content.max.x = kit::within(right - gap, content.left(), content.right());
    }
    content
}

/// Where this frame's overlays go over the viewport `rect`, in its `content` ([`beside_card`]):
/// the results legend, the selection bar (where it was drawn last), the orientation gizmo, the
/// navigation bar and the cards.
fn overlays(app: &mut ModelApp, ui: &egui::Ui, rect: Rect, content: Rect, t: &Tokens) -> Vec<Rect> {
    let mut out: Vec<Rect> =
        [compass_rect(app, content), navigation::bar_rect(rect, content)].into_iter().filter(|r| content.contains_rect(*r)).collect();
    out.extend(app.shell.covered());
    if let Some(plot) = app.plot() {
        let avoid = legend_avoid(app, ui.ctx(), content);
        let legend = crate::results_panel::legend_rect(&plot, &ui.painter_at(rect), rect, content, &avoid, app.ui.legend_anchor, t);
        app.place("legend", legend);
        out.push(legend);
    }
    if let Some(legend) = crate::monitor::legend_rect(app, &ui.painter_at(rect), content) {
        app.place("legend", legend);
        out.push(legend);
    }
    out.extend(selection_bar_rect(ui.ctx()));
    out
}

/// A click at `at` in the viewport `rect` with the modifier keys' `mode`.
fn click(app: &mut ModelApp, at: Pos2, rect: Rect, mode: Mode) {
    // With Relax Nodes open a plain click on the mesh places its sphere (#398); Shift or Ctrl
    // picks faces to relax (#471), and so does every click once the form lists faces.
    let plain = mode == Mode::Replace;
    let placed =
        app.path_pick_at(at) || app.relaxing() && plain && !app.relax_by_faces() && app.surface_point(at).is_some_and(|p| app.relax_place(p));
    if placed {
        return;
    }
    // On a results plot a plain click probes and keeps the selection; Shift or Ctrl selects.
    if plain && app.plot().is_some() {
        probe_at(app, at, rect);
    } else {
        let _ = app.select_at(at, mode);
    }
}

/// A click on a results plot probes the node nearest to the face under the pointer; a click on
/// empty space closes the probe and deselects what is selected in the browser.
fn probe_at(app: &mut ModelApp, at: Pos2, rect: Rect) {
    let Some(plot) = app.plot() else { return };
    let (origin, dir) = app.cam.ray(f64::from(at.x - rect.left()), f64::from(at.y - rect.top()), f64::from(rect.width()), f64::from(rect.height()));
    if let Some((node, _)) = plot.display.pick(origin, dir) {
        // A failure (a stale result) shows in the status bar.
        let _ = app.probe_node(node);
    } else {
        app.close_probe();
        app.clear_browser_selection();
    }
}

/// How a click with these modifier keys changes the selection: Cmd/Ctrl adds or removes, Shift
/// adds, a plain click replaces.
fn mode(m: egui::Modifiers) -> Mode {
    if m.command || m.ctrl {
        Mode::Toggle
    } else if m.shift {
        Mode::Add
    } else {
        Mode::Replace
    }
}

/// How far a drag goes before it encloses anything (points).
const SMALLEST_DRAG: f32 = 3.0;

/// The least distance between two points of a lasso's outline (points).
const LASSO_STEP: f32 = 2.0;

/// The dashes and gaps of the line that closes a lasso while it is drawn (points).
const LASSO_DASH: f32 = 4.0;

/// Box and lasso selection: a left drag draws the box, or the outline with the Lasso tool; on
/// release, what is visible inside it is selected (with the release's modifier keys).
fn area_drag(app: &mut ModelApp, ui: &egui::Ui, response: &egui::Response) {
    let pointer = response.interact_pointer_pos();
    let lasso = app.pick.tool.by == By::Lasso;
    // Every move since the last frame, not only where the pointer is now: a quick stroke is round.
    if app.pick.dragging.is_some() && !app.pick.outline.is_empty() {
        ui.input(|i| area::follow(&mut app.pick.outline, &i.events, LASSO_STEP));
    }
    if response.drag_started_by(egui::PointerButton::Primary) {
        app.pick.dragging = pointer.map(|p| (p, p));
        app.pick.outline.clear();
        if lasso {
            // A drag is one only once the pointer has gone some way: the outline starts at the press.
            app.pick.outline = ui.input(|i| area::begin(&i.events, i.pointer.press_origin().or(pointer), LASSO_STEP));
        }
    } else if let (Some((a, _)), Some(p)) = (app.pick.dragging, pointer)
        && response.dragged_by(egui::PointerButton::Primary)
    {
        app.pick.dragging = Some((a, p));
    }
    if response.drag_stopped_by(egui::PointerButton::Primary)
        && let Some((a, b)) = app.pick.dragging.take()
    {
        let mode = mode(ui.input(|i| i.modifiers));
        let outline = std::mem::take(&mut app.pick.outline);
        if outline.is_empty() {
            if a.distance(b) > SMALLEST_DRAG {
                app.select_box(a, b, mode);
            }
        } else if outline.first().is_some_and(|start| outline.iter().any(|p| p.distance(*start) > SMALLEST_DRAG)) {
            // A lasso ends near where it began: its size is how far it went.
            app.select_lasso(&outline, mode);
        }
    }
}

/// The Move Nodes tool: with its form open, a plain left drag that starts on the mesh moves the
/// node under the press in the screen plane ([`crate::node_move`]); release runs the move.
fn node_drag(app: &mut ModelApp, ui: &egui::Ui, response: &egui::Response, boxing: bool) {
    if response.drag_started_by(egui::PointerButton::Primary)
        && app.moving_nodes()
        && !boxing
        // With the middle button held it is a chord (CATIA's orbit), not a plain drag.
        && !ui.input(|i| i.pointer.button_down(egui::PointerButton::Middle))
        && mode(ui.input(|i| i.modifiers)) == Mode::Replace
        && let Some(at) = ui.input(|i| i.pointer.press_origin()).or(response.interact_pointer_pos())
    {
        app.node_move_grab(at);
    }
    // A changed form is prepared once it settles (here, before the overlay is drawn): draw
    // again then.
    if app.moving_nodes() {
        app.node_move_preview();
    }
    if app.node_move_pending() {
        ui.ctx().request_repaint_after(std::time::Duration::from_secs_f64(crate::node_move::DEBOUNCE));
    }
    if app.node_drag.is_none() {
        return;
    }
    // The release is handled on the next frame even when no more input comes.
    ui.ctx().request_repaint();
    if response.dragged_by(egui::PointerButton::Primary)
        && let Some(at) = response.interact_pointer_pos()
    {
        app.node_move_drag(at);
    }
    if response.drag_stopped_by(egui::PointerButton::Primary) || !response.dragged() {
        // A failure shows in the status bar.
        let _ = app.node_move_release();
    }
}

/// What a click would pick under the pointer, worked out again when the pointer, the camera, the
/// scene or the filter change.
fn hover(app: &mut ModelApp, response: &egui::Response) {
    let at = response.hover_pos().filter(|_| !response.dragged() && app.pick.dragging.is_none());
    let key = (at, app.cam, app.scene_key(), app.pick_filter(), app.viewport.rect);
    if app.pick.hover_key == Some(key) {
        return;
    }
    app.pick.hover_key = Some(key);
    app.pick.hover_at = at;
    let item = at.and_then(|p| app.pick_at(p));
    app.set_hover(item);
}

/// The arrowhead at the target end of the Hex form's line: its length and half-width, and its
/// outline each side, in points: a constant size on screen, whatever the zoom.
const ARROW_LENGTH: f32 = 9.0;
const ARROW_HALF_WIDTH: f32 = 4.0;
const ARROW_HALO: f32 = 1.5;

/// The open Hex form's marks in screen space ([`crate::HexMark`]): a small arrowhead at the target
/// end of each line, and its label at the line's middle in the interface's font.
fn hex_marks(app: &ModelApp, painter: &egui::Painter, t: &Tokens) {
    if app.dialog.as_ref().is_none_or(|d| d.command != "mesh.hex.generate") {
        return;
    }
    let k = solidcraft_theme::Tokens::get();
    for m in &app.hex_marks {
        let (Some(a), Some(b)) = (to_screen(app, m.from), to_screen(app, m.to)) else { continue };
        let length = (b - a).length();
        if length > ARROW_LENGTH {
            let d = (b - a) / length;
            let (back, side) = (b - d * ARROW_LENGTH, d.rot90() * ARROW_HALF_WIDTH);
            painter.add(egui::Shape::convex_polygon(vec![b, back + side, back - side], t.accent, Stroke::new(ARROW_HALO, t.on_accent)));
        }
        let galley = painter.layout_no_wrap(m.label.clone(), egui::FontId::proportional(k.font_body), t.overlay_text);
        let pad = vec2(k.space_4, k.space_2);
        let Some(middle) = to_screen(app, m.middle) else { continue };
        let r = Rect::from_center_size(middle, galley.size()).expand2(pad);
        painter.rect_filled(r, k.radius_sm, t.overlay);
        painter.galley(r.min + pad, galley, t.overlay_text);
    }
}

/// The hovered item's name beside the pointer, a design face in the forms' words.
fn hover_label(app: &ModelApp, painter: &egui::Painter, t: &Tokens) {
    let (Some(item), Some(at)) = (&app.pick.hover, app.pick.hover_at) else { return };
    if !painter.clip_rect().contains(at) {
        return;
    }
    let k = solidcraft_theme::Tokens::get();
    let galley = painter.layout_no_wrap(app.item_words(item), egui::FontId::proportional(k.font_body), t.overlay_text);
    let pad = vec2(k.space_4, k.space_2);
    let r = Rect::from_min_size(at + vec2(k.space_14, k.space_14), galley.size()).expand2(pad);
    painter.rect_filled(r, k.radius_sm, t.overlay);
    painter.galley(r.min + pad, galley, t.overlay_text);
}

/// The right-click menu: a set from the selection, clearing it, and the filter.
/// Most screen distance (points) from a datum's drawn lines at which a right click is on it.
const DATUM_REACH: f32 = 6.0;

/// The datum drawn under window point `at`: the nearest shown datum whose lines pass within
/// [`DATUM_REACH`].
fn datum_at(app: &mut ModelApp, at: Pos2) -> Option<String> {
    if app.plot().is_some() || !app.ui.show_geometry {
        return None;
    }
    let bounds = app.display().bounds;
    let colors = Tokens::get(app.ui.dark).glyph_colors();
    let names: Vec<String> =
        app.session.model.datums().keys().filter(|n| app.session.shows(fieldcraft_engine::ItemKind::Datum, n)).cloned().collect();
    let mut best: Option<(f32, String)> = None;
    for name in names {
        let mut drawn = fieldcraft_render::Scene::default();
        fieldcraft_render::glyphs::datums(&app.session.model, &bounds, &|n| n == name, None, &colors, &mut drawn);
        for l in &drawn.lines {
            let (Some(a), Some(b)) = (to_screen(app, l.a), to_screen(app, l.b)) else { continue };
            let xy = |p: Pos2| [f64::from(p.x), f64::from(p.y)];
            let d = fieldcraft_render::pick::segment_distance(xy(at), xy(a), xy(b)).0 as f32;
            if d <= DATUM_REACH && best.as_ref().is_none_or(|(e, _)| d < *e) {
                best = Some((d, name.clone()));
            }
        }
    }
    best.map(|(_, n)| n)
}

/// The partition whose cut face is under window point `at` (`partition:<name>:a|b`).
fn partition_at(app: &mut ModelApp, at: Pos2) -> Option<String> {
    let rect = app.viewport.rect.filter(|r| r.contains(at))?;
    let proj = app.projector()?;
    let local = [f64::from(at.x - rect.left()), f64::from(at.y - rect.top())];
    let item = app.with_picker(|p| p.pick(&proj, local, Filter::Faces))?;
    let crate::selection::Item::Geometry(g) = item else { return None };
    let name = g.entity.name()?.strip_prefix("partition:")?.split(':').next()?.to_string();
    app.session.model.partitions().iter().any(|p| p.name == name).then_some(name)
}

/// What a right click at `at` offers its item menu for: a datum drawn there, a partition's cut
/// face, else the entity picked there (the whole selection when it is one of several selected
/// items), else the empty viewport.
pub(crate) fn menu_target(app: &mut ModelApp, at: Pos2) -> Option<Target> {
    if let Some(name) = datum_at(app, at) {
        return Some(Target::Def(Def::Datum, name));
    }
    if let Some(name) = partition_at(app, at) {
        return Some(Target::Def(Def::Partition, name));
    }
    let Some(item) = app.pick_at(at) else { return Some(Target::ViewportBackground) };
    Some(Target::of_click(&item, &app.pick.selection, &app.session.model))
}

/// The hover text of the viewport menu's Create set from selection….
pub(crate) const CREATE_SET_TIP: &str = "Make a set whose members are the selection";

fn context_menu(app: &mut ModelApp, response: &egui::Response) {
    // The docked cards are drawn on the view's layer, where the kit's right-click test counts the
    // view as under the pointer too: a right-click on a card (a browser row's own menu) opens
    // only the card's. The view's menu opens where nothing covers the view.
    if !kit::Menu::response_is_open(response) && !response.hovered() {
        return;
    }
    // The right button of a chord (CATIA's middle + right) clicks nothing.
    if app.viewport.chorded {
        return;
    }
    if response.secondary_clicked() {
        app.viewport.menu_target = response.interact_pointer_pos().and_then(|at| menu_target(app, at));
    }
    if !kit::Menu::context_active(response) {
        return;
    }
    let target = app.viewport.menu_target.clone();
    let mut items = Vec::new();
    if let Some(target) = &target {
        if let Target::Def(def, name) = target {
            items.push(kit::Item::heading(&format!("{} {name}", def.label())));
        }
        items.extend(menu::items(app, target));
        items.push(kit::Item::sep());
    }
    let has = !app.pick.selection.is_empty();
    items.push(kit::Item { tip: Some(CREATE_SET_TIP.into()), ..kit::Item::action(CREATE_SET, "Create set from selection…", "").on(has) });
    items.push(
        kit::Item::action(CLEAR_SELECTION, "Clear selection", "").key("Esc").on(has || app.shown_probe().is_some() || app.browser_selection_clears()),
    );
    items.push(kit::Item::sep());
    let (geometry, mesh) = crate::set_form::kinds_on_offer(app);
    items.extend(
        Filter::ALL
            .into_iter()
            .filter(|f| if f.geometry() { geometry } else { mesh })
            .map(|f| kit::Item::action(f.label(), &format!("Select {}", f.label().to_lowercase()), "").checked(app.pick.filter == f)),
    );
    let Some(picked) = kit::Menu::context_items(response, &items) else { return };
    match picked.id.as_str() {
        CREATE_SET => {
            let _ = app.create_set_from_selection();
        }
        CLEAR_SELECTION => app.clear_picks(),
        id => {
            if let Some(f) = Filter::ALL.into_iter().find(|f| f.label() == id) {
                app.pick.filter = f;
            } else if let (Some(target), Some(action)) = (target, menu::picked(&picked)) {
                menu::apply(app, target, action);
            }
        }
    }
}

/// The ids of the viewport menu's selection rows.
const CREATE_SET: &str = "selection.create_set";
const CLEAR_SELECTION: &str = "selection.clear";

const SELECTION_BAR: &str = "fc_selection_bar";

/// Where the selection bar was drawn last: egui keeps an area's rectangle after it stops being
/// drawn, so a hidden bar (the Start screen) still answers with where it was.
/// The compass in `content`, below the short side cards ([`crate::shell::State::short`]) over its column.
pub(crate) fn compass_rect(app: &ModelApp, content: Rect) -> Rect {
    let area = axis_view_rect(content);
    let column = Rect::from_min_max(pos2(area.left(), content.top()), pos2(area.right(), content.bottom()));
    let top = app.shell.below_short(column, area.top(), kit::SHELL_GAP);
    area.translate(vec2(0.0, top - area.top()))
}

/// What the legend keeps clear of beyond the navigation bar: the selection bar, the short side
/// cards and the compass (when it is drawn in `content`).
pub(crate) fn legend_avoid(app: &ModelApp, ctx: &egui::Context, content: Rect) -> Vec<Rect> {
    let compass = Some(compass_rect(app, content)).filter(|c| content.contains_rect(*c));
    selection_bar_rect(ctx).into_iter().chain(app.shell.short.iter().copied()).chain(compass).collect()
}

pub(crate) fn selection_bar_rect(ctx: &egui::Context) -> Option<Rect> {
    ctx.memory(|m| m.area_rect(egui::Id::unique(SELECTION_BAR)))
}

/// What the slim Select bar says while a form that picks is open: the kind, the form, the method
/// and the count (`Picking faces for New Set · Click · 4 picked`). `None` with no such form.
pub(crate) fn picking_line(app: &ModelApp) -> Option<String> {
    if !crate::context::form_picks(app) {
        return None;
    }
    let form = crate::context::form_title(app.dialog.as_ref()?)?;
    let kind = app.pick.filter.label().to_lowercase();
    Some(format!("Picking {kind} for {form} · {} · {} picked", app.pick.tool.by.label(), app.pick.selection.len()))
}

/// What Esc does next, after the slim bar's line: drop the picks, or close the form.
pub(crate) fn picking_esc(app: &ModelApp) -> &'static str {
    if app.pick.selection.is_empty() { "Esc closes" } else { "Esc clears" }
}

/// The slim Select bar, top centre, while a form that picks is open: one line, `line` then
/// [`PICKING_ENDS`]. The form holds the choices; both read the one pick state. Centred on the
/// window's view `view`, it moves only as far as it must to keep a shell gap inside `rect`, the
/// part clear of the cards, and clear of the compass on its line, and elides `line` to fit, so it
/// is never cut.
fn picking_bar(app: &mut ModelApp, ui: &mut egui::Ui, view: Rect, rect: Rect, line: &str) {
    let k = solidcraft_theme::Tokens::get();
    let card = kit::Container::new(ui.ctx(), kit::Surface::Navigation);
    let frame = card
        .frame(ui.ctx(), k.dialog_body, kit::frame::Side::Left)
        .corner_radius(k.space_24 as u8)
        .stroke(Stroke::new(1.0, k.form_primary))
        .inner_margin(egui::Margin::symmetric(k.space_12 as i8, k.space_3 as i8));
    let top = rect.top() + 10.0;
    let height = kit::row_height() + frame.total_margin().sum().y;
    let compass = compass_rect(app, rect);
    let right = if rect.contains_rect(compass) && compass.top() < top + height { compass.left() } else { rect.right() };
    let lane = Rect::from_min_max(pos2(rect.left() + kit::SHELL_GAP, rect.top()), pos2(right - kit::SHELL_GAP, rect.bottom()));
    let room = (lane.width() - frame.total_margin().sum().x).max(0.0);
    let area = card
        .area(egui::Id::unique(SELECTION_BAR))
        .fixed_pos(pos2(view.center().x, top))
        .pivot(egui::Align2::CENTER_TOP)
        .constrain_to(lane)
        .order(egui::Order::Middle);
    let shown = area.show(ui.ctx(), |ui| {
        card.show_frame(ui, frame, rect, |ui| {
            ui.set_max_width(room);
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.set_min_height(kit::row_height());
                let (dot, _) = ui.allocate_exact_size(vec2(k.space_8, k.space_8), Sense::hover());
                ui.painter().circle_filled(dot.center(), k.space_8 / 2.0, k.form_primary);
                let esc = picking_esc(app);
                let ends = ui.painter().layout_no_wrap(esc.into(), egui::FontId::proportional(k.font_small), k.text_dim);
                let text_room = (ui.available_width() - ends.size().x - ui.spacing().item_spacing.x).max(0.0);
                let text = ui
                    .scope(|ui| {
                        ui.set_max_width(text_room);
                        ui.add(egui::Label::new(egui::RichText::new(line).color(k.form_ink)).truncate()).rect
                    })
                    .inner;
                app.place("selection_bar:picking", text);
                ui.label(egui::RichText::new(esc).size(k.font_small).color(k.text_dim));
            });
        });
    });
    app.place("selection_bar", shown.response.rect);
    shown.response.on_hover_text(crate::set_form::pick_hint(app));
}

/// The selection bar, top centre: what a pick catches, how (click or box), the filters (the set
/// form's, one state), and what is selected. Centred on the window's view `view`, it moves only as
/// far as it must to stay inside `rect`, the part clear of the cards.
fn selection_bar(app: &mut ModelApp, ui: &mut egui::Ui, view: Rect, rect: Rect) {
    let k = solidcraft_theme::Tokens::get();
    let card = kit::Container::new(ui.ctx(), kit::Surface::Navigation);
    let area = card
        .area(egui::Id::unique(SELECTION_BAR))
        .fixed_pos(pos2(view.center().x, rect.top() + 10.0))
        .pivot(egui::Align2::CENTER_TOP)
        .constrain_to(rect)
        .order(egui::Order::Middle);
    let shown = area.show(ui.ctx(), |ui| {
        // The kit's selection card surface, as SolidCraft's selection card.
        let frame = card
            .frame(ui.ctx(), k.dialog_body, kit::frame::Side::Left)
            .corner_radius(k.space_24 as u8)
            .inner_margin(egui::Margin::symmetric(k.space_8 as i8, k.space_3 as i8));
        card.show_frame(ui, frame, rect, |ui| {
            // Centred on one line: the label sits on the taller drop-down's middle.
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                // One row high from the first frame: the view is framed beside the bar as it is
                // first laid out.
                ui.set_min_height(kit::row_height());
                let label = kit::text(ui, "Select", kit::Text::Inline).rect;
                app.place("selection_bar:label", label);
                crate::set_form::offered_filter(app);
                let (geometry, mesh) = crate::set_form::kinds_on_offer(app);
                let kinds: Vec<Filter> = Filter::ALL.into_iter().filter(|f| if f.geometry() { geometry } else { mesh }).collect();
                let filter = kit::bounded_dropdown_menu(ui, "fc_selection_filter", app.pick.filter.label(), 110.0, |ui| {
                    for (i, f) in kinds.iter().copied().enumerate() {
                        // Geometry, then the mesh.
                        if i > 0 && kinds.get(i - 1).is_some_and(|p| p.geometry() != f.geometry()) {
                            crate::frame::menu_separator(ui);
                        }
                        let mut row = kit::MenuItem::new(f.label(), f.label(), "");
                        row.checked = Some(app.pick.filter == f);
                        if row.show(ui).clicked() {
                            app.pick.filter = f;
                        }
                    }
                });
                app.place("selection_bar:filter", filter.rect);
                let by = crate::set_form::by_segment(app, ui, false);
                app.place("selection_bar:by", by.rect);
                let filters = crate::set_form::filter_button(app, ui);
                app.place("selection_bar:filters", filters.rect);
                if !app.pick.selection.is_empty() {
                    let mut text = app.pick.selection.summary();
                    if app.pick.selection.capped() {
                        text.push_str(" (capped)");
                    }
                    let clear =
                        kit::StageAction { icon: Some("close"), label: "Clear the selection (Esc)", enabled: true, primary: false, reason: None };
                    if kit::selection_actions(ui, &text, &[clear]) == Some(0) {
                        app.clear_picks();
                    }
                }
            });
        });
    });
    app.place("selection_bar", shown.response.rect);
}

/// Camera navigation, as the Navigation settings say ([`navigation::NavSettings`]). A drag's
/// effect is chosen when it starts ([`navigation::drag_mode`]: the user's own drag for the button,
/// the preset's bindings, the bar's mode for the left button), and with A drag keeps the
/// navigation it started with off, again as the keys change; a second button held during a
/// middle drag does the preset's chord, and letting it go what the preset says. An orbit turns about what Orbit around says (the model
/// point under the press, the origin, or the view's centre), keeping it still on screen, in the
/// orbit style the settings and the free-orbit key choose, or rolls with the Roll key held. The
/// wheel (raw, so a notch zooms in full on the frame it arrives) and a pinch zoom, at the wheel's
/// speed, toward the model point under the cursor (Zoom toward the cursor) or the view's centre;
/// with Two-finger scroll pans on, a trackpad's scroll pans or orbits.
fn navigate(app: &mut ModelApp, ui: &egui::Ui, response: &egui::Response, rect: Rect, boxing: bool) {
    let h = f64::from(rect.height());
    let (mods, press) = ui.input(|i| (i.modifiers, i.pointer.press_origin()));
    let preset = navigation::preset(&app.ui.nav_preset);
    app.viewport.marker = None;
    track_chord(app, ui, response, preset);
    // egui ends its drag with the first button let go; a middle drag goes on until its own is.
    let middle = NavButton::Middle.pointer();
    let held = app.viewport.drag.is_some_and(|d| d.button == NavButton::Middle)
        && ui.input(|i| i.pointer.button_down(middle) && !i.pointer.button_pressed(middle));
    // A side button tapped before the pointer moved ended egui's press too: the drag starts here.
    let resumes = app.viewport.chorded
        && app.viewport.middle_here
        && app.viewport.drag.is_none()
        && app.node_drag.is_none()
        && !response.dragged()
        && response.contains_pointer()
        && ui.input(|i| i.pointer.button_down(middle) && i.pointer.delta() != Vec2::ZERO);
    if resumes {
        start_drag(app, preset, NavButton::Middle, mods, press.or(response.interact_pointer_pos()), boxing);
    }
    let held = held || resumes;
    // A Move Nodes drag is no navigation, and a button joining a middle drag starts none.
    let started: Vec<NavButton> =
        NavButton::ALL.into_iter().filter(|b| !held && response.drag_started_by(b.pointer()) && app.node_drag.is_none()).collect();
    for &button in &started {
        // Buttons pressed together start their drags on one frame, the last one listed owning it,
        // except that a middle drag keeps a button its preset chords with (NX's middle + right):
        // the chord applies whichever button went down first.
        let chorded = button != NavButton::Middle
            && started.contains(&NavButton::Middle)
            && navigation::chord_mode(&app.ui.navigation, preset, button).is_some();
        if !chorded {
            start_drag(app, preset, button, mods, press.or(response.interact_pointer_pos()), boxing);
        }
    }
    let dragging = response.dragged() || held;
    let d = if held { ui.input(|i| i.pointer.delta()) } else { response.drag_delta() };
    let (dx, dy) = (f64::from(d.x), f64::from(d.y));
    if dragging && app.viewport.drag.is_some() {
        let chorded = app.viewport.drag.and_then(|drag| chord(app, ui, preset, drag));
        if !app.ui.navigation.nav_drag_keeps_mode {
            follow_keys(app, preset, mods, chorded);
        } else if chorded == Some(NavMode::Orbit)
            && let Some(mut drag) = app.viewport.drag.filter(|d| d.mode != chorded)
        {
            // The drag keeps its own navigation, and this orbit is the chord's: its keys are those held now.
            orbit_keys(app, preset, mods, chorded, &mut drag);
            app.viewport.drag = Some(drag);
        }
        if let Some(drag) = app.viewport.drag {
            let mode = chord(app, ui, preset, drag).or(drag.mode);
            // A chord's orbit is not the drag's own, so its point is the one the drag keeps.
            let pivot = drag.pivot.or(drag.about);
            if mode == Some(NavMode::Orbit) && !drag.roll {
                app.viewport.marker = pivot;
            }
            if dx != 0.0 || dy != 0.0 {
                match mode {
                    Some(NavMode::Orbit) if drag.roll => {
                        // A held middle drag is no drag of the response's, which then has no position.
                        let now = response.interact_pointer_pos().or_else(|| ui.input(|i| i.pointer.latest_pos()));
                        roll_step(app, rect, pivot, now, d);
                    }
                    Some(NavMode::Orbit) => orbit::orbit(&mut app.cam, orbit_style(&app.ui.navigation, drag.flip), pivot, dx, dy),
                    Some(NavMode::Pan) => app.cam.pan(dx, dy, h),
                    Some(NavMode::Zoom) => {
                        let along = drag_zoom_travel(app, preset, dx, dy);
                        app.cam.zoom_at((along * ZOOM_PER_POINT * 4.0).exp(), None);
                    }
                    None => {}
                }
            }
        }
    }
    if !dragging {
        app.viewport.drag = None;
    }
    if response.double_clicked() || (response.hovered() && ui.input(|i| i.key_pressed(egui::Key::F) && i.modifiers.is_none())) {
        app.fit_view();
    }
    if response.double_clicked_by(egui::PointerButton::Middle) {
        match app.ui.navigation.middle_double_click {
            navigation::MiddleDoubleClick::Home => app.home_view(),
            navigation::MiddleDoubleClick::Fit => app.fit_view(),
            navigation::MiddleDoubleClick::Off => {}
        }
    }
    middle_click_centres(app, preset, response);
    // The Touchpad preset: moving the pointer with no button pressed pans (Shift) or orbits (Alt),
    // an orbit about what Orbit around names under the pointer as the motion began.
    let (moved, any_down, hover) = ui.input(|i| (i.pointer.delta(), i.pointer.any_down(), i.pointer.hover_pos()));
    let motion = if response.hovered() && !any_down && moved != Vec2::ZERO { preset.motion_mode(mods) } else { None };
    let mut gesture_orbits = motion == Some(NavMode::Orbit);
    let mut scroll_orbits = false;
    match motion {
        Some(NavMode::Pan) => app.cam.pan(f64::from(moved.x), f64::from(moved.y), h),
        Some(NavMode::Orbit) => gesture_orbit(app, hover, moved),
        _ => {}
    }
    // The wheel belongs to the topmost surface under the pointer: a panel, card or menu over the
    // viewport (docked, floating or transient: `Shell::covered`, or an egui layer above the
    // viewport's) scrolls itself, and the viewport does not zoom under it.
    let pointer = response.hover_pos();
    let covered = pointer.is_some_and(|p| covered(app, ui, p));
    if response.hovered() && !covered {
        let options = ui.ctx().options(|o| o.input_options);
        let (scroll, pinch, at) = ui.input(|i| {
            (
                scroll_parts(&i.events, options.line_scroll_speed, options.zoom_modifier, i.viewport_rect().height()),
                i.zoom_delta(),
                i.pointer.hover_pos(),
            )
        });
        // Alt + scroll sizes the Relax Nodes sphere, or the Move Nodes radius, before the scroll
        // zooms or moves the view: a trackpad's vertical scroll as well as the wheel's, by the
        // keys held with each scroll (Alt let go before the frame runs still sizes).
        let vertical = scroll.wheel + scroll.trackpad.iter().map(|(d, _)| d.y).sum::<f32>();
        // The 3Dconnexion driver, running alongside, can turn cap motion into wheel events: just
        // after cap motion a scroll neither sizes nor zooms.
        #[cfg(not(target_arch = "wasm32"))]
        let blocked = vertical != 0.0 && app.spacemouse_wheel_blocked();
        #[cfg(target_arch = "wasm32")]
        let blocked = false;
        let step = (f64::from(scroll.alt_vertical) * ZOOM_PER_POINT).exp();
        let sized = blocked
            || (scroll.alt_vertical != 0.0
                && ((app.relaxing() && app.relax_scale_radius(step)) || (app.moving_nodes() && app.node_move_scale_radius(step))));
        let per_point = -ZOOM_PER_POINT * f64::from(app.ui.navigation.wheel_zoom_speed) * zoom_sign(app);
        if !sized {
            // Each trackpad scroll in turn, as its own keys say, so a pan after a zoom in the
            // same frame moves by the zoomed distance.
            for &(delta, keys) in &scroll.trackpad {
                let nav = &app.ui.navigation;
                match trackpad_scroll(nav, preset, keys) {
                    NavMode::Zoom => scroll_zoom(app, (f64::from(delta.y) * per_point).exp(), at, rect),
                    NavMode::Orbit => {
                        let sign = if nav.orbit_reverse { -1.0 } else { 1.0 };
                        gesture_orbit(app, at, delta * sign);
                        gesture_orbits = true;
                        scroll_orbits = true;
                    }
                    NavMode::Pan => {
                        let sx = if nav.pan_reverse_x { -1.0 } else { 1.0 };
                        let sy = if nav.pan_reverse_y { -1.0 } else { 1.0 };
                        app.cam.pan(f64::from(delta.x) * sx, f64::from(delta.y) * sy, h);
                    }
                }
            }
            scroll_zoom(app, (f64::from(scroll.wheel) * per_point).exp() / f64::from(pinch).max(MIN_PINCH), at, rect);
        }
    }
    // A two-finger scroll's orbit goes on, its point kept through frames with no scroll, until the
    // pointer moves, a button goes down or the keys held no longer make a scroll orbit.
    app.viewport.scroll_orbiting = scroll_orbits
        || (app.viewport.scroll_orbiting && moved == Vec2::ZERO && !any_down && trackpad_scroll(&app.ui.navigation, preset, mods) == NavMode::Orbit);
    if gesture_orbits {
        app.viewport.marker = app.viewport.gesture_pivot.flatten();
    } else if !app.viewport.scroll_orbiting && preset.motion_mode(mods) != Some(NavMode::Orbit) {
        // The gesture is over; a pause in a scroll orbit, or with the Touchpad preset's orbit key
        // still held, is not.
        app.viewport.gesture_pivot = None;
    }
}

/// What a two-finger scroll with `keys` held does: with Two-finger scroll pans on it moves the
/// view (a pan, or an orbit where the preset says so), unless the zoom key is held alone; off, or
/// in the Touchpad preset, it zooms.
fn trackpad_scroll(nav: &navigation::NavSettings, preset: &navigation::NavPreset, keys: egui::Modifiers) -> NavMode {
    if !nav.trackpad_pan || preset.buttonless || nav.trackpad_zoom_modifier.held_alone(keys) {
        NavMode::Zoom
    } else if preset.trackpad.orbits(keys.shift) {
        NavMode::Orbit
    } else {
        NavMode::Pan
    }
}

/// Zooms the view by `factor` (a wheel, pinch or scroll), about the point under the pointer with
/// Zoom to cursor on, else about the view's centre.
fn scroll_zoom(app: &mut ModelApp, factor: f64, at: Option<Pos2>, rect: Rect) {
    if !factor.is_finite() || (factor - 1.0).abs() <= NO_ZOOM {
        return;
    }
    let (w, h) = (f64::from(rect.width()), f64::from(rect.height()));
    let anchor = at
        .filter(|_| app.ui.navigation.zoom_to_cursor)
        .and_then(|p| app.surface_point(p).or_else(|| app.cam.target_plane_point(f64::from(p.x - rect.left()), f64::from(p.y - rect.top()), w, h)));
    app.cam.zoom_at(factor, anchor);
}

/// A drag of `button` starts: what it does, and for an orbit what it turns about and whether the
/// free-orbit or the Roll key changes it. A left drag that draws a selection box (box selection,
/// with no camera binding for its keys) is left to the box: no camera drag starts.
fn start_drag(app: &mut ModelApp, preset: &navigation::NavPreset, button: NavButton, mods: egui::Modifiers, at: Option<Pos2>, boxing: bool) {
    // Whether it starts on the model matters only to an unbound left drag that Ctrl (Cmd) makes an
    // orbit: now, or later for a drag that follows the keys.
    let nav = &app.ui.navigation;
    let follows = !nav.nav_drag_keeps_mode;
    let picked = button == NavButton::Left
        && nav.choice(NavButton::Left).is_none()
        && (follows || navigation::button_mode(nav, preset, button, mods).is_none() && (mods.ctrl || mods.command));
    let on_model = picked && at.and_then(|a| app.surface_point(a)).is_some();
    let mode = navigation::drag_mode(&app.ui.navigation, preset, button, mods, app.nav.camera(), boxing, on_model);
    if boxing && button == NavButton::Left && mode.is_none() {
        app.viewport.drag = None;
        return;
    }
    let orbits = mode == Some(NavMode::Orbit);
    let chord_orbits = button == NavButton::Middle
        && NavButton::ALL.into_iter().any(|b| navigation::chord_mode(&app.ui.navigation, preset, b) == Some(NavMode::Orbit));
    let about = if orbits || follows || chord_orbits { orbit_pivot(app, at) } else { None };
    let mut drag = Drag { button, mode, on_model, pivot: None, about, flip: false, roll: false };
    if orbits {
        orbit_keys(app, preset, mods, None, &mut drag);
        drag.pivot = about;
    }
    app.viewport.drag = Some(drag);
}

/// What an orbit about `at` turns about, by Orbit around: the model point under it (or the centre
/// of what is drawn, from empty space or with no point), the origin, or the view's centre
/// (`None`: the camera's target). The point a middle click centred, when the preset does that,
/// comes before them all.
fn orbit_pivot(app: &mut ModelApp, at: Option<Pos2>) -> Option<Vec3> {
    if let Some(p) = app.viewport.centred.filter(|_| navigation::preset(&app.ui.nav_preset).middle_click_centres) {
        return Some(p);
    }
    match app.ui.navigation.orbit_around {
        navigation::OrbitAround::Cursor => Some(at.and_then(|a| app.surface_point(a)).unwrap_or_else(|| app.drawn_centre())),
        navigation::OrbitAround::Origin => Some(Vec3::ZERO),
        navigation::OrbitAround::ViewCentre => None,
    }
}

/// An orbit by a gesture with no drag (a trackpad's scroll, the Touchpad preset's Alt + motion),
/// about the point Orbit around names under `at` when the gesture began (kept for the gesture).
fn gesture_orbit(app: &mut ModelApp, at: Option<Pos2>, step: Vec2) {
    let pivot = match app.viewport.gesture_pivot {
        Some(pivot) => pivot,
        None => {
            let pivot = orbit_pivot(app, at);
            app.viewport.gesture_pivot = Some(pivot);
            pivot
        }
    };
    let style = orbit_style(&app.ui.navigation, false);
    orbit::orbit(&mut app.cam, style, pivot, f64::from(step.x), f64::from(step.y));
}

/// Whether the free-orbit key turns `drag` into the other orbit style, and whether the Roll key
/// makes it a roll: each only when held and spare (the drag still orbits without it), and the Roll
/// key never when it is the free-orbit key (SolidCraft's `decide_orbit_flip`, `decide_orbit_roll`).
/// An orbit the preset's chord makes of a drag that does something else (`chorded`; CATIA's pan)
/// comes from the buttons, whatever the keys, so any key held is spare.
fn orbit_keys(app: &ModelApp, preset: &navigation::NavPreset, mods: egui::Modifiers, chorded: Option<NavMode>, drag: &mut Drag) {
    let nav = &app.ui.navigation;
    let by_chord = chorded == Some(NavMode::Orbit) && drag.mode != chorded;
    let spare = |key: navigation::OrbitKey| {
        if by_chord { key.held(mods) } else { navigation::spare_key(nav, preset, key, drag.button, mods, app.nav.camera()) }
    };
    (drag.flip, drag.roll) = (spare(nav.free_orbit_key), nav.roll_key != nav.free_orbit_key && spare(nav.roll_key));
}

/// With A drag keeps the navigation it started with off: the keys held now decide what the drag
/// does (a left drag by the same rules as it started, from where it started; a box selection is
/// no camera drag and keeps drawing its box), and whether an orbit is free or a roll. Each orbit
/// of the drag turns about the point chosen where it started.
fn follow_keys(app: &mut ModelApp, preset: &navigation::NavPreset, mods: egui::Modifiers, chorded: Option<NavMode>) {
    let Some(mut drag) = app.viewport.drag else { return };
    drag.mode = navigation::drag_mode(&app.ui.navigation, preset, drag.button, mods, app.nav.camera(), false, drag.on_model);
    // A chord's orbit follows the keys too.
    if chorded.or(drag.mode) == Some(NavMode::Orbit) {
        orbit_keys(app, preset, mods, chorded, &mut drag);
        drag.pivot = drag.about;
    } else {
        drag.pivot = None;
    }
    app.viewport.drag = Some(drag);
}

/// Whether a panel, card or menu lies over the viewport at `at` ([`crate::Shell`]'s, or an egui layer above).
fn covered(app: &ModelApp, ui: &egui::Ui, at: Pos2) -> bool {
    app.shell.covered().any(|r| r.contains(at)) || ui.ctx().layer_id_at(at).is_some_and(|l| l != ui.layer_id())
}

/// Keep [`crate::Viewport::chorded`]: a tap pressed and let go between two frames counts, and the
/// frame that lets the last button go still belongs to the chord. A new press ends the history,
/// unless it joins a middle button already held.
fn track_chord(app: &mut ModelApp, ui: &egui::Ui, response: &egui::Response, preset: &navigation::NavPreset) {
    let middle = NavButton::Middle.pointer();
    // Where the press was, not where the pointer has moved to since.
    let pressed_at = ui.input(|i| {
        i.events.iter().rev().find_map(|e| match e {
            egui::Event::PointerButton { pos, button, pressed: true, .. } if *button == middle => Some(*pos),
            _ => None,
        })
    });
    if ui.input(|i| i.pointer.button_pressed(middle)) {
        app.viewport.middle_here = pressed_at.is_some_and(|at| response.rect.contains(at) && !covered(app, ui, at));
    } else if !ui.input(|i| i.pointer.button_down(middle)) {
        app.viewport.middle_here = false;
    }
    let nav = &app.ui.navigation;
    let sides = [NavButton::Left, NavButton::Right].map(|b| navigation::chord_mode(nav, preset, b).map(|_| b));
    let before = app.viewport.chorded;
    app.viewport.chorded = ui.input(|i| {
        let p = &i.pointer;
        let presses = || {
            i.events.iter().filter_map(|e| match e {
                egui::Event::PointerButton { button, pressed, .. } => Some((*button, *pressed)),
                _ => None,
            })
        };
        // The buttons held as the frame began: one with a press or a release in it was as that undoes.
        let mut held: Vec<egui::PointerButton> = [NavButton::Left, NavButton::Middle, NavButton::Right]
            .map(NavButton::pointer)
            .into_iter()
            .filter(|b| presses().find(|(x, _)| x == b).map_or(p.button_down(*b), |(_, pressed)| !pressed))
            .collect();
        let together = |held: &[egui::PointerButton]| held.contains(&middle) && sides.iter().flatten().any(|b| held.contains(&b.pointer()));
        let mut chorded = before || together(&held);
        // In their order: a side button joins only a middle button it is held with.
        for (button, pressed) in presses() {
            held.retain(|b| *b != button);
            if pressed {
                chorded &= button != middle && held.contains(&middle);
                held.push(button);
            }
            chorded |= together(&held);
        }
        chorded && (p.any_down() || p.any_released())
    });
}

/// CATIA's middle click: the point under the pointer (the centre of what is drawn, over empty
/// space) comes to the middle of the view with the distance unchanged, and orbits turn about it.
/// A drag, a press another button joined and a double click (which fits the view) are none.
fn middle_click_centres(app: &mut ModelApp, preset: &navigation::NavPreset, response: &egui::Response) {
    let middle = egui::PointerButton::Middle;
    if !preset.middle_click_centres || app.viewport.chorded || !response.clicked_by(middle) || response.double_clicked_by(middle) {
        return;
    }
    let point = response.interact_pointer_pos().and_then(|at| app.surface_point(at)).unwrap_or_else(|| app.drawn_centre());
    if point.is_finite() {
        app.cam.place(point, Vec3::ZERO);
        app.viewport.centred = Some(point);
    }
}

/// A middle drag with another button held too: the preset's chord for that button (NX, CATIA); with
/// it let go again, what the preset makes of the rest of the drag.
fn chord(app: &ModelApp, ui: &egui::Ui, preset: &navigation::NavPreset, drag: Drag) -> Option<NavMode> {
    if drag.button != NavButton::Middle {
        return None;
    }
    [NavButton::Right, NavButton::Left]
        .into_iter()
        .filter(|b| ui.input(|i| i.pointer.button_down(b.pointer())))
        .find_map(|b| navigation::chord_mode(&app.ui.navigation, preset, b))
        .or(preset.chord_release.filter(|_| app.viewport.chorded && chords(app, preset)))
}

/// Whether the preset's chords apply: not with a middle button the user has mapped.
fn chords(app: &ModelApp, preset: &navigation::NavPreset) -> bool {
    [NavButton::Left, NavButton::Right].into_iter().any(|b| navigation::chord_mode(&app.ui.navigation, preset, b).is_some())
}

/// The orbit style: Free orbit, or the turntable, swapped by the free-orbit key (`flip`).
fn orbit_style(nav: &navigation::NavSettings, flip: bool) -> orbit::Style {
    if nav.free_orbit != flip {
        orbit::Style::Free { upright: nav.free_orbit_upright, through_roll: nav.upright_orbit_unrolls }
    } else {
        orbit::Style::Turntable { unroll: nav.upright_orbit_unrolls }
    }
}

/// One step of a roll drag: the view turns about the line of sight through `pivot` (the target,
/// about the view's centre) as far as the pointer went around it on screen.
fn roll_step(app: &mut ModelApp, rect: Rect, pivot: Option<Vec3>, now: Option<Pos2>, delta: Vec2) {
    let Some(now) = now else { return };
    let about = pivot.unwrap_or(app.cam.target);
    let centre = to_screen(app, about).filter(|c| c.is_finite()).unwrap_or(rect.center());
    let from = now - delta;
    let point = |p: Pos2| [f64::from(p.x), f64::from(p.y)];
    orbit::roll(&mut app.cam, about, point(centre), point(from), point(now));
}

/// How far a zoom drag zooms out, in points: the drag down (Creo's preset: up), or, in a preset
/// whose zoom drag goes sideways with that setting on (Maya), to the left. Independent of the
/// wheel's direction, as SolidCraft's.
fn drag_zoom_travel(app: &ModelApp, preset: &navigation::NavPreset, dx: f64, dy: f64) -> f64 {
    let along = if preset.sideways_zoom && app.ui.navigation.maya_horizontal_zoom { -dx } else { dy };
    if preset.reverse_drag_zoom { -along } else { along }
}

/// This frame's scrolling as it arrived (egui's smoothed delta spreads a notch over the next
/// frames and loses its tail when no more frames come, a hidden window), in points: a mouse
/// wheel's vertical scrolling, and a trackpad's two-finger scrolls (both ways), each with the keys
/// held with it, one entry per run of scrolls with the same keys, in order (a scroll keeps what
/// its own keys make it, though the keys change within a frame). Scrolling with egui's zoom
/// modifier is egui's zoom ([`egui::InputState::zoom_delta`]) and is left out. `alt_vertical`
/// is the vertical scrolling of both made with Alt held.
struct Scroll {
    wheel: f32,
    trackpad: Vec<(Vec2, egui::Modifiers)>,
    alt_vertical: f32,
}

fn scroll_parts(events: &[egui::Event], line_scroll_speed: f32, zoom_modifier: egui::Modifiers, page: f32) -> Scroll {
    let mut s = Scroll { wheel: 0.0, trackpad: Vec::new(), alt_vertical: 0.0 };
    for e in events {
        if let egui::Event::MouseWheel { unit, delta, modifiers, source, .. } = e
            && !modifiers.matches_any(zoom_modifier)
            && delta.is_finite()
        {
            // A trackpad, as the platform says, or, when it doesn't, scrolling in points.
            let trackpad = match source {
                egui::MouseWheelSource::Trackpad | egui::MouseWheelSource::Momentum => true,
                egui::MouseWheelSource::Wheel => false,
                egui::MouseWheelSource::Unknown => *unit == egui::MouseWheelUnit::Point,
            };
            let points = match unit {
                egui::MouseWheelUnit::Point => *delta,
                egui::MouseWheelUnit::Line => *delta * line_scroll_speed,
                egui::MouseWheelUnit::Page => *delta * page,
            };
            if !points.is_finite() {
                continue;
            }
            if modifiers.alt {
                s.alt_vertical += points.y;
            }
            if !trackpad {
                s.wheel += points.y;
            } else if let Some(last) = s.trackpad.last_mut().filter(|(d, keys)| keys == modifiers && (*d + points).is_finite()) {
                last.0 += points;
            } else {
                s.trackpad.push((points, *modifiers));
            }
        }
    }
    if !s.wheel.is_finite() {
        s.wheel = 0.0;
    }
    if !s.alt_vertical.is_finite() {
        s.alt_vertical = 0.0;
    }
    s
}

/// −1 when the wheel is reversed (the preference), else 1.
fn zoom_sign(app: &ModelApp) -> f64 {
    if app.ui.reverse_zoom { -1.0 } else { 1.0 }
}

/// The point the view is orbiting about this frame (a drag or a gesture, not a pan a chord makes
/// of it, and not the view's centre, or the 3D mouse's), with Mark the orbit point on: a small ring
/// with a dot.
fn pivot_marker(app: &ModelApp, painter: &egui::Painter, t: &Tokens) {
    if !app.ui.navigation.mark_orbit_point {
        return;
    }
    #[cfg(not(target_arch = "wasm32"))]
    let pivot = app.viewport.marker.or_else(|| app.spacemouse_marker());
    #[cfg(target_arch = "wasm32")]
    let pivot = app.viewport.marker;
    if let Some(at) = pivot.and_then(|p| to_screen(app, p)) {
        painter.circle_filled(at, 2.5, t.accent);
        painter.circle_stroke(at, 6.0, Stroke::new(1.5, t.accent));
    }
}

/// A vertical gradient behind the model.
fn gradient(painter: &egui::Painter, rect: Rect, top: Color32, bottom: Color32) {
    let mut mesh = egui::Mesh::default();
    mesh.colored_vertex(rect.left_top(), top);
    mesh.colored_vertex(rect.right_top(), top);
    mesh.colored_vertex(rect.right_bottom(), bottom);
    mesh.colored_vertex(rect.left_bottom(), bottom);
    mesh.add_triangle(0, 1, 2);
    mesh.add_triangle(0, 2, 3);
    painter.add(egui::Shape::mesh(mesh));
}

fn paint_gpu(app: &mut ModelApp, ui: &egui::Ui, painter: &egui::Painter, rect: Rect) {
    let ppp = ui.ctx().pixels_per_point();
    // The symbols first: the scene's clipping radius holds them.
    let symbols_key = app.symbols().0;
    if app.viewport.symbols_uploaded != Some(symbols_key)
        && let Ok(mut slot) = app.viewport.symbols_slot.lock()
    {
        *slot = Some(GpuScene::from_scene(&app.symbols.1, ppp));
        app.viewport.symbols_uploaded = Some(symbols_key);
    }
    let key = app.scene().0;
    let radius = app.scene.1.radius;
    if app.viewport.uploaded != Some(key) {
        let g = GpuScene::from_scene(&app.scene.1, ppp);
        if let Ok(mut slot) = app.viewport.slot.lock() {
            *slot = Some(g);
            app.viewport.uploaded = Some(key);
        }
    }
    let cam = app.cam;
    let (overlay_key, overlay) = app.overlay();
    if app.viewport.overlay_uploaded != Some(overlay_key)
        && let Ok(mut slot) = app.viewport.overlay_slot.lock()
    {
        *slot = Some(GpuScene::from_scene(&overlay, ppp));
        app.viewport.overlay_uploaded = Some(overlay_key);
    }
    let cb = ViewportCallback {
        key,
        slot: app.viewport.slot.clone(),
        symbols_key,
        symbols_slot: app.viewport.symbols_slot.clone(),
        overlay_key,
        overlay_slot: app.viewport.overlay_slot.clone(),
        frame: Frame::of(&cam, rect.width() * ppp, rect.height() * ppp, radius),
    };
    painter.add(egui_wgpu::Callback::new_paint_callback(rect, cb));
}

/// Without a GPU: the CPU rasterizer into a texture, redrawn when the scene, camera or size
/// changes.
fn paint_cpu(app: &mut ModelApp, ui: &egui::Ui, painter: &egui::Painter, rect: Rect) {
    let ppp = ui.ctx().pixels_per_point();
    // A window larger than the renderer's limit, or than the largest texture the context takes,
    // is drawn smaller and scaled up.
    let (w, h) = cpu_size((rect.width() * ppp) as usize, (rect.height() * ppp) as usize, ui.ctx().input(|i| i.max_texture_side));
    let size = [w, h];
    let cam = app.cam;
    let (overlay_key, overlay) = app.overlay();
    let symbols_key = app.symbols().0;
    let key = (app.scene().0, symbols_key, overlay_key);
    let fresh = app.viewport.cpu.as_ref().is_some_and(|(_, k, c, s)| *k == key && *c == cam && *s == size);
    // A scene the renderer refused is reported once and not retried until it changes.
    if !fresh && app.viewport.cpu_failed != Some(key.0) {
        let c = match fieldcraft_render::render_layers_unlabelled(&app.scene.1, &[&app.symbols.1, &overlay], &cam, w, h) {
            Ok(c) => c,
            Err(e) => {
                app.viewport.cpu = None;
                app.viewport.cpu_failed = Some(key.0);
                app.set_status(format!("Viewport: {e}"), true);
                return;
            }
        };
        app.viewport.cpu_failed = None;
        let image = egui::ColorImage::from_rgba_unmultiplied([c.w, c.h], &c.rgba);
        let tex = match app.viewport.cpu.take() {
            Some((mut tex, ..)) => {
                tex.set(image, egui::TextureOptions::LINEAR);
                tex
            }
            None => ui.ctx().load_texture("fc_viewport_cpu", image, egui::TextureOptions::LINEAR),
        };
        app.viewport.cpu = Some((tex, key, cam, size));
    }
    if let Some((tex, ..)) = &app.viewport.cpu {
        painter.image(tex.id(), rect, Rect::from_min_max(pos2(0.0, 0.0), pos2(1.0, 1.0)), Color32::WHITE);
    }
}

/// The CPU viewport image's size for a viewport of `w` × `h` pixels: within the renderer's limits
/// and no side above `max_side`, the aspect kept.
fn cpu_size(w: usize, h: usize, max_side: usize) -> (usize, usize) {
    let (w, h) = fieldcraft_render::fit_size(w, h);
    let longest = w.max(h);
    if max_side == 0 || longest <= max_side {
        return (w, h);
    }
    let k = max_side as f64 / longest as f64;
    let fit = |v: usize| ((v as f64 * k).floor() as usize).clamp(1, max_side);
    (fit(w), fit(h))
}

/// The scene's labels (reference point names, seed counts, an axis) beside their points, in the
/// interface's font, over either renderer's image.
fn labels(app: &mut ModelApp, painter: &egui::Painter, t: &Tokens) {
    app.symbols();
    app.scene();
    let overlay = app.overlay().1;
    let labels: Vec<(Vec3, String)> =
        app.scene.1.labels.iter().chain(&app.symbols.1.labels).chain(&overlay.labels).map(|l| (l.p, l.text.clone())).collect();
    let offset = fieldcraft_render::LABEL_OFFSET as f32;
    let k = solidcraft_theme::Tokens::get();
    for (p, text) in labels {
        if let Some(at) = to_screen(app, p) {
            let galley = painter.layout_no_wrap(text, egui::FontId::proportional(k.font_body), t.overlay_text);
            let pad = vec2(k.space_4, k.space_2);
            let r = Rect::from_min_size(at + vec2(offset, -offset - galley.size().y), galley.size()).expand2(pad);
            painter.rect_filled(r, k.radius_sm, t.overlay);
            painter.galley(r.min + pad, galley, t.overlay_text);
        }
    }
}

/// The standard view looking along `d` from outside (the one whose eye side is nearest `d`).
fn view_along(d: Vec3) -> StandardView {
    let mut best = (StandardView::Front, f64::NEG_INFINITY);
    for v in StandardView::ALL.into_iter().filter(|v| *v != StandardView::Iso) {
        let mut c = fieldcraft_render::Camera::default();
        c.set_view(v);
        let score = c.back().dot(d);
        if score > best.1 {
            best = (v, score);
        }
    }
    best.0
}

pub(crate) fn axis_view_rect(rect: Rect) -> Rect {
    Rect::from_center_size(pos2(rect.right() - 68.0, rect.top() + 68.0), Vec2::splat(116.0))
}

/// The orientation gizmo (top right): the kit's view compass, the six signed axes as the camera
/// poses them, as SolidCraft draws it. Clicking a tip looks along it, the house returns to the
/// home view.
fn axis_view(app: &mut ModelApp, ui: &mut egui::Ui, rect: Rect) {
    let area = compass_rect(app, rect);
    if !rect.contains_rect(area) {
        return;
    }
    app.place("axis_view", area);
    let (r, u, b) = app.cam.basis();
    let compass = kit::view_compass::Compass {
        clip: rect,
        centre: area.center(),
        axes: kit::view_compass::ViewAxes { right: [r.x, r.y, r.z], up: [u.x, u.y, u.z], back: [b.x, b.y, b.z] },
        hover: ui.input(|i| i.pointer.hover_pos()).filter(|p| area.contains(*p)),
        orbiting: false,
        snap_hint: false,
        home_label: "Home view".into(),
        turn_around_label: None,
    };
    match kit::view_compass::show(ui, &compass) {
        Some(kit::view_compass::ViewAction::Snap { direction: [x, y, z], .. }) => app.set_view(view_along(Vec3::new(x, y, z))),
        Some(kit::view_compass::ViewAction::Home) => app.home_view(),
        Some(kit::view_compass::ViewAction::TurnAround) | None => {}
    }
}

/// The screen point (points) of a world point in the viewport drawn last frame.
pub fn to_screen(app: &ModelApp, p: Vec3) -> Option<Pos2> {
    let rect = app.viewport.rect?;
    // The projection picking uses ([`ModelApp::projector`]).
    let (x, y, _) = app.cam.to_screen(p, f64::from(rect.width()), f64::from(rect.height()), app.scene.1.radius)?;
    Some(pos2(rect.left() + x as f32, rect.top() + y as f32))
}

#[cfg(test)]
mod tests {
    use super::{click, cpu_size};
    use crate::ModelApp;
    use crate::selection::Mode;

    /// On a results plot a plain click probes and leaves the selection alone (its fill would hide
    /// the contours being probed); Shift still selects, without probing (A4-7). A plain click on
    /// empty space closes the probe.
    #[test]
    fn a_click_on_results_probes_without_selecting() {
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        app.run("results.contour", serde_json::json!({"step": "Load", "field": "von_mises"})).unwrap();
        let rect = egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(800.0, 600.0));
        app.viewport.rect = Some(rect);
        app.fit_view();
        app.pick.filter = crate::selection::Filter::Elements; // the test beam has no geometry faces
        assert!(app.plot().is_some());
        click(&mut app, rect.center(), rect, Mode::Replace);
        assert!(app.probe.is_some(), "probed");
        assert!(app.pick.selection.is_empty(), "nothing selected");
        app.probe = None;
        click(&mut app, rect.center(), rect, Mode::Add);
        assert!(!app.pick.selection.is_empty() && app.probe.is_none(), "Shift selects");
        // A plain click on empty space closes the probe and keeps the selection.
        click(&mut app, rect.center(), rect, Mode::Replace);
        assert!(app.probe.is_some(), "probed again");
        click(&mut app, rect.left_top() + egui::vec2(2.0, 2.0), rect, Mode::Replace);
        assert!(app.probe.is_none(), "a click on empty space closes the probe");
        assert!(!app.pick.selection.is_empty(), "and leaves the selection");
    }

    /// With A drag keeps the navigation it started with off, a left camera drag from empty space
    /// follows the keys as they change: Ctrl makes it an orbit, about the point the drag started
    /// on (not the one under the pointer now), and letting go goes back to the bar's pan.
    #[test]
    fn a_left_camera_drag_follows_the_keys_when_asked() {
        use crate::navigation::{self, NavButton};
        use crate::{BarMode, Drag, NavMode};
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.ui.navigation.nav_drag_keeps_mode = false;
        app.nav = BarMode::Pan;
        let preset = navigation::preset(navigation::DEFAULT_PRESET);
        let p = Some(fieldcraft_render::Vec3::new(1.0, 2.0, 3.0));
        let drag = Drag { button: NavButton::Left, mode: Some(NavMode::Pan), on_model: false, pivot: None, about: p, flip: false, roll: false };
        app.viewport.drag = Some(drag);
        super::follow_keys(&mut app, preset, egui::Modifiers::CTRL, None);
        assert_eq!(app.viewport.drag.map(|d| (d.mode, d.pivot)), Some((Some(NavMode::Orbit), p)));
        super::follow_keys(&mut app, preset, egui::Modifiers::NONE, None);
        assert_eq!(app.viewport.drag.map(|d| (d.mode, d.pivot)), Some((Some(NavMode::Pan), None)));
    }

    /// The Roll and free-orbit keys act on the orbit CATIA's chord makes of a middle drag, which by itself pans.
    #[test]
    fn the_orbit_keys_act_on_an_orbit_a_chord_makes() {
        use crate::navigation::{self, NavButton, OrbitKey};
        use crate::{Drag, NavMode};
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        (app.ui.navigation.roll_key, app.ui.navigation.free_orbit_key) = (OrbitKey::Ctrl, OrbitKey::Alt);
        let preset = navigation::preset("catia");
        let keys = |mods, chorded| {
            let mode = Some(NavMode::Pan);
            let mut drag = Drag { button: NavButton::Middle, mode, on_model: false, pivot: None, about: None, flip: false, roll: false };
            super::orbit_keys(&app, preset, mods, chorded, &mut drag);
            (drag.flip, drag.roll)
        };
        let orbit = Some(NavMode::Orbit);
        assert_eq!(keys(egui::Modifiers::CTRL, orbit), (false, true));
        assert_eq!(keys(egui::Modifiers::ALT, orbit), (true, false));
        assert_eq!(keys(egui::Modifiers::NONE, orbit), (false, false));
        assert_eq!(keys(egui::Modifiers::CTRL, None), (false, false), "a pan has none");
    }

    /// A left drag that starts on the model and follows the keys stays on the model: Ctrl pressed
    /// later doesn't make it the orbit a Ctrl drag from empty space is.
    #[test]
    fn a_left_drag_from_the_model_keeps_its_place_when_ctrl_comes_later() {
        use crate::NavMode;
        use crate::navigation::{self, NavButton};
        let corners = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]];
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("mesh.block", serde_json::json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})).unwrap();
        let rect = egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(800.0, 600.0));
        app.viewport.rect = Some(rect);
        app.set_view(fieldcraft_render::StandardView::Iso);
        app.fit_view();
        assert!(app.surface_point(rect.center()).is_some(), "the block is under the centre");
        app.ui.navigation.nav_drag_keeps_mode = false;
        app.nav = crate::BarMode::Pan;
        let preset = navigation::preset(navigation::DEFAULT_PRESET);
        super::start_drag(&mut app, preset, NavButton::Left, egui::Modifiers::NONE, Some(rect.center()), false);
        assert_eq!(app.viewport.drag.map(|d| (d.mode, d.on_model)), Some((Some(NavMode::Pan), true)));
        super::follow_keys(&mut app, preset, egui::Modifiers::CTRL, None);
        assert_eq!(app.viewport.drag.map(|d| d.mode), Some(Some(NavMode::Pan)), "still the bar's pan");
    }

    /// The CPU viewport never asks for a texture larger than the context takes (#237: a Retina
    /// window 2300 pixels wide on a 2048 limit).
    #[test]
    fn the_cpu_image_fits_the_texture_limit() {
        assert_eq!(cpu_size(2300, 1412, 2048), (2048, 1257));
        assert_eq!(cpu_size(1412, 2300, 2048), (1257, 2048));
        assert_eq!(cpu_size(800, 600, 2048), (800, 600));
        assert_eq!(cpu_size(800, 600, 0), (800, 600));
        let (w, h) = cpu_size(100_000, 3, 2048);
        assert!(w <= 2048 && h >= 1);
    }

    /// With History docked at the top, the view's overlays go below it (and below the top
    /// cards); docked at the bottom, above it.
    #[test]
    fn the_content_keeps_clear_of_history_at_either_dock() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let view = egui::Rect::from_min_max(egui::pos2(0.0, 40.0), egui::pos2(1400.0, 900.0));
        let gap = solidcraft_ui_kit::SHELL_GAP;
        app.shell.clear(crate::shell::HistoryDock::Top);
        app.shell.cards = vec![egui::Rect::from_min_max(egui::pos2(7.0, 47.0), egui::pos2(1393.0, 157.0))];
        app.shell.record_top_dock(egui::Rect::from_min_max(egui::pos2(7.0, 164.0), egui::pos2(1393.0, 204.0)));
        let top = super::beside_card(&app, view);
        assert_eq!((top.top(), top.bottom()), (204.0 + gap, 900.0));
        app.shell.clear(crate::shell::HistoryDock::Bottom);
        app.shell.cards = vec![egui::Rect::from_min_max(egui::pos2(7.0, 47.0), egui::pos2(1393.0, 157.0))];
        app.shell.set_panel_geometry(
            solidcraft_panel_layout::Zone::Bottom,
            egui::Rect::from_min_max(egui::pos2(7.0, 853.0), egui::pos2(1393.0, 893.0)),
            false,
        );
        let bottom = super::beside_card(&app, view);
        assert_eq!((bottom.top(), bottom.bottom()), (157.0 + gap, 853.0 - gap));
    }

    /// A folded side card reserves its header strip, not its column; an open one reserves the column.
    #[test]
    fn a_folded_side_card_keeps_its_strip_but_not_its_column() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let view = egui::Rect::from_min_max(egui::pos2(0.0, 40.0), egui::pos2(1400.0, 900.0));
        let gap = solidcraft_ui_kit::SHELL_GAP;
        let strip = egui::Rect::from_min_size(egui::pos2(1090.0, 165.0), egui::vec2(300.0, 32.0));
        app.shell.clear(crate::shell::HistoryDock::Bottom);
        app.shell.set_panel_geometry(solidcraft_panel_layout::Zone::Right, strip, true);
        let folded = super::beside_card(&app, view);
        assert_eq!((folded.right(), folded.top()), (1400.0, 40.0), "the strip does not lower the shared content");
        let compass = super::compass_rect(&app, folded);
        assert_eq!(compass.top(), strip.bottom() + gap, "the compass goes below the strip over its column");
        assert_eq!(app.shell.covered().count(), 1, "framing still keeps clear of the strip");
        app.shell.clear(crate::shell::HistoryDock::Bottom);
        app.shell.set_panel_geometry(solidcraft_panel_layout::Zone::Right, egui::Rect::from_min_max(strip.min, egui::pos2(1390.0, 880.0)), false);
        let open = super::beside_card(&app, view);
        assert_eq!((open.right(), open.top()), (1090.0 - gap, 40.0));
        // A strip under the right dock's edge: the compass, drawn from the narrowed content, clears it.
        app.shell.clear(crate::shell::HistoryDock::Bottom);
        app.shell.set_panel_geometry(
            solidcraft_panel_layout::Zone::Right,
            egui::Rect::from_min_max(egui::pos2(970.0, 100.0), egui::pos2(1390.0, 880.0)),
            false,
        );
        let narrow = egui::Rect::from_min_max(egui::pos2(0.0, 40.0), egui::pos2(1280.0, 900.0));
        let strip = egui::Rect::from_min_size(egui::pos2(650.0, 165.0), egui::vec2(310.0, 32.0));
        app.shell.set_panel_geometry(solidcraft_panel_layout::Zone::Left, strip, true);
        let content = super::beside_card(&app, narrow);
        assert!(!super::compass_rect(&app, content).intersects(strip));
        // A folded card on the left does not lower the compass's column on the right.
        app.shell.clear(crate::shell::HistoryDock::Bottom);
        app.shell.set_panel_geometry(
            solidcraft_panel_layout::Zone::Left,
            egui::Rect::from_min_size(egui::pos2(7.0, 165.0), egui::vec2(300.0, 32.0)),
            true,
        );
        assert_eq!(super::beside_card(&app, view).top(), 40.0);
    }

    /// A command's line is not toasted while the Activity card shows it; with the card on
    /// another tab it is, and a message of no command always is.
    #[test]
    fn the_toast_does_not_repeat_the_activity_card() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let ctx = egui::Context::default();
        let draw = |app: &mut ModelApp| {
            let raw =
                egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1400.0, 900.0))), ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
            out.textures_delta.clear();
        };
        app.run("model.reference_point.create", serde_json::json!({"name": "RP1", "xyz": [0, 0, 1]})).unwrap();
        draw(&mut app);
        draw(&mut app);
        assert!(app.layout.contains_key("study:event"), "the Activity card shows the command");
        assert!(app.status.is_some() && !app.layout.contains_key("toast"), "its line is not toasted again");
        app.ui.study_tab = crate::study::Tab::History;
        draw(&mut app);
        draw(&mut app);
        assert!(app.layout.contains_key("toast"), "with the card on History the toast says it");
        app.ui.study_tab = crate::study::Tab::Activity;
        app.set_status("Saved", false);
        draw(&mut app);
        assert!(app.layout.contains_key("toast"), "a message of no command is toasted");
    }

    /// A status message is the kit's toast in the view, above the navigation bar: information goes
    /// after six seconds, an error stays until its × is clicked.
    #[test]
    fn status_messages_are_a_toast_that_information_leaves_and_an_error_keeps() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let ctx = egui::Context::default();
        let draw = |app: &mut ModelApp, events: Vec<egui::Event>| {
            let raw = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1400.0, 900.0))),
                events,
                ..Default::default()
            };
            let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
            out.textures_delta.clear();
        };
        app.now = 10.0;
        app.set_status("Saved", false);
        draw(&mut app, vec![]);
        let toast = app.layout.get("toast").copied().expect("the toast");
        let view = app.layout.get("viewport").copied().unwrap_or(egui::Rect::NOTHING);
        assert!(toast.bottom() < crate::navigation::bar_rect(view, super::beside_card(&app, view)).top(), "{toast:?}");
        app.now = 16.5;
        draw(&mut app, vec![]);
        assert!(app.status.is_none() && !app.layout.contains_key("toast"), "information goes");
        app.set_status("No such node", true);
        app.now = 100.0;
        draw(&mut app, vec![]);
        assert!(app.status.is_some() && app.layout.contains_key("toast"), "an error stays");
        let close = solidcraft_ui_registry::handle_at("toast:status:close").expect("its ×");
        let press = |pressed| egui::Event::PointerButton { pos: close, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        draw(&mut app, vec![egui::Event::PointerMoved(close)]);
        draw(&mut app, vec![press(true)]);
        draw(&mut app, vec![press(false)]);
        assert!(app.status.is_none(), "the × dismisses it");
    }
}
