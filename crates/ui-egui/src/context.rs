//! The command form in the left column (`app.dialog`) plus Inspector content helpers hosted
//! inside `panel_runtime`. A command that cannot run yet (`app.refused`) is a toast over the view
//! (`viewport::status_toast`), not a card.
//!
//! Persistent contextual panels (`inspector` showing `reply`, `selected`, `selected_seed`,
//! `selected_mesh`; `results` showing plot controls) live in `panel_runtime`'s `Zone::Right`
//! (`panels::PanelHost`). While a transient card is open it takes the browser's place: the
//! browser leaves the left column ([`takes_left_column`]) and the cards fill it, from under the
//! ribbon to above the bottom dock; the view's content starts beside them.

use egui::{Rect, RichText, Vec2, pos2};
use serde_json::Value;

use crate::browser::Def;
use crate::theme::Tokens;
use crate::{ModelApp, selection};
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

/// The Inspector card's width.
pub const WIDTH: f32 = 310.0;

/// The left column's width while a form stands in it (the approved "Where a form opens" screen).
pub const FORM_WIDTH: f32 = 280.0;

/// A form card docked in the left column at `bounds`: the kit's card frame on an area of exactly
/// [`FORM_WIDTH`], as tall as the column. An egui window would take its contents' width (a
/// non-resizable window sizes to them), so a row laid out wide on the first frame kept the card
/// wide; here the contents get the card's width and wrap or elide inside it.
pub(crate) fn docked_card<R>(
    ctx: &egui::Context,
    card: &kit::Panel<'_>,
    id: egui::Id,
    bounds: Rect,
    body: impl FnOnce(&mut egui::Ui) -> R,
) -> Option<egui::InnerResponse<R>> {
    let frame = card.positioned_frame(ctx);
    let inner = (Vec2::new(FORM_WIDTH, bounds.height()) - frame.total_margin().sum()).max(Vec2::ZERO);
    let area = kit::Container::new(ctx, kit::Surface::Panel).area(id).order(egui::Order::Middle).fixed_pos(bounds.min).constrain(false);
    Some(area.show(ctx, |ui| {
        frame
            .show(ui, |ui| {
                // Its width and height are the column's.
                ui.set_min_width(inner.x);
                ui.set_max_size(inner);
                body(ui)
            })
            .inner
    }))
}

/// The form card's region in `ui.inspect`'s layout.
pub(crate) const FORM: &str = "context:form";

/// Clear stale form and feature-graph hover highlights before panels draw (Step 1 of `ModelApp::shell`).
pub(crate) fn clear_stale_hover(app: &mut ModelApp) {
    if app.dialog.is_none() && app.pick.form_hover {
        app.pick.form_hover = false;
        app.set_hover(None);
    }
    if app.reply.as_ref().is_none_or(|r| r.command != "geometry.features") {
        app.set_feature_hover(Vec::new());
    }
}

/// Whether the persistent `inspector` panel currently has an active item to display.
pub(crate) fn inspector_active(app: &ModelApp) -> bool {
    inspector_top(app).is_some()
}

/// Dynamic `(icon, title)` heading for the active `inspector` item, if any.
pub(crate) fn inspector_heading(app: &ModelApp) -> Option<(String, String)> {
    Some(inspector_top(app)?.heading(app))
}

/// Legacy `app.place(...)` key for the active `inspector` item, if any.
pub(crate) fn inspector_region_key(app: &ModelApp) -> Option<&'static str> {
    Some(inspector_top(app)?.key())
}

/// Clear only the highest-precedence active `inspector` item (`reply` -> `selected` -> `selected_seed`
/// -> `selected_mesh`) without displacing lower items.
pub(crate) fn clear_inspector_top(app: &mut ModelApp) {
    match inspector_top(app) {
        Some(Info::Reply) => app.reply = None,
        Some(Info::Properties(..)) => app.select_definition(None),
        Some(Info::Seed(_)) => app.selected_seed = None,
        Some(Info::Mesh) => app.selected_mesh = false,
        Some(Info::Part(_)) => app.clear_selection(),
        None => {}
    }
}

/// Highest-precedence persistent inspector item, matching `opened` displacement precedence.
fn inspector_top(app: &ModelApp) -> Option<Info> {
    if app.reply.is_some() {
        return Some(Info::Reply);
    }
    inspector_selection(app)
}

/// Active browser selection item (`selected` -> `selected_seed` -> `selected_mesh`), if any.
fn inspector_selection(app: &ModelApp) -> Option<Info> {
    if let Some((kind, name)) = &app.selected
        && crate::browser::definition_exists(&app.session.model, *kind, name)
    {
        return Some(Info::Properties(*kind, name.clone()));
    }
    if let Some(edge) = app.selected_seed.clone().filter(|e| app.seed(e).is_some()) {
        return Some(Info::Seed(edge));
    }
    if app.selected_mesh {
        return Some(Info::Mesh);
    }
    part_card(app).map(Info::Part)
}

/// The Selection card of the part, instance or assembly whose bodies are exactly the view's
/// selection, if any.
fn part_card(app: &ModelApp) -> Option<crate::parts::Card> {
    let selected = crate::browser::selected_bodies(app);
    if selected.is_empty() {
        return None;
    }
    let parts = crate::browser::parts_of(app);
    let node = crate::parts::selected_node(&parts, &selected)?;
    Some(crate::parts::card(node, &app.session.model, app.session.units()))
}

/// Secondary persistent inspector item shown beneath a report when Results is not open (for
/// example, clicking Show on a Check Model row keeps the report open and shows the selected
/// definition's properties beneath it).
fn inspector_secondary(app: &ModelApp) -> Option<Info> {
    if app.reply.is_some() && !crate::results::panel_active(app) { inspector_selection(app) } else { None }
}

/// Whether the persistent `inspector` panel currently splits into a primary report and secondary
/// selection view.
pub(crate) fn inspector_has_secondary(app: &ModelApp) -> bool {
    inspector_secondary(app).is_some()
}

/// Inner body margin inside `panel_runtime`'s `ContentSlot::Body`, accounting for the host's
/// `space_4` horizontal and `space_2` vertical slot insets (plus `kit::Panel::feature`'s 1 pt
/// stroke) so content aligns with command forms.
pub(crate) fn panel_body_margin(k: &solidcraft_theme::Tokens) -> egui::Margin {
    egui::Margin::symmetric((k.space_12 - k.space_4 + 1.0).max(0.0) as i8, (k.space_12 - k.space_2).max(0.0) as i8)
}

/// Render the active `inspector` panel body inside `panel_runtime`, stacking a secondary
/// selection card beneath an active report when Results is not open.
/// The Inspector card's body: one item, or the top item over a second one. Returns the height one
/// item's content took, which the card follows; `None` for two items, which share the card's
/// registered height.
pub(crate) fn inspector_body(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens, outer: Rect, preview_geometry: bool) -> Option<f32> {
    let item = inspector_top(app)?;
    let k = solidcraft_theme::Tokens::get();
    let margin = panel_body_margin(&k);
    let secondary = inspector_secondary(app);
    let avail = ui.available_rect_before_wrap();
    let header_h = kit::header_height();
    if let Some(second) = secondary
        && avail.height() >= 2.0 * header_h + 1.0
    {
        let top_h = (avail.height() * 0.55).min(avail.height() - header_h - 1.0).max(header_h);
        let split_y = avail.top() + top_h;
        let top_rect = Rect::from_min_max(avail.min, pos2(avail.right(), split_y));
        let bottom_rect = Rect::from_min_max(pos2(avail.left(), split_y + 1.0), avail.max);
        let mut top_ui = ui.new_child(egui::UiBuilder::new().id_salt(("fc_insp_primary", item.key())).max_rect(top_rect));
        top_ui.set_clip_rect(top_rect.intersect(ui.clip_rect()));
        egui::ScrollArea::vertical().id_salt(item.key()).min_scrolled_height(0.0).auto_shrink([false, false]).show(&mut top_ui, |ui| {
            egui::Frame::NONE.inner_margin(margin).show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = k.form_gap_y;
                body(app, ui, t, &item);
            });
        });
        k.secondary_hline(ui.painter(), avail.x_range(), split_y, k.dialog_rule);
        let mut bottom_ui = ui.new_child(egui::UiBuilder::new().id_salt(("fc_insp_secondary", second.key())).max_rect(bottom_rect));
        bottom_ui.set_clip_rect(bottom_rect.intersect(ui.clip_rect()));
        bottom_ui.spacing_mut().item_spacing.y = 0.0;
        let (icon, title) = second.heading(app);
        let mut closed = false;
        kit::panel::header(&mut bottom_ui, &icon, &title, || closed = true);
        egui::ScrollArea::vertical().id_salt(second.key()).min_scrolled_height(0.0).auto_shrink([false, false]).show(&mut bottom_ui, |ui| {
            egui::Frame::NONE.inner_margin(margin).show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = k.form_gap_y;
                body(app, ui, t, &second);
            });
        });
        if closed {
            close(app, &second);
        }
        if !preview_geometry {
            let top_outer = Rect::from_min_max(outer.min, pos2(outer.right(), split_y));
            let bottom_outer = Rect::from_min_max(pos2(outer.left(), split_y), outer.max);
            app.place(item.key(), top_outer);
            app.place(second.key(), bottom_outer);
        }
        return None;
    }
    if !preview_geometry {
        app.place(item.key(), outer);
    }
    let salt = item.key();
    let shown = egui::ScrollArea::vertical().id_salt(salt).min_scrolled_height(0.0).auto_shrink([false, false]).show(ui, |ui| {
        egui::Frame::NONE.inner_margin(margin).show(ui, |ui| {
            ui.spacing_mut().item_spacing.y = k.form_gap_y;
            body(app, ui, t, &item);
        });
    });
    Some(shown.content_size.y)
}

/// Whether there is a form or a persistent inspector item active.
pub fn has_context(app: &mut ModelApp) -> bool {
    app.dialog.is_some() || inspector_active(app) || app.plot().is_some()
}

/// The Inspector's card contents.
enum Info {
    Reply,
    /// The definition selected in the browser.
    Properties(Def, String),
    Seed(fieldcraft_model::GeometryRef),
    Mesh,
    /// The part whose bodies are the view's selection.
    Part(crate::parts::Card),
}

impl Info {
    fn key(&self) -> &'static str {
        match self {
            Info::Reply => "context:reply",
            Info::Properties(..) => "context:properties",
            Info::Seed(_) => "context:seed",
            Info::Mesh => "context:mesh",
            Info::Part(_) => "context:part",
        }
    }

    /// Its header's icon and title.
    fn heading(&self, app: &ModelApp) -> (String, String) {
        match self {
            Info::Reply => app.reply.as_ref().map(|r| (r.command.clone(), r.label.clone())).unwrap_or_default(),
            // The name leads: a header too narrow for both cuts the kind, which its icon also says.
            Info::Properties(kind, name) => (kind.icon().to_string(), format!("{name} · {}", kind.label().to_lowercase())),
            Info::Seed(_) => ("mesh.seed.edge".into(), "Seed".into()),
            Info::Mesh => ("mesh.tet.generate".into(), "Mesh".into()),
            Info::Part(card) => ("assembly.instance".into(), card.title.clone()),
        }
    }
}

/// What opened a card for the first place.
pub(crate) enum Opened {
    /// A command's form, or the card saying what a command misses to run.
    Form,
    /// A command's reply.
    Reply,
    /// A definition, seed or mesh selected in the browser.
    Selection,
}

/// The newest card leads, so the card it displaces closes, not hidden behind it (review2 of
/// pr/ux-right-cards): a form closes the reply; a reply closes the "not yet" card; a selection
/// closes both. A form is never displaced, so its typed fields stay: a reply takes the `inspector`
/// slot beside it, and a selection feeds its Target row.
pub(crate) fn opened(app: &mut ModelApp, what: Opened) {
    match what {
        Opened::Form => app.reply = None,
        Opened::Reply => app.refused = None,
        Opened::Selection => {
            app.reply = None;
            app.refused = None;
        }
    }
}

/// Select definition `selected` (or with `None` deselect it) and nothing else: no card opens or
/// closes. A browser click does this after [`opened`]; a card's own row does only this, so the
/// card stays open with its other rows.
pub(crate) fn mark_selected(app: &mut ModelApp, selected: Option<(Def, String)>) {
    if selected.is_some() {
        app.selected_seed = None;
        app.selected_mesh = false;
    }
    app.selected = selected;
}

/// The form's primary button, named after the action: Create for `*.create`, Apply when editing a
/// step or running `*.edit`, Run otherwise.
pub(crate) fn action_label(command: &str, editing: bool) -> &'static str {
    if editing || command.ends_with(".edit") {
        "Apply"
    } else if command == "mesh.size.global" {
        "Set"
    } else if command == crate::material_form::LIBRARY {
        "Add"
    } else if command.ends_with(".create") {
        "Create"
    } else {
        "Run"
    }
}

/// Whether a form is open: it stands in the left column and the browser gives it its place.
pub(crate) fn takes_left_column(app: &ModelApp) -> bool {
    app.dialog.is_some()
}

/// Whether the open form takes the view's selection (a set's members, picks that flow into its
/// parameters, a point's Target row): the Select bar slims to one line while it is open.
pub(crate) fn form_picks(app: &ModelApp) -> bool {
    app.dialog.as_ref().is_some_and(|d| selection::target(d.command, &serde_json::from_str(&d.text).unwrap_or(Value::Null)).is_some())
}

/// The open form's title: its command's label, or `Edit <label> (Step n)` when it edits a History
/// step.
pub(crate) fn form_title(d: &crate::ParamsDialog) -> Option<String> {
    let label = fieldcraft_engine::find_command(d.command)?.label;
    Some(match d.edit_index {
        Some(index) => format!("Edit {} (Step {})", label.trim_start_matches("Edit "), index + 1),
        None => label.to_string(),
    })
}

/// The left column the transient cards fill in the panel space `space`: [`FORM_WIDTH`] wide, a
/// shell `gap` in from its left and top, down to its bottom (the kit's card ends a gap above).
fn form_column(space: Rect, gap: f32) -> Rect {
    let min = pos2(space.left() + gap, space.top() + gap).min(space.max);
    Rect::from_min_max(min, pos2(kit::within(min.x + FORM_WIDTH, min.x, space.right()), space.bottom()))
}

/// Draw the open form (`app.dialog`) in the left column in Step 4 of `ModelApp::shell`; the
/// browser has left it this frame ([`takes_left_column`]). The form fills the column with its
/// buttons at its foot, and the view's content starts beside the column.
pub fn panel(app: &mut ModelApp, ui: &mut egui::Ui) {
    clear_stale_hover(app);
    if app.dialog.is_none() {
        return;
    }
    let t = Tokens::get(app.ui.dark);
    let ctx = ui.ctx().clone();
    let gap = kit::Container::new(&ctx, kit::Surface::Panel).gap();
    let space = app.shell.panel_space(ui.available_rect_before_wrap());
    let mut column = form_column(space, gap);
    // The cards start below a short side card (a folded strip) they would stand over.
    column.min.y = kit::within(app.shell.below_short(column, column.top(), gap), column.top(), column.bottom());
    app.shell.record_form_column(Rect::from_min_max(column.min, pos2(column.right(), column.bottom() - gap)));
    if let Some(rect) = form(app, ui, &t, column, column.left_top()) {
        app.place(FORM, rect);
        app.shell.add_transient(rect);
        app.place("context", rect);
    }
    // A card closed this frame: the browser takes the column back on the next one.
    if !takes_left_column(app) {
        ctx.request_repaint();
    }
}

/// The width inside a card's border and body margins, where a form's fields are laid out (the
/// tests draw fields at it). Fields wider than this would widen the card past [`FORM_WIDTH`].
pub(crate) fn inner_width() -> f32 {
    let t = solidcraft_theme::Tokens::get();
    FORM_WIDTH - 2.0 * (t.space_12 + t.primary_border(t.dialog_border).width)
}

/// A card's body.
fn body(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens, card: &Info) {
    match card {
        Info::Properties(kind, name) => {
            if let Some(rows) = property_rows(app, *kind, name) {
                properties(app, ui, *kind, name, &rows);
            }
        }
        Info::Seed(edge) => seed_card(app, ui, edge.clone()),
        Info::Mesh => mesh_card(app, ui, t),
        Info::Part(card) => {
            let rows: Vec<(String, String)> = card.rows.iter().map(|(name, value)| ((*name).to_string(), value.clone())).collect();
            property_grid(ui, "fc_part_card", &rows);
        }
        Info::Reply => crate::reply::show(app, ui, t),
    }
}

/// The tuning fields command `id`'s form folds under Advanced (a mesher's and Midsurface's are
/// their own): the check's fractions, the tessellation's tolerance and weld, the histogram's bins,
/// a relaxation's reach and passes, and of a solve on a grid everything but what it solves,
/// whether it finds the bonds, its cell size and its adaptive rounds.
fn tuning(id: &str) -> &'static [&'static str] {
    match id {
        crate::reply::GRID_SOLVE => {
            &["degree", "basis", "refine", "settle", "gaps", "gap_levels", "solver", "tolerance", "at", "max_dofs", "max_factor_entries", "threads"]
        }
        "geometry.check" => &["short_edge", "small_face", "sliver", "gap", "parallel_angle"],
        "mesh.surface.check" => &["tolerance", "weld", "weld_distance", "feature_angle"],
        "geometry.tessellate" => &["tolerance"],
        "mesh.quality" | "mesh.verify" => &["bins"],
        "mesh.node.relax" => &["below", "reach", "guards", "iterations", "falloff"],
        _ => &[],
    }
}

/// What the Global Size form says under its field.
const GLOBAL_SIZE_NOTE: &str = "Every mesher starts from this size. Edge seeds and local sizes refine it where they are; a size given to a mesher in a script still wins for its run.";

/// `out` with what another part of the same form did (`more`).
fn merge(out: &mut crate::form::Outcome, more: crate::form::Outcome) {
    out.changed |= more.changed;
    out.invalid += more.invalid;
    out.create = out.create.take().or(more.create);
    out.browse = out.browse.take().or(more.browse);
    out.hover_body = out.hover_body.take().or(more.hover_body);
    out.touched.extend(more.touched);
}

/// What a card's close button does.
fn close(app: &mut ModelApp, card: &Info) {
    match card {
        Info::Properties(..) => app.select_definition(None),
        Info::Seed(_) => app.selected_seed = None,
        Info::Mesh => app.selected_mesh = false,
        Info::Part(_) => app.clear_selection(),
        Info::Reply => app.reply = None,
    }
}

/// The open command's form, the kit's feature card with its top right corner at `anchor`, held to
/// `bounds`: its header; typed fields drawn from its schema, each with its help on hover, and what
/// is missing or wrong as the kit's status lines; then OK and Cancel pinned under the fields (or
/// in the header, by the kit's Dialog buttons preference). Never JSON, never the command's id: the
/// parameters' JSON is for scripts, MCP and the control channel. OK runs it; while a job runs (this form's mesher, a solve) OK
/// waits for it and the card shows it as its compute status.
/// A command that applies to part of the model (seeds, local sizes, cells, a boundary condition,
/// a load, a section, a coupling) takes the view's picks as they are made: the card shows them in
/// a picked box with Clear, and Run waits with a plain hint until it has them. A point (reference
/// or datum) is placed at the picks by its Target row's button. Returns where it was drawn.
fn form(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens, bounds: Rect, anchor: egui::Pos2) -> Option<Rect> {
    if app.dialog.as_ref().is_some_and(|d| crate::set_form::is_set_form(d.command)) {
        return crate::set_form::show(app, ui, t, bounds, anchor);
    }
    // The picked box's lines, for a form the picks flow into.
    let picked_lines = (!app.pick.selection.is_empty()).then(|| crate::set_form::picked_lines(app));
    let mut clear_picks = false;
    // A mesher on the ribbon: the size it will use, from Seed › Global Size.
    let size_line = app.dialog.as_ref().is_some_and(|d| crate::mesher_form::is_mesher(d.command)).then(|| crate::mesher_form::size_line(app));
    let mut open_global = false;
    let running = app.busy().map(str::to_string);
    let relax_note = app.relax_note().or_else(|| app.node_move_note());
    let fluid_note = app.fluid_note();
    let contact_linear_steps = app.contact_linear_steps();
    let units = app.session.units().clone();
    // Escape closes an open menu or the command search, not the form under it.
    let escape_elsewhere = app.ui.menu.is_some() || app.ui.palette;
    // The nodes, elements and element faces picked in the viewport, for Use selection.
    let mut picked = crate::form::Picked::default();
    for item in app.pick.selection.items() {
        match item {
            selection::Item::Node(n) => picked.nodes.push(u64::from(*n)),
            selection::Item::Element(e) => picked.elements.push(u64::from(*e)),
            selection::Item::Face(f) => picked.faces.push((u64::from(f.element), u64::from(f.face))),
            _ => {}
        }
    }
    let can_save = app.has_save_picker();
    let can_open = app.has_open_picker();
    let mut browse = false;
    // The Hex form: what each method would use, looked up once per model and form state.
    let hex = app.dialog.as_ref().is_some_and(|d| d.command == "mesh.hex.generate");
    let detected = if hex { app.hex_detect() } else { None };
    let seeded = if hex { app.seeded_edges() } else { Vec::new() };
    // The Midsurface form: the walls of its solid, looked up once per model and form state.
    let mid = app.dialog.as_ref().is_some_and(|d| d.command == crate::midsurface_form::COMMAND);
    let proposed = if mid { app.midsurface_proposal() } else { None };
    // Forms that show picked faces name them in words.
    let named = app.dialog.as_ref().is_some_and(|d| {
        matches!(
            d.command,
            "geometry.faces.merge" | "geometry.face.split" | "geometry.face.absorb" | "geometry.datum.point" | "geometry.datum.point.edit"
        )
    });
    let words = if hex || mid || named { app.face_words() } else { std::sync::Arc::default() };
    // A datum point's pick in words, as the hover label says it (by its name before it is drawn).
    let at_words = app
        .dialog
        .as_ref()
        .and_then(|d| serde_json::from_str::<Value>(&d.text).ok())
        .and_then(|p| crate::pick_form::picked_at(p.as_object()?))
        .map(|g| (app.place_words(&g).unwrap_or_else(|| g.entity.name().unwrap_or_default().to_string()), g));
    let surfaces = !app.session.surfaces.is_empty();
    let warm = t.warm;
    let mut show_uncovered = false;
    let active_slot = app.hex_slot();
    let refusal = app.hex_refusal();
    let mut chosen_slot = None;
    let mut start_tool: Option<&'static str> = None;
    let mut material_side: Option<&'static str> = None;
    let session = &app.session;
    let selection = &app.pick.selection;
    // The set Use selection will make on OK is offered with the others.
    let pending = app.dialog.as_ref().and_then(|d| d.pending_set.as_ref()).and_then(|s| s.get("name")).and_then(Value::as_str).map(str::to_string);
    let d = app.dialog.as_mut()?;
    let Some(spec) = fieldcraft_engine::find_command(d.command) else {
        app.dialog = None;
        return None;
    };
    let spec_id = spec.id;
    let browse_path = match spec_id {
        "deck.read" => Some(can_open),
        "mesh.export.vol" => Some(can_save),
        _ => None,
    };
    // The form's widgets are its own, keyed by this opening: the keyboard focus and typed text of
    // the form it replaces (egui drops focus from a widget no longer drawn) never land here.
    let form_id = egui::Id::unique(("fc_form", spec.id, d.opening));
    let drawn_text = d.text.clone();
    let params = serde_json::from_str::<Value>(&drawn_text).unwrap_or(Value::Null);
    // What is missing or wrong, by the fields' labels: OK waits for it.
    let problems = match (spec.form, params.as_object()) {
        (Some(fields), Some(obj)) => crate::form::messages(fields, obj),
        _ => Vec::new(),
    };
    let target = selection::target(spec.id, &params);
    let no_params = serde_json::Map::new();
    let given = params.as_object().unwrap_or(&no_params);
    let by_size = crate::pick_form::by_size(ui, form_id, spec.form.unwrap_or(&[]), given);
    let mut hidden = crate::pick_form::hidden(spec.id, target, given);
    if size_line.is_some() {
        hidden.extend(crate::mesher_form::hidden_main(spec.form.unwrap_or(&[])));
    }
    if mid {
        hidden.extend(crate::midsurface_form::hidden_main());
    }
    if spec.id == crate::material_form::LIBRARY {
        hidden.push("entry");
    }
    let tuned = tuning(spec.id);
    hidden.extend(tuned);
    if no_amplitude(&app.session.model, spec.id, given) {
        hidden.push("amplitude");
    }
    let chosen = crate::pick_form::chosen(spec.id, given);
    let hex_card = hex.then(|| {
        crate::mesher_form::hex_card(detected.as_deref(), given, &units, &words, &seeded, size_line.as_ref().and_then(|l| l.each.as_deref()))
    });
    let mid_card = mid.then(|| crate::midsurface_form::card(proposed.as_deref(), given, &units, &words));
    // Run waits for the picks with a plain hint; the fields the card draws itself say nothing.
    let waits = crate::pick_form::waits(spec.id, target, given, by_size)
        .or_else(|| crate::material_form::waits(spec.id, given))
        .or_else(|| size_line.as_ref().and_then(|_| crate::mesher_form::waits(given)))
        .or_else(|| hex_card.as_ref().and_then(|c| c.waits))
        .or_else(|| mid_card.as_ref().filter(|_| proposed.is_some()).and_then(|c| c.waits))
        .map(str::to_string)
        .or_else(|| spec.form.and_then(|fields| crate::form::one_of_waits(ui, form_id, fields, given)));
    let others =
        problems.iter().filter(|(path, _)| !crate::pick_form::said_by_card(path, &hidden)).map(|(_, m)| m.as_str()).collect::<Vec<_>>().join("\n");
    let missing = waits.as_deref().into_iter().chain((!others.is_empty()).then_some(others.as_str())).collect::<Vec<_>>().join("\n");
    let picks_shown = matches!(
        target,
        Some(
            selection::Target::Edges
                | selection::Target::Faces
                | selection::Target::Bodies
                | selection::Target::ExtrudeFaces
                | selection::Target::Set
                | selection::Target::TargetSet
        )
    );
    let divides = crate::pick_form::divides(spec.id);
    let (mut invalid, mut create, mut hover_body, mut switch_step) = (0, None, None, None);
    let ctx = ui.ctx().clone();
    let side = kit::frame::Side::Left;
    let frame = kit::Panel::feature_frame(&ctx, kit::LayoutMode::current(&ctx), side);
    // The card keeps its id across openings; its fields are keyed by `form_id`.
    let editing = d.edit_index.is_some();
    let title = form_title(d).unwrap_or_default();
    // The card fills the column (its body takes the room above the buttons); a longer form scrolls its
    // body above the buttons.
    // Run says what it makes when the form knows ("Mesh 192 hexes").
    let run_label =
        hex_card.as_ref().and_then(|c| c.run_label.clone()).or_else(|| mid_card.as_ref().and_then(|c| c.run_label.clone())).filter(|_| !editing);
    let card = kit::Panel::new(&title, egui::Id::unique(FORM), anchor, bounds, side, frame)
        .width(FORM_WIDTH)
        .body_height(Some(bounds.height()))
        .actions(run_label.as_deref().unwrap_or(action_label(spec.id, editing)), "Cancel");
    let heading =
        kit::FeatureOptions { icon: form_icon(spec.id, given), title: &title, drag_key: "", moved: Vec2::ZERO, docked: anchor, apply_label: None };
    let mut out = (false, kit::Action::None);
    let mut attempted = false;
    let shown = docked_card(&ctx, &card, egui::Id::unique(FORM), bounds, |ui| {
        out = card.feature(ui, heading, false, missing.is_empty(), |ui| {
            // The rows lay out within the card's width: a wide row wraps or elides, never widens it.
            ui.set_max_width(inner_width());
            // A point goes where the view's picks are, as they are made.
            if let Some(point @ (selection::Target::Position | selection::Target::DatumPoint)) = target {
                let hint = if point == selection::Target::Position {
                    "Click a vertex, a node, a hole's faces or rim, or faces and edges for their centre."
                } else {
                    "Click a vertex, an edge (its midpoint), a face (its centre) or a hole's rim."
                };
                kit::status_line(ui, hint, kit::StatusTone::Dim);
            }
            // The typed fields edit the parameters' object (every command has a form, and the form
            // and the control channel only ever store an object).
            match (spec.form, params.as_object().cloned()) {
                (Some(fields), Some(mut obj)) => {
                    // A one-of choice is a row of options, then the picks, then the fields.
                    let mut rows_changed = false;
                    if !editing {
                        material_side = crate::material_form::source_row(ui, spec_id);
                    }
                    if spec_id == crate::material_form::LIBRARY {
                        rows_changed |= crate::material_form::browser(ui, form_id, &units, &mut obj);
                    }
                    if spec_id == "mesh.size.set" {
                        rows_changed |= crate::pick_form::region_row(ui, &mut obj);
                    }
                    if spec_id == "geometry.face.absorb" {
                        rows_changed |= crate::pick_form::absorb_row(ui, &mut obj);
                    }
                    if spec_id == "mesh.surface.check" && surfaces {
                        rows_changed |= crate::pick_form::surface_row(ui, &mut obj);
                    }
                    // What the picks put in a one-pick form, in words, with Clear.
                    let word = |body: &str, face: &str| words.get(&(body.to_string(), face.to_string())).cloned().unwrap_or_else(|| face.to_string());
                    if target == Some(selection::Target::Face) {
                        let face = obj.get("face").and_then(|f| Some((f.get("body")?.as_str()?.to_string(), f.get("face")?.as_str()?.to_string())));
                        let absorb = spec_id == "geometry.face.absorb";
                        let (value, note) = match &face {
                            Some((b, f)) => {
                                let into = obj.get("into").and_then(Value::as_str).map(|i| format!("into {}", word(b, i)));
                                let note = match (absorb, into) {
                                    (true, Some(into)) => into,
                                    (true, None) => "into the neighbour sharing the longest edges; click a neighbour to choose".into(),
                                    (false, _) => format!("on {b}"),
                                };
                                (word(b, f), Some(note))
                            }
                            None => ("Not picked".to_string(), Some("Click the face in the view".to_string())),
                        };
                        if crate::pick_form::held_box(ui, "Face", &value, note.as_deref(), face.is_some(), "form:face") {
                            rows_changed |= obj.remove("face").is_some() | obj.remove("into").is_some();
                            clear_picks = true;
                        }
                    }
                    if target == Some(selection::Target::Body) && spec_id != crate::midsurface_form::COMMAND {
                        let body = obj.get("body").and_then(Value::as_str).filter(|b| !b.is_empty());
                        let note = if body.is_some() { "Click another body to change" } else { "Click the body in the view" };
                        crate::pick_form::held_box(ui, "Body", body.unwrap_or("Not picked"), Some(note), false, "form:body");
                    }
                    if let Some((at, g)) = &at_words {
                        let at = if matches!(g.entity, fieldcraft_model::Entity::Face(_)) { format!("Centre of {at}") } else { at.clone() };
                        if crate::pick_form::held_box(ui, "At", &at, Some(&format!("on {}", g.body)), true, "form:at") {
                            obj.insert("by".into(), serde_json::json!({"type": "coordinates"}));
                            rows_changed = true;
                            clear_picks = true;
                        }
                    }
                    if size_line.is_some() {
                        rows_changed |= crate::mesher_form::bodies_row(ui, &mut obj);
                        // The mesher meshes at the global size: a size from an earlier run would win.
                        rows_changed |= obj.remove("size").is_some();
                    }
                    if let Some(card) = &mid_card {
                        let body = obj.get("body").and_then(Value::as_str).filter(|b| !b.is_empty());
                        let clicks = crate::midsurface_form::boxes(ui, card, body, form_id, t.accent_ink, warm);
                        if let Some(i) = clicks.toggled {
                            crate::midsurface_form::toggle(card, i, &mut obj);
                            rows_changed = true;
                        }
                        show_uncovered = clicks.show_uncovered;
                    }
                    if picks_shown && let Some(lines) = &picked_lines {
                        clear_picks |= crate::set_form::picked_frame(ui, lines, "form:picked");
                    }
                    if size_line.is_some() {
                        rows_changed |= crate::mesher_form::order_row(ui, fields, &mut obj);
                    }
                    let refused = d.refused.as_ref().map(|(k, p)| (k.as_str(), p.as_str()));
                    let step = obj.get("step").and_then(Value::as_str);
                    let field_choices = (spec.id == "results.contour")
                        .then(|| fieldcraft_engine::results::Field::form_choices(session, step))
                        .flatten()
                        .map(|(ids, _)| ids.into_iter().map(String::from).collect::<Vec<_>>());
                    ui.data_mut(|d| {
                        let id = egui::Id::unique(crate::form::FIELD_CHOICES);
                        match field_choices {
                            Some(ids) => {
                                d.insert_temp(id, ids);
                            }
                            None => {
                                d.remove::<Vec<String>>(id);
                            }
                        }
                    });
                    let cx = crate::form::Context {
                        units: &units,
                        names: &|c| {
                            let mut names = session.names(c);
                            if c == fieldcraft_engine::schema::Collection::Set
                                && let Some(p) = &pending
                                && !names.contains(p)
                            {
                                names.push(p.clone());
                            }
                            names
                        },
                        salt: form_id,
                        touched: &d.touched,
                        attempted: d.attempted,
                        refused,
                        problems: &problems,
                        picked: picked.clone(),
                        selection: Some(selection),
                        browse_path,
                        allow_create: !editing,
                        hidden: &hidden,
                        chosen: &chosen,
                    };
                    // An edge seed's Constraint row sits between its division and its bias.
                    let (first, rest) = match fields.iter().position(|f| f.key == "bias").filter(|_| divides) {
                        Some(i) => fields.split_at(i),
                        None => (fields, &[][..]),
                    };
                    let mut out = crate::form::show(ui, t, &cx, first, &mut obj);
                    if divides {
                        rows_changed |= crate::pick_form::constraint_row(ui, fields, &mut obj);
                    }
                    if !rest.is_empty() {
                        merge(&mut out, crate::form::show(ui, t, &cx, rest, &mut obj));
                    }
                    if hex {
                        rows_changed |= crate::mesher_form::method_changed(&mut obj, crate::mesher_form::chosen(given));
                    }
                    // The Hex form's method: what it uses, under the Method row; Mapped's Shape row
                    // first, with a sphere's ratio under Sphere.
                    if let Some(card) = &hex_card {
                        if let Some((sphere, picked)) = crate::mesher_form::shape_row(ui, card, form_id) {
                            if picked && !sphere {
                                rows_changed |= obj.remove("sphere_cube_ratio").is_some();
                            }
                            if sphere {
                                let ratio: Vec<&str> = fields.iter().map(|f| f.key).filter(|k| *k != "sphere_cube_ratio").collect();
                                let cx = crate::form::Context { hidden: &ratio, picked: cx.picked.clone(), ..cx };
                                merge(&mut out, crate::form::show(ui, t, &cx, fields, &mut obj));
                            }
                        }
                        let clicks = crate::mesher_form::hex_boxes(ui, card, active_slot, refusal.as_ref(), t.accent, t.accent_ink);
                        chosen_slot = clicks.slot.or(chosen_slot);
                        start_tool = clicks.start.or(start_tool);
                        if let Some(keys) = clicks.clear {
                            for key in keys {
                                rows_changed |= obj.remove(*key).is_some();
                            }
                            clear_picks = true;
                        }
                        if let Some((key, edit)) = clicks.count {
                            edit.apply(key, &mut obj);
                            rows_changed = true;
                        }
                        if clicks.open_as
                            && let (Some(method), Some(Ok(reply))) = (&card.open_as, detected.as_deref())
                        {
                            crate::mesher_form::open_as(reply, &mut obj, method);
                            rows_changed = true;
                        }
                    }
                    if let Some(line) = &size_line {
                        open_global |= crate::mesher_form::size_box(ui, line, t.accent_ink);
                    }
                    // The tuning fields, under the Advanced fold: what it leaves out.
                    let folded: Option<Vec<&str>> = if mid {
                        Some(crate::midsurface_form::hidden_advanced(fields))
                    } else if size_line.is_some() {
                        Some(crate::mesher_form::hidden_advanced(fields))
                    } else if fields.iter().any(|f| tuned.contains(&f.key)) {
                        Some(fields.iter().map(|f| f.key).filter(|k| !tuned.contains(k)).collect())
                    } else {
                        None
                    };
                    if let Some(left_out) = folded {
                        // The fold does not close over a field that holds something that is not a
                        // value: Run waits for that field, so it has to show.
                        let held = form_id.with("advanced_invalid");
                        let keep_open = ui.data(|d| d.get_temp::<bool>(held)).unwrap_or(false);
                        if crate::mesher_form::advanced_fold(ui, form_id, keep_open) {
                            let cx = crate::form::Context { hidden: &left_out, ..cx };
                            let under = crate::form::show(ui, t, &cx, fields, &mut obj);
                            ui.data_mut(|d| d.insert_temp(held, under.invalid > 0));
                            merge(&mut out, under);
                        }
                    }
                    invalid = out.invalid;
                    create = out.create;
                    hover_body = out.hover_body;
                    if out.browse.is_some() {
                        browse = true;
                    }
                    if out.changed || rows_changed {
                        // A load's region stays when its type moves the set between target and `set`.
                        let old = serde_json::from_str(&d.text).unwrap_or(Value::Null);
                        d.text = crate::selection::carry_region(d.command, &old, &Value::Object(obj)).to_string();
                        d.error = None;
                        d.refused = None;
                    }
                    d.touched.extend(out.touched);
                }
                _ => {
                    kit::status_line(ui, "These parameters do not fit this form: cancel it and start the command again", kit::StatusTone::Error);
                }
            }
            if let Some(e) = &d.error {
                kit::status_line(ui, e, kit::StatusTone::Error);
            } else {
                // Each problem is said once: under its field once it is edited or Run was tried,
                // else here. Run waits with a plain hint: the picks first, then the fields to fill in.
                let unshown: Vec<(String, String)> =
                    problems.iter().filter(|(path, _)| path.is_empty() || !(d.attempted || d.touched.contains(path))).cloned().collect();
                let to_fill = crate::pick_form::to_fill(&unshown, given, &hidden);
                if let Some(hint) = waits.clone().or(to_fill) {
                    kit::status_line(ui, &hint, kit::StatusTone::Dim);
                }
                let rest = unshown
                    .iter()
                    .filter(|(path, _)| !crate::pick_form::said_by_card(path, &hidden))
                    .map(|(_, m)| m.as_str())
                    .collect::<Vec<_>>()
                    .join("\n");
                if d.attempted && !rest.is_empty() {
                    kit::status_line(ui, &rest, kit::StatusTone::Error);
                }
            }
            if spec_id == "mesh.size.global" {
                kit::status_line(ui, GLOBAL_SIZE_NOTE, kit::StatusTone::Dim);
            }
            if let Some(note) = &relax_note {
                kit::status_line(ui, note, kit::StatusTone::Dim);
            }
            if let Some((note, problem)) = &fluid_note {
                kit::status_line(ui, note, kit::StatusTone::Dim);
                if let Some(problem) = problem {
                    kit::status_line(ui, problem, kit::StatusTone::Error);
                }
            }
            for step in &contact_linear_steps {
                let note =
                    format!("Contact needs a nonlinear static step: change step `{step}`'s procedure (one increment is enough for small sliding).");
                kit::check_status_line(
                    ui,
                    &format!("fc_contact_linear:{step}"),
                    &format!("Step `{step}` is linear static"),
                    kit::CheckStatus::Warning,
                );
                kit::status_line(ui, &note, kit::StatusTone::Dim);
                if kit::button(ui, format!("Switch `{step}` to nonlinear static"), kit::Button::Enabled(running.is_none()))
                    .backing_on_hover_text("Change this step's procedure to nonlinear static (small sliding, one increment)")
                    .clicked()
                {
                    switch_step = Some(step.clone());
                }
            }
            // Read after the fields are drawn: a field holding something that is not a value, or
            // a running job, keeps OK greyed (the kit's `applying`).
            kit::ComputeStatus {
                text: running.as_ref().map(|job| format!("{job} is running")),
                busy: running.is_some(),
                applying: running.is_some() || invalid > 0,
            }
        });
        // The greyed OK says why it waits; a click on it shows every problem, beside its field.
        if let Some(not_ready) = not_ready(running.as_deref(), invalid, &missing)
            && let Some(ok) = solidcraft_ui_registry::rect_of("dialog:ok")
        {
            let waits = ui.interact(ok, form_id.with("ok_waits"), egui::Sense::click());
            attempted = running.is_none() && waits.clicked();
            waits.backing_on_hover_text(not_ready);
        }
    });
    let (closed, action) = out;
    let ready = not_ready(running.as_deref(), invalid, &missing).is_none();
    if let Some(d) = app.dialog.as_mut() {
        d.attempted |= attempted;
        // The fields' readiness: a running job is read live ([`ModelApp::run_waits`]).
        d.drawn = Some((drawn_text, not_ready(None, invalid, &missing)));
    }
    let escape = ui.input(|i| i.key_pressed(egui::Key::Escape));
    let cancel = closed || (action == kit::Action::Cancel && !(escape && escape_elsewhere));
    // A body's row under the pointer is highlighted in the viewport, as a hover there is.
    match hover_body.and_then(|b| fieldcraft_model::GeometryRef::body(b).ok()) {
        Some(g) => {
            app.pick.form_hover = true;
            app.set_hover(Some(selection::Item::Geometry(g)));
        }
        None if app.pick.form_hover => {
            app.pick.form_hover = false;
            app.set_hover(None);
        }
        None => {}
    }
    if clear_picks {
        app.clear_selection();
    }
    if let Some(slot) = chosen_slot {
        app.set_hex_slot(slot, None);
    }
    // "Show them ›" lights the faces no midsurface stands for as a hover does.
    if mid {
        let uncovered = |card: &crate::midsurface_form::MidCard| -> Vec<selection::Item> {
            card.uncovered
                .iter()
                .filter_map(|u| fieldcraft_model::GeometryRef::face(card.body.as_str(), u.face.as_str()).ok())
                .map(selection::Item::Geometry)
                .collect()
        };
        let items = mid_card.as_ref().map(uncovered).unwrap_or_default();
        if show_uncovered {
            app.set_feature_hover(items);
        } else if !items.is_empty() && app.pick.feature_hover == items {
            app.set_feature_hover(Vec::new());
        }
    }
    if open_global {
        let params = app.global_size_params();
        app.open_form_over("mesh.size.global", params);
        return shown.map(|r| r.response.rect);
    }
    if let Some(command) = material_side {
        app.swap_form(command);
        return shown.map(|r| r.response.rect);
    }
    // A link to another tool (a part no single hex method fits): it takes the form's place.
    if let Some(command) = start_tool {
        let _ = app.start(command);
        return shown.map(|r| r.response.rect);
    }
    if cancel {
        app.close_dialog();
    } else if let Some(step) = switch_step {
        let _ = app.make_step_nonlinear(&step);
    } else if browse {
        match spec_id {
            "mesh.export.vol" => app.browse_vol_path(),
            "deck.read" => app.browse_deck_path(),
            _ => {}
        }
    } else if !editing && let Some((collection, path)) = create {
        app.create_from_form(collection, path);
    } else if action == kit::Action::Ok && ready {
        app.submit_dialog();
    }
    shown.map(|r| r.response.rect)
}

/// Why a form's Run is greyed: a `running` job, `invalid` fields that hold no value, or what is
/// `missing`; `None` when it can run.
pub(crate) fn not_ready(running: Option<&str>, invalid: usize, missing: &str) -> Option<String> {
    match running {
        Some(job) => Some(format!("{job} is running: wait for it or cancel it")),
        None if invalid > 0 => Some(format!("{missing}\nA field holds something that is not a value").trim().to_string()),
        None => (!missing.is_empty()).then(|| missing.to_string()),
    }
}

/// The selected definition's fields as (label, text) in its form's words and units, read again only
/// when the model changes.
fn property_rows(app: &mut ModelApp, kind: Def, name: &str) -> Option<std::sync::Arc<Vec<(String, String)>>> {
    let key = (app.session.revision(), app.session.units().label(), kind, name.to_string());
    if let Some((k, rows)) = &app.properties
        && *k == key
    {
        return Some(rows.clone());
    }
    // A built midsurface reads as what it made; one the design cannot build, as its parameters.
    let made = (kind == Def::Midsurface).then(|| fieldcraft_engine::cmd::midsurface_summary(&app.session, name).ok()).flatten();
    // A datum reads as it was made ("Offset from YZ by 15 mm"), when the history says.
    let datum = (kind == Def::Datum).then(|| app.datum_made(name)).flatten();
    let rows = match (made, datum) {
        (Some(v), _) => crate::midsurface_form::summary_rows(&v),
        (None, Some((command, params))) => crate::describe::command_rows(&command, params.as_object()?, app.session.units()),
        (None, None) => crate::describe::rows(&app.session.model, kind, name, app.session.units())?,
    };
    let rows = std::sync::Arc::new(rows);
    app.properties = Some((key, rows.clone()));
    Some(rows)
}

/// The selected definition's fields (`rows`), with Edit (its form, filled in) and Delete.
fn properties(app: &mut ModelApp, ui: &mut egui::Ui, kind: Def, name: &str, rows: &[(String, String)]) {
    property_grid(ui, "fc_properties", rows);
    // What the model check says about a load, before a solve: a pressure on the inside of shells
    // names each opening of its surface and the net force it leaves (#1358). What is wrong with
    // the region picked for the load alone, such as a side its shells cannot take, is said here
    // too: no list of sets shows that one.
    if kind == Def::Load {
        let model = &app.session.model;
        let owner = fieldcraft_model::Owner::Load(name.to_string());
        let region = model.load(name).and_then(|l| l.set()).filter(|set| model.set(set).is_some_and(|s| s.owner.as_ref() == Some(&owner)));
        let subjects: Vec<String> = region.map(|set| model.set_subject(set)).into_iter().chain([format!("load `{name}`")]).collect();
        for subject in subjects {
            for (tone, message) in check_findings(app, &subject) {
                kit::status_line(ui, &message, tone);
            }
        }
    }
    ui.add_space(solidcraft_theme::Tokens::get().space_6);
    let (mut edit, mut delete) = (false, false);
    let editing = kind.edit_command(&app.session.model, name);
    ui.horizontal(|ui| {
        if let Some(command) = &editing {
            edit = kit::button(ui, "Edit…", kit::Button::Normal)
                .backing_on_hover_text(format!("{}, filled in", crate::command_label(command)))
                .clicked();
        }
        delete = kit::button(ui, "Delete…", kit::Button::Normal)
            .backing_on_hover_text(format!("Delete this {} (Delete key)", kind.label().to_lowercase()))
            .clicked();
    });
    if edit && let Some((command, params)) = app.def_edit(kind, name) {
        app.open_form(&command, params);
    } else if delete {
        app.ask_delete(kind, name);
    }
}

/// The model check's findings about `subject` (``load `P` ``), errors first, with their tone.
fn check_findings(app: &mut ModelApp, subject: &str) -> Vec<(kit::StatusTone, String)> {
    let all = crate::study::diagnostics(app);
    let mut found: Vec<&fieldcraft_model::Diagnostic> = all.iter().filter(|d| d.subject == subject).collect();
    found.sort_by_key(|d| d.severity);
    found
        .into_iter()
        .map(|d| {
            let tone = match d.severity {
                fieldcraft_model::Severity::Error => kit::StatusTone::Error,
                fieldcraft_model::Severity::Warning => kit::StatusTone::Warning,
            };
            (tone, d.message.clone())
        })
        .collect()
}

/// The selected seed: its edge or face, divisions, bias and constraint, with Edit (the Seed Edges
/// or Seed Faces form, filled in) and Delete (`mesh.seed.clear`).
fn seed_card(app: &mut ModelApp, ui: &mut egui::Ui, edge: fieldcraft_model::GeometryRef) {
    let Some(seed) = app.seed(&edge) else { return };
    let rows = crate::describe::seed_rows(seed, app.session.units());
    property_grid(ui, "fc_seed_properties", &rows);
    ui.add_space(solidcraft_theme::Tokens::get().space_6);
    let (mut edit, mut delete) = (false, false);
    ui.horizontal(|ui| {
        edit = kit::button(ui, "Edit…", kit::Button::Normal)
            .backing_on_hover_text(format!("{}, filled in", crate::command_label(crate::menu::seed_command(&edge))))
            .clicked();
        delete = kit::button(ui, "Delete", kit::Button::Normal).backing_on_hover_text("Clear this seed (undo brings it back)").clicked();
    });
    let target = crate::menu::Target::Seed(edge);
    if edit {
        crate::menu::apply(app, target, crate::menu::Action::Edit);
    } else if delete {
        crate::menu::apply(app, target, crate::menu::Action::Delete);
    }
}

/// The mesh: its size, then each command that made it with its parameters (in its form's
/// words), with Edit… opening that command's form filled in (#343).
fn mesh_card(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens) {
    let k = solidcraft_theme::Tokens::get();
    let key = (app.session.revision(), app.session.units().label());
    let made = match &app.mesh_made {
        Some((k, made)) if *k == key => made.clone(),
        _ => {
            let units = app.session.units();
            let made: Vec<(String, Value, Vec<(String, String)>)> = app
                .mesh_history()
                .into_iter()
                .map(|(c, p)| {
                    let rows = p.as_object().map(|o| crate::describe::command_rows(&c, o, units)).unwrap_or_default();
                    (c, p, rows)
                })
                .collect();
            let made = std::sync::Arc::new(made);
            app.mesh_made = Some((key, made.clone()));
            made
        }
    };
    let (nodes, elements) = (app.session.model.nodes().len(), app.session.model.elements().len());
    let size = [("Nodes".to_string(), crate::describe::quantity(nodes as f64)), ("Elements".to_string(), crate::describe::quantity(elements as f64))];
    property_grid(ui, "fc_mesh_size", &size);
    let mut edit = None;
    if made.is_empty() && elements > 0 {
        ui.add_space(k.space_4);
        ui.label(RichText::new("Not made by a mesher in this model (imported or built by hand)").size(k.font_caption).color(t.text_dim));
    }
    for (i, (command, params, rows)) in made.iter().enumerate() {
        ui.add_space(k.space_8);
        ui.label(RichText::new(crate::command_label(command)).strong());
        property_grid(ui, &format!("fc_mesh_made_{i}"), rows);
        if kit::button(ui, "Edit…", kit::Button::Normal)
            .backing_on_hover_text(format!("{}: its form with these parameters", crate::command_label(command)))
            .clicked()
        {
            edit = Some((command.clone(), params.clone()));
        }
    }
    if let Some((command, params)) = edit {
        app.open_form(&command, params);
    }
}

/// The most of a card's width its name column takes; a longer name shows whole on hover.
const NAME_SHARE: f32 = 0.45;

/// A card's fields as the kit's form rows (name, then its value), as SolidCraft's cards show
/// theirs, with every value in one column after the longest name; a value too long for its row
/// shows whole on hover.
fn property_grid(ui: &mut egui::Ui, id: &str, rows: &[(String, String)]) {
    let k = solidcraft_theme::Tokens::get();
    let font = egui::FontId::proportional(k.font_label);
    let longest = rows.iter().map(|(name, _)| crate::elide::width(ui, name, &font)).fold(0.0, f32::max);
    let column = (longest.ceil() + k.space_4).min(ui.available_width() * NAME_SHARE);
    ui.push_id(id, |ui| {
        kit::settings_form(ui, column, |ui| {
            for (name, text) in rows {
                kit::row(ui, name, |ui| kit::text(ui, text, kit::Text::Cell).backing_on_hover_text(text.as_str()));
            }
        });
    });
}

/// A field's value as short words, never JSON: numbers as [`crate::describe::quantity`], strings
/// as they are, lists as their items (a list of lists as its rows in parentheses; a list of
/// objects, or one nested too deep, as its count), objects as `key value` pairs; long text is
/// shortened.
pub(crate) fn value_text(v: &Value) -> String {
    const MAX: usize = 160;
    let s = words(v, 0);
    // An object's text starts with its first key: a sentence.
    let s = match v {
        Value::Object(_) => {
            let mut c = s.chars();
            c.next().map_or_else(String::new, |f| f.to_uppercase().chain(c).collect())
        }
        _ => s,
    };
    crate::elide::words(&s, MAX).into_owned()
}

/// Lists longer than this show their length and first items.
const LIST: usize = 12;
/// Nesting worded at most; a deeper list or object is given by its count.
const DEPTH: usize = 2;

fn words(v: &Value, depth: usize) -> String {
    let count = |n: usize, word: &str| if n == 1 { format!("1 {word}") } else { format!("{n} {word}s") };
    // A nested list or object is bracketed by parentheses, so its commas stay its own.
    let nested = |x: &Value| match x {
        Value::Array(a) if !a.is_empty() && depth + 1 < DEPTH && !a.iter().any(Value::is_object) => format!("({})", words(x, depth + 1)),
        Value::Object(o) if !o.is_empty() && depth + 1 < DEPTH => format!("({})", words(x, depth + 1)),
        _ => words(x, depth + 1),
    };
    match v {
        Value::Null => "—".into(),
        Value::Bool(b) => (if *b { "yes" } else { "no" }).into(),
        Value::Number(n) => n.as_f64().map_or_else(|| n.to_string(), crate::describe::quantity),
        Value::String(s) => s.clone(),
        Value::Array(a) if a.is_empty() => "none".into(),
        Value::Array(a) if depth >= DEPTH || a.iter().any(Value::is_object) => count(a.len(), "item"),
        Value::Array(a) => {
            let first: Vec<String> = a.iter().take(LIST).map(nested).collect();
            if a.len() > LIST { format!("{} items: {}, …", a.len(), first.join(", ")) } else { first.join(", ") }
        }
        Value::Object(o) if o.is_empty() => "none".into(),
        Value::Object(o) if depth >= DEPTH => count(o.len(), "field"),
        // Pairs are split by semicolons, so only an object value needs its parentheses.
        Value::Object(o) => o
            .iter()
            .map(|(k, x)| format!("{} {}", k.replace('_', " "), if x.is_object() { nested(x) } else { words(x, depth + 1) }))
            .collect::<Vec<_>>()
            .join("; "),
    }
}

/// The icon of form `command`'s header with `given` typed: a step form's follows the procedure
/// chosen (#1586), every other form's is its command's.
fn form_icon(command: &'static str, given: &serde_json::Map<String, Value>) -> &'static str {
    match command {
        "model.step.create" | "model.step.edit" => {
            given.get("procedure").and_then(|p| p.get("type")).and_then(Value::as_str).map_or(command, fieldcraft_engine::catalogue::procedure_icon)
        }
        _ => command,
    }
}

/// Whether the form `command` leaves out its Amplitude field: no step of its load or boundary condition takes one,
/// and none is chosen (one that is shows, to be taken away).
fn no_amplitude(model: &fieldcraft_model::Model, command: &str, given: &serde_json::Map<String, Value>) -> bool {
    let text = |key: &str| given.get(key).and_then(Value::as_str).unwrap_or_default();
    let name = text("name");
    let taken = match command {
        "model.load.create" | "model.load.edit" => model.steps_take_amplitudes(|s| s.loads.iter().any(|l| l == name)),
        "model.boundary_condition.create" | "model.boundary_condition.edit" => {
            model.steps_take_amplitudes(|s| s.boundary_conditions.iter().any(|b| b == name))
        }
        _ => true,
    };
    !taken && text("amplitude").is_empty()
}

#[cfg(test)]
mod tests {
    use egui::vec2;
    use serde_json::json;

    use super::*;

    /// A load's card lists what the model check says about it: a pressure on shells whose set
    /// names no side is refused with what to do (#1358).
    #[test]
    fn a_loads_card_lists_its_check_findings() {
        let mut session = fieldcraft_engine::Session::default();
        let m = &mut session.model;
        for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0])] {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, fieldcraft_model::ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        let mut app = ModelApp::new(session);
        app.run("model.set.create", json!({"name": "Plate", "elements": [1]})).unwrap();
        app.run("model.load.create", json!({"name": "P", "type": "pressure", "set": "Plate", "magnitude": 1})).unwrap();
        let found = check_findings(&mut app, "load `P`");
        let messages: Vec<&str> = found.iter().map(|(_, m)| m.as_str()).collect();
        assert!(found.iter().any(|(tone, m)| matches!(tone, kit::StatusTone::Error) && m.contains("`side`")), "{messages:?}");
        app.run("model.set.edit", json!({"name": "Plate", "elements": [1], "side": {"type": "positive"}})).unwrap();
        assert!(check_findings(&mut app, "load `P`").iter().all(|(_, m)| !m.contains("to press on")));
    }

    /// The load and boundary condition forms offer an amplitude only when a step they act in takes one (#1587).
    #[test]
    fn a_load_offers_an_amplitude_only_where_a_step_takes_one() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let hides = |app: &ModelApp, command: &str, given: Value| no_amplitude(&app.session.model, command, given.as_object().unwrap());
        assert!(!hides(&app, "model.load.create", json!({"name": "Push"})), "no step yet");
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        assert!(hides(&app, "model.load.create", json!({"name": "New"})));
        assert!(hides(&app, "model.load.edit", json!({"name": "Push"})));
        assert!(hides(&app, "model.boundary_condition.edit", json!({"name": "Clamp"})));
        assert!(!hides(&app, "model.load.edit", json!({"name": "Push", "amplitude": "Ramp"})), "a chosen one shows");
        assert!(!hides(&app, "model.step.create", json!({"name": "Push"})));
        app.run("model.step.create", json!({"name": "Hit", "procedure": {"type": "explicit_dynamic", "end_time": 0.001}})).unwrap();
        assert!(!hides(&app, "model.load.create", json!({"name": "New"})), "a step with a time takes one");
        assert!(hides(&app, "model.load.edit", json!({"name": "Push"})), "but Push acts in the static step alone");
    }

    /// Every field a form folds under Advanced is one of its command's.
    #[test]
    fn folded_tuning_fields_are_the_commands() {
        for id in [
            "geometry.check",
            "mesh.surface.check",
            "geometry.tessellate",
            "mesh.quality",
            "mesh.verify",
            "mesh.node.relax",
            crate::reply::GRID_SOLVE,
        ] {
            let fields = fieldcraft_engine::find_command(id).and_then(|c| c.form).unwrap_or_default();
            for key in tuning(id) {
                assert!(fields.iter().any(|f| f.key == *key), "{id}: {key}");
            }
        }
    }

    /// The Advanced fold closes over fields that are values, and stays open over one that is not, so Run waits for a field that shows.
    #[test]
    fn the_advanced_fold_stays_open_over_a_field_that_is_not_a_value() {
        const WAITS: &str = "A field holds something that is not a value";
        let fields = fieldcraft_engine::find_command(crate::reply::GRID_SOLVE).and_then(|c| c.form).unwrap_or_default();
        let under = fields.iter().find(|f| f.key == "max_dofs").map(|f| f.label).expect("a number under Advanced");
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(crate::results::tests::hanging_block());
        app.start(crate::reply::GRID_SOLVE).unwrap();
        // The texts of a settled frame.
        let texts = |app: &mut ModelApp| {
            frame(app, &ctx, vec![]);
            let shapes = frame(app, &ctx, vec![]);
            crate::components::test_support::texts(&shapes.into_iter().map(|c| c.shape).collect::<Vec<_>>())
        };
        let fold = |app: &mut ModelApp| click(app, &ctx, solidcraft_ui_registry::rect_of("form:advanced").expect("the Advanced fold").center());
        assert!(!texts(&mut app).iter().any(|t| t == under), "closed when the form opens");
        fold(&mut app);
        assert!(texts(&mut app).iter().any(|t| t == under), "a click opens it");
        fold(&mut app);
        assert!(!texts(&mut app).iter().any(|t| t == under), "a click closes it while its fields are values");
        fold(&mut app);
        // A letter typed into the number's box.
        let opening = app.dialog.as_ref().map(|d| d.opening).expect("the form");
        let field = egui::Id::unique(("fc_form", egui::Id::unique(("fc_form", crate::reply::GRID_SOLVE, opening)), "max_dofs"));
        ctx.memory_mut(|m| m.request_focus(field));
        frame(&mut app, &ctx, vec![]);
        frame(&mut app, &ctx, vec![egui::Event::Text("x".into())]);
        // What Run waits for, as the form drew it last.
        let waits = |app: &ModelApp| app.dialog.as_ref().and_then(|d| d.drawn.as_ref()).and_then(|(_, waits)| waits.clone()).unwrap_or_default();
        texts(&mut app);
        assert!(waits(&app).contains(WAITS), "Run does not wait for the field: {:?}", waits(&app));
        fold(&mut app);
        assert!(texts(&mut app).iter().any(|t| t == under), "the fold closed over a field that is not a value");
        assert!(waits(&app).contains(WAITS), "Run no longer waits: {:?}", waits(&app));
    }

    /// The grid solve's form shows what it solves, the cell size and the adaptive rounds, and the rest under Advanced.
    #[test]
    fn the_grid_form_folds_its_tuning() {
        let fields = fieldcraft_engine::find_command(crate::reply::GRID_SOLVE).and_then(|c| c.form).unwrap_or_default();
        let folded = tuning(crate::reply::GRID_SOLVE);
        let shown: Vec<&str> = fields.iter().map(|f| f.key).filter(|k| !folded.contains(k)).collect();
        assert_eq!(shown, ["step", "body", "bodies", "find_bonds", "cell_size", "adapt"]);
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(crate::results::tests::hanging_block());
        app.start(crate::reply::GRID_SOLVE).unwrap();
        // The texts of a settled frame: a row's label is painted as it is written in the form.
        let labels = |app: &mut ModelApp| {
            frame(app, &ctx, vec![]);
            let shapes = frame(app, &ctx, vec![]);
            crate::components::test_support::texts(&shapes.into_iter().map(|c| c.shape).collect::<Vec<_>>())
        };
        let closed = labels(&mut app);
        let label = |key: &str| fields.iter().find(|f| f.key == key).map_or("", |f| f.label);
        for key in &shown {
            assert!(closed.iter().any(|t| t == label(key)), "{key} is not in the form: {closed:?}");
        }
        for key in folded {
            assert!(!closed.iter().any(|t| t == label(key)), "{key} shows before Advanced is opened");
        }
        click(&mut app, &ctx, solidcraft_ui_registry::rect_of("form:advanced").expect("the Advanced fold").center());
        let open = labels(&mut app);
        // The points are a list with its own heading, so the rows with a label of their own are asked.
        for key in folded.iter().filter(|k| **k != "at") {
            assert!(open.iter().any(|t| t == label(key)), "{key} is not under Advanced: {open:?}");
        }
    }

    /// Resting on the grid form's Cell size or on its help icon shows its picture; on Step, which has none, no picture.
    #[test]
    fn a_pictured_field_shows_its_picture_in_the_help() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(crate::results::tests::hanging_block());
        app.start(crate::reply::GRID_SOLVE).unwrap();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0));
        let mut time = 0.0;
        // The pointer moved to `to` and left there for three seconds, longer than a help waits to
        // open; where each text of the last frame is.
        let mut rest = |app: &mut ModelApp, to: Option<egui::Pos2>| {
            let mut texts = Vec::new();
            for moved in to.into_iter().map(|at| vec![egui::Event::PointerMoved(at)]).chain(std::iter::repeat_n(Vec::new(), 30)) {
                time += 0.1;
                let mut out =
                    ctx.run_ui(egui::RawInput { screen_rect: Some(screen), time: Some(time), events: moved, ..Default::default() }, |ui| app.ui(ui));
                out.textures_delta.clear();
                let shapes: Vec<egui::Shape> = out.shapes.into_iter().map(|c| c.shape).collect();
                texts = crate::components::test_support::flat(&shapes)
                    .into_iter()
                    .filter_map(|s| {
                        if let egui::Shape::Text(t) = s {
                            Some((t.galley.text().to_string(), t.galley.rect.translate(t.pos.to_vec2())))
                        } else {
                            None
                        }
                    })
                    .collect::<Vec<(String, egui::Rect)>>();
            }
            texts
        };
        let texts = rest(&mut app, None);
        let at = |label: &str| texts.iter().find(|(t, _)| t == label).map(|(_, p)| *p).unwrap_or_else(|| panic!("no {label} in {texts:?}"));
        let pictures = || solidcraft_ui_registry::rects("form:picture:").into_iter().map(|(k, _)| k).collect::<Vec<_>>();
        assert!(pictures().is_empty(), "no picture before a help opens: {:?}", pictures());
        rest(&mut app, Some(at("Cell size").center()));
        assert_eq!(pictures(), ["form:picture:grid.cell_size"]);
        let picture = solidcraft_ui_registry::rect_of("form:picture:grid.cell_size").expect("the picture's room");
        assert!(screen.contains_rect(picture) && picture.width() > 100.0, "{picture:?}");
        rest(&mut app, Some(screen.center()));
        assert!(pictures().is_empty(), "the help closes away from the row: {:?}", pictures());
        // The help icon follows the label, in the middle of the room its marks take.
        rest(&mut app, Some(at("Cell size").right_center() + egui::vec2(crate::fields::marks_width(false, true) / 2.0, 0.0)));
        assert_eq!(pictures(), ["form:picture:grid.cell_size"], "on the help icon");
        rest(&mut app, Some(at("Step").center()));
        assert!(pictures().is_empty(), "Step's help is words alone: {:?}", pictures());
    }

    /// One frame of a 1280 × 800 window with `events`; what it draws.
    fn frame(app: &mut ModelApp, ctx: &egui::Context, events: Vec<egui::Event>) -> Vec<egui::epaint::ClippedShape> {
        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))),
            events,
            ..Default::default()
        };
        let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
        out.textures_delta.clear();
        out.shapes
    }

    /// A material picked in the library's list fills the form and lets it run; Custom is one
    /// click away (#983).
    #[test]
    fn a_library_material_is_picked_in_the_list_and_added() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.start_button("model.material.create").unwrap();
        let click = |app: &mut ModelApp, target: &str| {
            frame(app, &ctx, vec![]);
            frame(app, &ctx, vec![]);
            let at = solidcraft_ui_registry::rect_of(target).unwrap_or_else(|| panic!("{target} is drawn")).center();
            let button =
                |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
            frame(app, &ctx, vec![egui::Event::PointerMoved(at)]);
            frame(app, &ctx, vec![button(true)]);
            frame(app, &ctx, vec![button(false)]);
            frame(app, &ctx, vec![]);
        };
        frame(&mut app, &ctx, vec![]);
        frame(&mut app, &ctx, vec![]);
        let entry = |app: &ModelApp| app.dialog.as_ref().and_then(|d| d.entry);
        assert_eq!(entry(&app), Some("model.material.create"), "the ribbon's Material button is the one shown running");
        assert_eq!(solidcraft_ui_registry::count_of("dialog:ok:enabled"), Some(0.0), "no material chosen yet: Add waits");
        click(&mut app, "form:library:EN10025-S275");
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!(params["entry"], "EN10025-S275", "{params}");
        // Searched away, it is no longer chosen: Add waits again.
        click(&mut app, "form:library:search");
        frame(&mut app, &ctx, vec![egui::Event::Text("titanium".into())]);
        frame(&mut app, &ctx, vec![]);
        frame(&mut app, &ctx, vec![]);
        assert!(app.dialog.as_ref().is_some_and(|d| !d.text.contains("EN10025-S275")));
        assert_eq!(solidcraft_ui_registry::count_of("dialog:ok:enabled"), Some(0.0), "the material is hidden: Add waits");
        frame(
            &mut app,
            &ctx,
            vec![egui::Event::Key { key: egui::Key::A, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::COMMAND }],
        );
        frame(&mut app, &ctx, vec![egui::Event::Text("s275".into())]);
        click(&mut app, "form:library:EN10025-S275");
        app.run_dialog().unwrap();
        assert!(app.dialog.is_none() && app.session.model.material("EN10025-S275").is_some());
        assert_eq!(app.selected, Some((crate::browser::Def::Material, "EN10025-S275".into())));

        app.start(crate::material_form::LIBRARY).unwrap();
        click(&mut app, "form:material:custom");
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some(crate::material_form::CUSTOM));
        click(&mut app, "form:material:library");
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some(crate::material_form::LIBRARY));
    }

    /// The command form is the kit's feature card: its header, its OK and Cancel in the footer
    /// pinned under the fields, inside the context panel. A click on the greyed OK shows what is
    /// missing as the kit's status line; Cancel closes the form.
    #[test]
    fn the_form_is_the_kits_feature_card() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.start("model.material.create").unwrap();
        frame(&mut app, &ctx, vec![]);
        frame(&mut app, &ctx, vec![]);
        let panel = app.layout.get("context").copied().expect("the context panel is drawn");
        let footer = solidcraft_ui_registry::rect_of("dialog:footer").expect("the kit's footer");
        let ok = solidcraft_ui_registry::rect_of("dialog:ok").expect("the kit's OK");
        let cancel = solidcraft_ui_registry::rect_of("dialog:cancel").expect("the kit's Cancel");
        assert!(panel.contains_rect(footer) && footer.contains_rect(ok) && footer.contains_rect(cancel), "{panel:?} {footer:?} {ok:?}");
        assert_eq!(solidcraft_ui_registry::count_of("dialog:ok:enabled"), Some(0.0), "nothing named yet: OK waits");
        let lines = || solidcraft_ui_registry::rects("dialog:status:").into_iter().map(|(k, _)| k).collect::<Vec<_>>();
        assert!(lines().iter().all(|k| k.contains("Fill in")), "only the plain hint waits for an edit or a try: {:?}", lines());
        let click = |at: egui::Pos2, app: &mut ModelApp| {
            let button =
                |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
            frame(app, &ctx, vec![egui::Event::PointerMoved(at)]);
            frame(app, &ctx, vec![button(true)]);
            frame(app, &ctx, vec![button(false)]);
            frame(app, &ctx, vec![]);
        };
        click(ok.center(), &mut app);
        assert!(app.dialog.as_ref().is_some_and(|d| d.attempted), "the click on the greyed OK was a try");
        assert!(lines().iter().all(|k| !k.contains(": ")), "each problem is said once, under its field: {:?}", lines());
        let cancel = solidcraft_ui_registry::rect_of("dialog:cancel").expect("the kit's Cancel");
        click(cancel.center(), &mut app);
        assert!(app.dialog.is_none(), "Cancel closes the form");
    }

    /// A press at `from`, a drag to `to` and the release, a frame each.
    fn drag(app: &mut ModelApp, ctx: &egui::Context, from: egui::Pos2, to: egui::Pos2) {
        let button = |pos, pressed| egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        frame(app, ctx, vec![egui::Event::PointerMoved(from)]);
        frame(app, ctx, vec![button(from, true)]);
        for i in 1..=4 {
            frame(app, ctx, vec![egui::Event::PointerMoved(from + (to - from) * i as f32 / 4.0)]);
        }
        frame(app, ctx, vec![button(to, false)]);
        frame(app, ctx, vec![]);
    }

    /// With the Results card folded the compass and the legend's room reach the viewport's right
    /// edge, below the folded header; open, they keep left of its column.
    #[test]
    fn a_folded_results_card_frees_its_column() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 4);
        let (axis, results) = (app.layout["axis_view"], app.layout["context:results"]);
        assert!(axis.right() <= results.left(), "open: compass {axis:?} beside {results:?}");
        let bar_open = app.layout.get("selection_bar").copied().expect("the selection bar is drawn");
        app.with_panels(|_, panels| panels.set_panel_folded(crate::panels::PANEL_STUDY, true)).expect("panels").expect("fold");
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 4);
        assert_eq!(app.layout["selection_bar"].top(), bar_open.top(), "folding Results does not move the selection bar");
        let (axis, strip, view) = (app.layout["axis_view"], app.layout["context:results"], app.layout["viewport"]);
        assert!(strip.height() < results.height(), "folded: {strip:?}");
        assert!(
            axis.right() > view.right() - 2.0 * kit::SHELL_GAP - 130.0 && axis.top() >= strip.bottom(),
            "folded: compass {axis:?} under {strip:?} in {view:?}"
        );
    }

    /// A horizontal-only drag of the results legend keeps its top and bottom.
    #[test]
    fn a_horizontal_legend_drag_keeps_its_height_and_top() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.run("results.contour", json!({"field": "von_mises", "bands": 24})).unwrap();
        app.ui.legend_anchor = crate::shell::LegendAnchor { corner: crate::shell::Corner::BottomRight, offset: [20.0, 20.0] };
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 4);
        let before = app.layout["legend"];
        let from = before.left_top() + vec2(30.0, 6.0);
        drag(&mut app, &ctx, from, from - vec2(30.0, 0.0));
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 2);
        let after = app.layout["legend"];
        assert!(after.left() < before.left() - 15.0, "{before:?} {after:?}");
        assert_eq!((after.top(), after.bottom()), (before.top(), before.bottom()));
    }

    /// The form column is the panel space's left column, a gap in, [`FORM_WIDTH`] wide and down to
    /// its bottom; a window narrower than that gives the column what there is, never more.
    #[test]
    fn the_form_column_is_the_left_column() {
        let space = Rect::from_min_max(pos2(0.0, 100.0), pos2(1280.0, 700.0));
        let column = form_column(space, 7.0);
        assert_eq!((column.left(), column.right(), column.top(), column.bottom()), (7.0, 7.0 + FORM_WIDTH, 107.0, 700.0));
        let narrow = Rect::from_min_max(pos2(0.0, 100.0), pos2(200.0, 700.0));
        assert!(narrow.contains_rect(form_column(narrow, 7.0)));
    }

    /// A transient form beside a folded Results card starts below its header strip.
    #[test]
    fn a_form_stays_below_a_folded_results_strip() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.with_panels(|_, panels| panels.set_panel_folded(crate::panels::PANEL_STUDY, true)).expect("panels").expect("fold");
        app.start(RESULTS_FORM).unwrap();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 4);
        let (form, strip) = (app.layout["context:form"], app.layout["context:results"]);
        assert!(!form.intersects(strip), "form {form:?} over folded strip {strip:?}");
    }

    /// Dragging the legend by its body moves it and keeps its corner; Reset Layout puts it back; it
    /// never overlaps the compass or the navigation bar from any corner.
    #[test]
    fn the_legend_drags_and_stays_clear_of_the_other_overlays() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 4);
        let legend = app.layout["legend"];
        let from = legend.left_top() + vec2(30.0, 6.0);
        let to = egui::pos2(700.0, 600.0);
        drag(&mut app, &ctx, from, to);
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 2);
        let moved = app.layout["legend"];
        assert!(moved.center().distance(legend.center()) > 200.0, "moved from {legend:?} to {moved:?}");
        assert!(app.ui.legend_anchor != crate::shell::LegendAnchor::default());
        assert!(app.viewport.rect.is_some_and(|v| v.contains_rect(moved)));
        // Another window size keeps it in its corner.
        let corner = app.ui.legend_anchor.corner;
        frames_at(&mut app, &ctx, vec2(1100.0, 700.0), 3);
        assert_eq!(app.ui.legend_anchor.corner, corner);
        for corner in ["top_left", "top_right", "bottom_left", "bottom_right"] {
            app.ui.legend_anchor = serde_json::from_value(json!({"corner": corner, "offset": [0.0, 0.0]})).unwrap();
            frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
            let legend = app.layout["legend"];
            for other in ["axis_view", "nav_bar", "selection_bar"] {
                if let Some(o) = app.layout.get(other) {
                    assert!(!o.intersects(legend), "{corner}: legend {legend:?} over {other} {o:?}");
                }
            }
        }
        app.reset_panel_layout().expect("reset");
        assert_eq!(app.ui.legend_anchor, crate::shell::LegendAnchor::default());
    }

    /// The right side places persistent Results in `Zone::Right` and the form in the left column,
    /// each inside the viewport between the ribbon and History, while the viewport reaches the
    /// window's right edge.
    #[test]
    fn the_right_side_is_floating_cards() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        app.run("results.deformed", json!({"step": "Load"})).unwrap();
        app.start(RESULTS_FORM).unwrap();
        for _ in 0..3 {
            frame(&mut app, &ctx, vec![]);
        }
        let region = |app: &ModelApp, r: &str| app.layout.get(r).copied().unwrap_or_else(|| panic!("{r} is drawn: {:?}", app.layout.keys()));
        let view = region(&app, "viewport");
        assert!((view.right() - 1280.0).abs() < 1.0, "the viewport reaches the window's right edge: {view:?}");
        let gap = kit::Container::new(&ctx, kit::Surface::Panel).gap();
        let (ribbon, history) = (region(&app, "ribbon"), region(&app, "timeline"));
        let form = region(&app, "context:form");
        let results = region(&app, "context:results");
        for (i, c) in [form, results].iter().enumerate() {
            assert!(view.contains_rect(*c) && view.right() - c.right() >= gap - 0.5, "card {i}: {c:?} in {view:?}");
            assert!(c.top() >= ribbon.bottom() + gap - 0.5 && c.bottom() <= history.top() - gap + 0.5, "card {i}: {c:?}, {ribbon:?} {history:?}");
        }
        assert!((results.right() - (view.right() - gap)).abs() < 1.0, "Results docked at right gap: {results:?} {view:?}");
        assert!(form.right() <= results.left(), "Form in the left column, left of Results: {form:?} {results:?}");
        let form_indent = solidcraft_ui_registry::rect_of("dialog:body:viewport").expect("the form's body").left() - form.left()
            + solidcraft_theme::Tokens::get().space_12;
        let step_indent = solidcraft_ui_registry::rect_of("dialog:label:Step").expect("the Results card's Step row").left() - results.left();
        assert!((step_indent - form_indent).abs() < 0.5, "{step_indent} vs {form_indent}");
    }

    /// The right cards' regions as `ui.inspect` names them, top down.
    const CARDS: [&str; 7] =
        ["context:form", "context:reply", "context:properties", "context:seed", "context:mesh", "context:part", "context:results"];

    /// The right cards drawn last frame, top down.
    fn drawn(app: &ModelApp) -> Vec<(&'static str, Rect)> {
        let mut out: Vec<(&'static str, Rect)> = CARDS.iter().filter_map(|k| app.layout.get(*k).map(|r| (*k, *r))).collect();
        out.sort_by(|a, b| a.1.top().total_cmp(&b.1.top()));
        out
    }

    /// The cards lie in the room between the ribbon and History, one under the other, each with
    /// its whole header.
    fn in_the_room(app: &ModelApp, cards: &[(&str, Rect)]) {
        stacked_in_the_room(app, cards);
        for (key, card) in cards {
            // A form's header is the kit's; the other cards are panels, with the panel header.
            let header = if *key == "context:form" { kit::header_height() } else { kit::panel_runtime::HostMetrics::default().header_height };
            assert!(card.height() >= header, "{key}'s header is cut: {card:?}");
        }
    }

    /// The cards lie in the room between the ribbon and History, one under the other.
    fn stacked_in_the_room(app: &ModelApp, cards: &[(&str, Rect)]) {
        let (ribbon, history) = (app.layout["ribbon"], app.layout["timeline"]);
        for (key, card) in cards {
            assert!(card.top() >= ribbon.bottom() - 0.5 && card.bottom() <= history.top() + 0.5, "{key} {card:?} between {ribbon:?} and {history:?}");
        }
        for pair in cards.windows(2) {
            assert!(pair[1].1.top() >= pair[0].1.bottom(), "they overlap: {cards:?}");
        }
    }

    /// A model with everything a right card shows: a definition and the mesh selected, results
    /// up and a reply.
    fn everything() -> ModelApp {
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        app.run("results.deformed", json!({"step": "Load"})).expect("results");
        app.select_definition(Some((Def::Material, "Steel".into())));
        app.selected_mesh = true;
        let value = json!({"nodes": 3, "elements": 4});
        app.reply = Some(crate::reply::Reply { command: "model.info".into(), label: "Model Info".into(), params: json!({}), value, can_rerun: true });
        app
    }

    /// `frames` frames of a window of `size`.
    fn frames_at(app: &mut ModelApp, ctx: &egui::Context, size: Vec2, frames: usize) {
        for _ in 0..frames {
            let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)), ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
            out.textures_delta.clear();
        }
    }

    /// Both persistent Zone::Right cards and transient right-side form stay inside the room
    /// between ribbon and History, without overlapping each other. In a standard window both
    /// cards have their whole headers; in a short one the card picked last (Results) takes its
    /// height and the other folds to its panel header, as SolidCraft's panel kit gives a shared
    /// column to the card sized last.
    #[test]
    fn two_cards_at_most_the_active_one_then_results() {
        for height in [800.0, 420.0] {
            let ctx = egui::Context::default();
            let mut app = everything();
            app.start(RESULTS_FORM).expect("Save Render");
            frames_at(&mut app, &ctx, vec2(1280.0, height), 3);
            let form = app.layout["context:form"];
            in_the_room(&app, &[("context:form", form)]);
            let right_cards: Vec<_> = drawn(&app).into_iter().filter(|(k, _)| *k != "context:form").collect();
            assert!(!right_cards.is_empty(), "at least one Zone::Right panel at {height}");
            for (k, r) in &right_cards {
                assert!(form.right() <= r.left() + 0.5, "form beside {k} at {height}: {form:?} {r:?}");
            }
            let keys: Vec<_> = right_cards.iter().map(|(k, _)| *k).collect();
            assert_eq!(keys, ["context:properties", "context:results"], "at {height}");
            if height >= 800.0 {
                in_the_room(&app, &right_cards);
            } else {
                stacked_in_the_room(&app, &right_cards);
                let (properties, results) = (app.layout["context:properties"], app.layout["context:results"]);
                let folded = kit::panel_runtime::HostMetrics::default().header_height;
                assert!((properties.height() - folded).abs() < 0.5, "Properties folds to its header: {properties:?}");
                assert!(results.height() >= kit::header_height(), "Results, picked last, keeps its whole header: {results:?}");
            }
        }
    }

    /// A form's primary button is Create, Apply or Run after its command.
    #[test]
    fn a_forms_action_is_named_after_it() {
        assert_eq!(action_label("model.material.create", false), "Create");
        assert_eq!(action_label("model.material.create", true), "Apply");
        assert_eq!(action_label("model.material.edit", false), "Apply");
        assert_eq!(action_label("solve.static", false), "Run");
    }

    /// Picking a part instance's body shows its Selection card in the Inspector, row by row.
    #[test]
    fn a_picked_part_shows_its_card() {
        let place = |id: &str, name: &str, component: &str, parent: Option<&str>, bodies: &[&str]| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: Vec::new(),
            name: name.into(),
            path: String::new(),
            component: component.into(),
            parent: parent.map(str::to_string),
            transform: [1.0, 0.0, 0.0, 0.04, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            bodies: bodies.iter().map(|b| b.to_string()).collect(),
            visible: true,
            suppressed: false,
        };
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let jaws = vec![
            place("1", "Clamp:1", "Clamp", None, &[]),
            place("1/2", "Jaw:1", "Jaw", Some("1"), &["J1"]),
            place("1/3", "Jaw:2", "Jaw", Some("1"), &["J2"]),
        ];
        app.session.model.set_instances(jaws).unwrap();
        assert!(inspector_heading(&app).is_none());
        let body = fieldcraft_model::GeometryRef::body("J2").unwrap();
        app.select([selection::Item::Geometry(body)], selection::Mode::Replace);
        assert_eq!(inspector_heading(&app).map(|(_, title)| title).as_deref(), Some("Jaw:2 · part instance"));
        // A definition's name leads its heading, so a narrow header keeps it.
        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210e9, "poisson": 0.3}})).unwrap();
        app.select_definition(Some((Def::Material, "Steel".into())));
        assert_eq!(inspector_heading(&app).map(|(_, title)| title).as_deref(), Some("Steel · material"));
        app.select_definition(None);
        app.select([selection::Item::Geometry(fieldcraft_model::GeometryRef::body("J2").unwrap())], selection::Mode::Replace);
        let ctx = egui::Context::default();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        assert!(app.layout.contains_key("context:part"), "{:?}", app.layout.keys());
        for row in ["Part", "In", "Position", "Rotation", "Bodies", "Mesh", "Section"] {
            assert!(solidcraft_ui_registry::rect_of(&format!("dialog:row:{row}")).is_some(), "row {row}");
        }
    }

    /// A card shows its body in the room it is given, also after a window too short for it or
    /// another card taking the first place (F1: Results under a newly opened form showed only
    /// its header).
    #[test]
    fn a_card_shows_its_body_after_the_stack_changes() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        app.run("results.deformed", json!({"step": "Load"})).expect("results");
        frames_at(&mut app, &ctx, vec2(1280.0, 420.0), 3);
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        app.start(RESULTS_FORM).expect("Save Render");
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        let results = app.layout["context:results"];
        let step = solidcraft_ui_registry::rect_of("dialog:row:Step").expect("the Results card's Step row");
        assert!(results.contains_rect(step), "Step {step:?} shows in Results {results:?}");
    }

    /// Without a form the reply is the active inspector item, and without a reply the selection's
    /// properties; Results stays below in Zone::Right.
    #[test]
    fn without_a_form_the_reply_then_the_properties_lead() {
        let ctx = egui::Context::default();
        let mut app = everything();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        let keys: Vec<&str> = drawn(&app).iter().map(|c| c.0).collect();
        assert_eq!(keys, ["context:reply", "context:results"]);
        app.reply = None;
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        let keys: Vec<&str> = drawn(&app).iter().map(|c| c.0).collect();
        assert_eq!(keys, ["context:properties", "context:results"]);
        in_the_room(&app, &drawn(&app));
    }

    /// The keys of the cards drawn after a few frames of the tests' window.
    fn shown(app: &mut ModelApp, ctx: &egui::Context) -> Vec<&'static str> {
        frames_at(app, ctx, vec2(1280.0, 800.0), 3);
        drawn(app).iter().map(|c| c.0).collect()
    }

    /// A form of the Results workspace (Save Render, with a Name field): opened over results,
    /// they stay drawn beside it.
    const RESULTS_FORM: &str = "results.render.save";

    /// The solved cantilever with its results up.
    fn with_results() -> ModelApp {
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        app.run("results.deformed", json!({"step": "Load"})).expect("results");
        app
    }

    fn steel() -> Option<(Def, String)> {
        Some((Def::Material, "Steel".into()))
    }

    /// The newest card takes the first place and the one it displaces closes (review2 of
    /// pr/ux-right-cards): Model Info's reply, then Steel selected in the browser, shows Steel's
    /// properties, and the reply is gone, not hidden.
    #[test]
    fn a_selection_after_a_reply_takes_its_place() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.run("model.info", json!({})).expect("Model Info");
        assert_eq!(shown(&mut app, &ctx), ["context:reply", "context:results"]);
        app.select_definition(steel());
        assert_eq!(shown(&mut app, &ctx), ["context:properties", "context:results"]);
        assert!(app.reply.is_none(), "the reply is closed");
    }

    /// A selection made while a form is open feeds its Target row: the form keeps its place.
    #[test]
    fn a_selection_leaves_an_open_form() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.start(RESULTS_FORM).expect("Save Render");
        assert_eq!(shown(&mut app, &ctx), ["context:form", "context:results"]);
        app.select_definition(steel());
        assert_eq!(shown(&mut app, &ctx), ["context:form", "context:properties", "context:results"]);
        assert!(app.dialog.is_some() && app.selected == steel(), "the form stays and Steel is selected");
    }

    /// A form opened over a selection's properties takes the transient slot while the definition
    /// stays selected in Inspector.
    #[test]
    fn a_form_after_a_selection_takes_its_place() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.select_definition(steel());
        assert_eq!(shown(&mut app, &ctx), ["context:properties", "context:results"]);
        app.start(RESULTS_FORM).expect("Save Render");
        assert_eq!(shown(&mut app, &ctx), ["context:form", "context:properties", "context:results"]);
        assert_eq!(app.selected, steel(), "the definition stays selected");
    }

    /// A click as a hand makes it at `at`: move there, press, release, a frame each.
    fn click(app: &mut ModelApp, ctx: &egui::Context, at: egui::Pos2) {
        let button = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        frame(app, ctx, vec![egui::Event::PointerMoved(at)]);
        frame(app, ctx, vec![button(true)]);
        frame(app, ctx, vec![button(false)]);
        frame(app, ctx, vec![]);
    }

    /// A report arriving while a form is open shows in Inspector while the form stays in its
    /// transient slot with what was typed in it.
    #[test]
    fn a_reply_leaves_an_open_form_and_what_was_typed_in_it() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.start(RESULTS_FORM).expect("Save Render");
        assert_eq!(shown(&mut app, &ctx), ["context:form", "context:results"]);
        let opening = app.dialog.as_ref().map(|d| d.opening).expect("the form");
        let name = egui::Id::unique(("fc_form", egui::Id::unique(("fc_form", RESULTS_FORM, opening)), "name"));
        ctx.memory_mut(|m| m.request_focus(name));
        frame(&mut app, &ctx, vec![]);
        frame(&mut app, &ctx, vec![egui::Event::Text("Push".into())]);
        frame(&mut app, &ctx, vec![]);
        let typed = |app: &ModelApp| app.dialog.as_ref().map(|d| (d.command, d.opening, d.text.contains("Push")));
        let before = typed(&app);
        assert!(before.is_some_and(|(_, _, pushed)| pushed), "typed into the form: {:?}", app.dialog.as_ref().map(|d| &d.text));
        for report in ["model.check", "model.info"] {
            app.run(report, json!({})).expect("the report");
            assert_eq!(shown(&mut app, &ctx), ["context:form", "context:reply", "context:results"], "{report}");
            assert_eq!(typed(&app), before, "{report}: the form stays, with what was typed in it");
        }
    }

    #[test]
    fn vol_file_field_accepts_a_pasted_path() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.open_form("mesh.export.vol", json!({"path": ""}));
        shown(&mut app, &ctx);
        let opening = app.dialog.as_ref().unwrap().opening;
        let id = egui::Id::unique(("fc_form", egui::Id::unique(("fc_form", "mesh.export.vol", opening)), "path"));
        ctx.memory_mut(|m| m.request_focus(id));
        frame(&mut app, &ctx, vec![]);
        frame(&mut app, &ctx, vec![egui::Event::Paste("/mesh output/coil.vol".into())]);
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!(params["path"], "/mesh output/coil.vol");
    }

    #[test]
    fn read_deck_browse_button_picks_file_and_submits_deck_read() {
        let dir = crate::files::tests::temp("context-deck-browse");
        let deck_str = crate::files::tests::input_deck(&dir);

        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let picked = deck_str.clone();
        let requests = std::rc::Rc::new(std::cell::RefCell::new(Vec::new()));
        let seen = requests.clone();
        app.services.pick_file = Some(Box::new(move |request| {
            seen.borrow_mut().push(request);
            let path = picked.clone();
            Box::pin(async move { Some(path) })
        }));

        app.start("deck.read").unwrap();
        let ctx = egui::Context::default();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);

        let panel = app.layout.get("context").copied().expect("context panel is drawn");
        let browse = solidcraft_ui_registry::rects("dialog:button:")
            .into_iter()
            .find(|(k, _)| k.ends_with(":Browse…"))
            .map(|(_, r)| r)
            .expect("Browse… button is drawn");
        let opening = app.dialog.as_ref().unwrap().opening;
        let path_id = egui::Id::unique(("fc_form", egui::Id::unique(("fc_form", "deck.read", opening)), "path"));
        let path_rect = ctx.read_response(path_id).expect("path text box is drawn").rect;
        assert!(panel.contains_rect(browse), "Browse… stays inside the form card: {browse:?} in {panel:?}");
        assert!(browse.left() >= path_rect.right() - 1.0, "Browse… sits beside the path text box: {browse:?} vs {path_rect:?}");
        assert!((browse.center().y - path_rect.center().y).abs() < 2.0, "Browse… aligns with the path text box: {browse:?} vs {path_rect:?}");
        assert_eq!(solidcraft_ui_registry::count_of("dialog:ok:enabled"), Some(0.0), "OK waits for a path");

        click(&mut app, &ctx, browse.center());
        app.logic(&ctx);
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 2);

        assert_eq!(requests.borrow().as_slice(), &[crate::FilePicker::Open { filters: crate::files::deck_filters() }]);
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!(params["format"], "abaqus");
        assert_eq!(params["path"], deck_str);
        assert_eq!(solidcraft_ui_registry::count_of("dialog:ok:enabled"), Some(1.0), "OK enables once path is picked");

        let ok = solidcraft_ui_registry::rect_of("dialog:ok").expect("OK button");
        click(&mut app, &ctx, ok.center());
        assert!(app.loading.is_some(), "OK submits deck.read as a background job");
        app.wait_loaded();
        assert!(app.dialog.is_none(), "successful deck.read closes the form");
        assert_eq!(app.reply.as_ref().map(|r| r.command.as_str()), Some("deck.read"));
        assert_eq!(app.session.model.elements().len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn read_deck_browse_button_is_disabled_without_picker() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.start("deck.read").unwrap();
        let ctx = egui::Context::default();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);

        let browse = solidcraft_ui_registry::rects("dialog:button:")
            .into_iter()
            .find(|(k, _)| k.ends_with(":Browse…"))
            .map(|(_, r)| r)
            .expect("Browse… button is drawn even without a picker");
        click(&mut app, &ctx, browse.center());
        assert!(app.picker.is_none());
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("deck.read"));
    }

    /// Show on a row of Check Model selects what it names and keeps the report open above the
    /// selected definition's properties.
    #[test]
    fn show_on_a_reports_row_keeps_the_report_open() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        for name in ["A", "B"] {
            app.run("model.set.create", json!({"name": name, "nodes": [1]})).expect("a set");
        }
        app.run("model.check", json!({})).expect("Check Model");
        assert_eq!(shown(&mut app, &ctx), ["context:reply"]);
        let shows = || {
            let mut shows: Vec<Rect> =
                solidcraft_ui_registry::rects("dialog:button:").into_iter().filter(|(k, _)| k.ends_with(":Show")).map(|(_, r)| r).collect();
            shows.sort_by(|a, b| a.top().total_cmp(&b.top()));
            shows
        };
        let first = shows();
        assert!(first.len() >= 2, "a Show for each problem of the sets: {first:?}");
        click(&mut app, &ctx, first[0].center());
        assert_eq!(app.selected, Some((Def::Set, "A".to_string())), "Show selects the set its row names");
        assert!(app.reply.as_ref().is_some_and(|r| r.command == "model.check"), "the report stays open");
        assert_eq!(shown(&mut app, &ctx), ["context:reply", "context:properties"]);
        in_the_room(&app, &drawn(&app));
        let report = app.layout["context:reply"];
        let rest = shows();
        assert_eq!(rest.len(), first.len(), "every row stays in the report");
        assert!(rest.first().is_some_and(|r| report.contains_rect(*r)), "the row shown stays in view: {rest:?} in {report:?}");
    }

    /// A command that cannot run yet is a toast over the view, not a card; a selection after it
    /// closes it.
    #[test]
    fn a_refusal_is_a_toast_and_a_selection_closes_it() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        let refused = fieldcraft_engine::find_command("results.xy").and_then(|spec| fieldcraft_engine::Session::default().availability(spec).err());
        app.refuse(refused.expect("XY Plot cannot run on an empty model"));
        assert_eq!(shown(&mut app, &ctx), ["context:results"]);
        assert!(app.layout.contains_key("toast"), "the refusal's toast");
        app.select_definition(steel());
        assert_eq!(shown(&mut app, &ctx), ["context:properties", "context:results"]);
        assert!(app.refused.is_none(), "the refusal is closed");
    }

    /// A transient form stays fixed where it opened, and persistent panels restore at identical
    /// coordinates on a fresh context.
    #[test]
    fn a_card_stays_where_it_is() {
        let ctx = egui::Context::default();
        let mut app = everything();
        app.reply = None;
        app.start("model.material.create").unwrap();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        let before = drawn(&app);
        let form = app.layout["context:form"];
        let grip = form.center_top() + egui::vec2(-40.0, kit::header_height() / 2.0);
        drag(&mut app, &ctx, grip, grip + egui::vec2(-300.0, 120.0));
        assert_eq!(drawn(&app), before, "dragging a transient form header moves nothing");
        let fresh = egui::Context::default();
        frames_at(&mut app, &fresh, vec2(1280.0, 800.0), 3);
        assert_eq!(drawn(&app), before, "another context draws them in the same place");
    }

    /// On a 1440×900 window the form takes the left column in the browser's place, and the view's
    /// content starts a gap right of it.
    #[test]
    fn wide_window_places_the_form_in_the_left_column() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.start(RESULTS_FORM).unwrap();
        frames_at(&mut app, &ctx, vec2(1440.0, 900.0), 3);
        let form = app.layout["context:form"];
        let gap = kit::Container::new(&ctx, kit::Surface::Panel).gap();
        assert!(!app.layout.contains_key("browser"), "the browser gives the form its place");
        assert!(form.left() <= 2.0 * gap && (form.width() - FORM_WIDTH).abs() < 1.0, "{form:?}");
        assert_eq!(app.shell.left_column_right, Some(form.right()));
        let content = crate::viewport::beside_card(&app, app.layout["viewport"]);
        assert!((content.left() - (form.right() + gap)).abs() < 1.0, "{content:?} beside {form:?}");
    }

    /// The left column with a form, `gap` from the window's chrome: from the browser's left edge,
    /// [`FORM_WIDTH`] wide, from under the ribbon to above History; the view's content beside it.
    fn in_the_left_column(app: &ModelApp, gap: f32, form: Rect) {
        let (ribbon, history, view) = (app.layout["ribbon"], app.layout["timeline"], app.layout["viewport"]);
        assert!(form.left() <= 2.0 * gap && (form.width() - FORM_WIDTH).abs() < 1.0, "{form:?}");
        assert!((form.top() - (ribbon.bottom() + gap)).abs() <= gap, "under the ribbon: {form:?} {ribbon:?}");
        assert!((form.bottom() - (history.top() - gap)).abs() < 1.0, "the column's full height: {form:?} above {history:?}");
        let content = crate::viewport::beside_card(app, view);
        assert!(!content.intersects(form), "the view's content {content:?} clear of {form:?}");
        let (ok, cancel) = (solidcraft_ui_registry::rect_of("dialog:ok"), solidcraft_ui_registry::rect_of("dialog:cancel"));
        for button in [ok, cancel] {
            let button = button.expect("the form's buttons");
            assert!(form.contains_rect(button) && form.bottom() - button.bottom() < kit::header_height(), "at its foot: {button:?} in {form:?}");
        }
    }

    /// A command's form, and the set form, open in the browser's place: the left column's full
    /// height with its buttons at its foot, the view's content beside it; the browser comes back
    /// where it was on Cancel and after Create.
    #[test]
    fn a_form_opens_in_the_browsers_place() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let _ = app.run_script(&fieldcraft_engine::sample::cantilever_mesh());
        // The size `click` draws at.
        let size = vec2(1280.0, 800.0);
        frames_at(&mut app, &ctx, size, 2);
        let browser = app.layout["browser"];
        let gap = kit::Container::new(&ctx, kit::Surface::Panel).gap();
        for command in ["model.material.create", "model.set.create"] {
            app.start(command).unwrap();
            frames_at(&mut app, &ctx, size, 3);
            assert!(!app.layout.contains_key("browser"), "{command}: the browser gives way");
            let form = app.layout["context:form"];
            assert!((form.left() - browser.left()).abs() < 1.0 && (form.top() - browser.top()).abs() < 1.0, "{command}: {form:?} at {browser:?}");
            in_the_left_column(&app, gap, form);
            let cancel = solidcraft_ui_registry::rect_of("dialog:cancel").expect("Cancel");
            click(&mut app, &ctx, cancel.center());
            frames_at(&mut app, &ctx, size, 2);
            assert!(app.dialog.is_none(), "{command}: Cancel closes it");
            assert_eq!(app.layout.get("browser"), Some(&browser), "{command}: the browser is back where it was");
        }
        app.start("model.set.create").unwrap();
        app.select([selection::Item::Node(1)], selection::Mode::Replace);
        let mut params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        params["name"] = json!("Root");
        app.dialog.as_mut().unwrap().text = params.to_string();
        frames_at(&mut app, &ctx, size, 2);
        app.run_dialog().expect("Create");
        frames_at(&mut app, &ctx, size, 2);
        assert!(app.dialog.is_none() && app.session.model.set("Root").is_some(), "Create made the set and closed the form");
        // The new set adds a row: the card is back at its place, taller.
        let back = app.layout.get("browser").copied().expect("the browser is back after Create");
        assert_eq!((back.left_top(), back.width()), (browser.left_top(), browser.width()));
    }

    /// On a narrow 960×600 window the form still takes the left column, never the view's content.
    #[test]
    fn narrow_window_keeps_the_form_in_the_left_column() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.start("model.material.create").unwrap();
        frames_at(&mut app, &ctx, vec2(960.0, 600.0), 3);
        let form = app.layout["context:form"];
        let gap = kit::Container::new(&ctx, kit::Surface::Panel).gap();
        in_the_left_column(&app, gap, form);
    }

    /// At a 1240 pt window with results up and the set form picking, nothing overlaps: the form,
    /// the slim Select bar, the compass, the Study card and the legend.
    #[test]
    fn nothing_overlaps_at_a_1240_window() {
        let ctx = egui::Context::default();
        let mut app = with_results();
        app.start("model.set.create").unwrap();
        // The set form brings its Geometry tab; back on Results it keeps picking over the plot.
        app.ui.select_workspace(fieldcraft_engine::catalogue::Workspace::Results);
        frames_at(&mut app, &ctx, vec2(1240.0, 800.0), 4);
        assert!(crate::viewport::picking_line(&app).is_some(), "the bar is the slim one");
        let names = ["context:form", "selection_bar", "axis_view", "study", "legend"];
        let drawn: Vec<(&str, Rect)> =
            names.iter().map(|n| (*n, app.layout.get(*n).copied().unwrap_or_else(|| panic!("{n} is drawn: {:?}", app.layout.keys())))).collect();
        for (i, (a, ra)) in drawn.iter().enumerate() {
            for (b, rb) in &drawn[i + 1..] {
                assert!(!ra.intersects(*rb), "{a} {ra:?} over {b} {rb:?}");
            }
        }
        let content = crate::viewport::beside_card(&app, app.layout["viewport"]);
        let (bar, line) = (app.layout["selection_bar"], app.layout["selection_bar:picking"]);
        assert!(content.contains_rect(bar) && bar.contains_rect(line), "the slim bar is whole in the view's content: {bar:?} {line:?} {content:?}");
    }

    /// A refusal while a form is open leaves the form whole in the left column: the refusal is a
    /// toast, not a card stacked over it.
    #[test]
    fn a_refusal_beside_a_form_leaves_the_form_whole() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.start("model.material.create").unwrap();
        let before = {
            frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
            app.layout["context:form"]
        };
        let refused = fieldcraft_engine::find_command("results.xy").and_then(|spec| fieldcraft_engine::Session::default().availability(spec).err());
        app.refuse(refused.expect("XY Plot cannot run on an empty model"));
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        assert_eq!(app.layout["context:form"], before, "the form keeps its place");
        assert!(!app.layout.contains_key("context:refused"), "no refusal card");
    }

    /// New Load beside Results: its header, OK and Cancel show whole in its card, and its fields
    /// scroll inside its body when the window is shorter, every one reachable (W1 "Right cards").
    #[test]
    fn new_load_beside_results_keeps_its_header_and_buttons() {
        for height in [800.0, 500.0] {
            let ctx = egui::Context::default();
            let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
            app.run("results.deformed", json!({"step": "Load"})).expect("results");
            app.start("model.load.create").expect("New Load");
            frames_at(&mut app, &ctx, vec2(1280.0, height), 3);
            let form = app.layout["context:form"];
            let history = app.layout["timeline"];
            for part in ["dialog:header", "dialog:ok", "dialog:cancel"] {
                let rect = solidcraft_ui_registry::rects(part).first().map(|r| r.1).unwrap_or_else(|| panic!("{part} is drawn at {height}"));
                assert!(form.contains_rect(rect) && rect.bottom() <= history.top(), "{part} {rect:?} in {form:?} at {height}");
            }
            let body = solidcraft_ui_registry::rect_of("dialog:body:viewport").expect("the form's body");
            assert!(body.height() >= solidcraft_theme::Tokens::get().control_height, "the fields have room to scroll in: {body:?}");
            assert!(
                body.bottom() <= history.top() && form.x_range().contains(body.left()) && form.x_range().contains(body.right()),
                "{body:?} in {form:?}"
            );
        }
    }

    /// A card's values start at one column, after its longest name (A3-5).
    #[test]
    fn card_values_share_one_column() {
        let ctx = egui::Context::default();
        let rows: Vec<(String, String)> =
            [("Elasticity", "isotropic"), ("Young's modulus", "210000 MPa"), ("Poisson's ratio", "0.3"), ("Density", "7.85e-9 t/mm³")]
                .iter()
                .map(|(a, b)| (a.to_string(), b.to_string()))
                .collect();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            ui.set_max_width(inner_width());
            solidcraft_ui_registry::clear_handles();
            property_grid(ui, "t", &rows);
        });
        out.textures_delta.clear();
        let lefts: Vec<f32> =
            rows.iter().filter_map(|(k, _)| solidcraft_ui_registry::rect_of(&format!("dialog:control:{k}"))).map(|r| r.left()).collect();
        assert_eq!(lefts.len(), rows.len());
        assert!(lefts.iter().all(|l| (l - lefts[0]).abs() < 0.5), "{lefts:?}");
    }

    /// Every text `shapes` draws inside `within`.
    fn texts_in(shapes: &[egui::epaint::ClippedShape], within: egui::Rect) -> Vec<String> {
        fn walk(shape: &egui::Shape, within: egui::Rect, out: &mut Vec<String>) {
            match shape {
                egui::Shape::Text(t) if within.intersects(t.galley.rect.translate(t.pos.to_vec2())) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, within, out)),
                _ => {}
            }
        }
        let mut out = Vec::new();
        shapes.iter().for_each(|c| walk(&c.shape, within, &mut out));
        out
    }

    /// Opens each `(command, parameters)` form on the meshed cantilever, one over the last as a
    /// click on another entry does, and lists every text drawn in its card that is JSON or a
    /// command id: "Edit as JSON", raw parameter documentation, an id under the title, a value
    /// shown as JSON text (owner, 2026-11-15).
    fn json_or_ids_shown(forms: impl IntoIterator<Item = (&'static fieldcraft_engine::CommandSpec, serde_json::Map<String, Value>)>) -> Vec<String> {
        let mut session = fieldcraft_engine::Session::default();
        session.run_script(&fieldcraft_engine::sample::cantilever_mesh()).expect("the cantilever sample");
        let ids: Vec<&str> = fieldcraft_engine::commands().iter().map(|c| c.id).collect();
        let mut seen = Vec::new();
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(session);
        for (n, (spec, filled)) in forms.into_iter().enumerate() {
            app.open_form(spec.id, Value::Object(filled));
            frame(&mut app, &ctx, vec![]);
            let raw =
                egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))), ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
            out.textures_delta.clear();
            let Some(panel) = app.layout.get("context").copied() else {
                seen.push(format!("{} (form {n}): no form drawn", spec.id));
                continue;
            };
            for text in texts_in(&out.shapes, panel) {
                if text.contains(['{', '[']) || text.contains("JSON") || ids.iter().any(|id| text.contains(id)) {
                    seen.push(format!("{} (form {n}): {text:?}", spec.id));
                }
            }
        }
        seen
    }

    /// The forms holding every shape of field ([`crate::form::tests::representatives`]: each
    /// kind, both sides of every name-or, every kind of option and variant), each with a value
    /// in every field, show no JSON text and no command id in their card as a window shows it.
    /// An empty field draws nothing, so it would hide a value shown as JSON text. A field
    /// scrolled out of the card is drawn by `form::tests::every_field_has_a_widget`, which
    /// checks every example of every form's fields for JSON text.
    #[test]
    fn no_form_shows_json_or_a_command_id() {
        let seen = json_or_ids_shown(crate::form::tests::representatives());
        assert!(seen.is_empty(), "{} texts:\n{}", seen.len(), seen.join("\n"));
    }

    /// Every example of every command's form (every variant and option of each) shows no JSON
    /// text and no command id: the whole walk of [`no_form_shows_json_or_a_command_id`].
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
    fn no_example_of_any_form_shows_json_or_a_command_id() {
        let all = fieldcraft_engine::commands()
            .iter()
            .filter_map(|c| c.form.filter(|f| !f.is_empty()).map(|f| (c, f)))
            .flat_map(|(c, f)| crate::form::tests::examples(f).into_iter().map(move |e| (c, e)));
        let seen = json_or_ids_shown(all);
        assert!(seen.is_empty(), "{} texts:\n{}", seen.len(), seen.join("\n"));
    }

    /// Lists and objects read as words, never as JSON.
    #[test]
    fn values_are_worded() {
        assert_eq!(value_text(&json!([1, 2])), "1, 2");
        assert_eq!(value_text(&json!(true)), "yes");
        assert_eq!(value_text(&json!([])), "none");
        assert_eq!(value_text(&json!({"yaw": 30, "pitch_angle": -20})), "Pitch angle −20; yaw 30");
        assert_eq!(value_text(&json!([[0, 0, 1], [1, 0, 0]])), "(0, 0, 1), (1, 0, 0)");
        assert_eq!(value_text(&json!([{"a": 1}, {"a": 2}])), "2 items");
        assert_eq!(value_text(&json!({"to": {"x": 1}, "names": ["A", "B"]})), "Names A, B; to (x 1)");
        for v in [json!({"a": {"b": {"c": {"d": [1, {"e": null}]}}}}), json!([[[1]]]), json!({"s": "x"})] {
            let text = value_text(&v);
            assert!(!text.contains(['{', '}', '[', ']', '"']), "{v} → {text}");
        }
    }

    #[test]
    fn inspector_active_rejects_stale_definition_without_building_rows() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210e9, "poisson": 0.3}})).unwrap();
        app.select_definition(Some((Def::Material, "Steel".into())));
        assert!(inspector_active(&app));

        app.run("model.material.delete", json!({"name": "Steel"})).unwrap();
        assert!(!inspector_active(&app));
    }

    #[test]
    fn long_values_are_shortened() {
        assert_eq!(value_text(&json!("Steel")), "Steel");
        assert_eq!(value_text(&Value::Null), "—");
        let long = json!((0..500).collect::<Vec<_>>());
        assert!(value_text(&long).starts_with("500 items: 0, 1, 2"));
        let text = json!({"a": "x".repeat(400)});
        assert!(value_text(&text).ends_with('…') && value_text(&text).chars().count() == 161);
    }

    #[test]
    fn contact_dialog_offers_one_click_switch_to_nonlinear_static() {
        let ctx = egui::Context::default();
        let mut s = fieldcraft_engine::Session::default();
        s.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let mut app = ModelApp::new(s);
        app.start("interaction.contact.pair").unwrap();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        let btn = solidcraft_ui_registry::rect_of("dialog:button::Switch `Load` to nonlinear static")
            .expect("the 1-click nonlinear static offer in the contact dialog");
        click(&mut app, &ctx, btn.center());
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 2);
        assert!(app.dialog.as_ref().is_some_and(|d| d.command == "interaction.contact.pair"), "the contact dialog stays open");
        assert!(
            matches!(
                app.session.model.step("Load").unwrap().procedure,
                fieldcraft_model::Procedure::NonlinearStatic(ref n) if !n.nonlinear_geometry && n.initial_increment == 1.0
            ),
            "{:?}",
            app.session.model.step("Load").unwrap().procedure
        );
        assert!(
            solidcraft_ui_registry::rect_of("dialog:button::Switch `Load` to nonlinear static").is_none(),
            "the warning and button clear once the step is nonlinear static"
        );
    }

    #[test]
    fn model_check_offers_one_click_switch_to_nonlinear_static() {
        let ctx = egui::Context::default();
        let mut s = fieldcraft_engine::Session::default();
        s.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let mut app = ModelApp::new(s);
        app.run("interaction.contact.general", json!({"name": "all"})).unwrap();
        app.run("model.check", json!({})).unwrap();
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 3);
        let diags = app.reply.as_ref().unwrap().value["diagnostics"].as_array().unwrap();
        assert!(
            diags.iter().any(|d| d["subject"] == "step `Load`"
                && d["message"]
                    == "contact needs a nonlinear static step: change step `Load`'s procedure (one increment is enough for small sliding)"),
            "{diags:?}"
        );
        let btn = solidcraft_ui_registry::rect_of("dialog:button::Switch `Load` to nonlinear static")
            .expect("the 1-click nonlinear static offer in model.check");
        click(&mut app, &ctx, btn.center());
        frames_at(&mut app, &ctx, vec2(1280.0, 800.0), 2);
        assert!(
            matches!(
                app.session.model.step("Load").unwrap().procedure,
                fieldcraft_model::Procedure::NonlinearStatic(ref n) if !n.nonlinear_geometry && n.initial_increment == 1.0
            ),
            "{:?}",
            app.session.model.step("Load").unwrap().procedure
        );
        let reply = app.reply.as_ref().expect("model.check stays open and refreshes");
        assert_eq!(reply.command, "model.check");
        let after = reply.value["diagnostics"].as_array().unwrap();
        assert!(!after.iter().any(|d| d["message"].as_str().is_some_and(|m| m.contains("contact needs a nonlinear static step"))), "{after:?}");
        assert!(
            solidcraft_ui_registry::rect_of("dialog:button::Switch `Load` to nonlinear static").is_none(),
            "the 1-click button clears once the step is nonlinear static"
        );
    }

    /// A step form's header shows its procedure's icon as it changes (#1586).
    #[test]
    fn a_step_forms_icon_follows_its_procedure() {
        let of = |v: serde_json::Value| form_icon("model.step.create", v.as_object().unwrap());
        assert_eq!(of(serde_json::json!({"procedure": {"type": "implicit_dynamic"}})), "model.step.implicit_dynamic");
        assert_eq!(of(serde_json::json!({"procedure": {"type": "static"}})), "model.step.create");
        assert_eq!(of(serde_json::json!({})), "model.step.create");
        assert_eq!(form_icon("model.load.create", &serde_json::Map::new()), "model.load.create");
    }
}
