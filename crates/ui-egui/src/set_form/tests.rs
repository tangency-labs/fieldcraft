//! Tests of the set form and the pick state it shares with the Select bar.

use serde_json::{Value, json};

use super::*;
use crate::selection::tests::bar;

fn app_with_bar() -> ModelApp {
    let mut session = fieldcraft_engine::Session::default();
    session.model = bar(4, 2, 2);
    ModelApp::new(session)
}

/// The window the tests draw.
const WINDOW: egui::Vec2 = egui::vec2(1920.0, 1080.0);

fn run(app: &mut ModelApp, ctx: &egui::Context, events: Vec<egui::Event>) -> Vec<(String, egui::Rect)> {
    let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, WINDOW)), events, ..Default::default() };
    let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
    out.textures_delta.clear();
    out.shapes
        .iter()
        .filter_map(|c| match &c.shape {
            egui::Shape::Text(t) => Some((t.galley.text().to_string(), t.galley.rect.translate(t.pos.to_vec2()))),
            _ => None,
        })
        .collect()
}

fn click(app: &mut ModelApp, ctx: &egui::Context, at: egui::Pos2) {
    let button = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
    run(app, ctx, vec![egui::Event::PointerMoved(at)]);
    run(app, ctx, vec![button(true)]);
    run(app, ctx, vec![button(false)]);
    run(app, ctx, vec![]);
}

fn click_target(app: &mut ModelApp, ctx: &egui::Context, name: &str) {
    run(app, ctx, vec![]);
    let at = solidcraft_ui_registry::rect_of(name).unwrap_or_else(|| panic!("`{name}` is drawn")).center();
    click(app, ctx, at);
}

fn params(app: &ModelApp) -> Value {
    serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap()
}

fn set_name(app: &mut ModelApp, name: &str) {
    let mut p = params(app);
    p["name"] = json!(name);
    app.dialog.as_mut().unwrap().text = p.to_string();
}

/// The form draws the selector, method, filters, picked box and name, each under its small label;
/// the generic schema's controls (body drop-down, Open Design, per-row Face/Edge/Vertex fields,
/// Nodes/Elements drop-downs, Use selection) and the section headings are gone.
#[test]
fn the_set_form_has_the_selector_and_not_the_schema_rows() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    app.start("model.set.create").unwrap();
    run(&mut app, &ctx, vec![]);
    let texts: Vec<String> = run(&mut app, &ctx, vec![]).into_iter().map(|t| t.0).collect();
    for shown in ["Geometry", "Mesh", "By", "Filter", "Bodies", "El. edges", "Click", "Ids", "Visible only", "All parts", "Name"] {
        assert!(texts.iter().any(|t| t == shown), "`{shown}` is drawn: {texts:?}");
    }
    assert!(texts.iter().any(|t| t.starts_with("Lasso") && t.contains(PLANNED)), "Lasso is greyed with its milestone: {texts:?}");
    assert!(texts.iter().any(|t| t.starts_with("Facing") && t.contains(PLANNED)), "Facing is greyed with its milestone: {texts:?}");
    for gone in [
        "Use selection",
        "Open Design",
        "Open Design…",
        "Body",
        "Face",
        "Edge",
        "Vertex",
        "Element faces",
        "Element edges",
        "Parameters",
        "Target",
        "PICK",
        "FILTER",
    ] {
        assert!(!texts.iter().any(|t| t == gone), "`{gone}` is gone: {texts:?}");
    }
}

/// Create waits for a pick and a name; once both are there it makes the set of exactly the pick.
#[test]
fn create_waits_until_named_and_picked() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    app.start("model.set.create").unwrap();
    set_name(&mut app, "");
    run(&mut app, &ctx, vec![]);
    assert_eq!(waits(&app), Some("Pick what the set holds"));
    set_name(&mut app, "Root");
    run(&mut app, &ctx, vec![]);
    assert_eq!(waits(&app), Some("Pick what the set holds"));
    click_target(&mut app, &ctx, "dialog:ok");
    assert!(app.session.model.sets().is_empty(), "nothing picked: no set");
    app.select([Item::Node(1), Item::Node(2)], Mode::Replace);
    set_name(&mut app, " ");
    run(&mut app, &ctx, vec![]);
    assert_eq!(waits(&app), Some("Name the set"));
    click_target(&mut app, &ctx, "dialog:ok");
    assert!(app.session.model.sets().is_empty(), "no name: no set");
    set_name(&mut app, "Root");
    run(&mut app, &ctx, vec![]);
    assert_eq!(waits(&app), None);
    assert_eq!(params(&app)["nodes"], json!([1, 2]), "the form's members are the selection");
    click_target(&mut app, &ctx, "dialog:ok");
    assert_eq!(app.session.model.set("Root").map(|s| s.nodes.clone()), Some(vec![1, 2]));
}

/// Create takes the picks as they are when it runs, also ones changed after the form last drew
/// (Ids typed in the frame whose Enter submits).
#[test]
fn create_takes_the_picks_as_they_are() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    app.start("model.set.create").unwrap();
    app.select([Item::Node(1)], Mode::Replace);
    set_name(&mut app, "Root");
    run(&mut app, &ctx, vec![]);
    assert_eq!(params(&app)["nodes"], json!([1]));
    app.select([Item::Node(2)], Mode::Replace);
    app.submit_dialog();
    assert_eq!(app.session.model.set("Root").map(|s| s.nodes.clone()), Some(vec![2]));
}

/// Create waits while the Ids hold something that is not labels; Ids none of which is in the
/// mesh say so beside the field.
#[test]
fn ids_that_do_not_read_keep_create_waiting() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    app.start("model.set.create").unwrap();
    app.pick.filter = Filter::Nodes;
    app.pick.tool.by = By::Ids;
    set_ids(&mut app, "1");
    run(&mut app, &ctx, vec![]);
    assert_eq!(waits(&app), None);
    set_ids(&mut app, "1-");
    assert_eq!(waits(&app), Some("Type the Ids as labels and ranges"));
    click_target(&mut app, &ctx, "dialog:ok");
    assert!(app.session.model.sets().is_empty(), "no set of the Ids before the edit");
    set_ids(&mut app, "9999");
    let texts: Vec<String> = run(&mut app, &ctx, vec![]).into_iter().map(|t| t.0).collect();
    assert!(app.pick.selection.is_empty());
    assert!(texts.iter().any(|t| t == "1 id not in the mesh: 9999"), "{texts:?}");
}

/// A set filter whose set is deleted lets go, so picks are not all refused.
#[test]
fn a_deleted_sets_filter_lets_go() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    app.run("model.set.create", json!({"name": "S", "nodes": [1]})).unwrap();
    app.pick.tool.in_set = Some("S".into());
    app.logic(&ctx);
    assert_eq!(app.pick.tool.in_set.as_deref(), Some("S"));
    app.run("model.set.delete", json!({"name": "S"})).unwrap();
    app.logic(&ctx);
    assert_eq!(app.pick.tool.in_set, None);
}

/// An edited set's members become the selection once; after that the selection is the members.
#[test]
fn an_edited_set_loads_its_members_once() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    app.run("model.set.create", json!({"name": "Tip", "elements": [4, 8]})).unwrap();
    app.open_form("model.set.edit", json!({"name": "Tip", "elements": [4, 8]}));
    run(&mut app, &ctx, vec![]);
    assert_eq!(app.pick.selection.items().iter().cloned().collect::<Vec<_>>(), vec![Item::Element(4), Item::Element(8)]);
    app.clear_selection();
    run(&mut app, &ctx, vec![]);
    assert!(app.pick.selection.is_empty(), "not loaded again");
    assert_eq!(params(&app).get("elements"), None);
}

/// Ids pick the typed labels in the mesh and list the others; Ids is not offered for geometry.
#[test]
fn ids_pick_the_labels_in_the_mesh() {
    let mut app = app_with_bar();
    app.pick.filter = Filter::Elements;
    app.pick.tool.by = By::Ids;
    set_ids(&mut app, "1-3, 15-18");
    assert_eq!(app.pick.selection.len(), 5);
    assert_eq!(missing_line(&app.pick.tool.ids_missing), "2 ids not in the mesh: 17, 18");
    set_ids(&mut app, "1-");
    assert!(app.pick.tool.ids_error.is_some());
    assert_eq!(app.pick.selection.len(), 5, "a half-typed range keeps the pick");
    set_filter(&mut app, Filter::Nodes);
    assert_eq!(app.pick.tool.by, By::Ids);
    set_filter(&mut app, Filter::Faces);
    assert_eq!(app.pick.tool.by, By::Click, "Ids leaves for Click on a geometry kind");
    assert!(By::Ids.unavailable(Filter::Faces).is_some());
    let many: Vec<String> = (1..=10).map(|i| i.to_string()).collect();
    assert_eq!(missing_line(&many), "10 ids not in the mesh: 1, 2, 3, 4, 5, 6, 7, 8, …");
}

/// The form's selector and the Select bar are one state: while the form is open the slim bar names
/// the kind and method the form holds, a method chosen with the full bar's control shows in the
/// form's, and a filter chip set in the form names itself on the full bar's Filter button.
#[test]
fn the_selector_and_the_select_bar_stay_in_sync() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    app.start("model.set.create").unwrap();
    run(&mut app, &ctx, vec![]);
    let texts: Vec<String> = run(&mut app, &ctx, vec![]).into_iter().map(|t| t.0).collect();
    assert_eq!(texts.iter().filter(|t| t.starts_with("Lasso")).count(), 1, "the form holds the method; the slim bar names it: {texts:?}");
    assert!(!texts.iter().any(|t| t.contains("widget ID")), "every widget has its own id: {texts:?}");
    click_target(&mut app, &ctx, "set_form:pick:nodes");
    assert_eq!(app.pick.filter, Filter::Nodes);
    let texts: Vec<String> = run(&mut app, &ctx, vec![]).into_iter().map(|t| t.0).collect();
    assert_eq!(texts.iter().filter(|t| *t == "Nodes").count(), 1, "the form's segment, the browser away: {texts:?}");
    assert!(
        texts.iter().any(|t| t.starts_with("Picking nodes for ") && t.contains(" · Click · ")),
        "the slim bar names the kind and method: {texts:?}"
    );
    // The two controls side by side, as the bar and the form draw them.
    let controls = |app: &mut ModelApp, events: Vec<egui::Event>| {
        let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, WINDOW)), events, ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| {
            solidcraft_ui_registry::clear_handles();
            by_segment(app, ui, false);
            filter_button(app, ui);
            by_segment(app, ui, true);
        });
        out.textures_delta.clear();
    };
    let press = |app: &mut ModelApp, name: &str| {
        controls(app, vec![]);
        let at = solidcraft_ui_registry::rect_of(name).unwrap_or_else(|| panic!("`{name}` is drawn")).center();
        let button = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        controls(app, vec![egui::Event::PointerMoved(at)]);
        controls(app, vec![button(true)]);
        controls(app, vec![button(false)]);
    };
    press(&mut app, "selection_bar:by:box");
    assert_eq!(app.pick.tool.by, By::Box);
    press(&mut app, "set_form:by:ids");
    assert_eq!(app.pick.tool.by, By::Ids);
    press(&mut app, "set_form:by:click");
    assert_eq!(app.pick.tool.by, By::Click);
    click_target(&mut app, &ctx, "dialog:list:set_form:visible");
    assert!(app.pick.tool.through);
    assert_eq!(app.pick.tool.summary(app.pick.filter), "Through");
    let texts: Vec<String> = run(&mut app, &ctx, vec![]).into_iter().map(|t| t.0).collect();
    assert!(texts.iter().any(|t| t == "Through"), "the form's chip: {texts:?}");
    let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, WINDOW)), ..Default::default() };
    let mut out = ctx.run_ui(raw, |ui| {
        filter_button(&mut app, ui);
    });
    out.textures_delta.clear();
    let button: Vec<String> = out
        .shapes
        .iter()
        .filter_map(|c| match &c.shape {
            egui::Shape::Text(t) => Some(t.galley.text().to_string()),
            _ => None,
        })
        .collect();
    assert_eq!(button, ["Through"], "the bar's Filter button");
}

/// A mesh made of nodes and elements only (the test beam) has no geometry to pick: the form
/// and the Select bar offer the mesh kinds alone, and a geometry kind moves to its mesh counterpart.
#[test]
fn a_mesh_only_model_offers_no_geometry_kinds() {
    let ctx = egui::Context::default();
    let mut app = ModelApp::new(fieldcraft_engine::Session::default());
    app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
    assert_eq!(kinds_on_offer(&app), (false, true));
    app.pick.filter = Filter::Faces;
    app.start("model.set.create").unwrap();
    run(&mut app, &ctx, vec![]);
    let drawn = run(&mut app, &ctx, vec![]);
    // The form's own rows: the ribbon's workspace tabs also say "Geometry".
    let form = app.layout["context:form"];
    let texts: Vec<String> = drawn.into_iter().filter(|(_, r)| form.contains_rect(*r)).map(|t| t.0).collect();
    for gone in ["Geometry", "Bodies", "Vertices"] {
        assert!(!texts.iter().any(|t| t == gone), "`{gone}` is not offered: {texts:?}");
    }
    assert!(texts.iter().any(|t| t == "El. faces"), "the mesh kinds stay: {texts:?}");
    assert_eq!(app.pick.filter, Filter::ElementFaces, "Faces moves to element faces");
}

/// On a meshed design (the I-beam sample) a click on the part picks its body, a face and an edge,
/// and the set made of them holds geometry members.
#[test]
fn a_meshed_design_picks_its_body_face_and_edge() {
    let ctx = egui::Context::default();
    let mut app = ModelApp::new(fieldcraft_engine::Session::default());
    app.run("file.sample", json!({"name": "ibeam"})).unwrap();
    assert!(kinds_on_offer(&app).0, "the design's geometry is on offer");
    app.start("model.set.create").unwrap();
    for _ in 0..3 {
        run(&mut app, &ctx, vec![]);
    }
    let view = app.layout.get("viewport").copied().expect("the view is drawn");
    let proj = app.projector().expect("the view's projection");
    let bounds = app.display().bounds;
    // The part's centre for a body and a face; the corners of its box (an I-beam's flange
    // corners) for an edge.
    let (lo, hi) = (bounds.min, bounds.max);
    let corners = (0..8).map(|i| {
        fieldcraft_render::Vec3::new(if i & 1 == 0 { lo.x } else { hi.x }, if i & 2 == 0 { lo.y } else { hi.y }, if i & 4 == 0 { lo.z } else { hi.z })
    });
    let points: Vec<fieldcraft_render::Vec3> = std::iter::once(bounds.center()).chain(corners).collect();
    let on_screen = |p: fieldcraft_render::Vec3| proj.screen(p).map(|s| [s[0], s[1]]).filter(|s| view.contains(egui::pos2(s[0] as f32, s[1] as f32)));
    for filter in [Filter::Bodies, Filter::Faces, Filter::Edges] {
        let picked = points.iter().filter_map(|p| on_screen(*p)).find_map(|at| app.with_picker(|picker| picker.pick(&proj, at, filter)));
        let item = picked.unwrap_or_else(|| panic!("{filter:?} picks something on the part"));
        assert!(matches!(item, Item::Geometry(_)), "{filter:?} picks geometry: {item:?}");
        app.select([item], Mode::Add);
    }
    set_name(&mut app, "Beam");
    run(&mut app, &ctx, vec![]);
    click_target(&mut app, &ctx, "dialog:ok");
    let set = app.session.model.set("Beam").cloned().expect("the set is made");
    assert!(!set.geometry.is_empty(), "geometry members: {set:?}");
}

/// One frame with the workspace's keys handled first, as the window does.
fn run_keys(app: &mut ModelApp, ctx: &egui::Context, events: Vec<egui::Event>) -> Vec<String> {
    let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, WINDOW)), events, ..Default::default() };
    let mut out = ctx.run_ui(raw, |ui| {
        app.logic(&ui.ctx().clone());
        app.ui(ui);
    });
    out.textures_delta.clear();
    out.shapes
        .iter()
        .filter_map(|c| match &c.shape {
            egui::Shape::Text(t) => Some(t.galley.text().to_string()),
            _ => None,
        })
        .collect()
}

/// While the set form picks, the Select bar is one line naming the kind, the form, the method and
/// the count; a pick updates the count in the bar and the form; a first Esc drops the picks and
/// keeps the form, a second closes it and the full bar is back.
#[test]
fn the_slim_bar_reads_the_picking_and_esc_brings_the_full_bar_back() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    let form = fieldcraft_engine::find_command("model.set.create").expect("New Set").label;
    app.start("model.set.create").unwrap();
    run_keys(&mut app, &ctx, vec![]);
    let texts = run_keys(&mut app, &ctx, vec![]);
    let kind = app.pick.filter.label().to_lowercase();
    assert!(texts.contains(&format!("Picking {kind} for {form} · Click · 0 picked")), "{texts:?}");
    assert!(texts.iter().any(|t| t == "Esc closes"), "nothing picked yet: {texts:?}");
    assert!(app.layout.contains_key("selection_bar:picking") && !app.layout.contains_key("selection_bar:label"), "the slim bar, not the full one");
    app.select([Item::Node(1), Item::Node(2)], Mode::Replace);
    let texts = run_keys(&mut app, &ctx, vec![]);
    let kind = app.pick.filter.label().to_lowercase();
    assert!(texts.contains(&format!("Picking {kind} for {form} · Click · 2 picked")), "the bar's count: {texts:?}");
    assert!(texts.contains(&app.pick.selection.summary()), "the form's picked box: {texts:?}");
    assert!(texts.iter().any(|t| t == "Esc clears"), "{texts:?}");
    let esc = || egui::Event::Key { key: egui::Key::Escape, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::NONE };
    run_keys(&mut app, &ctx, vec![esc()]);
    run_keys(&mut app, &ctx, vec![]);
    assert!(app.dialog.is_some(), "the first Esc keeps the form");
    assert!(app.pick.selection.is_empty(), "the first Esc drops the picks");
    run_keys(&mut app, &ctx, vec![esc()]);
    let texts = run_keys(&mut app, &ctx, vec![]);
    assert!(app.dialog.is_none(), "the second Esc closes the form");
    assert!(!texts.iter().any(|t| t.starts_with("Picking ")), "{texts:?}");
    assert!(app.layout.contains_key("selection_bar:label") && !app.layout.contains_key("selection_bar:picking"), "the full bar is back");
}

/// A model form with a Target row slims the bar as the set form does; a form that picks nothing
/// leaves the full bar.
#[test]
fn a_form_slims_the_bar_only_when_it_picks() {
    let ctx = egui::Context::default();
    let mut app = app_with_bar();
    app.start("model.reference_point.create").unwrap();
    run(&mut app, &ctx, vec![]);
    let form = fieldcraft_engine::find_command("model.reference_point.create").expect("Reference Point").label;
    let line = crate::viewport::picking_line(&app).expect("the reference point picks its position");
    assert!(line.contains(&format!(" for {form} · ")), "{line}");
    app.close_dialog();
    app.start("model.material.create").unwrap();
    run(&mut app, &ctx, vec![]);
    assert_eq!(crate::viewport::picking_line(&app), None, "a material picks nothing");
}

/// Two tri3 shells in the plane z = 0, element 1's normal up and element 2's down.
fn app_with_plate() -> ModelApp {
    with_plate(fieldcraft_engine::Session::default())
}

/// The plate of [`app_with_plate`] in `session`.
fn with_plate(mut session: fieldcraft_engine::Session) -> ModelApp {
    let m = &mut session.model;
    for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0]), (4, [1.0, 1.0, 0.0])] {
        m.set_node(label, xyz).unwrap();
    }
    m.set_element(1, fieldcraft_model::ElementKind::Tri3, vec![1, 2, 3]).unwrap();
    m.set_element(2, fieldcraft_model::ElementKind::Tri3, vec![2, 3, 4]).unwrap();
    ModelApp::new(session)
}

/// The lines of the view's overlay drawn in the colour of load symbols: the shell side arrows
/// (five lines each).
fn side_lines(app: &mut ModelApp) -> usize {
    let load = crate::theme::Tokens::get(app.ui.dark).glyph_colors().load;
    app.overlay().1.lines.iter().filter(|l| l.color == load).count()
}

/// The set form shows the Shell side row; with a side, it says what the side loads and the view
/// marks each picked shell's side with an arrow before OK; a side the shells cannot take is
/// refused in the form, with no arrows (#1358).
#[test]
fn a_shell_side_is_previewed_before_ok() {
    let ctx = egui::Context::default();
    let mut app = app_with_plate();
    app.open_form("model.set.create", json!({"name": "Wall", "elements": [1, 2], "side": {"type": "positive"}}));
    // The first frame sizes the form without drawing it.
    run(&mut app, &ctx, vec![]);
    let texts = run(&mut app, &ctx, vec![]);
    assert!(texts.iter().any(|(t, _)| t.contains("Shell side")), "{texts:?}");
    assert!(texts.iter().any(|(t, _)| t.starts_with("Loads 2 shell faces")), "{texts:?}");
    assert_eq!(app.set_side_preview().unwrap().unwrap().len(), 2);
    assert_eq!(side_lines(&mut app), 10);
    // The plate is flat: it encloses nothing, so it has no inside.
    let mut p = params(&app);
    p["side"] = json!({"type": "inside"});
    app.dialog.as_mut().unwrap().text = p.to_string();
    assert!(app.set_side_preview().unwrap().is_err());
    let texts = run(&mut app, &ctx, vec![]);
    assert!(texts.iter().any(|(t, _)| t.contains("encloses no volume")), "{texts:?}");
    assert_eq!(side_lines(&mut app), 0);
}

/// A load selected in the browser marks the loaded side of its set's shells.
#[test]
fn a_selected_pressure_marks_its_side() {
    let mut app = app_with_plate();
    app.run("model.set.create", json!({"name": "Wall", "elements": [1, 2], "side": {"type": "negative"}})).unwrap();
    app.run("model.load.create", json!({"name": "P", "type": "pressure", "set": "Wall", "magnitude": 1})).unwrap();
    app.selected = None;
    assert_eq!(side_lines(&mut app), 0, "nothing selected");
    app.selected = Some((crate::browser::Def::Load, "P".into()));
    assert_eq!(side_lines(&mut app), 10);
    // A force form names its set as its target.
    app.selected = None;
    app.open_form("model.load.create", json!({"name": "F", "type": "force", "target": {"set": "Wall"}, "vector": [0, 0, 1]}));
    assert_eq!(side_lines(&mut app), 10, "the force form's target set");
}

/// A load form marks the shell faces it picked before OK makes their set, follows a new pick
/// under the same name, and leaves out the shells of a hidden body, whose mesh is not drawn.
#[test]
fn a_picked_pressure_marks_its_side_before_ok_and_hidden_shells_draw_none() {
    let mut app = app_with_plate();
    app.open_form("model.load.create", json!({"name": "P", "type": "pressure", "set": "P-set", "magnitude": 1}));
    assert_eq!(side_lines(&mut app), 0, "no such set yet");
    app.dialog.as_mut().unwrap().pending_set = Some(json!({"name": "P-set", "faces": [{"element": 1, "face": 1}, {"element": 2, "face": 2}]}));
    assert_eq!(side_lines(&mut app), 10);
    app.dialog.as_mut().unwrap().pending_set = Some(json!({"name": "P-set", "faces": [{"element": 1, "face": 2}]}));
    assert_eq!(side_lines(&mut app), 5, "the new pick");
    app.close_dialog();

    // Element 1 lies on a face of the design's body, element 2 on none.
    let mut app = with_plate(crate::results::tests::hanging_block());
    app.run("mesh.tag", json!({"geometry": {"body": "Block", "face": "side"}, "elements": [1]})).unwrap();
    app.run("model.set.create", json!({"name": "Wall", "elements": [1, 2], "side": {"type": "positive"}})).unwrap();
    app.selected = Some((crate::browser::Def::Set, "Wall".into()));
    assert_eq!(side_lines(&mut app), 10);
    app.run("view.hide", json!({"items": [{"kind": "body", "name": "Block"}]})).unwrap();
    assert_eq!(side_lines(&mut app), 5, "element 1 is hidden");
}

/// The Edit Load form previews the side it gives, on the shells picked in it now; one it clears
/// marks nothing, and one it leaves out keeps the region's. A pressure edited into a force does not
/// show the side its region keeps, which a force refuses.
#[test]
fn a_load_form_previews_the_side_it_gives_clears_or_keeps() {
    let mut app = app_with_plate();
    let load = json!({"name": "P", "type": "pressure", "region": {"elements": [1, 2]}, "side": {"type": "positive"}, "magnitude": 1});
    app.run("model.load.create", load).unwrap();
    let set = app.session.model.load("P").and_then(|l| l.set()).unwrap().to_string();
    let form = |side: Option<serde_json::Value>| {
        let mut p = json!({"name": "P", "type": "pressure", "set": set, "magnitude": 1});
        if let Some(side) = side {
            p["side"] = side;
        }
        p
    };
    app.open_form("model.load.edit", form(Some(json!({"type": "negative"}))));
    assert_eq!(side_lines(&mut app), 10);
    // Another pick under the same name.
    app.dialog.as_mut().unwrap().pending_set = Some(json!({"name": set, "elements": [1]}));
    assert_eq!(side_lines(&mut app), 5);
    app.open_form("model.load.edit", form(Some(serde_json::Value::Null)));
    assert_eq!(side_lines(&mut app), 0, "cleared");
    app.open_form("model.load.edit", form(None));
    assert_eq!(side_lines(&mut app), 10, "kept");
    app.close_dialog();

    let (_, edit) = app.def_edit(crate::browser::Def::Load, "P").unwrap();
    assert_eq!(edit["side"]["type"], "positive");
    app.run("model.load.edit", json!({"name": "P", "type": "force", "target": {"set": set}, "vector": [0, 0, 1]})).unwrap();
    let (command, edit) = app.def_edit(crate::browser::Def::Load, "P").unwrap();
    assert!(edit.get("side").is_none(), "{edit}");
    app.run(&command, edit).unwrap();
}

/// The preview reads the form's point in the input units, also when they change with the form
/// open: 500 is below a plate at 1 m in millimetres and above it in metres.
#[test]
fn a_shell_side_preview_follows_the_input_units() {
    use fieldcraft_model::units::{DisplaySystem, Preset};
    let mut session = fieldcraft_engine::Session::default();
    for (label, xyz) in [(1, [0.0, 0.0, 1.0]), (2, [1.0, 0.0, 1.0]), (3, [0.0, 1.0, 1.0])] {
        session.model.set_node(label, xyz).unwrap();
    }
    session.model.set_element(1, fieldcraft_model::ElementKind::Tri3, vec![1, 2, 3]).unwrap();
    let mut app = ModelApp::new(session);
    app.session.default_units = DisplaySystem::new(Preset::MmTonneS);
    app.open_form("model.set.create", json!({"name": "Plate", "elements": [1], "side": {"type": "towards", "point": [0, 0, 500]}}));
    let face = |app: &ModelApp| app.set_side_preview().unwrap().unwrap().first().map(|f| f.face);
    assert_eq!(face(&app), Some(2), "500 mm is below the plate: the side its normal points away from");
    app.session.default_units = DisplaySystem::new(Preset::MKgS);
    assert_eq!(face(&app), Some(1), "500 m is above it");
}
