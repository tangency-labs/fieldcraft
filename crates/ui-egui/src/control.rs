//! Programmatic control of the running app (agents, tests). The desktop app reads JSON lines
//! from its socket and hands each request here; replies are `{"ok": true, "result": …}` or
//! `{"ok": false, "error": "…"}`. docs/control-protocol.md lists the methods.
//!
//! Requests are untrusted input: numbers are checked and clamped, and nothing here panics.
//! Adapted from SolidCraft's `crates/ui-egui/src/control.rs` (MIT OR Apache-2.0), see
//! ATTRIBUTION.md.

use std::sync::mpsc::Sender;

use fieldcraft_render::StandardView;
use serde_json::{Value, json};

use crate::capture::CaptureSize;
use crate::{ModelApp, UiState};

/// `ui.render`'s image size when none is given.
const RENDER_DEFAULT: [usize; 2] = [1280, 800];
/// Most files one `ui.drop` drops, and the longest path it takes.
const MAX_DROP: usize = 16;
const MAX_DROP_PATH: usize = 4096;

pub struct ControlRequest {
    pub method: String,
    pub params: Value,
    pub reply: Sender<Value>,
}

impl ControlRequest {
    /// A request whose reply goes to `reply`. The channel is the caller's: the control server's
    /// thread makes it and waits on it, so the window never holds a receiver it could block on.
    pub fn new(method: impl Into<String>, params: Value, reply: Sender<Value>) -> Self {
        Self { method: method.into(), params, reply }
    }
}

/// Why pointer input is refused while the window draws no frames: it would wait unseen and land
/// later, after whatever came between.
const NO_FRAMES: &str = "the window draws no frames (minimised, hidden or covered), so the pointer input would wait unseen: bring the window to the front, or pick with ui.select and open tools with ui.start";

/// The key of the interim reply to a request that waits for a background job
/// ([`Outcome::Pending`]): the server then waits for the final reply however long the job takes,
/// since the job always answers (its result, its error, or that it was cancelled).
pub const PENDING: &str = "pending";

pub enum Outcome {
    Done(Value),
    /// The reply comes when the background job finishes: the request's sender waits in
    /// [`crate::files::Loading::waiters`].
    Pending,
    /// A window screenshot, answered once a frame is presented.
    Screenshot {
        path: Option<String>,
    },
}

fn ok(v: Value) -> Outcome {
    Outcome::Done(json!({"ok": true, "result": v}))
}

fn err(e: impl std::fmt::Display) -> Outcome {
    Outcome::Done(json!({"ok": false, "error": e.to_string()}))
}

fn wrap(r: Result<Value, String>) -> Outcome {
    match r {
        Ok(v) => ok(v),
        Err(e) => err(e),
    }
}

fn button(name: Option<&str>) -> egui::PointerButton {
    name.and_then(crate::navigation::NavButton::from_id).map_or(egui::PointerButton::Primary, crate::navigation::NavButton::pointer)
}

fn key_from(name: &str) -> Option<egui::Key> {
    egui::Key::from_name(name).or(match name.to_ascii_lowercase().as_str() {
        "enter" | "return" => Some(egui::Key::Enter),
        "esc" | "escape" => Some(egui::Key::Escape),
        "delete" => Some(egui::Key::Delete),
        "space" => Some(egui::Key::Space),
        "tab" => Some(egui::Key::Tab),
        _ => None,
    })
}

/// An image side for `ui.render`: absent gives `default`; anything but a whole number of pixels
/// in 1..=MAX_DIM is an error (the renderer also caps the total pixel count).
fn render_dim(p: &Value, key: &str, default: usize) -> Result<usize, String> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(default),
        Some(v) => v
            .as_f64()
            .filter(|x| x.fract() == 0.0 && (1.0..=fieldcraft_render::MAX_DIM as f64).contains(x))
            .map(|x| x as usize)
            .ok_or_else(|| format!("`{key}` must be a whole number of pixels in 1..={}", fieldcraft_render::MAX_DIM)),
    }
}

/// The keys that make `ui.select` change the viewport's selection (without them it selects a
/// definition in the browser, `{kind, name}`).
pub const VIEWPORT_SELECT: [&str; 13] =
    ["filter", "box_mode", "lasso_mode", "on_geometry", "mode", "clear", "at", "box", "lasso", "geometry", "nodes", "elements", "faces"];

/// The viewport's selection: the filter, the items, their set members and the hover.
pub fn selection_json(app: &ModelApp) -> Value {
    let s = &app.pick.selection;
    json!({
        "filter": app.pick.filter,
        "box_mode": app.pick.tool.by == crate::selection::tools::By::Box,
        "lasso_mode": app.pick.tool.by == crate::selection::tools::By::Lasso,
        "on_geometry": app.pick.tool.on_geometry,
        "count": s.len(),
        "capped": s.capped(),
        "summary": s.summary(),
        "items": s.items().iter().map(crate::selection::Item::to_json).collect::<Vec<_>>(),
        "params": s.params(),
        "hover": app.pick.hover.as_ref().map(crate::selection::Item::to_json),
    })
}

/// The largest window coordinate a request may give.
const MAX_POINT: f64 = 1e6; // unit-factors: a cap in window points

/// The window points in `v`, a list of `n` numbers (two per point).
fn points<const N: usize>(v: &Value, key: &str, what: &str) -> Result<[f32; N], String> {
    let bad = || format!("`{key}` must be {what} in window points");
    let list = v.as_array().filter(|a| a.len() == N).ok_or_else(bad)?;
    let mut out = [0.0; N];
    for (slot, x) in out.iter_mut().zip(list) {
        *slot = x.as_f64().filter(|x| x.is_finite() && x.abs() <= MAX_POINT).ok_or_else(bad)? as f32;
    }
    Ok(out)
}

/// The closed outline `v`, a list of window points [x, y].
fn outline(v: &Value) -> Result<Vec<egui::Pos2>, String> {
    use crate::selection::area::MAX_OUTLINE;
    let list = v
        .as_array()
        .filter(|a| (3..=MAX_OUTLINE).contains(&a.len()))
        .ok_or_else(|| format!("`lasso` must be 3 to {MAX_OUTLINE} points [x, y] in window points"))?;
    list.iter().map(|p| points::<2>(p, "lasso", "a list of points [x, y]").map(|[x, y]| egui::pos2(x, y))).collect()
}

/// `ui.select` on the viewport: set the filter and the box or lasso mode, then pick by name and
/// label (`geometry`, `nodes`, `elements`, `faces`), at a point (`at`), in a box (`box`) or in an
/// outline (`lasso`), changing the selection by `mode`; `clear` empties it first.
fn select(app: &mut ModelApp, p: &Value) -> Result<Value, String> {
    use crate::selection::tools::By;
    use crate::selection::{Filter, Mode, items_from_params};
    // Every setting is read first and applied only once the whole request is valid: a refused
    // request leaves the filter, box mode and geometry picking as they were.
    let filter = p
        .get("filter")
        .map(|f| {
            serde_json::from_value::<Filter>(f.clone())
                .map_err(|_| format!("`filter` must be one of {}", Filter::ALL.map(|f| json!(f).as_str().unwrap_or_default().to_string()).join(", ")))
        })
        .transpose()?;
    let on = |key: &str| p.get(key).map(|on| on.as_bool().ok_or_else(|| format!("`{key}` must be true or false"))).transpose();
    let by = match (on("box_mode")?, on("lasso_mode")?) {
        (None, None) => None,
        (Some(true), Some(true)) => return Err("`box_mode` and `lasso_mode` cannot both be on".into()),
        (Some(true), _) => Some(By::Box),
        (_, Some(true)) => Some(By::Lasso),
        _ => Some(By::Click),
    };
    // Select on geometry: picks of a mesh kind are made on this geometry kind (null: off).
    let on_geometry = p
        .get("on_geometry")
        .map(|on| match on {
            Value::Null => Ok(None),
            v => serde_json::from_value::<Filter>(v.clone())
                .ok()
                .filter(|f| f.geometry())
                .map(Some)
                .ok_or_else(|| "`on_geometry` must be bodies, faces, edges, vertices or null".to_string()),
        })
        .transpose()?;
    let mode = match p.get("mode") {
        None => Mode::Replace,
        Some(m) => serde_json::from_value::<Mode>(m.clone()).map_err(|_| "`mode` must be replace, add, remove or toggle".to_string())?,
    };
    let at = p.get("at").map(|v| points::<2>(v, "at", "a point [x, y]")).transpose()?;
    let corners = p.get("box").map(|v| points::<4>(v, "box", "[x0, y0, x1, y1]")).transpose()?;
    let lasso = p.get("lasso").map(outline).transpose()?;
    if (at.is_some() || corners.is_some() || lasso.is_some()) && app.viewport.rect.is_none() {
        return Err("the viewport has not been drawn yet".into());
    }
    let items = items_from_params(p)?;
    if let Some(f) = filter {
        app.pick.filter = f;
    }
    if let Some(by) = by {
        app.pick.tool.by = by;
    }
    if let Some(on) = on_geometry {
        app.pick.tool.on_geometry = on;
    }
    if p.get("clear").and_then(Value::as_bool) == Some(true) {
        app.clear_selection();
    }
    if !items.is_empty() {
        app.select(items, mode);
    }
    if let Some([x, y]) = at {
        app.select_at(egui::pos2(x, y), mode);
    }
    if let Some([x0, y0, x1, y1]) = corners {
        app.select_box(egui::pos2(x0, y0), egui::pos2(x1, y1), mode);
    }
    if let Some(points) = lasso {
        app.select_lasso(&points, mode);
    }
    Ok(selection_json(app))
}

/// The path editor's real surface-pick action, also reached from viewport pointer clicks.
/// This changes only the local draft; sampling/export still runs the typed results.path.
fn path_action(app: &mut ModelApp, p: &Value) -> Result<Value, String> {
    let object = p.as_object().ok_or("ui.path parameters must be an object")?;
    if object.keys().any(|k| !["picking", "clear", "at"].contains(&k.as_str())) {
        return Err("ui.path takes picking, clear and at".into());
    }
    let flag = |key: &str| p.get(key).map(|v| v.as_bool().ok_or_else(|| format!("{key} must be true or false"))).transpose();
    let picking = flag("picking")?;
    let clear = flag("clear")?.unwrap_or(false);
    let at = p.get("at").map(|v| points::<2>(v, "at", "a point [x,y]")).transpose()?;
    if at.is_some() && app.viewport.rect.is_none() {
        return Err("the viewport has not been drawn yet".into());
    }
    if app.busy().is_some() {
        return Err("wait for the current job or cancel it before editing the path".into());
    }
    if app.path_editor.is_none() {
        app.open_path_plot();
    }
    let editor = app.path_editor.as_mut().ok_or("a current solid result is needed for a path")?;
    if at.is_some() && !picking.unwrap_or(editor.picking) {
        return Err("enable picking before adding a surface point".into());
    }
    if let Some(picking) = picking {
        editor.picking = picking;
    }
    if clear {
        editor.points.clear();
    }
    let before = editor.points.len();
    if let Some([x, y]) = at {
        app.path_pick_at(egui::pos2(x, y));
    }
    let editor = app.path_editor.as_ref().ok_or("path editor closed")?;
    Ok(json!({"params":editor.params(&app.session)?,"picking":editor.picking,"points":editor.points.len(),"added":editor.points.len()>before}))
}

/// The privacy choices, for `ui.inspect` and `ui.prompt`.
fn privacy_json(app: &ModelApp) -> Value {
    let p = app.prefs();
    json!({
        "available": app.usage_available(),
        "usage_sharing": p.usage_sharing,
        "usage_automation": p.usage_automation,
        "recording": app.usage_enabled(),
        "queued": app.usage_queued(),
    })
}

/// Answer `req` when the running job finishes; with none running, at once.
fn wait_job(app: &mut ModelApp, req: &ControlRequest) -> Outcome {
    match app.loading.as_mut() {
        Some(l) => {
            l.waiters.push(req.reply.clone());
            Outcome::Pending
        }
        None => ok(json!({"job": null})),
    }
}

pub fn handle(app: &mut ModelApp, ctx: &egui::Context, req: &ControlRequest) -> Outcome {
    let p = &req.params;
    let s = |k: &str| p.get(k).and_then(Value::as_str);
    let f = |k: &str| p.get(k).and_then(Value::as_f64).filter(|x| x.is_finite());
    let b = |k: &str| p.get(k).and_then(Value::as_bool).unwrap_or(false);
    let mods = || egui::Modifiers { shift: b("shift"), ctrl: b("ctrl"), command: b("ctrl"), alt: b("alt"), ..Default::default() };
    // A crash nothing catches (#248) still says which request came last.
    fieldcraft_engine::crash::activity(&format!("control {}", req.method));
    match req.method.as_str() {
        "engine.execute" => {
            let Some(id) = s("command") else { return err("missing `command`") };
            let params = p.get("params").cloned().filter(|v| !v.is_null()).unwrap_or(json!({}));
            // A solve or a mesher runs as a job: the window keeps drawing its progress, and the
            // reply comes when it is done however long that takes (or at once with `"wait":
            // false`, then `job.status` / `job.wait` / `job.cancel`).
            if app.takes_job(id, &params) {
                return match app.start_job(id, params) {
                    Err(e) => err(e),
                    Ok(job) if p.get("wait").and_then(Value::as_bool) == Some(false) => ok(json!({"job": job})),
                    Ok(_) => wait_job(app, req),
                };
            }
            wrap(app.run(id, params))
        }
        "job.status" => ok(json!({"job": app.loading.as_ref().map(|l| l.to_json())})),
        "job.preview" => {
            let seen = p.get("revision").and_then(Value::as_u64);
            match app.loading.as_ref() {
                None => err("no job is running"),
                Some(l) => match l.preview(seen) {
                    Some(v) => ok(v),
                    None => ok(json!({"preview": null})),
                },
            }
        }
        "job.wait" => wait_job(app, req),
        "job.cancel" => {
            let job = app.loading.as_ref().map(|l| l.to_json());
            app.cancel_loading();
            ok(json!({"cancelled": job}))
        }
        "engine.script" => {
            let Some(steps) = p.get("commands") else { return err("missing `commands` (a list of {command, params})") };
            wrap(app.run_script(steps).map(|()| json!({"journal": app.session.journal.len()})))
        }
        "engine.commands" => ok(Value::Array(fieldcraft_engine::commands().iter().map(fieldcraft_engine::CommandSpec::listing).collect())),
        "ui.inspect" => {
            let panels = app.with_panels(|app, panels| panels.inspect_panels(app)).unwrap_or_default();
            ok(json!({
                "ui": app.ui,
                "panels": panels,
                "camera": fieldcraft_engine::view::camera_shown(&app.cam, &app.session),
                "viewport": app.viewport.rect.map(|r| json!([r.left(), r.top(), r.width(), r.height()])),
                "renderer": if app.viewport.gpu.is_some() { "gpu" } else { "cpu" },
                "gpu": app.gpu_info,
                "graphics_lost": app.graphics_lost,
                "dialog": app.dialog.as_ref().map(|d| json!({"command": d.command, "text": d.text, "error": d.error})),
                "file_picker": app.picker.is_some(),
                "status": app.status,
                "model": {"nodes": app.session.model.nodes().len(), "elements": app.session.model.elements().len()},
                // The definitions whose symbols are drawn at a sample of their places.
                "symbols_sampled": app.glyph_notes(),
                "results": inspect_results(app),
                "probe": app.probe,
                "busy": app.busy(),
                "job": app.loading.as_ref().map(|l| l.to_json()),
                "solve": solve_json(app),
                "selected": app.selected.as_ref().map(|(k, n)| json!({"kind": k, "name": n})).or_else(|| app.selected_seed.as_ref().map(|on| {
                    let mut v = json!({"kind": "seed"});
                    v[on.entity.kind()] = json!(on);
                    v
                })),
                "browser": crate::browser::describe(app),
                "nav": app.nav,
                "layout": app.layout.iter().map(|(k, r)| (k.to_string(), json!([r.left(), r.top(), r.width(), r.height()]))).collect::<serde_json::Map<String, Value>>(),
                "prompt": app.prompt.as_ref().map(|p| match p {
                    crate::files::Prompt::Unsaved(next) => json!({"unsaved": match next {
                        crate::files::Replace::File(p) => p.clone(),
                        crate::files::Replace::Deck(p) => p.get("path").and_then(Value::as_str).unwrap_or("Abaqus deck").to_string(),
                        crate::files::Replace::Sample(n) => format!("sample {n}"),
                        crate::files::Replace::Update => "update".to_string(),
                        crate::files::Replace::New => "new".to_string(),
                    }}),
                    crate::files::Prompt::Recover => json!("recover"),
                    crate::files::Prompt::Samples => json!("samples"),
                    crate::files::Prompt::Design(p) => json!({"design": p}),
                    crate::files::Prompt::ReplaceMesh(r, _) => json!({"replace_mesh": r.question, "warnings": r.warnings}),
                    crate::files::Prompt::Delete(d) => {
                        json!({"delete": d.question(), "kind": d.kind, "name": d.name, "users": d.users, "allowed": d.allowed(), "deactivate": d.deactivate_label()})
                    }
                    crate::files::Prompt::Crashed(r) => json!({"crashed": r}),
                    crate::files::Prompt::CrashReports(r) => json!({"crash_reports": r}),
                    crate::files::Prompt::ReportBug => json!({"report_bug": app.report.as_ref().and_then(|f| f.drafted_json())}),
                    crate::files::Prompt::Consent => json!({"consent": crate::privacy::QUESTION}),
                    crate::files::Prompt::Update => json!({"update": app.update_json()}),
                }),
                "privacy": privacy_json(app),
                "settings": crate::settings::describe(app),
                "spacemouse": crate::spacemouse_settings::describe(app),
                "updates": app.update_json(),
                "recent": app.recent.paths,
                "version": crate::VERSION,
                "path_plot":app.path_editor.as_ref().map(|e|json!({"params":e.params(&app.session).ok(),"picking":e.picking,"selected":e.selected})),
            }))
        }
        "ui.toolbar" => ok(crate::toolbar::describe(app)),
        "ui.path" => wrap(path_action(app, p)),
        "ui.settings" => wrap(crate::settings::from_control(app, p)),
        "ui.select" if p.get("kind").is_none() && VIEWPORT_SELECT.iter().any(|k| p.get(*k).is_some()) => wrap(select(app, p)),
        "ui.selection" => ok(selection_json(app)),
        "ui.select" => {
            // Select a definition as a browser click does (its properties show on the right).
            let kind = p.get("kind").cloned().and_then(|k| serde_json::from_value::<crate::browser::Def>(k).ok());
            match (kind, s("name")) {
                (Some(kind), Some(name)) if crate::browser::definition(&app.session.model, kind, name).is_some() => {
                    app.select_definition(Some((kind, name.to_string())));
                    ok(Value::Null)
                }
                (Some(_), Some(name)) => err(format!("no such definition `{name}`")),
                _ => {
                    app.selected = None;
                    ok(Value::Null)
                }
            }
        }
        "ui.set" => {
            if let Some(raw_width) = p.get("browser_width") {
                let Some(w) = raw_width.as_f64() else {
                    return err("`browser_width` must be a number");
                };
                let w = w as f32;
                if !w.is_finite() || !(crate::browser::MIN_WIDTH..=crate::browser::MAX_WIDTH).contains(&w) {
                    return err(format!("`browser_width` must be finite and within {}–{}", crate::browser::MIN_WIDTH, crate::browser::MAX_WIDTH));
                }
            }
            let mut cur = serde_json::to_value(&app.ui).unwrap_or(json!({}));
            if let (Some(o), Some(src)) = (cur.as_object_mut(), p.as_object()) {
                for (k, v) in src {
                    if !o.contains_key(k) {
                        return err(format!("unknown setting `{k}`"));
                    }
                    o.insert(k.clone(), v.clone());
                }
            }
            match serde_json::from_value::<UiState>(cur) {
                Ok(mut u) => {
                    // The Navigation settings keep to what Settings › Navigation can hold, as
                    // `ui.settings` checks them: a refusal changes nothing.
                    if let Err(e) = u.navigation.validate() {
                        return err(e);
                    }
                    // The workspace and its tab stay together: a tab brings its workspace, a
                    // workspace alone its first tab. Both move from the shown workspace, so
                    // entering one reacts as a click there does.
                    let asked = u.workspace;
                    u.workspace = app.ui.workspace;
                    if p.get("tab").is_some() {
                        u.select_tab(u.tab);
                    } else if p.get("workspace").is_some() {
                        u.select_workspace(asked);
                    }
                    let prev_ui = app.ui.clone();
                    let sync_show_tree = p.get("show_tree").is_some();
                    let sync_show_timeline = p.get("show_timeline").is_some();
                    let sync_width = p.get("browser_width").is_some();
                    let sync_collapsed = p.get("browser_collapsed").is_some();
                    let sync_history_dock = p.get("history_dock").is_some();

                    app.ui = u;
                    if sync_width && !sync_show_tree {
                        let width_err = app.with_panels(|app, panels| panels.set_browser_width(app.ui.browser_width).err()).flatten();
                        if let Some(e) = width_err {
                            app.ui = prev_ui;
                            return err(format!("`browser_width`: {e}"));
                        }
                    }
                    let panel_err = app.with_panels(|app, panels| -> Result<(), String> {
                        if sync_history_dock && let Err(e) = panels.set_history_dock(app.ui.history_dock) {
                            app.ui.history_dock = panels.history_dock();
                            return Err(format!("`history_dock`: {e}"));
                        }
                        if sync_show_tree && let Err(e) = panels.set_panel_visible(crate::panels::PANEL_BROWSER, app.ui.show_tree) {
                            app.ui.show_tree = panels.is_open(crate::panels::PANEL_BROWSER);
                            return Err(format!("`show_tree`: {e}"));
                        }
                        if sync_show_timeline && let Err(e) = panels.set_panel_visible(crate::panels::PANEL_HISTORY, app.ui.show_timeline) {
                            app.ui.show_timeline = panels.is_open(crate::panels::PANEL_HISTORY);
                            return Err(format!("`show_timeline`: {e}"));
                        }
                        if sync_width
                            && sync_show_tree
                            && let Err(e) = panels.set_browser_width(app.ui.browser_width)
                        {
                            app.ui.browser_width = panels.browser_width();
                            return Err(format!("`browser_width`: {e}"));
                        }
                        if sync_width {
                            app.ui.browser_width = panels.browser_width();
                        }
                        if sync_collapsed {
                            if let Err(e) = panels.set_browser_collapsed(app.ui.browser_collapsed) {
                                app.ui.browser_collapsed = panels.browser_collapsed();
                                return Err(format!("`browser_collapsed`: {e}"));
                            }
                            app.ui.browser_collapsed = panels.browser_collapsed();
                        }
                        Ok(())
                    });
                    if let Some(Err(e)) = panel_err {
                        return err(e);
                    }
                    // `dark` chooses Light or Dark as the Appearance theme, even when it is the
                    // tone shown already (a theme following the system, a theme file).
                    if let Some(dark) = p.get("dark").and_then(Value::as_bool) {
                        app.choose_theme_mode(dark);
                    }
                    // External `ui.set` edits take ownership of those Settings-backed fields so
                    // Cancel in an open Settings window does not overwrite them.
                    if p.get("history_dock").is_some() {
                        app.settings_edited.history_dock = None;
                    }
                    if p.get("browser_float").is_some() {
                        app.settings_edited.browser_float = None;
                    }
                    if p.get("browser_eye_left").is_some() {
                        app.settings_edited.browser_eye_left = None;
                    }
                    if p.get("status_bar").is_some() {
                        app.settings_edited.status_bar = None;
                    }
                    ok(json!(app.ui))
                }
                Err(e) => err(e),
            }
        }
        "ui.reset_layout" => match app.reset_panel_layout() {
            Ok(()) => {
                let panels = app.with_panels(|app, panels| panels.inspect_panels(app)).unwrap_or_default();
                ok(json!({"ui": app.ui, "panels": panels}))
            }
            Err(e) => err(e),
        },
        "ui.view" => {
            match s("view").unwrap_or("iso") {
                "fit" => app.fit_view(),
                "home" => {
                    app.home_view();
                }
                v => match StandardView::parse(v) {
                    Some(sv) => app.set_view(sv),
                    None => return err(format!("unknown view `{v}` (front, back, left, right, top, bottom, iso, home, fit)")),
                },
            }
            ok(fieldcraft_engine::view::camera_shown(&app.cam, &app.session))
        }
        "ui.camera" => match fieldcraft_engine::view::camera(p).map_err(|e| e.to_string()).and_then(|a| app.aim_camera(&a)) {
            Ok(()) => ok(fieldcraft_engine::view::camera_shown(&app.cam, &app.session)),
            Err(e) => err(e),
        },
        "ui.start" => {
            let Some(id) = s("command") else { return err("missing `command`") };
            match app.start_programmatic(id) {
                Ok(()) => ok(json!({"dialog": app.dialog.as_ref().map(|d| d.command)})),
                Err(e) => err(e),
            }
        }
        "ui.dialog" => {
            if app.dialog.is_none() {
                return err("no command form is open (ui.start opens one)");
            }
            if b("cancel") {
                app.close_dialog();
                return ok(Value::Null);
            }
            // The form's fields are an object's: anything else is refused before it reaches them.
            if let Some(params) = p.get("params") {
                if !params.is_object() {
                    return err("`params` must be an object of the form's fields");
                }
                if let Some(d) = app.dialog.as_mut() {
                    d.text = params.to_string();
                    // A section's Kind given is chosen: its region no longer refits it (#1355);
                    // parameters without one leave Kind to the region again.
                    if d.command == "model.section.create" {
                        d.touched.retain(|p| p != "kind" && !p.starts_with("kind/"));
                        if params.get("kind").is_some_and(|k| !k.is_null()) {
                            d.touched.insert("kind".into());
                        }
                    }
                }
                app.follow_section_kind();
                // New Set's members are the selection: the given ones become it.
                crate::set_form::load(app);
            }
            // The form's Target row: the viewport's selection into the parameters.
            if b("use_selection")
                && let Err(e) = app.use_selection_in_dialog()
            {
                return err(e);
            }
            if b("run") {
                return wrap(app.run_dialog());
            }
            // The form's OK button, as a click runs it: a mesher that would replace a mesh asks
            // first (`ui.inspect`'s `prompt`, answered with `ui.prompt`).
            if b("submit") {
                if let Some(why) = app.run_waits() {
                    app.submit_dialog();
                    return err(format!("Run is greyed: {why}"));
                }
                app.submit_dialog();
                return ok(json!({"prompt": app.prompt.is_some(), "busy": app.busy()}));
            }
            ok(json!(app.dialog.as_ref().map(|d| json!({"command": d.command, "text": d.text, "error": d.error}))))
        }
        "ui.item" => {
            // An item menu's entry, as a right click on the item's browser row and a click on the
            // entry do (crate::menu).
            let kind = s("kind");
            let name = s("name").unwrap_or_default().to_string();
            let target = match kind {
                Some("body") => crate::menu::Target::Body(name),
                Some("mesh") if app.session.model.classification().body_dimension(&name).is_some() => crate::menu::Target::Mesh(name),
                Some("mesh") => return err("no mesh for the named body"),
                Some("surface") => crate::menu::Target::Surface(name),
                Some(k) => match serde_json::from_value::<crate::browser::Def>(json!(k)) {
                    Ok(def) => crate::menu::Target::Def(def, name),
                    Err(_) => return err(format!("unknown item kind `{}`", k.chars().take(40).collect::<String>())),
                },
                None => return err("missing `kind`"),
            };
            let action = match (s("action"), s("step")) {
                (Some("edit"), _) => crate::menu::Action::Edit,
                (Some("rename"), _) => crate::menu::Action::Rename,
                (Some("suppress"), _) => crate::menu::Action::Suppress(true),
                (Some("unsuppress"), _) => crate::menu::Action::Suppress(false),
                (Some("hide"), _) => crate::menu::Action::Hide,
                (Some("show"), _) => crate::menu::Action::Show,
                (Some("isolate"), _) => crate::menu::Action::Isolate,
                (Some("show_all"), _) => crate::menu::Action::ShowAll,
                (Some("delete"), _) => crate::menu::Action::Delete,
                (Some("select_mesh"), _) => crate::menu::Action::SelectMesh,
                (Some(a @ ("activate" | "deactivate")), Some(step)) => {
                    crate::menu::Action::Active { step: step.to_string(), active: a == "activate" }
                }
                (a, _) => {
                    return err(format!(
                        "`action` {a:?}: edit, rename, suppress, unsuppress, hide, show, isolate, show_all, delete, select_mesh, or activate/deactivate with `step`"
                    ));
                }
            };
            crate::menu::apply(app, target, action);
            ok(json!({"status": app.status, "prompt": app.prompt.is_some(), "dialog": app.dialog.as_ref().map(|d| d.command)}))
        }
        "ui.prompt" => {
            let Some(prompt) = app.prompt.clone() else { return err("no prompt is open") };
            match (prompt, s("answer")) {
                (crate::files::Prompt::Unsaved(_), Some(a @ ("save" | "discard" | "cancel"))) => {
                    let answer = match a {
                        "save" => crate::files::Answer::Save,
                        "discard" => crate::files::Answer::Discard,
                        _ => crate::files::Answer::Cancel,
                    };
                    app.answer_unsaved(answer);
                    ok(json!({"busy": app.busy()}))
                }
                (crate::files::Prompt::Design(_), Some(a @ ("new" | "keep" | "cancel"))) => {
                    let answer = match a {
                        "new" => crate::files::DesignAnswer::New,
                        "keep" => crate::files::DesignAnswer::Keep,
                        _ => crate::files::DesignAnswer::Cancel,
                    };
                    app.answer_design(answer);
                    ok(json!({"busy": app.busy()}))
                }
                (crate::files::Prompt::ReplaceMesh(..), Some(a @ ("replace" | "cancel"))) => {
                    app.answer_replace_mesh(a == "replace");
                    ok(json!({"busy": app.busy()}))
                }
                // A refused delete (in use) says why and stays up, as its only button is Close.
                (crate::files::Prompt::Delete(ask), Some("delete")) if !ask.allowed() => err(format!("not allowed: {}", ask.question())),
                (crate::files::Prompt::Delete(ask), Some("deactivate")) => match ask.deactivate_label() {
                    Some(_) => {
                        app.answer_deactivate();
                        ok(json!({"status": app.status, "prompt": app.prompt.is_some()}))
                    }
                    None => err("nothing to deactivate: this prompt's item is not held by steps"),
                },
                (crate::files::Prompt::Delete(_), Some(a @ ("delete" | "cancel" | "close"))) => {
                    app.answer_delete(a == "delete");
                    ok(json!({"status": app.status}))
                }
                (crate::files::Prompt::Samples, Some("open")) => match s("name") {
                    Some(name) => {
                        app.prompt = None;
                        app.open_sample(name);
                        ok(json!({"prompt": app.prompt.is_some()}))
                    }
                    None => err("missing `name` (a sample)"),
                },
                (crate::files::Prompt::Recover | crate::files::Prompt::Samples, Some("close" | "cancel")) => {
                    app.prompt = None;
                    ok(Value::Null)
                }
                (crate::files::Prompt::Crashed(r), Some("report")) => {
                    app.report_bug(r.first().map(|c| c.id.clone()));
                    ok(json!({"prompt": "report_bug"}))
                }
                (crate::files::Prompt::CrashReports(_), Some("report")) => match s("id") {
                    Some(id) => {
                        app.report_bug(Some(id.to_string()));
                        ok(json!({"prompt": "report_bug"}))
                    }
                    None => err("missing `id` (a crash report)"),
                },
                (crate::files::Prompt::CrashReports(_), Some("delete")) => match s("id") {
                    Some(id) => wrap(app.delete_crash_reports(Some(id))),
                    None => err("missing `id` (a crash report)"),
                },
                (crate::files::Prompt::CrashReports(_), Some("delete_all")) => wrap(app.delete_crash_reports(None)),
                (crate::files::Prompt::Crashed(_) | crate::files::Prompt::CrashReports(_), Some("close" | "cancel")) => {
                    app.prompt = None;
                    ok(Value::Null)
                }
                // The form's fields; sending opens the browser, which only a click does.
                (crate::files::Prompt::ReportBug, Some("set")) => wrap(app.set_report(p)),
                (crate::files::Prompt::Consent, Some(a @ ("share" | "decline"))) => {
                    app.answer_consent(a == "share");
                    ok(privacy_json(app))
                }
                (crate::files::Prompt::Update, Some(a @ ("restart" | "later"))) => {
                    app.answer_update(a == "restart");
                    ok(app.update_json())
                }
                (crate::files::Prompt::ReportBug, Some("close" | "cancel")) => {
                    app.prompt = None;
                    app.report = None;
                    ok(Value::Null)
                }
                (crate::files::Prompt::Recover, Some("recover")) => match s("id") {
                    Some(id) => {
                        app.recover(id);
                        ok(json!({"busy": app.busy()}))
                    }
                    None => err("missing `id` (from file.recovery.list)"),
                },
                (_, a) => err(format!(
                    "`answer` {a:?} does not answer this prompt (unsaved: save, discard, cancel; design: new, keep, cancel; replace_mesh: replace, cancel; delete: delete, cancel; recover: recover with id, close; samples: open with name, close; crashed: report, close; report_bug: set with title/observed/share_session/include_model, close; consent: share, decline; update: restart, later)"
                )),
            }
        }
        "ui.move" | "ui.click" | "ui.drag" | "ui.scroll" if !app.draws_frames(ctx) => err(NO_FRAMES),
        "ui.move" | "ui.click" => {
            let (Some(x), Some(y)) = (f("x"), f("y")) else { return err("missing x/y") };
            let pos = egui::pos2(x as f32, y as f32);
            app.synthetic.push(egui::Event::PointerMoved(pos));
            if req.method == "ui.click" {
                let (button, modifiers) = (button(s("button")), mods());
                // `double: true` sends two clicks in one go, which egui reads as a double click.
                for _ in 0..if b("double") { 2 } else { 1 } {
                    app.synthetic.push(egui::Event::PointerButton { pos, button, pressed: true, modifiers });
                    app.synthetic.push(egui::Event::PointerButton { pos, button, pressed: false, modifiers });
                }
            }
            ok(Value::Null)
        }
        "ui.drag" => {
            let (Some(x0), Some(y0), Some(x1), Some(y1)) = (f("x0"), f("y0"), f("x1"), f("y1")) else { return err("missing x0/y0/x1/y1") };
            let (button, modifiers) = (button(s("button")), mods());
            let (a, z) = (egui::pos2(x0 as f32, y0 as f32), egui::pos2(x1 as f32, y1 as f32));
            app.synthetic.push(egui::Event::PointerMoved(a));
            app.synthetic.push(egui::Event::PointerButton { pos: a, button, pressed: true, modifiers });
            let steps = f("steps").unwrap_or(10.0).clamp(1.0, 200.0) as usize;
            for k in 1..=steps {
                app.synthetic.push(egui::Event::PointerMoved(a + (z - a) * (k as f32 / steps as f32)));
            }
            app.synthetic.push(egui::Event::PointerButton { pos: z, button, pressed: false, modifiers });
            ok(Value::Null)
        }
        "ui.scroll" => {
            let (Some(x), Some(y)) = (f("x"), f("y")) else { return err("missing x/y") };
            app.synthetic.push(egui::Event::PointerMoved(egui::pos2(x as f32, y as f32)));
            // Wheel lines; negative zooms out, positive zooms in.
            let lines = f("delta").unwrap_or(1.0).clamp(-100.0, 100.0);
            app.synthetic.push(egui::Event::MouseWheel {
                unit: egui::MouseWheelUnit::Line,
                delta: egui::vec2(0.0, lines as f32),
                modifiers: Default::default(),
                phase: egui::TouchPhase::Move,
                source: egui::MouseWheelSource::Wheel,
            });
            ok(Value::Null)
        }
        "ui.key" => {
            let Some(key) = s("key").and_then(key_from) else { return err("unknown key") };
            let modifiers = egui::Modifiers { shift: b("shift"), command: b("cmd"), ctrl: b("cmd") || b("ctrl"), ..Default::default() };
            app.synthetic.push(egui::Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers });
            app.synthetic.push(egui::Event::Key { key, physical_key: None, pressed: false, repeat: false, modifiers });
            ok(Value::Null)
        }
        "ui.text" => {
            app.synthetic.push(egui::Event::Text(s("text").unwrap_or("").to_string()));
            ok(Value::Null)
        }
        "ui.drop" => {
            // Files dropped on the window: the next frame takes them with the window system's
            // drops, and they open as a picked file opens (the native picker cannot be driven).
            let paths: Option<Vec<String>> =
                p.get("paths").and_then(Value::as_array).and_then(|a| a.iter().map(|v| v.as_str().map(str::to_string)).collect());
            match paths {
                Some(paths) if !paths.is_empty() && paths.len() <= MAX_DROP && paths.iter().all(|p| !p.is_empty() && p.len() <= MAX_DROP_PATH) => {
                    let n = paths.len();
                    app.synthetic_drops.extend(paths);
                    ok(json!({"dropped": n}))
                }
                _ => err(format!("`paths` must be a list of 1 to {MAX_DROP} file paths")),
            }
        }
        "ui.worldToScreen" => {
            let pts: Vec<Value> = p
                .get("points")
                .and_then(Value::as_array)
                .into_iter()
                .flatten()
                .take(1000)
                .map(|v| {
                    let c = |i: usize| v.get(i).and_then(Value::as_f64).unwrap_or(f64::NAN);
                    // Given in the display units; the scene is in metres.
                    crate::viewport::to_screen(app, app.scene_point([c(0), c(1), c(2)])).map_or(Value::Null, |q| json!([q.x, q.y]))
                })
                .collect();
            ok(json!(pts))
        }
        "ui.resize" => {
            let (Some(w), Some(h)) = (f("width"), f("height")) else { return err("missing width/height") };
            // A size is a restored window's: one that started maximized on a small monitor too.
            ctx.send_viewport_cmd(egui::ViewportCommand::Maximized(false));
            ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(w.clamp(320.0, 8192.0) as f32, h.clamp(240.0, 8192.0) as f32)));
            ok(Value::Null)
        }
        "ui.fullscreen" => {
            // Into or out of full screen (`on`, default true); the title bar follows next frame.
            let on = p.get("on").and_then(Value::as_bool).unwrap_or(true);
            ctx.send_viewport_cmd(egui::ViewportCommand::Fullscreen(on));
            ok(json!({"fullscreen": on}))
        }
        "ui.screenshot" => Outcome::Screenshot { path: s("path").map(str::to_string) },
        "ui.capture" => {
            let live = window_size(ctx);
            let dim = |k: &str, default: f32| match p.get(k) {
                None | Some(Value::Null) => Ok(default),
                Some(v) => v.as_f64().filter(|x| x.is_finite()).map(|x| x as f32).ok_or_else(|| format!("`{k}` must be a number")),
            };
            let size = match (dim("width", live.width), dim("height", live.height), dim("scale", live.scale)) {
                (Ok(width), Ok(height), Ok(scale)) => CaptureSize { width, height, scale },
                (Err(e), ..) | (_, Err(e), _) | (.., Err(e)) => return err(e),
            };
            Outcome::Done(if b("clean") { capture_clean_to(app, size, s("path")) } else { capture_to(app, size, s("path")) })
        }
        "ui.render" => {
            let Some(path) = s("path") else { return err("missing `path`") };
            let (w, h) = match (render_dim(p, "width", RENDER_DEFAULT[0]), render_dim(p, "height", RENDER_DEFAULT[1])) {
                (Ok(w), Ok(h)) => (w, h),
                (Err(e), _) | (_, Err(e)) => return err(e),
            };
            // Sizes on screen are in points: at the window's pixels per point unless given, so a
            // render at device resolution matches the window (#285).
            let scale =
                match p.get("scale") {
                    None | Some(Value::Null) => Ok(window_size(ctx).scale),
                    Some(v) => v.as_f64().map(|x| x as f32).filter(|x| crate::capture::SCALE_RANGE.contains(x)).ok_or_else(|| {
                        format!("`scale` must be from {} to {}", crate::capture::SCALE_RANGE.start(), crate::capture::SCALE_RANGE.end())
                    }),
                };
            let scale = match scale {
                Ok(s) => s,
                Err(e) => return err(e),
            };
            app.put_appearance_in_effect(ctx);
            let (png, renderer) = match app.render_png(w, h, f64::from(scale)) {
                Ok(drawn) => drawn,
                Err(e) => return err(e),
            };
            match fieldcraft_engine::write_output(std::path::Path::new(path), &png) {
                Ok(()) => ok(json!({"path": path, "width": w, "height": h, "scale": scale, "bytes": png.len(), "renderer": renderer.report()})),
                Err(e) => err(format!("{path}: {e}")),
            }
        }
        "app.quit" => {
            app.quit_requested = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            ok(Value::Null)
        }
        other => err(format!("unknown method `{other}`")),
    }
}

/// The window's size in points and its pixels per point (1400 × 900 at 1 before a window was
/// laid out).
pub fn window_size(ctx: &egui::Context) -> CaptureSize {
    let r = ctx.content_rect();
    let fits = |v: f32| v.is_finite() && (1.0..=crate::capture::MAX_SIDE as f32).contains(&v);
    let scale = Some(ctx.pixels_per_point()).filter(|s| crate::capture::SCALE_RANGE.contains(s)).unwrap_or(1.0);
    if fits(r.width()) && fits(r.height()) {
        CaptureSize { width: r.width(), height: r.height(), scale }
    } else {
        CaptureSize { width: 1400.0, height: 900.0, scale }
    }
}

/// Capture the whole window offscreen ([`ModelApp::capture`]) and save it as PNG (a reply).
pub fn capture_to(app: &mut ModelApp, size: CaptureSize, path: Option<&str>) -> Value {
    let image = app.capture(size);
    saved_capture(image, size, path)
}

/// The viewport alone ([`ModelApp::capture_clean`]) saved as PNG (a reply).
pub fn capture_clean_to(app: &mut ModelApp, size: CaptureSize, path: Option<&str>) -> Value {
    let image = app.capture_clean(size);
    saved_capture(image, size, path)
}

fn saved_capture(image: Result<egui::ColorImage, String>, size: CaptureSize, path: Option<&str>) -> Value {
    match image {
        Ok(image) => {
            let mut reply = save_screenshot(&image, path);
            if let Some(r) = reply.get_mut("result").and_then(Value::as_object_mut) {
                r.insert("offscreen".into(), json!(true));
                r.insert("scale".into(), json!(size.scale));
            }
            reply
        }
        Err(e) => json!({"ok": false, "error": e}),
    }
}

/// Save a screenshot as PNG: at `path`, or `fieldcraft-shot.png` in the temporary folder.
pub fn save_screenshot(image: &egui::ColorImage, path: Option<&str>) -> Value {
    let [w, h] = image.resolution();
    let rgba: Vec<u8> = image.pixels().iter().flat_map(|c| c.to_array()).collect();
    let Some(png) = fieldcraft_render::png(w, h, &rgba) else { return json!({"ok": false, "error": "could not encode the screenshot"}) };
    let path = path.map(str::to_string).unwrap_or_else(|| std::env::temp_dir().join("fieldcraft-shot.png").to_string_lossy().to_string());
    match fieldcraft_engine::write_output(std::path::Path::new(&path), &png) {
        Ok(()) => json!({"ok": true, "result": {"path": path, "width": w, "height": h}}),
        Err(e) => json!({"ok": false, "error": format!("{path}: {e}")}),
    }
}

/// The results report as drawn: while Animate plays, the view's frame is the animation's (the frame the picture shows),
/// not the one last picked by `results.frame`, which the animation leaves as it is.
fn inspect_results(app: &mut ModelApp) -> Value {
    let mut report = app.session.results_report_now();
    if let Some(plot) = app.plot().filter(|p| p.view.animate)
        && let Some(k) = plot.pick.frame
    {
        report["view"]["frame"] = json!(k);
    }
    report
}

/// The title bar's Solve as `ui.inspect` reports it.
fn solve_json(app: &ModelApp) -> Value {
    let missing = app.unavailable("solve.run");
    json!({"enabled": app.busy().is_none() && missing.is_none(), "unavailable": missing.map(|u| u.to_json())})
}

#[cfg(test)]
mod tests {
    use fieldcraft_engine::Session;

    use super::*;

    fn call(app: &mut ModelApp, method: &str, params: Value) -> Value {
        let (tx, rx) = std::sync::mpsc::channel();
        let req = ControlRequest::new(method, params, tx);
        match handle(app, &egui::Context::default(), &req) {
            Outcome::Done(v) => v,
            Outcome::Screenshot { .. } => json!({"screenshot": true}),
            // A job's reply comes when it ends.
            Outcome::Pending => {
                app.wait_loaded();
                rx.try_recv().unwrap_or(Value::Null)
            }
        }
    }

    #[test]
    fn engine_view_and_settings_methods() {
        let mut app = ModelApp::new(Session::default());
        let r = call(&mut app, "engine.script", json!({"commands": fieldcraft_engine::sample::script()}));
        assert_eq!(r["ok"], true, "{r}");
        let r = call(&mut app, "engine.execute", json!({"command": "model.info"}));
        assert_eq!(r["result"]["elements"]["hex8"], 64);
        assert_eq!(call(&mut app, "engine.execute", json!({"command": "no.such"}))["ok"], false);
        assert!(call(&mut app, "engine.commands", json!({}))["result"].as_array().is_some_and(|a| a.len() == fieldcraft_engine::commands().len()));
        let r = call(&mut app, "ui.set", json!({"style": "wireframe", "show_nodes": true}));
        assert_eq!(r["result"]["style"], "wireframe");
        assert_eq!(app.ui.style, crate::Style::Wireframe);
        assert_eq!(call(&mut app, "ui.set", json!({"style": "cartoon"}))["ok"], false);
        assert_eq!(call(&mut app, "ui.set", json!({"nope": 1}))["ok"], false);
        assert_eq!(call(&mut app, "ui.view", json!({"view": "top"}))["ok"], true);
        assert!((app.cam.pitch - std::f64::consts::FRAC_PI_2).abs() < 1e-3);
        assert_eq!(call(&mut app, "ui.view", json!({"view": "sideways"}))["ok"], false);
        // Any orientation in degrees; hostile numbers are refused or clamped and leave a valid camera.
        let r = call(&mut app, "ui.camera", json!({"yaw": 90, "pitch": 30, "distance": 250}));
        assert!((app.cam.yaw - std::f64::consts::FRAC_PI_2).abs() < 1e-9 && (app.cam.pitch - 30f64.to_radians()).abs() < 1e-9, "{r}");
        assert_eq!(r["result"]["distance"], 250.0);
        for hostile in [
            json!({"yaw": 1}),
            json!({"yaw": "x", "pitch": 0}),
            json!({"yaw": 0, "pitch": 0, "distance": 0}),
            json!({"yaw": 0, "pitch": 0, "spin": 1}),
        ] {
            assert_eq!(call(&mut app, "ui.camera", hostile.clone())["ok"], false, "{hostile}");
        }
        // Given in the display units (mm), held in metres.
        assert!((app.cam.distance - 0.25).abs() < 1e-15);
        assert_eq!(call(&mut app, "ui.camera", json!({"yaw": -1e12, "pitch": 1e300, "distance": 1e300}))["ok"], true);
        // Aimed at a point it looks at it; at the model's centre of mass, framed (#467).
        let r = call(&mut app, "ui.camera", json!({"yaw": 30, "pitch": 20, "target": [1, 2, 3], "distance": 40}));
        assert!(app.cam.target.dist(fieldcraft_render::Vec3::new(0.001, 0.002, 0.003)) < 1e-15 && (app.cam.distance - 0.04).abs() < 1e-15, "{r}");
        assert_eq!(r["result"]["target"], json!({"x": 1.0, "y": 2.0, "z": 3.0}), "{r}");
        let placed = (app.cam.target, app.cam.distance);
        let r = call(&mut app, "ui.camera", json!({"yaw": 0, "pitch": 0, "fit": true}));
        assert_eq!(r["ok"], true, "{r}");
        assert_eq!((app.cam.target, app.cam.distance), placed);
        assert_eq!((app.cam.yaw, app.cam.pitch), (0.0, 0.0));
        let r = call(&mut app, "ui.camera", json!({"yaw": 30, "pitch": 20, "target": {"center_of": "mass"}, "fit": true}));
        assert_eq!(r["ok"], true, "{r}");
        assert!(app.cam.target.dist(fieldcraft_render::Vec3::new(0.001, 0.002, 0.003)) > 1e-3 && app.cam.distance < 1e5, "{r}");
        assert_eq!(call(&mut app, "ui.camera", json!({"yaw": 0, "pitch": 0, "target": {"bodies": ["Nope"]}}))["ok"], false);
        assert!(app.cam.is_valid() && app.cam.pitch < std::f64::consts::FRAC_PI_2);
        assert_eq!(call(&mut app, "ui.inspect", json!({}))["result"]["model"]["elements"], 64 + 162);
        assert_eq!(call(&mut app, "ui.screenshot", json!({})), json!({"screenshot": true}));
        assert_eq!(call(&mut app, "no.method", json!({}))["ok"], false);
    }

    #[test]
    fn path_editor_control_validates_before_mutating_and_guards_pending_jobs() {
        let mut session = Session::default();
        session.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        session.execute("solve.static", &json!({"step":"Load"})).unwrap();
        let mut app = ModelApp::new(session);
        for params in [json!([]), json!({"other":1}), json!({"picking":1}), json!({"clear":null}), json!({"at":[1]})] {
            assert_eq!(call(&mut app, "ui.path", params)["ok"], false);
            assert!(app.path_editor.is_none());
        }
        assert_eq!(call(&mut app, "ui.path", json!({"picking":true,"at":[1,2]}))["ok"], false);
        assert!(app.path_editor.is_none());
        assert_eq!(call(&mut app, "ui.path", json!({"picking":true}))["ok"], true);
        app.path_editor.as_mut().unwrap().points = vec![[0.02, 0.005, 0.02], [0.08, 0.005, 0.02]];
        app.sample_path().unwrap();
        assert_eq!(call(&mut app, "ui.path", json!({"clear":true,"picking":false}))["ok"], false);
        assert_eq!(app.path_editor.as_ref().unwrap().points.len(), 2);
        assert!(app.path_editor.as_ref().unwrap().picking);
        app.wait_loaded();
        assert_eq!(call(&mut app, "ui.path", json!({"clear":true,"picking":false}))["result"]["points"], 0);
        assert!(!app.path_editor.as_ref().unwrap().picking);
    }

    /// One frame of the whole window (1400 × 900 points), with the control channel's synthetic
    /// input, as the desktop app runs it.
    fn frame(app: &mut ModelApp, ctx: &egui::Context) {
        let mut raw =
            egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1400.0, 900.0))), ..Default::default() };
        app.raw_input_hook(ctx, &mut raw);
        let mut out = ctx.run_ui(raw, |ui| {
            app.logic(ui.ctx());
            app.ui(ui);
        });
        out.textures_delta.clear();
    }

    fn call_in(app: &mut ModelApp, ctx: &egui::Context, method: &str, params: Value) -> Value {
        let (tx, rx) = std::sync::mpsc::channel();
        let req = ControlRequest::new(method, params, tx);
        match handle(app, ctx, &req) {
            Outcome::Done(v) => v,
            Outcome::Screenshot { .. } => json!({"screenshot": true}),
            // A job's reply comes when it ends.
            Outcome::Pending => {
                app.wait_loaded();
                rx.try_recv().unwrap_or(Value::Null)
            }
        }
    }

    /// `ui.inspect` reports the browser as drawn: a meshed model shows Mesh with its mark and no
    /// Materials node (the browser lists only what the model has).
    #[test]
    fn ui_inspect_reports_only_the_nodes_the_model_fills() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        let cube = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        app.run("mesh.block", json!({"body": "B", "kind": "hex8", "corners": cube, "divisions": [1, 1, 1]})).unwrap();
        frame(&mut app, &ctx);
        let browser = call_in(&mut app, &ctx, "ui.inspect", json!({}))["result"]["browser"].clone();
        let node = |name: &str| browser.as_array().and_then(|b| b.iter().find(|n| n["node"] == name)).cloned().unwrap_or_default();
        assert_eq!(node("mesh")["shown"], true, "{browser}");
        assert_eq!(node("materials")["shown"], false, "{browser}");
        assert_eq!(node("materials")["state"], Value::Null, "{browser}");
        assert!(app.layout.keys().all(|k| !k.starts_with("browser/add/")));
    }

    /// Pointer input while the window draws no frames is refused, not queued to land later; once
    /// a frame draws, a click goes through again.
    #[test]
    fn pointer_input_is_refused_while_no_frame_draws() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        frame(&mut app, &ctx);
        app.passes_undrawn = 2;
        for (method, p) in [("ui.click", json!({"x": 10, "y": 10})), ("ui.drag", json!({"x0": 1, "y0": 1, "x1": 9, "y1": 9}))] {
            let r = call_in(&mut app, &ctx, method, p);
            assert!(r["ok"] == false && r["error"].as_str().is_some_and(|e| e.contains("draws no frames")), "{method}: {r}");
        }
        assert!(app.synthetic.is_empty(), "nothing queued");
        frame(&mut app, &ctx);
        assert_eq!(call_in(&mut app, &ctx, "ui.click", json!({"x": 10, "y": 10}))["ok"], true);
        assert!(!app.synthetic.is_empty());
    }

    /// A click on the padding of the Hex form's Target box aims the view's picks there; a pick of
    /// the source face then is refused in that box, not put in the Source box.
    #[test]
    fn a_click_anywhere_on_a_hex_box_aims_the_picks_there() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        let dir = std::env::temp_dir().join(format!("fieldcraft-hex-aim-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.start("mesh.hex.generate").unwrap();
        if let Some(d) = app.dialog.as_mut() {
            d.text = json!({"method": "extrude"}).to_string();
        }
        for _ in 0..3 {
            frame(&mut app, &ctx);
        }
        assert_eq!(app.hex_slot(), Some(crate::selection::Slot::Source));
        let target = solidcraft_ui_registry::rect_of("form:hex:2").unwrap();
        let at = target.right_bottom() - egui::vec2(3.0, 3.0);
        call_in(&mut app, &ctx, "ui.click", json!({"x": at.x, "y": at.y}));
        settle(&mut app, &ctx);
        assert_eq!(app.hex_slot(), Some(crate::selection::Slot::Surface));
        let found = app.hex_detect().unwrap();
        let reply = found.as_ref().as_ref().unwrap();
        let (body, source) = (reply["bodies"][0]["body"].clone(), reply["bodies"][0]["methods"]["extrude"]["source"][0].clone());
        let r = call_in(&mut app, &ctx, "ui.select", json!({"clear": true, "geometry": [{"body": body, "face": source}]}));
        assert_eq!(r["ok"], true, "{r}");
        settle(&mut app, &ctx);
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert!(params.get("source").is_none() && params.get("to_surface").is_none(), "{params}");
        let (slot, why) = app.hex_refusal().unwrap();
        assert!(slot == crate::selection::Slot::Surface && why.contains("is the source face"), "{why}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Select on geometry (#1584): with element faces or nodes picked on faces, a click on the
    /// cantilever's free end selects the mesh of that kind on the end face; Cmd (toggle) takes it
    /// out again, and with it off a click picks one element face.
    #[test]
    fn a_click_on_a_face_selects_the_mesh_on_it() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        let ctx = egui::Context::default();
        assert_eq!(call_in(&mut app, &ctx, "ui.view", json!({"view": "right"}))["ok"], true);
        app.fit_view();
        frame(&mut app, &ctx);
        let at = crate::viewport::to_screen(&app, crate::results::tests::mm([100.0, 2.5, 7.5])).unwrap();
        let r = call_in(&mut app, &ctx, "ui.select", json!({"filter": "element_faces", "on_geometry": "faces", "at": [at.x, at.y]}));
        assert_eq!((&r["result"]["count"], &r["result"]["on_geometry"]), (&json!(8), &json!("faces")), "{r}");
        let r = call_in(&mut app, &ctx, "ui.select", json!({"filter": "nodes", "at": [at.x, at.y]}));
        assert_eq!(r["result"]["count"], 15, "{r}");
        let r = call_in(&mut app, &ctx, "ui.select", json!({"at": [at.x, at.y], "mode": "toggle"}));
        assert_eq!(r["result"]["count"], 0, "{r}");
        assert_eq!(call_in(&mut app, &ctx, "ui.select", json!({"on_geometry": "nodes"}))["ok"], false);
        // A refused request changes none of the pick settings it carried.
        let r = call_in(&mut app, &ctx, "ui.select", json!({"filter": "elements", "box_mode": true, "on_geometry": null, "mode": "sideways"}));
        assert_eq!(r["ok"], false, "{r}");
        assert!(app.pick.filter == crate::selection::Filter::Nodes, "the filter stays");
        assert!(app.pick.tool.on_geometry == Some(crate::selection::Filter::Faces), "geometry picking stays");
        assert!(app.pick.tool.by == crate::selection::tools::By::Click, "box mode stays off");
        let r = call_in(&mut app, &ctx, "ui.select", json!({"on_geometry": null, "filter": "element_faces", "at": [at.x, at.y]}));
        assert_eq!((&r["result"]["count"], &r["result"]["on_geometry"]), (&json!(1), &Value::Null), "{r}");
        // The end face's menu offers Select Mesh on This, which selects its element faces.
        let r = call_in(&mut app, &ctx, "ui.item", json!({"kind": "mesh", "name": "Beam", "action": "select_mesh"}));
        assert_eq!(r["ok"], true, "{r}");
        let picked = &app.pick.selection;
        assert!(picked.filter() == Some(crate::selection::Filter::ElementFaces) && picked.len() > 8, "the beam's skin: {}", picked.summary());
    }

    /// The cantilever's free end (x = 100), looked at from +x: picked by a simulated click and
    /// by `ui.select`, made into a set through the set form's Target row, and resolved.
    #[test]
    fn the_cantilevers_end_is_picked_and_made_a_set_over_the_control_channel() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        let ctx = egui::Context::default();
        assert_eq!(call_in(&mut app, &ctx, "ui.view", json!({"view": "right"}))["ok"], true);
        app.fit_view();
        frame(&mut app, &ctx);
        let viewport = app.viewport.rect.unwrap();
        // A click on the end cell at y ∈ [0, 5], z ∈ [5, 10] picks the element face there.
        let at = crate::viewport::to_screen(&app, crate::results::tests::mm([100.0, 2.5, 7.5])).unwrap();
        assert_eq!(call_in(&mut app, &ctx, "ui.select", json!({"filter": "element_faces"}))["result"]["count"], 0);
        call_in(&mut app, &ctx, "ui.click", json!({"x": at.x, "y": at.y}));
        for _ in 0..4 {
            frame(&mut app, &ctx);
        }
        let r = call_in(&mut app, &ctx, "ui.selection", json!({}));
        let items = r["result"]["items"].as_array().cloned().unwrap_or_default();
        assert_eq!(items.len(), 1, "{r}");
        let picked: fieldcraft_model::ElementFace = serde_json::from_value(items[0].clone()).unwrap();
        let corners: Vec<[f64; 3]> = app
            .session
            .model
            .face_nodes(picked)
            .unwrap()
            .iter()
            .map(|n| fieldcraft_engine::units::to_geometry_point(app.session.model.node(*n).unwrap().xyz))
            .collect();
        let near = |v: f64, lo: f64, hi: f64| v > lo - 1e-9 && v < hi + 1e-9;
        assert!(corners.iter().all(|p| near(p[0], 100.0, 100.0) && near(p[1], 0.0, 5.0) && near(p[2], 5.0, 10.0)), "{corners:?}");
        // What is under the pointer is the hover.
        assert_eq!(r["result"]["hover"], items[0]);
        // The same pick by `ui.select {at}`, added to with Cmd (toggle) removes it again.
        let r = call_in(&mut app, &ctx, "ui.select", json!({"at": [at.x, at.y], "mode": "toggle"}));
        assert_eq!(r["result"]["count"], 0, "{r}");
        // A box over the whole viewport holds the end's eight element faces (the rest are hidden).
        let corners = [viewport.left(), viewport.top(), viewport.right(), viewport.bottom()];
        let r = call_in(&mut app, &ctx, "ui.select", json!({"box": corners}));
        assert_eq!(r["result"]["count"], 8, "{r}");
        assert!(r["result"]["items"].as_array().unwrap().iter().all(|f| f["face"] == items[0]["face"]));
        // The set form's Target row takes them; the set resolves to the end's faces and nodes.
        call_in(&mut app, &ctx, "ui.start", json!({"command": "model.set.create"}));
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "end"}, "use_selection": true, "run": true}));
        assert_eq!(r["ok"], true, "{r}");
        let r = call_in(&mut app, &ctx, "engine.execute", json!({"command": "model.set.resolve", "params": {"name": "end"}}));
        assert_eq!((r["result"]["faces"]["count"].as_u64(), r["result"]["nodes"]["count"].as_u64()), (Some(8), Some(15)), "{r}");
        // A boundary condition's Target row names the set that has exactly the selection.
        call_in(&mut app, &ctx, "ui.start", json!({"command": "model.boundary_condition.create"}));
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "Hold", "type": "fixed"}, "use_selection": true, "run": true}));
        assert_eq!(r["ok"], true, "{r}");
        let bc = serde_json::to_value(app.session.model.boundary_conditions().get("Hold").unwrap()).unwrap();
        assert_eq!(bc["target"], json!({"set": "end"}), "{bc}");
        // Nodes in the box: the end's 3 × 5, none of those behind it.
        let r = call_in(&mut app, &ctx, "ui.select", json!({"filter": "nodes", "box": corners}));
        assert_eq!(r["result"]["count"], 15, "{r}");
        // A selection no set has: Use selection names a set made only on OK, so Cancel leaves
        // the model as it was (#337).
        let r = call_in(&mut app, &ctx, "ui.select", json!({"nodes": [1, 2]}));
        assert_eq!(r["result"]["count"], 2, "{r}");
        let sets = app.session.model.sets().len();
        call_in(&mut app, &ctx, "ui.start", json!({"command": "model.boundary_condition.create"}));
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "Pin", "type": "fixed"}, "use_selection": true}));
        assert_eq!(r["ok"], true, "{r}");
        assert_eq!(app.session.model.sets().len(), sets);
        app.close_dialog();
        assert_eq!(app.session.model.sets().len(), sets, "Cancel leaves no set behind");
        call_in(&mut app, &ctx, "ui.start", json!({"command": "model.boundary_condition.create"}));
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "Pin", "type": "fixed"}, "use_selection": true, "run": true}));
        assert_eq!(r["ok"], true, "{r}");
        let bc = serde_json::to_value(app.session.model.boundary_conditions().get("Pin").unwrap()).unwrap();
        assert_eq!(bc["target"], json!({"set": "Pin-set"}), "{bc}");
        assert_eq!(app.session.model.resolve_set("Pin-set").unwrap().nodes, [1, 2]);
        assert_eq!(app.selected, Some((crate::browser::Def::BoundaryCondition, "Pin".into())), "what OK made is selected");
        // The picks the condition took are spent: the next form starts with nothing picked (#1590).
        frame(&mut app, &ctx);
        assert_eq!(call_in(&mut app, &ctx, "ui.selection", json!({}))["result"]["count"], 0);
        let r = call_in(&mut app, &ctx, "ui.start", json!({"command": "model.load.create"}));
        assert_eq!(r["ok"], true, "{r}");
        let load = app.dialog.as_ref().map(|d| d.text.clone()).expect("the load form is open");
        assert!(!load.contains("Pin-set"), "{load}");
        app.close_dialog();
        // A condition on a set that is not the picks leaves them picked.
        let r = call_in(&mut app, &ctx, "ui.select", json!({"nodes": [1, 2]}));
        assert_eq!(r["result"]["count"], 2, "{r}");
        call_in(&mut app, &ctx, "ui.start", json!({"command": "model.boundary_condition.create"}));
        let held = json!({"name": "Held", "type": "fixed", "target": {"set": "end"}});
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"params": held, "run": true}));
        assert_eq!(r["ok"], true, "{r}");
        frame(&mut app, &ctx);
        assert_eq!(call_in(&mut app, &ctx, "ui.selection", json!({}))["result"]["count"], 2);
        // The set the form names is the one checked, not the first set with the same members: one
        // made while the form is open, sorting before it, does not keep the picks.
        call_in(&mut app, &ctx, "ui.start", json!({"command": "model.boundary_condition.create"}));
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "Pin2", "type": "fixed"}, "use_selection": true}));
        assert_eq!(r["ok"], true, "{r}");
        app.run("model.set.create", json!({"name": "A-copy", "nodes": [1, 2]})).unwrap();
        app.run_dialog().unwrap();
        frame(&mut app, &ctx);
        assert_eq!(call_in(&mut app, &ctx, "ui.selection", json!({}))["result"]["count"], 0);
        // A form whose command runs as a background job (a long History edit) spends only the
        // picks it was submitted with: picks the open form takes while it runs stay picked.
        app.run("model.set.create", json!({"name": "one", "nodes": [1]})).unwrap();
        let r = call_in(&mut app, &ctx, "ui.select", json!({"nodes": [1, 2]}));
        assert_eq!(r["result"]["count"], 2, "{r}");
        call_in(&mut app, &ctx, "ui.start", json!({"command": "model.boundary_condition.create"}));
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "Pin3", "type": "fixed"}, "use_selection": true}));
        assert_eq!(r["ok"], true, "{r}");
        // A frame first, so the form follows the picks made after OK.
        frame(&mut app, &ctx);
        app.note_spent_picks();
        let names =
            |app: &ModelApp| app.dialog.as_ref().map(|d| (d.picked_set.as_ref().map(|p| p.0.clone()), d.spent_picks.as_ref().map(|p| p.0.clone())));
        let spent = names(&app).and_then(|(_, spent)| spent);
        assert!(spent.is_some(), "OK noted the picks it took");
        let r = call_in(&mut app, &ctx, "ui.select", json!({"nodes": [1]}));
        assert_eq!(r["result"]["count"], 1, "{r}");
        frame(&mut app, &ctx);
        assert_eq!(names(&app), Some((Some("one".into()), spent.clone())), "the form follows the new picks; OK's stay noted");
        // A second OK while the job runs is refused, and leaves the picks the job spends as they were.
        app.start_job("model.info", json!({})).unwrap();
        assert!(app.run_dialog().is_err());
        assert_eq!(names(&app), Some((Some("one".into()), spent)));
        app.cancel_loading();
        app.form_done();
        frame(&mut app, &ctx);
        assert_eq!(call_in(&mut app, &ctx, "ui.selection", json!({}))["result"]["count"], 1);
        app.close_dialog();
        // Escape clears the selection.
        call_in(&mut app, &ctx, "ui.key", json!({"key": "Escape"}));
        frame(&mut app, &ctx);
        assert_eq!(call_in(&mut app, &ctx, "ui.selection", json!({}))["result"]["count"], 0);
    }

    /// Text typed into one form never lands in the next one (#219): Young's modulus is focused
    /// and typed into, Plasticity opens straight over it, and its yield stress stays empty, both
    /// when the text arrives in the same frame as the switch and when it is typed afterwards.
    #[test]
    fn typing_never_crosses_into_the_next_form() {
        let ctx = egui::Context::default();
        for same_frame in [true, false] {
            let mut app = ModelApp::new(Session::default());
            // Plasticity needs a material to act on.
            app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 1, "poisson": 0.3}})).unwrap();
            call_in(&mut app, &ctx, "ui.start", json!({"command": "model.material.create"}));
            for _ in 0..2 {
                frame(&mut app, &ctx);
            }
            let opening = app.dialog.as_ref().unwrap().opening;
            let form = egui::Id::unique(("fc_form", "model.material.create", opening));
            let young = ctx.read_response(egui::Id::unique(("fc_form", form, "elastic/young"))).expect("the Young's modulus field").rect.center();
            call_in(&mut app, &ctx, "ui.click", json!({"x": young.x, "y": young.y}));
            for _ in 0..3 {
                frame(&mut app, &ctx);
            }
            assert!(ctx.memory(|m| m.focused()).is_some(), "the click focuses Young's modulus");
            if !same_frame {
                call_in(&mut app, &ctx, "ui.start", json!({"command": "model.material.plasticity"}));
            }
            call_in(&mut app, &ctx, "ui.text", json!({"text": "210000"}));
            if same_frame {
                call_in(&mut app, &ctx, "ui.start", json!({"command": "model.material.plasticity"}));
            }
            for _ in 0..3 {
                frame(&mut app, &ctx);
            }
            let d = app.dialog.as_ref().unwrap();
            assert_eq!(d.command, "model.material.plasticity");
            assert!(!d.text.contains("210000"), "same frame {same_frame}: {}", d.text);
            assert!(ctx.memory(|m| m.focused()).is_none(), "the new form does not inherit the focus");
        }
    }

    #[test]
    fn hostile_selections_are_refused_or_capped() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        // Before the viewport is drawn, a point has nothing to pick on.
        assert_eq!(call_in(&mut app, &ctx, "ui.select", json!({"at": [10, 10]}))["ok"], false);
        // An empty scene picks nothing anywhere.
        frame(&mut app, &ctx);
        for filter in ["faces", "edges", "vertices", "bodies", "nodes", "element_faces", "elements"] {
            let r = call_in(&mut app, &ctx, "ui.select", json!({"filter": filter, "at": [700, 450]}));
            assert_eq!(r["result"]["count"], 0, "{filter}: {r}");
        }
        for bad in [
            json!({"filter": "atoms"}),
            json!({"mode": "xor", "nodes": [1]}),
            json!({"at": [1e300, 5]}),
            json!({"at": "here"}),
            json!({"at": [1, 2, 3]}),
            json!({"box": [0, 0, 1]}),
            json!({"box": [0, f64::MAX, 1, 1]}),
            json!({"nodes": [0]}),
            json!({"faces": [{"element": 1}]}),
            json!({"geometry": [{"body": "B", "face": ""}]}),
            json!({"elements": vec![1; crate::selection::MAX_SELECTION + 1]}),
        ] {
            let r = call_in(&mut app, &ctx, "ui.select", bad.clone());
            assert_eq!(r["ok"], false, "{bad}: {r}");
        }
        // A huge selection is capped and says so.
        let all: Vec<u32> = (1..=crate::selection::MAX_SELECTION as u32).collect();
        call_in(&mut app, &ctx, "ui.select", json!({"nodes": all}));
        let r = call_in(&mut app, &ctx, "ui.select", json!({"elements": [1, 2], "mode": "add"}));
        assert_eq!((r["result"]["count"].as_u64(), r["result"]["capped"].as_bool()), (Some(crate::selection::MAX_SELECTION as u64), Some(true)));
        // The form's Target row: no form, a command without a target.
        assert_eq!(call_in(&mut app, &ctx, "ui.dialog", json!({"use_selection": true}))["ok"], false);
        call_in(&mut app, &ctx, "ui.start", json!({"command": "mesh.node.add"}));
        assert_eq!(call_in(&mut app, &ctx, "ui.dialog", json!({"use_selection": true}))["ok"], false);
        // `ui.select` with a definition still selects in the browser; `clear` empties the viewport's.
        assert_eq!(call_in(&mut app, &ctx, "ui.select", json!({"clear": true}))["result"]["count"], 0);
        frame(&mut app, &ctx);
    }

    /// New Set over the control channel: its members are the ones `ui.dialog` gives, a draw in
    /// between keeps them, and a submit with nothing picked is refused with why, as Create waits.
    #[test]
    fn new_sets_members_follow_ui_dialog() {
        let ctx = egui::Context::default();
        let mut session = Session::default();
        session.model = crate::selection::tests::bar(2, 1, 1);
        let mut app = ModelApp::new(session);
        call_in(&mut app, &ctx, "ui.start", json!({"command": "model.set.create"}));
        frame(&mut app, &ctx);
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "End"}, "submit": true}));
        assert_eq!(r["ok"], false, "{r}");
        assert!(r["error"].as_str().is_some_and(|e| e.contains("Pick what the set holds")), "{r}");
        call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "End", "nodes": [1]}}));
        frame(&mut app, &ctx);
        call_in(&mut app, &ctx, "ui.dialog", json!({"params": {"name": "End", "nodes": [2]}}));
        frame(&mut app, &ctx);
        assert_eq!(app.pick.selection.items().iter().cloned().collect::<Vec<_>>(), vec![crate::selection::Item::Node(2)]);
        let r = call_in(&mut app, &ctx, "ui.dialog", json!({"submit": true}));
        assert_eq!(r["ok"], true, "{r}");
        assert_eq!(app.session.model.set("End").map(|s| s.nodes.clone()), Some(vec![2]));
    }

    #[test]
    fn the_command_form_is_driven_after_ui_start() {
        let mut app = ModelApp::new(Session::default());
        assert_eq!(call(&mut app, "ui.dialog", json!({"run": true}))["ok"], false);
        assert_eq!(call(&mut app, "ui.start", json!({"command": "mesh.node.add"}))["result"]["dialog"], "mesh.node.add");
        // The form has fields, never a text: parameters that are not an object are refused and
        // leave the form as it was.
        let before = app.dialog.as_ref().map(|d| d.text.clone());
        assert_eq!(call(&mut app, "ui.dialog", json!({"params": [1, 2]}))["ok"], false);
        assert_eq!(app.dialog.as_ref().map(|d| d.text.clone()), before);
        let r = call(&mut app, "ui.dialog", json!({"params": {"label": 3, "xyz": [1, 2, 3]}, "run": true}));
        assert_eq!(r["ok"], true, "{r}");
        assert!(app.dialog.is_none() && app.session.model.node(3).is_some());
    }

    /// A section's Kind given through `ui.dialog` is kept: its region does not refit it (#1355).
    #[test]
    fn a_kind_given_through_the_form_is_kept() {
        let mut app = ModelApp::new(Session::default());
        app.run("mesh.block", json!({"body": "P", "kind": "quad4", "corners": [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], "divisions": [1, 1]}))
            .unwrap();
        app.run("model.set.create", json!({"name": "P", "geometry": [{"body": "P"}]})).unwrap();
        app.run("model.material.create", json!({"name": "M", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0.3}})).unwrap();
        app.open_form("model.section.create", json!({}));
        let kind = json!({"type": "plane_strain", "thickness": 4});
        let r = call(&mut app, "ui.dialog", json!({"params": {"name": "S", "set": "P", "material": "M", "kind": kind}}));
        assert_eq!(r["ok"], true, "{r}");
        app.follow_section_kind();
        let text: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!(text["kind"], kind);
        // Parameters without a Kind give it back to the region.
        call(&mut app, "ui.dialog", json!({"params": {"name": "S", "set": "P", "material": "M"}}));
        app.follow_section_kind();
        let text: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!(text["kind"]["type"], "shell", "{text}");
    }

    /// A form started from anywhere but its tab (`ui.start`, the search, the browser) brings the
    /// tab its entry lives on, as a click there would (A4-5).
    #[test]
    fn a_form_started_elsewhere_shows_its_tab() {
        use fieldcraft_engine::catalogue::{Tab, Workspace};
        let mut app = ModelApp::new(Session::default());
        assert_eq!((app.ui.workspace, app.ui.tab), (Workspace::Mesh, Tab::Geometry));
        assert_eq!(call(&mut app, "ui.start", json!({"command": "model.material.create"}))["result"]["dialog"], "model.material.create");
        assert_eq!((app.ui.workspace, app.ui.tab), (Workspace::Model, Tab::Materials));
    }

    /// Deleting a definition in use is refused: `ui.prompt` "delete" answers why, deletes nothing
    /// and leaves the prompt up to be closed (A4-10).
    #[test]
    fn a_refused_delete_answers_an_error() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        let load = app.session.model.loads().keys().next().cloned().unwrap();
        app.ask_delete(crate::browser::Def::Load, &load);
        let r = call(&mut app, "ui.prompt", json!({"answer": "delete"}));
        assert_eq!(r["ok"], false, "{r}");
        assert!(r["error"].as_str().is_some_and(|e| e.starts_with("not allowed: ") && e.contains(&load)), "{r}");
        assert!(app.session.model.loads().contains_key(&load) && app.prompt.is_some());
        assert_eq!(call(&mut app, "ui.prompt", json!({"answer": "close"}))["ok"], true);
        assert!(app.prompt.is_none() && app.session.model.loads().contains_key(&load));
        // Its way there: deactivate, then the same prompt deletes it.
        app.ask_delete(crate::browser::Def::Load, &load);
        assert!(call(&mut app, "ui.inspect", json!({}))["result"]["prompt"]["deactivate"].is_string());
        assert_eq!(call(&mut app, "ui.prompt", json!({"answer": "deactivate"}))["ok"], true);
        assert_eq!(call(&mut app, "ui.prompt", json!({"answer": "delete"}))["ok"], true);
        assert!(!app.session.model.loads().contains_key(&load));
    }

    /// A sample opens as a job however it is asked for (the Samples window, `engine.execute`):
    /// the window and the control channel answer while it is built and meshed (#552).
    #[test]
    fn a_sample_opens_while_the_window_answers() {
        let mut app = ModelApp::new(Session::default());
        assert_eq!(call(&mut app, "ui.start", json!({"command": "file.sample"}))["ok"], true);
        let r = call(&mut app, "ui.prompt", json!({"answer": "open", "name": "cantilever"}));
        assert_eq!(r["ok"], true, "{r}");
        let r = call(&mut app, "ui.inspect", json!({}));
        assert_eq!((r["result"]["busy"].as_str(), r["result"]["model"]["nodes"].as_u64()), (Some("Opening the Cantilever sample"), Some(0)), "{r}");
        // Commands and scripts wait for it: the opened session replaces the window's.
        let script = json!({"commands": [{"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}}]});
        let r = call(&mut app, "engine.script", script);
        assert!(r["error"].as_str().is_some_and(|e| e.contains("Opening the Cantilever sample")), "{r}");
        app.wait_loaded();
        assert!(!app.session.model.nodes().is_empty());
        let r = call(&mut app, "engine.execute", json!({"command": "file.sample", "params": {"name": "impact"}, "wait": false}));
        assert_eq!((r["ok"].as_bool(), app.busy()), (Some(true), Some("Opening the Bar Impact sample")), "{r}");
        let r = call(&mut app, "job.wait", json!({}));
        assert_eq!(r["result"]["sample"], "impact", "{r}");
        assert!(app.session.model.step("Impact").is_some() && !app.session.is_dirty());
    }

    /// `job.status` carries the live report of a running fluid solve (steps, device, stop, its series), and `job.preview` the
    /// field preview only when its revision changed.
    #[test]
    fn job_status_carries_live() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&json!([
            {"command": "model.material.create", "params": {"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
            {"command": "model.fluid_domain.create", "params": {"name": "Duct", "material": "Oil", "min": [0, 0, 0], "max": [2, 1, 0.125], "spacing": 0.125,
                "faces": {"x_min": {"type": "velocity", "velocity": [0.1, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}}}},
            {"command": "model.step.create", "params": {"name": "Flow", "procedure": {"type": "fluid", "domain": "Duct", "steps": 20, "frames": 2}}},
        ]))
        .unwrap();
        let r = call(&mut app, "engine.execute", json!({"command": "solve.fluid", "params": {}, "wait": false}));
        assert_eq!(r["ok"], true, "{r}");
        // The finished job stays listed until the window collects it: wait for the solve's own stop report.
        let progress = app.loading.as_ref().unwrap().progress.clone();
        for _ in 0..2000 {
            if progress.live().stop.is_some() {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        let r = call(&mut app, "job.status", json!({}));
        let live = &r["result"]["job"]["live"];
        assert_eq!(live["stop"]["reason"], "completed", "{r}");
        assert!(live["total_steps"].as_u64().is_some_and(|n| n > 0) && live["steps"] == live["total_steps"], "{live}");
        assert!(live["cells"].as_u64().is_some_and(|n| n > 0) && live["device"].as_str().is_some_and(|d| !d.is_empty()), "{live}");
        assert!(live["series"].as_array().is_some_and(|s| s.iter().all(|s| s["points"].is_array())), "{live}");
        assert!(r["result"]["job"].get("ns_per_cell_step").is_some() && r["result"]["job"].get("eta").is_some());
        // A preview is read once per revision.
        let r = call(&mut app, "job.preview", json!({}));
        assert_eq!(r["result"]["preview"], Value::Null, "the lattice run has none: {r}");
        fieldcraft_model::progress::scoped(Some(progress), || {
            fieldcraft_model::progress::live_preview("vorticity", 1.5, &std::sync::Arc::new(vec![7, 9]), vec![0.5, -0.5]);
        });
        let r = call(&mut app, "job.preview", json!({"revision": 0}));
        assert_eq!(r["result"]["labels"], json!([7, 9]), "{r}");
        assert_eq!((r["result"]["values"].clone(), r["result"]["revision"].clone()), (json!([0.5, -0.5]), json!(1)));
        let r = call(&mut app, "job.preview", json!({"revision": 1}));
        assert_eq!(r["result"], json!({"revision": 1, "same": true}), "{r}");
        app.wait_loaded();
        assert_eq!(call(&mut app, "job.preview", json!({}))["ok"], false);
    }

    /// `ui.drop` stands in for the window system: the next frame opens the files as a drop does.
    #[test]
    fn dropped_files_open_as_a_drop_does() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-drop-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.sc");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        let mut app = ModelApp::new(Session::default());
        let r = call(&mut app, "ui.drop", json!({"paths": [design.to_string_lossy()]}));
        assert_eq!(r["result"]["dropped"], 1, "{r}");
        assert!(app.session.design.is_none(), "nothing opens before the next frame");
        app.logic(&egui::Context::default());
        assert_eq!(app.busy(), Some("Opening plate.sc"));
        app.wait_loaded();
        assert_eq!(app.session.design.as_ref().map(|d| d.bodies.len()), Some(1));
        assert_eq!(app.status.as_ref().map(|s| s.text.as_str()), Some("Opened plate.sc: 1 body"));
        for bad in [json!({}), json!({"paths": []}), json!({"paths": [""]}), json!({"paths": [3]}), json!({"paths": vec!["a.solidcraft"; 17]})] {
            assert_eq!(call(&mut app, "ui.drop", bad.clone())["ok"], false, "{bad}");
        }
        assert!(app.synthetic_drops.is_empty());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ui_render_writes_a_png_of_the_model() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::script()).unwrap();
        let path = std::env::temp_dir().join(format!("fieldcraft-render-{}.png", std::process::id()));
        let r = call(&mut app, "ui.render", json!({"path": path.to_string_lossy(), "width": 120, "height": 80}));
        assert_eq!(r["ok"], true, "{r}");
        assert_eq!(r["result"]["renderer"]["kind"], "cpu", "{r}");
        let bytes = std::fs::read(&path).unwrap();
        assert!(bytes.starts_with(&[0x89, b'P', b'N', b'G']));
        let _ = std::fs::remove_file(&path);
        assert_eq!(call(&mut app, "ui.render", json!({}))["ok"], false);
    }

    #[test]
    fn ui_render_refuses_hostile_sizes() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::script()).unwrap();
        let path = std::env::temp_dir().join(format!("fieldcraft-render-hostile-{}.png", std::process::id()));
        let path = path.to_string_lossy();
        for (w, h) in [
            (json!(100_000), json!(100_000)),
            (json!(8192), json!(8192)),
            (json!(1e12), json!(10)),
            (json!(-5), json!(10)),
            (json!(0), json!(10)),
            (json!(10.5), json!(10)),
            (json!("big"), json!(10)),
            (json!(f64::MAX), json!(f64::MIN)),
        ] {
            let r = call(&mut app, "ui.render", json!({"path": path, "width": w, "height": h}));
            assert_eq!(r["ok"], false, "{w} x {h}: {r}");
        }
        assert!(std::fs::metadata(&*path).is_err(), "nothing is written for a refused size");
    }

    #[test]
    fn hostile_requests_never_panic() {
        let mut app = ModelApp::new(Session::default());
        let hostile = [
            json!(null),
            json!([]),
            json!({"x": 1e300, "y": f64::MAX, "x0": -1e308, "y0": 0, "x1": 1e308, "y1": 1, "steps": 1e12, "delta": 1e300}),
            json!({"width": 1e12, "height": -5, "path": ""}),
            json!({"command": 5, "params": "x", "commands": {"a": 1}}),
            json!({"key": "NoSuchKey", "text": 7, "view": null, "points": [[1], "x", null]}),
            json!({"tab": "nope", "command": "mesh.tet.generate"}),
            json!({"tab": 3}),
        ];
        for method in [
            "engine.execute",
            "engine.script",
            "ui.set",
            "ui.view",
            "ui.camera",
            "ui.start",
            "ui.dialog",
            "ui.move",
            "ui.click",
            "ui.drag",
            "ui.scroll",
            "ui.key",
            "ui.text",
            "ui.worldToScreen",
            "ui.resize",
            "ui.render",
            "ui.capture",
            "ui.toolbar",
            "ui.prompt",
            "ui.item",
            "ui.select",
            "ui.path",
            "ui.selection",
            "ui.fullscreen",
            "ui.drop",
            "ui.reset_layout",
        ] {
            for p in &hostile {
                let _ = call(&mut app, method, p.clone());
            }
        }
        assert!(app.synthetic.len() < 1000);
    }

    #[test]
    fn the_toolbar_lists_every_entry_and_switches_tabs() {
        let mut app = ModelApp::new(Session::default());
        assert_eq!(call(&mut app, "ui.set", json!({"tab": "mesh"}))["ok"], true);
        let r = call(&mut app, "ui.toolbar", json!({}));
        assert_eq!(r["result"]["tab"], "mesh", "{r}");
        let entries = r["result"]["entries"].as_array().unwrap();
        assert_eq!(entries.len(), fieldcraft_engine::catalogue::CATALOGUE.len());
        let soon = entries.iter().find(|e| e["id"] == "mesh.order.quadratic").unwrap();
        assert_eq!((soon["coming_soon"].as_str(), soon["command"].is_null()), (Some("M2"), true));
        assert_eq!(call(&mut app, "ui.set", json!({"tab": "nope"}))["ok"], false);
        // A workspace brings its first tab; a tab brings its workspace.
        let r = call(&mut app, "ui.set", json!({"workspace": "model"}));
        assert_eq!((r["result"]["workspace"].as_str(), r["result"]["tab"].as_str()), (Some("model"), Some("materials")));
        let r = call(&mut app, "ui.set", json!({"tab": "view"}));
        assert_eq!(r["result"]["workspace"], "results");
        let r = call(&mut app, "ui.start", json!({"command": "mesh.order.quadratic"}));
        assert_eq!((r["ok"].as_bool(), r["error"].as_str()), (Some(false), Some("Quadratic is coming soon (M2)")));
    }

    #[test]
    fn ui_capture_saves_the_whole_window() {
        let mut app = ModelApp::new(Session::default());
        let path = std::env::temp_dir().join(format!("fieldcraft-capture-{}.png", std::process::id()));
        let r = call(&mut app, "ui.capture", json!({"path": path.to_string_lossy(), "width": 640, "height": 400, "scale": 1}));
        assert_eq!(
            (r["ok"].as_bool(), r["result"]["width"].as_u64(), r["result"]["offscreen"].as_bool()),
            (Some(true), Some(640), Some(true)),
            "{r}"
        );
        assert!(std::fs::read(&path).unwrap().starts_with(&[0x89, b'P', b'N', b'G']));
        let _ = std::fs::remove_file(&path);
        for bad in [json!({"width": "x"}), json!({"width": 1e9}), json!({"scale": 0}), json!({"height": -1})] {
            assert_eq!(call(&mut app, "ui.capture", bad.clone())["ok"], false, "{bad}");
        }
    }

    #[test]
    fn ui_inspect_reports_deterministic_panels_schema() {
        let mut app = ModelApp::new(Session::default());
        let r = call(&mut app, "ui.inspect", json!({}));
        assert_eq!(r["ok"], true, "{r}");
        let panels = r["result"]["panels"].as_array().expect("ui.inspect.panels array");
        let ids: Vec<&str> = panels.iter().filter_map(|p| p["id"].as_str()).collect();
        assert_eq!(ids, vec!["browser", "history", "inspector", "study"]);
        for panel in panels {
            for key in ["id", "visible", "has_content", "host", "zone", "rect", "active_title", "native_supported"] {
                assert!(panel.get(key).is_some(), "missing {key} in {panel}");
            }
        }
    }

    /// `ui.set` keeps the Navigation settings to what Settings › Navigation can hold, as
    /// `ui.settings` does: a wheel that stops or turns the other way, or one key for two orbit
    /// actions, is refused and changes nothing.
    #[test]
    fn ui_set_refuses_navigation_settings_the_page_cannot_hold() {
        let mut app = ModelApp::new(Session::default());
        for bad in [json!({"wheel_zoom_speed": 0}), json!({"wheel_zoom_speed": -1}), json!({"roll_key": "alt", "free_orbit_key": "alt"})] {
            let r = call(&mut app, "ui.set", bad.clone());
            assert_eq!(r["ok"], false, "{bad}: {r}");
            assert_eq!(app.ui.navigation, crate::navigation::NavSettings::default(), "{bad}");
        }
        assert_eq!(call(&mut app, "ui.set", json!({"wheel_zoom_speed": 2.0}))["ok"], true);
        assert_eq!(app.ui.navigation.wheel_zoom_speed, 2.0);
    }

    #[test]
    fn ui_set_validates_browser_width_and_syncs_panels() {
        let mut app = ModelApp::new(Session::default());
        let initial_width = app.ui.browser_width;
        for bad in [json!({"browser_width": "wide"}), json!({"browser_width": 50.0}), json!({"browser_width": 9999.0})] {
            let r = call(&mut app, "ui.set", bad.clone());
            assert_eq!(r["ok"], false, "{bad}: {r}");
            assert_eq!(app.ui.browser_width, initial_width);
        }

        let r = call(
            &mut app,
            "ui.set",
            json!({
                "browser_width": 320.0,
                "browser_collapsed": true,
                "show_tree": false,
                "show_timeline": false,
                "history_dock": "top"
            }),
        );
        assert_eq!(r["ok"], true, "{r}");
        let panels = app.panels.as_ref().unwrap();
        assert_eq!(panels.browser_width(), 320.0);
        assert!(panels.browser_collapsed());
        assert_eq!(panels.history_dock(), crate::shell::HistoryDock::Top);
        let inspect = call(&mut app, "ui.inspect", json!({}));
        let entries = inspect["result"]["panels"].as_array().unwrap();
        let browser = entries.iter().find(|p| p["id"] == "browser").unwrap();
        let history = entries.iter().find(|p| p["id"] == "history").unwrap();
        assert_eq!(browser["visible"], false);
        assert_eq!(history["visible"], false);
    }

    #[test]
    fn ui_set_propagates_shared_section_browser_width_error() {
        use solidcraft_panel_layout::{Destination, InstanceId, Mutation, Point, SectionId, SectionLocation, Size};

        let mut app = ModelApp::new(Session::default());
        // Browser alone accepts 170.
        let r = call(&mut app, "ui.set", json!({"browser_width": 170.0}));
        assert_eq!(r["ok"], true, "{r}");
        assert_eq!(app.ui.browser_width, 170.0);

        // Join Browser and Inspector in a 310-pt floating section (Inspector min_width is 180).
        app.selected_mesh = true;
        let ctx = egui::Context::default();
        let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))), ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
        out.textures_delta.clear();

        app.with_panels(|app, panels| {
            let insp = InstanceId::new(crate::panels::PANEL_INSPECTOR).unwrap();
            let browser = InstanceId::new(crate::panels::PANEL_BROWSER).unwrap();
            panels
                .apply_mutations(
                    vec![
                        Mutation::Move {
                            instance: insp.clone(),
                            destination: Destination::NewSection {
                                section: SectionId::new("sec-ctrl-float").unwrap(),
                                index: 0,
                                location: SectionLocation::Floating { origin: Point { x: 80.0, y: 100.0 } },
                                size: Size { width: 310.0, height: 420.0 },
                            },
                        },
                        Mutation::Move {
                            instance: browser,
                            destination: Destination::JoinTab { section: SectionId::new("sec-ctrl-float").unwrap(), index: 0 },
                        },
                    ],
                    true,
                )
                .unwrap();
            app.ui.browser_width = panels.browser_width();
        });
        assert_eq!(app.ui.browser_width, 310.0);

        let err_reply = call(&mut app, "ui.set", json!({"browser_width": 170.0}));
        assert_eq!(err_reply["ok"], false, "{err_reply}");
        assert_eq!(app.ui.browser_width, 310.0);
        assert_eq!(app.panels.as_ref().unwrap().browser_width(), 310.0);
    }

    #[test]
    fn ui_reset_layout_restores_defaults_and_survives_settings_cancel() {
        let mut app = ModelApp::new(Session::default());
        assert_eq!(
            call(
                &mut app,
                "ui.set",
                json!({
                    "browser_width": 340.0,
                    "browser_collapsed": true,
                    "browser_float": true,
                    "show_tree": false,
                    "show_timeline": false,
                    "history_dock": "top"
                }),
            )["ok"],
            true
        );

        app.open_settings();
        let reply = call(&mut app, "ui.reset_layout", json!({}));
        assert_eq!(reply["ok"], true, "{reply}");
        assert_eq!(app.ui.browser_width, crate::browser::WIDTH);
        assert!(!app.ui.browser_collapsed);
        assert!(!app.ui.browser_float);
        assert!(app.ui.show_tree);
        assert!(app.ui.show_timeline);
        assert_eq!(app.ui.history_dock, crate::shell::HistoryDock::Bottom);
        let panels = reply["result"]["panels"].as_array().expect("panels array");
        let browser = panels.iter().find(|p| p["id"] == "browser").unwrap();
        let history = panels.iter().find(|p| p["id"] == "history").unwrap();
        assert_eq!(browser["zone"], "left");
        assert_eq!(history["zone"], "bottom");

        // Cancel in Settings does not undo the reset.
        let cancel = call(&mut app, "ui.settings", json!({"press": "cancel"}));
        assert_eq!(cancel["ok"], true, "{cancel}");
        assert_eq!(app.ui.history_dock, crate::shell::HistoryDock::Bottom);
        assert!(!app.ui.browser_float);
    }

    #[test]
    fn ui_set_places_the_legend_and_refuses_hostile_offsets() {
        let mut app = ModelApp::new(Session::default());
        let r = call(&mut app, "ui.set", json!({"legend_anchor": "bottom_right"}));
        assert_eq!(r["ok"], true, "{r}");
        assert_eq!(app.ui.legend_anchor.corner, crate::shell::Corner::BottomRight);
        let r = call(&mut app, "ui.set", json!({"legend_anchor": {"corner": "top_right", "offset": [40.0, 80.0]}}));
        assert_eq!(r["ok"], true, "{r}");
        let inspect = call(&mut app, "ui.inspect", json!({}));
        assert_eq!(inspect["result"]["ui"]["legend_anchor"], json!({"corner": "top_right", "offset": [40.0, 80.0]}));
        for bad in [json!({"corner": "top_right", "offset": [-5.0, 0.0]}), json!({"corner": "top_right", "offset": [1e30, 0.0]}), json!("centre")] {
            assert_eq!(call(&mut app, "ui.set", json!({"legend_anchor": bad.clone()}))["ok"], false, "{bad}");
        }
        assert_eq!(app.ui.legend_anchor.corner, crate::shell::Corner::TopRight, "a refusal changes nothing");
        assert_eq!(call(&mut app, "ui.reset_layout", json!({}))["ok"], true);
        assert_eq!(app.ui.legend_anchor, crate::shell::LegendAnchor::default());
    }

    #[test]
    fn ui_set_propagates_panel_visibility_error() {
        let mut app = ModelApp::new(Session::default());
        // Toggling Timeline off and back on while docked at Top succeeds (top-strip availability
        // does not leave PanelRuntime refusing reopen).
        let ctx = egui::Context::default();
        assert_eq!(call(&mut app, "ui.set", json!({"history_dock": "top"}))["ok"], true);
        let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))), ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
        out.textures_delta.clear();
        assert_eq!(call(&mut app, "ui.set", json!({"show_timeline": false}))["ok"], true);
        assert_eq!(call(&mut app, "ui.set", json!({"show_timeline": true}))["ok"], true);
        assert!(app.ui.show_timeline);

        // When PanelRuntime rejects a visibility mutation, ui.set returns an error and rolls
        // `app.ui` back rather than discarding it and replying ok.
        assert_eq!(call(&mut app, "ui.set", json!({"history_dock": "bottom", "show_timeline": false}))["ok"], true);
        app.with_panels(|_, panels| panels.set_history_available_for_test(false));
        let reply = call(&mut app, "ui.set", json!({"show_timeline": true}));
        assert_eq!(reply["ok"], false, "expected error from unavailable history reopen: {reply}");
        assert!(!app.ui.show_timeline, "app.ui.show_timeline rolled back to match host");
    }

    #[test]
    fn screenshots_are_saved_as_png() {
        let image = egui::ColorImage::filled([4, 3], egui::Color32::RED);
        let path = std::env::temp_dir().join(format!("fieldcraft-shot-{}.png", std::process::id()));
        let r = save_screenshot(&image, Some(&path.to_string_lossy()));
        assert_eq!(r["ok"], true, "{r}");
        assert!(std::fs::read(&path).unwrap().starts_with(&[0x89, b'P', b'N', b'G']));
        let _ = std::fs::remove_file(&path);
    }

    /// Run what the control channel queued, a frame per event, and settle.
    fn settle(app: &mut ModelApp, ctx: &egui::Context) {
        for _ in 0..400 {
            if app.synthetic.is_empty() {
                break;
            }
            frame(app, ctx);
        }
        frame(app, ctx);
    }

    fn set(app: &mut ModelApp, ctx: &egui::Context, settings: Value) {
        let r = call_in(app, ctx, "ui.set", settings.clone());
        assert_eq!(r["ok"], true, "{settings}: {r}");
    }

    /// The Navigation settings drive the real view: an orbit about the origin keeps it still on
    /// screen; a free orbit goes over the top; the Roll key turns the picture like a dial; a
    /// button's own drag; the wheel's speed and Zoom toward the cursor; a middle double-click.
    #[test]
    fn navigation_settings_drive_the_view() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.open_sample("cantilever");
        app.wait_loaded();
        // The bar's Orbit: a plain left drag turns the view.
        app.nav = crate::BarMode::Orbit;
        for _ in 0..4 {
            frame(&mut app, &ctx);
        }
        let view = app.layout["viewport"];
        let c = view.center() + egui::vec2(view.width() * 0.25, 0.0);
        let drag = |app: &mut ModelApp, from: egui::Pos2, to: egui::Pos2, extra: Value| {
            let mut p = json!({"x0": from.x, "y0": from.y, "x1": to.x, "y1": to.y, "steps": 20});
            if let (Some(o), Some(e)) = (p.as_object_mut(), extra.as_object()) {
                o.extend(e.clone());
            }
            assert_eq!(call_in(app, &ctx, "ui.drag", p)["ok"], true);
            settle(app, &ctx);
        };

        // Orbit around the origin: it keeps its place on screen.
        set(&mut app, &ctx, json!({"orbit_around": "origin"}));
        let origin = crate::viewport::to_screen(&app, fieldcraft_render::Vec3::ZERO).unwrap();
        let yaw = app.cam.yaw;
        drag(&mut app, c, c + egui::vec2(90.0, 30.0), json!({}));
        assert!((app.cam.yaw - yaw).abs() > 0.1, "it turned");
        let now = crate::viewport::to_screen(&app, fieldcraft_render::Vec3::ZERO).unwrap();
        assert!((now - origin).length() < 0.5, "{origin:?} -> {now:?}");

        // A free orbit goes on over the pole: the view ends upside down.
        set(&mut app, &ctx, json!({"free_orbit": true, "orbit_around": "view_centre"}));
        let top = egui::pos2(c.x, view.top() + view.height() * 0.2);
        drag(&mut app, top, top + egui::vec2(0.0, 400.0), json!({}));
        assert!(app.cam.basis().1.z < 0.0, "{:?}", app.cam);
        app.set_view(fieldcraft_render::StandardView::Iso);
        frame(&mut app, &ctx);

        // The Roll key: a quarter turn around the view's centre rolls the picture a quarter turn.
        set(&mut app, &ctx, json!({"free_orbit": false, "roll_key": "alt"}));
        let (yaw, pitch) = (app.cam.yaw, app.cam.pitch);
        let centre = crate::viewport::to_screen(&app, app.cam.target).unwrap();
        drag(&mut app, centre + egui::vec2(150.0, 0.0), centre + egui::vec2(0.0, 150.0), json!({"alt": true}));
        // egui keeps the first few points of a drag for its threshold: a little of the turn.
        assert!((app.cam.roll - std::f64::consts::FRAC_PI_2).abs() < 0.15, "{}", app.cam.roll);
        assert_eq!((app.cam.yaw, app.cam.pitch), (yaw, pitch));
        // A turntable orbit stands it upright again.
        drag(&mut app, c, c + egui::vec2(300.0, 0.0), json!({}));
        assert_eq!(app.cam.roll, 0.0);

        // The middle button made a zoom: dragging down zooms out.
        set(&mut app, &ctx, json!({"nav_button_map": {"middle": "zoom"}}));
        let d = app.cam.distance;
        drag(&mut app, c, c + egui::vec2(0.0, 100.0), json!({"button": "middle"}));
        assert!(app.cam.distance > d * 1.5, "{d} -> {}", app.cam.distance);

        // The wheel at twice the speed zooms twice as far, toward the view's centre when Zoom
        // toward the cursor is off.
        set(&mut app, &ctx, json!({"zoom_to_cursor": false, "wheel_zoom_speed": 1.0}));
        let wheel = |app: &mut ModelApp| {
            let before = app.cam;
            call_in(app, &ctx, "ui.scroll", json!({"x": c.x, "y": c.y, "delta": 2}));
            settle(app, &ctx);
            ((app.cam.distance / before.distance).ln(), (app.cam.target - before.target).len())
        };
        let (one, moved) = wheel(&mut app);
        assert!(one < 0.0 && moved < 1e-12, "{one} {moved}");
        set(&mut app, &ctx, json!({"wheel_zoom_speed": 2.0}));
        let (two, _) = wheel(&mut app);
        assert!((two / one - 2.0).abs() < 1e-6, "{one} {two}");

        // A middle double-click: Off leaves the view; Fit frames it again, keeping its turn.
        set(&mut app, &ctx, json!({"nav_button_map": {}, "middle_double_click": "off"}));
        call_in(&mut app, &ctx, "ui.scroll", json!({"x": c.x, "y": c.y, "delta": -40}));
        settle(&mut app, &ctx);
        let far = app.cam;
        call_in(&mut app, &ctx, "ui.click", json!({"x": c.x, "y": c.y, "button": "middle", "double": true}));
        settle(&mut app, &ctx);
        assert_eq!(app.cam, far);
        // Past egui's double-click time, so the next two clicks aren't a third and fourth.
        for _ in 0..30 {
            frame(&mut app, &ctx);
        }
        set(&mut app, &ctx, json!({"middle_double_click": "fit"}));
        call_in(&mut app, &ctx, "ui.click", json!({"x": c.x, "y": c.y, "button": "middle", "double": true}));
        settle(&mut app, &ctx);
        assert!(app.cam.distance < far.distance * 0.5 && app.cam.yaw == far.yaw, "{far:?} -> {:?}", app.cam);
    }

    /// Two-finger trackpad scrolling zooms, as it always has, until Two-finger scroll pans is on;
    /// then it pans (each way reversible), and in Fusion Shift + two fingers orbits.
    #[test]
    fn trackpad_scrolling_pans_when_asked() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.open_sample("cantilever");
        app.wait_loaded();
        for _ in 0..4 {
            frame(&mut app, &ctx);
        }
        let c = app.layout["viewport"].center();
        let swipe = |app: &mut ModelApp, delta: egui::Vec2, modifiers: egui::Modifiers| {
            app.synthetic.push(egui::Event::PointerMoved(c));
            app.synthetic.push(egui::Event::MouseWheel {
                unit: egui::MouseWheelUnit::Point,
                delta,
                modifiers,
                phase: egui::TouchPhase::Move,
                source: egui::MouseWheelSource::Trackpad,
            });
            settle(app, &ctx);
        };
        let before = app.cam;
        swipe(&mut app, egui::vec2(0.0, 40.0), egui::Modifiers::NONE);
        assert!(app.cam.distance < before.distance, "zooms by default");
        set(&mut app, &ctx, json!({"trackpad_pan": true}));
        let before = app.cam;
        swipe(&mut app, egui::vec2(30.0, 0.0), egui::Modifiers::NONE);
        assert_eq!(app.cam.distance, before.distance);
        let right = app.cam.basis().0;
        let moved = app.cam.target - before.target;
        assert!(moved.dot(right) < 0.0, "the model follows the fingers to the right: {moved:?}");
        set(&mut app, &ctx, json!({"pan_reverse_x": true}));
        let before = app.cam;
        swipe(&mut app, egui::vec2(30.0, 0.0), egui::Modifiers::NONE);
        assert!((app.cam.target - before.target).dot(right) > 0.0, "reversed");
        set(&mut app, &ctx, json!({"nav_preset": "fusion"}));
        let before = app.cam;
        swipe(&mut app, egui::vec2(30.0, 0.0), egui::Modifiers::SHIFT);
        assert!((app.cam.yaw - before.yaw).abs() > 0.1, "Shift + two fingers orbits in Fusion");
    }

    /// One frame with these input events, as the platform would send them together.
    fn frame_with(app: &mut ModelApp, ctx: &egui::Context, events: Vec<egui::Event>) {
        let mut raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1400.0, 900.0))),
            events,
            ..Default::default()
        };
        app.raw_input_hook(ctx, &mut raw);
        let mut out = ctx.run_ui(raw, |ui| {
            app.logic(ui.ctx());
            app.ui(ui);
        });
        out.textures_delta.clear();
    }

    /// The cantilever sample, drawn, and the viewport's rect.
    fn drawn_sample(ctx: &egui::Context) -> (ModelApp, egui::Rect) {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        for _ in 0..4 {
            frame(&mut app, ctx);
        }
        let view = app.layout["viewport"];
        (app, view)
    }

    fn trackpad(delta: egui::Vec2, modifiers: egui::Modifiers) -> egui::Event {
        egui::Event::MouseWheel {
            unit: egui::MouseWheelUnit::Point,
            delta,
            modifiers,
            phase: egui::TouchPhase::Move,
            source: egui::MouseWheelSource::Trackpad,
        }
    }

    /// With box selection on, a plain left drag draws the box and selects what is in it; the
    /// camera stays where it was.
    #[test]
    fn a_box_drag_selects_and_leaves_the_camera() {
        let ctx = egui::Context::default();
        let (mut app, view) = drawn_sample(&ctx);
        let r = call_in(&mut app, &ctx, "ui.select", json!({"filter": "nodes", "box_mode": true, "clear": true}));
        assert_eq!(r["ok"], true, "{r}");
        let cam = app.cam;
        let (a, b) = (view.center() - egui::vec2(300.0, 200.0), view.center() + egui::vec2(300.0, 200.0));
        let r = call_in(&mut app, &ctx, "ui.drag", json!({"x0": a.x, "y0": a.y, "x1": b.x, "y1": b.y, "steps": 10}));
        assert_eq!(r["ok"], true);
        settle(&mut app, &ctx);
        assert_eq!(app.cam, cam, "no camera drag");
        assert!(!app.pick.selection.is_empty(), "the box selected the nodes in it");
    }

    /// With the Lasso tool a left drag draws an outline, of every move and not only each frame's
    /// last, and its release selects what `ui.select` does with the same `lasso`.
    #[test]
    fn a_lasso_drag_selects_what_its_outline_holds() {
        let ctx = egui::Context::default();
        let (mut app, view) = drawn_sample(&ctx);
        let r = call_in(&mut app, &ctx, "ui.select", json!({"filter": "nodes", "lasso_mode": true, "clear": true}));
        assert_eq!((&r["result"]["lasso_mode"], &r["result"]["box_mode"]), (&json!(true), &json!(false)), "{r}");
        let cam = app.cam;
        let c = view.center();
        // A triangle, its corners moved through within a frame.
        let corners = [c + egui::vec2(-300.0, -200.0), c + egui::vec2(300.0, -200.0), c + egui::vec2(-300.0, 200.0)];
        let press =
            |pos, pressed| egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed, modifiers: egui::Modifiers::NONE };
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(corners[0])]);
        frame_with(&mut app, &ctx, vec![press(corners[0], true)]);
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(corners[0] + egui::vec2(10.0, 0.0))]);
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(corners[1]), egui::Event::PointerMoved(corners[2])]);
        assert!(app.pick.outline.contains(&corners[1]), "{:?}", app.pick.outline);
        let start = app.pick.outline[0];
        frame_with(&mut app, &ctx, vec![press(corners[2], false)]);
        settle(&mut app, &ctx);
        assert_eq!(app.cam, cam, "no camera drag");
        assert!(app.pick.outline.is_empty() && app.pick.dragging.is_none());
        let drawn = app.pick.selection.items().clone();
        assert!(!drawn.is_empty(), "the outline selected the nodes in it");

        let point = |p: egui::Pos2| json!([p.x, p.y]);
        let told = json!({"lasso": [point(start), point(corners[1]), point(corners[2])]});
        let r = call_in(&mut app, &ctx, "ui.select", told);
        assert_eq!(r["ok"], true, "{r}");
        assert_eq!(app.pick.selection.items(), &drawn);
        // The box round the triangle holds more.
        let boxed = json!({"box": [c.x - 300.0, c.y - 200.0, c.x + 300.0, c.y + 200.0]});
        call_in(&mut app, &ctx, "ui.select", boxed);
        assert!(app.pick.selection.len() > drawn.len() && drawn.iter().all(|i| app.pick.selection.items().contains(i)));
        for bad in [
            json!({"lasso": [[0, 0], [1, 1]]}),
            json!({"lasso": [[0, 0], [1, 1], [2]]}),
            json!({"lasso": "round"}),
            json!({"lasso": vec![[0, 0]; crate::selection::area::MAX_OUTLINE + 1]}),
            json!({"lasso_mode": 1}),
            json!({"box_mode": true, "lasso_mode": true}),
        ] {
            assert_eq!(call_in(&mut app, &ctx, "ui.select", bad.clone())["ok"], false, "{bad}");
        }
        assert!(app.pick.tool.by == crate::selection::tools::By::Lasso, "a refused request changes nothing");
    }

    /// NX: a middle drag with the right button held pans, whichever went down first, and no orbit
    /// point is marked while it pans; a middle drag alone orbits about a marked point.
    #[test]
    fn a_middle_drag_keeps_its_chord_whatever_the_press_order() {
        let ctx = egui::Context::default();
        let (mut app, view) = drawn_sample(&ctx);
        set(&mut app, &ctx, json!({"nav_preset": "nx"}));
        let c = view.center() + egui::vec2(view.width() * 0.25, 0.0);
        let press = |button, pressed| egui::Event::PointerButton { pos: c, button, pressed, modifiers: egui::Modifiers::NONE };
        let before = app.cam;
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c)]);
        frame_with(&mut app, &ctx, vec![press(egui::PointerButton::Secondary, true)]);
        frame_with(&mut app, &ctx, vec![press(egui::PointerButton::Middle, true)]);
        for k in 1..=10 {
            frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c + egui::vec2(8.0 * k as f32, 0.0))]);
        }
        assert_eq!(app.viewport.marker, None, "a pan marks no orbit point");
        frame_with(&mut app, &ctx, vec![press(egui::PointerButton::Middle, false), press(egui::PointerButton::Secondary, false)]);
        assert_eq!((app.cam.yaw, app.cam.pitch), (before.yaw, before.pitch), "no orbit");
        assert!((app.cam.target - before.target).len() > 0.0, "it panned");
        // A middle drag alone orbits, its point marked.
        settle(&mut app, &ctx);
        frame_with(&mut app, &ctx, vec![press(egui::PointerButton::Middle, true)]);
        for k in 1..=10 {
            frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c + egui::vec2(8.0 * k as f32, 0.0))]);
        }
        assert!(app.viewport.marker.is_some(), "the orbit point is marked");
        frame_with(&mut app, &ctx, vec![press(egui::PointerButton::Middle, false)]);
        assert!((app.cam.yaw - before.yaw).abs() > 0.1, "it orbited");
    }

    /// CATIA: a middle drag pans, turns the view while a side button is held too, and zooms once
    /// that is let go, until the middle button comes up; the side buttons pick nothing and open no
    /// menu. A middle click centres the point under it, which orbits turn about until a fit.
    #[test]
    fn catia_pans_turns_and_zooms_in_one_middle_drag() {
        use egui::PointerButton::{Middle, Primary, Secondary};
        let ctx = egui::Context::default();
        let (mut app, view) = drawn_sample(&ctx);
        set(&mut app, &ctx, json!({"nav_preset": "catia"}));
        let c = view.center();
        let press = |at, button, pressed| egui::Event::PointerButton { pos: at, button, pressed, modifiers: egui::Modifiers::NONE };
        for side in [Primary, Secondary] {
            app.fit_view();
            settle(&mut app, &ctx);
            let mut at = c;
            let mut moved = |app: &mut ModelApp, by: egui::Vec2| {
                for _ in 0..5 {
                    at += by / 5.0;
                    frame_with(app, &ctx, vec![egui::Event::PointerMoved(at)]);
                }
                at
            };
            let start = app.cam;
            frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c), press(c, Middle, true)]);
            let p = moved(&mut app, egui::vec2(40.0, 0.0));
            let panned = app.cam;
            assert_eq!((panned.yaw, panned.pitch, panned.distance), (start.yaw, start.pitch, start.distance), "{side:?}: a pan");
            assert!((panned.target - start.target).len() > 0.0, "{side:?}: it panned");
            frame_with(&mut app, &ctx, vec![press(p, side, true)]);
            let p = moved(&mut app, egui::vec2(40.0, 0.0));
            let turned = app.cam;
            assert!((turned.yaw - panned.yaw).abs() > 0.1 && app.viewport.marker.is_some(), "{side:?}: both buttons turn it about a marked point");
            assert!((turned.distance - panned.distance).abs() < 1e-9 * panned.distance, "{side:?}: and do not zoom");
            frame_with(&mut app, &ctx, vec![press(p, side, false)]);
            let p = moved(&mut app, egui::vec2(0.0, -40.0));
            let zoomed = app.cam;
            assert_eq!((zoomed.yaw, zoomed.pitch), (turned.yaw, turned.pitch), "{side:?}: no turn once it is let go");
            assert!(zoomed.distance < 0.95 * turned.distance, "{side:?}: a drag up zooms in: {} to {}", turned.distance, zoomed.distance);
            // A tap of the side button is no click, and the drag still zooms after it.
            frame_with(&mut app, &ctx, vec![press(p, side, true), press(p, side, false)]);
            let p = moved(&mut app, egui::vec2(0.0, 40.0));
            assert!(app.cam.distance > zoomed.distance, "{side:?}: it zooms out again");
            // Held again it turns again, and the middle button coming up first leaves no click.
            frame_with(&mut app, &ctx, vec![press(p, side, true)]);
            frame_with(&mut app, &ctx, vec![press(p, Middle, false)]);
            frame_with(&mut app, &ctx, vec![press(p, side, false)]);
            assert!(app.pick.selection.is_empty(), "{side:?}: nothing picked");
            assert!(app.viewport.menu_target.is_none() && app.viewport.drag.is_none(), "{side:?}: no menu, no drag left");
            settle(&mut app, &ctx);
            assert!(!app.viewport.chorded, "{side:?}: over once every button is up");
        }

        // A tap before the pointer moves: the drag that follows zooms.
        let (before, at) = (app.cam, c + egui::vec2(0.0, -40.0));
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c), press(c, Middle, true)]);
        frame_with(&mut app, &ctx, vec![press(c, Primary, true)]);
        frame_with(&mut app, &ctx, vec![press(c, Primary, false)]);
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(at)]);
        assert!(app.cam.distance < 0.95 * before.distance && app.cam.yaw == before.yaw, "{:?} from {before:?}", app.cam);
        frame_with(&mut app, &ctx, vec![press(at, Middle, false)]);
        settle(&mut app, &ctx);
        assert!(app.pick.selection.is_empty() && app.viewport.centred.is_none(), "neither a pick nor a centring click");

        // The point under a middle click comes to the middle of the view.
        app.fit_view();
        settle(&mut app, &ctx);
        let before = app.cam;
        let spot = c + egui::vec2(view.width() * 0.05, 0.0);
        let point = app.surface_point(spot).unwrap_or_else(|| app.drawn_centre());
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(spot)]);
        frame_with(&mut app, &ctx, vec![press(spot, Middle, true)]);
        frame_with(&mut app, &ctx, vec![press(spot, Middle, false)]);
        assert_eq!((app.cam.yaw, app.cam.pitch, app.cam.distance), (before.yaw, before.pitch, before.distance));
        assert!((app.cam.target - point).len() < 1e-6 * before.distance, "{:?} is not {point:?}", app.cam.target);
        assert_eq!(app.viewport.centred, Some(app.cam.target));
        app.fit_view();
        assert_eq!(app.viewport.centred, None, "a fit lets go of it");
    }

    /// CATIA, the presses and releases of one frame in their order: a side button pressed after the middle one came up is no
    /// chord, one tapped while it is held is. A press over the view is the view's wherever the pointer ends that frame,
    /// and a middle button mapped during the drag has no chord left.
    #[test]
    fn a_chord_is_two_buttons_held_together() {
        use egui::PointerButton::{Middle, Primary, Secondary};
        let ctx = egui::Context::default();
        let (mut app, view) = drawn_sample(&ctx);
        set(&mut app, &ctx, json!({"nav_preset": "catia"}));
        let c = view.center();
        let press = |button, pressed| egui::Event::PointerButton { pos: c, button, pressed, modifiers: egui::Modifiers::NONE };
        for side in [Primary, Secondary] {
            frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c), press(Middle, true)]);
            frame_with(&mut app, &ctx, vec![press(Middle, false), press(side, true)]);
            assert!(!app.viewport.chorded, "{side:?}: never held together");
            frame_with(&mut app, &ctx, vec![press(side, false)]);
            assert!(!app.viewport.chorded, "{side:?}: its own click");
            settle(&mut app, &ctx);
            frame_with(&mut app, &ctx, vec![press(Middle, true)]);
            frame_with(&mut app, &ctx, vec![press(side, true), press(side, false), press(Middle, false)]);
            assert!(app.viewport.chorded, "{side:?}: tapped while the middle button was held");
            settle(&mut app, &ctx);
            assert!(!app.viewport.chorded, "{side:?}");
        }

        frame_with(&mut app, &ctx, vec![press(Middle, true), egui::Event::PointerMoved(view.min - egui::vec2(5.0, 5.0))]);
        assert!(app.viewport.middle_here, "the press was over the view");
        frame_with(&mut app, &ctx, vec![press(Middle, false), egui::Event::PointerMoved(c)]);
        settle(&mut app, &ctx);

        frame_with(&mut app, &ctx, vec![press(Middle, true)]);
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c + egui::vec2(20.0, 0.0))]);
        frame_with(&mut app, &ctx, vec![press(Primary, true)]);
        frame_with(&mut app, &ctx, vec![press(Primary, false)]);
        set(&mut app, &ctx, json!({"nav_button_map": {"middle": "pan"}}));
        let before = app.cam;
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c + egui::vec2(20.0, 40.0))]);
        assert_eq!(app.cam.distance, before.distance, "a mapped middle button does not zoom");
    }

    /// Two trackpad scrolls in one frame, the second with Shift (Fusion, Two-finger scroll pans):
    /// the first pans and only the second orbits, its point marked.
    #[test]
    fn each_trackpad_scroll_does_what_its_own_keys_say() {
        let ctx = egui::Context::default();
        let (mut app, view) = drawn_sample(&ctx);
        set(&mut app, &ctx, json!({"nav_preset": "fusion", "trackpad_pan": true}));
        let c = view.center();
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(c)]);
        let yaw = app.cam.yaw;
        frame_with(
            &mut app,
            &ctx,
            vec![trackpad(egui::vec2(30.0, 0.0), egui::Modifiers::NONE), trackpad(egui::vec2(30.0, 0.0), egui::Modifiers::SHIFT)],
        );
        let turned = (app.cam.yaw - yaw).abs();
        assert!((turned - 30.0 * 0.008).abs() < 1e-9, "only the Shift scroll orbits: {turned}");
        assert!(app.viewport.marker.is_some(), "a trackpad orbit marks its point");
    }

    /// A zooming scroll then a panning one in the same frame: the pan moves by the distance the
    /// zoom left, not the one before it (Zoom to cursor off, so only the pan moves the target).
    #[test]
    fn trackpad_scrolls_in_one_frame_apply_in_order() {
        let ctx = egui::Context::default();
        let (mut app, view) = drawn_sample(&ctx);
        set(&mut app, &ctx, json!({"trackpad_pan": true, "trackpad_zoom_modifier": "alt", "zoom_to_cursor": false}));
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(view.center())]);
        let before = app.cam;
        // Zooms out, so the model stays in view and nothing frames it again: 60 points at the
        // default speed zoom by exp(60 × 0.0015) ≈ 1.094.
        let events = vec![trackpad(egui::vec2(0.0, -60.0), egui::Modifiers::ALT), trackpad(egui::vec2(40.0, 0.0), egui::Modifiers::NONE)];
        frame_with(&mut app, &ctx, events);
        let after = app.cam;
        assert!(after.distance > before.distance * 1.05, "the Alt scroll zooms out: {before:?} -> {after:?}");
        let mut expected = before;
        expected.zoom_at(after.distance / before.distance, None);
        expected.pan(40.0, 0.0, f64::from(view.height()));
        assert!((after.target - expected.target).len() < 1e-9 * after.distance, "{after:?} vs {expected:?}");
    }

    /// Fusion, Two-finger scroll pans: a Shift-scroll orbit keeps its point through a frame with
    /// no scroll and Shift still held, and lets it go once Shift is.
    #[test]
    fn a_scroll_orbit_keeps_its_point_through_a_pause() {
        let ctx = egui::Context::default();
        let (mut app, view) = drawn_sample(&ctx);
        set(&mut app, &ctx, json!({"nav_preset": "fusion", "trackpad_pan": true, "orbit_around": "cursor"}));
        let shift = egui::Modifiers::SHIFT;
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(view.center())]);
        frame_with(&mut app, &ctx, vec![egui::Event::ModifiersChanged(shift), trackpad(egui::vec2(30.0, 0.0), shift)]);
        let pivot = app.viewport.gesture_pivot;
        assert!(pivot.is_some(), "the orbit chose its point");
        frame_with(&mut app, &ctx, vec![egui::Event::ModifiersChanged(shift)]);
        assert_eq!(app.viewport.gesture_pivot, pivot, "kept through the pause");
        frame_with(&mut app, &ctx, vec![egui::Event::ModifiersChanged(shift), trackpad(egui::vec2(30.0, 0.0), shift)]);
        assert_eq!(app.viewport.gesture_pivot, pivot, "the scroll goes on about the same point");
        frame_with(&mut app, &ctx, vec![egui::Event::ModifiersChanged(egui::Modifiers::NONE)]);
        assert_eq!(app.viewport.gesture_pivot, None, "Shift let go ends the orbit");
    }

    /// The Touchpad preset with Orbit around the cursor: Alt + motion over the model orbits about
    /// the point under the pointer, which keeps its place on screen, through a pause with Alt
    /// still held.
    #[test]
    fn a_touchpad_orbit_turns_about_the_point_under_the_pointer() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        let c = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]];
        app.run("mesh.block", json!({"body": "Bar", "kind": "hex8", "corners": c, "divisions": [2, 2, 2]})).unwrap();
        for _ in 0..4 {
            frame(&mut app, &ctx);
        }
        app.set_view(fieldcraft_render::StandardView::Right);
        app.fit_view();
        frame(&mut app, &ctx);
        set(&mut app, &ctx, json!({"nav_preset": "touchpad", "orbit_around": "cursor"}));
        // The right view looks along −X: a point on the face x = 10, away from the block's centre.
        let point = crate::results::tests::mm([10.0, 8.0, 5.0]);
        let at = crate::viewport::to_screen(&app, point).unwrap();
        assert!(app.surface_point(at).is_some_and(|q| q.dist(point) < 1e-9), "the pointer is over the point");
        let start = at - egui::vec2(6.0, 0.0);
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(start)]);
        let yaw = app.cam.yaw;
        frame_with(&mut app, &ctx, vec![egui::Event::ModifiersChanged(egui::Modifiers::ALT), egui::Event::PointerMoved(at)]);
        assert!((app.cam.yaw - yaw).abs() > 0.0, "it orbited");
        let now = crate::viewport::to_screen(&app, point).unwrap();
        assert!((now - at).length() < 0.5, "{at:?} -> {now:?}");
        // A frame with Alt held and no motion, then more motion: the same point stays put.
        frame_with(&mut app, &ctx, vec![egui::Event::ModifiersChanged(egui::Modifiers::ALT)]);
        frame_with(&mut app, &ctx, vec![egui::Event::ModifiersChanged(egui::Modifiers::ALT), egui::Event::PointerMoved(at + egui::vec2(6.0, 0.0))]);
        let now = crate::viewport::to_screen(&app, point).unwrap();
        assert!((now - at).length() < 0.5, "after the pause: {at:?} -> {now:?}");
    }

    /// With the Relax Nodes sphere placed, Alt + a two-finger scroll sizes it even with
    /// Two-finger scroll pans on, and even when Alt is let go before the frame runs: the view
    /// stays where it was.
    #[test]
    fn alt_scroll_sizes_the_relax_sphere_before_it_pans() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        let c = [[0., 0., 0.], [4., 0., 0.], [4., 4., 0.], [0., 4., 0.], [0., 0., 4.], [4., 0., 4.], [4., 4., 4.], [0., 4., 4.]];
        app.run("mesh.block", json!({"body": "A", "kind": "hex8", "corners": c, "divisions": [4, 4, 4]})).unwrap();
        for _ in 0..4 {
            frame(&mut app, &ctx);
        }
        app.start("mesh.node.relax").unwrap();
        assert!(app.relax_place(crate::results::tests::mm([2.0, 2.0, 2.0])));
        assert!(app.relax_scale_radius(1.0));
        set(&mut app, &ctx, json!({"trackpad_pan": true}));
        let radius = |app: &ModelApp| serde_json::from_str::<Value>(&app.dialog.as_ref().unwrap().text).unwrap()["radius"].as_f64().unwrap();
        let (before, cam) = (radius(&app), app.cam);
        let at = app.layout["viewport"].center();
        frame_with(&mut app, &ctx, vec![egui::Event::PointerMoved(at)]);
        frame_with(
            &mut app,
            &ctx,
            vec![
                egui::Event::ModifiersChanged(egui::Modifiers::ALT),
                trackpad(egui::vec2(0.0, 40.0), egui::Modifiers::ALT),
                egui::Event::ModifiersChanged(egui::Modifiers::NONE),
            ],
        );
        assert!(radius(&app) > before, "{before} -> {}", radius(&app));
        assert_eq!(app.cam, cam, "the view stays");
    }

    /// A button's own drag with keys the page's list doesn't hold, set through the control
    /// channel, is kept when the Navigation page is drawn.
    #[test]
    fn the_navigation_page_keeps_a_mapping_it_cannot_list() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        set(&mut app, &ctx, json!({"nav_button_map": {"left": "ctrl+alt+zoom"}}));
        call_in(&mut app, &ctx, "ui.settings", json!({"page": "navigation"}));
        for _ in 0..4 {
            frame(&mut app, &ctx);
        }
        assert_eq!(app.ui.navigation.nav_button_map.get("left").map(String::as_str), Some("ctrl+alt+zoom"));
    }

    /// Settings › Navigation: `ui.settings` opens it, changes its settings by SolidCraft's names,
    /// draws it, and Cancel puts back what the window found.
    #[test]
    fn the_navigation_page_changes_and_cancels() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        let r = call_in(&mut app, &ctx, "ui.settings", json!({"page": "navigation"}));
        assert_eq!(r["result"]["page"], "navigation", "{r}");
        for _ in 0..3 {
            frame(&mut app, &ctx);
        }
        let r = call_in(
            &mut app,
            &ctx,
            "ui.settings",
            json!({"set": {"nav_preset": "nx", "navigation": {"free_orbit": true, "orbit_around": "origin", "roll_key": "ctrl"}}}),
        );
        assert_eq!(r["ok"], true, "{r}");
        assert_eq!(r["result"]["values"]["navigation"]["nav_preset"], "nx");
        assert!(app.ui.navigation.free_orbit && !app.ui.navigation.right_drag_orbits);
        for _ in 0..3 {
            frame(&mut app, &ctx);
        }
        let bad = call_in(&mut app, &ctx, "ui.settings", json!({"set": {"navigation": {"wheel_zoom_speed": -1}}}));
        assert_eq!(bad["ok"], false);
        assert!(app.ui.navigation.free_orbit, "a refused change changes nothing");
        call_in(&mut app, &ctx, "ui.settings", json!({"press": "cancel"}));
        assert_eq!(app.ui.nav_preset, crate::navigation::DEFAULT_PRESET);
        assert_eq!(app.ui.navigation, crate::navigation::NavSettings::default());
    }

    /// `ui.inspect` reports the frame the picture shows while Animate plays, not the frame last picked by hand.
    #[test]
    fn inspect_reports_the_animated_frame_drawn() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::impact_mesh()).unwrap();
        app.run("solve.explicit", json!({})).unwrap();
        app.run("results.frame", json!({"frame": 3})).unwrap();
        app.run("results.animate", json!({})).unwrap();
        app.now = crate::results::PERIOD * 0.5;
        let drawn = app.plot().and_then(|p| p.pick.frame).unwrap();
        let r = call(&mut app, "ui.inspect", json!({}));
        assert_eq!(r["result"]["results"]["view"]["frame"], json!(drawn), "{r}");
    }
}
