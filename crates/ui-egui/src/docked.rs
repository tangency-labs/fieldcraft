//! FieldCraft inside another Craft app (craft-dock, RFC 0005): what the host decides for it.
//!
//! - Tool sets: FieldCraft's workspaces (Mesh, Model, Results) are its tool sets; the host's choice
//!   shows that workspace, whose ribbon the host shows in its own ([`crate::toolbar`]).
//! - Design: the host's open design is the geometry. The host names its file; FieldCraft opens it
//!   as Open Design does (`geometry.open`), keeping the mesh and setup when it is the same design
//!   changed, and shows alone the bodies the host's user works on (an assembly's part).
//! - 3D layer: over the host's own view, FieldCraft draws its results (once it has some) from the
//!   host's camera on a transparent background: the results on the design.
//! - Commands: the host runs FieldCraft's control-channel methods (`engine.execute`, `job.status`,
//!   `ui.inspect`, …) through the docking channel, served exactly as the control channel serves
//!   them, so one control layer drives both apps.
//! - What the host owns leaves FieldCraft's ribbon ([`host_owns`]): Save and Save As (the host's
//!   File › Save saves the model), and, while the host gives the design, every way of bringing
//!   geometry or another model in.
//! - Look: the host's look as it resolved it, every table its theme sets, is FieldCraft's while
//!   docked ([`look_tokens`]).
//! - Keys: the host's keys for the actions both apps have replace FieldCraft's own while docked
//!   ([`host_keys`], [`crate::keys`]); an action whose command the host owns is the host's.
//! - Save: the host's File › Save saves the model too. The host asks (`craft_dock::document`);
//!   the model is saved to its file, or, when it has none yet, File › Save As chooses one; the host
//!   hears how it went.

use craft_dock::document::{answer_save, take_save_request, write_failed};
use craft_dock::protocol::{GridPlane, Part, Role, SaveOutcome, ToolSet, ViewState, VisualStyle};
use fieldcraft_engine::catalogue::Workspace;
use serde_json::json;

use crate::ModelApp;

/// FieldCraft's tool sets: its workspaces, by their names in lower case.
pub fn tool_sets() -> Vec<ToolSet> {
    Workspace::ALL
        .into_iter()
        .map(|w| ToolSet { id: w.label().to_lowercase(), name: w.label().to_owned(), description: w.about().to_owned() })
        .collect()
}

/// The parts of FieldCraft's interface a host can show in its own window.
pub fn parts() -> Vec<Part> {
    vec![
        Part { role: Role::Ribbon, name: "The tools of the workspace shown: its tabs and buttons".to_owned() },
        Part { role: Role::Layer3d, name: "The results, drawn over the host's view of the design".to_owned() },
    ]
}

/// The ribbon entries that bring geometry or another model in: the host's design is the geometry.
const IMPORT: &[&str] = &["geometry.open", "geometry.import.mesh", "file.open", "file.new", "file.sample", "deck.read"];

/// The ribbon entries that save: the host's File › Save saves the model.
const SAVE: &[&str] = &["file.save", "file.save_as"];

/// Whether ribbon entry `id` is the host's to offer, not FieldCraft's, inside a host; `design`: the
/// host gives the design.
pub(crate) fn host_owns(id: &str, design: bool) -> bool {
    SAVE.contains(&id) || (design && IMPORT.contains(&id))
}

/// The grid's minor colour blended towards its major one by `major` (0..1), unmultiplied RGBA, as
/// SolidCraft blends a line two grid levels share.
fn blend(minor: egui::Color32, major: egui::Color32, share: f32) -> [u8; 4] {
    let t = if share.is_finite() { f64::from(share.clamp(0.0, 1.0)) } else { 0.0 };
    let (minor, major) = (minor.to_srgba_unmultiplied(), major.to_srgba_unmultiplied());
    std::array::from_fn(|i| (f64::from(minor[i]) + (f64::from(major[i]) - f64::from(minor[i])) * t).round().clamp(0.0, 255.0) as u8)
}

/// The host's visual style as FieldCraft draws it: hidden edges, which FieldCraft does not draw,
/// as shaded with edges.
fn style_of(style: VisualStyle) -> crate::Style {
    match style {
        VisualStyle::Shaded => crate::Style::Shaded,
        VisualStyle::Wireframe => crate::Style::Wireframe,
        VisualStyle::ShadedWithEdges | VisualStyle::ShadedWithHiddenEdges => crate::Style::ShadedEdges,
    }
}

/// FieldCraft's style in the host's terms.
fn visual_style_of(style: crate::Style) -> VisualStyle {
    match style {
        crate::Style::ShadedEdges => VisualStyle::ShadedWithEdges,
        crate::Style::Shaded => VisualStyle::Shaded,
        crate::Style::Wireframe => VisualStyle::Wireframe,
    }
}

fn grid_plane_of(plane: GridPlane) -> solidcraft_viewport::grid::GridPlane {
    match plane {
        GridPlane::Ground => solidcraft_viewport::grid::GridPlane::Ground,
        GridPlane::Xz => solidcraft_viewport::grid::GridPlane::Xz,
        GridPlane::Yz => solidcraft_viewport::grid::GridPlane::Yz,
    }
}

/// A host's run of one of FieldCraft's long commands: the job it started, waiting for its end.
pub(crate) struct HostRun {
    /// The host's request.
    req: u64,
    /// The job's number ([`ModelApp::start_job`]).
    job: u64,
    replies: crate::inbox::Inbox<serde_json::Value>,
}

/// FieldCraft's catalogue for a host, but for whether each command can run now: its engine
/// commands, a solve or a mesher long (a job), each made once.
fn catalogue() -> &'static [(&'static fieldcraft_engine::CommandSpec, craft_dock::commands::CommandSpec)] {
    static CATALOGUE: std::sync::OnceLock<Vec<(&'static fieldcraft_engine::CommandSpec, craft_dock::commands::CommandSpec)>> =
        std::sync::OnceLock::new();
    CATALOGUE.get_or_init(|| {
        fieldcraft_engine::commands()
            .iter()
            .map(|spec| {
                let offered = craft_dock::commands::CommandSpec {
                    name: spec.id.to_owned(),
                    title: spec.label.to_owned(),
                    description: spec.params.to_owned(),
                    params: spec.form.map_or_else(|| json!({"type": "object"}), fieldcraft_engine::schema::json_schema),
                    result: json!({}),
                    effect: match spec.effect {
                        fieldcraft_engine::Effect::Reads => craft_dock::commands::Effect::Read,
                        fieldcraft_engine::Effect::Works => craft_dock::commands::Effect::Work,
                        fieldcraft_engine::Effect::WritesFile => craft_dock::commands::Effect::Export,
                    },
                    long: crate::files::is_long(spec.id),
                    enabled: craft_dock::commands::Enabled::YES,
                };
                (spec, offered)
            })
            .collect()
    })
}

/// FieldCraft's model is in metres; the host's camera takes millimetres.
const MILLIMETRES_PER_METRE: f32 = 1000.0;

/// The frame FieldCraft draws its scene with to lay it over the host's view: the host's camera,
/// taking metres, over a `w` × `h` pixel layer.
fn host_frame(camera: &craft_dock::protocol::Camera, w: f32, h: f32) -> crate::gpu::Frame {
    let mul = |a: &[[f32; 4]; 4], b: &[[f32; 4]; 4]| {
        let mut out = [[0.0f32; 4]; 4];
        for (c, column) in out.iter_mut().enumerate() {
            for (r, cell) in column.iter_mut().enumerate() {
                *cell = (0..4).map(|k| a[k][r] * b[c][k]).sum();
            }
        }
        out
    };
    let s = MILLIMETRES_PER_METRE;
    let metres = [[s, 0.0, 0.0, 0.0], [0.0, s, 0.0, 0.0], [0.0, 0.0, s, 0.0], [0.0, 0.0, 0.0, 1.0]];
    let v = &camera.view;
    let view_proj = mul(&camera.projection, &mul(v, &metres));
    // The view is a rotation and a translation: its third row points back toward the eye, and the
    // eye is where the translation came from.
    let back = [v[0][2], v[1][2], v[2][2]];
    let t = [v[3][0], v[3][1], v[3][2]];
    let eye: [f32; 3] = std::array::from_fn(|j| -(0..3).map(|i| v[j][i] * t[i]).sum::<f32>() / s);
    let perspective = camera.projection[2][3] != 0.0;
    crate::gpu::Frame { view_proj, back, eye: [eye[0], eye[1], eye[2], if perspective { 1.0 } else { 0.0 }], size_px: [w, h] }
}

/// The workspace grid the host shows (feature `view`): whether it shows, whether it turns upright
/// when the ground is seen edge-on, the plane it was last drawn on, and the box the host's picture
/// keeps in view (in the host's unit), whose far plane the grid fades out by.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct HostGrid {
    pub(crate) shown: bool,
    pub(crate) follows_view: bool,
    pub(crate) plane: solidcraft_viewport::grid::GridPlane,
    pub(crate) bounds: Option<[[f64; 3]; 2]>,
}

/// The host's look (feature `look`) as FieldCraft takes it: every table the host's theme sets
/// (colours, radii, border roles, icon colours), read by the kit's own reader over its dark or
/// light, a name FieldCraft's kit does not have ignored, a value that does not read refused with
/// its name.
pub(crate) fn look_tokens(look: &craft_dock::protocol::Look) -> Result<crate::theme::HostLook, String> {
    use solidcraft_ui_kit::theme_files::{LookTables, look_of_tables};
    let tables =
        LookTables { colors: look.colors.clone(), radii: look.radii.clone(), borders: look.borders.clone(), icon_palette: look.icon_palette.clone() };
    let (tokens, icons) = look_of_tables(look.dark, &tables)?;
    Ok(crate::theme::HostLook { custom: solidcraft_theme::Custom { dark: look.dark, tokens }, icons })
}

/// The host's keys (feature `keys`) as FieldCraft's: each action FieldCraft has runs from the
/// host's keys instead of its own. The answer lists the actions taken and, with why, the rest: one
/// FieldCraft has no command for, one none of whose keys it can read, one whose command the host
/// owns now (`owned`; whether the host owns it is checked again at each press, [`ModelApp::pressed`]).
pub(crate) fn host_keys(
    bindings: &craft_dock::protocol::Bindings,
    owned: impl Fn(crate::keys::Action) -> bool,
) -> (Vec<(crate::keys::Action, Vec<egui::KeyboardShortcut>)>, craft_dock::protocol::KeysTaken) {
    let mut keys = Vec::new();
    let mut taken = craft_dock::protocol::KeysTaken::default();
    for (id, chords) in bindings {
        let Some(action) = crate::keys::Action::of_id(id) else {
            taken.refused.insert(id.clone(), "FieldCraft has no command for it".to_owned());
            continue;
        };
        let read: Vec<egui::KeyboardShortcut> = chords.iter().filter_map(craft_dock::input::shortcut_of).collect();
        if read.is_empty() && !chords.is_empty() {
            taken.refused.insert(id.clone(), format!("none of its keys reads: {chords:?}"));
            continue;
        }
        keys.push((action, read));
        if owned(action) {
            taken.refused.insert(id.clone(), "the host's own command runs it".to_owned());
        } else {
            taken.applied.push(id.clone());
        }
    }
    (keys, taken)
}

impl ModelApp {
    /// Draw the 3D layer the host lays over its view, while it shows it: the results, once there
    /// are some, from the host's camera; nothing before, so the host's design stays as it is.
    pub(crate) fn host_layer(&mut self, ctx: &egui::Context) {
        let camera = craft_dock::surfaces::camera(ctx);
        let results = self.session.results_view.is_some();
        craft_dock::surfaces::show(ctx, Role::Layer3d, |ui| {
            let (Some(camera), true) = (camera, results) else { return };
            let rect = ui.max_rect();
            let ppp = ui.ctx().pixels_per_point();
            let frame = host_frame(&camera, rect.width() * ppp, rect.height() * ppp);
            let painter = ui.painter().clone();
            crate::viewport::paint_gpu_from(self, ui, &painter, rect, Some(frame));
            // The legend, where the host's own controls leave the view uncovered.
            let clear = camera.clear.map_or(rect, |[x, y, w, h]| egui::Rect::from_min_size(rect.min + egui::vec2(x, y), egui::vec2(w, h)));
            let t = crate::theme::Tokens::get(self.ui.dark);
            crate::results_panel::legend_only(self, ui, rect, clear, &t);
        });
    }

    /// Open the host's design as the geometry and answer, for each design message.
    pub(crate) fn take_host_design(&mut self, ctx: &egui::Context) {
        use craft_dock::design::{DesignRequest, answer, take_requests};
        for request in take_requests(ctx) {
            let (req, path, bodies, same) = match request {
                DesignRequest::Opened { req, path, name: _, bodies } => {
                    let same = self.host_design.as_deref() == Some(path.as_str());
                    (req, path, bodies, same)
                }
                DesignRequest::Changed { req, path, bodies } => (req, path, bodies, true),
                DesignRequest::Closed => {
                    self.set_status("The design FieldCraft simulates was closed in the host: the geometry is no longer live", false);
                    self.host_design = None;
                    continue;
                }
            };
            // The same design changed, or a first design: keep the model; another design: a new one.
            let model = if same || self.session.design.is_none() { "keep" } else { "new" };
            let result = self.run("geometry.open", json!({"path": path, "model": model})).map(|_| ());
            if result.is_ok() {
                self.host_design = Some(path);
                if !bodies.is_empty() {
                    let items: Vec<serde_json::Value> = bodies.iter().map(|name| json!({"kind": "body", "name": name})).collect();
                    if let Err(e) = self.run("view.isolate", json!({"items": items})) {
                        log::warn!("could not show the host's bodies alone: {e}");
                    }
                }
            }
            answer(ctx, req, result.map_err(craft_dock::design::unreadable));
        }
    }

    /// FieldCraft's catalogue for the host (feature `commands`): every engine command, each enabled
    /// as the session now allows. The runner tells the host only when it changes.
    pub(crate) fn publish_catalogue(&self, ctx: &egui::Context) {
        let catalogue = catalogue()
            .iter()
            .map(|(spec, offered)| craft_dock::commands::CommandSpec { enabled: self.enabled_now(spec), ..offered.clone() })
            .collect();
        craft_dock::commands::publish(ctx, catalogue);
    }

    /// Whether `spec` can run in the session as it is now.
    fn enabled_now(&self, spec: &fieldcraft_engine::CommandSpec) -> craft_dock::commands::Enabled {
        match self.session.availability(spec) {
            Ok(()) => craft_dock::commands::Enabled::YES,
            Err(unavailable) => craft_dock::commands::Enabled::no(unavailable.lines()),
        }
    }

    /// Run the host's runs of FieldCraft's commands, as its own buttons and scripts run them, each
    /// admitted as the session is when it runs (an earlier run may have enabled it) and kept to
    /// its caller's roots. A short one answers at once; a long one starts its job, says how far the
    /// job is each pass, stops it when the host cancels, and answers when it ends.
    pub(crate) fn run_host_commands(&mut self, ctx: &egui::Context) {
        use craft_dock::commands;
        use craft_dock::envelope::Failure;
        for run in commands::take_runs(ctx) {
            // The runner gave only commands of the catalogue, which lists every engine command.
            let Some(spec) = fieldcraft_engine::find_command(&run.command) else {
                commands::answer(ctx, run.req, Err(commands::unknown(&run.command)));
                continue;
            };
            if !commands::admit_run(ctx, &run, &self.enabled_now(spec)) {
                continue;
            }
            let roots = match run.roots.as_deref().map(|folders| {
                let folders: Vec<std::path::PathBuf> = folders.iter().map(std::path::PathBuf::from).collect();
                fieldcraft_io::roots::Roots::within(&folders)
            }) {
                None => None,
                Some(Ok(roots)) => Some(roots),
                Some(Err(e)) => {
                    commands::answer(ctx, run.req, Err(Failure::bad_params("commands.run", e)));
                    continue;
                }
            };
            // Its files kept to its caller's roots; the window keeps its own access (a job's too).
            let own = roots.map(|roots| std::mem::replace(&mut self.session.file_access, roots));
            self.run_host_command(ctx, run);
            if let Some(own) = own {
                self.session.file_access = own;
            }
        }
        for req in commands::take_cancels(ctx) {
            let Some(run) = self.host_runs.iter().find(|run| run.req == req) else { continue };
            // Stopped, its job answers its waiters as cancelled.
            if self.loading.as_ref().is_some_and(|loading| loading.job == Some(run.job)) {
                self.cancel_loading();
            }
        }
        let mut waiting = Vec::new();
        for run in std::mem::take(&mut self.host_runs) {
            let Ok(reply) = run.replies.try_recv() else {
                match self.loading.as_ref().filter(|loading| loading.job == Some(run.job)) {
                    Some(loading) => {
                        let state = loading.progress.snapshot();
                        if let Some(fraction) = state.fraction() {
                            commands::progress(ctx, run.req, fraction, Some(1.0), Some(state.line()));
                        }
                        waiting.push(run);
                    }
                    // Its job is gone without a reply (another replaced it): it ended unanswered.
                    None => commands::answer(ctx, run.req, Err(commands::failed("its job ended without an answer"))),
                }
                continue;
            };
            let field = |key: &str| reply.get(key).and_then(serde_json::Value::as_bool) == Some(true);
            let result = if field("ok") {
                Ok(reply.get("result").cloned().unwrap_or(serde_json::Value::Null))
            } else if field("cancelled") {
                Err(Failure::cancelled())
            } else {
                Err(commands::failed(reply.get("error").and_then(serde_json::Value::as_str).unwrap_or("the job failed")))
            };
            commands::answer(ctx, run.req, result);
        }
        self.host_runs = waiting;
        if !self.host_runs.is_empty() {
            ctx.request_repaint();
        }
    }

    /// Run the host's run `run`, admitted already: a short one answers at once, a long one starts
    /// its job, which answers when it ends ([`Self::run_host_commands`]).
    fn run_host_command(&mut self, ctx: &egui::Context, run: craft_dock::commands::RunRequest) {
        use craft_dock::commands;
        // Recorded as the host's caller is: a person, a script, or an agent.
        let origin = match run.origin {
            Some(commands::Origin::Ui) => fieldcraft_engine::usage::Origin::Ui,
            Some(commands::Origin::Agent) => fieldcraft_engine::usage::Origin::Mcp,
            Some(commands::Origin::Script) | None => fieldcraft_engine::usage::Origin::Script,
        };
        if !crate::files::is_long(&run.command) {
            let result = self.with_origin(origin, |app| app.run(&run.command, run.params)).map_err(commands::failed);
            commands::answer(ctx, run.req, result);
            return;
        }
        match self.with_origin(origin, |app| app.start_job(&run.command, run.params)) {
            Ok(job) => {
                let (reply, replies) = crate::inbox::channel();
                if let Some(loading) = self.loading.as_mut().filter(|loading| loading.job == Some(job)) {
                    loading.waiters.push(reply);
                }
                self.host_runs.push(HostRun { req: run.req, job, replies });
            }
            Err(reason) => commands::answer(ctx, run.req, Err(commands::failed(reason))),
        }
    }

    /// Show the host's view (feature `view`): its camera, projection, visual style and grid, so
    /// FieldCraft's viewport shows the design as the host's did. Lengths come in the host's unit.
    pub(crate) fn take_host_view(&mut self, ctx: &egui::Context) {
        let Some(view) = craft_dock::view::take(ctx) else {
            self.report_host_view(ctx);
            return;
        };
        if !(view.unit.is_finite() && view.unit > 0.0) {
            return;
        }
        let [x, y, z] = view.target.map(|v| v * view.unit);
        self.cam.target = fieldcraft_render::Vec3::new(x, y, z);
        self.cam.yaw = view.yaw;
        self.cam.pitch = view.pitch;
        self.cam.roll = view.roll;
        self.cam.distance = view.distance * view.unit;
        self.ui.perspective = view.fov > 0.0;
        self.host_fov = (view.fov > 0.0).then_some(view.fov);
        self.cam.fov = view.fov;
        self.ui.style = style_of(view.style);
        self.host_grid = Some(HostGrid {
            shown: view.grid.shown,
            follows_view: view.grid.follows_view,
            plane: grid_plane_of(view.grid.plane),
            bounds: view.grid.bounds,
        });
        // What FieldCraft shows now is the host's view: only a change from it goes back.
        self.host_view = Some(self.view_like(&view));
    }

    /// The user changed the view in FieldCraft's viewport: tell the host, which takes it as its
    /// own (feature `view`).
    fn report_host_view(&mut self, ctx: &egui::Context) {
        let Some(last) = self.host_view else { return };
        let now = self.view_like(&last);
        if now != last {
            craft_dock::view::report(ctx, now);
            self.host_view = Some(now);
        }
    }

    /// FieldCraft's view in the host's terms: `like`'s unit and up axis, and its style where
    /// FieldCraft draws that style as its own (the host's hidden edges stay the host's).
    fn view_like(&self, like: &ViewState) -> ViewState {
        let k = like.unit;
        let style = if style_of(like.style) == self.ui.style { like.style } else { visual_style_of(self.ui.style) };
        let mut grid = like.grid;
        if let Some(HostGrid { shown, plane, .. }) = self.host_grid {
            grid.shown = shown;
            grid.plane = match plane {
                solidcraft_viewport::grid::GridPlane::Ground => GridPlane::Ground,
                solidcraft_viewport::grid::GridPlane::Xz => GridPlane::Xz,
                solidcraft_viewport::grid::GridPlane::Yz => GridPlane::Yz,
            };
        }
        ViewState {
            target: [self.cam.target.x / k, self.cam.target.y / k, self.cam.target.z / k],
            yaw: self.cam.yaw,
            pitch: self.cam.pitch,
            roll: self.cam.roll,
            distance: self.cam.distance / k,
            fov: self.cam.fov,
            up: like.up,
            style,
            grid,
            unit: k,
        }
    }

    /// The workspace grid the host shows, as FieldCraft draws it in its own viewport: the host's
    /// grid at this view (`solidcraft_viewport::grid`, the rules SolidCraft draws its own with),
    /// laid out in the host's unit and drawn in metres. A key that changes with the drawn lines,
    /// and each line's ends, colour, strength (0..1) and width in pixels; `None` when no grid shows.
    pub(crate) fn host_grid_lines(&mut self) -> Option<(u64, Vec<crate::viewport::GridLine>)> {
        let HostGrid { shown, follows_view, plane: last, bounds } = self.host_grid?;
        let k = self.host_view?.unit;
        if !shown || !(k.is_finite() && k > 0.0) {
            return None;
        }
        // FieldCraft's camera, as the host's camera in the host's unit.
        let mut cam = solidcraft_viewport::Camera::default();
        cam.target.x = self.cam.target.x / k;
        cam.target.y = self.cam.target.y / k;
        cam.target.z = self.cam.target.z / k;
        cam.yaw = self.cam.yaw;
        cam.pitch = self.cam.pitch;
        cam.roll = self.cam.roll;
        cam.distance = self.cam.distance / k;
        cam.fov = self.cam.fov;
        let plane = if follows_view {
            solidcraft_viewport::grid::grid_plane(cam.to_frame(cam.back()), last)
        } else {
            solidcraft_viewport::grid::GridPlane::Ground
        };
        self.host_grid = Some(HostGrid { plane, ..self.host_grid? });
        // The picture's far plane, where it cuts the grid: the host's, from the box its picture keeps
        // in view, at this camera; FieldCraft's own clipping when the host gave none.
        let far = match bounds {
            Some([min, max]) => {
                let corner = |p: [f64; 3]| {
                    let mut v = cam.target;
                    (v.x, v.y, v.z) = (p[0], p[1], p[2]);
                    v
                };
                cam.clip_bounds(&solidcraft_viewport::vec::Bounds { min: corner(min), max: corner(max) }).1
            }
            None => self.cam.clip(self.scene.1.radius).1 / k,
        };
        let layout = solidcraft_viewport::grid::GridLayout::ground(&cam, far, plane);
        let half_height = cam.half_height();
        let tokens = solidcraft_theme::Tokens::get();
        let key = {
            use std::hash::{Hash, Hasher};
            let mut h = std::hash::DefaultHasher::new();
            [layout.c.x, layout.c.y, layout.c.z, layout.fade.start, layout.fade.end, half_height, k].map(f64::to_bits).hash(&mut h);
            (plane as u8, tokens.grid.to_array(), tokens.grid_major.to_array()).hash(&mut h);
            h.finish()
        };
        let world = |p| {
            let w = cam.from_frame(p);
            fieldcraft_render::Vec3::new(w.x * k, w.y * k, w.z * k)
        };
        let mut lines = Vec::new();
        layout.for_each_piece(half_height, |piece| {
            let [r, g, b, a] = blend(tokens.grid, tokens.grid_major, piece.major);
            let colour = fieldcraft_render::Rgb(r, g, b);
            lines.push(crate::viewport::GridLine {
                a: world(piece.a),
                b: world(piece.b),
                colour,
                alpha: piece.alpha * f32::from(a) / 255.0,
                width: piece.width,
            });
        });
        Some((key, lines))
    }

    /// Take the host's look as FieldCraft's own (feature `look`), from the next appearance pass on,
    /// and answer it.
    pub(crate) fn take_host_look(&mut self, ctx: &egui::Context) {
        let Some((req, look)) = craft_dock::look::take(ctx) else { return };
        let result = look_tokens(&look).map(|host| self.host_look = Some(host));
        if let Err(reason) = &result {
            log::warn!("the host's look was not taken: {reason}");
        }
        craft_dock::look::answer(ctx, req, result.map_err(craft_dock::look::refused));
    }

    /// Take the host's keys for the actions both apps have in place of FieldCraft's own (feature
    /// `keys`), and answer which FieldCraft follows.
    pub(crate) fn take_host_keys(&mut self, ctx: &egui::Context) {
        let Some((req, bindings)) = craft_dock::keys::take(ctx) else { return };
        let (keys, taken) = host_keys(&bindings, |action| self.host_owns_action(action));
        self.keys.set_host(keys);
        craft_dock::keys::answer(ctx, req, taken);
    }

    /// Show the tool sets the host chose: one is a workspace on its own; several are shown together,
    /// their tabs in one row (`together`), starting on the first.
    pub(crate) fn take_host_tool_sets(&mut self, ctx: &egui::Context) {
        let Some(enabled) = craft_dock::tool_sets::take_requested(ctx) else { return };
        let shown: Vec<Workspace> = Workspace::ALL.into_iter().filter(|w| enabled.iter().any(|id| w.label().eq_ignore_ascii_case(id))).collect();
        // Several sets: the host shows them as one workspace, their tabs in one row.
        self.together = if shown.len() > 1 { shown.clone() } else { Vec::new() };
        if !shown.contains(&self.ui.workspace)
            && let Some(&first) = shown.first()
        {
            self.ui.select_workspace(first);
        }
    }

    /// Take the host's save requests and answer each, and tell the host whether the model has
    /// unsaved changes (it counts them as its own). Called every pass while docked.
    pub(crate) fn answer_host_saves(&mut self, ctx: &egui::Context) {
        craft_dock::document::set_modified(ctx, self.session.is_dirty());
        // A Save As started for the host: its chooser has closed, saved or cancelled.
        if let Some(req) = self.host_save
            && self.picker.is_none()
        {
            self.host_save = None;
            let outcome = match self.session.path.clone() {
                Some(path) if !self.session.is_dirty() => Ok(SaveOutcome::Saved { path }),
                _ => Ok(SaveOutcome::Cancelled),
            };
            answer_save(ctx, req, outcome);
        }
        while let Some(request) = take_save_request(ctx) {
            let outcome = if let Some(path) = self.session.path.clone() {
                match self.run("file.save", json!({})) {
                    Ok(_) => {
                        self.recent.add(&path);
                        Ok(SaveOutcome::Saved { path })
                    }
                    Err(reason) => Err(write_failed(reason)),
                }
            } else if self.host_save.is_some() || self.picker.is_some() {
                Err(write_failed("a file chooser is already open in FieldCraft"))
            } else if self.has_save_picker() {
                // The model has no file yet: Save As chooses one, and the answer waits for it.
                self.save_as();
                if self.picker.is_some() {
                    self.host_save = Some(request.req);
                    continue;
                }
                Err(write_failed("FieldCraft could not open a file chooser"))
            } else {
                Err(write_failed("the model has no file yet and no file chooser is available"))
            };
            answer_save(ctx, request.req, outcome);
        }
    }
}

#[cfg(test)]
mod look_tests {
    use super::*;

    /// The host's colours go in by name over the kit's own; an unknown name is ignored, and a
    /// colour that does not read refuses the look.
    #[test]
    fn the_hosts_colours_become_the_kits() {
        let look = |accent: &str| craft_dock::protocol::Look {
            dark: true,
            colors: [("accent".to_owned(), vec![accent.to_owned()]), ("not_a_token".to_owned(), vec!["#000000ff".to_owned()])].into_iter().collect(),
            ..Default::default()
        };
        let host = look_tokens(&look("#3d7eeaff")).expect("the look reads");
        assert!(host.custom.dark);
        assert_eq!(host.custom.tokens.accent, egui::Color32::from_rgb(0x3d, 0x7e, 0xea));
        assert_eq!(host.custom.tokens.panel, solidcraft_theme::Tokens::dark().panel, "a colour not sent is the kit's own");
        assert!(look_tokens(&look("blue")).is_err());
    }

    /// A custom theme that sets radii, border roles and icon colours, sent as SolidCraft builds its
    /// look (every table its theme sets, `theme_files::look_tables`), is the host's palette and
    /// icon colours in FieldCraft.
    #[test]
    fn a_custom_themes_radii_borders_and_icons_reach_fieldcraft() {
        use solidcraft_ui_kit::theme_files;
        let file = theme_files::from_value(&serde_json::json!({"format": theme_files::FORMAT, "name": "Workshop", "base": "dark",
            "colors": {"panel": "#2b2520", "accent": "#c0562f"},
            "radii": {"radius_md": 1, "control_radius": 0},
            "borders": {"control": {"width": 2, "color": "#6a5f50"}},
            "icon_palette": {"solid": ["#c0562f", "#a8461f", "#e08a63"]}}))
        .expect("the theme reads");
        let host = theme_files::resolve(&file);
        let icons = theme_files::resolve_icon_palette(&file, &Default::default());
        let theme_files::LookTables { colors, radii, borders, icon_palette } = theme_files::look_tables(&host, icons);
        let taken = look_tokens(&craft_dock::protocol::Look { dark: true, colors, radii, borders, icon_palette }).expect("the look reads");
        assert_eq!(taken.custom.tokens.panel, host.panel, "colours");
        assert_eq!((taken.custom.tokens.radius_md, taken.custom.tokens.control_radius), (host.radius_md, host.control_radius), "radii");
        assert_eq!(taken.custom.tokens.borders, host.borders, "border roles");
        assert_eq!(taken.custom.tokens, host, "the whole palette");
        assert_eq!(taken.icons, icons, "icon colours");
    }
}

#[cfg(test)]
mod keys_tests {
    use craft_dock::keys::actions;
    use craft_dock::protocol::Chord;

    use super::*;
    use crate::keys::Action;

    /// The host's keys replace FieldCraft's for the actions it has; an action it has no command
    /// for, whose command the host owns, or none of whose keys reads, is refused with why.
    #[test]
    fn the_hosts_keys_are_taken_for_fieldcrafts_actions() {
        let alt_u = Chord { key: "u".into(), alt: true, ..Chord::default() };
        let bindings = [
            (actions::UNDO.to_owned(), vec![alt_u]),
            (actions::SAVE.to_owned(), vec![Chord { key: "s".into(), command: true, ..Chord::default() }]),
            (actions::SELECT_ALL.to_owned(), vec![Chord { key: "a".into(), command: true, ..Chord::default() }]),
        ]
        .into();
        let (keys, taken) = host_keys(&bindings, |action| action == Action::Save);
        let alt = egui::Modifiers { alt: true, ..egui::Modifiers::NONE };
        let save = egui::KeyboardShortcut::new(egui::Modifiers::COMMAND, egui::Key::S);
        assert_eq!(keys, vec![(Action::Save, vec![save]), (Action::Undo, vec![egui::KeyboardShortcut::new(alt, egui::Key::U)])]);
        assert_eq!(taken.applied, vec![actions::UNDO.to_owned()]);
        assert_eq!(taken.refused.keys().map(String::as_str).collect::<Vec<_>>(), vec![actions::SAVE, actions::SELECT_ALL]);
    }

    /// An action none of whose keys reads is refused; one whose keys were taken away has none.
    #[test]
    fn an_action_with_no_key_that_reads_is_refused() {
        let bindings =
            [(actions::REDO.to_owned(), vec![Chord { key: "NoSuchKey".into(), ..Chord::default() }]), (actions::UNDO.to_owned(), Vec::new())].into();
        let (keys, taken) = host_keys(&bindings, |_| false);
        assert_eq!(keys, vec![(Action::Undo, Vec::new())]);
        assert_eq!((taken.applied, taken.refused.contains_key(actions::REDO)), (vec![actions::UNDO.to_owned()], true));
    }

    /// Every action FieldCraft has is one of the protocol's.
    #[test]
    fn fieldcrafts_actions_are_the_protocols() {
        for action in Action::ALL {
            assert!(actions::ALL.contains(&action.id()), "{}", action.id());
        }
    }
}
