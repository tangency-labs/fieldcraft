//! FieldCraft inside another Craft app (craft-dock, RFC 0005): what the host decides for it.
//!
//! - Tool sets: FieldCraft's workspaces (Mesh, Model, Results) are its tool sets; the host's choice
//!   shows that workspace, whose ribbon the host shows in its own ([`crate::toolbar`]).
//! - Design: the host's open design is the geometry. The host names its file; FieldCraft opens it
//!   as Open Design does (`geometry.open`), keeping the mesh and setup when it is the same design
//!   changed, and shows alone the bodies the host's user works on (an assembly's part).
//! - 3D layer: over the host's own view, FieldCraft draws its results (once it has some) from the
//!   host's camera on a transparent background: the results on the design.
//! - Commands: the host runs FieldCraft's commands ([`crate::host_commands`]), on the desktop and
//!   in a host's page alike.
//! - What the host owns leaves FieldCraft's ribbon ([`host_owns`]): Save and Save As (the host's
//!   File › Save saves the model), and, while the host gives the design, every way of bringing
//!   geometry or another model in.
//! - Look: the host's look as it resolved it, every table its theme sets, is FieldCraft's while
//!   docked ([`crate::host_look`]).
//! - Keys: the host's keys for the actions both apps have replace FieldCraft's own while docked
//!   ([`crate::host_look`], [`crate::keys`]); an action whose command the host owns is the host's.
//! - Save: the host's File › Save saves the model too ([`crate::host_save`]). The host asks (`craft_dock::document`);
//!   the model is saved to its file, or, when it has none yet, File › Save As chooses one; the host
//!   hears how it went.

use craft_dock::protocol::{GridPlane, Part, Role, ToolSet, ViewState, VisualStyle};
use fieldcraft_engine::catalogue::Workspace;
use serde_json::json;

use crate::ModelApp;

/// Who FieldCraft is to a host that docks it, on every platform: its name, its release and its app
/// icon, from FieldCraft's own master, which the host shows for it.
pub fn app_info() -> craft_dock::AppInfo {
    craft_dock::AppInfo::new("FieldCraft", env!("CARGO_PKG_VERSION")).with_icon(include_str!("../../../assets/app-icon/icon-small.svg"))
}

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

/// Whether ribbon entry `id` is the host's to offer, not FieldCraft's, inside a host; `saves`: the
/// host saves FieldCraft's work with its own; `design`: the host gives the design.
pub(crate) fn host_owns(id: &str, saves: bool, design: bool) -> bool {
    (saves && crate::host_save::SAVE.contains(&id)) || (design && IMPORT.contains(&id))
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

// The 3D layer is the desktop's (feature `layer3d`): a page shares no depth with its host.
#[cfg(not(target_arch = "wasm32"))]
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
    // FieldCraft's model is in metres; the host's camera takes the geometry frame's millimetres.
    let s = fieldcraft_engine::units::to_geometry_length(1.0) as f32;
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

impl ModelApp {
    // The 3D layer is the desktop's (feature `layer3d`): a page shares no depth with its host.
    #[cfg(not(target_arch = "wasm32"))]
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

    /// Take the host's design as the geometry and answer, for each design message: its bytes, given
    /// to the session at the path the model refers to the design at (where the host keeps it, else
    /// its name), opened as Open Design does, or, for a change, read again as one change of the
    /// design the model has.
    pub(crate) fn take_host_design(&mut self, ctx: &egui::Context) {
        use craft_dock::design::{DesignRequest, answer, take_requests};
        for request in take_requests(ctx) {
            let (req, path, bytes, bodies, opened) = match request {
                DesignRequest::Opened { req, name, file, bodies } => {
                    (req, file.path.unwrap_or_else(|| format!("{name}.solidcraft")), file.bytes, bodies, true)
                }
                DesignRequest::Changed { req, file, bodies } => {
                    // Unsaved, the design is where the model already refers to it.
                    let kept =
                        file.path.or_else(|| self.host_design.clone()).or_else(|| self.session.sources.design.as_ref().map(|d| d.path().to_owned()));
                    let Some(path) = kept else {
                        answer(ctx, req, Err(craft_dock::design::unreadable("a change of a design that was never given")));
                        continue;
                    };
                    (req, path, file.bytes, bodies, false)
                }
                DesignRequest::Closed => {
                    self.set_status("The design FieldCraft simulates was closed in the host: the geometry is no longer live", false);
                    self.host_design = None;
                    continue;
                }
            };
            self.session.given_designs.insert(path.clone(), bytes);
            let came = web_time::Instant::now();
            let result = if opened {
                // The same design, the design the model already refers to (a model moved here with
                // it), or a first design: keep the model; another design: a new one.
                let referred = self.session.sources.design.as_ref().is_some_and(|source| source.path() == path);
                let same = referred || self.host_design.as_deref() == Some(path.as_str());
                let model = if same || self.session.design.is_none() { "keep" } else { "new" };
                self.run("geometry.open", json!({"path": path, "model": model}))
            } else {
                self.run("geometry.change", json!({"path": path}))
            };
            let result = result.map(|_| ());
            if result.is_ok() {
                let evaluated = self.session.design.as_ref().map_or_else(String::new, |design| design.evaluated.to_string());
                self.host_design_taken = Some((came, came.elapsed().as_secs_f64() * 1000.0, evaluated));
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
}

#[cfg(test)]
mod host_save_tests {
    use craft_dock::commands::{Origin, RunRequest};
    use craft_dock::protocol::SaveOutcome;

    use super::*;
    use crate::files::tests::temp;

    /// The host's run of `command` with `params`, answered or its job ended.
    fn host_run(app: &mut ModelApp, ctx: &egui::Context, command: &str, params: serde_json::Value) {
        let run = RunRequest { req: 1, command: command.into(), params, origin: Some(Origin::Ui), roots: None };
        app.run_host_command(ctx, run);
        app.wait_loaded();
    }

    /// A model the host saved as a file, then saves again: written to that file, no chooser.
    #[test]
    fn a_host_save_as_makes_the_models_file_for_the_hosts_save() {
        let dir = temp("host-save-as");
        let path = dir.join("host.fieldcraft").to_string_lossy().into_owned();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.services.pick_save = Some(Box::new(|_: &str, _: &[crate::files::Filter]| -> Option<String> { panic!("a file chooser opened") }));
        let ctx = egui::Context::default();
        host_run(&mut app, &ctx, "file.save_as", json!({"path": path}));
        assert_eq!(app.session.path.as_deref(), Some(path.as_str()));
        std::fs::remove_file(&path).unwrap();
        let saved = app.save_for_host(2);
        assert!(matches!(&saved, Some(Ok(SaveOutcome::Saved { path: to })) if *to == path), "{saved:?}");
        assert!(std::path::Path::new(&path).is_file(), "the host's save wrote the model's file");
        let _ = std::fs::remove_dir_all(dir);
    }

    /// A model the host opened from a file, then saves: written to that file, no chooser.
    #[test]
    fn a_host_open_makes_the_models_file_for_the_hosts_save() {
        let dir = temp("host-open");
        let path = dir.join("opened.fieldcraft").to_string_lossy().into_owned();
        let mut first = ModelApp::new(fieldcraft_engine::Session::default());
        first.run("file.save_as", json!({"path": path})).unwrap();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.services.pick_save = Some(Box::new(|_: &str, _: &[crate::files::Filter]| -> Option<String> { panic!("a file chooser opened") }));
        let ctx = egui::Context::default();
        host_run(&mut app, &ctx, "file.open", json!({"path": path}));
        assert_eq!(app.session.path.as_deref(), Some(path.as_str()));
        std::fs::remove_file(&path).unwrap();
        let saved = app.save_for_host(2);
        assert!(matches!(&saved, Some(Ok(SaveOutcome::Saved { path: to })) if *to == path), "{saved:?}");
        assert!(std::path::Path::new(&path).is_file(), "the host's save wrote the model's file");
        let _ = std::fs::remove_dir_all(dir);
    }
}
