//! FieldCraft inside another Craft app (craft-embed, RFC 0005): what the host decides for it.
//!
//! - Tool sets: FieldCraft's workspaces (Mesh, Model, Results) are its tool sets; the host's choice
//!   shows that workspace, whose ribbon the host shows in its own ([`crate::toolbar`]).
//! - Design: the host's open design is the geometry. The host names its file; FieldCraft opens it
//!   as Open Design does (`geometry.open`), keeping the mesh and setup when it is the same design
//!   changed, and shows alone the bodies the host's user works on (an assembly's part).
//! - 3D layer: over the host's own view, FieldCraft draws its results (once it has some) from the
//!   host's camera on a transparent background: the results on the design.
//! - Commands: the host runs FieldCraft's control-channel methods (`engine.execute`, `job.status`,
//!   `ui.inspect`, …) through the embedding channel, served exactly as the control channel serves
//!   them, so one control layer drives both apps.
//! - What the host owns leaves FieldCraft's ribbon ([`host_owns`]): Save and Save As (the host's
//!   File › Save saves the model), and, while the host gives the design, every way of bringing
//!   geometry or another model in.
//! - Save: the host's File › Save saves the model too. The host asks (`craft_embed::document`);
//!   the model is saved to its file, or, when it has none yet, File › Save As chooses one; the host
//!   hears how it went.

use craft_embed::document::{answer_save, take_save_request};
use craft_embed::protocol::{Part, Role, SaveOutcome, ToolSet};
use fieldcraft_engine::catalogue::Workspace;
use serde_json::json;

use crate::ModelApp;

/// FieldCraft's tool sets: its workspaces, by their names in lower case.
pub fn tool_sets() -> Vec<ToolSet> {
    Workspace::ALL.into_iter().map(|w| ToolSet { id: w.label().to_lowercase(), name: w.label().to_owned(), description: w.about().to_owned() }).collect()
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

/// FieldCraft's model is in metres; the host's camera takes millimetres.
const MILLIMETRES_PER_METRE: f32 = 1000.0;

/// The frame FieldCraft draws its scene with to lay it over the host's view: the host's camera,
/// taking metres, over a `w` × `h` pixel layer.
fn host_frame(camera: &craft_embed::protocol::Camera, w: f32, h: f32) -> crate::gpu::Frame {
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

impl ModelApp {
    /// Draw the 3D layer the host lays over its view, while it shows it: the results, once there
    /// are some, from the host's camera; nothing before, so the host's design stays as it is.
    pub(crate) fn host_layer(&mut self, ctx: &egui::Context) {
        let camera = craft_embed::surfaces::camera(ctx);
        let results = self.session.results_view.is_some();
        craft_embed::surfaces::show(ctx, Role::Layer3d, |ui| {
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
        use craft_embed::design::{DesignRequest, answer, take_requests};
        for request in take_requests(ctx) {
            let (serial, path, bodies, same) = match request {
                DesignRequest::Opened { serial, path, name: _, bodies } => {
                    let same = self.host_design.as_deref() == Some(path.as_str());
                    (serial, path, bodies, same)
                }
                DesignRequest::Changed { serial, path, bodies } => (serial, path, bodies, true),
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
            answer(ctx, serial, result);
        }
    }

    /// Run the host's commands as control requests, and answer each when its reply comes: at once,
    /// or when its job ends (an interim "pending" reply is not an answer).
    pub(crate) fn run_host_commands(&mut self, ctx: &egui::Context) {
        for run in craft_embed::commands::take_runs(ctx) {
            let (reply, replies) = crate::inbox::channel();
            let req = crate::control::ControlRequest::new(run.command, run.params, reply);
            self.serve_control(ctx, &req);
            self.host_runs.push((run.serial, replies));
        }
        let mut waiting = Vec::new();
        for (serial, replies) in std::mem::take(&mut self.host_runs) {
            let mut answered = false;
            while let Ok(reply) = replies.try_recv() {
                if reply.get(crate::control::PENDING).and_then(serde_json::Value::as_bool) == Some(true) {
                    continue;
                }
                let result = if reply.get("ok").and_then(serde_json::Value::as_bool) == Some(true) {
                    Ok(reply.get("result").cloned().unwrap_or(serde_json::Value::Null))
                } else {
                    Err(reply.get("error").and_then(serde_json::Value::as_str).unwrap_or("the command failed").to_owned())
                };
                craft_embed::commands::answer(ctx, serial, result);
                answered = true;
                break;
            }
            if !answered {
                waiting.push((serial, replies));
            }
        }
        self.host_runs = waiting;
        if !self.host_runs.is_empty() {
            ctx.request_repaint();
        }
    }

    /// Show the tool sets the host chose: one is a workspace on its own; several are shown together,
    /// their tabs in one row (`together`), starting on the first.
    pub(crate) fn take_host_tool_sets(&mut self, ctx: &egui::Context) {
        let Some(enabled) = craft_embed::tool_sets::take_requested(ctx) else { return };
        let shown: Vec<Workspace> = Workspace::ALL.into_iter().filter(|w| enabled.iter().any(|id| w.label().eq_ignore_ascii_case(id))).collect();
        // Several sets: the host shows them as one workspace, their tabs in one row.
        self.together = if shown.len() > 1 { shown.clone() } else { Vec::new() };
        if !shown.contains(&self.ui.workspace)
            && let Some(&first) = shown.first()
        {
            self.ui.select_workspace(first);
        }
    }

    /// Take the host's save requests and answer each. Called every pass while embedded.
    pub(crate) fn answer_host_saves(&mut self, ctx: &egui::Context) {
        // A Save As started for the host: its chooser has closed, saved or cancelled.
        if let Some(serial) = self.host_save
            && self.picker.is_none()
        {
            self.host_save = None;
            let outcome = match self.session.path.clone() {
                Some(path) if !self.session.is_dirty() => SaveOutcome::Saved { path },
                _ => SaveOutcome::Cancelled,
            };
            answer_save(ctx, serial, outcome);
        }
        while let Some(request) = take_save_request(ctx) {
            let outcome = if let Some(path) = self.session.path.clone() {
                match self.run("file.save", json!({})) {
                    Ok(_) => {
                        self.recent.add(&path);
                        SaveOutcome::Saved { path }
                    }
                    Err(reason) => SaveOutcome::Failed { reason },
                }
            } else if self.host_save.is_some() || self.picker.is_some() {
                SaveOutcome::Failed { reason: "a file chooser is already open in FieldCraft".into() }
            } else if self.has_save_picker() {
                // The model has no file yet: Save As chooses one, and the answer waits for it.
                self.save_as();
                if self.picker.is_some() {
                    self.host_save = Some(request.serial);
                    continue;
                }
                SaveOutcome::Failed { reason: "FieldCraft could not open a file chooser".into() }
            } else {
                SaveOutcome::Failed { reason: "the model has no file yet and no file chooser is available".into() }
            };
            answer_save(ctx, request.serial, outcome);
        }
    }
}
