//! FieldCraft docked in a host, moved into a window of its own and back (craft-dock feature
//! `undock`): the same process keeps its model, its undo history, its selection, its workspace
//! and its camera.
//!
//! The test binary plays both sides. Started normally it is the host (craft-dock's `Host`), which
//! drives the moves and FieldCraft's engine commands through the docking channel. Started by that
//! host it is the guest: FieldCraft's `ModelApp`, run by craft-dock's guest runner on this
//! process's main thread (a window's event loop must be made there, which libtest's threads are
//! not: this binary has no harness), with the selection, workspace and camera set and read on the
//! app object itself. The guest writes what it found at each move to the file the host names.
//!
//! It opens a window, so it needs a display; without `--ignored` it is listed and skipped. Without
//! a display it says so and passes, and without a GPU adapter too, unless FIELDCRAFT_REQUIRE_GPU=1.

use std::path::PathBuf;
use std::process::Command;
use std::time::{Duration, Instant};

use craft_dock::session::AppInfo;
use craft_dock::{Host, HostConfig, HostEvent};
use eframe::wgpu;
use fieldcraft_engine::catalogue::Workspace;
use fieldcraft_ui_egui::ModelApp;
use fieldcraft_ui_egui::browser::Def;
use serde_json::{Value, json};

/// The test, which runs only when asked for (`--ignored`): it opens a window.
const TEST: &str = "a_round_trip_keeps_the_model_undo_selection_workspace_and_camera";

/// Where the guest writes what it found at each move.
const REPORT: &str = "FIELDCRAFT_DOCK_UNDOCK_REPORT";

/// How long one step waits for the guest: its start includes its first frame.
const STEP: Duration = Duration::from_secs(120);

/// The part of libtest's command line cargo and nextest use: `--list`, a name filter (`--exact`),
/// `--ignored` and `--include-ignored`.
fn main() {
    if craft_dock::is_docked() {
        return guest();
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let flag = |name: &str| args.iter().any(|arg| arg == name);
    let valued = ["--format", "--test-threads", "--skip", "--color", "-Z"];
    let filter =
        args.iter().enumerate().find(|(at, arg)| !arg.starts_with('-') && !(*at > 0 && valued.contains(&args[at - 1].as_str()))).map(|(_, arg)| arg);
    let named = filter.is_none_or(|filter| if flag("--exact") { TEST == filter.as_str() } else { TEST.contains(filter.as_str()) });
    let asked = flag("--ignored") || flag("--include-ignored");
    if flag("--list") {
        if named && asked {
            println!("{TEST}: test");
        }
        return;
    }
    if !(named && asked) {
        return;
    }
    if let Some((missing, gpu)) = missing() {
        assert!(!(gpu && fieldcraft_gpu::select::gpu_required()), "{}=1 but {missing}", fieldcraft_gpu::select::REQUIRE_ENV);
        println!("{missing}: skipped");
        println!("test {TEST} ... ok");
        return;
    }
    let passed = std::panic::catch_unwind(round_trip).is_ok();
    println!("test {TEST} ... {}", if passed { "ok" } else { "FAILED" });
    if !passed {
        std::process::exit(101);
    }
}

// ---------------------------------------------------------------------------------------------
// The guest: FieldCraft's app object, run by craft-dock's guest runner
// ---------------------------------------------------------------------------------------------

/// FieldCraft's app, with a selection, workspace and camera given on its first pass, and what it
/// finds of them each time it moves between the host's panel and its own window.
struct Probe {
    app: ModelApp,
    /// The selection, workspace and camera after the last pass, once given.
    last: Option<String>,
    /// The same as it left the host's panel.
    left: Option<String>,
    undocked: bool,
    report: PathBuf,
}

impl Probe {
    /// What the round trip must keep that the docking channel does not reach.
    fn kept(&self) -> String {
        format!("{:?} {:?} {:?}", self.app.selected, self.app.ui.workspace, self.app.cam)
    }
}

impl eframe::App for Probe {
    fn logic(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.app.logic(ctx);
    }

    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        if self.last.is_none() {
            let water = json!({"name": "Water", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-7}});
            if let Err(e) = self.app.session.execute("model.material.create", &water) {
                panic!("model.material.create: {e}");
            }
            self.app.select_definition(Some((Def::Material, "Water".into())));
            self.app.ui.workspace = Workspace::Model;
            self.app.cam.yaw = 0.7;
            self.app.cam.pitch = 0.3;
        }
        self.app.ui(ui);
        let now = self.kept();
        let undocked = craft_dock::undock::undocked(ui.ctx());
        if undocked != self.undocked {
            self.undocked = undocked;
            // Out: as it was on the panel's last pass. Back: as it was when it left the panel.
            let (place, then) = if undocked {
                self.left = self.last.clone();
                ("out", &self.last)
            } else {
                ("back", &self.left)
            };
            let found = match (&self.app.selected, then.as_deref() == Some(now.as_str())) {
                (None, _) => "nothing selected".to_owned(),
                (Some(_), true) => "same".to_owned(),
                (Some(_), false) => format!("then {then:?} now {now}"),
            };
            let mut written = std::fs::read_to_string(&self.report).unwrap_or_default();
            written.push_str(&format!("{place} {found}\n"));
            if let Err(e) = std::fs::write(&self.report, written) {
                panic!("the report {}: {e}", self.report.display());
            }
        }
        self.last = Some(now);
    }
}

fn guest() {
    let report = PathBuf::from(std::env::var_os(REPORT).expect("the host names the report"));
    let options = craft_dock::eframe_guest::Options {
        // The host runs FieldCraft's engine commands (`app.dock.run`), and moves it.
        commands: true,
        undock: true,
        ..Default::default()
    };
    let me = AppInfo::new("FieldCraft", env!("CARGO_PKG_VERSION"));
    let creator: craft_dock::eframe_guest::Creator<'_> = Box::new(move |_creation| {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.docked = true;
        Ok(Box::new(Probe { app, last: None, left: None, undocked: false, report }))
    });
    craft_dock::eframe_guest::run(&me, fieldcraft_ui_egui::docked::tool_sets(), options, creator).expect("the guest runs");
}

// ---------------------------------------------------------------------------------------------
// The host
// ---------------------------------------------------------------------------------------------

/// Take in what the guest sends and grant it the frames it asks for, until `found` picks an
/// event; fails after [`STEP`] or when the guest stops.
fn until<T>(host: &mut Host, what: &str, mut found: impl FnMut(HostEvent) -> Option<T>) -> T {
    let deadline = Instant::now() + STEP;
    loop {
        for event in host.poll() {
            let stopped = match &event {
                HostEvent::Exited(reason) => Some(reason.clone()),
                _ => None,
            };
            if let Some(value) = found(event) {
                return value;
            }
            if let Some(reason) = stopped {
                panic!("FieldCraft stopped while waiting for {what}: {reason}");
            }
        }
        host.begin_frame();
        assert!(Instant::now() < deadline, "timed out waiting for {what}");
        std::thread::sleep(Duration::from_millis(5));
    }
}

/// Run FieldCraft's command `command` with `params` and return its result; its failure fails the
/// test.
fn execute(host: &mut Host, command: &str, params: Value) -> Value {
    let run = craft_dock::commands::Run { name: command.into(), params, origin: Some(craft_dock::commands::Origin::Script), roots: None };
    let req = host.session().run(run, Some(STEP)).expect("commands.run");
    until(host, command, |event| match event {
        HostEvent::Ran { req: answered, result } if answered == req => Some(result.unwrap_or_else(|failure| panic!("{command}: {failure}"))),
        _ => None,
    })
}

/// What the round trip must keep that the docking channel reaches: the model as `model.info` sums
/// it up, and the last step undo takes back (undone and redone, so the model is as it was).
fn state(host: &mut Host) -> (Value, Value) {
    let info = execute(host, "model.info", json!({}));
    let undone = execute(host, "edit.undo", json!({}));
    // A failed redo fails the call: the model is back as it was.
    execute(host, "edit.redo", json!({}));
    (info, json!([undone["undone"], undone["undo"], undone["redo"]]))
}

/// The answer to the host's move `req`: `Undocked` for `undock.out`, `Docked` for `undock.in`.
fn until_moved(host: &mut Host, req: u64, docked: bool) {
    let result = until(host, "the move's answer", |event| match event {
        HostEvent::Undocked { req: answered, result } if !docked && answered == req => Some(result),
        HostEvent::Docked { req: answered, result } if docked && answered == req => Some(result),
        _ => None,
    });
    if let Err(failure) = result {
        panic!("FieldCraft did not move: {failure}");
    }
}

/// What this machine lacks to run the test, and whether it is the GPU: a display to open a window
/// on (where one is a variable of the environment), or an adapter of the sharing backend.
fn missing() -> Option<(String, bool)> {
    let display = |name: &str| std::env::var_os(name).is_some_and(|value| !value.is_empty());
    if cfg!(all(unix, not(target_vendor = "apple"))) && !display("WAYLAND_DISPLAY") && !display("DISPLAY") {
        return Some(("no display".into(), false));
    }
    let instance = wgpu::Instance::new(wgpu::InstanceDescriptor {
        backends: craft_dock::surface::BACKEND,
        ..wgpu::InstanceDescriptor::new_without_display_handle()
    });
    pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions::default()))
        .err()
        .map(|_| (format!("no GPU adapter of {:?}", craft_dock::surface::BACKEND), true))
}

fn round_trip() {
    let instance = wgpu::Instance::new(wgpu::InstanceDescriptor {
        backends: craft_dock::surface::BACKEND,
        ..wgpu::InstanceDescriptor::new_without_display_handle()
    });
    let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions::default())).expect("an adapter of the sharing backend");
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor::default())).expect("the host's device");
    let config = HostConfig {
        app: AppInfo::new("TestHost", env!("CARGO_PKG_VERSION")),
        width: 800,
        height: 600,
        pixels_per_point: 1.0,
        dark_mode: true,
        tool_sets: Vec::new(),
    };
    let report = std::env::temp_dir().join(format!("fieldcraft-dock-undock-{}", std::process::id()));
    let _ = std::fs::remove_file(&report);
    let mut guest = Command::new(std::env::current_exe().expect("this test's program"));
    guest.env(REPORT, &report);
    let mut host = Host::spawn(guest, &device, &queue, &adapter, config, || {}).expect("start the guest");
    until(&mut host, "FieldCraft's hello", |event| matches!(event, HostEvent::Connected { .. }).then_some(()));
    assert!(host.session().speaks(craft_dock::undock::UNDOCK), "FieldCraft offers undock");

    // A model, and history to undo (the guest adds a material and selects it on its first pass).
    execute(&mut host, "mesh.node.add", json!({"label": 1, "xyz": [0, 0, 0]}));
    execute(&mut host, "mesh.node.add", json!({"label": 2, "xyz": [1, 0, 0]}));
    let before = state(&mut host);
    assert_eq!(before.1[0], "mesh.node.add", "undo takes back the last node: {:?}", before.1);

    let out = host.undock(None).expect("undock.out");
    until_moved(&mut host, out, false);
    let out_there = state(&mut host);
    let back = host.dock().expect("undock.in");
    until_moved(&mut host, back, true);
    let after = state(&mut host);
    assert_eq!(out_there, before, "in its own window FieldCraft has the model and undo it had docked");
    assert_eq!(after, before, "docked again FieldCraft has the model and undo it had before the round trip");

    host.session().close().expect("session.close sent");
    until(&mut host, "FieldCraft to leave", |event| matches!(event, HostEvent::Exited(_)).then_some(()));
    let found = std::fs::read_to_string(&report).expect("the guest's report");
    let _ = std::fs::remove_file(&report);
    assert_eq!(found, "out same\nback same\n", "the selection, workspace and camera out and back");
}
