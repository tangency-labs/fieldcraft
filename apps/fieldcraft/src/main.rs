//! FieldCraft desktop app.
//!
//! Usage: `fieldcraft [--sample [NAME]] [--control PORT] [FILE…]` (files open as if dropped on the
//! window; NAME is a sample of `fieldcraft_engine::sample`, `parts` by default)
//!
//! `--sample` opens a sample model (`fieldcraft_engine::sample`). `--control PORT` (or
//! `FIELDCRAFT_CONTROL_PORT`) starts a localhost JSON-lines control server:
//! `{"id":1,"method":"engine.execute","params":{"command":"model.info","params":{}}}`. See
//! `fieldcraft_ui_egui::control` and docs/control-protocol.md.
#![cfg_attr(all(target_os = "windows", not(debug_assertions)), windows_subsystem = "windows")]
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
// Unsafe code is denied (Cargo.toml): only the Windows exception filter allows it (native_crash.rs).

mod control_server;
#[cfg(windows)]
mod native_crash;
mod terminate;
mod update;
mod usage;

use eframe::{egui_wgpu, wgpu};
use fieldcraft_engine::autosave::{self, Autosaver};
use fieldcraft_engine::{Session, crash, logfile};
#[cfg(target_os = "macos")]
use fieldcraft_ui_egui::native_menu::{self, EditState, MenuEdit, NativeMenu};
use fieldcraft_ui_egui::{FilePicker, ModelApp, Services};

const USAGE: &str = "usage: fieldcraft [--sample [NAME]] [--control PORT] [FILE…]  (NAME: a sample, docs/examples.md; FILE: a .fc (or .fieldcraft) model, a SolidCraft design, a CAD file (STEP, IGES, FreeCAD, Rhino), a triangle mesh (3MF, STL, OBJ, PLY, glTF) or .msh)";
const DEPTH_BITS: u8 = 24;
/// The window draws its own caption buttons where the OS ones would sit apart from the app bar.
const CUSTOM_TITLEBAR: bool = !cfg!(target_os = "macos");
const MSAA: u16 = 4;
/// The reverse-DNS application id: the Wayland app_id / X11 class, matched to the packaged
/// `.desktop` entry (packaging/linux), and the macOS bundle id (packaging/macos/Info.plist.in).
const APP_ID: &str = "io.github.tangencylabs.fieldcraft";

/// The window and Dock icon: borderless mark on Windows, 256 px macOS/Linux icon elsewhere (assets/app-icon).
#[cfg(target_os = "windows")]
const ICON_PNG: &[u8] = include_bytes!("../../../assets/app-icon/icon-windows.png");
#[cfg(not(target_os = "windows"))]
const ICON_PNG: &[u8] = include_bytes!("../../../assets/app-icon/icon.iconset/icon_128x128@2x.png");

/// The application icon for the window; eframe's default icon if the PNG cannot be decoded.
fn app_icon() -> egui::IconData {
    eframe::icon_data::from_png_bytes(ICON_PNG).unwrap_or_else(|e| {
        log::warn!("app icon: {e}");
        egui::IconData::default()
    })
}

/// How often unsaved changes are autosaved for recovery (seconds).
const AUTOSAVE_SECONDS: f64 = 30.0;

/// The first window's inner size and the smallest the window may be (points).
const WINDOW_SIZE: egui::Vec2 = egui::vec2(1400.0, 900.0);
const MIN_WINDOW_SIZE: egui::Vec2 = egui::vec2(960.0, 600.0);
/// What the taskbar, dock or panels and the title bar may take off each side of the monitor: winit
/// reports the monitor's size but not its work area (points).
const WORK_AREA_RESERVE: f32 = 80.0;

/// Where the first window goes on a monitor of `monitor` points when the default size does not fit
/// in its work area (#601): as large as the monitor leaves after the reserve (never below the
/// minimum), centred across the monitor and at its top, so the system's cascade cannot push its
/// bottom under the taskbar. `None` when the default fits or the monitor's size is unknown. The
/// position is from the monitor's own top-left (winit gives no monitor origin), which is right
/// because the first window opens centred on the primary monitor (`NativeOptions::centered`).
fn fitted_window(monitor: egui::Vec2) -> Option<egui::Rect> {
    if !(monitor.is_finite() && monitor.min_elem() > 0.0) {
        return None;
    }
    let room = monitor - egui::Vec2::splat(WORK_AREA_RESERVE);
    let size = WINDOW_SIZE.min(room).max(MIN_WINDOW_SIZE);
    let at = egui::pos2(((monitor.x - size.x) * 0.5).max(0.0), 0.0);
    (size != WINDOW_SIZE).then(|| egui::Rect::from_min_size(at, size))
}

/// On a monitor too small for the default size, the first window starts maximized (the system
/// knows the work area exactly), restoring to a size and place that fit.
fn fit_first_window(ctx: &egui::Context) {
    let Some(fit) = ctx.input(|i| i.viewport().monitor_size).and_then(fitted_window) else { return };
    log::info!("window: {} × {} points do not fit the monitor; maximized, restoring to {fit:?}", WINDOW_SIZE.x, WINDOW_SIZE.y);
    ctx.send_viewport_cmd(egui::ViewportCommand::OuterPosition(fit.min));
    ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(fit.size()));
    ctx.send_viewport_cmd(egui::ViewportCommand::Maximized(true));
}

/// What the title of a window without its graphics device goes by: whether a job runs, the session's state, and
/// whether closing would lose a result.
type LossState = (bool, u64, bool, bool);

struct App {
    app: ModelApp,
    /// Autosave for crash recovery (`None` when the recovery folder is unavailable).
    autosaver: Option<Autosaver>,
    /// App time of the last autosave check.
    autosaved_at: f64,
    /// The graphics device was lost: what the window's title went by ([`App::loss_state`]).
    told_loss: Option<LossState>,
    /// Frames drawn so far, up to 2 (the second means the first was presented: the app is up).
    frames: u8,
    /// Cached winit global-coordinate capability (`outer_position().is_ok()`), avoiding a
    /// synchronous X11 `TranslateCoordinates` round trip on every `logic` pass.
    global_coords_ok: Option<bool>,
    /// Sends the anonymous usage events, when this run may (docs/privacy.md).
    usage: Option<usage::Sender>,
    /// The macOS menu bar (`None` when the system refused it).
    #[cfg(target_os = "macos")]
    menu: Option<NativeMenu>,
}

impl App {
    /// Autosave what is unsaved. Returns whether a new start would find all the work.
    fn autosave(&mut self) -> bool {
        let Some(a) = &mut self.autosaver else { return !self.app.session.is_dirty() };
        match a.save(&self.app.session) {
            Ok(_) => true,
            Err(e) => {
                log::warn!("autosave: {e}");
                false
            }
        }
    }

    /// The window can draw no more: leave a report, keep the work for the next start, and say so in
    /// the title bar, which the system draws. The app goes on, so a running solve is not lost.
    fn graphics_lost(&mut self, ctx: &egui::Context, message: &str) {
        // The report first: an autosave starts the journal afresh, without the commands that led here.
        crash::graphics_lost(message);
        // The app draws its own title bar where the system's is off, and draws no more: the
        // system's shows the title.
        ctx.send_viewport_cmd(egui::ViewportCommand::Decorations(true));
        self.tell_graphics_lost(ctx);
    }

    fn loss_state(&self) -> LossState {
        let s = &self.app.session;
        (self.app.busy().is_some(), s.revision(), s.is_dirty(), s.would_lose_results())
    }

    /// Autosave and say in the window's title what a new start would find; told again when that changes (a job
    /// starts or ends, or the control channel edits or saves the model).
    fn tell_graphics_lost(&mut self, ctx: &egui::Context) {
        let kept = self.autosave();
        let running = self.app.busy().is_some();
        self.told_loss = Some(self.loss_state());
        // Recovery keeps the model, not the solver's results; a job works on a copy of the model.
        let what = match (kept, self.app.session.would_lose_results()) {
            (false, _) => "your latest changes could not be saved for recovery",
            _ if running => "a job is still running and its result is not saved; wait until this title changes",
            (true, true) => "your model is saved for recovery, but not all of its results; save it with them, or close and start again",
            (true, false) => "your work is saved for recovery; close and start again",
        };
        ctx.send_viewport_cmd(egui::ViewportCommand::Title(format!("FieldCraft: graphics device lost, {what}")));
    }
}

impl eframe::App for App {
    fn logic(&mut self, ctx: &egui::Context, frame: &mut eframe::Frame) {
        if self.frames < 2 {
            if self.frames == 0 {
                fit_first_window(ctx);
            }
            self.frames += 1;
            // A second frame right away, which means the first was presented: the app is up.
            ctx.request_repaint();
            if self.frames == 2 {
                crash::phase(crash::RUNNING);
            }
        }
        if let Some(window) = frame.winit_window() {
            let outer_ok = if ctx.input(|i| i.viewport().outer_rect.is_some()) {
                self.global_coords_ok = Some(true);
                true
            } else {
                *self.global_coords_ok.get_or_insert_with(|| window.outer_position().is_ok())
            };
            let global_coords = outer_ok && !ctx.embed_viewports();
            self.app.refresh_panel_monitors(
                || {
                    let primary = window.primary_monitor();
                    window
                        .available_monitors()
                        .map(|monitor| {
                            let position = monitor.position();
                            let size = monitor.size();
                            fieldcraft_ui_egui::NativeMonitor {
                                name: monitor.name(),
                                bounds: egui::Rect::from_min_size(
                                    egui::pos2(position.x as f32, position.y as f32),
                                    egui::vec2(size.width as f32, size.height as f32),
                                ),
                                scale: monitor.scale_factor() as f32,
                                primary: primary.as_ref() == Some(&monitor),
                            }
                        })
                        .collect()
                },
                global_coords,
            );
        }
        self.app.logic(ctx);
        #[cfg(target_os = "macos")]
        if let Some(menu) = &mut self.menu {
            menu.tick(&self.app);
            set_edit_menu(&self.app, ctx);
        }
        if let Some(message) = self.app.take_graphics_loss() {
            self.graphics_lost(ctx, &message);
        } else if self.told_loss.is_some_and(|told| told != self.loss_state()) {
            self.tell_graphics_lost(ctx);
        }
        if self.app.now - self.autosaved_at >= AUTOSAVE_SECONDS {
            self.autosaved_at = self.app.now;
            self.autosave();
        }
        if self.autosaver.is_some() {
            ctx.request_repaint_after(std::time::Duration::from_secs_f64(AUTOSAVE_SECONDS));
        }
    }
    fn on_exit(&mut self) {
        self.app.mark_exiting();
        if let Some(a) = self.autosaver.take()
            && let Err(e) = a.close(&self.app.session)
        {
            log::warn!("autosave: {e}");
        }
        self.app.usage_closing();
        if let Some(u) = self.usage.take() {
            u.finish();
        }
        // An update the user chose to install: swapped in now that the window has closed.
        if let Some(staged) = self.app.take_staged_update() {
            update::finish(&staged);
        }
        log::info!("FieldCraft closed");
        crash::end_session();
    }
    fn raw_input_hook(&mut self, ctx: &egui::Context, raw: &mut egui::RawInput) {
        #[cfg(target_os = "macos")]
        if let Some(menu) = &mut self.menu {
            menu.run_chosen(&mut self.app, ctx);
            run_edit_menu(&mut self.app, ctx, raw);
        }
        self.app.raw_input_hook(ctx, raw);
    }
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        self.app.ui(ui);
    }
}

/// Grey the Edit menu's entries that would do nothing.
#[cfg(target_os = "macos")]
fn set_edit_menu(app: &ModelApp, ctx: &egui::Context) {
    let EditState { undo, redo, text, copy } = native_menu::edit_state(app, ctx);
    winit::platform::macos::set_edit_actions(winit::platform::macos::EditActions {
        undo,
        redo,
        cut: text,
        copy,
        paste: false,
        paste_text: text,
        select_all: text,
    });
}

/// Do the Edit entries chosen with the mouse since the last frame.
#[cfg(target_os = "macos")]
fn run_edit_menu(app: &mut ModelApp, ctx: &egui::Context, raw: &mut egui::RawInput) {
    use winit::platform::macos::EditAction;
    for action in winit::platform::macos::take_chosen_edit_actions() {
        let edit = match action {
            EditAction::Undo => MenuEdit::Undo,
            EditAction::Redo => MenuEdit::Redo,
            EditAction::Cut => MenuEdit::Cut,
            EditAction::Copy => MenuEdit::Copy,
            EditAction::Paste => MenuEdit::Paste,
            EditAction::SelectAll => MenuEdit::SelectAll,
        };
        native_menu::menu_edit(app, ctx, raw, edit);
    }
}

/// Native file pickers and the recent-files file, for the UI.
fn services(cc: &eframe::CreationContext<'_>) -> Services {
    // The app window outlives these services. Clone its parented builder per request so
    // filters and default names from an earlier chooser cannot carry into the next one.
    let dialog = rfd::AsyncFileDialog::new().set_parent(cc);
    Services {
        pick_file: Some(Box::new(move |request| {
            let dialog = dialog.clone();
            Box::pin(async move {
                let (filters, name) = match request {
                    FilePicker::Open { filters } => (filters, None),
                    FilePicker::Save { filters, name } => (filters, Some(name)),
                };
                let dialog = filters.iter().fold(dialog, |d, f| d.add_filter(f.name, f.extensions.as_slice()));
                let file = match name {
                    Some(name) => {
                        let path = std::path::Path::new(&name);
                        let dialog = match path.parent().filter(|p| !p.as_os_str().is_empty()) {
                            Some(dir) => dialog.set_directory(dir),
                            None => dialog,
                        };
                        dialog.set_file_name(path.file_name().and_then(|n| n.to_str()).unwrap_or(&name)).save_file().await
                    }
                    None => dialog.pick_file().await,
                };
                file.map(|f| f.path().to_string_lossy().into_owned())
            })
        })),
        // Beside the recovery folder in the per-user data folder.
        recent_path: fieldcraft_io::recovery::default_dir().and_then(|d| d.parent().map(|p| p.join("recent.json"))),
        prefs: fieldcraft_io::recovery::default_dir()
            .and_then(|d| d.parent().map(|p| fieldcraft_ui_egui::files::PrefsStore::file(p.join("prefs.json")))),
        open_url: Some(Box::new(open_url)),
        // A name in Japanese, Korean or Chinese is drawn with the installed fonts (#991).
        system_fonts: true,
        ..Default::default()
    }
}

/// Open a web link in the default browser, with the system's own opener: `open` (macOS),
/// `xdg-open` (Linux and the BSDs), `explorer` (Windows). The link is one argument, never
/// passed through a shell. Only https links are opened.
fn open_url(url: &str) -> Result<(), String> {
    if !url.starts_with("https://") {
        return Err(format!("not a web link: {}", url.chars().take(80).collect::<String>()));
    }
    let opener = if cfg!(target_os = "macos") {
        "open"
    } else if cfg!(windows) {
        "explorer"
    } else {
        "xdg-open"
    };
    let mut child = std::process::Command::new(opener).arg(url).spawn().map_err(|e| format!("{opener}: {e}"))?;
    // Reaped off the window thread; its exit status says nothing (`explorer` exits with 1 even
    // when it opened the link).
    std::thread::spawn(move || {
        let _ = child.wait();
    });
    Ok(())
}

/// Crash reports and the log file (docs/crash-reports.md): reports of earlier runs that crashed
/// come back, for the window to offer. Both live in the app's data folder (a temporary one in
/// runs driven by automation); `FIELDCRAFT_CRASH_DIR` moves the crash folder.
fn start_reporting() -> Vec<crash::Summary> {
    // First the crash reports: an unclean exit's report takes the dead run's lines from the log.
    let crashed = crash::default_dir().map(|dir| crash::install(dir, crash::Build::current())).unwrap_or_default();
    match fieldcraft_io::recovery::data_dir().map(|d| logfile::install(&d.join("logs"), log::LevelFilter::Info)) {
        Some(Ok(path)) => eprintln!("fieldcraft: log {}", path.display()),
        Some(Err(e)) => eprintln!("fieldcraft: no log file: {e}"),
        None => {}
    }
    let b = crash::Build::current();
    log::info!(
        "FieldCraft {} started ({}), crash reports in {}",
        b.version,
        b.version_line(),
        crash::default_dir().map(|d| d.display().to_string()).unwrap_or_default()
    );
    crashed
}

/// The adapter a window drawn at [`MSAA`] takes: the first by `power`'s order of hardware device
/// types whose window and depth formats take [`MSAA`] samples. OpenGL is left out, as SolidCraft's
/// egui-wgpu did before v0.52 (its multisampling is the driver's). None: [`main`] starts at 1x.
fn msaa_adapter(power: wgpu::PowerPreference, adapters: &[wgpu::Adapter], surface: Option<&wgpu::Surface<'_>>) -> Result<wgpu::Adapter, String> {
    use wgpu::DeviceType::{DiscreteGpu, IntegratedGpu, Other, VirtualGpu};
    crash::phase("adapter selection");
    let order = match power {
        wgpu::PowerPreference::LowPower => [IntegratedGpu, DiscreteGpu, VirtualGpu, Other],
        _ => [DiscreteGpu, IntegratedGpu, VirtualGpu, Other],
    };
    let samples = u32::from(MSAA);
    let multisamples = |a: &wgpu::Adapter| {
        // The formats egui-wgpu will draw the window and its depth in on this adapter.
        let colour = surface.map_or(Ok(wgpu::TextureFormat::Rgba8Unorm), |s| egui_wgpu::preferred_framebuffer_format(&s.get_capabilities(a).formats));
        let depth = egui_wgpu::depth_format_from_bits(DEPTH_BITS, 0);
        colour.is_ok_and(|c| std::iter::once(c).chain(depth).all(|f| a.get_texture_format_features(f).flags.sample_count_supported(samples)))
    };
    adapters
        .iter()
        .filter(|a| a.get_info().backend != wgpu::Backend::Gl && multisamples(a))
        .filter_map(|a| Some((order.iter().position(|t| *t == a.get_info().device_type)?, a)))
        .min_by_key(|(rank, _)| *rank)
        .map(|(_, a)| a.clone())
        .ok_or_else(|| format!("no hardware adapter draws the window at {MSAA}x"))
}

/// The renderer's line in the log and the crash journal.
fn renderer(info: &wgpu::AdapterInfo) -> String {
    format!("{:?} {} ({})", info.backend, info.name, info.driver)
}

/// Command-line options.
#[derive(Clone, Debug, Default, PartialEq)]
struct Args {
    /// The sample to open (`--sample [NAME]`).
    sample: Option<String>,
    control: Option<u16>,
    /// Files to open (models, designs, tagged meshes).
    files: Vec<String>,
}

/// What `--version` prints: the version the build was packaged as (a nightly's suffix included),
/// which the release packaging checks.
fn version_line() -> String {
    format!("fieldcraft {}", fieldcraft_ui_egui::VERSION)
}

fn parse_args(args: impl IntoIterator<Item = String>, env_port: Option<String>) -> Result<Option<Args>, String> {
    let mut out = Args { control: env_port.and_then(|p| p.trim().parse().ok()), ..Default::default() };
    let mut args = args.into_iter().peekable();
    while let Some(a) = args.next() {
        match a.as_str() {
            "--sample" => {
                // An optional sample name follows.
                let name = args.peek().filter(|a| fieldcraft_engine::sample::find(a).is_some()).cloned();
                if name.is_some() {
                    args.next();
                }
                out.sample = Some(name.unwrap_or_else(|| "parts".into()));
            }
            "--control" => {
                let port = args.next().ok_or("--control needs a port")?;
                out.control = Some(port.parse().map_err(|_| format!("--control: `{port}` is not a port number"))?);
            }
            "--version" | "-V" => {
                println!("{}", version_line());
                return Ok(None);
            }
            "--help" | "-h" => {
                println!("{USAGE}");
                return Ok(None);
            }
            other if other.starts_with('-') => return Err(format!("unknown argument `{other}`\n{USAGE}")),
            file => out.files.push(file.to_string()),
        }
    }
    Ok(Some(out))
}

fn main() -> eframe::Result {
    // What this binary was built from, for `app.version` and a solve's provenance.
    fieldcraft_engine::provenance::register(fieldcraft_engine::provenance::Build {
        commit: fieldcraft_build_info::COMMIT,
        modified: fieldcraft_build_info::modified(),
        target: fieldcraft_build_info::TARGET,
        profile: fieldcraft_build_info::PROFILE,
        rustc: fieldcraft_build_info::RUSTC,
    });
    // The lattice Boltzmann GPU backend, for `solve.fluid` with `backend: "gpu"`.
    fieldcraft_lbm_gpu::register();
    // The finite-volume GPU stepper, for `solve.fluid` on a finite-volume step.
    fieldcraft_fv_gpu::register();
    fieldcraft_mesh_gpu::register();
    // Pictures commands draw themselves (results.export.animation), with the viewport's pipeline.
    fieldcraft_ui_egui::register_picture_drawer();
    let args = match parse_args(std::env::args().skip(1), std::env::var("FIELDCRAFT_CONTROL_PORT").ok()) {
        Ok(Some(a)) => a,
        Ok(None) => return Ok(()),
        Err(e) => {
            eprintln!("fieldcraft: {e}");
            std::process::exit(2);
        }
    };
    if args.control.is_some() {
        // A run driven by automation keeps its autosaves (and recent files and preferences, which
        // live beside them), its crash reports and its log in a temporary folder, never the user's.
        fieldcraft_io::recovery::use_automation_dir();
    }
    let crashed = start_reporting();
    // A crash in native code (a graphics driver) says where it happened: the exception and the
    // module on Windows, and on every system the startup step the app was in.
    #[cfg(windows)]
    native_crash::install();
    crash::phase("window");
    match eframe::run_native("FieldCraft", options(MSAA), creator(args.clone(), crashed.clone(), MSAA)) {
        // No adapter draws the window at 4x: once, the same process starts it at 1x on whichever
        // adapter egui-wgpu picks, OpenGL and CPU renderers among them. eframe keeps its event
        // loop for a second `run_native` (`NativeOptions::run_and_return`, on by default).
        Err(eframe::Error::Wgpu(egui_wgpu::WgpuError::CustomNativeAdapterSelectionError(e))) => {
            log::warn!("graphics: {e}; starting at 1x");
            crash::phase("window (1x)");
            eframe::run_native("FieldCraft", options(1), creator(args, crashed, 1))
        }
        result => result,
    }
}

/// The window's options, drawn at `samples` per pixel: at [`MSAA`], on the adapter
/// [`msaa_adapter`] picks. The crash journal names the adapter and the device creation step, so a
/// crash inside the driver says where it happened (#299).
fn options(samples: u16) -> eframe::NativeOptions {
    let mut options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("FieldCraft")
            .with_app_id(APP_ID)
            .with_icon(app_icon())
            .with_inner_size(WINDOW_SIZE)
            .with_min_inner_size(MIN_WINDOW_SIZE)
            .with_drag_and_drop(true)
            // The app bar is the title bar (as in the other Craft apps): on macOS under the
            // traffic lights, elsewhere with its own caption buttons and resize zones.
            .with_decorations(!CUSTOM_TITLEBAR)
            .with_fullsize_content_view(true)
            .with_titlebar_shown(false)
            .with_title_shown(false),
        // The first window opens centred on the primary monitor, placed before it exists: the
        // system's own placement can put it past the work area (Windows cascades each new window,
        // and at 125 % a few cascades put the bottom of a 1400 × 900 window under the taskbar,
        // #632), and the fit above needs to know which monitor the window is on.
        centered: true,
        depth_buffer: DEPTH_BITS,
        multisampling: samples,
        // FieldCraft finds a missing character in the installed fonts itself (`system_fonts`), so
        // eframe's stand-in, which only logs, stays out.
        system_font_fallback: false,
        ..Default::default()
    };
    if let egui_wgpu::WgpuSetup::CreateNew(create) = &mut options.wgpu_options.wgpu_setup {
        if samples > 1 {
            let power = create.power_preference;
            create.native_adapter_selector = Some(std::sync::Arc::new(move |adapters, surface| msaa_adapter(power, adapters, surface)));
        }
        let device = create.device_descriptor.clone();
        create.device_descriptor = std::sync::Arc::new(move |adapter: &wgpu::Adapter| {
            crash::set_environment(&format!("Renderer: {}", renderer(&adapter.get_info())));
            crash::phase("device creation");
            device(adapter)
        });
    }
    options
}

/// The app, made once the window and its graphics device are up, its viewport drawn at `samples`.
fn creator(args: Args, crashed: Vec<crash::Summary>, samples: u16) -> eframe::AppCreator<'static> {
    Box::new(move |cc| {
        crash::phase("app setup");
        let mut session = Session::default();
        // The window's model: its commands go into the crash journal.
        session.crash_journal = crash::enabled();
        // Ordinary solver failures are recorded beside the crash reports (docs/crash-reports.md).
        session.solver_diagnostics = crash::enabled().then(crash::default_dir).flatten();
        let mut app = ModelApp::new(session).with_services(services(cc));
        // The workspace mode is asked once on a person's first start, never under automation.
        app.ask_workspace_mode = args.control.is_none();
        // Anonymous usage: asked once, recorded only when the user agreed (docs/privacy.md).
        let usage = match usage::host(args.control.is_some()) {
            Some(host) => {
                let recorder = host.recorder.clone();
                app = app.with_usage(host);
                recorder.and_then(usage::start)
            }
            None => None,
        };
        // Updates (docs/updates.md): checked at most daily when on, installed only on a click.
        fieldcraft_engine::enable_update_checks(true);
        // The 3Dconnexion driver profile that view.spacemouse.driver.status reads is the
        // installed one only here, and never in a run driven by automation (`--control`),
        // which keeps out of the user's saved state.
        if args.control.is_none() {
            fieldcraft_engine::use_installed_driver_folder();
        }
        app = app.with_updates(update::host(cc.egui_ctx.clone(), args.control.is_some()));
        // The 3D mouse (SpaceMouse), read directly over HID; nothing happens without one.
        app = app.with_spacemouse(&cc.egui_ctx);
        app.custom_titlebar = CUSTOM_TITLEBAR;
        app.integrated_titlebar = cfg!(target_os = "macos");
        if let Some(rs) = &cc.wgpu_render_state {
            // eframe made its render pass at the `multisampling` it was given.
            let samples = u32::from(samples);
            let line = format!("{}, MSAA {samples}x", renderer(&rs.adapter.get_info()));
            log::info!("graphics {line}");
            crash::set_environment(&format!("Renderer: {line}"));
            crash::phase("viewport pipelines (shader compile)");
            app.set_wgpu(rs, DEPTH_BITS, samples, &cc.egui_ctx);
            // The graphics driver is loaded now; it may have put its own exception filter
            // in front of ours.
            #[cfg(windows)]
            native_crash::reinstall();
        }
        // `kill` or Ctrl-C closes the window as Close does: autosaved, no crash (#248).
        let ctx = cc.egui_ctx.clone();
        if let Err(e) = terminate::watch(move || {
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            ctx.request_repaint();
        }) {
            log::warn!("termination signals: {e}");
        }
        if let Some(port) = args.control {
            app = app.with_control(control_server::start(port, cc.egui_ctx.clone()));
        }
        if let Some(name) = &args.sample {
            app.open_sample(name);
        }
        for f in &args.files {
            app.open_path(f);
        }
        app.launch_start();
        let autosaver = autosave::default_dir().and_then(|dir| {
            let listed = app.session.execute("file.recovery.list", &serde_json::json!({"dir": dir}));
            let recoverable = listed.ok().and_then(|v| v.as_array().map(Vec::len)).unwrap_or(0);
            if recoverable > 0 {
                app.set_status(format!("{recoverable} autosaved model(s) can be recovered: File › Recover…"), false);
            }
            Autosaver::new(&dir).map_err(|e| log::warn!("autosave unavailable: {e}")).ok()
        });
        app.announce_crashes(&crashed);
        #[cfg(target_os = "macos")]
        let menu = NativeMenu::new(&app, &cc.egui_ctx).map_err(|e| log::warn!("menu bar: {e}")).ok();
        // AppKit asks the key window which Edit entries are on: ours, or a file panel's name field.
        #[cfg(target_os = "macos")]
        winit::platform::macos::validate_edit_menus();
        crash::phase("first frame");
        Ok(Box::new(App {
            app,
            autosaver,
            autosaved_at: 0.0,
            told_loss: None,
            frames: 0,
            global_coords_ok: None,
            usage,
            #[cfg(target_os = "macos")]
            menu,
        }))
    })
}

#[cfg(test)]
mod tests {
    #[test]
    fn the_app_icon_decodes() {
        let icon = super::app_icon();
        assert_eq!((icon.width, icon.height), (256, 256));
        assert_eq!(icon.rgba.len(), 256 * 256 * 4);
        for (label, bytes) in [
            ("icon-windows.png", include_bytes!("../../../assets/app-icon/icon-windows.png").as_slice()),
            ("icon_128x128@2x.png", include_bytes!("../../../assets/app-icon/icon.iconset/icon_128x128@2x.png").as_slice()),
        ] {
            let decoded = eframe::icon_data::from_png_bytes(bytes).unwrap_or_else(|e| panic!("{label}: {e}"));
            assert_eq!((decoded.width, decoded.height), (256, 256), "{label}");
            assert_eq!(decoded.rgba.len(), 256 * 256 * 4, "{label}");
        }
    }

    use super::*;

    #[test]
    fn the_first_window_fits_the_work_area() {
        let fit = |w, h| fitted_window(egui::vec2(w, h)).map(|r| (r.min.x, r.min.y, r.width(), r.height()));
        // Large monitors keep the default size and the system's placement; an unknown monitor too.
        assert_eq!(fit(2560.0, 1440.0), None);
        assert_eq!(fit(1536.0, 1080.0), None);
        assert_eq!(fit(0.0, 0.0), None);
        assert_eq!(fit(f32::NAN, 900.0), None);
        // 3440 × 1440 at 150 % (#601): 2293 × 960 points, a 912-point work area. Restored at the
        // top, its bottom (880) stays above the taskbar wherever the cascade would have put it.
        assert_eq!(fit(2293.0, 960.0), Some((446.5, 0.0, 1400.0, 880.0)));
        // 1920 × 1080 at 150 % and at 125 %.
        assert_eq!(fit(1280.0, 720.0), Some((40.0, 0.0, 1200.0, 640.0)));
        assert_eq!(fit(1536.0, 864.0), Some((68.0, 0.0, 1400.0, 784.0)));
        // Too narrow only: still at the top.
        assert_eq!(fit(1440.0, 1100.0), Some((40.0, 0.0, 1360.0, 900.0)));
        // Never below the minimum size.
        assert_eq!(fit(800.0, 600.0), Some((0.0, 0.0, 960.0, 600.0)));
    }

    fn parse(a: &[&str], env: Option<&str>) -> Result<Option<Args>, String> {
        parse_args(a.iter().map(|s| s.to_string()), env.map(str::to_string))
    }

    #[test]
    fn arguments() {
        assert_eq!(parse(&[], None), Ok(Some(Args::default())));
        assert_eq!(
            parse(&["--sample", "--control", "7070"], None),
            Ok(Some(Args { sample: Some("parts".into()), control: Some(7070), files: vec![] }))
        );
        assert_eq!(parse(&[], Some("9000")), Ok(Some(Args { control: Some(9000), ..Default::default() })));
        assert_eq!(parse(&[], Some("nope")), Ok(Some(Args::default())));
        assert!(parse(&["--control"], None).is_err());
        assert!(parse(&["--control", "99999"], None).is_err());
        assert!(parse(&["--frobnicate"], None).is_err());
        assert_eq!(parse(&["--sample", "impact"], None).map(|a| a.and_then(|a| a.sample)), Ok(Some("impact".into())));
        let a = parse(&["--sample", "x.fieldcraft"], None).unwrap().unwrap();
        assert_eq!((a.sample.as_deref(), a.files), (Some("parts"), vec!["x.fieldcraft".to_string()]));
        assert_eq!(parse(&["a.fieldcraft", "--sample"], None).map(|a| a.map(|a| a.files)), Ok(Some(vec!["a.fieldcraft".to_string()])));
        assert_eq!(parse(&["--help"], None), Ok(None));
        assert_eq!(parse(&["--version"], None), Ok(None));
    }

    #[test]
    fn version_is_the_packaged_version() {
        // The version the build was given (release.yml's FIELDCRAFT_VERSION), written out here
        // rather than taken from the code under test.
        let packaged = match option_env!("FIELDCRAFT_VERSION") {
            Some(v) if !v.is_empty() => v,
            _ => env!("CARGO_PKG_VERSION"),
        };
        assert_eq!(version_line(), format!("fieldcraft {packaged}"));
    }

    #[test]
    fn panel_monitors_canonicalize_deterministically() {
        let raw = vec![
            fieldcraft_ui_egui::NativeMonitor {
                name: Some("BadNaN".into()),
                bounds: egui::Rect::from_min_size(egui::pos2(f32::NAN, 0.0), egui::vec2(1920.0, 1080.0)),
                scale: 1.0,
                primary: false,
            },
            fieldcraft_ui_egui::NativeMonitor {
                name: Some("BadScale".into()),
                bounds: egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(1920.0, 1080.0)),
                scale: 0.0,
                primary: false,
            },
            fieldcraft_ui_egui::NativeMonitor {
                name: Some("Right".into()),
                bounds: egui::Rect::from_min_size(egui::pos2(1920.0, 0.0), egui::vec2(2560.0, 1440.0)),
                scale: 1.0,
                primary: false,
            },
            fieldcraft_ui_egui::NativeMonitor {
                name: Some("Left".into()),
                bounds: egui::Rect::from_min_size(egui::pos2(-1920.0, 0.0), egui::vec2(1920.0, 1080.0)),
                scale: 1.0,
                primary: false,
            },
            fieldcraft_ui_egui::NativeMonitor {
                name: Some("Primary".into()),
                bounds: egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(1920.0, 1080.0)),
                scale: 1.0,
                primary: true,
            },
        ];
        let sorted = fieldcraft_ui_egui::canonicalize_monitors(raw);
        let names: Vec<_> = sorted.iter().map(|m| m.name.as_deref().unwrap_or("")).collect();
        assert_eq!(names, vec!["Primary", "Left", "Right"]);
    }
}
