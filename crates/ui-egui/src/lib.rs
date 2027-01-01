//! The FieldCraft egui front end.
//!
//! A thin shell over [`fieldcraft_engine::Session`]: panels read engine state and act through
//! commands ([`ModelApp::run`]); nothing here owns model data. The window follows the Craft
//! family's layout (SolidCraft, VectorCraft):
//!
//! - the title bar ([`appbar`]): the app, quick actions (File menu, save, undo, redo, Solve,
//!   search, theme, help) and the model's document tab;
//! - the ribbon ([`toolbar`]): the workspace switcher, its tabs, and panels of icon buttons whose
//!   labelled drop-downs list the whole catalogue (coming-soon entries greyed with their
//!   milestone);
//! - the browser on the left ([`browser`]): the model's geometry, mesh and definitions;
//! - the viewport ([`viewport`]) with its navigation bar, orientation gizmo and selection bar
//!   (picking faces, edges, vertices, bodies, nodes and elements: [`selection`]);
//! - the context cards on the right ([`context`]), only while there is context: the open command
//!   form, the results controls, the selected definition's properties;
//! - the command line and status ([`palette`]), and the journal timeline at the bottom
//!   ([`timeline`]). Every command is also one search away (S or Cmd/Ctrl+K).
//!
//! The control channel's requests are handled here ([`control`]); the desktop app owns the
//! socket. Structure and conventions follow SolidCraft's `crates/ui-egui` (MIT OR Apache-2.0),
//! see ATTRIBUTION.md.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]
// Slow work stays off the window thread (clippy.toml's `disallowed-methods`, #552); tests drive the
// session and wait for jobs directly.
#![cfg_attr(test, allow(clippy::disallowed_methods, clippy::disallowed_types))]

pub mod appbar;
pub mod browser;
pub mod capture;
pub mod components;
pub mod context;
pub mod control;
pub mod describe;
pub mod dock;
mod document;
pub mod elide;
mod external_results;
pub mod feature_graph;
pub mod fields;
pub mod files;
#[cfg(not(target_arch = "wasm32"))]
mod fonts;
pub mod form;
pub mod frame;
pub mod framing;
pub mod gpu;
pub mod i18n;
pub mod icons;
pub mod inbox;
pub mod links;
mod material_form;
pub mod menu;
mod mesh_on;
mod mesher_form;
mod message;
mod midsurface_form;
pub mod monitor;
pub mod navigation;
pub mod node_move;
pub mod orbit;
pub mod palette;
pub mod panels;
mod parts;
pub mod path_panel;
mod pick_form;
mod pictures;
pub mod privacy;
pub mod reply;
pub mod report;
pub mod results;
pub mod results_panel;
pub mod samples;
pub mod scene;
pub mod selection;
mod set_form;
pub mod settings;
mod settings_navigation;
pub mod shell;
#[cfg(not(target_arch = "wasm32"))]
pub mod spacemouse;
pub mod spacemouse_settings;
mod sparameters;
pub mod start;
pub mod status_bar;
pub mod study;
pub mod theme;
pub mod timeline;
pub mod titlebar;
pub mod toolbar;
pub mod updates;
pub mod viewport;
pub mod workspace_mode;

use std::hash::{Hash, Hasher};
use std::sync::Arc;
use std::sync::mpsc::Sender;

use fieldcraft_engine::catalogue::{self, Tab, Workspace};
use fieldcraft_engine::{EngineError, Session};
use fieldcraft_model::DisplaySystem;
use fieldcraft_render::glyphs::{self, Definition, Drawn, Glyphs};
use fieldcraft_render::{Aabb3, Camera, DisplayMesh, Scene, StandardView, Vec3};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::components::Tone;
pub use control::ControlRequest;
pub use files::{FilePicker, Filter, Services};
#[cfg(not(target_arch = "wasm32"))]
pub use panels::native::canonicalize_monitors;
pub use scene::Style;
#[cfg(not(target_arch = "wasm32"))]
pub use solidcraft_ui_kit::panel_runtime::NativeMonitor;

/// The viewport height symbols are sized for before the viewport is first drawn (points).
const DEFAULT_VIEW_HEIGHT: f64 = 800.0;

/// The version shown in Help, by `fieldcraft --version` and over the control channel: the one the
/// build was packaged as (a nightly's carries its suffix), [`fieldcraft_update::VERSION`].
pub const VERSION: &str = fieldcraft_update::VERSION;

/// View settings: what is shown and how, and which menu or search is open. `ui.set` changes any
/// of them by name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct UiState {
    pub style: Style,
    pub show_nodes: bool,
    /// The open design and imported surfaces.
    pub show_geometry: bool,
    /// Elements.
    pub show_mesh: bool,
    /// Boundary condition and load symbols.
    pub show_loads: bool,
    /// Reference point, coupling and rigid wall symbols.
    pub show_interactions: bool,
    /// The setup's symbols over a results plot (those of the step shown); off by default, so
    /// they do not cover the contours.
    pub result_symbols: bool,
    /// Markers at a contour's largest and smallest value.
    pub result_extremes: bool,
    /// The setup symbols' size on screen, in points (held to
    /// [`fieldcraft_render::glyphs::SIZE_RANGE`]).
    pub symbol_size: f64,
    pub perspective: bool,
    /// Whether the theme in use is dark, as the Appearance settings put it into effect each frame;
    /// setting it (the app bar's Light/Dark theme, `ui.set {dark}`) chooses Light or Dark there.
    pub dark: bool,
    /// The browser (left).
    pub show_tree: bool,
    /// The browser card's width in points ([`browser::width`] holds it to its range;
    /// remembered per user).
    pub browser_width: f32,
    /// The browser card folded to its header (remembered per user).
    pub browser_collapsed: bool,
    /// The browser card is translucent over the view (Settings › General › Window; remembered per
    /// user).
    pub browser_float: bool,
    /// The browser rows' eye beside the fold arrow instead of at the row's end (Settings ›
    /// Interface; remembered per user).
    pub browser_eye_left: bool,
    /// The journal timeline (History).
    pub show_timeline: bool,
    /// Where History docks, top or bottom (its grip moves it; remembered per user).
    pub history_dock: shell::HistoryDock,
    /// History open as the dock's second lane; folded, it is a pill on the Stages lane
    /// ([`dock`]; folded by default, remembered per user).
    pub history_open: bool,
    /// Where the results legend sits (the nearest corner and its distance; dragging the legend
    /// sets it; remembered per user).
    pub legend_anchor: shell::LegendAnchor,
    /// How much of the window is icons and how much is the agent.
    pub workspace_mode: shell::WorkspaceMode,
    /// The status bar along the window's bottom edge (Settings › General › Window; off by default,
    /// remembered per user).
    pub status_bar: bool,
    /// The mouse navigation preset ([`navigation::NAV_PRESETS`] id; remembered per user).
    pub nav_preset: String,
    /// The wheel zooms the other way (remembered per user).
    pub reverse_zoom: bool,
    /// The rest of the Navigation settings (Settings › Navigation; remembered per user), at the top
    /// level under SolidCraft's names, so `ui.set {"free_orbit": true}` reaches one.
    #[serde(flatten)]
    pub navigation: navigation::NavSettings,
    /// The workspace shown, and its toolbar tab.
    pub workspace: Workspace,
    pub tab: Tab,
    /// The command search (S, Cmd/Ctrl+K).
    pub palette: bool,
    /// The Study panel's chosen tab ([`study::shown_tab`] is the one shown).
    pub study_tab: study::Tab,
    /// The open menu: `file`, `help`, `workspace`, `view`, or a toolbar panel's drop-down as
    /// `<tab>/<panel>` (`mesh/Mesh`).
    pub menu: Option<String>,
}

impl Default for UiState {
    fn default() -> Self {
        UiState {
            style: Style::ShadedEdges,
            show_nodes: false,
            show_geometry: true,
            show_mesh: true,
            show_loads: true,
            show_interactions: true,
            result_symbols: false,
            result_extremes: true,
            symbol_size: glyphs::DEFAULT_SIZE,
            perspective: false,
            dark: true,
            show_tree: true,
            browser_width: browser::WIDTH,
            browser_collapsed: false,
            browser_float: false,
            browser_eye_left: false,
            show_timeline: true,
            history_dock: shell::HistoryDock::default(),
            history_open: false,
            legend_anchor: shell::LegendAnchor::default(),
            workspace_mode: shell::WorkspaceMode::default(),
            status_bar: false,
            nav_preset: navigation::DEFAULT_PRESET.into(),
            reverse_zoom: false,
            navigation: navigation::NavSettings::default(),
            workspace: Workspace::default(),
            tab: Tab::default(),
            palette: false,
            study_tab: study::Tab::default(),
            menu: None,
        }
    }
}

impl UiState {
    /// Show `tab`, on the current workspace when it has it, else on the first that does.
    pub fn select_tab(&mut self, tab: Tab) {
        self.tab = tab;
        self.enter(Workspace::showing(tab, self.workspace));
    }

    /// Show workspace `w` on its first tab.
    pub fn select_workspace(&mut self, w: Workspace) {
        self.enter(w);
        self.tab = w.tabs().first().copied().unwrap_or(Tab::Tools);
    }

    /// Show workspace `w`; entering Results turns Study to its Results tab, staying there keeps
    /// the tab chosen.
    fn enter(&mut self, w: Workspace) {
        if w == Workspace::Results && self.workspace != w {
            self.study_tab = study::Tab::Results;
        }
        self.workspace = w;
    }

    /// What the viewport shows.
    pub fn show(&self) -> scene::Show {
        scene::Show {
            geometry: self.show_geometry,
            mesh: self.show_mesh,
            nodes: self.show_nodes,
            loads: self.show_loads,
            interactions: self.show_interactions,
        }
    }
}

/// A camera move a drag makes (a button's binding, or the navigation bar's camera modes).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum NavMode {
    Orbit,
    Pan,
    Zoom,
}

/// The navigation bar's mode: what a plain left drag in the viewport does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum BarMode {
    /// A click picks and a drag draws a selection box; the other buttons move the camera.
    #[default]
    Select,
    Orbit,
    Pan,
    Zoom,
}

impl BarMode {
    /// The camera move a plain left drag makes in this mode; `None` in Select.
    pub fn camera(self) -> Option<NavMode> {
        match self {
            BarMode::Select => None,
            BarMode::Orbit => Some(NavMode::Orbit),
            BarMode::Pan => Some(NavMode::Pan),
            BarMode::Zoom => Some(NavMode::Zoom),
        }
    }
}

/// The parameter form a command opens when started from the Commands panel.
#[derive(Clone, Debug, PartialEq)]
pub struct ParamsDialog {
    pub command: &'static str,
    /// The ribbon entry that opened it (a variant's own id, not its command's): the one button
    /// the ribbon highlights; `None` when opened otherwise, the command's own entry then.
    pub entry: Option<&'static str>,
    /// The parameters (a JSON object the form's fields edit; never shown as text).
    pub text: String,
    pub error: Option<String>,
    /// The command refused one parameter: its path and the problem phrased for the form, shown
    /// beside its field.
    pub refused: Option<(String, String)>,
    /// The paths of the fields edited: their problems show; the others wait for OK.
    pub touched: std::collections::BTreeSet<String>,
    /// OK was tried with something missing: every problem shows.
    pub attempted: bool,
    /// Which opening of a form this is (counts up): a form opened over another one, even of the
    /// same command, gets fresh widget ids, so nothing typed into the one it replaces carries over.
    pub opening: u64,
    /// Opened from another form's "Create …" button: the form to go back to.
    pub back: Option<Box<Back>>,
    /// The set Use selection made of the selection (`model.set.create`'s parameters): created on
    /// OK when the form still names it, so Cancel leaves the model as it was.
    pub pending_set: Option<Value>,
    /// The parameter the picks last filled and what they put in it (an extrusion's faces, a set
    /// target): clearing the picks takes it out while the form still holds it.
    pub picked_into: Option<(&'static str, Value)>,
    /// The set Use selection put in the form (made or found), the selection generation it was
    /// taken from and the picks' set definition: OK clears the picks only while the form still
    /// names it, they have not changed since, and the set still holds them (#1590).
    pub picked_set: Option<(String, u64, Value)>,
    /// [`Self::picked_set`] as OK submitted the form, when its command takes those picks as its
    /// region ([`ModelApp::note_spent_picks`]): what a command run as a background job spends,
    /// whatever the open form picks while it runs (#1590).
    pub spent_picks: Option<(String, u64, Value)>,
    /// The selection generation the form's picks were last taken from ([`ModelApp::follow_form_picks`]);
    /// `None` until the form has looked at the selection.
    pub picks_seen: Option<u64>,
    /// When editing a History step in place: its 0-based journal index (`edit.journal.step`).
    pub edit_index: Option<usize>,
    /// Session revision captured when the edit form opened, to reject stale submissions.
    pub edit_revision: Option<u64>,
    /// Display units label captured when the edit form opened, to prevent unit-mismatch replay.
    pub edit_units: Option<String>,
    /// The parameters the form was last drawn with, and why its fields kept Run greyed then
    /// (`None`: ready): what [`ModelApp::run_waits`] reads beside the live job state.
    pub drawn: Option<(String, Option<String>)>,
    /// A section form: what its Kind was last fitted to ([`ModelApp::follow_section_kind`]).
    pub fitted: Option<Fitted>,
}

/// What a section form's Kind was last fitted to: the parameters, the session revision, the set
/// Use selection is to make, and the region.
#[derive(Clone, Debug, PartialEq)]
pub struct Fitted {
    pub text: String,
    pub revision: u64,
    pub pending: Option<Value>,
    pub region: Option<fieldcraft_model::Set>,
}

/// What a command that cannot run yet misses, in a sentence: `XY Plot cannot run yet: it needs a
/// solved step.`
pub(crate) fn refusal_text(u: &fieldcraft_engine::requirement::Unavailable) -> String {
    let needs: Vec<&str> = u.missing.iter().map(|fieldcraft_engine::requirement::Missing(r)| r.what()).collect();
    format!("{} cannot run yet: it needs {}.", command_label(u.command), needs.join(", "))
}

/// A command that failed: its message, and the parameter it refused (path, form message).
struct Failure {
    message: String,
    refused: Option<(String, String)>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Invocation {
    Direct,
    Form,
    Once,
}

/// The form another form was opened over (a "Create …" button, a mesher's "Change in Seed ›"),
/// and, for a "Create …", where the item made goes in it.
#[derive(Clone, Debug, PartialEq)]
pub struct Back {
    pub dialog: ParamsDialog,
    pub fill: Option<Fill>,
}

/// Where the item a "Create …" form makes goes in the form it came from.
#[derive(Clone, Debug, PartialEq)]
pub struct Fill {
    pub collection: fieldcraft_engine::schema::Collection,
    /// The reference field's path in its parameters (`a/b`).
    pub path: String,
    /// The collection's names before: the one added is the new item.
    pub before: Vec<String>,
}

/// A status bar message.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Status {
    pub text: String,
    pub error: bool,
    /// A command that succeeded but whose result needs a look (invalid, open, stopped early): it
    /// stays until closed, as an error does.
    pub warning: bool,
    /// The Study feed entry it is the line of: the Activity card shows it, so its toast does not.
    #[serde(skip)]
    pub feed: Option<u64>,
    /// The app time (seconds) it was set at: an information toast goes after a while.
    #[serde(skip)]
    pub at: f64,
}

/// Selection by picking in the viewport ([`selection`]): the filter, what is selected and what
/// is under the pointer, and what they are drawn with.
#[derive(Default)]
pub struct PickState {
    pub filter: selection::Filter,
    pub selection: selection::Selection,
    /// What a click would pick under the pointer.
    pub hover: Option<selection::Item>,
    /// What was last clicked in the view, and where on the part ([`ModelApp::part_point`]).
    clicked: Option<(selection::Item, Vec3)>,
    /// The faces of the feature whose row in the Feature Graph is under the pointer.
    feature_hover: Vec<selection::Item>,
    /// How picks are made and what narrows them (the set form's selector and the Select bar).
    pub tool: selection::tools::Tool,
    /// The box being dragged (window points).
    pub dragging: Option<(egui::Pos2, egui::Pos2)>,
    /// Where the pointer was when the hover was worked out (window points).
    pub hover_at: Option<egui::Pos2>,
    /// The hover is a body whose row in a command form is under the pointer, not the viewport's.
    pub form_hover: bool,
    /// Bumped whenever the selection changes, and whenever the hover does.
    generation: u64,
    hover_generation: u64,
    /// The geometry tags behind the drawn mesh and the model revision they were read at.
    index: (Option<u64>, Arc<selection::Index>),
    /// The names of the drawn geometry surfaces, in the order they were added to the display.
    names: Vec<selection::BodyNames>,
    /// The selection's highlight and what it was built for (kept while only the hover changes).
    selected_overlay: (Option<u64>, Arc<Scene>),
    /// The filter an open form switched to: the form's opening, the filter it set and the one
    /// to restore when it closes.
    form_filter: Option<(u64, selection::Filter, selection::Filter)>,
    /// The highlight overlay (the selection's and the hover's) and what it was built for.
    overlay: (Option<u64>, Arc<Scene>),
    /// What the hover was last worked out for: the pointer, the camera, the scene, the filter
    /// and the viewport.
    pub(crate) hover_key: Option<(Option<egui::Pos2>, Camera, u64, selection::Filter, Option<egui::Rect>)>,
    /// The model revision the selection's mesh labels were last checked at.
    checked: Option<u64>,
}

/// A drag moving the camera: its button, what it does, chosen as it starts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Drag {
    pub button: navigation::NavButton,
    /// What the drag does (`None`: nothing to the camera).
    pub mode: Option<NavMode>,
    /// A left drag started on the model (a Ctrl + left drag from empty space orbits).
    pub on_model: bool,
    /// The point an orbit turns about, drawn as a marker while orbiting (`None`: the target).
    pub pivot: Option<Vec3>,
    /// The point this drag orbits about whenever it orbits, chosen where it started, so an orbit
    /// resumed after the keys made it pan turns about the same point (`None`: the target).
    pub about: Option<Vec3>,
    /// The orbit takes the other orbit style (its free-orbit key was held).
    pub flip: bool,
    /// The orbit rolls the view instead (its Roll key was held).
    pub roll: bool,
}

/// The viewport's renderer state.
#[derive(Default)]
pub struct Viewport {
    /// Where the viewport was drawn last frame (points).
    pub rect: Option<egui::Rect>,
    /// The GPU target when drawing with wgpu; `None` draws on the CPU.
    pub gpu: Option<gpu::GpuTarget>,
    pub slot: gpu::SceneSlot,
    /// The scene key last handed to the GPU.
    pub uploaded: Option<u64>,
    /// The selection highlight for the GPU, and the overlay key last handed to it.
    pub overlay_slot: gpu::SceneSlot,
    pub overlay_uploaded: Option<u64>,
    /// The setup's symbols for the GPU, and the symbols key last handed to it.
    pub symbols_slot: gpu::SceneSlot,
    pub symbols_uploaded: Option<u64>,
    /// CPU fallback: the texture and what it shows (scene, symbols and overlay keys, camera,
    /// size).
    cpu: Option<(egui::TextureHandle, (u64, u64, u64), Camera, [usize; 2])>,
    /// CPU fallback: the scene key the renderer last refused.
    cpu_failed: Option<u64>,
    /// GPU errors reported by the device (see [`gpu::GpuErrors`]), shown in the status bar.
    pub gpu_errors: gpu::GpuErrors,
    /// The loss of the window's device, until the host takes it ([`ModelApp::take_graphics_loss`]).
    pub gpu_lost: gpu::GpuErrors,
    /// The overlays drawn over the viewport last frame (legend, selection bar, gizmo, navigation
    /// bar, the shell's cards): a fit leaves them free ([`framing::free_part`]).
    pub overlays: Vec<egui::Rect>,
    /// Frames left in which the model is framed again if part of it is out of the free part
    /// ([`framing::RECHECK_FRAMES`]).
    pub recheck: u8,
    /// The part of the view clear of the cards last frame ([`viewport::beside_card`]).
    pub content: Option<egui::Rect>,
    /// The drag moving the camera, chosen when it starts.
    pub drag: Option<Drag>,
    /// A button the preset chords with joined the middle one in this press: until every button is
    /// up, letting one go is no click.
    pub chorded: bool,
    /// The middle button's present press began over the view.
    pub middle_here: bool,
    /// The point a middle click brought to the middle of the view, which orbits turn about until
    /// the view is framed again ([`navigation::NavPreset::middle_click_centres`]).
    pub centred: Option<Vec3>,
    /// The point a trackpad or buttonless orbit turns about, chosen as the gesture begins and kept
    /// while it goes on (`Some(None)`: the camera's target).
    pub gesture_pivot: Option<Option<Vec3>>,
    /// A two-finger scroll is orbiting: its point stays while the scroll goes on, through frames
    /// with no scroll, until the pointer moves, a button goes down or the keys stop it orbiting.
    pub scroll_orbiting: bool,
    /// The point the view orbits about this frame, drawn as a marker (`None`: not orbiting, or
    /// about the view's centre).
    pub marker: Option<Vec3>,
    /// The item the open context menu was opened on (a datum or a partition), if any.
    pub menu_target: Option<menu::Target>,
    /// The point on the part the viewport's context menu was opened on ([`ModelApp::part_point`]).
    pub menu_point: Option<Vec3>,
}

/// The XY plot in the results panel (results.xy): the quantity picked, the node it is read at,
/// and the series the command replied with for `key` (step, result identity, `y`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct XyPlot {
    /// `results.xy`'s `y`; a nodal field's `node` is filled from [`XyPlot::node`].
    pub y: Option<Value>,
    /// `results.xy`'s `x` when it is a travel (`None`: the step's own axis).
    pub x: Option<Value>,
    pub node: Option<u32>,
    pub key: Option<(String, usize, Value)>,
    pub series: Option<Value>,
}

/// A probed node: its values as (what, value) rows and as lines of text, for the step, mode
/// and frame they were read from.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Probe {
    pub node: u32,
    pub step: String,
    pub mode: usize,
    /// The explicit field frame (`None`: the last).
    pub frame: Option<usize>,
    pub rows: Vec<(String, String)>,
    pub lines: Vec<String>,
}

impl Probe {
    /// Whether it belongs to `plot`: read on its step, mode and frame.
    pub fn shows_on(&self, plot: &results::Plot) -> bool {
        self.step == plot.view.step && self.mode == plot.pick.mode && self.frame == plot.pick.frame
    }
}

/// What a results plot was built for.
#[derive(Clone, Debug, PartialEq)]
struct PlotKey {
    revision: u64,
    /// The result's identity: every solve stores a new one.
    result: usize,
    current: bool,
    view: fieldcraft_engine::results::ResultsView,
    /// The mode and field frame drawn (an animated explicit step changes frames).
    pick: fieldcraft_engine::results::Pick,
    frame: Option<u64>,
    /// The display units its numbers (legend, scale) are in.
    units: String,
    /// Its fatigue field is still to be calculated, in the background.
    waiting: bool,
}

/// A datum form's datum and what it was worked out for (revision, command, form text).
type DatumPreview = (Option<(u64, &'static str, String)>, Option<fieldcraft_model::Datum>);
/// What the open Section View form's picks place ([`ModelApp::section_preview`]).
#[derive(Default)]
struct SectionPreview {
    /// The revision, the form's opening, its text and the input units this is for.
    key: Option<(u64, u64, String, DisplaySystem)>,
    /// The plane, or the last one the picks of this opening placed.
    plane: Option<fieldcraft_render::section::Plane>,
    /// Why the picks place none now.
    why: Option<String>,
    /// A selection the form holding picks could not take: the form's opening and text and the selection's
    /// generation it was refused at, and why.
    refused: Option<(u64, String, u64, String)>,
}
/// The nodes the open Merge Nodes form would merge (both of each pair), and the revision and form
/// text they are for.
type MergePreview = (Option<(u64, String)>, Arc<Vec<u32>>);
/// The open Relax Nodes form's preview, by model revision and form text.
type RelaxPreview = (Option<(u64, String)>, Option<Arc<fieldcraft_engine::cmd::RelaxPreview>>);
/// The open mesher form's automatic size (SI, smallest and largest over its bodies), by model
/// revision, command and form text.
type AutoSize = (Option<(u64, &'static str, String)>, Option<(f64, f64)>);
/// How opaque the Hex form's source and target faces are over the model: the accent reads, the
/// model's edges show through.
const LIT_ALPHA: f64 = 0.45;
/// What `mesh.hex.detect` replied for the open Hex form, by model revision, display units and
/// the query ([`mesher_form::detect_params`]).
type HexDetect = (Option<(u64, String, String)>, Option<Arc<mesher_form::Detected>>);
/// The Midsurface form's proposal and what it was asked for: (revision, display units, query).
type MidPropose = (Option<(u64, String, String)>, Option<Arc<midsurface_form::Proposed>>);

/// A mark of the open Hex form drawn in screen space over the view (`viewport::hex_marks`): the
/// arrowhead at `to`, pointing from `from` (the last stretch of the line from the source to the
/// target), and its `label` at the line's `middle`.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct HexMark {
    pub from: Vec3,
    pub to: Vec3,
    pub middle: Vec3,
    pub label: String,
}

/// The point halfway along `path` by its length.
fn polyline_middle(path: &[Vec3]) -> Option<Vec3> {
    let half = 0.5 * path.windows(2).map(|w| w.first().zip(w.last()).map_or(0.0, |(a, b)| a.dist(*b))).sum::<f64>();
    let mut gone = 0.0;
    for w in path.windows(2) {
        let (Some(&a), Some(&b)) = (w.first(), w.last()) else { continue };
        let l = a.dist(b);
        if gone + l >= half && l > 0.0 {
            return Some(a + (b - a) * ((half - gone) / l));
        }
        gone += l;
    }
    path.first().copied()
}
/// The drawn design faces in words, and the display build they are of.
type FaceWordsCache = (Option<u64>, Arc<mesher_form::FaceWords>);
/// The open Solve Fluid form's memory estimate in a line and why the run would be refused (or
/// why there is no estimate), by model revision and form text.
type FluidNote = (Option<(u64, String)>, Option<(String, Option<String>)>);

/// A screenshot asked for over the control channel.
struct Shot {
    path: Option<String>,
    reply: Sender<Value>,
    /// Frames waited so far: the request's own changes get drawn before the picture is taken.
    frames: u32,
    /// Where the presented frame arrives, once it is asked for.
    image: Option<inbox::Inbox<std::sync::Arc<egui::ColorImage>>>,
    /// App time after which the request is answered with an error.
    deadline: f64,
}

pub struct ModelApp {
    pub session: Session,
    pub ui: UiState,
    pub cam: Camera,
    pub status: Option<Status>,
    /// The commands run, for the Study panel's Activity.
    pub feed: study::Feed,
    /// The model check's findings for the Study panel's Checks, with the model revision they are of.
    study_checks: (Option<u64>, Arc<Vec<fieldcraft_model::Diagnostic>>),
    /// The browser's and Study's heights for what they drew last frame: their cards follow them.
    panel_extents: panels::content::Extents,
    pub dialog: Option<ParamsDialog>,
    /// The datum the open form defines, and the revision, command and form text it is for.
    preview: std::cell::RefCell<DatumPreview>,
    section_preview: std::cell::RefCell<SectionPreview>,
    merge_preview: std::cell::RefCell<MergePreview>,
    relax_preview: std::cell::RefCell<RelaxPreview>,
    face_words: std::cell::RefCell<FaceWordsCache>,
    /// The Hex form's active pick box, chosen for one opening and method, and why the last pick
    /// aimed at it was refused, with the selection generation refused: (opening, method, slot,
    /// refusal).
    hex_slot: Option<(u64, String, selection::Slot, Option<(u64, String)>)>,
    hex_detect: HexDetect,
    mid_propose: MidPropose,
    /// The open Hex form's marks drawn in screen space, made with the overlay ([`HexMark`]).
    pub(crate) hex_marks: Vec<HexMark>,
    auto_size: std::cell::RefCell<AutoSize>,
    fluid_note: std::cell::RefCell<FluidNote>,
    /// The open Move Nodes form's move, worked out for the view ([`node_move`]).
    node_move: std::cell::RefCell<node_move::Cache>,
    /// The Move Nodes drag in progress.
    pub node_drag: Option<node_move::Drag>,
    /// Forms opened so far (numbers each [`ParamsDialog::opening`]).
    forms_opened: u64,
    pub viewport: Viewport,
    /// Where the cards over the viewport were drawn this frame ([`shell`]).
    pub shell: shell::State,
    /// Shared Craft-family panel layout/host runtime (`panel_runtime`).
    pub(crate) panels: Option<panels::PanelHost>,
    /// The toolbar's buttons drawn last frame, by catalogue id (for the control channel).
    pub toolbar_rects: Vec<(&'static str, egui::Rect, toolbar::Fit)>,
    /// The GPU adapter, for the status bar and diagnostics.
    pub gpu_info: Option<String>,
    /// Draws `ui.render`'s pictures on the window's device with the viewport's pipelines; the
    /// CPU rasterizer draws them without it (no GPU, the browser, or a failed set-up, kept in
    /// [`App::render_png`]'s report).
    #[cfg(not(target_arch = "wasm32"))]
    capturer: Result<Option<fieldcraft_gpu::capture::Capturer>, String>,
    /// Bumped whenever the model may have changed.
    revision: u64,
    display: (Option<u64>, DisplayMesh),
    /// The analysis setup's symbols, built with the display data.
    glyphs: Glyphs,
    /// The results plot and what it was built for.
    plot: (Option<PlotKey>, Option<Arc<results::Plot>>),
    /// The node probed last (a click on a results plot).
    pub probe: Option<Probe>,
    /// The display units the probe, the reaction sums and the XY series were read in.
    shown_units: String,
    /// The reaction sums asked for last in the results panel.
    pub reactions: Option<Value>,
    /// The finite-volume forces asked for last, with the step they are for (`None` reply: the read failed).
    pub fluid_forces: Option<(String, Option<Value>)>,
    /// The XY plot, while it is open in the results panel.
    pub xy: Option<XyPlot>,
    /// Reference-coordinate path editor; numerical samples remain engine session state.
    pub path_editor: Option<path_panel::Editor>,
    /// The last command reply with more to it than its status line, shown in the context panel.
    pub reply: Option<reply::Reply>,
    /// The Feature Graph rows opened to their details: (body, feature id).
    pub features_open: std::collections::BTreeSet<(String, u64)>,
    /// Whether results were shown last frame (the Results tab comes up when they appear).
    results_shown: bool,
    /// Whether a fluid solve's monitor was live last frame (the Results tab, which draws it, comes up when it starts).
    monitor_shown: bool,
    external_fit: Option<(u64, usize, u64, Option<String>)>,
    external_bounds: Aabb3,
    external_clock: Option<(u64, f64, usize)>,
    external_display_error: Option<String>,
    /// The step and mode shown last ([`fieldcraft_engine::results::ResultsView`]): another one
    /// is framed if part of it is out of view.
    shape_shown: Option<(String, usize)>,
    /// The framing the viewport does when it next draws ([`framing::Reframe`]).
    reframe: Option<framing::Reframe>,
    /// Where the open Line Mesh form's sketch curves are drawn, and the selection they were drawn
    /// for ([`line_selection`], hashed): framed with the model while the form is open, so a design
    /// of sketches alone can be fitted before it is meshed.
    line_preview: (u64, Aabb3),
    /// The session's camera requests seen ([`Session::camera_requests`]: a saved view shown).
    camera_seen: u64,
    /// The open document ([`Session::opened`]) the view was framed for.
    framed_document: Option<u64>,
    /// Tessellated design bodies with their names, kept while the same design is open.
    bodies: (Option<Arc<fieldcraft_geometry::Design>>, BodyMeshes),
    /// The display data a finished job built for the session it brought, adopted by the next
    /// [`Self::display`]; any later change to the model drops it.
    prebuilt: Option<Prebuilt>,
    /// The frame-independent part of the results plot (scale, contour) and what it was built for.
    prepared: (Option<PlotKey>, results::Prepared),
    /// What the live preview derives from the running solve's record, once per preview revision ([`monitor`]).
    preview_cache: monitor::PreviewCache,
    /// The built scene, its key and the box around its datums (they reach beyond the model).
    scene: (Option<u64>, Scene, Aabb3),
    /// The symbol layer, with its cache key and what it drew.
    symbols: (Option<u64>, Scene, Drawn),
    /// The symbols of the step a results plot shows, and the model revision and step they are of.
    step_glyphs: (Option<(u64, String)>, Glyphs),
    /// Whether the theme last put into effect is dark: what [`UiState::dark`] was set to. A
    /// change of `ui.dark` from it (the app bar's Light/Dark theme, `ui.set {dark}`) is a theme
    /// choice, kept in the Appearance settings at the next frame.
    shown_dark: bool,
    /// Whether the operating system is dark, as the window last said (the Day and Night themes).
    pub(crate) system_dark: bool,
    /// The Appearance settings in effect (Settings › Appearance); `prefs` holds them as last
    /// saved.
    pub(crate) appearance: solidcraft_ui_kit::prefs_appearance::AppearanceSettings,
    /// A pointer button was held at this frame's start: a change of the Appearance settings is
    /// kept in the preferences once it is let go, not at each frame of a drag (a scale slider).
    pointer_held: bool,
    /// Input injected by the control channel, fed to egui one pointer event per frame.
    pub synthetic: Vec<egui::Event>,
    /// Passes since the window last laid itself out: a pass of logic alone (a hidden or covered
    /// window) counts, [`ModelApp::ui`] resets it.
    pub(crate) passes_undrawn: u32,
    synthetic_mods: egui::Modifiers,
    /// The primary button went down with Control on macOS: until it comes up, it is the secondary
    /// button ([`ModelApp::control_click_is_secondary`]).
    control_secondary: bool,
    /// This frame's input holds events the control channel injected: what they click opens no
    /// browser ([`ModelApp::open_link`]).
    driven: bool,
    /// Files dropped on the window by the control channel (`ui.drop`): the next frame takes them
    /// with the window system's drops.
    pub synthetic_drops: Vec<String>,
    control_rx: Option<inbox::Inbox<ControlRequest>>,
    shots: Vec<Shot>,
    /// The offscreen context `ui.capture` draws the window with (made on first use).
    offscreen: Option<Box<capture::Offscreen>>,
    /// The app time (seconds) of the current frame.
    pub now: f64,
    pub quit_requested: bool,
    /// Host services: native file pickers, the recent-files file.
    pub services: files::Services,
    picker: Option<files::PendingPicker>,
    /// Recently opened and saved files.
    pub recent: files::Recent,
    /// The start page ([`start`]): whether it is up and what it stands over.
    pub start_page: start::StartPage,
    /// The user's preferences as last saved.
    prefs: files::Prefs,
    /// Backoff state when saving preferences transiently fails.
    prefs_retry: Option<PrefsRetry>,
    /// The host's go-ahead to share usage, when this run may ([`privacy`]).
    usage: Option<privacy::UsageHost>,
    /// The consent question was asked in this run.
    consent_asked: bool,
    /// The host asks the first start's workspace mode question (the desktop app; never tests or
    /// scripts).
    pub ask_workspace_mode: bool,
    /// The user chose [`UiState::workspace_mode`] (the first start's question, Settings): the
    /// preferences save it, and the first start does not ask again.
    workspace_mode_chosen: bool,
    /// Settings (the kit's Preferences window, [`settings`]): open, the page shown, its search and
    /// the snapshot Cancel puts back.
    pub(crate) settings: solidcraft_ui_kit::prefs_window::State<settings::Snapshot>,
    pub(crate) settings_edited: settings::Edited,
    /// Checking for and installing updates, when this run may ([`updates`]).
    updates: Option<updates::State>,
    /// The web app: a new deployment is out, and this reloads the page into it.
    reload: Option<Box<dyn Fn()>>,
    /// The setup progress the browser marks, and what it was worked out for.
    setup: (Option<(u64, u64, bool, bool)>, std::sync::Arc<Vec<fieldcraft_engine::progress::StageState>>),
    /// The file opening in the background, and files waiting to open after it.
    pub loading: Option<files::Loading>,
    /// The last command refused for what the model misses, listed in the context panel until
    /// it can run or is dismissed.
    pub refused: Option<fieldcraft_engine::requirement::Unavailable>,
    /// Jobs started over the control channel (numbers each).
    pub jobs: u64,
    pub queued: std::collections::VecDeque<String>,
    /// The question the window is asking (unsaved changes, recover).
    pub prompt: Option<files::Prompt>,
    /// Help › Report a Bug's form, while open ([`files::Prompt::ReportBug`]).
    pub report: Option<report::ReportForm>,
    /// The last error the status bar showed (what Report a Bug starts from).
    pub last_error: Option<String>,
    /// Why the window draws no more, once its graphics device is lost (`ui.inspect`).
    pub graphics_lost: Option<String>,
    /// A design opened over a model of another part, waiting for [`files::Prompt::Design`]'s answer.
    pub held: Option<files::Opened>,
    /// An imported deck's document identity: unsaved model data has no command history.
    imported_document: Option<u64>,
    /// The window draws its own title bar and caption buttons (Windows, Linux).
    pub custom_titlebar: bool,
    /// The title bar runs under the macOS traffic lights.
    pub integrated_titlebar: bool,
    /// The command search's query.
    pub palette_text: String,
    /// The ribbon's closed search field was clicked: the search opens at the start of the next
    /// frame. Opened in the same frame, the kit's one search editor would be drawn twice, in the
    /// ribbon and in the popup, on two layers, which egui refuses (a debug assertion).
    search_opening: bool,
    /// Browser sections that are unfolded.
    pub tree_open: std::collections::BTreeSet<String>,
    /// The History runs shown one command at a time (their first journal position).
    pub timeline_open: std::collections::BTreeSet<usize>,
    /// The last single-click History roll, so click 2 of a double-click restores it before editing.
    pub(crate) last_timeline_roll: Option<timeline::RecentRoll>,
    /// The open right-click menu on a History step chip.
    pub(crate) timeline_menu: Option<timeline::StepMenu>,
    /// The definition selected in the browser: (kind, name), its properties on the right.
    pub selected: Option<(browser::Def, String)>,
    /// The edge seed selected in the browser (by its edge), its properties on the right; never
    /// together with [`ModelApp::selected`].
    pub selected_seed: Option<fieldcraft_model::GeometryRef>,
    /// The Mesh node is selected in the browser: how the current mesh was made shows on the
    /// right ([`ModelApp::mesh_history`]); never together with a definition or a seed.
    pub selected_mesh: bool,
    /// What is picked in the viewport.
    pub pick: PickState,
    /// Set while [`ModelApp::capture`] draws the window offscreen: no pointer there is the
    /// user's, so the hover stays as it is.
    capturing: bool,
    /// Set while [`ModelApp::capture_clean`] draws: the viewport and the results legend alone, with no cards, bars or toasts.
    clean: bool,
    /// What a left drag in the viewport does.
    pub nav: BarMode,
    /// Where the window's regions were drawn last frame (`ui.inspect`'s `layout`).
    pub layout: std::collections::BTreeMap<&'static str, egui::Rect>,
    /// The toolbar's panel labels drawn last frame, by `<tab>/<panel>`.
    pub panel_rects: Vec<(String, egui::Rect)>,
    /// The timeline's items and the journal state they were built for.
    timeline: Option<((u64, usize, (usize, usize)), std::sync::Arc<Vec<timeline::Item>>)>,
    /// The browser's mesh rows, grouped by body and cached by model revision.
    mesh_rows: (Option<u64>, Arc<[browser::MeshRow]>),
    /// The selected definition's property rows and what they were read for.
    /// The selected definition's rows, by (revision, display units, kind, name).
    properties: Option<((u64, String, browser::Def, String), std::sync::Arc<Vec<(String, String)>>)>,
    /// [`ModelApp::mesh_history`] with each command's rows, by model revision.
    mesh_made: Option<((u64, String), std::sync::Arc<Vec<(String, Value, Vec<(String, String)>)>>)>,
    /// The search's query and its results.
    search: Option<(String, std::sync::Arc<Vec<palette::Hit>>)>,
    /// The 3D mouse, when the desktop app reads one ([`ModelApp::with_spacemouse`]).
    #[cfg(not(target_arch = "wasm32"))]
    spacemouse: Option<spacemouse::Nav>,
    /// 3D mouse settings changed while a slider is dragged, not written to the preferences file
    /// yet ([`ModelApp::settle_spacemouse_prefs`]).
    spacemouse_unsaved: bool,
    /// After a failed write of the 3D mouse settings: the failures in a row and when the page may
    /// try again on its own ([`ModelApp::settle_spacemouse_prefs_soon`]); Apply and OK try at once.
    spacemouse_retry: Option<(u32, web_time::Instant)>,
}

struct PrefsRetry {
    next_attempt: web_time::Instant,
    failures: u32,
}

pub(crate) fn prefs_retry_backoff(failures: u32) -> web_time::Duration {
    let shift = failures.saturating_sub(1).min(8);
    web_time::Duration::from_millis(100u64.saturating_mul(1u64 << shift)).min(web_time::Duration::from_secs(30))
}

/// Register the engine's picture drawer ([`fieldcraft_engine::view::register_drawer`]) for the
/// pictures commands draw themselves (`results.export.animation`): the viewport's GPU pipeline on
/// the process's shared headless device under `FIELDCRAFT_GPU`, the CPU rasterizer without one.
#[cfg(not(target_arch = "wasm32"))]
pub fn register_picture_drawer() {
    fieldcraft_engine::view::register_drawer(Box::new(|f, w, h| fieldcraft_gpu::capture::rgba_shared(&f.scene, &[&f.symbols], &f.cam, w, h)));
}

/// Maximum synchronous commands run on the UI thread per frame before deferring to the next
/// frame or a background job, so drawing is not starved.
pub(crate) const PER_FRAME: usize = 64;

impl ModelApp {
    pub fn new(mut session: Session) -> ModelApp {
        // The window's own model: its commands count as clicks unless said otherwise.
        session.origin.get_or_insert(fieldcraft_engine::usage::Origin::Ui);
        session.usage.get_or_insert_with(|| Arc::new(fieldcraft_engine::usage::Recorder::new()));
        ModelApp {
            session,
            ui: UiState::default(),
            cam: Camera::default(),
            status: None,
            feed: study::Feed::default(),
            study_checks: (None, Arc::default()),
            panel_extents: Default::default(),
            dialog: None,
            preview: Default::default(),
            section_preview: Default::default(),
            merge_preview: Default::default(),
            relax_preview: Default::default(),
            face_words: Default::default(),
            hex_slot: None,
            hex_detect: Default::default(),
            mid_propose: Default::default(),
            hex_marks: Vec::new(),
            auto_size: Default::default(),
            fluid_note: Default::default(),
            node_move: Default::default(),
            node_drag: None,
            forms_opened: 0,
            viewport: Viewport::default(),
            shell: shell::State::default(),
            panels: panels::PanelHost::from_prefs(&files::Prefs::default(), false).map_err(|e| log::warn!("panel host init failed: {e}")).ok(),
            toolbar_rects: Vec::new(),
            gpu_info: None,
            #[cfg(not(target_arch = "wasm32"))]
            capturer: Ok(None),
            revision: 0,
            display: (None, DisplayMesh::default()),
            glyphs: Glyphs::default(),
            plot: (None, None),
            probe: None,
            shown_units: String::new(),
            reactions: None,
            fluid_forces: None,
            xy: None,
            path_editor: None,
            reply: None,
            features_open: Default::default(),
            results_shown: false,
            monitor_shown: false,
            external_fit: None,
            external_bounds: Aabb3::EMPTY,
            external_clock: None,
            external_display_error: None,
            shape_shown: None,
            reframe: None,
            line_preview: (0, Aabb3::EMPTY),
            camera_seen: 0,
            framed_document: None,
            bodies: (None, Vec::new()),
            prebuilt: None,
            prepared: (None, results::Prepared::default()),
            preview_cache: monitor::PreviewCache::default(),
            scene: (None, Scene::default(), Aabb3::EMPTY),
            symbols: (None, Scene::default(), Drawn::default()),
            step_glyphs: (None, Glyphs::default()),
            // [`UiState::dark`]'s default.
            shown_dark: true,
            system_dark: false,
            appearance: Default::default(),
            pointer_held: false,
            synthetic: Vec::new(),
            passes_undrawn: 0,
            synthetic_mods: egui::Modifiers::default(),
            control_secondary: false,
            driven: false,
            synthetic_drops: Vec::new(),
            control_rx: None,
            shots: Vec::new(),
            offscreen: None,
            now: 0.0,
            quit_requested: false,
            services: files::Services::default(),
            picker: None,
            recent: files::Recent::default(),
            start_page: start::StartPage::default(),
            prefs: files::Prefs::default(),
            prefs_retry: None,
            usage: None,
            consent_asked: false,
            ask_workspace_mode: false,
            workspace_mode_chosen: false,
            settings: Default::default(),
            settings_edited: Default::default(),
            updates: None,
            reload: None,
            setup: (None, std::sync::Arc::default()),
            loading: None,
            refused: None,
            jobs: 0,
            queued: std::collections::VecDeque::new(),
            prompt: None,
            report: None,
            last_error: None,
            graphics_lost: None,
            held: None,
            imported_document: None,
            custom_titlebar: false,
            integrated_titlebar: false,
            palette_text: String::new(),
            search_opening: false,
            tree_open: document::TREE_OPEN.into_iter().map(str::to_string).collect(),
            timeline_open: Default::default(),
            last_timeline_roll: None,
            timeline_menu: None,
            selected: None,
            selected_seed: None,
            selected_mesh: false,
            pick: PickState::default(),
            capturing: false,
            clean: false,
            nav: BarMode::default(),
            layout: std::collections::BTreeMap::new(),
            panel_rects: Vec::new(),
            timeline: None,
            mesh_rows: Default::default(),
            search: None,
            properties: None,
            mesh_made: None,
            #[cfg(not(target_arch = "wasm32"))]
            spacemouse: None,
            spacemouse_unsaved: false,
            spacemouse_retry: None,
        }
    }

    /// Serve control-channel requests (see [`control`]).
    pub fn with_control(mut self, rx: impl Into<inbox::Inbox<ControlRequest>>) -> Self {
        self.control_rx = Some(rx.into());
        self
    }

    /// Use the host's services (file pickers, the recent-files file) and load the recent list.
    pub fn with_services(mut self, services: files::Services) -> Self {
        self.recent = files::Recent::load(services.recent_path.clone());
        self.prefs = files::Prefs::load(services.prefs.as_ref());
        self.session.default_units = self.prefs.units.clone();
        self.session.spacemouse = self.prefs.spacemouse;
        self.ui.nav_preset = self.prefs.nav_preset.clone();
        self.ui.reverse_zoom = self.prefs.reverse_zoom;
        self.ui.navigation = self.prefs.navigation.clone();
        self.ui.browser_width = self.prefs.browser_width;
        self.ui.browser_collapsed = self.prefs.browser_collapsed;
        self.ui.browser_float = self.prefs.browser_float;
        self.ui.browser_eye_left = self.prefs.browser_eye_left;
        self.ui.status_bar = self.prefs.status_bar;
        self.ui.history_dock = self.prefs.history_dock;
        self.ui.history_open = self.prefs.history_open;
        self.ui.legend_anchor = self.prefs.legend_anchor;
        self.ui.workspace_mode = self.prefs.workspace_mode.unwrap_or_default();
        self.workspace_mode_chosen = self.prefs.workspace_mode.is_some();
        // The theme the window opens in; one that follows the system is corrected at the first
        // frame, once the window says how the system is.
        self.appearance = self.prefs.appearance();
        self.ui.dark = theme::appearance_dark(&self.appearance, self.system_dark);
        self.shown_dark = self.ui.dark;
        self.panels = panels::PanelHost::from_prefs(&self.prefs, false).map_err(|e| log::warn!("panel host hydrate failed: {e}")).ok();
        if let Some(panels) = &self.panels {
            self.ui.browser_width = panels.browser_width();
            self.ui.browser_collapsed = panels.browser_collapsed();
            self.ui.history_dock = panels.history_dock();
            self.ui.show_tree = panels.is_open(panels::PANEL_BROWSER);
            self.ui.show_timeline = panels.is_open(panels::PANEL_HISTORY);
        }
        self.services = services;
        self
    }

    /// Draw the viewport on the GPU (eframe's wgpu render state, with the app's depth buffer
    /// bits and MSAA sample count). Without it the viewport renders on the CPU. Device errors
    /// show in the status bar.
    pub fn set_wgpu(&mut self, rs: &egui_wgpu::RenderState, depth_bits: u8, samples: u32, ctx: &egui::Context) {
        self.viewport.gpu =
            Some(gpu::install(rs, depth_bits, samples, self.viewport.gpu_errors.clone(), self.viewport.gpu_lost.clone(), ctx.clone()));
        let info = rs.adapter.get_info();
        self.gpu_info = Some(format!("{} ({:?})", info.name.trim(), info.backend));
        #[cfg(not(target_arch = "wasm32"))]
        {
            let tier = fieldcraft_gpu::select::rank(info.device_type).0;
            self.capturer =
                fieldcraft_gpu::capture::Capturer::on_device(&rs.adapter, rs.device.clone(), rs.queue.clone(), tier).map(Some).map_err(|e| {
                    log::warn!("ui.render draws on the CPU: {e}");
                    e.to_string()
                });
        }
    }

    /// Run a command with JSON parameters: what every panel, the control channel and scripts
    /// do. The result or the error goes to the status bar.
    pub fn run(&mut self, id: &str, params: Value) -> Result<Value, String> {
        self.run_command(id, params, Invocation::Direct).map_err(|f| f.message)
    }

    /// Run a one-time action on a browser item. Its report is available after the item is removed.
    fn run_once(&mut self, id: &str, params: Value) -> Result<Value, String> {
        self.run_command(id, params, Invocation::Once).map_err(|f| f.message)
    }

    /// In a form, name a refused parameter by its field label. Direct callers need its key.
    #[allow(clippy::disallowed_methods, reason = "the window's quick commands; long ones (`files::is_long`) start as jobs")]
    fn run_command(&mut self, id: &str, params: Value, invocation: Invocation) -> Result<Value, Failure> {
        self.ensure_idle().map_err(|message| Failure { message, refused: None })?;
        // A look that turns from the camera as it is needs the requests before it resolved first.
        if id == "view.look_at" {
            self.follow_camera();
        }
        let (revision, view, result) = (self.session.revision(), self.session.view.clone(), self.result_on_show());
        let wireframe = self.session.wireframe.clone();
        // The viewport's style is the session's, so a saved view and a picture take it.
        self.session.style = self.ui.style;
        let spec = fieldcraft_engine::find_command(id);
        let label = spec.map_or(id, |c| c.label);
        let r = self.session.execute(id, &params).map_err(|e| match e {
            EngineError::Param(p) => {
                let message = if invocation == Invocation::Form { p.for_form() } else { p.for_agents() };
                let shown = p.for_form();
                Failure { refused: Some((p.path, shown)), message }
            }
            e => Failure { message: e.to_string(), refused: None },
        });
        self.ui.style = self.session.style;
        if r.is_ok() && matches!(id, "results.animate" | "results.import.vtu") {
            self.external_clock = None;
        }
        let changed = self.session.revision() != revision;
        // The definition selected in the browser keeps its selection under its new name.
        if id == "model.rename"
            && let Ok(v) = &r
            && let Some((def, name)) = &mut self.selected
            && def.rename_kind() == v["kind"].as_str()
            && v["from"].as_str() == Some(name.as_str())
            && let Some(to) = v["name"].as_str()
        {
            *name = to.to_string();
        }
        // A view change (hide, show, a body drawn as wireframe) draws the model again, as an edit
        // does.
        if changed || self.session.view != view || self.session.wireframe != wireframe {
            self.model_changed();
        }
        if changed && id != "edit.journal.step" && self.dialog.as_ref().is_some_and(|d| d.edit_index.is_some()) {
            self.dialog = None;
        }
        // The results display commands reply with what is shown, which the viewport shows.
        // The reaction sums and the forces show in the results panel, not the context panel.
        let in_panel = matches!(id, "results.reactions" | "results.fluid.forces");
        // The S-parameters are a query drawn as a chart in their reply's card, not a change of view.
        let display = (id.starts_with("results.") && !in_panel && id != "results.sparameters") || id == "solve.run";
        // A command of the Evaluate tab is asked for its values, which only its reply shows.
        let evaluates = catalogue::stage_tab(id) == Some(Tab::Evaluate);
        // The reaction sums show in the results panel, however they were asked for.
        if id == "results.reactions"
            && let Ok(v) = &r
        {
            self.reactions = Some(v.clone());
            self.shown_units = self.session.units().label();
        }
        if id == "results.fluid.forces"
            && let Some(step) = params.get("step").and_then(Value::as_str)
        {
            self.fluid_forces = Some((step.to_string(), r.as_ref().ok().cloned()));
        }
        // The XY plot's series, however it was asked for; the panel opens on it.
        if id == "results.xy" && (r.is_ok() || params.get("path").is_none()) {
            let xy = self.xy.get_or_insert_with(XyPlot::default);
            xy.series = r.as_ref().ok().cloned();
            // The picker follows a series asked for elsewhere (the control channel, a script).
            if let Some(y) = params.get("y").filter(|_| r.is_ok()) {
                let mut template = y.clone();
                if let Some(node) = template.as_object_mut().and_then(|o| o.remove("node")) {
                    xy.node = node.as_u64().and_then(|n| u32::try_from(n).ok());
                }
                xy.y = Some(template);
                xy.x = params.get("x").filter(|x| x.is_object()).cloned();
            }
        }
        if id == "results.path" && r.is_ok() {
            self.restore_path_plot();
        }
        // What the duplicate check found is selected, so the viewport shows it (#234).
        if id == "mesh.check.duplicates"
            && let Ok(v) = &r
        {
            self.select_duplicates(v);
        }
        // What the mesh on geometry found is selected (#1584).
        if id == "mesh.on_geometry"
            && let Ok(v) = &r
        {
            self.select_reply(v);
        }
        if r.is_ok() && id == "deck.read" {
            self.imported_document = Some(self.session.opened());
        }
        if r.is_ok() && (changed || display) {
            self.follow_stage(id);
        }
        self.open_solved(id, result);
        match &r {
            Ok(v) => {
                // A rich reply of a query shows whole in the context panel (the reaction sums have
                // their own place in the results panel); its line leads with the result.
                let quiet = v.is_null()
                    || (changed && !spec.is_some_and(|c| c.shows_change_report()) && !message::keeps_report(id, v))
                    || (display && !evaluates);
                let panel = !quiet && reply::sentence(id, v).is_none() && reply::is_rich(v) && !(in_panel && self.plot().is_some());
                let line = self.in_words(&reply::line(id, label, &params, v, self.session.units(), panel));
                if panel {
                    // Kept with their units: a live reply runs again in whatever units are shown then.
                    let mut params = self.session.params_with_units(id, &params);
                    // With no step given (or a blank one) the command took the one shown: the card stays on it.
                    if id == "results.sparameters"
                        && let Some(p) = params.as_object_mut()
                        && p.get("step").is_none_or(|x| x.is_null() || x == "")
                    {
                        p.insert("step".into(), v["step"].clone());
                    }
                    crate::context::opened(self, crate::context::Opened::Reply);
                    self.reply = Some(reply::Reply {
                        command: id.to_string(),
                        label: label.to_string(),
                        params,
                        value: v.clone(),
                        can_rerun: invocation != Invocation::Once && !reply::NO_RERUN.contains(&id),
                    });
                }
                let tone = message::tone(id, v);
                if tone == Tone::Warning {
                    self.set_warning(line.clone());
                } else {
                    self.set_status(line.clone(), false);
                }
                self.record(id, label, line, tone, study::Follow::after(id, v, changed));
            }
            Err(e) => {
                let message = self.in_words(&e.message);
                self.set_status(format!("{label}: {message}"), true);
                self.record(id, label, message, Tone::Error, study::Follow::Nothing);
            }
        }
        r
    }

    /// Keep the command that just finished in the Study feed: the line it left (its event card's
    /// detail, under its label), its tone and what its card offers next. The status just set is
    /// this entry's line.
    pub(crate) fn record(&mut self, command: &str, label: &str, line: String, tone: Tone, follow: study::Follow) {
        let entry = study::Entry { command: command.into(), label: label.into(), line, tone, follow, at: web_time::Instant::now(), id: 0 };
        let id = self.feed.push(entry);
        if let Some(status) = &mut self.status {
            status.feed = Some(id);
        }
    }

    /// Run a script (a JSON array of `{command, params}`), stopping at the first error. The
    /// ribbon follows its last command that has a stage.
    pub fn run_script(&mut self, script: &Value) -> Result<(), String> {
        // A script waits for the background job, as a command does: the job's session would
        // replace what it changed.
        self.ensure_idle()?;
        // The viewport's style is the session's, as for a command: a script's view and picture take it,
        // and the style it leaves is the viewport's.
        self.session.style = self.ui.style;
        let mut last_tab = None;
        let r = self
            .session
            .run_script_with(script, |id| {
                if matches!(id, "results.animate" | "results.import.vtu") {
                    self.external_clock = None;
                }
                if let Some(tab) = catalogue::stage_tab(id) {
                    last_tab = Some(tab);
                }
            })
            .map(|_| ())
            .map_err(|e| e.to_string());
        self.ui.style = self.session.style;
        self.model_changed();
        if r.is_ok()
            && let Some(tab) = last_tab
        {
            self.ui.select_tab(tab);
        }
        match &r {
            Ok(()) => self.set_status("Script done", false),
            Err(e) => self.set_status(format!("Script: {e}"), true),
        }
        r
    }

    /// The ribbon turns to the tab where `id` lives ([`catalogue::stage_tab`]), as a person's click
    /// there would, so commands run by scripts, the control channel and MCP show their stage.
    /// Called after a command changed the model or the results display, and when a form opens;
    /// queries leave the ribbon alone, and a ribbon click never moves it.
    fn follow_stage(&mut self, id: &str) {
        if let Some(tab) = catalogue::stage_tab(id) {
            self.ui.select_tab(tab);
        }
    }

    /// What a click on a toolbar entry, a menu row or a palette result does: a command without
    /// parameters runs, one with parameters opens its form, and the file entries (open, save,
    /// write a deck, recover) go through the host's file pickers. `id` is a command or a
    /// catalogue entry; an entry that is coming soon does nothing and says when it comes.
    /// Programmatic calls use [`ModelApp::run`] or [`ModelApp::start_programmatic`].
    pub fn start(&mut self, id: &str) -> Result<(), String> {
        self.begin(id, true)
    }

    /// A click on the button of `id`: [`ModelApp::start`], a new material from the library's side
    /// of its form ([`material_form::opens`]), still shown as `id`'s.
    pub(crate) fn start_button(&mut self, id: &str) -> Result<(), String> {
        let opened = material_form::opens(id);
        self.start(opened)?;
        if opened != id
            && let Some(d) = self.dialog.as_mut().filter(|d| d.command == opened)
        {
            d.entry = catalogue::find(id).map(|c| c.id);
        }
        Ok(())
    }

    /// `ui.start` from the control channel: as a click, but never a native file picker (entries
    /// that need one open their command's form).
    pub fn start_programmatic(&mut self, id: &str) -> Result<(), String> {
        self.begin(id, false)
    }

    fn begin(&mut self, id: &str, interactive: bool) -> Result<(), String> {
        let (command, preset) = match catalogue::find(id) {
            Some(c) => match c.command() {
                Some(command) => (command, c.preset()),
                None => {
                    let e = format!("{} is coming soon ({})", c.label, c.milestone().unwrap_or("later"));
                    self.set_status(e.clone(), false);
                    return Err(e);
                }
            },
            None => (id, json!({})),
        };
        let spec = fieldcraft_engine::find_command(command).ok_or_else(|| format!("unknown command `{command}`"))?;
        // A command missing what it needs opens no form: the status names what is missing.
        if let Err(u) = self.availability(spec) {
            self.record_ui(fieldcraft_engine::usage::Event::UnavailableClicked {
                command: u.command,
                missing: u.missing.iter().map(|m| m.0).collect(),
            });
            let e = u.to_string();
            self.refuse(u);
            return Err(e);
        }
        if interactive && spec.id == "results.external.view" {
            self.dialog = None;
            self.ui.select_tab(Tab::View);
            return self.run(spec.id, json!({"show":true})).map(|_| ());
        }
        if self.file_action(spec.id, &preset, interactive) {
            self.dialog = None;
            return Ok(());
        }
        // No fields in the schema: nothing to fill in, so it runs (its doc may still explain it).
        if spec.form.is_some_and(<[_]>::is_empty) {
            self.dialog = None;
            self.run(spec.id, json!({})).map(|_| ())
        } else {
            // The form starts with the entry's preset; the rest (a path…) is filled in there. Its
            // tab comes up with it, as the command's run would bring it (a ribbon click is on it).
            self.follow_stage(spec.id);
            self.open_form(spec.id, preset);
            if let Some(d) = self.dialog.as_mut() {
                d.entry = catalogue::find(id).map(|c| c.id);
            }
            self.target_selection(spec.id);
            Ok(())
        }
    }

    /// A load, boundary condition or coupling form opened from the ribbon, a menu or the palette
    /// with faces, curves or nodes selected targets them at once, as the viewport's right-click
    /// does: the set of the selection is named in the form and made on OK (#1459). A section
    /// takes only picked faces that shells fill ([`ModelApp::selection_targets`]).
    fn target_selection(&mut self, command: &str) {
        if !self.selection_targets(command) || self.dialog.as_ref().is_none_or(|d| d.command != command) {
            return;
        }
        if let Err(e) = self.use_selection_in_dialog()
            && let Some(d) = self.dialog.as_mut()
        {
            d.error = Some(e);
        }
    }

    /// Open a command's parameter form with `params` filled in.
    pub fn open_form(&mut self, command: &str, params: Value) {
        if let Some(spec) = fieldcraft_engine::find_command(command) {
            // A mesher starts from how the mesh it would replace was made (size, order…), so a
            // remesh changes only what is typed (#343).
            let params = match params.as_object() {
                Some(o) if o.is_empty() => self.last_mesher_params(spec.id).unwrap_or(params),
                _ => params,
            };
            let field_given = params.get("field").is_some_and(|f| !f.is_null());
            // A Kind given (a duplicate's) is kept as chosen: the region does not refit it.
            let kind_given = params.get("kind").is_some_and(|k| !k.is_null());
            // The schema's defaults are filled in, so the form starts as the command would run.
            let mut params = spec.form.map_or(params.clone(), |form| fieldcraft_engine::schema::prefill(form, &params));
            // A required reference with one obvious candidate starts picked.
            if let (Some(form), Some(obj)) = (spec.form, params.as_object_mut()) {
                if spec.id == "mesh.export.vol" && !obj.contains_key("path") {
                    let source = self.session.path.as_deref().or_else(|| self.session.sources.design.as_ref().map(|d| d.path()));
                    let target = source
                        .map(std::path::Path::new)
                        .map(|p| p.with_extension("vol"))
                        .unwrap_or_else(|| std::path::PathBuf::from(format!("{}.vol", self.model_name())));
                    obj.insert("path".into(), json!(target));
                }
                let selected = self.selected.clone();
                let session = &self.session;
                // A section is assigned to elements: a set of a solid's faces, of edges or of
                // nodes is never its set, however it is selected (A4-4); a set of faces that
                // shells fill is (#1355).
                let section = spec.id == "model.section.create";
                let holds_elements = |set: &fieldcraft_model::Set| {
                    // A body's set holds its elements also before it is meshed.
                    set.geometry.iter().any(|g| g.entity == fieldcraft_model::Entity::Body) || !session.model.resolve_members(set).elements.is_empty()
                };
                let fits = |c, name: &str| {
                    !(section && c == fieldcraft_engine::schema::Collection::Set) || session.model.set(name).is_some_and(holds_elements)
                };
                let pick = |c| match &selected {
                    Some((kind, name)) if kind.collection() == c => Some(name.clone()).filter(|n| fits(c, n)),
                    _ => Some(session.names(c)).filter(|n| n.len() == 1).and_then(|n| n.into_iter().next()).filter(|n| fits(c, n)),
                };
                form::preselect(form, obj, &pick);
                // A contour starts on the field shown, one the result has.
                if spec.id == "results.contour"
                    && !field_given
                    && let Some((_, start)) = fieldcraft_engine::results::Field::form_choices(session, obj.get("step").and_then(Value::as_str))
                {
                    obj.insert("field".into(), json!(start));
                }
                // The model's first step starts with every boundary condition and load active: a
                // step accepted as it opens otherwise constrains and loads nothing (A4-3).
                if spec.id == "model.step.create" && self.session.model.steps().is_empty() {
                    let model = &self.session.model;
                    for (key, names) in [
                        ("boundary_conditions", model.boundary_conditions().keys().cloned().collect::<Vec<_>>()),
                        ("loads", model.loads().keys().cloned().collect()),
                    ] {
                        if !names.is_empty() && obj.get(key).is_none_or(Value::is_null) {
                            obj.insert(key.into(), json!(names));
                        }
                    }
                }
                // A new named item starts with the next free name of its kind (Axis-1, …), editable.
                if let Some(name) = self.default_name(spec.id)
                    && obj.get("name").and_then(Value::as_str).is_none_or(str::is_empty)
                {
                    obj.insert("name".into(), json!(name));
                }
            }
            self.forms_opened = self.forms_opened.wrapping_add(1);
            // An earlier "not yet" card concerns another command: the new form replaces it.
            self.refused = None;
            crate::context::opened(self, crate::context::Opened::Form);
            // A seed tool opened while a mesher's form is open goes over it, which comes back as
            // it was set up (its method, picks and active pick box) when the tool closes or runs.
            let back = self
                .dialog
                .take_if(|d| mesher_form::is_mesher(d.command) && mesher_form::is_seed_tool(spec.id))
                .map(|dialog| Box::new(Back { dialog, fill: None }));
            self.dialog = Some(ParamsDialog {
                command: spec.id,
                entry: None,
                text: params.to_string(),
                error: None,
                refused: None,
                touched: Default::default(),
                attempted: false,
                opening: self.forms_opened,
                back,
                pending_set: None,
                picked_into: None,
                picked_set: None,
                spent_picks: None,
                picks_seen: None,
                edit_index: None,
                edit_revision: None,
                edit_units: None,
                drawn: None,
                fitted: None,
            });
            if kind_given && let Some(d) = self.dialog.as_mut() {
                d.touched.insert("kind".into());
            }
            self.follow_section_kind();
        }
    }

    /// Open a command's parameter form pre-filled from journal step `index` (in display units)
    /// for in-place editing (`edit.journal.step`).
    pub fn open_journal_step_edit(&mut self, index: usize) -> bool {
        let Some((cmd, params)) = self.session.journal.get(index).cloned() else {
            self.set_status("That History step is no longer in the journal", false);
            return false;
        };
        if !fieldcraft_engine::is_journal_step_editable(&cmd) {
            self.set_status("That command cannot be edited in place", false);
            return false;
        }
        let Some(spec) = fieldcraft_engine::find_command(&cmd) else {
            return false;
        };
        let shown = self.session.journal_params_shown(&cmd, &params);
        let filled = spec.form.map_or(shown.clone(), |form| fieldcraft_engine::schema::prefill(form, &shown));
        self.follow_stage(spec.id);
        self.forms_opened = self.forms_opened.wrapping_add(1);
        self.refused = None;
        crate::context::opened(self, crate::context::Opened::Form);
        self.dialog = Some(ParamsDialog {
            command: spec.id,
            entry: None,
            text: filled.to_string(),
            error: None,
            refused: None,
            touched: Default::default(),
            attempted: false,
            opening: self.forms_opened,
            back: None,
            pending_set: None,
            picked_into: None,
            picked_set: None,
            spent_picks: None,
            picks_seen: None,
            edit_index: Some(index),
            edit_revision: Some(self.session.revision()),
            edit_units: Some(self.session.units().label()),
            drawn: None,
            fitted: None,
        });
        if let Some(kind) = browser::Def::ALL.into_iter().find(|k| k.command("create") == spec.id || k.command("edit") == spec.id)
            && let Some(name) = shown.get("name").and_then(Value::as_str)
            && kind.exists(&self.session.model, name)
        {
            self.selected = Some((kind, name.to_string()));
            self.selected_mesh = false;
            self.selected_seed = None;
        }
        true
    }

    /// The parameters mesher `id` last ran with in this model (its journal), while the mesh it
    /// made is there; `None` for other commands.
    fn last_mesher_params(&self, id: &str) -> Option<Value> {
        fieldcraft_engine::MESHERS.iter().find(|(m, _)| *m == id)?;
        let (_, params) = self.session.journal.iter().rev().find(|(c, _)| c == id)?;
        let targets = fieldcraft_engine::MESHERS.iter().find(|(m, _)| *m == id)?.1;
        let meshed = targets(&self.session, params).ok()?.iter().any(|b| !self.session.model.body_mesh(b).elements.is_empty());
        meshed.then(|| params.clone())
    }

    /// A command that cannot run yet: a toast over the view says what it misses, with a button
    /// for the command that provides each piece ([`ModelApp::refused`], `viewport::status_toast`).
    pub fn refuse(&mut self, u: fieldcraft_engine::requirement::Unavailable) {
        self.set_status(refusal_text(&u), true);
        self.refused = Some(u);
    }

    /// The name a new item of command `id` starts with: `<Kind>-<n>`, the first not taken among
    /// its kind (every datum's name is its own); a midsurface is `Mid`, then `Mid-2`.
    fn default_name(&self, id: &str) -> Option<String> {
        use fieldcraft_engine::schema::Collection;
        let (base, collection) = match id {
            "geometry.datum" => ("Plane", Collection::Datum),
            "geometry.datum.axis" => ("Axis", Collection::Datum),
            "geometry.datum.point" => ("Point", Collection::Datum),
            "geometry.partition" => ("Partition", Collection::Partition),
            "geometry.faces.merge" => ("Merge", Collection::FaceMerge),
            // An absorption is a face merge.
            "geometry.face.absorb" => ("Absorb", Collection::FaceMerge),
            "geometry.face.split" => ("Split", Collection::FaceSplit),
            "geometry.stitch" => ("Stitch", Collection::Stitch),
            "geometry.defeature" => ("Defeature", Collection::Defeature),
            "model.reference_point.create" => ("RP", Collection::ReferencePoint),
            "mesh.size.set" => ("Size", Collection::SizeControl),
            midsurface_form::COMMAND => ("Mid", Collection::Midsurface),
            _ => return None,
        };
        let taken = self.session.names(collection);
        let bare = collection == Collection::Midsurface;
        (1..=fieldcraft_engine::schema::MAX_NAMES)
            .map(|n| if bare && n == 1 { base.to_string() } else { format!("{base}-{n}") })
            .find(|n| !taken.contains(n))
    }

    /// A reference field's "Create …": open the command that makes an item of `collection` over
    /// the open form, which comes back (with the new item at `path`) when that command runs or
    /// is cancelled. A provider that opens no form (a file picker, a missing requirement) leaves
    /// the form as it was.
    pub fn create_from_form(&mut self, collection: fieldcraft_engine::schema::Collection, path: String) {
        if self.dialog.as_ref().is_some_and(|d| d.edit_index.is_some()) {
            return;
        }
        let Some(parent) = self.dialog.take() else { return };
        let before = self.session.names(collection);
        let provider = material_form::opens(collection.requirement().provider());
        let _ = self.start(provider);
        match self.dialog.as_mut() {
            Some(d) if d.command == provider && d.back.is_none() => {
                d.back = Some(Box::new(Back { dialog: parent, fill: Some(Fill { collection, path, before }) }));
            }
            _ => self.dialog = Some(parent),
        }
    }

    /// Open `command`'s form in place of the open one (a material form's other side): it goes back
    /// to the form that one was opened from.
    pub(crate) fn swap_form(&mut self, command: &str) {
        let was = self.dialog.take();
        let entry = was.as_ref().and_then(|d| d.entry.or_else(|| catalogue::find(d.command).map(|c| c.id)));
        let back = was.and_then(|d| d.back);
        self.open_form(command, json!({}));
        match self.dialog.as_mut() {
            Some(d) => (d.back, d.entry) = (back, entry),
            None => self.dialog = back.map(|b| b.dialog),
        }
    }

    /// Open `command`'s form over the open one, which comes back when it closes or runs (a
    /// mesher's "Change in Seed ›" opens Global Size).
    pub fn open_form_over(&mut self, command: &str, params: Value) {
        let parent = self.dialog.take();
        self.open_form(command, params);
        match (self.dialog.as_mut(), parent) {
            (Some(d), Some(parent)) if d.command == command && d.back.is_none() => d.back = Some(Box::new(Back { dialog: parent, fill: None })),
            (None, parent) => self.dialog = parent,
            _ => {}
        }
    }

    /// Global Size's form parameters: the model's global size in the display units, when set.
    pub(crate) fn global_size_params(&self) -> Value {
        let units = self.session.units();
        match self.session.model.global_size().and_then(|g| units.express(fieldcraft_model::units::Quantity::Length, g).ok()) {
            Some(size) => json!({"size": size}),
            None => json!({}),
        }
    }

    /// Close the open form: back to the form it was opened from, if any.
    pub fn close_dialog(&mut self) {
        if let Some(d) = &self.dialog {
            self.record_ui(fieldcraft_engine::usage::Event::FormCancelled { command: d.command });
        }
        self.dialog = self.dialog.take().and_then(|d| d.back).map(|b| b.dialog);
        self.resume_form_picks();
    }

    /// A form back from one opened over it: what it holds picked is the selection again, and
    /// what the form over it left selected never flows into it.
    fn resume_form_picks(&mut self) {
        let Some(params) = self.dialog.as_ref().and_then(|d| serde_json::from_str::<Value>(&d.text).ok()) else { return };
        let Some(command) = self.dialog.as_ref().map(|d| d.command) else { return };
        let held = selection::target(command, &params).map(|t| selection::form_picks(t, &params)).unwrap_or_default();
        if !held.is_empty() {
            self.select(held, selection::Mode::Replace);
        }
        let seen = self.pick.generation;
        if let Some(d) = self.dialog.as_mut() {
            d.picks_seen = Some(seen);
        }
    }

    /// The open form's command ran: back to the form it was opened from, with the item it made
    /// in the reference field.
    fn dialog_done(&mut self) {
        let Some(back) = self.dialog.take().and_then(|d| d.back) else { return };
        let Back { mut dialog, fill } = *back;
        let made = fill.as_ref().and_then(|f| self.session.names(f.collection).into_iter().find(|n| !f.before.contains(n)));
        let path = fill.map(|f| f.path).unwrap_or_default();
        if let (Some(name), Ok(mut params)) = (made, serde_json::from_str::<Value>(&dialog.text)) {
            let (parent, key) = path.rsplit_once('/').unwrap_or(("", &path));
            let pointer = if parent.is_empty() { String::new() } else { format!("/{parent}") };
            if let Some(Value::Object(obj)) = params.pointer_mut(&pointer) {
                obj.insert(key.into(), json!(name));
            }
            dialog.text = params.to_string();
        }
        self.dialog = Some(dialog);
        self.resume_form_picks();
    }

    /// The open form's command succeeded (here or as a job): a definition it made is the
    /// selection, its properties in the panel, and the form closes (back to the form it was
    /// opened from, if any).
    pub(crate) fn form_done(&mut self) {
        if let Some(d) = &self.dialog
            && let Some(kind) =
                browser::Def::ALL.into_iter().find(|k| k.command("create") == d.command || material_form::opens(&k.command("create")) == d.command)
            && let Ok(params) = serde_json::from_str::<Value>(&d.text)
            // A library material left unnamed takes its entry's id.
            && let Some(name) = ["name", "entry"].into_iter().find_map(|key| params.get(key).and_then(Value::as_str).filter(|n| !n.is_empty()))
            && kind.exists(&self.session.model, name)
        {
            self.selected = Some((kind, name.to_string()));
        }
        // The set may have changed since (a script edited it): the picks are spent only if they
        // have not changed since OK and the set the form named still holds exactly them.
        let generation = self.pick.generation;
        let used_picks = self
            .dialog
            .as_ref()
            .and_then(|d| d.spent_picks.as_ref())
            .is_some_and(|(set, seen, members)| *seen == generation && selection::set_holds(&self.session.model, set, members));
        self.dialog_done();
        // The picks a load, boundary condition, section or coupling took are spent: the next
        // command starts with nothing picked (#1590). Only when its set came from these picks,
        // and quietly: the status is the command's.
        if used_picks && !self.pick.selection.is_empty() {
            self.pick.selection.clear();
            self.pick.generation = self.pick.generation.wrapping_add(1);
        }
    }

    /// As OK submits the open form: note the picks its command takes as its region
    /// ([`ParamsDialog::spent_picks`]), for [`Self::form_done`] to clear once it succeeds, even
    /// when it runs as a background job while the form picks on.
    pub(crate) fn note_spent_picks(&mut self) {
        // A job runs: this submission is refused, and the job keeps the picks it was given.
        if self.busy().is_some() {
            return;
        }
        if let Some(d) = self.dialog.as_mut() {
            let spent = d.picked_set.clone().filter(|(set, ..)| d.back.is_none() && takes_picks_as_region(d.command, &d.text, set));
            d.spent_picks = spent;
        }
    }

    /// Run the open parameter form; it closes when the command succeeds.
    #[allow(clippy::disallowed_methods, reason = "creates the form's new set, and takes it back when the form's command fails")]
    pub fn run_dialog(&mut self) -> Result<Value, String> {
        self.note_spent_picks();
        if let Some(index) = self.dialog.as_ref().and_then(|d| d.edit_index) {
            self.check_journal_edit_fresh(index)?;
            let (_, params) = self.dialog_params()?;
            return match self.run_command("edit.journal.step", json!({"index": index, "params": params}), Invocation::Form) {
                Ok(v) => {
                    self.form_done();
                    Ok(v)
                }
                Err(Failure { message, refused }) => {
                    if let Some(open) = self.dialog.as_mut() {
                        open.error = Some(message.clone());
                        open.refused = refused;
                    }
                    Err(message)
                }
            };
        }
        let (command, params) = self.form_command()?;
        // The set Use selection made, when the form still names it: created first, and taken back
        // if the command then fails.
        let pending = self.dialog.as_ref().and_then(|d| d.pending_set.clone()).filter(|set| {
            let name = set.get("name").and_then(Value::as_str);
            name.is_some() && [params.pointer("/target/set"), params.get("set")].into_iter().flatten().any(|v| v.as_str() == name)
        });
        if let Some(set) = &pending
            && let Err(e) = self.session.execute("model.set.create", set)
        {
            let message = format!("the selection's set: {e}");
            if let Some(open) = self.dialog.as_mut() {
                open.error = Some(message.clone());
            }
            return Err(message);
        }
        match self.run_command(command, params, Invocation::Form) {
            Ok(v) => {
                self.form_done();
                Ok(v)
            }
            Err(Failure { message, refused }) => {
                if pending.is_some() {
                    let _ = self.session.execute("edit.undo", &json!({}));
                    self.model_changed();
                }
                if let Some(open) = self.dialog.as_mut() {
                    open.error = Some(message.clone());
                    open.refused = refused;
                }
                Err(message)
            }
        }
    }

    /// The command and parameters the open form runs ([`Self::dialog_params`], routed by
    /// [`Self::routed`]).
    pub(crate) fn form_command(&mut self) -> Result<(&'static str, Value), String> {
        let (command, params) = self.dialog_params()?;
        Ok(self.routed(command, params))
    }

    /// The open form's command and parameters; parameters that are not JSON are the form's error.
    /// New Set's members are the picks as they are now ([`set_form::sync`]).
    pub(crate) fn dialog_params(&mut self) -> Result<(&'static str, Value), String> {
        set_form::sync(self);
        let Some(d) = self.dialog.as_mut() else { return Err("no command form is open".into()) };
        match serde_json::from_str::<Value>(&d.text) {
            Ok(params) => {
                d.error = None;
                Ok((d.command, params))
            }
            Err(e) => {
                let e = format!("the parameters are not JSON: {e}");
                d.error = Some(e.clone());
                Err(e)
            }
        }
    }

    /// Probe a node of the results shown (`solve.probe`) and keep its values for the viewport.
    pub fn probe_node(&mut self, node: u32) -> Result<(), String> {
        let Some(view) = self.session.results_view.clone() else { return Err("no results are shown".into()) };
        let pick = self.plot().map_or(view.pick(), |p| p.pick);
        let mut params = json!({"step": view.step, "nodes": [node], "mode": pick.mode});
        if let Some(frame) = pick.frame {
            params["frame"] = json!(frame);
        }
        let reply = match self.run("solve.probe", params) {
            Ok(v) => v,
            Err(e) => {
                self.probe = None;
                return Err(e);
            }
        };
        // The probe shows in the results panel and beside the node, not as a reply.
        if self.reply.as_ref().is_some_and(|r| r.command == "solve.probe") {
            self.reply = None;
        }
        // The values show on the probe card and in the Results card, not again in a toast over the card.
        if self.status.as_ref().is_some_and(|s| !s.error) {
            self.status = None;
        }
        self.probe = Some(self.read_probe(&reply, node, view.step, pick));
        self.shown_units = self.session.units().label();
        Ok(())
    }

    /// The probe of `node` from `solve.probe`'s reply, in the display units.
    fn read_probe(&mut self, reply: &Value, node: u32, step: String, pick: fieldcraft_engine::results::Pick) -> Probe {
        let plot = self.plot();
        let rows = probe_rows(reply, plot.as_deref(), self.session.units(), node, pick.mode);
        let lines: Vec<String> = std::iter::once(format!("Node {node}")).chain(rows.iter().map(|(what, value)| format!("{what} {value}"))).collect();
        Probe { node, step, mode: pick.mode, frame: pick.frame, rows, lines }
    }

    pub fn set_status(&mut self, text: impl Into<String>, error: bool) {
        let text = text.into();
        if error {
            log::warn!("{text}");
            self.last_error = Some(text.clone());
        }
        self.status = Some(Status { text, error, warning: false, feed: None, at: self.now });
    }

    /// Set the status to a result that needs a look ([`Status::warning`]).
    pub fn set_warning(&mut self, text: impl Into<String>) {
        self.status = Some(Status { text: text.into(), error: false, warning: true, feed: None, at: self.now });
    }

    /// The loss of the window's graphics device, once: nothing drawn after it is seen, so the host
    /// saves the work and says so outside the window's picture. The control channel reads it in
    /// [`ModelApp::graphics_lost`].
    pub fn take_graphics_loss(&mut self) -> Option<String> {
        let lost = self.viewport.gpu_lost.lock().ok().and_then(|mut l| l.take())?;
        self.status = Some(Status { text: format!("Graphics: {lost}"), error: true, warning: false, feed: None, at: self.now });
        self.graphics_lost = Some(lost.clone());
        Some(lost)
    }

    /// Move an error the graphics device reported into the status bar.
    fn show_gpu_errors(&mut self) {
        let error = self.viewport.gpu_errors.lock().ok().and_then(|mut e| e.take());
        if let Some(e) = error {
            self.status = Some(Status { text: format!("Graphics: {e}"), error: true, warning: false, feed: None, at: self.now });
        }
    }

    /// The model may have changed: display data and the scene are rebuilt when next drawn.
    pub fn model_changed(&mut self) {
        self.revision = self.revision.wrapping_add(1);
        // Display data built for the model before this change is out of date (and may be large).
        if let Some(stale) = self.prebuilt.take() {
            files::off_thread("fieldcraft drop".into(), move || drop(stale));
        }
        self.frame_new_document();
        self.follow_units();
        self.reread_reply();
        // The Line Mesh preview's bounds were measured on the design before (a design opened
        // again at the same path keeps the form's selection, not its curves): measured again, but
        // the drawing is not new, so the view is not fitted to it again (a new document resets
        // both).
        self.line_preview.0 = 0;
    }

    /// The kept reply after a change of the model or of the display units: one about the model
    /// ([`reply::LIVE`]) is read again; any other one is out of date, or its numbers are in the
    /// units it was read in, and it closes.
    fn reread_reply(&mut self) {
        self.reply = self.reply.take().and_then(|mut r| {
            reply::LIVE.contains(&r.command.as_str()).then_some(())?;
            #[allow(clippy::disallowed_methods, reason = "reads the model again for its reply (`reply::LIVE`: listings and checks)")]
            let value = self.session.execute(&r.command, &r.params);
            r.value = value.ok()?;
            Some(r)
        });
    }

    /// Read the probe, the reaction sums and the XY series again when the display units changed
    /// (`model.units`, Settings › General): they are kept as shown, in the units they were read in.
    #[allow(clippy::disallowed_methods, reason = "reads one probed node and one step's reaction sums again")]
    fn follow_units(&mut self) {
        let units = self.session.units().label();
        if units == self.shown_units {
            return;
        }
        self.shown_units = units;
        if self.dialog.as_ref().is_some_and(|d| d.edit_index.is_some()) {
            self.dialog = None;
        }
        if let Some(old) = self.probe.take() {
            let mut params = json!({"step": old.step, "nodes": [old.node], "mode": old.mode});
            if let Some(frame) = old.frame {
                params["frame"] = json!(frame);
            }
            // A failure (a stale result) leaves no probe, as a click would.
            if let Ok(reply) = self.session.execute("solve.probe", &params) {
                let pick = fieldcraft_engine::results::Pick { mode: old.mode, frame: old.frame };
                self.probe = Some(self.read_probe(&reply, old.node, old.step, pick));
            }
        }
        self.fluid_forces = None;
        if let Some(step) = self.reactions.as_ref().and_then(|r| r["step"].as_str()).map(str::to_string) {
            self.reactions = self.session.execute("results.reactions", &json!({"step": step})).ok();
        }
        if let Some(xy) = self.xy.as_mut() {
            (xy.key, xy.series) = (None, None);
        }
    }

    /// The model's display data with its geometry (the open design's bodies, tessellated once
    /// per design, and the imported surfaces), rebuilt when the model changed; what a finished
    /// job built off the window thread ([`Prebuilt`]) is taken as it is. The first content to
    /// appear is framed.
    pub fn display(&mut self) -> &DisplayMesh {
        if self.display.0 != Some(self.revision) {
            let prebuilt = self.prebuilt.take().filter(|p| p.revision == self.session.revision());
            let (mut d, prebodies) = match prebuilt {
                Some(p) => (p.model, p.bodies),
                None => (draw(&self.session), None),
            };
            let design = self.session.design.clone();
            if !same_design(&design, &self.bodies.0) {
                let (meshes, failed) = prebodies.unwrap_or_else(|| design.as_deref().map(tessellate).unwrap_or_default());
                self.bodies = (design, meshes);
                if !failed.is_empty() {
                    self.set_status(format!("Some bodies cannot be drawn: {}", failed.join("; ")), true);
                }
            }
            self.pick.names.clear();
            // Hidden bodies and surfaces are neither drawn nor picked.
            for (names, mesh, normals) in self.bodies.1.iter().filter(|(n, ..)| self.session.shows(fieldcraft_engine::ItemKind::Body, &n.name)) {
                d.add_curves(&mesh.edges);
                d.add_shaded_surface(&mesh.positions, normals, &mesh.triangles, &mesh.tri_face);
                self.pick.names.push(names.clone());
            }
            // An imported surface's faces are named by their tags.
            for s in self.session.surfaces.iter().filter(|s| self.session.shows(fieldcraft_engine::ItemKind::Surface, &s.name)) {
                let positions: Vec<[f64; 3]> = s.mesh.positions.iter().map(|p| fieldcraft_engine::units::geometry_point(*p)).collect();
                d.add_surface(&positions, &s.mesh.triangles, &s.mesh.tri_face);
                self.pick.names.push(selection::BodyNames {
                    name: s.name.clone(),
                    faces: (0..s.faces).map(|f| f.to_string()).collect(),
                    edges: Vec::new(),
                    edge_faces: Vec::new(),
                    vertices: Vec::new(),
                    edge_lengths: Vec::new(),
                });
            }
            // The design's bodies without elements are drawn beside the mesh, in their colours.
            let names: Vec<&str> = self.pick.names.iter().map(|n| n.name.as_str()).collect();
            (d.meshed, d.colors) = fieldcraft_engine::view::body_context(&self.session, &names);
            let was_empty = self.display.1.bounds.is_empty();
            self.display = (Some(self.revision), d);
            self.glyphs = self.session.glyphs(&self.display.1, None);
            if was_empty && !self.display.1.bounds.is_empty() {
                self.reframe = framing::Reframe::merge(self.reframe, framing::Reframe::Fit);
            }
        }
        &self.display.1
    }

    /// Definitions whose symbols are a sample (`Clamp: 400 of 12000 nodes`), as drawn last.
    pub fn glyph_notes(&self) -> &[String] {
        &self.symbols.2.notes
    }

    /// Whether the window's chrome (cards, bars, toasts, pins, the probe) is drawn: a clean capture ([`ModelApp::capture_clean`])
    /// is the viewport and the results legend alone.
    pub(crate) fn chrome_drawn(&self) -> bool {
        !self.clean
    }

    /// The key of the current scene: the model revision, every setting the scene depends on and
    /// the results plot shown.
    pub fn scene_key(&self) -> u64 {
        let mut h = std::hash::DefaultHasher::new();
        let plot = self.plot.1.as_ref().map(|p| Arc::as_ptr(p) as usize);
        let marks = fieldcraft_engine::view::geometry_marks(&self.session).map(|m| m as *const _ as usize);
        (self.revision, self.ui.style, self.ui.show(), self.ui.dark, theme::revision(), plot, self.selected_datum(), marks, monitor::revision(self))
            .hash(&mut h);
        self.session.section.map(|p| [p.origin.x, p.origin.y, p.origin.z, p.normal.x, p.normal.y, p.normal.z].map(f64::to_bits)).hash(&mut h);
        self.results_drawn().hash(&mut h);
        if let Some((_, view)) = self.external_drawn() {
            (self.session.external_generation(), view.frame, view.association, &view.field, view.component, &view.displacement, view.scale.to_bits())
                .hash(&mut h);
        }
        format!("{:?}", (self.datum_preview(), self.section_preview())).hash(&mut h);
        h.finish()
    }

    /// Whether the view draws results (a plot, an imported result, a running solve's preview,
    /// their legend and extremes) and Study has its Results tab: in the Results workspace only.
    pub(crate) fn results_drawn(&self) -> bool {
        self.ui.workspace == Workspace::Results
    }

    /// The imported result the view draws: a visible one, in the Results workspace.
    pub(crate) fn external_drawn(&self) -> Option<(&fieldcraft_engine::external_view::Frame, &fieldcraft_engine::external_view::ExternalView)> {
        fieldcraft_engine::external_view::visible(&self.session).filter(|_| self.results_drawn())
    }

    /// The result the session's view shows, as an identity: a solve that changes it has a new
    /// result to show.
    pub(crate) fn result_on_show(&self) -> Option<usize> {
        results::shown(&self.session).map(|(_, result, _)| Arc::as_ptr(result) as usize)
    }

    /// A solve that put a new result on show opens the Results workspace, Study on its Results tab.
    pub(crate) fn open_solved(&mut self, command: &str, before: Option<usize>) {
        let after = self.result_on_show();
        if command.starts_with("solve.") && after.is_some() && after != before {
            self.ui.select_workspace(Workspace::Results);
        }
    }

    /// What the results plot is built for: the model, the result, its view and the animation
    /// frame; `None` when no results are drawn ([`Self::results_drawn`]).
    fn plot_key(&self) -> Option<PlotKey> {
        if !self.results_drawn() || self.external_drawn().is_some() {
            return None;
        }
        let (view, result, current) = results::shown(&self.session)?;
        let frame = results::frame(view, result, self.now);
        let pick = results::pick(view, result, frame);
        Some(PlotKey {
            revision: self.revision,
            result: Arc::as_ptr(result) as usize,
            current,
            view: view.clone(),
            pick,
            frame,
            units: self.session.units().label(),
            waiting: view.contour.is_some_and(fieldcraft_engine::results::Field::is_fatigue) && self.session.fatigue_takes_long(&view.step),
        })
    }

    /// The step and field of the contour shown while its fatigue field is still to be calculated in the background.
    pub(crate) fn waiting_contour(&self) -> Option<(String, &'static str)> {
        let key = self.plot_key().filter(|k| k.waiting)?;
        Some((key.view.step, key.view.contour?.id()))
    }

    /// The results plot the viewport draws, rebuilt when its key changes; `None` shows the
    /// model. The solved values and fixed colour scale are cached; proportional shape and
    /// contour amplitudes follow the animation frame. Saved field frames rebuild the cache.
    pub fn plot(&mut self) -> Option<Arc<results::Plot>> {
        let key = self.plot_key();
        if self.plot.0 != key {
            self.display();
            let still = key.as_ref().map(|k| PlotKey { frame: None, ..k.clone() });
            let bodies: Vec<&str> = self.pick.names.iter().map(|n| n.name.as_str()).collect();
            if self.prepared.0 != still {
                let pick = key.as_ref().map(|k| k.pick).unwrap_or_default();
                self.prepared = (still, results::prepare(&self.session, &self.display.1, pick, &bodies).unwrap_or_default());
            }
            let frame = key.as_ref().and_then(|k| k.frame);
            let p = key.as_ref().and_then(|_| results::plot(&self.session, &self.display.1, &bodies, frame, &self.prepared.1));
            self.plot = (key, p.map(Arc::new));
        }
        self.plot.1.clone()
    }

    /// The scene the viewport draws, rebuilt when its key changes; its radius fits the camera.
    pub fn scene(&mut self) -> (u64, &Scene) {
        self.display();
        self.plot();
        let key = self.scene_key();
        if self.scene.0 != Some(key)
            && let Some((frame, view)) = self.external_drawn()
        {
            let colors = theme::Tokens::get(self.ui.dark).palette();
            let bands = self.session.external_bands();
            let (scene, drawn, shown) = fieldcraft_engine::external_view::scene(frame, view, self.ui.style, self.ui.show(), &colors, bands, None);
            self.external_bounds = scene::Show { mesh: true, ..self.ui.show() }.extent(&drawn);
            self.external_display_error = shown.failed.into_iter().next();

            self.scene = (Some(key), scene, Aabb3::EMPTY);
        }
        if self.scene.0 != Some(key) {
            self.external_display_error = None;
            let t = theme::Tokens::get(self.ui.dark);
            let (style, show) = (self.ui.style, self.ui.show());
            let mut s = match (monitor::preview_scene(self, style, show, &t), &self.plot.1) {
                (Some(s), _) => s,
                (None, Some(p)) => results::scene(p, style, show, &t, Some(&self.session)),
                (None, None) => {
                    let mut s = scene::build(&self.display.1, style, show, &t);
                    if let Some(plane) = &self.session.section {
                        fieldcraft_engine::view::cut_scene(&mut s, &self.session, &self.display.1, show, plane, None, &t.palette());
                    }
                    s
                }
            };
            // The elements Mark Bad Elements marked, in the error colour over the element faces.
            if self.plot.1.is_none() && show.mesh && style != scene::Style::Wireframe {
                let marked = fieldcraft_engine::view::marked(&self.session);
                fieldcraft_engine::view::mark(&mut s, &self.display.1, &marked, theme::rgb(t.error));
            }
            // Faces merged for meshing, each one face in the warm colour where geometry faces are
            // drawn; then what Check Geometry found, in the error colour: its faces, short edges
            // and a dot at each finding over everything.
            let faces = style != scene::Style::Wireframe && !(show.mesh && self.display.1.draws_mesh());
            let bodies: Vec<&str> = self.pick.names.iter().map(|n| n.name.as_str()).collect();
            if show.geometry && self.plot.1.is_none() && faces {
                fieldcraft_engine::view::draw_merged_faces(&mut s, &self.display.1, &self.session, &bodies, theme::rgb(t.warm));
            }
            if let Some(marks) = fieldcraft_engine::view::geometry_marks(&self.session).filter(|_| show.geometry && self.plot.1.is_none()) {
                fieldcraft_engine::view::draw_geometry_marks(&mut s, &self.display.1, &bodies, marks, faces, theme::rgb(t.error));
            }
            let mut datums = Aabb3::EMPTY;
            if show.geometry && self.plot.1.is_none() {
                let extent = show.extent(&self.display.1);
                datums = scene::datums(&mut s, &self.session, &extent, self.selected_datum().as_deref(), &t);
                if let Some(d) = self.datum_preview() {
                    datums.union(scene::datum_preview(&mut s, d, &extent, &t));
                }
                if scene::seeds_shown(monitor::active(self)) {
                    scene::seeds(&mut s, &self.session.model, &self.pick.names, &self.display.1, &t);
                }
                scene::sizes(&mut s, &self.session.model, &self.pick.names, &self.display.1, self.session.units(), &t);
            }
            // The plane the open Section View form's picks place, over results too.
            if let Some(plane) = self.section_preview() {
                datums.union(scene::section_preview(&mut s, &plane, &show.extent(&self.display.1), &t));
            }
            self.scene = (Some(key), s, datums);
        }
        // The clipping radius holds the symbols and the datums too (framing leaves them out: the
        // symbols' size in the model follows the zoom, the datums are drawn at the model).
        let mut bounds = self.drawn_bounds();
        bounds.union(self.symbols.2.bounds);
        bounds.union(self.scene.2);
        self.scene.1.radius = scene::radius(&bounds, &self.cam);
        (key, &self.scene.1)
    }

    /// The datum drawn highlighted, shown or hidden: the one the open Partition form cuts by,
    /// else the one selected in the browser.
    fn selected_datum(&self) -> Option<String> {
        if let Some(d) = self.dialog.as_ref().filter(|d| d.command == "geometry.partition") {
            return serde_json::from_str::<Value>(&d.text).ok()?.get("datum").and_then(Value::as_str).map(str::to_string);
        }
        match &self.selected {
            Some((browser::Def::Datum, name)) => Some(name.clone()),
            _ => None,
        }
    }

    /// The bodies the open Partition form would cut: those it lists, or every drawn body whose
    /// surface lies on both sides of its datum plane. Empty without such a form.
    pub fn partition_preview(&self) -> Vec<String> {
        let Some(d) = self.dialog.as_ref().filter(|d| d.command == "geometry.partition") else { return Vec::new() };
        let Ok(params) = serde_json::from_str::<Value>(&d.text) else { return Vec::new() };
        if let Some(listed) = params.get("bodies").and_then(Value::as_array).filter(|l| !l.is_empty()) {
            return listed.iter().filter_map(Value::as_str).map(str::to_string).collect();
        }
        let Some((point, normal)) = params.get("datum").and_then(Value::as_str).and_then(|n| self.session.model.datum(n)).and_then(|d| d.plane())
        else {
            return Vec::new();
        };
        let (point, normal) = (Vec3::from(point), Vec3::from(normal));
        let display = &self.display.1;
        let tol = SECTION_SIDE * display.visible_bounds(false, true, false).diagonal().max(MIN_SECTION_DIAGONAL);
        // Per body: whether it has surface points below and above the plane.
        let mut sides = vec![(false, false); self.pick.names.len()];
        for t in &display.surface_tris {
            let Some(side) = sides.get_mut(t.body as usize) else { continue };
            for p in t.p {
                let h = (p - point).dot(normal);
                side.0 |= h < -tol;
                side.1 |= h > tol;
            }
        }
        self.pick.names.iter().zip(sides).filter(|(_, s)| s.0 && s.1).map(|(b, _)| b.name.clone()).collect()
    }

    /// The nodes the open Merge Nodes form would merge, both of each pair, drawn before OK.
    /// Worked out once per form text and model revision (the search covers the whole mesh).
    pub fn merge_preview(&self) -> Arc<Vec<u32>> {
        let Some(d) = self.dialog.as_ref().filter(|d| d.command == "mesh.node.merge") else { return Arc::default() };
        let key = (self.revision, d.text.clone());
        let mut cache = self.merge_preview.borrow_mut();
        if cache.0.as_ref() != Some(&key) {
            let pairs = serde_json::from_str::<Value>(&d.text).ok().and_then(|p| fieldcraft_engine::cmd::node_merge_preview(&self.session, &p));
            let mut nodes: Vec<u32> = pairs.unwrap_or_default().into_iter().flatten().collect();
            nodes.sort_unstable();
            nodes.dedup();
            *cache = (Some(key), Arc::new(nodes));
        }
        cache.1.clone()
    }

    /// What the open Relax Nodes form would do (the nodes' new positions and the region's
    /// quality), worked out once per form text and model revision.
    pub fn relax_preview(&self) -> Option<Arc<fieldcraft_engine::cmd::RelaxPreview>> {
        let d = self.dialog.as_ref().filter(|d| d.command == "mesh.node.relax")?;
        let key = (self.revision, d.text.clone());
        let mut cache = self.relax_preview.borrow_mut();
        if cache.0.as_ref() != Some(&key) {
            let preview = serde_json::from_str::<Value>(&d.text).ok().and_then(|p| fieldcraft_engine::cmd::relax_preview(&self.session, &p));
            *cache = (Some(key), preview.map(Arc::new));
        }
        cache.1.clone()
    }

    /// The element size, in SI, the open mesher form meshes at without a global size (smallest and
    /// largest over its bodies; one size for a structured hex or shell run), worked out once per
    /// model revision and form text (the tet mesher's base size, which it refines at curves and
    /// thin walls); `None` when its bodies are not known yet.
    pub(crate) fn automatic_size(&self) -> Option<(f64, f64)> {
        let d = self.dialog.as_ref().filter(|d| matches!(d.command, "mesh.hex.generate" | "mesh.hex.octree" | "mesh.shell" | "mesh.tet.generate"))?;
        let key = (self.session.revision(), d.command, d.text.clone());
        let mut cache = self.auto_size.borrow_mut();
        if cache.0.as_ref() != Some(&key) {
            let params = serde_json::from_str::<Value>(&d.text).unwrap_or(Value::Null);
            let size = fieldcraft_engine::cmd::automatic_size(&self.session, d.command, &params).ok();
            *cache = (Some(key), size);
        }
        cache.1
    }

    /// The Hex form's active pick box: the one chosen for this opening and method, else the
    /// method's first ([`selection::hex_default_slot`]); `None` for another form, or a method
    /// that takes no pick.
    pub(crate) fn hex_slot(&self) -> Option<selection::Slot> {
        let d = self.dialog.as_ref().filter(|d| d.command == "mesh.hex.generate")?;
        let params = serde_json::from_str::<Value>(&d.text).ok()?;
        let method = params.get("method").and_then(Value::as_str).unwrap_or("auto");
        match &self.hex_slot {
            Some((opening, m, slot, _)) if *opening == d.opening && m == method && selection::hex_slots(&params).contains(slot) => Some(*slot),
            _ => selection::hex_default_slot(&params),
        }
    }

    /// Why the last pick aimed at the Hex form's active box was refused, and that box, while the
    /// selection is the one refused: a new pick, or none, says nothing of it.
    pub(crate) fn hex_refusal(&self) -> Option<(selection::Slot, String)> {
        let slot = self.hex_slot()?;
        match &self.hex_slot {
            Some((_, _, s, Some((generation, why)))) if *s == slot && *generation == self.pick.generation => Some((slot, why.clone())),
            _ => None,
        }
    }

    /// Make `slot` the Hex form's active pick box, for its opening and method, with `refusal`: why
    /// the pick aimed at it was refused.
    pub(crate) fn set_hex_slot(&mut self, slot: selection::Slot, refusal: Option<String>) {
        let Some(d) = self.dialog.as_ref() else { return };
        let method = serde_json::from_str::<Value>(&d.text).ok().and_then(|p| p.get("method").and_then(Value::as_str).map(str::to_string));
        let refusal = refusal.map(|why| (self.pick.generation, why));
        self.hex_slot = Some((d.opening, method.unwrap_or_else(|| "auto".into()), slot, refusal));
    }

    /// What each hex method would use for the open Hex form (`mesh.hex.detect`), looked up once
    /// per model revision, display units and the parameters that change what the methods find;
    /// `None` for another form, or while its Picked row has no body yet.
    pub(crate) fn hex_detect(&mut self) -> Option<Arc<mesher_form::Detected>> {
        let d = self.dialog.as_ref().filter(|d| d.command == "mesh.hex.generate")?;
        let params = serde_json::from_str::<Value>(&d.text).ok()?;
        let query = Value::Object(mesher_form::detect_params(params.as_object()?)?);
        let key = (self.session.revision(), self.session.units().label(), query.to_string());
        if self.hex_detect.0.as_ref() != Some(&key) {
            // The quiet query, not the command: nothing is journalled, undone or reported.
            let found = fieldcraft_engine::cmd::hex_detect(&self.session, &query).map_err(|e| e.to_string());
            self.hex_detect = (Some(key), Some(Arc::new(found)));
        }
        self.hex_detect.1.clone()
    }

    /// The walls the open Midsurface form would make surfaces of (`geometry.midsurface.propose`),
    /// looked up once per model revision, display units and solid and largest thickness; `None`
    /// for another form, or while it has no solid.
    pub(crate) fn midsurface_proposal(&mut self) -> Option<Arc<midsurface_form::Proposed>> {
        let d = self.dialog.as_ref().filter(|d| d.command == midsurface_form::COMMAND)?;
        let params = serde_json::from_str::<Value>(&d.text).ok()?;
        let query = midsurface_form::query(params.as_object()?)?;
        let key = (self.session.revision(), self.session.units().label(), query.to_string());
        if self.mid_propose.0.as_ref() != Some(&key) {
            // The quiet query, not the command: nothing is journalled, undone or reported.
            let found = fieldcraft_engine::cmd::midsurface_proposal(&self.session, &query).map_err(|e| e.to_string());
            self.mid_propose = (Some(key), Some(Arc::new(found)));
        }
        self.mid_propose.1.clone()
    }

    /// The open Midsurface form's walls drawn over the scene: those it builds lit by thickness
    /// (one thickness in the accent, several along the contour scale), and the faces no surface
    /// stands for in the warning tint.
    fn midsurface_overlay(&mut self, s: &mut Scene, t: &theme::Tokens) {
        let Some(proposed) = self.midsurface_proposal() else { return };
        let Some(params) = self.dialog.as_ref().and_then(|d| serde_json::from_str::<Value>(&d.text).ok()) else { return };
        let Some(params) = params.as_object() else { return };
        let words = self.face_words();
        let card = midsurface_form::card(Some(&*proposed), params, self.session.units(), &words);
        let face = |f: &str| fieldcraft_model::GeometryRef::face(card.body.as_str(), f).ok().map(selection::Item::Geometry);
        let chosen: Vec<&midsurface_form::WallRow> = card.walls.iter().filter(|w| w.chosen).collect();
        let range = chosen.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), w| (lo.min(w.thickness), hi.max(w.thickness)));
        for w in chosen {
            let colour = midsurface_form::thickness_colour(w.thickness, range, &t.contour, t.accent);
            let items: Vec<selection::Item> = [w.a.as_str(), w.b.as_str()].into_iter().filter_map(face).collect();
            self.lit(s, &items, colour);
        }
        let uncovered: Vec<selection::Item> = card.uncovered.iter().filter_map(|u| face(&u.face)).collect();
        self.lit(s, &uncovered, t.warm);
    }

    /// The sketch curves the open Line Mesh form selects ([`line_selection`]), in the accent
    /// over everything: the chosen sketch's (only the curves it lists, when it lists some), or
    /// every sketch's until one is chosen. Returns where it drew them.
    fn line_overlay(&self, s: &mut Scene, selection: &LineSelection, t: &theme::Tokens) -> Aabb3 {
        let (Some(design), Some((sketch, curves))) = (self.session.design.as_deref(), selection) else { return Aabb3::EMPTY };
        scene::sketch_curves(s, design, sketch.as_deref(), curves.as_deref(), theme::rgb(t.accent), theme::rgb(t.on_accent))
    }

    /// Where the open Line Mesh form's curves are drawn: the bounds of the last drawing when it
    /// was for the form's selection now, else measured again, so Fit and Home frame what the
    /// form selects even before the overlay is drawn again.
    fn line_bounds(&self, text: &str) -> Aabb3 {
        let selection = line_selection(text);
        if self.line_preview.0 == line_key_of(&selection) {
            return self.line_preview.1;
        }
        let (Some(design), Some((sketch, curves))) = (self.session.design.as_deref(), &selection) else { return Aabb3::EMPTY };
        let black = fieldcraft_render::Rgb(0, 0, 0);
        scene::sketch_curves(&mut Scene::default(), design, sketch.as_deref(), curves.as_deref(), black, black)
    }

    /// The bounds of the sketch curves the open Line Mesh form draws; empty without that form.
    fn line_form_bounds(&self) -> Aabb3 {
        let form = self.dialog.as_ref().filter(|d| d.command == "mesh.line.generate");
        form.map_or(Aabb3::EMPTY, |d| self.line_bounds(&d.text))
    }

    /// The open Hex form's method drawn over the scene, on each body: the source faces in the
    /// accent and the targets in its light tint (an extrusion's picked target surfaces, on any
    /// body), an extrusion's direction (a sweep's path) as a dashed line from the source with its
    /// label and arrowhead in screen space ([`HexMark`]), a swept method's grid and layer lines
    /// ([`Self::swept_grid`]), a revolution's axis as a line across the part, and a mapped block's sides each in
    /// its own tint, a pair per axis colour.
    fn hex_overlay(&mut self, s: &mut Scene, t: &theme::Tokens) {
        let Some(detected) = self.hex_detect() else { return };
        let Ok(reply) = detected.as_ref() else { return };
        let Some(params) = self.dialog.as_ref().and_then(|d| serde_json::from_str::<Value>(&d.text).ok()) else { return };
        let Some(params) = params.as_object() else { return };
        let chosen = mesher_form::chosen(params);
        let units = self.session.units().clone();
        let bounds = self.display.1.bounds;
        let (accent, tint) = (t.accent, mesher_form::target_tint(t.accent));
        // The marks' outline: what reads on an accent fill.
        let halo = theme::rgb(t.on_accent);
        let ink = theme::rgb(t.overlay_text);
        let label = |s: &mut Scene, p: Vec3, text: String| s.labels.push(fieldcraft_render::SceneLabel { p, text, color: ink });
        let length = |v: f64| units.to_si(fieldcraft_model::units::Quantity::Length, v).ok();
        let xyz = |v: Option<&Value>| -> Option<[f64; 3]> {
            match v?.as_array()?.as_slice() {
                [x, y, z] => Some([x.as_f64()?, y.as_f64()?, z.as_f64()?]),
                _ => None,
            }
        };
        for body in mesher_form::bodies(reply) {
            let Some(name) = body.get("body").and_then(Value::as_str) else { continue };
            let Some((method, v)) = mesher_form::used(body, chosen) else { continue };
            let faces = |key: &str| -> Vec<selection::Item> {
                v.get(key)
                    .and_then(Value::as_array)
                    .into_iter()
                    .flatten()
                    .filter_map(Value::as_str)
                    .filter_map(|f| fieldcraft_model::GeometryRef::face(name, f).ok())
                    .map(selection::Item::Geometry)
                    .collect()
            };
            let point = |p: Option<&Value>| xyz(p).and_then(|p| Some(Vec3::from([length(p[0])?, length(p[1])?, length(p[2])?])));
            let points =
                |list: Option<&Value>| -> Vec<Vec3> { list.and_then(Value::as_array).into_iter().flatten().filter_map(|p| point(Some(p))).collect() };
            if let Some(grid) = v.get("grid") {
                self.swept_grid(s, name, method, grid, &point, theme::rgb(accent));
            }
            match method {
                "mapped" => {
                    // The sides come two per logical direction.
                    let axes = [t.axis_x, t.axis_y, t.axis_z];
                    for (i, side) in faces("sides").iter().enumerate() {
                        let Some(&colour) = axes.get(i / 2) else { break };
                        self.lit(s, std::slice::from_ref(side), if i % 2 == 0 { colour } else { mesher_form::target_tint(colour) });
                    }
                }
                "revolve" => {
                    if let (Some(p), Some(d)) = (point(v.pointer("/axis/point")), xyz(v.pointer("/axis/direction")))
                        && let Some((_, end)) = scene::axis_line(s, p, Vec3::from(d), &bounds, theme::rgb(accent), halo)
                    {
                        label(&mut *s, end, "Axis".into());
                    }
                }
                _ => {
                    // The faces over the model, so one on the hidden side still reads, and a dashed
                    // line from the source's centre to the target's.
                    let from = self.lit_over(s, &faces("source"), accent);
                    let surfaces: Vec<selection::Item> = params
                        .get("to_surface")
                        .and_then(Value::as_array)
                        .into_iter()
                        .flatten()
                        .filter(|_| method == "extrude")
                        .filter_map(|r| fieldcraft_model::GeometryRef::face(r.get("body")?.as_str()?, r.get("face")?.as_str()?).ok())
                        .map(selection::Item::Geometry)
                        .collect();
                    let targets = if surfaces.is_empty() { faces("target") } else { surfaces };
                    let to = self.lit_over(s, &targets, tint);
                    let reach = v.get("length").and_then(Value::as_f64);
                    let to = to.or_else(|| Some(from? + Vec3::from(xyz(v.get("direction"))?).normalized()? * length(reach?)?));
                    // A sweep's line follows its path; an extrusion's runs straight from the source.
                    let path = if method == "sweep" { points(v.get("path")) } else { from.into_iter().chain(to).collect() };
                    if let (Some(&a), Some(&b)) = (path.first(), path.last())
                        && path.len() > 1
                    {
                        for w in path.windows(2) {
                            if let [p, q] = w {
                                scene::dashed_line(s, *p, *q, theme::rgb(accent), halo);
                            }
                        }
                        let (tail, middle) = (path.get(path.len() - 2).copied().unwrap_or(a), polyline_middle(&path).unwrap_or(a));
                        self.hex_marks.push(HexMark { from: tail, to: b, middle, label: mesher_form::sweep_label(method, v, &units) });
                    }
                }
            }
        }
    }

    /// A swept method's preview `grid` (from the detection, its points read by `point`) on body
    /// `name`: the section's quads, and its outline at each layer boundary, carried along each
    /// node's path (an extrusion run to picked surfaces, or on a kept 2D mesh), carried along the
    /// path turning with it (a sweep, [`scene::path_frames`]) or turned about the axis (a
    /// revolution). A layered extrusion's layers are
    /// planes across the body, drawn as the body's section at each.
    fn swept_grid(
        &self,
        s: &mut Scene,
        name: &str,
        method: &str,
        grid: &Value,
        point: &dyn Fn(Option<&Value>) -> Option<Vec3>,
        colour: fieldcraft_render::Rgb,
    ) {
        let points =
            |list: Option<&Value>| -> Vec<Vec3> { list.and_then(Value::as_array).into_iter().flatten().filter_map(|p| point(Some(p))).collect() };
        let quads: Vec<[u32; 4]> = grid.get("quadrilaterals").and_then(|q| serde_json::from_value(q.clone()).ok()).unwrap_or_default();
        let nodes = points(grid.get("nodes"));
        // A node whose coordinates do not convert would shift every index after it.
        if grid.get("nodes").and_then(Value::as_array).is_none_or(|n| n.len() != nodes.len()) {
            return;
        }
        let numbers = |key: &str| -> Vec<f64> { grid.get(key).and_then(|f| serde_json::from_value(f.clone()).ok()).unwrap_or_default() };
        let node = |v: u32| nodes.get(v as usize).copied();
        match method {
            "extrude" => {
                let (ends, fractions) = (points(grid.get("ends")), numbers("fractions"));
                if ends.len() != nodes.len() {
                    return;
                }
                let planar = grid.get("run").is_none();
                let along = |k: usize, v: u32| Some(node(v)? + (ends.get(v as usize).copied()? - node(v)?) * *fractions.get(k)?);
                scene::layered_grid(s, &nodes, &quads, if planar { 0 } else { fractions.len() }, &along, colour);
                if planar
                    && let (Some(&start), Some(&end)) = (nodes.first(), ends.first())
                    && let Some((_, mesh, _)) = self.bodies.1.iter().find(|(n, ..)| n.name == name)
                {
                    let inner = fractions.get(1..fractions.len().saturating_sub(1)).unwrap_or_default();
                    scene::layer_sections(s, &mesh.positions, &mesh.triangles, start, end - start, inner, colour);
                }
            }
            "sweep" => {
                let path = points(grid.get("path"));
                let Some(frames) = scene::path_frames(&path) else { return };
                let carried = |k: usize, v: u32| scene::along_path(node(v)?, &path, &frames, k);
                scene::layered_grid(s, &nodes, &quads, path.len(), &carried, colour);
            }
            "revolve" => {
                let direction = grid.pointer("/axis/direction").and_then(|d| serde_json::from_value::<[f64; 3]>(d.clone()).ok());
                let (Some(point), Some(direction)) = (point(grid.pointer("/axis/point")), direction.and_then(|d| Vec3::from(d).normalized())) else {
                    return;
                };
                let angles = numbers("angles");
                let turned = |k: usize, v: u32| Some(scene::turned(node(v)?, point, direction, *angles.get(k)?));
                scene::layered_grid(s, &nodes, &quads, angles.len(), &turned, colour);
            }
            _ => {}
        }
    }

    /// `command` and `params` as the open form runs them: the Hex form's extrusion as
    /// `mesh.hex.extrude` when it keeps a 2D mesh on its source or ends on a picked surface
    /// ([`mesher_form::run_as`]), any other form as it is.
    fn routed(&mut self, command: &'static str, params: Value) -> (&'static str, Value) {
        if command != "mesh.hex.generate" {
            return (command, params);
        }
        let Some(detected) = self.hex_detect() else { return (command, params) };
        let routed = match (detected.as_ref(), params.as_object()) {
            (Ok(reply), Some(form)) => mesher_form::run_as(reply, form),
            _ => None,
        };
        routed.unwrap_or((command, params))
    }

    /// `items` lit over the scene in `colour`, translucent, with their outline drawn over
    /// everything (a face on the hidden side still reads); returns the centre of the faces lit.
    fn lit_over(&mut self, s: &mut Scene, items: &[selection::Item], colour: egui::Color32) -> Option<Vec3> {
        let mut m = Scene::default();
        let centre = self.lit(&mut m, items, colour);
        s.fills.extend(m.tris.into_iter().map(|tri| fieldcraft_render::SceneFill { tri, alpha: LIT_ALPHA }));
        s.on_top.extend(m.lines);
        centre
    }

    /// `items` lit over the scene in `colour`, as a selection is drawn; returns the centre of the
    /// faces lit (their area-weighted centroid).
    fn lit(&mut self, s: &mut Scene, items: &[selection::Item], colour: egui::Color32) -> Option<Vec3> {
        if items.is_empty() {
            return None;
        }
        let m = self.with_picker(|p| p.items_overlay(items, theme::rgb(colour)));
        let (moment, area) = m.tris.iter().fold((Vec3::ZERO, 0.0), |(c, a), t| {
            let w = 0.5 * (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]).len();
            (c + (t.p[0] + t.p[1] + t.p[2]) * (w / 3.0), a + w)
        });
        let centre = (area > 0.0).then(|| moment * (1.0 / area));
        s.tris.extend(m.tris);
        s.lines.extend(m.lines);
        centre
    }

    /// `text` from the engine with the faces and edges it names in backticks in the words the
    /// rest of the window uses ("Face 3 · bottom"): of the one body it names, else of the one body
    /// of the design, else each of the one body that has it; a name of no body stays as it is.
    pub(crate) fn in_words(&self, text: &str) -> String {
        if !text.contains('`') {
            return text.to_string();
        }
        let words = self.face_words();
        let bodies: std::collections::BTreeSet<&str> = words.keys().map(|(b, _)| b.as_str()).collect();
        let named: std::collections::BTreeSet<&str> = text.split('`').skip(1).step_by(2).filter(|t| bodies.contains(t)).collect();
        fn only<'a>(set: &std::collections::BTreeSet<&'a str>) -> Option<&'a str> {
            if set.len() == 1 { set.first().copied() } else { None }
        }
        if let Some(body) = only(&named).or_else(|| only(&bodies)) {
            return mesher_form::in_words(text, body, &words);
        }
        let unique = |face: &str| {
            let mut found = words.iter().filter(|((_, f), _)| f == face);
            let ((body, _), word) = found.next()?;
            found.next().is_none().then(|| format!("{word} of {body}"))
        };
        message::plain(text, &unique)
    }

    /// The drawn design faces in words ([`mesher_form::face_word`]: "Face 3 · bottom"), by body and
    /// persistent name, worked out once per display build from the faces' triangles: where a
    /// planar face lies comes from its normal and its body's longest extent.
    pub(crate) fn face_words(&self) -> Arc<mesher_form::FaceWords> {
        let key = self.display.0;
        let mut cache = self.face_words.borrow_mut();
        if cache.0 != key {
            let mut extents: std::collections::BTreeMap<u32, Aabb3> = std::collections::BTreeMap::new();
            // Per body and face tag: the sum of the triangles' normals times their areas, their area
            // and the sum of their heights times their areas.
            let mut faces: std::collections::BTreeMap<(u32, u32), ([f64; 3], f64, f64)> = std::collections::BTreeMap::new();
            for t in &self.display.1.surface_tris {
                let extent = extents.entry(t.body).or_insert(Aabb3::EMPTY);
                for p in t.p {
                    extent.add(p);
                }
                let area = 0.5 * (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]).len();
                let (sum, total, height) = faces.entry((t.body, t.face)).or_insert(([0.0; 3], 0.0, 0.0));
                *sum = [sum[0] + t.normal.x * area, sum[1] + t.normal.y * area, sum[2] + t.normal.z * area];
                *total += area;
                *height += area * (t.p[0].z + t.p[1].z + t.p[2].z) / 3.0;
            }
            let mut words = mesher_form::FaceWords::new();
            for (&(body, face), &(sum, area, height)) in &faces {
                let Some(names) = self.pick.names.get(body as usize) else { continue };
                let Some(name) = names.faces.get(face as usize) else { continue };
                let Some(extent) = extents.get(&body) else { continue };
                let d = extent.max - extent.min;
                let longest = [d.x, d.y, d.z].iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).map_or(0, |(k, _)| k);
                let below = area > 0.0 && height / area < extent.center().z;
                let word = mesher_form::face_word(face as usize, fieldcraft_geometry::places::place(sum, area, longest, below));
                words.insert((names.name.clone(), name.clone()), word);
            }
            *cache = (key, Arc::new(words));
        }
        cache.1.clone()
    }

    /// The open Solve Fluid form's memory estimate in a line, and why the run would be refused
    /// before it starts (or why there is no estimate), worked out once per form text and model
    /// revision.
    pub fn fluid_note(&self) -> Option<(String, Option<String>)> {
        let d = self.dialog.as_ref().filter(|d| d.command == "solve.fluid")?;
        let mut cache = self.fluid_note.borrow_mut();
        if !cache.0.as_ref().is_some_and(|(revision, text)| *revision == self.revision && *text == d.text) {
            let note = match serde_json::from_str::<Value>(&d.text)
                .map_err(|e| e.to_string())
                .and_then(|p| fieldcraft_engine::cmd::fluid_estimate(&self.session, &p).map_err(|e| e.to_string()))
            {
                Ok(e) => (e.summary(), e.problem),
                Err(e) => ("Memory: no estimate".into(), Some(e)),
            };
            *cache = (Some((self.revision, d.text.clone())), Some(note));
        }
        cache.1.clone()
    }

    /// The open Relax Nodes form's preview in a line: nodes moved and the region's quality.
    pub fn relax_note(&self) -> Option<String> {
        let p = self.relax_preview()?;
        let r = &p.relaxed;
        Some(format!(
            "Preview: {} nodes move (largest {:.3}); scaled Jacobian min {:.3} to {:.3}, edge ratio max {:.2} to {:.2}, invalid {} to {}",
            r.moved,
            r.max_displacement,
            r.before.min_quality,
            r.after.min_quality,
            r.before.max_edge_ratio,
            r.after.max_edge_ratio,
            r.before.invalid,
            r.after.invalid
        ))
    }

    /// Linear static steps of the model, by name, for the contact dialog and Check Model's
    /// one-click conversion to nonlinear static.
    pub(crate) fn linear_static_steps(&self) -> Vec<String> {
        self.session.model.steps().iter().filter(|s| matches!(s.procedure, fieldcraft_model::Procedure::Static {})).map(|s| s.name.clone()).collect()
    }

    /// Linear static steps to warn about while a contact dialog is open.
    pub(crate) fn contact_linear_steps(&self) -> Vec<String> {
        let Some(d) = self.dialog.as_ref() else { return Vec::new() };
        let contact = matches!(d.command, "interaction.contact.pair" | "interaction.contact.general" | "interaction.contact.edit")
            || (d.command == "interaction.contact.find"
                && serde_json::from_str::<Value>(&d.text).ok().and_then(|p| p.get("create").and_then(Value::as_bool)) == Some(true));
        if contact { self.linear_static_steps() } else { Vec::new() }
    }

    /// Switch linear static step `step` to a small-sliding, one-increment nonlinear static step
    /// via `model.step.edit`.
    pub(crate) fn make_step_nonlinear(&mut self, step: &str) -> Result<Value, String> {
        self.run(
            "model.step.edit",
            json!({
                "name": step,
                "procedure": {
                    "type": "nonlinear_static",
                    "nonlinear_geometry": false,
                    "initial_increment": 1.0,
                }
            }),
        )
    }

    /// Whether the Relax Nodes form is open.
    pub fn relaxing(&self) -> bool {
        self.dialog.as_ref().is_some_and(|d| d.command == "mesh.node.relax")
    }

    /// Whether the open Relax Nodes form relaxes listed faces: clicks in the view then pick faces
    /// instead of placing a sphere.
    pub fn relax_by_faces(&self) -> bool {
        self.dialog
            .as_ref()
            .filter(|d| d.command == "mesh.node.relax")
            .and_then(|d| serde_json::from_str::<Value>(&d.text).ok())
            .is_some_and(|p| p.get("faces").and_then(Value::as_array).is_some_and(|f| !f.is_empty()))
    }

    /// A length of the scene (metres) in the display units, as a form takes it.
    pub(crate) fn shown_length(&self, m: f64) -> f64 {
        fieldcraft_engine::results::shown(fieldcraft_model::units::Quantity::Length, m, self.session.units())
    }

    /// A point of the scene (metres) in the display units, as a form takes it.
    pub(crate) fn shown_point(&self, p: Vec3) -> [f64; 3] {
        [p.x, p.y, p.z].map(|c| self.shown_length(c))
    }

    /// A point given in the display units (an agent's) as a point of the scene, in metres.
    pub(crate) fn scene_point(&self, p: [f64; 3]) -> Vec3 {
        let [x, y, z] = p.map(|c| self.session.units().to_si(fieldcraft_model::units::Quantity::Length, c).unwrap_or(f64::NAN));
        Vec3::new(x, y, z)
    }

    /// Put the open Relax Nodes form's sphere at `at` (a click on the mesh); a sphere without a
    /// radius yet gets a twentieth of the mesh's size.
    pub fn relax_place(&mut self, at: Vec3) -> bool {
        let mut bounds = Aabb3::EMPTY;
        for n in self.session.model.nodes().values() {
            bounds.add(Vec3::from(n.xyz));
        }
        let size = bounds.diagonal();
        // The form is in the display units; the scene in metres.
        let (center, radius) = (self.shown_point(at), self.shown_length(size / 20.0));
        let Some(d) = self.dialog.as_mut().filter(|d| d.command == "mesh.node.relax") else { return false };
        let mut params = serde_json::from_str::<Value>(&d.text).ok().filter(Value::is_object).unwrap_or_else(|| json!({}));
        params["center"] = json!(center);
        if let Some(o) = params.as_object_mut() {
            for key in ["around_element", "nodes", "elements", "faces"] {
                o.remove(key);
            }
        }
        if params.get("radius").and_then(Value::as_f64).is_none_or(|r| !(r > 0.0)) && size > 0.0 && size.is_finite() {
            params["radius"] = json!(radius);
        }
        d.text = params.to_string();
        d.touched.insert("center".into());
        true
    }

    /// Scale the open Relax Nodes form's radius by `factor` (Alt + scroll over the view).
    pub fn relax_scale_radius(&mut self, factor: f64) -> bool {
        let Some(sphere) = self
            .dialog
            .as_ref()
            .filter(|d| d.command == "mesh.node.relax")
            .and_then(|d| serde_json::from_str::<Value>(&d.text).ok().and_then(|p| fieldcraft_engine::cmd::relax_sphere(&self.session, &p)))
        else {
            return false;
        };
        let radius = self.shown_length(sphere.1 * factor);
        let Some(d) = self.dialog.as_mut() else { return false };
        let mut params = serde_json::from_str::<Value>(&d.text).ok().filter(Value::is_object).unwrap_or_else(|| json!({}));
        params["radius"] = json!(radius);
        d.text = params.to_string();
        true
    }

    /// The datum the open datum form defines so far, drawn before OK.
    /// Worked out once per form text and model revision (a face centre costs a design query).
    fn datum_preview(&self) -> Option<fieldcraft_model::Datum> {
        let d = self.dialog.as_ref()?;
        let key = (self.revision, d.command, d.text.clone());
        let mut cache = self.preview.borrow_mut();
        if cache.0.as_ref() != Some(&key) {
            let params = serde_json::from_str::<Value>(&d.text).ok();
            let datum = params.and_then(|p| fieldcraft_engine::cmd::datum_preview(&self.session, d.command, &p));
            *cache = (Some(key), datum);
        }
        cache.1
    }

    /// Bring [`Self::section_preview`] up to the open form: worked out once per form text and model
    /// revision (a design edge costs a design query).
    fn update_section_preview(&self) {
        let mut cache = self.section_preview.borrow_mut();
        let Some(d) = self.dialog.as_ref().filter(|d| d.command == "view.section") else {
            if cache.key.is_some() {
                *cache = SectionPreview::default();
            }
            return;
        };
        // The input units count: a bare number is read in them, so a units change moves the plane.
        let units = self.session.input_units();
        if cache.key.as_ref().is_some_and(|(r, o, text, u)| (*r, *o, text, u) == (self.revision, d.opening, &d.text, units)) {
            return;
        }
        let params = serde_json::from_str::<Value>(&d.text).unwrap_or(Value::Null);
        let same_form = cache.key.as_ref().is_some_and(|(r, o, _, _)| (*r, *o) == (self.revision, d.opening));
        let last = cache.plane.filter(|_| same_form);
        let (plane, why) = match fieldcraft_engine::cmd::section_preview(&self.session, &params) {
            None => (None, None),
            Some(Ok(plane)) => (Some(plane), None),
            // Picks that make no plane yet leave the last one drawn.
            Some(Err(why)) => (last, Some(why)),
        };
        let refused = cache.refused.take();
        *cache = SectionPreview { key: Some((self.revision, d.opening, d.text.clone(), units.clone())), plane, why, refused };
    }

    /// The plane the open Section View form's picks place, drawn before OK; while they place none,
    /// the last one they did.
    pub fn section_preview(&self) -> Option<fieldcraft_render::section::Plane> {
        self.update_section_preview();
        self.section_preview.borrow().plane
    }

    /// Why the open Section View form's picks place no plane, in the form's words; or why what is selected
    /// now could not take the place of the picks the form holds, until either changes.
    pub(crate) fn section_refusal(&self) -> Option<String> {
        self.update_section_preview();
        let cache = self.section_preview.borrow();
        let now = |(opening, text, generation, _): &&(u64, String, u64, String)| {
            *generation == self.pick.generation && self.dialog.as_ref().is_some_and(|d| d.opening == *opening && d.text == *text)
        };
        cache.refused.as_ref().filter(now).map(|(.., why)| why.clone()).or_else(|| cache.why.clone())
    }

    /// The definition selected in the browser, when it has symbols.
    fn highlighted(&self) -> Option<(Definition, &str)> {
        let (def, name) = self.selected.as_ref()?;
        let def = def.symbols()?;
        Some((def, name.as_str()))
    }

    /// The setup's symbols for the viewport as drawn last frame (its height in points).
    pub fn symbols(&mut self) -> (u64, &Scene) {
        let height = self.viewport.rect.map_or(DEFAULT_VIEW_HEIGHT, |r| f64::from(r.height()));
        self.symbols_for(height, 1.0)
    }

    /// The setup's symbols at the size setting on screen (in points), for a view `height` pixels
    /// high at `pixels_per_point` ([`glyphs::unit_for`]) with the current camera: a layer of their own, rebuilt when the model, what
    /// is shown, the plot, the highlighted definition or the size changes, and while zooming
    /// only when the symbol unit moves to another quarter of a doubling (the mesh's scene is
    /// never rebuilt for it). Their nodes follow the drawn shape (a results plot's deformed one).
    pub fn symbols_for(&mut self, height: f64, pixels_per_point: f64) -> (u64, &Scene) {
        self.display();
        self.plot();
        let unit = glyphs::unit_for(&self.cam, height, self.ui.symbol_size, pixels_per_point).and_then(glyphs::quantise_unit);
        let mut h = std::hash::DefaultHasher::new();
        let external = self.external_drawn().is_some();
        external.hash(&mut h);
        let plot = self.plot.1.as_ref().map(|p| Arc::as_ptr(p) as usize);
        let show = self.ui.show();
        (self.revision, show, self.ui.result_symbols, self.ui.dark, theme::revision(), plot, unit.map(|u| u.0), self.highlighted()).hash(&mut h);
        let key = h.finish();
        if self.symbols.0 != Some(key) {
            self.prepare_step_glyphs();
            let t = theme::Tokens::get(self.ui.dark);
            let (drawn, displayed) = self.displayed_model();
            let mut s = Scene::default();
            let unit = unit.map_or(f64::NAN, |u| u.1);
            let d = self.visible_glyphs().map_or_else(Drawn::default, |glyphs| {
                scene::symbols(&mut s, glyphs, drawn, show, self.plot.1.is_some(), unit, displayed.extent(drawn), self.highlighted(), &t)
            });
            self.symbols = (Some(key), s, d);
        }
        (key, &self.symbols.1)
    }

    fn prepare_step_glyphs(&mut self) {
        if let Some(plot) = self.plot.1.as_ref().filter(|_| self.ui.result_symbols) {
            let key = (self.revision, plot.view.step.clone());
            if self.step_glyphs.0.as_ref() != Some(&key) {
                self.step_glyphs = (Some(key), self.session.glyphs(&self.display.1, Some(&plot.view.step)));
            }
        }
    }

    fn visible_glyphs(&self) -> Option<&Glyphs> {
        if fieldcraft_engine::external_view::visible(&self.session).is_some() {
            None
        } else if self.plot.1.is_some() {
            self.ui.result_symbols.then_some(&self.step_glyphs.1)
        } else {
            Some(&self.glyphs)
        }
    }

    fn displayed_model(&self) -> (&DisplayMesh, scene::Show) {
        let show = self.ui.show();
        self.plot.1.as_ref().map_or((&self.display.1, show), |p| (&p.display, scene::Show { mesh: true, ..show }))
    }

    /// A conservative box for clipping, including the undeformed and displaced positions.
    fn drawn_bounds(&self) -> Aabb3 {
        if self.external_drawn().is_some() {
            return self.external_bounds;
        }
        let mut bounds = self.display.1.bounds;
        if let Some(p) = &self.plot.1 {
            bounds.union(p.display.bounds);
            if let Some(f) = &p.flow {
                bounds.union(f.bounds());
            }
        }
        bounds.union(self.line_form_bounds());
        bounds
    }

    /// Whole-model framing and orbit include visible anchors. Datums follow the geometry's extent.
    fn framing_bounds(&mut self) -> Aabb3 {
        if fieldcraft_engine::external_view::visible(&self.session).is_some() {
            return self.external_bounds;
        }
        self.prepare_step_glyphs();
        let (drawn, show) = self.displayed_model();
        let mut bounds = show.extent(drawn);
        if let Some(glyphs) = self.visible_glyphs() {
            bounds.union(glyphs.anchor_bounds(drawn, show.glyphs(), bounds));
        }
        bounds.union(self.line_form_bounds());
        if let Some(f) = self.plot.1.as_ref().and_then(|p| p.flow.as_ref()) {
            bounds.union(f.bounds());
        }
        bounds
    }

    /// A render of the viewport's scene with the current camera and the selection, as PNG
    /// bytes, `w` × `h` pixels at `pixels_per_point`: symbols, lines and nodes are as large as
    /// in a window of that scale (#285). Drawn with the viewport's pipelines on the window's
    /// device when there is one, else (or when the GPU fails) by the CPU rasterizer, with why;
    /// the second value says which.
    pub fn render_png(&mut self, w: usize, h: usize, pixels_per_point: f64) -> Result<(Vec<u8>, fieldcraft_gpu::Renderer), String> {
        let cam = self.cam;
        let (_, overlay) = self.overlay();
        self.symbols_for(h as f64, pixels_per_point);
        self.scene();
        let scaled;
        let (scene, symbols, overlay) = if pixels_per_point == 1.0 {
            (&self.scene.1, &self.symbols.1, &*overlay)
        } else {
            let (mut scene, mut symbols, mut overlay) = (self.scene.1.clone(), self.symbols.1.clone(), (*overlay).clone());
            for s in [&mut scene, &mut symbols, &mut overlay] {
                s.scale_marks(pixels_per_point);
            }
            scaled = (scene, symbols, overlay);
            (&scaled.0, &scaled.1, &scaled.2)
        };
        #[cfg(not(target_arch = "wasm32"))]
        let why = match &self.capturer {
            Ok(Some(c)) => {
                let (pw, ph) = (u32::try_from(w).unwrap_or(u32::MAX), u32::try_from(h).unwrap_or(u32::MAX));
                match c.rgba(scene, &[symbols, overlay], &cam, pw, ph) {
                    Ok(px) => {
                        let png = fieldcraft_render::png(w, h, &px).ok_or("the picture could not be encoded")?;
                        return Ok((png, fieldcraft_gpu::Renderer::Gpu { adapter: c.adapter.clone(), tier: c.tier, samples: c.samples() }));
                    }
                    Err(e @ fieldcraft_gpu::GpuError::Size(_)) => return Err(e.to_string()),
                    Err(e) => Some(e.to_string()),
                }
            }
            Ok(None) => None,
            Err(e) => Some(e.clone()),
        };
        #[cfg(target_arch = "wasm32")]
        let why = None;
        let png = fieldcraft_render::render_layers_png(scene, &[symbols, overlay], &cam, w, h).map_err(|e| e.to_string())?;
        Ok((png, fieldcraft_gpu::Renderer::Cpu { why }))
    }

    /// The geometry tags behind the drawn mesh, read again when the model changed.
    fn pick_index(&mut self) -> Arc<selection::Index> {
        self.display();
        if self.pick.index.0 != Some(self.revision) {
            let hidden = self.session.hidden_elements();
            self.pick.index = (Some(self.revision), Arc::new(selection::Index::new(&self.session.model, &self.display.1, &hidden)));
        }
        self.pick.index.1.clone()
    }

    /// Run `f` with the picker of what the viewport draws: a results plot's elements, or the
    /// model's elements and its geometry where no element faces cover it (as [`scene::build`]).
    pub fn with_picker<R>(&mut self, f: impl FnOnce(&selection::Picker) -> R) -> R {
        // An imported grid owns its point and cell numbers. They never address the model's
        // nodes, faces or geometry, including in programmatic viewport selections.
        if self.external_drawn().is_some() {
            return f(&selection::Picker {
                display: &DisplayMesh::default(),
                names: &[],
                model: &self.session.model,
                index: &selection::Index::default(),
                elements: false,
                geometry: false,
                curves: false,
                section: None,
                caps: &[],
            });
        }
        let index = self.pick_index();
        let plot = self.plot();
        let (show_mesh, show_geometry) = (self.ui.show_mesh, self.ui.show_geometry);
        let display = plot.as_ref().map_or(&self.display.1, |p| &p.display);
        let mesh_faces = show_mesh && display.covers_geometry();
        // A section view's caps, where the drawn mesh is cut (#1591); a wireframe body's are not
        // drawn outside a results plot, as its faces.
        let caps = match (&self.session.section, show_mesh) {
            (Some(plane), true) => {
                let mut skipped = self.session.hidden_elements();
                if plot.is_none() {
                    skipped.extend(self.session.wire_elements());
                }
                fieldcraft_render::section::mesh_caps(&self.session.model, &|l| display.node_position(l), &skipped, plane)
            }
            _ => Vec::new(),
        };
        let picker = selection::Picker {
            display,
            names: &self.pick.names,
            model: &self.session.model,
            index: &index,
            elements: show_mesh,
            geometry: show_geometry && !mesh_faces,
            curves: show_geometry,
            section: self.session.section,
            caps: &caps,
        };
        f(&picker)
    }

    /// The viewport's projection as drawn last frame (`None` before it was drawn).
    pub fn projector(&mut self) -> Option<fieldcraft_render::pick::Projector> {
        let rect = self.viewport.rect?;
        let radius = self.scene().1.radius;
        Some(fieldcraft_render::pick::Projector::new(&self.cam, f64::from(rect.width()), f64::from(rect.height()), radius))
    }

    /// The nearest drawn point under window point `at`: the pick ray's first hit on the results
    /// plot when one shows, else on the shown elements' faces or the design's surfaces.
    pub fn surface_point(&mut self, at: egui::Pos2) -> Option<Vec3> {
        self.surface_hit(at).map(|(p, _)| p)
    }

    /// [`Self::surface_point`], and whether it may be on an element's face (not on a body drawn beside
    /// the mesh of a result plot, which does not deform).
    fn surface_hit(&mut self, at: egui::Pos2) -> Option<(Vec3, bool)> {
        if self.external_drawn().is_some() {
            return None;
        }
        let rect = self.viewport.rect.filter(|r| r.contains(at))?;
        let (o, d) = self.cam.ray(f64::from(at.x - rect.left()), f64::from(at.y - rect.top()), f64::from(rect.width()), f64::from(rect.height()));
        let mut deforms = true;
        let t = if let Some(plane) = self.session.section {
            self.section_hit(&plane, o, d)
        } else if let Some(plot) = self.plot() {
            // A result plot's faces are drawn with the Mesh toggle off too (only their edges go).
            let face = plot.display.hit_element_face(o, d).map(|h| h.t);
            let beside = self.ui.show_geometry.then(|| plot.display.hit_context_surface(o, d)).flatten().map(|h| h.t);
            deforms = beside.is_none_or(|b| face.is_some_and(|f| f <= b));
            face.into_iter().chain(beside).min_by(f64::total_cmp)
        } else {
            // Whatever is drawn, a body shown beside a mesh included.
            let (mesh, geometry) = (self.ui.show_mesh, self.ui.show_geometry);
            let display = self.display();
            let faces = mesh.then(|| display.hit_element_face(o, d)).flatten().map(|h| h.t);
            let surface = geometry.then(|| display.hit_surface(o, d)).flatten().map(|h| h.t);
            faces.into_iter().chain(surface).min_by(f64::total_cmp)
        }?;
        let p = o + d * t;
        p.is_finite().then_some((p, deforms))
    }

    /// [`Self::surface_point`] on the part as it is modelled: on a deformed plot, the same point of the
    /// undeformed face.
    pub(crate) fn part_point(&mut self, at: egui::Pos2) -> Option<Vec3> {
        let (p, deforms) = self.surface_hit(at)?;
        let Some(plot) = self.plot().filter(|_| deforms) else { return Some(p) };
        // The bodies drawn beside the mesh have no element faces, and do not move.
        Some(plot.display.carried(p, |n| self.session.model.node(n).map(|n| Vec3::from(n.xyz))).unwrap_or(p))
    }

    /// A point as a command's parameter, in the display units.
    pub(crate) fn point_param(&self, p: Vec3) -> Option<Value> {
        let units = self.session.units();
        let shown = [p.x, p.y, p.z].map(|x| units.express(fieldcraft_model::units::Quantity::Length, x).ok());
        if let [Some(x), Some(y), Some(z)] = shown { Some(json!([x, y, z])) } else { None }
    }

    /// Where the selected face was clicked, when it is all that is selected.
    fn clicked_near(&self) -> Option<Value> {
        let (item, p) = self.pick.clicked.as_ref()?;
        let face = match item {
            selection::Item::Face(_) => true,
            selection::Item::Geometry(g) => matches!(g.entity, fieldcraft_model::Entity::Face(_)),
            _ => false,
        };
        let only = self.pick.selection.items().iter().eq(std::iter::once(item));
        if face && only { self.point_param(*p) } else { None }
    }

    /// On a section view, the distance along ray `o + t d` to the first point drawn on the kept
    /// side (#1591), its caps included, as a click there would land: a result plot's faces and
    /// caps (drawn with the Mesh toggle off too: only their edges go) or the shown elements'
    /// faces and caps, and the shown geometry with its caps as it is drawn: every body while no
    /// element faces are, else the bodies beside the mesh (not the design under the meshed ones).
    /// The surface a grid solve is sampled on has no elements: its cap closes it as drawn, with
    /// the Mesh toggle on ([`fieldcraft_engine::view::cut_scene`]).
    fn section_hit(&mut self, plane: &fieldcraft_render::section::Plane, o: Vec3, d: Vec3) -> Option<f64> {
        let index = self.pick_index();
        let plot = self.plot();
        let display = plot.as_ref().map_or(&self.display.1, |p| &p.display);
        let faces = (plot.is_some() || self.ui.show_mesh) && !display.tris.is_empty();
        let caps = if faces {
            fieldcraft_render::section::mesh_caps(&self.session.model, &|l| display.node_position(l), &self.session.hidden_elements(), plane)
        } else {
            Vec::new()
        };
        let picker = selection::Picker {
            display,
            names: &self.pick.names,
            model: &self.session.model,
            index: &index,
            elements: faces,
            geometry: false,
            curves: false,
            section: Some(*plane),
            caps: &caps,
        };
        let mesh = picker.first_hit(o, d);
        // The caps that close surfaces rather than elements lie on the plane, where the ray meets
        // it: at an end of the kept span.
        let mut closing: Vec<[Vec3; 3]> = Vec::new();
        if self.ui.show_mesh {
            let sampled = display.tris.iter().filter(|t| t.element >= fieldcraft_engine::results::GRID_LABELS).map(|t| t.p);
            closing.extend(fieldcraft_render::section::surface_caps(sampled, plane));
        }
        if self.ui.show_geometry {
            for body in (0..display.bodies).filter(|b| !faces || display.is_context(*b)) {
                let tris = display.surface_tris.iter().filter(|t| t.body == body).map(|t| t.p);
                closing.extend(fieldcraft_render::section::surface_caps(tris, plane));
            }
        }
        let cap = fieldcraft_render::pick::first_hit(o, d, closing).map(|h| h.t);
        let geometry = if self.ui.show_geometry {
            selection::kept_span(plane, o, d).and_then(|(t0, t1)| {
                let drawn = display.surface_tris.iter().filter(|s| !faces || display.is_context(s.body)).map(|s| s.p);
                let h = fieldcraft_render::pick::first_hit(o + d * t0, d, drawn)?;
                (h.t + t0 <= t1).then_some(h.t + t0)
            })
        } else {
            None
        };
        mesh.into_iter().chain(cap).chain(geometry).min_by(f64::total_cmp)
    }

    /// What an orbit that starts on empty space turns about: the centre of what is drawn (the
    /// target when nothing is).
    pub fn drawn_centre(&mut self) -> Vec3 {
        self.scene();
        let b = self.framing_bounds();
        if b.is_empty() || !b.center().is_finite() { self.cam.target } else { b.center() }
    }

    /// What a click at window point `at` would pick with the current filter.
    pub fn pick_at(&mut self, at: egui::Pos2) -> Option<selection::Item> {
        let rect = self.viewport.rect.filter(|r| r.contains(at))?;
        let proj = self.projector()?;
        let filter = self.pick_filter();
        let local = [f64::from(at.x - rect.left()), f64::from(at.y - rect.top())];
        self.with_picker(|p| p.pick(&proj, local, filter))
    }

    /// Change the selection by `items` (see [`selection::Mode`]); the status bar says what is
    /// selected.
    pub fn select(&mut self, items: impl IntoIterator<Item = selection::Item>, mode: selection::Mode) {
        self.select_found(items, mode, false);
    }

    /// [`Self::select`] of `items` a search found; `capped` when it listed only some of what it
    /// found (`mesh.on_geometry`'s `capped`), which marks the selection capped as one cut at
    /// [`selection::MAX_SELECTION`] is.
    pub(crate) fn select_found(&mut self, items: impl IntoIterator<Item = selection::Item>, mode: selection::Mode, capped: bool) {
        if self.pick.selection.apply(items, mode) {
            self.pick.generation = self.pick.generation.wrapping_add(1);
        }
        if capped {
            self.pick.selection.mark_capped();
        }
        // The filter label follows what the selection holds (a seed picked in the browser selects
        // its edge whatever the filter was, #341).
        if let Some(f) = self.pick.selection.filter() {
            self.pick.filter = f;
        }
        // A pick into an open form shows in the form.
        if self.form_takes_picks() {
            return;
        }
        let mut text = format!("Selected: {}", self.pick.selection.summary());
        if self.pick.selection.capped() {
            text.push_str(&format!(" (at most {} items)", selection::MAX_SELECTION));
        }
        self.set_status(text, false);
    }

    pub fn clear_selection(&mut self) {
        // A capped selection toggled off is empty but keeps its mark, and the status its "at most",
        // until it is cleared.
        let had = !self.pick.selection.is_empty() || self.pick.selection.capped();
        self.pick.selection.clear();
        if had {
            self.pick.generation = self.pick.generation.wrapping_add(1);
            if !self.form_takes_picks() {
                self.set_status("Selection cleared", false);
            }
        }
    }

    /// Whether the open form takes the view's picks (New Set, or a form with a pick target).
    fn form_takes_picks(&self) -> bool {
        self.dialog.as_ref().is_some_and(|d| {
            set_form::is_set_form(d.command) || serde_json::from_str::<Value>(&d.text).is_ok_and(|p| selection::target(d.command, &p).is_some())
        })
    }

    /// `item` in words: a design face, edge or vertex as the forms name it ("Face 2 · top of
    /// Beam", [`Self::place_words`]), anything else as [`selection::Item::describe`] says it.
    pub(crate) fn item_words(&self, item: &selection::Item) -> String {
        if let selection::Item::Geometry(g) = item
            && let Some(word) = self.place_words(g)
        {
            return format!("{word} of {}", g.body);
        }
        item.describe()
    }

    /// A design face, edge or vertex in words: "Face 2 · top", "Edge between Face 2 · top and
    /// Face 6 · end, 10 mm", "Corner of Face 1 · bottom, Face 2 · side and Face 6 · end"
    /// ([`mesher_form::joined_word`]); `None` for a whole body or a face without words.
    pub(crate) fn place_words(&self, g: &fieldcraft_model::GeometryRef) -> Option<String> {
        use fieldcraft_model::Entity;
        let words = self.face_words();
        match &g.entity {
            Entity::Face(name) => words.get(&(g.body.clone(), name.clone())).cloned(),
            Entity::Edge(name) => {
                let units = self.session.units();
                let length = self.edge_length(&g.body, name).and_then(|l| units.express(fieldcraft_model::units::Quantity::Length, l).ok());
                let length =
                    length.map(|l| format!("{} {}", describe::quantity(describe::sig3(l)), units.symbol(fieldcraft_model::units::Quantity::Length)));
                Some(mesher_form::joined_word(&words, &g.body, false, name, length.as_deref()))
            }
            Entity::Vertex(name) => Some(mesher_form::joined_word(&words, &g.body, true, name, None)),
            Entity::Body => None,
        }
    }

    /// The length (SI) of edge `name` of design body `body` along its drawn polyline; `None`
    /// when it is not drawn.
    fn edge_length(&self, body: &str, name: &str) -> Option<f64> {
        let (names, mesh, _) = self.bodies.1.iter().find(|(n, ..)| n.name == body)?;
        let points = mesh.edges.get(names.edges.iter().position(|e| e == name)?)?;
        let segment = |w: &[[f64; 3]]| match w {
            [a, b] => ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt(),
            _ => 0.0,
        };
        Some(points.windows(2).map(segment).sum())
    }

    /// Close the probe (a click on empty space, the probe's close button); true when one was open.
    /// A probe of another step, mode or frame (not drawn) goes too, without a word.
    pub fn close_probe(&mut self) -> bool {
        let shown = self.shown_probe().is_some();
        self.probe = None;
        if shown {
            self.set_status("Probe closed", false);
        }
        shown
    }

    /// The probe when the viewport draws it: one read on the step, mode and frame shown.
    pub fn shown_probe(&mut self) -> Option<&Probe> {
        let plot = self.plot()?;
        self.probe.as_ref().filter(|p| p.shows_on(&plot))
    }

    /// Whether a definition or seed is selected in the browser that a click in the view or Esc
    /// deselects. Not with a form open: it may be the one the form edits or starts from.
    pub(crate) fn browser_selection_clears(&self) -> bool {
        self.dialog.is_none() && (self.selected.is_some() || self.selected_seed.is_some())
    }

    /// Deselect the definition or seed selected in the browser, and with it its highlight in the
    /// view, when [`Self::browser_selection_clears`]; whether it did.
    pub(crate) fn clear_browser_selection(&mut self) -> bool {
        let clears = self.browser_selection_clears();
        if clears {
            self.selected = None;
            self.selected_seed = None;
            self.set_status("Selection cleared", false);
        }
        clears
    }

    /// Clear what the user picked in the viewport, the selection and the probe, and what is
    /// selected in the browser: Esc, Clear selection and the selection bar's close button.
    pub fn clear_picks(&mut self) {
        let browser = self.prompt.is_none() && self.clear_browser_selection();
        let selected = browser || !self.pick.selection.is_empty();
        self.clear_selection();
        if self.close_probe() && selected {
            self.set_status("Selection cleared, probe closed", false);
        }
    }

    /// Pick at window point `at` and change the selection by it; a plain click on nothing clears
    /// the selection, and any plain click deselects what is selected in the browser. Returns what
    /// was picked.
    pub fn select_at(&mut self, at: egui::Pos2, mode: selection::Mode) -> Option<selection::Item> {
        // A click where the hover was just worked out picks what is highlighted.
        let key = (Some(at), self.cam, self.scene_key(), self.pick_filter(), self.viewport.rect);
        let current = self.pick.hover_key == Some(key);
        let item = if current { self.pick.hover.clone() } else { self.pick_at(at) };
        if mode == selection::Mode::Replace {
            self.clear_browser_selection();
        }
        match &item {
            Some(i) => {
                let (point, generation) = (self.part_point(at), self.pick.generation);
                self.pick.clicked = point.map(|p| (i.clone(), p));
                let (tool, filter) = (self.pick.tool.clone(), self.pick_filter());
                let items = self.with_picker(|p| tool.refine(p, filter, vec![i.clone()]));
                self.select_picked(items, mode);
                // Another point of what was selected already: Look At takes the point too.
                if self.pick.generation == generation
                    && let Some(d) = self.dialog.as_ref().filter(|d| d.picks_seen == Some(generation))
                    && let Ok(params) = serde_json::from_str::<Value>(&d.text)
                    && selection::target(d.command, &params) == Some(selection::Target::Look)
                {
                    self.fill_form_picks(selection::Target::Look, &params);
                }
            }
            None if mode == selection::Mode::Replace => self.clear_selection(),
            None => {}
        }
        item
    }

    /// Select what is visible inside the box between window points `a` and `b` (nodes, element
    /// faces or elements, with the filter); returns how many items it held.
    pub fn select_box(&mut self, a: egui::Pos2, b: egui::Pos2, mode: selection::Mode) -> usize {
        let (Some(rect), Some(proj)) = (self.viewport.rect, self.projector()) else { return 0 };
        let filter = self.pick_filter();
        let r = [a.x - rect.left(), a.y - rect.top(), b.x - rect.left(), b.y - rect.top()].map(f64::from);
        let tool = self.pick.tool.clone();
        let items = self.with_picker(|p| tool.refine(p, filter, p.pick_box(&proj, r, filter, tool.through)));
        let n = items.len();
        if mode == selection::Mode::Replace {
            self.clear_browser_selection();
        }
        self.select_picked(items, mode);
        n
    }

    /// Set what is under the pointer (`None` when nothing, or the pointer is elsewhere).
    pub fn set_hover(&mut self, item: Option<selection::Item>) {
        if self.pick.hover != item {
            self.pick.hover = item;
            self.pick.hover_generation = self.pick.hover_generation.wrapping_add(1);
        }
    }

    /// Highlight `items` as hovered (the faces of a Feature Graph row under the pointer; empty:
    /// none).
    pub fn set_feature_hover(&mut self, items: Vec<selection::Item>) {
        if self.pick.feature_hover != items {
            self.pick.feature_hover = items;
            self.pick.hover_generation = self.pick.hover_generation.wrapping_add(1);
        }
    }

    /// The selection and the hover drawn over the scene in the theme's highlight colours,
    /// rebuilt when either or the scene changes; and its key.
    pub fn overlay(&mut self) -> (u64, Arc<Scene>) {
        let hash = |v: &dyn Fn(&mut std::hash::DefaultHasher)| {
            let mut h = std::hash::DefaultHasher::new();
            v(&mut h);
            h.finish()
        };
        let scene = self.scene_key();
        if self.external_drawn().is_some() {
            if self.pick.overlay.0 != Some(scene) {
                self.pick.overlay = (Some(scene), Arc::new(Scene::default()));
            }
            return (scene, self.pick.overlay.1.clone());
        }
        let set = self.selected_set();
        let cut = self.partition_preview();
        let merge = self.merge_preview();
        let relax_key = self.dialog.as_ref().filter(|d| d.command == "mesh.node.relax").map(|d| d.text.clone());
        let move_key = self.dialog.as_ref().filter(|d| d.command == node_move::COMMAND).map(|d| (d.text.clone(), self.node_move_pending()));
        let hex_key = self.dialog.as_ref().filter(|d| d.command == "mesh.hex.generate").map(|d| d.text.clone());
        let mid_key = self.dialog.as_ref().filter(|d| d.command == midsurface_form::COMMAND).map(|d| d.text.clone());
        // Only what the Line Mesh form selects redraws its curves, not its size or element kind.
        let line_key = self.dialog.as_ref().filter(|d| d.command == "mesh.line.generate").map(|d| line_selection(&d.text));
        // Over result contours the selection is an outline, as the hover is (#207).
        let fill = self.plot.1.is_none();
        let selected =
            hash(&|h| (scene, self.pick.generation, &set, &cut, &*merge, &relax_key, &move_key, &hex_key, &mid_key, &line_key, fill).hash(h));
        let key = hash(&|h| (selected, self.pick.hover_generation).hash(h));
        if self.pick.overlay.0 == Some(key) {
            return (key, self.pick.overlay.1.clone());
        }
        let t = theme::Tokens::get(self.ui.dark);
        // The selection's part is kept while only the hover changes.
        if self.pick.selected_overlay.0 != Some(selected) {
            self.hex_marks.clear();
            let sel = std::mem::take(&mut self.pick.selection);
            let mut s = self.with_picker(|p| p.overlay(&sel, None, theme::rgb(t.pick_selected), theme::rgb(t.pick_hover)));
            self.pick.selection = sel;
            if !fill {
                s.tris.clear();
            }
            // The set selected in the browser: its members in the highlight of selected symbols.
            if let Some(items) = set.as_ref().and_then(|name| self.set_items(name)) {
                let highlight = t.glyph_colors().highlight;
                let m = self.with_picker(|p| p.items_overlay(&items, highlight));
                s.tris.extend(m.tris);
                s.lines.extend(m.lines);
                s.points.extend(m.points);
            }
            // The bodies the open Partition form would cut (#347).
            if !cut.is_empty() {
                let items: Vec<selection::Item> = cut
                    .iter()
                    .filter_map(|b| fieldcraft_model::GeometryRef::new(b.as_str(), fieldcraft_model::Entity::Body).ok())
                    .map(selection::Item::Geometry)
                    .collect();
                let m = self.with_picker(|p| p.items_overlay(&items, theme::rgb(t.pick_hover)));
                s.tris.extend(m.tris);
                s.lines.extend(m.lines);
            }
            // The nodes the open Merge Nodes form would merge (#234).
            if !merge.is_empty() {
                let items: Vec<selection::Item> = merge.iter().map(|&n| selection::Item::Node(n)).collect();
                let m = self.with_picker(|p| p.items_overlay(&items, theme::rgb(t.pick_hover)));
                s.points.extend(m.points);
            }
            // The Relax Nodes sphere and its preview (#398).
            if relax_key.is_some() {
                self.relax_overlay(&mut s, &t);
            }
            // The Move Nodes preview: the ghost, the moved elements and the sphere.
            if move_key.is_some() {
                self.node_move_overlay(&mut s, &t);
            }
            // What the open Hex form's method uses.
            if fill && hex_key.is_some() {
                self.hex_overlay(&mut s, &t);
            }
            // The walls the open Midsurface form makes surfaces of, and what it cannot cover.
            if fill && mid_key.is_some() {
                self.midsurface_overlay(&mut s, &t);
            }
            // The sketch curves the open Line Mesh form meshes, framed when nothing else is drawn
            // yet (a design of sketches alone).
            let preview = match &line_key {
                Some(selection) => (line_key_of(selection), self.line_overlay(&mut s, selection, &t)),
                None => (0, Aabb3::EMPTY),
            };
            if self.line_preview.1.is_empty() && !preview.1.is_empty() && self.display().bounds.is_empty() {
                // A pending Home (a new document's) stays Home.
                self.reframe = framing::Reframe::merge(self.reframe, framing::Reframe::Fit);
            }
            self.line_preview = preview;
            self.pick.selected_overlay = (Some(selected), Arc::new(s));
        }
        let mut s = (*self.pick.selected_overlay.1).clone();
        if let Some(hover) = self.pick.hover.clone() {
            let h = self.with_picker(|p| p.hover(&hover, theme::rgb(t.pick_hover), fill));
            s.tris.extend(h.tris);
            s.lines.extend(h.lines);
            s.points.extend(h.points);
        }
        if !self.pick.feature_hover.is_empty() {
            let items = self.pick.feature_hover.clone();
            let h = self.with_picker(|p| p.items_overlay(&items, theme::rgb(t.pick_hover)));
            s.tris.extend(h.tris);
            s.lines.extend(h.lines);
        }
        self.pick.overlay = (Some(key), Arc::new(s));
        (key, self.pick.overlay.1.clone())
    }

    /// The open Relax Nodes form drawn over the scene: its sphere of influence, translucent, and
    /// the edges of the elements it changes at their relaxed positions.
    fn relax_overlay(&self, s: &mut Scene, t: &theme::Tokens) {
        let sphere = self
            .dialog
            .as_ref()
            .and_then(|d| serde_json::from_str::<Value>(&d.text).ok())
            .and_then(|p| fieldcraft_engine::cmd::relax_sphere(&self.session, &p));
        if let Some((c, r)) = sphere {
            scene::sphere(s, Vec3::from(c), r, theme::rgb(t.pick_hover));
        }
        let Some(p) = self.relax_preview() else { return };
        let model = &self.session.model;
        let at = |n: u32| p.relaxed.positions.get(&n).copied().or_else(|| model.node(n).map(|x| x.xyz)).map(Vec3::from);
        let color = theme::rgb(t.pick_selected);
        for e in model.elements().values().filter(|e| e.nodes.iter().any(|n| p.relaxed.positions.contains_key(n))) {
            for edge in e.kind.edges() {
                let ends = (edge.first().and_then(|&i| e.nodes.get(i)), edge.get(1).and_then(|&i| e.nodes.get(i)));
                if let (Some(&a), Some(&b)) = ends
                    && let (Some(a), Some(b)) = (at(a), at(b))
                {
                    s.lines.push(fieldcraft_render::SceneLine { a, b, color, width: 1.5 });
                }
            }
        }
        for x in p.relaxed.positions.values() {
            s.points.push(fieldcraft_render::ScenePoint { p: Vec3::from(*x), color, size: 4.0 });
        }
    }

    /// The seed on `on` (an edge or face), if it has one.
    pub fn seed(&self, on: &fieldcraft_model::GeometryRef) -> Option<&fieldcraft_model::Seed> {
        self.session.model.seed(on)
    }

    /// Select (or with `None` deselect) a definition in the browser, as a click on its row does:
    /// its properties take the first place on the right.
    pub fn select_definition(&mut self, selected: Option<(browser::Def, String)>) {
        if selected.is_some() {
            crate::context::opened(self, crate::context::Opened::Selection);
        }
        crate::context::mark_selected(self, selected);
    }

    /// Select what `mesh.check.duplicates` reported: the coincident nodes, the repeated elements
    /// and the faces of cracks.
    fn select_duplicates(&mut self, v: &Value) {
        let label = |x: &Value| x.as_u64().and_then(|l| u32::try_from(l).ok());
        let mut items: Vec<selection::Item> = Vec::new();
        for pair in v["coincident"].as_array().into_iter().flatten() {
            items.extend(pair.as_array().into_iter().flatten().take(2).filter_map(label).map(selection::Item::Node));
        }
        for group in v["duplicate_elements"].as_array().into_iter().flatten() {
            items.extend(group.as_array().into_iter().flatten().filter_map(label).map(selection::Item::Element));
        }
        items.extend(v["cracks"].as_array().into_iter().flatten().filter_map(|f| serde_json::from_value(f.clone()).ok()).map(selection::Item::Face));
        if items.is_empty() {
            self.clear_selection();
        } else {
            self.select(items, selection::Mode::Replace);
        }
    }

    /// Select the Mesh node in the browser: how the current mesh was made, on the right.
    pub fn select_mesh(&mut self) {
        crate::context::opened(self, crate::context::Opened::Selection);
        self.selected = None;
        self.selected_seed = None;
        self.selected_mesh = true;
    }

    /// The edit form of definition `name` of `kind`, filled in: a datum as it was made
    /// ([`Self::datum_made`]), else as the model holds it ([`browser::Def::edit`]).
    pub(crate) fn def_edit(&self, kind: browser::Def, name: &str) -> Option<(String, Value)> {
        let made = (kind == browser::Def::Datum).then(|| self.datum_made(name)).flatten();
        made.or_else(|| kind.edit(&self.session.model, name, self.session.units()))
    }

    /// Datum `name` as it was made: its edit command with the `by` of the latest step that made or
    /// redefined it (under this name or one it was renamed from), in the display units. `None`
    /// when the journal does not hold that step, or when a datum that `by` names was redefined
    /// after it (a datum made through points stays where it is when they move).
    pub(crate) fn datum_made(&self, name: &str) -> Option<(String, Value)> {
        let d = self.session.model.datum(name)?;
        let edit = fieldcraft_engine::cmd::datum_edit_params(name, d).0;
        let create = edit.strip_suffix(".edit")?;
        let journal = &self.session.journal;
        let mut called = name.to_string();
        let (at, by) = journal.iter().enumerate().rev().find_map(|(i, (command, params))| {
            if command == "model.rename" && params["kind"] == "datum" && params["to"] == called.as_str() {
                called = params["from"].as_str().unwrap_or_default().to_string();
            }
            if (command != create && command != edit) || params["name"] != called.as_str() {
                return None;
            }
            Some((i, self.session.journal_params_shown(command, params).get("by")?.clone()))
        })?;
        let named: Vec<&str> = by.as_object()?.iter().filter(|(k, _)| k.as_str() != "type").filter_map(|(_, v)| v.as_str()).collect();
        let moved = journal
            .iter()
            .skip(at + 1)
            .any(|(c, p)| c.starts_with("geometry.datum") && c.ends_with(".edit") && p["name"].as_str().is_some_and(|n| named.contains(&n)));
        (!moved).then(|| (edit.to_string(), json!({"name": name, "by": by})))
    }

    /// The model's edge seeds as (body, edge), what the Hex form's Layers box reads.
    pub(crate) fn seeded_edges(&self) -> Vec<(String, String)> {
        let edge = |s: &fieldcraft_model::Seed| match &s.on.entity {
            fieldcraft_model::Entity::Edge(e) => Some((s.on.body.clone(), e.clone())),
            _ => None,
        };
        self.session.model.seeds().iter().filter_map(edge).collect()
    }

    /// The meshing commands that made the current mesh with their parameters, oldest first: from
    /// the journal, the latest run for each body that still has elements (a remesh replaces an
    /// earlier run, a mirror adds its image). Empty for a mesh no mesher made (imported, built
    /// node by node).
    pub fn mesh_history(&self) -> Vec<(String, Value)> {
        // The journal's numbers are in its own units; the forms show the display units.
        let mut covered: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
        let mut out = Vec::new();
        for (command, params) in self.session.journal.iter().rev() {
            let Some((_, targets)) = fieldcraft_engine::MESHERS.iter().find(|(m, _)| m == command) else { continue };
            let Ok(bodies) = targets(&self.session, params) else { continue };
            let fresh: Vec<String> =
                bodies.into_iter().filter(|b| !covered.contains(b) && !self.session.model.body_mesh(b).elements.is_empty()).collect();
            if fresh.is_empty() {
                continue;
            }
            covered.extend(fresh);
            out.push((command.clone(), self.session.journal_params_shown(command, params)));
        }
        out.reverse();
        out
    }

    /// Select the seed on `edge` (an edge or face) in the browser: its properties on the right,
    /// its edge or face picked in the viewport.
    pub fn select_seed(&mut self, edge: fieldcraft_model::GeometryRef) {
        crate::context::opened(self, crate::context::Opened::Selection);
        self.selected = None;
        self.selected_mesh = false;
        self.select([selection::Item::Geometry(edge.clone())], selection::Mode::Replace);
        self.selected_seed = Some(edge);
    }

    /// The set selected in the browser, if a set is.
    fn selected_set(&self) -> Option<String> {
        match &self.selected {
            Some((browser::Def::Set, name)) => Some(name.clone()),
            _ => None,
        }
    }

    /// Set `name`'s members as viewport items (design entities by name, mesh items by label).
    fn set_items(&self, name: &str) -> Option<Vec<selection::Item>> {
        let set = self.session.model.sets().get(name)?;
        let items = set.geometry.iter().cloned().map(selection::Item::Geometry);
        let items = items.chain(set.nodes.iter().map(|n| selection::Item::Node(*n)));
        let items = items.chain(set.elements.iter().map(|e| selection::Item::Element(*e)));
        Some(items.chain(set.faces.iter().map(|f| selection::Item::Face(*f))).collect())
    }

    /// Drop selected nodes, elements and element faces the model no longer has (after an edit,
    /// an undo or a remesh), and a set filter whose set is gone; geometry stays selected by name.
    fn check_selection(&mut self) {
        if self.pick.checked == Some(self.revision) {
            return;
        }
        self.pick.checked = Some(self.revision);
        let model = &self.session.model;
        let before = self.pick.selection.len();
        self.pick.selection.retain(|item| match item {
            selection::Item::Geometry(_) => true,
            selection::Item::Node(n) => model.node(*n).is_some(),
            selection::Item::Element(e) => model.element(*e).is_some(),
            selection::Item::Face(f) => model.face_nodes(*f).is_some(),
            selection::Item::Edge(e) => model.edge_nodes(*e).is_some(),
        });
        if self.pick.selection.len() != before {
            self.pick.generation = self.pick.generation.wrapping_add(1);
        }
        // A deleted set no longer limits the picks.
        if self.pick.tool.in_set.as_deref().is_some_and(|set| model.set(set).is_none()) {
            self.pick.tool.in_set = None;
        }
    }

    /// Open `model.set.create`'s form with the selection as the new set's members.
    pub fn create_set_from_selection(&mut self) -> Result<(), String> {
        let params = self.selection_set(None)?;
        self.open_form("model.set.create", params);
        Ok(())
    }

    /// `model.set.create`'s parameters for a set of the selection, named after `base` (`Set-1`
    /// by default; the first name not taken).
    fn selection_set(&self, base: Option<&str>) -> Result<Value, String> {
        if self.pick.selection.is_empty() {
            return Err("nothing is selected".into());
        }
        let name = selection::fresh_set_name(&self.session.model, base.unwrap_or("Set-1"));
        Ok(selection::with_members(&json!({"name": name}), &self.pick.selection))
    }

    /// Put the selection into the open command form: a set's members, or a new set made from it
    /// (`model.set.create`, named after the definition) as the target of a boundary condition,
    /// load, section or coupling.
    pub fn use_selection_in_dialog(&mut self) -> Result<(), String> {
        let Some(d) = self.dialog.as_ref() else { return Err("no command form is open".into()) };
        let command = d.command;
        let editing = d.edit_index.is_some();
        if self.pick.selection.is_empty() {
            return Err("nothing is selected".into());
        }
        let params: Value = serde_json::from_str(&d.text).map_err(|e| format!("the parameters are not JSON: {e}"))?;
        if !params.is_object() {
            return Err("the parameters must be a JSON object".into());
        }
        let Some(target) = selection::target(command, &params) else { return Err(format!("{command} takes no selection")) };
        // The key an extrusion's picks go into, chosen before they fill it.
        let extrude_key = selection::extrude_key(&params);
        let filled = match target {
            selection::Target::Members => selection::with_members(&params, &self.pick.selection),
            selection::Target::Edges => {
                selection::with_edges(&params, &self.pick.selection).ok_or("no edge is selected: pick edges with Select: Edges")?
            }
            selection::Target::Position | selection::Target::DatumPoint => {
                // A query that fills the form: it changes nothing and has no reply panel of its own.
                #[allow(clippy::disallowed_methods, reason = "the selection's centre: a sum over the picked items")]
                let centre = self.session.execute("geometry.centre", &self.pick.selection.params()).map_err(|e| e.to_string())?;
                let mut out = params.as_object().cloned().unwrap_or_default();
                if target == selection::Target::Position {
                    out.insert("xyz".into(), centre.get("point").cloned().unwrap_or(Value::Null));
                } else {
                    out.insert("by".into(), selection::datum_point_by(&self.pick.selection, &centre));
                }
                Value::Object(out)
            }
            selection::Target::ExtrudeFaces => selection::with_extrude_faces(&params, &self.pick.selection)
                .ok_or("no face is selected: pick the source face, then the target surface (Select: Faces)")?,
            selection::Target::Faces => {
                selection::with_faces(&params, &self.pick.selection).ok_or("no face is selected: pick the faces (Select: Faces)")?
            }
            selection::Target::HexMethod => {
                let slot = self.hex_slot().ok_or("the method takes no pick")?;
                let detected = self.hex_detect();
                let reply = detected.as_deref().and_then(|d| d.as_ref().ok());
                let source = params.as_object().and_then(|p| mesher_form::extrusion_source(reply, p));
                let source = source.as_ref().map(|(b, f)| (b.as_str(), f.as_str()));
                let Some(filled) = selection::with_hex_picks(&params, &self.pick.selection, slot, source) else {
                    // Refused in the box the pick was aimed at, the faces in words.
                    let why = selection::hex_pick_refusal(&self.pick.selection, slot, source);
                    let body = params.get("body").and_then(Value::as_str).unwrap_or_default().to_string();
                    let words = self.face_words();
                    let why = crate::message::plain(&why, &|f| words.get(&(body.clone(), f.to_string())).cloned());
                    self.set_hex_slot(slot, Some(why.clone()));
                    return Err(why);
                };
                // The next empty box takes the next pick.
                self.set_hex_slot(selection::next_slot(&filled, slot), None);
                filled
            }
            selection::Target::Look => selection::with_look(&params, &self.pick.selection, self.clicked_near())
                .ok_or("the view faces a face, an edge or three points: pick those")?,
            selection::Target::Plane => selection::with_plane(&params, &self.pick.selection)
                .ok_or("a section goes through a planar face, an edge and a point off it, or three points: pick those")?,
            selection::Target::Bodies => {
                let bodies = selection::bodies(&self.pick.selection).ok_or("no geometry is selected: pick cells with Select: Bodies")?;
                let mut out = params.as_object().cloned().unwrap_or_default();
                // A shell mesh takes one body; the other meshers a list, never beside `body`.
                if command == "mesh.shell" {
                    out.remove("bodies");
                    out.insert("body".into(), json!(bodies.first()));
                } else {
                    out.remove("body");
                    out.insert("bodies".into(), json!(bodies));
                }
                Value::Object(out)
            }
            selection::Target::Face => selection::with_face(&params, &self.pick.selection, command == "geometry.face.absorb")
                .ok_or("no face is selected: pick a face with Select: Faces")?,
            selection::Target::Body => {
                let bodies = selection::bodies(&self.pick.selection).ok_or("no geometry is selected: pick the solid with Select: Bodies")?;
                let mut out = params.as_object().cloned().unwrap_or_default();
                let body = bodies.into_iter().next_back();
                // The walls chosen are another solid's faces.
                if out.get("body").and_then(Value::as_str) != body.as_deref() {
                    out.remove("walls");
                }
                out.insert("body".into(), json!(body));
                Value::Object(out)
            }
            selection::Target::Set | selection::Target::TargetSet => {
                // A section takes faces only where shells fill them (a solid's face carries none).
                if command == "model.section.create" {
                    let faces = self.picked_faces();
                    if !faces.is_empty() && !self.shells_fill(&faces) {
                        return Err("a section takes faces that shells fill: pick bodies, or only faces of a shell mesh".into());
                    }
                }
                let base = params.get("name").and_then(Value::as_str).map(|n| format!("{n}-set"));
                let set = self.selection_set(base.as_deref())?;
                // A set with exactly these members is used as it is; otherwise the new one is made
                // on OK ([`ParamsDialog::pending_set`]) — except when editing in place, where
                // creating a new set is not supported.
                let members = set.clone();
                let (name, pending) = match selection::same_set(&self.session.model, &set) {
                    Some(existing) => (existing, None),
                    None if editing => {
                        return Err("cannot create a new set while editing a History step; choose an existing set".into());
                    }
                    None => (set.get("name").and_then(Value::as_str).unwrap_or_default().to_string(), Some(set)),
                };
                let generation = self.pick.generation;
                if let Some(open) = self.dialog.as_mut() {
                    open.pending_set = pending;
                    open.picked_set = Some((name.clone(), generation, members));
                }
                selection::with_set(&params, target, &name)
            }
        };
        let into = match target {
            selection::Target::ExtrudeFaces => Some(extrude_key),
            selection::Target::Set => Some("set"),
            selection::Target::TargetSet => Some("target"),
            _ => None,
        };
        if let Some(open) = self.dialog.as_mut() {
            open.picked_into = into.and_then(|key| Some((key, filled.get(key)?.clone())));
            open.text = serde_json::to_string_pretty(&filled).unwrap_or_else(|_| filled.to_string());
            open.error = None;
        }
        self.follow_section_kind();
        Ok(())
    }

    /// The view is framed again: orbits no longer turn about the point a middle click centred, a drag in progress
    /// included.
    fn forget_centred(&mut self) {
        if self.viewport.centred.take().is_some()
            && let Some(drag) = self.viewport.drag.as_mut()
        {
            (drag.pivot, drag.about) = (None, None);
        }
    }

    /// Frame what is drawn in the part of the viewport the overlays leave free (see
    /// [`framing`]), keeping the direction of view.
    pub fn fit_view(&mut self) {
        // A view asked for replaces one still waiting to be done.
        self.reframe = None;
        self.forget_centred();
        self.scene();
        let b = self.framing_bounds();
        let (aspect, free) = self.free_part();
        self.cam.fit_in(&b, aspect, free);
    }

    /// Frame the bounding box of the design bodies `bodies`, keeping the direction of view (the
    /// browser's Zoom to part); an unknown body is an error and leaves the camera.
    pub fn fit_bodies(&mut self, bodies: &[String]) -> Result<(), String> {
        let mut aim = fieldcraft_engine::view::aim_of(&self.cam, &self.session);
        aim.at.distance = None;
        aim.fit = true;
        aim.target = Some(fieldcraft_engine::view::Target::Bbox(Some(bodies.to_vec())));
        self.aim_camera(&aim)
    }

    /// Select elements `labels` in the viewport and frame them.
    pub fn show_elements(&mut self, labels: &[u32]) {
        self.select(labels.iter().map(|l| selection::Item::Element(*l)), selection::Mode::Replace);
        self.frame_elements(labels);
    }

    /// Select nodes `labels` in the viewport and frame them.
    pub fn show_nodes(&mut self, labels: &[u32]) {
        self.select(labels.iter().map(|l| selection::Item::Node(*l)), selection::Mode::Replace);
        let points = self.drawn_nodes(labels.iter().copied());
        self.frame_points(&points);
    }

    /// Where nodes `labels` are drawn: in the results plot when one shows, deformed as it is, else
    /// (and for a node it does not draw) in the model.
    fn drawn_nodes(&mut self, labels: impl Iterator<Item = u32>) -> Vec<[f64; 3]> {
        let plot = self.plot();
        let model = &self.session.model;
        let drawn = |l: u32| plot.as_ref().and_then(|p| p.node_position(l)).map(|p| [p.x, p.y, p.z]);
        labels.filter_map(|l| drawn(l).or_else(|| model.node(l).map(|n| n.xyz))).collect()
    }

    /// Frame elements `labels` (as drawn, deformed in a results plot), keeping the direction of view; a tiny
    /// element is framed with some of the model around it.
    pub fn frame_elements(&mut self, labels: &[u32]) {
        let model = &self.session.model;
        let nodes: Vec<u32> = labels.iter().filter_map(|l| model.element(*l)).flat_map(|e| e.nodes.iter().copied()).collect();
        let points = self.drawn_nodes(nodes.into_iter());
        self.frame_points(&points);
    }

    /// Frame `points`, keeping the direction of view; a small cluster is framed with some of the
    /// model around it.
    fn frame_points(&mut self, points: &[[f64; 3]]) {
        let mut b = Aabb3::EMPTY;
        for p in points {
            b.add(Vec3::from(*p));
        }
        if b.is_empty() {
            return;
        }
        self.reframe = None;
        self.forget_centred();
        self.scene();
        // At least an eighth of the model across.
        let pad = (self.framing_bounds().diagonal() / 8.0 - b.diagonal()).max(0.0) / 2.0;
        let d = Vec3::new(pad, pad, pad);
        let (lo, hi) = (b.min - d, b.max + d);
        b.add(lo);
        b.add(hi);
        let (aspect, free) = self.free_part();
        self.cam.fit_in(&b, aspect, free);
    }

    /// The viewport's aspect and the part of it the overlays leave free, as fractions (the whole
    /// of a square view before the viewport is first drawn).
    fn free_part(&self) -> (f64, [f64; 4]) {
        match self.viewport.rect.filter(|r| r.width() > 1.0 && r.height() > 1.0) {
            Some(r) => (f64::from(r.width()) / f64::from(r.height()), framing::free_part(r, &self.viewport.overlays)),
            None => (1.0, fieldcraft_render::FULL_VIEW),
        }
    }

    /// Whether every corner of what is drawn shows in the free part of the viewport.
    fn framed(&mut self) -> bool {
        let Some(r) = self.viewport.rect.filter(|r| r.width() > 1.0 && r.height() > 1.0) else { return true };
        self.scene();
        let b = self.framing_bounds();
        if b.is_empty() {
            return true;
        }
        let [x0, y0, x1, y1] = framing::free_part(r, &self.viewport.overlays);
        let (w, h) = (f64::from(r.width()), f64::from(r.height()));
        let p = fieldcraft_render::pick::Projector::new(&self.cam, w, h, self.scene.1.radius);
        b.corners().into_iter().all(|c| p.screen(c).is_some_and(|[x, y, _]| x >= x0 * w && x <= x1 * w && y >= y0 * h && y <= y1 * h))
    }

    /// Another model, sample or design opened (or the window's first one): a fresh start's home
    /// view when the viewport next draws, and nothing of the last document left selected or
    /// reported in the context panel (a definition of the same name is another one).
    fn frame_new_document(&mut self) {
        if self.framed_document != Some(self.session.opened()) {
            if self.framed_document.is_some() {
                self.document_replaced();
            }
            self.framed_document = Some(self.session.opened());
            self.reframe = framing::Reframe::merge(self.reframe, framing::Reframe::Home);
        }
    }

    /// The home view: isometric, the whole model framed.
    pub fn home_view(&mut self) {
        self.set_view(StandardView::Iso);
    }

    /// Look along a standard view, the whole model framed.
    pub fn set_view(&mut self, v: StandardView) {
        self.cam.set_view(v);
        self.fit_view();
    }

    /// Aim the camera as `aim` says ([`fieldcraft_engine::view::camera`], the control channel's
    /// `ui.camera`): turned, and with a target moved to look at it from the view's free part, as
    /// a standard view moves it. A framing still waiting is dropped.
    pub fn aim_camera(&mut self, aim: &fieldcraft_engine::view::Aim) -> Result<(), String> {
        let (aspect, _) = self.free_part();
        let external = fieldcraft_engine::external_view::visible(&self.session).is_some();
        let auto_distance = aim.needs_framing();
        let needs_display = aim.needs_display() && !external;
        if !external && (auto_distance || needs_display) {
            self.display();
            self.plot();
        } else if external && auto_distance {
            self.scene();
        }
        let bounds = if auto_distance { self.framing_bounds() } else { Aabb3::EMPTY };
        let names: Vec<&str> = if needs_display { self.pick.names.iter().map(|n| n.name.as_str()).collect() } else { Vec::new() };
        let display = needs_display.then(|| {
            let (drawn, show) = self.displayed_model();
            fieldcraft_engine::view::CameraDisplay {
                drawn,
                base: &self.display.1,
                show,
                bodies: &names,
                grid: self.plot.1.as_ref().and_then(|p| p.result.grid()),
            }
        });
        self.cam = fieldcraft_engine::view::aim_in_view(&self.session, aim, self.cam, aspect, display, bounds).map_err(|e| e.to_string())?;
        // Preparing the first display can request a fit. The explicit camera takes precedence.
        if self.display.1.bounds.is_empty() {
            self.display();
        }
        // So can the open Line Mesh form's first drawing, which this keeps from being the first.
        if self.line_preview.1.is_empty() {
            self.line_preview = (0, self.line_form_bounds());
        }
        self.reframe = None;
        self.forget_centred();
        self.viewport.recheck = 0;
        Ok(())
    }

    /// Aim at the camera a saved view asks for (`view.restore`, a model opened showing one), once
    /// per request; then keep the session's camera the viewport's, so `view.save` keeps it.
    fn follow_camera(&mut self) {
        if self.session.camera_requests() != self.camera_seen {
            self.camera_seen = self.session.camera_requests();
            if let Some(aim) = self.session.camera.clone()
                && let Err(e) = self.aim_camera(&aim)
            {
                self.set_status(format!("Saved view: {e}"), true);
            }
        }
        self.session.camera = Some(fieldcraft_engine::view::aim_of(&self.cam, &self.session));
    }

    /// Do the framing asked for ([`framing::Reframe`]) once there is something to frame; the
    /// viewport calls it when it knows its size and its overlays, before drawing.
    pub(crate) fn apply_reframe(&mut self) {
        let Some(r) = self.reframe else { return };
        if self.external_drawn().is_none() && self.drawn_bounds().is_empty() {
            return;
        }
        self.reframe = None;
        match r {
            framing::Reframe::Home => self.home_view(),
            framing::Reframe::Fit => self.fit_view(),
            framing::Reframe::IfOffscreen => {
                if !self.framed() {
                    self.fit_view();
                }
            }
        }
    }

    /// Per-frame logic before layout: theme, camera projection, control requests, screenshots.
    pub fn logic(&mut self, ctx: &egui::Context) {
        let _lang = crate::i18n::scope(&self.prefs.language);
        self.now = ctx.input(|i| i.time);
        self.passes_undrawn = self.passes_undrawn.saturating_add(1);
        self.apply_appearance(ctx);
        self.drain_control(ctx);
        // A `view.spacemouse.set` (the control channel, the command search) is kept and applied.
        self.sync_spacemouse();
        if self.poll_loading() {
            ctx.request_repaint_after(std::time::Duration::from_millis(50));
        }
        if self.poll_picker() {
            ctx.request_repaint_after(std::time::Duration::from_millis(50));
        }
        self.frame_new_document();
        self.dropped_files(ctx);
        self.poll_updates(ctx);
        self.shortcuts(ctx);
        self.cam.fov = if self.ui.perspective { PERSPECTIVE_FOV } else { 0.0 };
        if !self.synthetic.is_empty() {
            ctx.request_repaint();
        }
        self.advance_external_playback(ctx);
        // Results coming up (a solve, a results command) bring the Results tab.
        let external = fieldcraft_engine::external_view::visible(&self.session)
            .map(|(_, v)| (self.session.external_generation(), v.frame, v.scale.to_bits(), v.displacement.clone()));
        if let Some((generation, ..)) = &external
            && self.external_fit != external
        {
            let fit = if self.external_fit.as_ref().is_none_or(|(old, ..)| old != generation) {
                framing::Reframe::Fit
            } else {
                framing::Reframe::IfOffscreen
            };
            self.reframe = framing::Reframe::merge(self.reframe, fit);
            if fit == framing::Reframe::Fit {
                self.ui.select_tab(Tab::View);
            }
        }
        self.external_fit = external;
        let shown = self.session.results_view.is_some() || self.external_fit.is_some();
        if shown && !self.results_shown {
            self.ui.select_tab(Tab::View);
            self.reframe = framing::Reframe::merge(self.reframe, framing::Reframe::IfOffscreen);
        }
        // A one-cell-deep finite-volume result opens looking along its normal, its edges off
        // (in the style of the saved view that shows it, when that keeps one).
        let styled = self.session.view.current.as_deref().and_then(|v| self.session.view.saved(v)).is_some_and(|v| v.style.is_some());
        if shown
            && !self.results_shown
            && let Some((view, style)) = framing::opening_view(results::shown_normal(&self.session))
        {
            if !styled {
                self.ui.style = style;
            }
            self.set_view(view);
        }
        self.results_shown = shown;
        let monitoring = monitor::active(self);
        if monitoring && !self.monitor_shown {
            self.ui.select_tab(Tab::View);
            if let Some((view, style)) = framing::opening_view(monitor::normal(self)) {
                self.ui.style = style;
                self.set_view(view);
            }
        }
        self.monitor_shown = monitoring;
        // Another step or mode shown: its shape is framed if part of it is out of view.
        let shape = self.session.results_view.as_ref().map(|v| (v.step.clone(), v.mode));
        if shape.is_some() && shape != self.shape_shown {
            self.viewport.recheck = framing::RECHECK_FRAMES;
        }
        self.shape_shown = shape;
        // A saved camera takes precedence over automatic framing on opening a document or showing results.
        self.follow_camera();
        self.check_selection();
        self.follow_form_filter();
        self.follow_form_picks();
        self.follow_section_kind();
        // A refusal goes once the command can run.
        if self.refused.as_ref().is_some_and(|u| self.unavailable(u.command).is_none()) {
            self.refused = None;
        }
        // A selected definition that is gone (undo, delete) is no longer selected.
        if self.selected.as_ref().is_some_and(|(kind, name)| !kind.exists(&self.session.model, name)) {
            self.selected = None;
        }
        if self.selected_seed.as_ref().is_some_and(|edge| self.seed(edge).is_none()) {
            self.selected_seed = None;
        }
        if self.external_fit.is_none() && self.session.results_view.as_ref().is_some_and(|v| v.animate) {
            ctx.request_repaint_after(std::time::Duration::from_secs_f64(results::PERIOD / results::FRAMES as f64));
        }
        self.screenshots(ctx);
    }

    /// A new section's Kind follows its region until Kind is chosen in the form (#1355): Shell
    /// on triangles and quadrilaterals (the model's 2D kind once it has one), Beam or Rod on line
    /// elements, Solid on solids ([`fieldcraft_engine::fitting_section_kind`]). The region is the
    /// set the form names, or the one Use selection makes on OK.
    fn follow_section_kind(&mut self) {
        let Some(d) = self.dialog.as_ref() else { return };
        let revision = self.session.revision();
        // A History edit keeps the Kind it was made with.
        if d.command != "model.section.create"
            || d.edit_index.is_some()
            || d.touched.iter().any(|p| p == "kind" || p.starts_with("kind/"))
            || d.fitted.as_ref().is_some_and(|f| f.text == d.text && f.revision == revision && f.pending == d.pending_set)
        {
            return;
        }
        let Ok(Value::Object(mut params)) = serde_json::from_str::<Value>(&d.text) else { return };
        let name = params.get("set").and_then(Value::as_str);
        let region = match d.pending_set.as_ref().filter(|p| name.is_some() && p.get("name").and_then(Value::as_str) == name) {
            Some(pending) => selection::members_set(pending),
            None => name.and_then(|n| self.session.model.set(n)).cloned(),
        };
        // Refitted when the region or the model (what the region resolves to) changed, or Kind
        // was cleared.
        let moved = params.get("kind").is_none_or(Value::is_null) || d.fitted.as_ref().is_none_or(|f| f.region != region || f.revision != revision);
        let fitting = region.as_ref().filter(|_| moved).and_then(|r| fieldcraft_engine::fitting_section_kind(&self.session, r));
        let form = fieldcraft_engine::find_command(d.command).and_then(|c| c.form);
        let Some(d) = self.dialog.as_mut() else { return };
        if let Some(kind) = fitting
            && params.get("kind").and_then(|k| k.get("type")).and_then(Value::as_str) != Some(kind)
        {
            params.insert("kind".into(), json!({"type": kind}));
            let params = Value::Object(params);
            d.text = form.map_or_else(|| params.to_string(), |f| fieldcraft_engine::schema::prefill(f, &params).to_string());
        }
        d.fitted = Some(Fitted { text: d.text.clone(), revision, pending: d.pending_set.clone(), region });
    }

    /// An open form that takes the selection follows it: each pick in the view goes into its
    /// parameters as `use_selection_in_dialog` puts it in, and clearing the picks takes them out.
    /// On opening, picks the parameters already hold (an edited seed's edges) become the selection,
    /// and a form opened with nothing of its own takes what is already picked. A form whose
    /// target is a set leaves a set it opened with until something is picked. New Set follows
    /// the selection itself ([`set_form::sync`]); a point form places its point at each pick.
    fn follow_form_picks(&mut self) {
        let Some(d) = self.dialog.as_ref() else { return };
        if set_form::is_set_form(d.command) {
            return;
        }
        let Ok(params) = serde_json::from_str::<Value>(&d.text) else { return };
        let Some(target) = selection::target(d.command, &params) else { return };
        if target == selection::Target::Members {
            return;
        }
        let generation = self.pick.generation;
        match d.picks_seen {
            Some(seen) if seen == generation => return,
            Some(_) => {}
            None => {
                let held = selection::form_picks(target, &params);
                if !held.is_empty() {
                    self.select(held, selection::Mode::Replace);
                } else if !self.pick.selection.is_empty() && !matches!(target, selection::Target::Set | selection::Target::TargetSet) {
                    self.fill_form_picks(target, &params);
                }
                let seen = self.pick.generation;
                if let Some(d) = self.dialog.as_mut() {
                    d.picks_seen = Some(seen);
                }
                return;
            }
        }
        self.fill_form_picks(target, &params);
        if let Some(d) = self.dialog.as_mut() {
            d.picks_seen = Some(generation);
        }
    }

    /// Put the selection into the open form's `target` (its parameters `params`), or take the
    /// picks out of it when nothing is selected: what they put in goes with them
    /// ([`ParamsDialog::picked_into`]).
    fn fill_form_picks(&mut self, target: selection::Target, params: &Value) {
        if !self.pick.selection.is_empty() {
            // A selection the target cannot take (nodes for an edge seed) leaves the form as it is. A section
            // form that holds picks says so: it would run with them, not with what is selected.
            if let Err(why) = self.use_selection_in_dialog()
                && target == selection::Target::Plane
                && !selection::form_picks(target, params).is_empty()
                && let Some(d) = self.dialog.as_ref()
            {
                self.section_preview.get_mut().refused = Some((d.opening, d.text.clone(), self.pick.generation, why));
            }
            return;
        }
        let mut out = params.as_object().cloned().unwrap_or_default();
        match target {
            selection::Target::Look => {
                out.remove("on");
                out.remove("near");
            }
            selection::Target::Plane => {
                out = selection::without_plane(params).as_object().cloned().unwrap_or_default();
            }
            selection::Target::Edges => {
                out.remove("edges");
            }
            selection::Target::Faces => {
                out.remove("faces");
            }
            selection::Target::Face => {
                out.remove("face");
                out.remove("into");
            }
            // What the hex method was held to goes: it finds its own again.
            selection::Target::HexMethod => {
                for key in crate::mesher_form::HELD {
                    out.remove(key);
                }
            }
            // An empty list keeps a local size's region (and a mesher's Picked) on bodies; for
            // cells it is every body.
            selection::Target::Bodies => {
                out.remove("body");
                out.insert("bodies".into(), json!([]));
            }
            // What the picks put in goes (the faces they added to an extrusion, the set they
            // named, made on OK or already there); a set or faces chosen otherwise stay.
            selection::Target::ExtrudeFaces | selection::Target::Set | selection::Target::TargetSet => {
                let Some(d) = self.dialog.as_mut() else { return };
                d.pending_set = None;
                if let Some((key, put)) = d.picked_into.take()
                    && out.get(key) == Some(&put)
                {
                    out.remove(key);
                }
            }
            // The solid, and a point placed at the picks, stay when the picks are cleared.
            selection::Target::Body | selection::Target::Members | selection::Target::Position | selection::Target::DatumPoint => {
                return;
            }
        }
        let filled = Value::Object(out);
        if let Some(d) = self.dialog.as_mut()
            && filled != *params
        {
            d.text = serde_json::to_string_pretty(&filled).unwrap_or_else(|_| filled.to_string());
        }
    }

    /// A form that picks one kind of entity (Seed Edges: edges) switches the selection filter to
    /// it while open, and the filter goes back when the form closes. A filter the user changes
    /// while the form is open stays until the form wants another kind.
    fn follow_form_filter(&mut self) {
        let slot = self.hex_slot();
        let want = self.dialog.as_ref().and_then(|d| {
            serde_json::from_str::<Value>(&d.text).ok().and_then(|p| selection::form_filter(d.command, &p, slot)).map(|f| (d.opening, f))
        });
        match (want, self.pick.form_filter) {
            (Some((opening, f)), Some((o, set, _))) if opening == o && f == set => {}
            (Some((opening, f)), previous) => {
                let restore = previous.map_or(self.pick.filter, |(_, _, r)| r);
                self.pick.form_filter = Some((opening, f, restore));
                self.pick.filter = f;
            }
            (None, Some((_, _, restore))) => {
                self.pick.form_filter = None;
                self.pick.filter = restore;
            }
            (None, None) => {}
        }
    }

    /// Undo (Ctrl/Cmd+Z), redo (Ctrl/Cmd+Shift+Z or Ctrl/Cmd+Y), open (Ctrl/Cmd+O), save
    /// (Ctrl/Cmd+S), save as (Ctrl/Cmd+Shift+S) and delete the browser's selection (Delete),
    /// unless a text field has the keyboard (it undoes its own typing).
    pub(crate) fn shortcuts(&mut self, ctx: &egui::Context) {
        if ctx.memory(|m| m.focused()).is_some_and(|id| !browser::has_keyboard_focus(ctx, id)) {
            return;
        }
        // Settings is modal: its search takes the typing, and nothing acts on the model behind it.
        if self.settings.open {
            return;
        }
        let shortcut = |modifiers, key| egui::KeyboardShortcut::new(modifiers, key);
        let shift = egui::Modifiers::COMMAND | egui::Modifiers::SHIFT;
        // The file's keys work on the start page too.
        let (save_as, save, open, new) = ctx.input_mut(|i| {
            // Shift first: the plain shortcut matches it too.
            let save_as = i.consume_shortcut(&shortcut(shift, egui::Key::S));
            let save = i.consume_shortcut(&shortcut(egui::Modifiers::COMMAND, egui::Key::S));
            let open = i.consume_shortcut(&shortcut(egui::Modifiers::COMMAND, egui::Key::O));
            (save_as, save, open, i.consume_shortcut(&shortcut(egui::Modifiers::COMMAND, egui::Key::N)))
        });
        if save_as {
            self.save_as();
        } else if save {
            self.save();
        }
        if open {
            self.open_dialog(None);
        } else if new {
            self.new_model();
        }
        // The workspace's keys act on what it shows: the start page hides it, and Esc there is
        // the page's (Back).
        if !self.start_shown() {
            self.workspace_shortcuts(ctx);
        }
    }

    /// The keys of the model's workspace: Esc (a Move Nodes drag, then the selection and probe), undo and
    /// redo, Delete and the command search.
    fn workspace_shortcuts(&mut self, ctx: &egui::Context) {
        // Escape cancels a Move Nodes drag first.
        if self.node_drag.is_some() && ctx.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Escape)) {
            self.node_move_cancel();
        }
        // Escape clears the viewport's selection and probe first; a second one cancels an open
        // form. A form that picks keeps picking: its picks are dropped, then it closes. What is
        // selected in the browser goes too, unless a prompt is open. A text field's Esc never
        // gets here ([`Self::shortcuts`]); a browser row may hold the keyboard.
        let browser = self.browser_selection_clears() && self.prompt.is_none();
        if (!self.pick.selection.is_empty() || self.shown_probe().is_some() || browser)
            && self.ui.menu.is_none()
            && !self.ui.palette
            && ctx.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Escape))
        {
            self.clear_picks();
        }
        let shortcut = |modifiers, key| egui::KeyboardShortcut::new(modifiers, key);
        let shift = egui::Modifiers::COMMAND | egui::Modifiers::SHIFT;
        // Shift first: the plain shortcut matches it too.
        if self.prompt.is_none() {
            let (redo, undo) = ctx.input_mut(|i| {
                let redo =
                    i.consume_shortcut(&shortcut(shift, egui::Key::Z)) || i.consume_shortcut(&shortcut(egui::Modifiers::COMMAND, egui::Key::Y));
                (redo, i.consume_shortcut(&shortcut(egui::Modifiers::COMMAND, egui::Key::Z)))
            });
            if redo {
                let _ = self.run("edit.redo", json!({}));
            } else if undo {
                let _ = self.run("edit.undo", json!({}));
            }
        }
        // Delete (or Backspace) deletes the definition selected in the browser, after asking.
        if self.prompt.is_none()
            && let Some((kind, name)) = self.selected.clone()
            && ctx
                .input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Delete) || i.consume_key(egui::Modifiers::NONE, egui::Key::Backspace))
        {
            self.ask_delete(kind, &name);
        }
        // The command search: S (as in SolidCraft), Cmd/Ctrl+K, or a click on the ribbon's field
        // last frame.
        let search = std::mem::take(&mut self.search_opening)
            || ctx.input_mut(|i| {
                i.consume_shortcut(&shortcut(egui::Modifiers::COMMAND, egui::Key::K)) || i.consume_key(egui::Modifiers::NONE, egui::Key::S)
            });
        if search {
            self.ui.palette = true;
            self.ui.menu = None;
        }
    }

    /// Whether the window draws its frames, so injected pointer input reaches its widgets: not
    /// while minimised or covered, nor when the pass before this one ran without laying it out.
    pub(crate) fn draws_frames(&self, ctx: &egui::Context) -> bool {
        let (minimized, occluded) = ctx.input(|i| (i.viewport().minimized, i.viewport().occluded));
        minimized != Some(true) && occluded != Some(true) && self.passes_undrawn <= 1
    }

    /// Inject synthetic events: one pointer event per frame (egui reads a press and release in
    /// the same frame as a click, but a drag needs frames between its moves), keys up to their
    /// release. First, a press the OS took for a window move or resize is released where it
    /// began (the OS may keep that release from the app, X11; see the kit's window chrome).
    pub fn raw_input_hook(&mut self, ctx: &egui::Context, raw: &mut egui::RawInput) {
        titlebar::release_press_taken_by_os(ctx, raw);
        self.control_click_is_secondary(raw, cfg!(target_os = "macos"));
        self.driven = !self.synthetic.is_empty();
        let Some(first) = self.synthetic.first() else { return };
        let n = match first {
            egui::Event::PointerMoved(_) | egui::Event::PointerButton { .. } | egui::Event::MouseWheel { .. } => 1,
            _ => self.synthetic.iter().position(|e| matches!(e, egui::Event::Key { pressed: false, .. })).map_or(self.synthetic.len(), |i| i + 1),
        };
        if let egui::Event::PointerMoved(p) | egui::Event::PointerButton { pos: p, .. } = first {
            raw.events.push(egui::Event::PointerMoved(*p));
        }
        // egui keeps the modifier keys as input state, changed by their own event.
        match first {
            egui::Event::PointerButton { modifiers, pressed, .. } => {
                // A drag keeps its press's modifiers until the release.
                self.synthetic_mods = if *pressed { *modifiers } else { egui::Modifiers::default() };
                raw.events.push(egui::Event::ModifiersChanged(*modifiers));
            }
            egui::Event::Key { modifiers, .. } => raw.events.push(egui::Event::ModifiersChanged(*modifiers)),
            egui::Event::PointerMoved(_) => raw.events.push(egui::Event::ModifiersChanged(self.synthetic_mods)),
            _ => {}
        }
        let n = n.min(self.synthetic.len());
        raw.events.extend(self.synthetic.drain(..n));
    }

    /// On a Mac (`mac`), a click with Control held is the secondary click, as everywhere on the
    /// platform (Apple, Human Interface Guidelines, "Pointing devices": Control-click opens a
    /// context menu): the primary press with Control, and its release, reach the window as the
    /// secondary button. Command stays the key that adds to a selection.
    fn control_click_is_secondary(&mut self, raw: &mut egui::RawInput, mac: bool) {
        if !mac {
            return;
        }
        for event in &mut raw.events {
            let egui::Event::PointerButton { button, pressed, modifiers, .. } = event else { continue };
            if *button != egui::PointerButton::Primary {
                continue;
            }
            if *pressed {
                self.control_secondary = modifiers.ctrl && !modifiers.mac_cmd;
            }
            if self.control_secondary {
                *button = egui::PointerButton::Secondary;
                if !*pressed {
                    self.control_secondary = false;
                }
            }
        }
    }

    /// Lay out the whole window.
    pub fn ui(&mut self, ui: &mut egui::Ui) {
        self.passes_undrawn = 0;
        let _lang = crate::i18n::scope(&self.prefs.language);
        // The kit's widgets publish where they are drawn into its registry every frame; last
        // frame's entries go first (the registry's contract), or they pile up for the session.
        solidcraft_ui_registry::clear_handles();
        self.show_gpu_errors();
        self.layout.clear();
        if !self.chrome_drawn() {
            self.shell.clear(self.ui.history_dock);
            viewport::show(self, ui);
            return;
        }
        #[cfg(not(target_arch = "wasm32"))]
        let had_dialog = self.dialog.is_some();
        #[cfg(not(target_arch = "wasm32"))]
        let had_refused = self.refused.is_some();
        appbar::app_bar(self, ui);
        status_bar::show(self, ui);
        // The start page takes the workspace's place while it is up.
        if start::page(self, ui) {
            #[cfg(not(target_arch = "wasm32"))]
            self.spacemouse_idle();
        } else {
            self.shell(ui);
        }
        palette::popup(self, ui.ctx());
        workspace_mode::first_start(self, ui.ctx());
        files::show(self, ui.ctx());
        report::show(self, ui.ctx());
        self.ask_consent();
        privacy::show(self, ui.ctx());
        settings::show(self, ui.ctx());
        updates::show(self, ui.ctx());
        #[cfg(not(target_arch = "wasm32"))]
        if !self.capturing {
            self.with_panels(|app, panels| panels.show_desktop_windows(app, ui.ctx()));
        }
        let native_commands = self.with_panels(|_, panels| panels.drain_commands()).unwrap_or_default();
        let had_native_commands = !native_commands.is_empty();
        if had_native_commands {
            panels::content::execute_commands(self, native_commands);
        }
        #[cfg(not(target_arch = "wasm32"))]
        if !self.capturing {
            self.with_panels(|app, panels| panels.finish_cross_viewport_sync(app, ui.ctx(), had_dialog, had_refused, had_native_commands));
        }
        if self.custom_titlebar {
            titlebar::resize_zones(ui);
        }
        self.save_prefs();
        // Buttons can start a chooser after this frame's logic; schedule its first poll too.
        if self.picker.is_some() {
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(50));
        }
    }

    /// Push desktop monitor topology and global-coordinate capability from the desktop binary.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn refresh_panel_monitors(&mut self, monitors: impl FnOnce() -> Vec<NativeMonitor>, global_coords_available: bool) {
        let prefs = self.prefs.clone();
        self.with_panels(|_, panels| {
            panels.sync_desktop_monitors(&prefs, monitors, global_coords_available);
        });
    }

    /// Signal that the desktop application is exiting so pending child-close layout writes do not
    /// overwrite saved multi-monitor placements.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn mark_exiting(&mut self) {
        self.with_panels(|_, panels| panels.mark_exiting());
    }

    /// Borrow `self.panels` alongside `&mut self`, always restoring it on return or unwind.
    pub(crate) fn with_panels<R>(&mut self, f: impl FnOnce(&mut Self, &mut panels::PanelHost) -> R) -> Option<R> {
        let mut panels = self.panels.take()?;
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(self, &mut panels)));
        self.panels = Some(panels);
        match outcome {
            Ok(value) => Some(value),
            Err(payload) => std::panic::resume_unwind(payload),
        }
    }

    /// Reset panel layout to defaults, show Browser and History, and persist preferences.
    pub(crate) fn reset_panel_layout(&mut self) -> Result<(), String> {
        let host_result = self.with_panels(|app, panels| {
            panels.reset_layout().map_err(|err| err.to_string())?;
            app.ui.browser_width = panels.browser_width();
            app.ui.browser_collapsed = panels.browser_collapsed();
            app.ui.history_dock = panels.history_dock();
            Ok::<(), String>(())
        });
        if let Some(Err(err)) = host_result {
            log::warn!("reset panel layout failed: {err}");
            return Err(err);
        }
        self.ui.history_dock = shell::HistoryDock::Bottom;
        self.ui.history_open = false;
        self.ui.legend_anchor = shell::LegendAnchor::default();
        self.ui.browser_float = false;
        self.ui.show_tree = true;
        self.ui.show_timeline = true;
        if self.panels.is_none() {
            self.ui.browser_width = browser::WIDTH;
            self.ui.browser_collapsed = false;
        }
        self.settings_edited.history_dock = None;
        self.settings_edited.browser_float = None;
        self.save_prefs();
        Ok(())
    }

    /// Update the History dock placement (`Top` or `Bottom`) in both `UiState` and `PanelHost`.
    pub(crate) fn set_history_dock(&mut self, dock: shell::HistoryDock) {
        self.ui.history_dock = dock;
        self.with_panels(|_, panels| {
            let _ = panels.set_history_dock(dock);
        });
    }

    /// The workspace shell in strict 7-step frame order:
    /// 1. viewport-scoped hover preamble (`context::clear_stale_hover`);
    /// 2. top cards (`toolbar::toolbar`);
    /// 3. in-window `PanelHost` pass (populates `shell` zone geometry and queues commands);
    /// 4. transient right cards (`context::panel`);
    /// 5. 3D viewport (`viewport::show`);
    /// 6. native viewport hook (PR 4b);
    /// 7. drain deferred `PanelCommand`s, persist dirty layout transitions, and paint top corners.
    fn shell(&mut self, ui: &mut egui::Ui) {
        context::clear_stale_hover(self);
        self.shell.clear(self.ui.history_dock);
        if self.ui.workspace_mode.ribbon() {
            toolbar::toolbar(self, ui);
        } else {
            // No ribbon this frame: none of its controls is anywhere (`ui.toolbar`).
            self.toolbar_rects.clear();
            self.panel_rects.clear();
        }
        let rest = ui.available_rect_before_wrap();
        let prepared = self.with_panels(|app, panels| panels.prepare(app, ui, rest)).unwrap_or(false);
        let mut over = ui.new_child(egui::UiBuilder::new().id_salt("fc_shell_cards").max_rect(rest));
        context::panel(self, &mut over);
        let view = over.available_rect_before_wrap();
        let mut viewport = ui.new_child(egui::UiBuilder::new().id_salt("fc_shell_view").max_rect(view));
        viewport::show(self, &mut viewport);
        if prepared {
            let mut host_ui = ui.new_child(egui::UiBuilder::new().id_salt("fc_shell_panels").max_rect(rest));
            self.with_panels(|app, panels| panels.paint_and_finish(app, &mut host_ui, rest));
        }
        // Step 6: native multi-viewport pass (PR 4b; no-op in PR 4a).
        // Step 7: drain deferred panel commands and paint concave corners.
        let commands = self.with_panels(|_, panels| panels.drain_commands()).unwrap_or_default();
        if !commands.is_empty() {
            panels::content::execute_commands(self, commands);
        }
        if !self.shell.cards.is_empty() {
            shell::paint_top_corners(ui.painter(), view, solidcraft_theme::Tokens::get().app_bar);
        }
    }

    /// The setup progress ([`fieldcraft_engine::progress`]) the Stages dock and Study show, worked out again
    /// only when the model or its results change.
    pub fn setup_stages(&mut self) -> std::sync::Arc<Vec<fieldcraft_engine::progress::StageState>> {
        use fieldcraft_engine::requirement::Requirement;
        let key = (self.revision, self.session.revision(), Requirement::Result.met(&self.session), Requirement::ResultsShown.met(&self.session));
        if self.setup.0 != Some(key) {
            self.setup = (Some(key), std::sync::Arc::new(self.session.progress()));
        }
        self.setup.1.clone()
    }

    /// Save the preferences the window changed (a View menu toggle, `ui.set`).
    /// Show and take numbers in `units` from now on, in models without their own, and remember
    /// it (Settings › General). Nothing in the model changes: it is stored in SI.
    pub fn set_default_units(&mut self, units: fieldcraft_model::DisplaySystem) {
        let shown = self.session.units().clone();
        self.session.default_units = units.clone();
        self.prefs.units = units;
        self.prefs.save(self.services.prefs.as_ref());
        self.follow_units();
        // The units shown changed (the model has none of its own): a kept reply does not follow them by itself.
        if *self.session.units() != shown {
            self.reread_reply();
        }
    }

    /// Set the interface language preference (`i18n::validate_preference`) and save preferences.
    pub fn set_language(&mut self, language: String) {
        let normalized = crate::i18n::validate_preference(&language).unwrap_or_else(|_| crate::i18n::ENGLISH.into());
        if self.prefs.language != normalized {
            self.prefs.language = normalized;
            self.prefs.save(self.services.prefs.as_ref());
        }
    }

    /// Take `settings` as the Appearance settings (Settings › Appearance; a scale out of the kit's
    /// range keeps the one there is). The next frame puts them into effect and, once no pointer is
    /// held, keeps them in the preferences ([`ModelApp::apply_appearance`]).
    pub(crate) fn keep_appearance(&mut self, mut settings: solidcraft_ui_kit::prefs_appearance::AppearanceSettings) {
        if !solidcraft_ui_kit::prefs_appearance::UI_SCALE.contains(&settings.ui_scale) {
            settings.ui_scale = self.appearance.ui_scale;
        }
        self.appearance = settings;
    }

    /// Light (`dark` false) or Dark as the one theme: the app bar's theme button and
    /// `ui.set {dark}`. It is the Appearance theme from then on, even when it is the tone a theme
    /// following the system or a theme file shows already.
    pub(crate) fn choose_theme_mode(&mut self, dark: bool) {
        let mut settings = self.appearance.clone();
        settings.theme = if dark { "dark" } else { "light" }.into();
        self.keep_appearance(settings);
        self.settings_edited.appearance.theme = None;
        self.ui.dark = dark;
        self.shown_dark = dark;
    }

    /// Once a frame, before anything is drawn: the theme chosen with `ui.dark` (the app bar's
    /// Light/Dark theme, `ui.set {dark}`) kept as the Appearance theme, the zoom shortcuts taken
    /// into the interface scale, and the Appearance settings put into effect
    /// ([`theme::apply_appearance`]); `ui.dark` then says whether the theme in use is dark.
    fn apply_appearance(&mut self, ctx: &egui::Context) {
        if self.ui.dark != self.shown_dark {
            self.choose_theme_mode(self.ui.dark);
        }
        let mut settings = self.appearance.clone();
        solidcraft_ui_kit::prefs_appearance::zoom_shortcuts(ctx, &mut settings.ui_scale);
        if settings.ui_scale != self.appearance.ui_scale {
            self.settings_edited.appearance.ui_scale = None;
            self.keep_appearance(settings);
        }
        self.put_appearance_in_effect(ctx);
        // Kept once the pointer is let go, so a dragged slider does not write the file each frame;
        // a write that fails is tried again at its retry time, for which a frame is asked.
        self.pointer_held = ctx.input(|i| i.pointer.any_down());
        if !self.pointer_held && self.appearance != self.prefs.appearance() {
            let now = web_time::Instant::now();
            self.save_prefs_at(now);
            if let Some(retry) = &self.prefs_retry {
                ctx.request_repaint_after(retry.next_attempt.saturating_duration_since(now));
            }
        }
    }

    /// Put the Appearance settings as they are now into effect on `ctx`: the frame's start does
    /// it, and `ui.render` before it draws, so a `ui.settings` of the same control drain shows.
    pub(crate) fn put_appearance_in_effect(&mut self, ctx: &egui::Context) {
        if let Some(theme) = ctx.system_theme() {
            self.system_dark = theme == egui::Theme::Dark;
        }
        let applied = theme::apply_appearance(ctx, &self.appearance, self.system_dark);
        self.ui.dark = applied.dark;
        self.shown_dark = applied.dark;
        #[cfg(not(target_arch = "wasm32"))]
        if applied.restyled && self.services.system_fonts {
            fonts::install(ctx);
        }
    }

    pub(crate) fn save_prefs(&mut self) {
        self.save_prefs_at(web_time::Instant::now());
    }

    fn save_prefs_at(&mut self, now: web_time::Instant) {
        if self.capturing {
            return;
        }
        let panel_dirty = self.panels.as_ref().is_some_and(panels::PanelHost::is_dirty);
        let p = &self.prefs;
        let u = &self.ui;
        let ui_changed = u.nav_preset != p.nav_preset
            || u.reverse_zoom != p.reverse_zoom
            || u.navigation != p.navigation
            || u.browser_width != p.browser_width
            || u.browser_collapsed != p.browser_collapsed
            || u.browser_float != p.browser_float
            || u.browser_eye_left != p.browser_eye_left
            || u.status_bar != p.status_bar
            || u.history_dock != p.history_dock
            || u.history_open != p.history_open
            || u.legend_anchor != p.legend_anchor
            || (self.workspace_mode_chosen && p.workspace_mode != Some(u.workspace_mode))
            || (!self.pointer_held && self.appearance != p.appearance());
        if !panel_dirty && !ui_changed {
            self.prefs_retry = None;
            return;
        }
        if self.prefs_retry.as_ref().is_some_and(|r| now < r.next_attempt) {
            return;
        }
        let mut next = self.prefs.clone();
        next.nav_preset = self.ui.nav_preset.clone();
        next.reverse_zoom = self.ui.reverse_zoom;
        next.navigation = self.ui.navigation.clone();
        next.browser_width = self.ui.browser_width;
        next.browser_collapsed = self.ui.browser_collapsed;
        next.browser_float = self.ui.browser_float;
        next.browser_eye_left = self.ui.browser_eye_left;
        next.status_bar = self.ui.status_bar;
        next.history_dock = self.ui.history_dock;
        next.history_open = self.ui.history_open;
        next.legend_anchor = self.ui.legend_anchor;
        next.workspace_mode = self.workspace_mode_chosen.then_some(self.ui.workspace_mode);
        if !self.pointer_held {
            next.set_appearance(self.appearance.clone());
        }
        if panel_dirty {
            match self.panels.as_ref().map(panels::PanelHost::encode_prefs_layout) {
                Some(panels::store::EncodedLayout::Ready(raw)) => next.panel_layout = Some(raw),
                Some(panels::store::EncodedLayout::ExceedsBudget) => next.panel_layout = None,
                Some(panels::store::EncodedLayout::Error) | None => {}
            }
        }
        match next.save(self.services.prefs.as_ref()) {
            files::PrefsSaveOutcome::NoStore | files::PrefsSaveOutcome::Saved => {
                self.prefs = next;
                if let Some(panels) = &mut self.panels {
                    panels.ack_dirty();
                }
                self.prefs_retry = None;
            }
            files::PrefsSaveOutcome::SavedWithoutLayout => {
                next.panel_layout = None;
                self.prefs = next;
                if let Some(panels) = &mut self.panels {
                    panels.ack_dirty();
                }
                self.prefs_retry = None;
            }
            files::PrefsSaveOutcome::Failed => {
                let failures = self.prefs_retry.as_ref().map_or(1, |r| r.failures.saturating_add(1));
                self.prefs_retry = Some(PrefsRetry { next_attempt: now + prefs_retry_backoff(failures), failures });
            }
        }
    }

    /// Remember where a region of the window was drawn (`ui.inspect`'s `layout`).
    pub fn place(&mut self, region: &'static str, rect: egui::Rect) {
        self.layout.insert(region, rect);
    }

    /// Open, or close when it is open, a menu (see [`UiState::menu`]).
    pub fn toggle_menu(&mut self, key: &str) {
        self.ui.menu = if self.ui.menu.as_deref() == Some(key) { None } else { Some(key.to_string()) };
    }

    fn drain_control(&mut self, ctx: &egui::Context) {
        let Some(rx) = self.control_rx.take() else { return };
        for _ in 0..PER_FRAME {
            let Ok(req) = rx.try_recv() else { break };
            // The MCP server says so; anything else on the channel is a script.
            let origin = match req.params.get("client").and_then(Value::as_str) {
                Some("mcp") => fieldcraft_engine::usage::Origin::Mcp,
                _ => fieldcraft_engine::usage::Origin::Script,
            };
            let outcome = self.with_origin(origin, |app| control::handle(app, ctx, &req));
            // A request that changed the 3D mouse settings (`view.spacemouse.*` through
            // `engine.execute`) is kept and applied before the next request reads them.
            self.sync_spacemouse();
            match outcome {
                control::Outcome::Done(v) => {
                    let _ = req.reply.send(v);
                }
                control::Outcome::Pending => {
                    let _ = req.reply.send(json!({control::PENDING: true}));
                }
                control::Outcome::Screenshot { path } => {
                    let deadline = self.now + SHOT_TIMEOUT;
                    self.shots.push(Shot { path, reply: req.reply.clone(), frames: 0, image: None, deadline });
                }
            }
            ctx.request_repaint();
        }
        self.control_rx = Some(rx);
    }

    /// Ask for pending screenshots once their request's changes are drawn, and save the ones
    /// that arrived.
    fn screenshots(&mut self, ctx: &egui::Context) {
        if self.shots.is_empty() {
            return;
        }
        for shot in std::mem::take(&mut self.shots) {
            match shot.image.as_ref().and_then(|rx| rx.try_recv().ok()) {
                Some(image) => {
                    let _ = shot.reply.send(control::save_screenshot(&image, shot.path.as_deref()));
                }
                None => self.shots.push(shot),
            }
        }
        let now = self.now;
        // No frame was presented in time (a hidden window, a locked screen): draw the window
        // offscreen instead.
        let (late, waiting): (Vec<Shot>, Vec<Shot>) = std::mem::take(&mut self.shots).into_iter().partition(|s| now > s.deadline);
        self.shots = waiting;
        for s in late {
            let _ = s.reply.send(control::capture_to(self, control::window_size(ctx), s.path.as_deref()));
        }
        self.shots.retain_mut(|s| {
            s.frames += 1;
            if s.image.is_none() && s.frames >= 3 {
                let (tx, rx) = inbox::channel();
                let repaint = ctx.clone();
                ctx.request_screenshot(move |image| {
                    let _ = tx.send(image);
                    repaint.request_repaint();
                });
                s.image = Some(rx);
            }
            true
        });
        if !self.shots.is_empty() {
            ctx.request_repaint_after(std::time::Duration::from_millis(16));
        }
    }
}

/// A design's bodies tessellated for drawing and picking, each with its names.
/// Each drawn body: its names, its display tessellation (in metres) and the surface's unit
/// normal at each of its positions (empty: drawn flat).
type BodyMeshes = Vec<(selection::BodyNames, fieldcraft_geometry::SurfaceMesh, Vec<[f64; 3]>)>;

/// Whether `a` and `b` are the same open design (or both none).
fn same_design(a: &Option<Arc<fieldcraft_geometry::Design>>, b: &Option<Arc<fieldcraft_geometry::Design>>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => Arc::ptr_eq(a, b),
        (None, None) => true,
        _ => false,
    }
}

/// Tessellate `design`'s bodies (seconds for a large part): the bodies drawn, and why the
/// others cannot be.
#[allow(clippy::disallowed_methods, reason = "on a job's worker (`Prebuilt`), or in the window when a command run there changed the design")]
fn tessellate(design: &fieldcraft_geometry::Design) -> (BodyMeshes, Vec<String>) {
    let mut failed = Vec::new();
    let meshes = design
        .bodies
        .iter()
        .filter_map(|body| {
            // SolidCraft's display tessellation: each face in its own (u, v), with surface normals.
            let (mut mesh, normals) = body.display_mesh().map_err(|e| failed.push(format!("{}: {e}", body.name))).ok()?;
            // The geometry is in millimetres, the scene in metres.
            let m = fieldcraft_engine::units::geometry_point;
            let names_of_edges = body.edge_names(&mesh);
            let names = selection::BodyNames {
                name: body.name.clone(),
                faces: body.faces().iter().map(|f| f.name.clone()).collect(),
                edge_lengths: edge_lengths(body, &names_of_edges),
                edges: names_of_edges,
                edge_faces: mesh.edge_faces.clone(),
                vertices: body.vertex_names(&mesh).into_iter().map(|v| (v.name, m(v.point).into())).collect(),
            };
            mesh.positions.iter_mut().chain(mesh.edges.iter_mut().flatten()).for_each(|p| *p = m(*p));
            Some((names, mesh, normals))
        })
        .collect();
    (meshes, failed)
}

/// The lengths of `body`'s edges named `names` (the drawn ones) along their exact curves, as the
/// engine sizes seeds by them (#1524); empty when the body's edges cannot be listed.
fn edge_lengths(body: &fieldcraft_geometry::Shape, names: &[String]) -> Vec<f64> {
    let Ok(edges) = body.edges() else { return Vec::new() };
    let by_name: std::collections::BTreeMap<&str, f64> = edges.iter().map(|e| (e.name.as_str(), e.length)).collect();
    names.iter().map(|n| by_name.get(n.as_str()).copied().unwrap_or(f64::NAN)).collect()
}

/// A session's display data, built by the job that made the session on its worker so that the
/// window only adopts it ([`ModelApp::display`]): drawing a large model and tessellating its
/// design take long enough to stall a frame (#552).
pub struct Prebuilt {
    /// The session revision it was built for.
    revision: u64,
    /// The model's elements as drawn ([`draw`]).
    model: DisplayMesh,
    /// The design's bodies tessellated and why the others cannot be drawn; `None` when the
    /// window has drawn this design already.
    bodies: Option<(BodyMeshes, Vec<String>)>,
}

impl Prebuilt {
    /// Build `session`'s display data (on a job's worker); its design is tessellated unless it
    /// is `drawn`, the one the window draws.
    pub fn of(session: &Session, drawn: &Option<Arc<fieldcraft_geometry::Design>>) -> Prebuilt {
        let bodies = (!same_design(&session.design, drawn)).then(|| session.design.as_deref().map(tessellate).unwrap_or_default());
        Prebuilt { revision: session.revision(), model: draw(session), bodies }
    }
}

/// The model's elements as drawn, without the hidden bodies', the wireframe bodies' as edges.
#[allow(clippy::disallowed_methods, reason = "on a job's worker (`Prebuilt`), or in the window after a change made there")]
fn draw(session: &Session) -> DisplayMesh {
    DisplayMesh::from_model_view(&session.model, &session.hidden_elements(), &session.wire_elements())
}

/// Seconds a screenshot waits for a presented frame.
const SHOT_TIMEOUT: f64 = 8.0;
/// Vertical field of view of the perspective camera (radians).
const PERSPECTIVE_FOV: f64 = 0.6;

/// A body is cut by a section plane when it has surface points farther from the plane than this
/// fraction of the model's diagonal, on both sides.
const SECTION_SIDE: f64 = 1e-6; // unit-factors: relative to the model's diagonal
/// The smallest diagonal [`SECTION_SIDE`] is taken of (metres), so an empty model still has a side.
const MIN_SECTION_DIAGONAL: f64 = 1e-9; // unit-factors: a floor in metres (SI)

impl ModelApp {
    /// Whether the ribbon lists `id`: in the Results workspace a command that does not fit the
    /// shown step's kind is left out (scripts still get its refusal).
    pub fn listed(&self, id: &str) -> bool {
        if self.ui.workspace != Workspace::Results {
            return true;
        }
        let command = catalogue::find(id).map_or(Some(id), |c| c.command());
        command.and_then(fieldcraft_engine::find_command).is_none_or(|spec| self.session.applies_to_shown(spec))
    }

    /// Why a toolbar entry or a command cannot start now: what its command needs that the
    /// session lacks (`fieldcraft_engine::requirement`). `None` when it can start, and for
    /// coming-soon entries and unknown ids (which say so themselves).
    pub fn unavailable(&self, id: &str) -> Option<fieldcraft_engine::requirement::Unavailable> {
        let command = catalogue::find(id).map_or(Some(id), |c| c.command())?;
        let spec = fieldcraft_engine::find_command(command)?;
        self.availability(spec).err()
    }

    /// Whether `spec` can start now ([`fieldcraft_engine::Session::availability`]), where a
    /// selection stands in for the set a load, boundary condition or coupling needs: its form
    /// takes the picked faces, curves or nodes as a set made on OK ([`Self::target_selection`],
    /// #1459), so no set has to exist first.
    pub fn availability(&self, spec: &fieldcraft_engine::CommandSpec) -> Result<(), fieldcraft_engine::requirement::Unavailable> {
        use fieldcraft_engine::requirement::{Missing, Requirement};
        let Err(mut u) = self.session.availability(spec) else { return Ok(()) };
        // Asked only when a region is missing: a section's question resolves the picked faces.
        if u.missing.iter().any(|m| matches!(m, Missing(Requirement::Set | Requirement::Target))) && self.selection_targets(spec.id) {
            u.missing.retain(|m| !matches!(m, Missing(Requirement::Set | Requirement::Target)));
            if u.missing.is_empty() {
                return Ok(());
            }
        }
        Err(u)
    }

    /// The geometry faces among the picks.
    fn picked_faces(&self) -> Vec<&fieldcraft_model::GeometryRef> {
        self.pick
            .selection
            .items()
            .iter()
            .filter_map(|i| match i {
                selection::Item::Geometry(g) if matches!(g.entity, fieldcraft_model::Entity::Face(_)) => Some(g),
                _ => None,
            })
            .collect()
    }

    /// Whether shells fill every one of `faces` (each is the region of an element), in one pass
    /// over the mesh.
    fn shells_fill(&self, faces: &[&fieldcraft_model::GeometryRef]) -> bool {
        let c = self.session.model.classification();
        let tags: Vec<Vec<u32>> = faces.iter().map(|f| c.tags_selected_by(f)).collect();
        let wanted: std::collections::BTreeSet<u32> = tags.iter().flatten().copied().collect();
        let filled: std::collections::BTreeSet<u32> = c.elements().values().filter_map(|t| t.region).filter(|r| wanted.contains(r)).collect();
        tags.iter().all(|t| t.iter().any(|r| filled.contains(r)))
    }

    /// Whether command `id`'s form takes the current selection as a set made from it: a new load,
    /// boundary condition, coupling or rigid wall with something picked. A section does only for
    /// picked faces that shells fill (#1355): a solid's face never carries one, and a section on
    /// bodies is assigned from their menu. An edit keeps the region it has.
    fn selection_targets(&self, id: &str) -> bool {
        if self.pick.selection.is_empty() {
            return false;
        }
        match id {
            "model.load.create" | "model.boundary_condition.create" | "model.coupling.create" | "interaction.rigid_wall" => true,
            "model.section.create" => {
                let faces = self.picked_faces();
                faces.len() == self.pick.selection.items().len() && self.shells_fill(&faces)
            }
            _ => false,
        }
    }
}

/// A command's name as people see it (its label).
pub fn command_label(id: &str) -> &str {
    fieldcraft_engine::find_command(id).map_or(id, |c| c.label)
}

/// What a probe of `node` read (`solve.probe`'s reply), as (what, value) rows with units from
/// `units` (the reply's): displacement, reaction, stresses, temperature, velocity or a mode's shape, and the
/// contour shown when it is none of those. Round-off beside the result's largest value is 0.
fn probe_rows(reply: &Value, plot: Option<&results::Plot>, units: &DisplaySystem, node: u32, mode: usize) -> Vec<(String, String)> {
    use fieldcraft_engine::results::{Field, Pick, Quantity, displacements, magnitude, unit_of, with_unit as titled};
    let at = reply.pointer("/nodes/0").or_else(|| reply.pointer("/points/0")).cloned().unwrap_or(Value::Null);
    let vector = |key: &str| at.get(key).and_then(|v| serde_json::from_value::<[f64; 3]>(v.clone()).ok());
    let unit = |q: Quantity| unit_of(q, units);
    // The largest displacement of the result shown, in the display units: the scale round-off
    // is read against.
    let largest = plot.map_or(0.0, |p| {
        let si = displacements(&p.result, Pick { mode, frame: p.pick.frame })
            .map_or(0.0, |u| u.iter().map(|v| magnitude(*v)).filter(|m| m.is_finite()).fold(0.0, f64::max));
        Field::Displacement.shown(&p.result, si, units)
    });
    let mut rows = Vec::new();
    // Commands return solved data, independently of display interpolation. Keep that
    // distinction beside the numbers, including when an earlier nonlinear shape is drawn.
    use fieldcraft_engine::results::Kind;
    match plot.map(|p| p.result.kind()) {
        Some(Kind::Static(_)) => rows.push(("Probe values".into(), "Solved final state".into())),
        Some(Kind::Frequency(_) | Kind::Buckling(_)) => rows.push(("Probe values".into(), "Unscaled mode shape".into())),
        _ => {}
    }
    let vector_row = |rows: &mut Vec<(String, String)>, name: &str, v: [f64; 3], q: Quantity, scale: f64| {
        let u = unit(q);
        rows.push((titled(name, u.as_deref()), results::components(&v, scale)));
        rows.push((format!("|{name}|"), results::with_unit(results::number_in(magnitude(v), scale), u.as_deref())));
    };
    if let Some(u) = vector("displacement") {
        vector_row(&mut rows, "U", u, Quantity::Length, largest);
    }
    if let Some(rf) = vector("reaction").filter(|r| r.iter().any(|c| *c != 0.0)) {
        rows.push((titled("RF", unit(Quantity::Force).as_deref()), results::components(&rf, 0.0)));
    }
    let stress = at.get("stress").and_then(|v| serde_json::from_value::<[f64; 6]>(v.clone()).ok());
    let mises = at.get("von_mises").and_then(Value::as_f64);
    let stress_unit = unit(Quantity::Pressure);
    if let Some(m) = mises {
        rows.push(("Mises".into(), results::with_unit(results::number(m), stress_unit.as_deref())));
    }
    if let Some(t) = stress {
        let scale = mises.unwrap_or(0.0);
        rows.push((titled("S xx, yy, zz", stress_unit.as_deref()), results::components(&t[..3], scale)));
        rows.push((titled("S xy, xz, yz", stress_unit.as_deref()), results::components(&t[3..], scale)));
        let p = fieldcraft_engine::results::principal(&t);
        rows.push((titled("Principal", stress_unit.as_deref()), results::components(&p, scale)));
    }
    if let Some(t) = at.get("temperature").and_then(Value::as_f64) {
        rows.push(("T".into(), results::with_unit(results::number(t), unit(Quantity::Temperature).as_deref())));
    }
    if let Some(q) = vector("heat_flux") {
        rows.push((titled("q", unit(Quantity::HeatFlux).as_deref()), results::components(&q, 0.0)));
    }
    if let Some(v) = vector("velocity") {
        vector_row(&mut rows, "V", v, Quantity::Velocity, 0.0);
    }
    if let Some(p) = at.get("pressure").and_then(Value::as_f64) {
        rows.push((titled("p", unit(Quantity::Pressure).as_deref()), results::number(p)));
    }
    if let Some(shape) = vector("shape") {
        rows.push((format!("Mode {mode} shape (normalised)"), results::components(&shape, largest)));
    }
    let contour = plot.and_then(|p| p.contour.as_ref().map(|c| (c.field, c.at(p.result.nodes(), node), &p.result)));
    if let Some((field, v, result)) =
        contour.filter(|(f, ..)| !matches!(f, Field::VonMises | Field::Temperature) && !f.label().starts_with("Displacement"))
    {
        let label = if plot.is_some_and(|p| p.amplitude.is_some()) { format!("Displayed {}", field.label()) } else { field.label().to_string() };
        rows.push((label, results::with_unit(results::number(v), field.unit(result, units).as_deref())));
    }
    rows
}

/// The tests that open a GPU device take turns, for as long as the device lives: several devices
/// open at once in one process hung NVIDIA's driver on a GB10 (#614). A test that failed while
/// holding the turn leaves it to the next.
#[cfg(test)]
pub(crate) fn gpu_turn() -> std::sync::MutexGuard<'static, ()> {
    static TURN: std::sync::Mutex<()> = std::sync::Mutex::new(());
    TURN.lock().unwrap_or_else(|e| e.into_inner())
}

/// What the open Line Mesh form draws: the sketch it names (none: every sketch) and the curves it
/// lists (none: all of them), or `None` when it meshes a body's edges or a frame's members.
type LineSelection = Option<(Option<String>, Option<Vec<String>>)>;

/// The Line Mesh form's selection from its `text`.
fn line_selection(text: &str) -> LineSelection {
    let params = serde_json::from_str::<Value>(text).unwrap_or(Value::Null);
    let given = |k: &str| params.get(k).is_some_and(|v| !v.is_null() && v != &json!("") && v != &json!([]));
    // A body's edges and a frame's members are on bodies drawn already.
    if given("body") || given("edges") || given("frame") {
        return None;
    }
    let sketch = params.get("sketch").and_then(Value::as_str).filter(|n| !n.is_empty()).map(str::to_string);
    let curves = params
        .get("curves")
        .and_then(Value::as_array)
        .map(|a| a.iter().filter_map(Value::as_str).map(str::to_string).collect::<Vec<_>>())
        .filter(|c| !c.is_empty());
    Some((sketch, curves))
}

/// A selection's key for [`ModelApp::line_preview`] (never 0, the key of nothing drawn).
fn line_key_of(selection: &LineSelection) -> u64 {
    let mut h = std::hash::DefaultHasher::new();
    selection.hash(&mut h);
    h.finish().max(1)
}

/// Whether command `command`, with the form text `text`, acts on the view's picks: a load,
/// boundary condition, section or coupling whose set is still `set`, the one Use selection made
/// or found for them. A New Set keeps them, to be used again.
fn takes_picks_as_region(command: &str, text: &str, set: &str) -> bool {
    let params = serde_json::from_str::<Value>(text).unwrap_or(Value::Null);
    // Only the field the command takes its set from: a pressure's stale `target` is not its region.
    selection::region(command, &params) == Some(set)
}

#[cfg(test)]
mod tests {
    use fieldcraft_render::Vec3;

    use super::*;

    /// OK spends the picks only when the field the command takes its set from names their set: a
    /// pressure's `set`, a force's `target`, whatever the other field still holds (#1590).
    #[test]
    fn picks_are_spent_only_through_the_field_the_command_reads() {
        let load = "model.load.create";
        let pressure = |set: &str, target: &str| json!({"name": "p", "type": "pressure", "set": set, "target": {"set": target}}).to_string();
        assert!(!takes_picks_as_region(load, &pressure("end", "picked"), "picked"));
        assert!(takes_picks_as_region(load, &pressure("picked", "end"), "picked"));
        let force = json!({"name": "f", "type": "force", "target": {"set": "picked"}, "set": "end"}).to_string();
        assert!(takes_picks_as_region(load, &force, "picked"));
        assert!(!takes_picks_as_region(load, &force, "end"));
        let section = json!({"name": "s", "set": "picked", "target": {"set": "end"}}).to_string();
        assert!(takes_picks_as_region("model.section.create", &section, "picked"));
        assert!(!takes_picks_as_region("model.set.create", &json!({"name": "picked"}).to_string(), "picked"));
    }

    /// probe_rows reads a finite-volume reply (`points[0]`): its pressure row and the vorticity row.
    #[test]
    fn probe_rows_read_a_finite_volume_reply() {
        let reply = json!({"points": [{"velocity": [1.0, 0.0, 0.0], "speed": 1.0, "pressure": 2.0, "vorticity": 3.0}]});
        let rows = probe_rows(&reply, None, &DisplaySystem::default(), 1, 1);
        assert!(rows.iter().any(|(k, _)| k.starts_with('p')), "{rows:?}");
    }

    #[test]
    fn commands_run_through_the_engine_and_report_in_the_status_bar() {
        let mut app = ModelApp::new(Session::default());
        let key = app.scene_key();
        app.run("mesh.node.add", json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        assert_eq!(app.status.as_ref().map(|s| s.text.as_str()), Some("Add Node done"));
        assert_ne!(app.scene_key(), key, "a model change rebuilds the scene");
        let err = app.run("mesh.node.add", json!({"label": 0, "xyz": [0, 0, 0]})).unwrap_err();
        assert!(app.status.as_ref().is_some_and(|s| s.error && s.text.starts_with("Add Node:")), "{err}");
        app.run("model.info", json!({})).unwrap();
        assert!(app.status.as_ref().is_some_and(|s| s.text.starts_with("1 node, 0 elements")), "{:?}", app.status);
    }

    /// Save View keeps the viewport's camera; showing the view turns the viewport back to it.
    #[test]
    fn a_saved_view_turns_the_viewport_back() {
        let mut app = ModelApp::new(Session::default());
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        app.run("solve.run", json!({})).unwrap();
        app.cam.yaw = 0.5;
        app.cam.pitch = 0.25;
        app.follow_camera();
        app.run("view.save", json!({"name": "Side"})).unwrap();
        assert!((app.session.view.views[0].camera.as_ref().unwrap()["yaw"].as_f64().unwrap() - 0.5f64.to_degrees()).abs() < 1e-9);
        app.cam.yaw = -1.0;
        app.run("view.restore", json!({"name": "Side"})).unwrap();
        app.follow_camera();
        assert!((app.cam.yaw - 0.5).abs() < 1e-9 && (app.cam.pitch - 0.25).abs() < 1e-9, "{:?}", app.cam);
        // Once per request: a later turn stays.
        app.cam.yaw = 1.0;
        app.follow_camera();
        assert_eq!(app.cam.yaw, 1.0);
    }

    /// #1961: a saved view keeps the viewport's style, and showing it draws the viewport in it.
    #[test]
    fn a_saved_view_brings_back_the_viewports_style_and_section() {
        let mut app = ModelApp::new(Session::default());
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        app.ui.style = Style::Shaded;
        app.run("view.section", json!({"plane": "x"})).unwrap();
        assert_eq!(app.ui.style, Style::Shaded, "another command leaves it");
        let plane = app.session.section;
        app.run("view.save", json!({"name": "Cut"})).unwrap();
        app.ui.style = Style::Wireframe;
        app.run("view.section", json!({"off": true})).unwrap();
        app.run("view.restore", json!({"name": "Cut"})).unwrap();
        assert_eq!((app.ui.style, app.session.section.is_some()), (Style::Shaded, plane.is_some()));
        // A new model is drawn in the viewport's style.
        app.run("file.new", json!({})).unwrap();
        assert_eq!(app.ui.style, Style::Shaded);
    }

    #[test]
    fn restoring_a_saved_fit_without_a_target_preserves_camera_placement() {
        let mut app = ModelApp::new(Session::default());
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        app.run("view.save", json!({"name": "Turn", "camera": {"yaw": 30, "pitch": 20, "fit": true}})).unwrap();
        app.cam.target = Vec3::new(0.02, 0.03, 0.04);
        app.cam.distance = 0.1;
        let placed = (app.cam.target, app.cam.distance);
        app.run("view.restore", json!({"name": "Turn"})).unwrap();
        app.follow_camera();
        assert_eq!((app.cam.target, app.cam.distance), placed);
        assert!((app.cam.yaw - 30f64.to_radians()).abs() < 1e-9);
    }

    /// A model saved showing a view opens with that view's camera, not the home view (#646).
    #[test]
    fn a_model_opens_with_the_camera_of_the_view_it_was_saved_showing() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-view-open-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("side.fieldcraft").to_string_lossy().into_owned();
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        app.run("solve.run", json!({})).unwrap();
        app.run("view.save", json!({"name": "Side", "camera": {"yaw": -60, "pitch": 25}})).unwrap();
        app.run("file.save_as", json!({"path": path})).unwrap();
        // Opened as the window opens files: in the background, from an empty session.
        for _ in 0..2 {
            app.run("file.new", json!({})).unwrap();
            draw(&mut app, &ctx, 1280.0, 800.0);
            app.start_job("file.open", json!({"path": path})).unwrap();
            while app.loading.is_some() {
                draw(&mut app, &ctx, 1280.0, 800.0);
                std::thread::sleep(std::time::Duration::from_millis(5));
            }
            draw(&mut app, &ctx, 1280.0, 800.0);
            assert!((app.cam.yaw - (-60f64).to_radians()).abs() < 1e-9 && (app.cam.pitch - 25f64.to_radians()).abs() < 1e-9, "{:?}", app.cam);
        }
        assert!((app.cam.yaw - (-60f64).to_radians()).abs() < 1e-9 && (app.cam.pitch - 25f64.to_radians()).abs() < 1e-9, "{:?}", app.cam);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn opening_imported_results_preserves_the_saved_target_and_distance() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-external-camera-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("external.fieldcraft");
        let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/recipes/vtu-bending-strip/bending.pvd");
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.run("file.sample", json!({"name":"cantilever"})).unwrap();
        app.run("solve.run", json!({})).unwrap();
        assert!(app.session.results_view.is_some());
        app.run("results.import.vtu", json!({"path":source})).unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        app.cam.target = Vec3::new(0.02, 0.03, 0.04);
        app.cam.distance = 0.01;
        let saved = app.cam;
        app.follow_camera();
        let captured = app.run("view.save", json!({"name":"Detail"})).unwrap();
        assert!(captured["view"]["results"].is_null());
        app.run("view.restore", json!({"name":"Detail"})).unwrap();
        assert!(fieldcraft_engine::external_view::visible(&app.session).is_some());
        app.run("file.save_as", json!({"path":path,"results":true})).unwrap();
        app.run("file.new", json!({})).unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        app.run("file.open", json!({"path":path})).unwrap();
        for _ in 0..3 {
            draw(&mut app, &ctx, 1280.0, 800.0);
            assert!(fieldcraft_engine::external_view::visible(&app.session).is_some());
            assert!(app.cam.target.dist(saved.target) < 1e-12);
            assert!((app.cam.distance - saved.distance).abs() < 1e-12);
        }
        let without_results = dir.join("model.fieldcraft");
        app.run("file.save_as", json!({"path":without_results,"results":false})).unwrap();
        let reopened = app.run("file.open", json!({"path":without_results})).unwrap();
        assert!(app.session.external_results().is_none());
        assert!(reopened["view"]["camera"].is_null());
        std::fs::remove_dir_all(dir).unwrap();
    }

    /// Status lines say what changed, in words, whatever started the command (#333), and the
    /// document is named after the sample opened (#334).
    #[test]
    fn status_lines_say_what_changed() {
        let mut app = ModelApp::new(Session::default());
        assert_eq!(app.model_name(), "Untitled");
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        assert_eq!(app.model_name(), "Cantilever (sample)");
        let status = |app: &ModelApp| app.status.as_ref().map(|s| s.text.clone()).unwrap_or_default();
        assert_eq!(status(&app), "Opened the Cantilever sample");
        app.run("solve.run", json!({})).unwrap();
        assert_eq!(status(&app), "Solved 2 steps");
        app.run("results.deformed", json!({"step": "Load", "show": true})).unwrap();
        assert_eq!(status(&app), "Showing Load deformed");
        app.run("results.deformed", json!({"step": "Load", "scale": 2})).unwrap();
        assert_eq!(status(&app), "Showing Load deformed ×2");
        app.run("results.contour", json!({"step": "Load", "field": "von_mises"})).unwrap();
        assert_eq!(status(&app), "Showing Von Mises stress on Load");
        app.run("results.modes", json!({"step": "Modes", "mode": 2})).unwrap();
        // The default system shows frequencies in Hz; with `auto` the mode takes the prefix its
        // value reaches one in.
        let fixed = status(&app);
        let hz: f64 =
            fixed.strip_prefix("Mode 2: ").and_then(|s| s.strip_suffix(" Hz")).and_then(|s| s.replace(',', "").parse().ok()).unwrap_or(f64::NAN);
        assert!(hz.is_finite(), "{fixed}");
        app.run("model.units", json!({"system": "mm-t-s-N-MPa", "overrides": {"frequency": "auto"}})).unwrap();
        app.run("results.modes", json!({"step": "Modes", "mode": 2})).unwrap();
        let unit = app.session.units().unit_for(fieldcraft_model::units::Quantity::Frequency, hz).symbol().to_string();
        assert!(status(&app).starts_with("Mode 2: ") && status(&app).ends_with(&format!(" {unit}")), "{} in {unit}", status(&app));
        app.run("model.units", json!({"system": "default"})).unwrap();
        app.run("results.clear", json!({})).unwrap();
        assert_eq!(status(&app), "Back to the model");
        app.run("model.material.create", json!({"name": "Al", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.33}})).unwrap();
        assert_eq!(status(&app), "Added material Al");
        app.run("model.material.delete", json!({"name": "Al"})).unwrap();
        assert_eq!(status(&app), "Deleted material Al");
    }

    /// Every command run from the UI reports one readable line, never its JSON, in every state
    /// tried (empty, a solved sample); a reply with more to it opens in the context panel.
    #[test]
    fn every_reply_reads_as_one_line() {
        let empty = Session::default();
        let mut solved = ModelApp::new(Session::default());
        solved.open_sample("cantilever");
        solved.wait_loaded();
        solved.run("solve.run", json!({})).unwrap();
        let mut ran = 0;
        for session in [empty, solved.session.clone()] {
            // Every command bare, and the queries that need parameters with ones the sample has.
            let bare = fieldcraft_engine::commands().iter().filter(|c| !c.id.starts_with("file.")).map(|c| (c.id, json!({})));
            let queries = [
                ("model.set.resolve", json!({"name": "root"})),
                ("solve.probe", json!({"step": "Load", "nodes": [1, 2]})),
                ("solve.probe", json!({"step": "Modes", "set": "tip", "mode": 1})),
                ("results.reactions", json!({"step": "Load"})),
            ];
            for (id, params) in bare.chain(queries) {
                let mut app = ModelApp::new(session.clone());
                let r = app.run(id, params);
                let Some(status) = app.status.clone() else { continue };
                let text = status.text;
                assert!(!text.contains('\n'), "{id}: {text}");
                if r.is_ok() {
                    ran += 1;
                    assert!(!text.contains("{\"") && !text.contains("[{") && text.chars().count() <= 200, "{id}: {text}");
                }
            }
        }
        assert!(ran >= 20, "only {ran} commands ran");
    }

    /// The Evaluate tab's results commands answer with values: their reply opens in the context panel, as Probe's
    /// does, while a command that changes the results display leaves it alone.
    #[test]
    fn a_results_query_shows_its_values_in_the_panel() {
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        app.start("results.linearize").unwrap();
        let line = json!({"step": "Load", "from": [52.5, 2.5, 0], "to": [52.5, 2.5, 20]});
        app.dialog.as_mut().unwrap().text = line.to_string();
        app.run_dialog().unwrap();
        let reply = app.reply.clone().expect("the linearised stresses are shown");
        assert_eq!(reply.command, "results.linearize");
        assert!(reply.value["membrane"].is_array(), "{}", reply.value);
        app.reply = None;
        app.run("results.contour", json!({"step": "Load", "field": "von_mises"})).unwrap();
        assert!(app.reply.is_none(), "the viewport shows it");
    }

    /// Check Model and the Step Table open their readable view in the context panel, which
    /// follows the model as it changes.
    #[test]
    fn check_model_opens_its_diagnostics_in_the_panel() {
        let mut app = ModelApp::new(Session::default());
        app.run("model.check", json!({})).unwrap();
        let status = app.status.clone().unwrap();
        assert_eq!(status.text, "2 errors, 0 warnings");
        assert!(app.reply.as_ref().is_some_and(|r| r.command == "model.check"));
        assert!(context::has_context(&mut app));
        let corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        app.run("mesh.block", json!({"body": "A", "kind": "hex8", "corners": corners, "divisions": [1, 1, 1]})).unwrap();
        let messages = app.reply.as_ref().map(|r| r.value["diagnostics"].to_string()).unwrap_or_default();
        assert!(!messages.contains("the mesh has no elements"), "the check follows the model: {messages}");
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        app.run("model.activity", json!({})).unwrap();
        assert_eq!(app.status.unwrap().text, "2 steps, 1 boundary condition, 1 load");
    }

    /// Commands run from outside the ribbon bring their tab; queries and Tools commands leave it.
    #[test]
    fn the_ribbon_follows_commands_to_their_stage() {
        let mut app = ModelApp::new(Session::default());
        app.ui.select_tab(Tab::View);
        app.run("mesh.node.add", json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        assert_eq!((app.ui.workspace, app.ui.tab), (Workspace::Mesh, Tab::Mesh));
        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        assert_eq!((app.ui.workspace, app.ui.tab), (Workspace::Model, Tab::Materials));
        // A query and a failed command leave it; so does undo (Tools).
        app.run("mesh.quality", json!({})).ok();
        let _ = app.run("model.load.create", json!({"name": "bad"}));
        app.run("edit.undo", json!({})).unwrap();
        assert_eq!(app.ui.tab, Tab::Materials);
        // A script follows its last command with a stage.
        app.run_script(&json!([{"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}}, {"command": "model.info", "params": {}}]))
            .unwrap();
        assert_eq!(app.ui.tab, Tab::Mesh);
        // The ribbon's own entries never move it.
        app.ui.select_tab(Tab::Materials);
        app.start("model.units").unwrap();
        assert_eq!(app.ui.tab, Tab::Materials);
    }

    /// Two blocks meshed apart: the Merge Nodes form shows the nodes it would merge before OK,
    /// and Check Duplicates selects what it finds (#234).
    #[test]
    fn node_merge_previews_and_the_duplicate_check_selects() {
        let mut app = ModelApp::new(Session::default());
        for (body, x0) in [("A", 0.0), ("B", 1.0)] {
            let x1 = x0 + 1.0;
            let c = [[x0, 0., 0.], [x1, 0., 0.], [x1, 1., 0.], [x0, 1., 0.], [x0, 0., 1.], [x1, 0., 1.], [x1, 1., 1.], [x0, 1., 1.]];
            app.run("mesh.block", json!({"body": body, "kind": "hex8", "corners": c, "divisions": [1, 1, 1], "merge": 0})).unwrap();
        }
        assert!(app.merge_preview().is_empty(), "no form open");
        app.start("mesh.node.merge").unwrap();
        assert_eq!(app.merge_preview().len(), 8, "four pairs on x = 1");
        let (_, overlay) = app.overlay();
        assert!(!overlay.points.is_empty());
        app.dialog = None;
        app.run("mesh.check.duplicates", json!({})).unwrap();
        assert_eq!(app.pick.selection.len(), 8 + 2, "the coincident nodes and the two crack faces");
        app.run("mesh.node.merge", json!({})).unwrap();
        assert_eq!(app.session.model.nodes().len(), 12);
        app.run("mesh.check.duplicates", json!({})).unwrap();
        assert!(app.pick.selection.is_empty());
    }

    /// #650: the Solve Fluid form shows the run's memory against this machine's bound before
    /// OK, takes caps raised above their defaults, and says what to change when a cap is short.
    #[test]
    fn the_solve_fluid_form_estimates_the_memory_and_takes_raised_caps() {
        let mut app = ModelApp::new(Session::default());
        app.session.limits.memory = 32_000_000_000;
        for (id, p) in [
            ("model.material.create", json!({"name": "Oil", "density": 1e-9, "fluid": {"type": "newtonian", "viscosity": 1e-9}})),
            ("model.fluid_domain.create", json!({"name": "Box", "material": "Oil", "min": [0, 0, 0], "max": [40, 10, 10], "spacing": 1})),
            ("model.step.create", json!({"name": "Flow", "procedure": {"type": "fluid", "domain": "Box", "end_time": 1, "frames": 24}})),
        ] {
            app.run(id, p).unwrap();
        }
        assert!(app.fluid_note().is_none(), "no form open");
        app.start("solve.fluid").unwrap();
        let (note, problem) = app.fluid_note().unwrap();
        assert!(note.starts_with("Memory: 25 frames × 4,000 cells: 2 MB of frames"), "{note}");
        assert!(note.contains("Runs with raised caps may take up to 32.0 GB on this machine"), "{note}");
        assert!(problem.is_none(), "{problem:?}");
        let fields = fieldcraft_engine::find_command("solve.fluid").and_then(|c| c.form).unwrap();
        let set = |app: &mut ModelApp, p: Value| {
            if let Some(d) = app.dialog.as_mut() {
                d.text = p.to_string();
            }
        };
        // A raised frame cap is a valid entry and leaves the run within the bound.
        let raised = json!({"max_frame_bytes": 8_000_000_000u64, "max_cells": 20_000_000});
        assert!(crate::form::messages(fields, raised.as_object().unwrap()).is_empty());
        set(&mut app, raised);
        assert_eq!(app.fluid_note().unwrap().1, None);
        // A short cap: the note says how many frames fit and what to raise the cap to.
        set(&mut app, json!({"max_frame_bytes": 1_000_000}));
        let problem = app.fluid_note().unwrap().1.unwrap();
        assert!(problem.contains("15 frames fit: set the step's `frames` to at most 14, or raise `max_frame_bytes` to 1600000"), "{problem}");
        // Above what this machine allows.
        set(&mut app, json!({"max_frame_bytes": 40_000_000_000u64}));
        let problem = app.fluid_note().unwrap().1.unwrap();
        assert!(problem.contains("this machine allows"), "{problem}");
    }

    /// Relax Nodes: a click places the sphere, Alt + scroll sizes it, the form previews the moved
    /// nodes and the region's quality, and the sphere is drawn translucent (#398).
    #[test]
    fn relax_nodes_places_its_sphere_and_previews() {
        let mut app = ModelApp::new(Session::default());
        let c = [[0., 0., 0.], [4., 0., 0.], [4., 4., 0.], [0., 4., 0.], [0., 0., 4.], [4., 0., 4.], [4., 4., 4.], [0., 4., 4.]];
        app.run("mesh.block", json!({"body": "A", "kind": "hex8", "corners": c, "divisions": [4, 4, 4]})).unwrap();
        // A spike inside.
        let n = node_at(&app, [2.0, 2.0, 2.0]);
        let spike = fieldcraft_engine::units::geometry_point([2.7, 2.6, 2.5]);
        app.session.model.set_node(n, spike).unwrap();
        app.model_changed();
        assert!(!app.relaxing() && app.relax_preview().is_none());
        app.start("mesh.node.relax").unwrap();
        assert!(app.relaxing());
        assert!(app.relax_place(results::tests::mm([2.0, 2.0, 2.0])));
        assert!(app.relax_scale_radius(10.0));
        let note = app.relax_note().unwrap();
        assert!(note.starts_with("Preview:"), "{note}");
        let p = app.relax_preview().unwrap();
        assert!(p.relaxed.positions.contains_key(&n) && p.relaxed.after.min_quality > p.relaxed.before.min_quality);
        let (_, overlay) = app.overlay();
        assert!(!overlay.fills.is_empty() && !overlay.lines.is_empty(), "the sphere and the preview are drawn");
        // OK runs it as the form says.
        let text = app.dialog.as_ref().unwrap().text.clone();
        app.dialog = None;
        app.run("mesh.node.relax", serde_json::from_str(&text).unwrap()).unwrap();
        assert_ne!(app.session.model.node(n).unwrap().xyz, spike);
    }

    /// Move Nodes: the form previews the move (the region's quality before and now, the ghost and
    /// the coloured elements drawn), Alt + scroll sizes the radius, a drag's release runs the
    /// command in one undo step and keeps the form for the next drag, Esc cancels a drag.
    #[test]
    fn move_nodes_previews_and_runs_on_release() {
        let mut app = ModelApp::new(Session::default());
        let c = [[0., 0., 0.], [4., 0., 0.], [4., 4., 0.], [0., 4., 0.], [0., 0., 4.], [4., 0., 4.], [4., 4., 4.], [0., 4., 4.]];
        app.run("mesh.block", json!({"body": "A", "kind": "hex8", "corners": c, "divisions": [4, 4, 4]})).unwrap();
        let n = node_at(&app, [2.0, 2.0, 2.0]);
        assert!(!app.moving_nodes() && app.node_move_preview().is_none());
        app.start(node_move::COMMAND).unwrap();
        assert!(app.moving_nodes());
        if let Some(d) = app.dialog.as_mut() {
            d.text = json!({"nodes": [n], "by": [0.4, 0.2, 0.0], "on_geometry": true, "guard": "no_inversion"}).to_string();
        }
        assert!(app.node_move_scale_radius(1.0), "a radius to start from");
        assert!(app.node_move_scale_radius(5.0), "Alt + scroll grows it");
        let note = app.node_move_note().unwrap();
        assert!(note.starts_with("Preview:") && note.contains("worse"), "{note}");
        let p = app.node_move_preview().unwrap();
        let m = p.moved.as_ref().unwrap();
        assert!(m.positions.contains_key(&n) && m.moved > 1 && p.sphere.is_some());
        let (_, overlay) = app.overlay();
        assert!(
            !overlay.fills.is_empty() && !overlay.lines.is_empty() && !overlay.on_top.is_empty(),
            "sphere, ghost and moved edges, the grabbed node"
        );
        // A changed radius waits out the debounce (the sphere drawn meanwhile), then prepares.
        assert!(app.node_move_scale_radius(1.5));
        let waiting = app.node_move_preview().unwrap();
        assert!(app.node_move_pending() && waiting.moved.is_none() && waiting.sphere.is_some());
        app.now += node_move::DEBOUNCE * 2.0;
        assert!(app.node_move_preview().unwrap().moved.is_some() && !app.node_move_pending());
        // Esc during a drag: nothing moves, the form stays.
        let start = app.session.model.clone();
        app.node_drag = Some(node_move::Drag { start: results::tests::mm([2.0, 2.0, 2.0]), normal: Vec3::Z });
        app.node_move_cancel();
        assert!(app.node_drag.is_none() && app.moving_nodes() && app.session.model == start);
        assert!(app.dialog.as_ref().unwrap().text.contains("\"by\":[0.0,0.0,0.0]"));
        // A drag's release runs the move.
        if let Some(d) = app.dialog.as_mut() {
            let mut p: Value = serde_json::from_str(&d.text).unwrap();
            p["by"] = json!([0.4, 0.2, 0.0]);
            d.text = p.to_string();
        }
        app.node_drag = Some(node_move::Drag { start: results::tests::mm([2.0, 2.0, 2.0]), normal: Vec3::Z });
        app.node_move_release().unwrap();
        // Moved by the form's 0.4 and 0.2 mm (the model is in metres).
        let moved = app.session.model.node(n).unwrap().xyz;
        assert!(Vec3::from(moved).dist(results::tests::mm([2.4, 2.2, 2.0])) < 1e-15, "{moved:?}");
        assert!(app.moving_nodes() && app.node_drag.is_none(), "the form stays open for the next drag");
        app.run("edit.undo", json!({})).unwrap();
        assert_eq!(app.session.model, start);
    }

    /// Section View from picks (#1962): nodes picked one by one go in the form in their order, its
    /// plane is previewed, a pick that makes none keeps the last plane and says why, and OK cuts
    /// there; clearing the picks takes them out.
    #[test]
    fn section_view_goes_through_picked_nodes() {
        let mut app = ModelApp::new(Session::default());
        app.run("model.units", json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let corners = json!([[0, 0, 0], [12, 0, 0], [12, 8, 0], [0, 8, 0], [0, 0, 4], [12, 0, 4], [12, 8, 4], [0, 8, 4]]);
        app.run("mesh.block", json!({"body": "Block", "kind": "hex8", "corners": corners, "divisions": [3, 2, 1]})).unwrap();
        let node = |app: &ModelApp, p: [f64; 3]| {
            let at = |n: &fieldcraft_model::Node| (0..3).all(|k| (n.xyz[k] * 1e3 - p[k]).abs() < 1e-9);
            app.session.model.nodes().iter().find(|(_, n)| at(n)).map(|(l, _)| *l).unwrap()
        };
        let [a, b, c] = [[4.0, 0.0, 0.0], [4.0, 0.0, 4.0], [4.0, 4.0, 0.0]].map(|p| node(&app, p));
        let bare = app.scene().1.on_top.len();
        app.open_form("view.section", json!({}));
        assert_eq!((app.section_preview(), app.section_refusal()), (None, None));
        let pick = |app: &mut ModelApp, items: &[u32]| {
            app.select(items.iter().map(|n| selection::Item::Node(*n)), selection::Mode::Replace);
            app.use_selection_in_dialog().unwrap();
        };
        // Picked in the order c, b, a: the selection itself is kept by label.
        pick(&mut app, &[c]);
        assert!(app.section_refusal().unwrap().contains("1 of 3"));
        pick(&mut app, &[c, b]);
        pick(&mut app, &[c, b, a]);
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!(params["through"]["nodes"], json!([c, b, a]), "{params}");
        let plane = app.section_preview().unwrap();
        assert!((plane.origin.x - 0.004).abs() < 1e-12 && plane.normal.x.abs() > 0.999 && app.section_refusal().is_none(), "{plane:?}");
        assert_eq!(app.session.section, None, "a preview cuts nothing");
        assert!(app.scene().1.on_top.len() > bare, "the plane and its arrow are drawn");
        // One node of a line with two others: explained, and the last plane stays.
        let far = node(&app, [4.0, 8.0, 0.0]);
        pick(&mut app, &[c, a, far]);
        assert!(app.section_refusal().unwrap().contains("one line"));
        assert_eq!(app.section_preview(), Some(plane));
        pick(&mut app, &[c, b, a]);
        // More nodes than a section takes: the form keeps its picks and waits, until the selection is one it takes.
        app.follow_form_picks();
        assert_eq!(app.section_refusal(), None);
        // What is still picked keeps its place, so the same nodes may come in another order and face the other way.
        let (text, plane) = (app.dialog.as_ref().unwrap().text.clone(), app.section_preview().unwrap());
        let many: Vec<u32> = app.session.model.nodes().keys().copied().take(9).collect();
        app.select(many.into_iter().map(selection::Item::Node), selection::Mode::Replace);
        app.follow_form_picks();
        assert!(app.section_refusal().unwrap().contains("three points"));
        assert_eq!((app.section_preview(), &app.dialog.as_ref().unwrap().text), (Some(plane), &text));
        app.select([c, b, a].map(selection::Item::Node), selection::Mode::Replace);
        app.follow_form_picks();
        assert_eq!(app.section_refusal(), None);
        app.submit_dialog();
        assert!(app.dialog.is_none(), "{:?}", app.status);
        assert!((app.session.section.unwrap().origin.x - 0.004).abs() < 1e-12);
        assert_eq!(app.section_preview(), None);

        let params = json!({"flip": true, "through": {"nodes": [a, b, c], "offset": 1.0}});
        assert_eq!(selection::form_picks(selection::Target::Plane, &params).len(), 3);
        assert_eq!(selection::without_plane(&params), json!({"flip": true}));
        let by_datum = json!({"through": {"datum": "Mid", "offset": 1.0}});
        assert_eq!(selection::without_plane(&by_datum), by_datum);
        app.select([selection::Item::Element(1)], selection::Mode::Replace);
        assert_eq!(selection::with_plane(&params, &app.pick.selection), None);
    }

    /// Look At turns to where a face was clicked: another click on the same face, which changes nothing that is selected,
    /// takes the new point.
    #[test]
    fn look_at_follows_another_click_on_the_same_face() {
        let corners = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]];
        let mut app = ModelApp::new(Session::default());
        app.run("model.units", json!({"system": "mm-t-s-N-MPa"})).unwrap();
        app.run("mesh.block", json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [1, 1, 1]})).unwrap();
        app.viewport.rect = Some(egui::Rect::from_min_size(egui::pos2(100.0, 50.0), egui::vec2(800.0, 600.0)));
        app.set_view(StandardView::Right);
        app.fit_view();
        app.open_form("view.look_at", json!({}));
        app.follow_form_picks();
        app.pick.filter = selection::Filter::ElementFaces;
        // The right view looks along −X, on the face x = 10.
        let mut picked = Vec::new();
        for (y, z) in [(7.0, 3.0), (4.0, 6.0)] {
            let at = viewport::to_screen(&app, results::tests::mm([10.0, y, z])).unwrap();
            picked.push(app.select_at(at, selection::Mode::Replace).unwrap());
            app.follow_form_picks();
            let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
            let near: Vec<f64> = params["near"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
            assert!(near.iter().zip([10.0, y, z]).all(|(a, b)| (a - b).abs() < 1e-3), "{params}");
        }
        assert!(matches!(picked[0], selection::Item::Face(_)) && picked[0] == picked[1], "{picked:?}");
    }

    /// A click on a deformed plot is a click on the part as it is modelled: on the bar's own flat sides, not where the
    /// drawn deflection took them.
    #[test]
    fn a_click_on_a_deformed_plot_is_on_the_part() {
        let mut app = solved_app();
        app.run("results.deformed", json!({"step": "Load", "scale": "auto"})).unwrap();
        let rect = egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(800.0, 600.0));
        app.viewport.rect = Some(rect);
        app.set_view(StandardView::Iso);
        app.fit_view();
        let mut part = Aabb3::default();
        for n in app.session.model.nodes().values() {
            part.add(Vec3::from(n.xyz));
        }
        let (low, high, size) = (part.min, part.max, part.diagonal());
        let (mut hits, mut furthest) = (0, 0.0f64);
        for i in 1..40 {
            for j in 1..30 {
                let at = egui::pos2(20.0 * i as f32, 20.0 * j as f32);
                let (Some(drawn), Some(p)) = (app.surface_point(at), app.part_point(at)) else { continue };
                let sides = [(p.x, low.x, high.x), (p.y, low.y, high.y), (p.z, low.z, high.z)];
                assert!(sides.iter().all(|(x, a, b)| *x > a - 1e-6 * size && *x < b + 1e-6 * size), "{p:?} is outside the part");
                assert!(sides.iter().any(|(x, a, b)| (x - a).abs().min((x - b).abs()) < 1e-6 * size), "{p:?} is not on a side");
                hits += 1;
                furthest = furthest.max(drawn.dist(p));
            }
        }
        assert!(hits > 20, "{hits} points on the plot");
        assert!(furthest > 1e-3 * size, "the plot is drawn deformed: {furthest}");
    }

    /// Relax Nodes by face (#471): Use selection puts the picked design faces in the form in
    /// place of a sphere, clicks then pick faces, and OK relaxes them.
    #[test]
    fn relax_nodes_takes_picked_faces() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-relax-faces-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.run("mesh.tet.generate", json!({"size": 4.0})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].clone();
        let face = body.faces()[0].name.clone();
        app.start("mesh.node.relax").unwrap();
        assert!(app.relax_place(Vec3 { x: 1.0, y: 1.0, z: 1.0 }) && !app.relax_by_faces());
        let picked = fieldcraft_model::geometry::GeometryRef::face(body.name.clone(), face.clone()).unwrap();
        app.select([selection::Item::Geometry(picked)], selection::Mode::Replace);
        app.use_selection_in_dialog().unwrap();
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!(params["faces"], json!([{"body": body.name, "face": face}]), "{params}");
        assert!(params.get("center").is_none() && params.get("radius").is_none(), "{params}");
        assert!(app.relax_by_faces() && app.relax_preview().is_some());
        app.dialog = None;
        app.run("mesh.node.relax", params).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The Hex form's detection is a quiet query: no History step, no journal entry, no feed entry.
    #[test]
    fn the_hex_form_detects_without_a_trace() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-hex-detect-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.start("mesh.hex.generate").unwrap();
        let before = (app.session.revision(), app.session.journal.len(), app.session.undo_depth(), app.feed.newest().count());
        let found = app.hex_detect().unwrap();
        assert!(found.as_ref().as_ref().is_ok_and(|r| r["bodies"][0]["automatic"] == "extrude"), "{found:?}");
        let after = (app.session.revision(), app.session.journal.len(), app.session.undo_depth(), app.feed.newest().count());
        assert_eq!(after, before);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A design saved by SolidCraft, from the geometry crate's test designs.
    fn test_design(name: &str) -> String {
        format!("{}/../geometry/tests/designs/solidcraft-0.57.0/{name}.solidcraft", env!("CARGO_MANIFEST_DIR"))
    }

    /// The Midsurface form opens on the hollow box's walls, quietly: its only solid, a given
    /// name, six clear 2 mm walls lit on the model and nothing uncovered; Run makes six surfaces,
    /// the feed says so and offers the quad surface mesh.
    #[test]
    fn the_midsurface_form_opens_on_the_walls_it_found() {
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": test_design("hollow-box")})).unwrap();
        app.start("geometry.midsurface").unwrap();
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert_eq!((params["name"].as_str(), params["body"].as_str()), (Some("Mid"), Some("Case")), "{params}");
        let before = (app.session.revision(), app.session.journal.len(), app.session.undo_depth(), app.feed.newest().count());
        let proposed = app.midsurface_proposal().unwrap();
        let after = (app.session.revision(), app.session.journal.len(), app.session.undo_depth(), app.feed.newest().count());
        assert_eq!(after, before, "the proposal leaves no trace");
        let words = app.face_words();
        let card = midsurface_form::card(Some(&*proposed), params.as_object().unwrap(), app.session.units(), &words);
        assert!(card.walls.len() == 6 && card.walls.iter().all(|w| w.chosen && w.clear), "{card:?}");
        assert!(card.headline.starts_with("6 walls, all 2 mm · "), "{}", card.headline);
        assert!(card.places.ends_with(": every one clear") && card.uncovered.is_empty(), "{card:?}");
        assert_eq!(card.run_label.as_deref(), Some("Make 6 surfaces"));
        let (_, overlay) = app.overlay();
        assert!(!overlay.tris.is_empty(), "the walls are lit");
        app.run_dialog().unwrap();
        let line = app.feed.newest().next().map(|e| e.line.clone()).unwrap_or_default();
        assert!(line.starts_with("Case › Mid: 6 surfaces, ") && line.ends_with(", 2 mm"), "{line}");
        assert_eq!(app.feed.newest().next().map(|e| e.follow), Some(study::Follow::Tool("mesh.shell.quad")));
        assert_eq!(app.default_name("geometry.midsurface").as_deref(), Some("Mid-2"));
    }

    /// A hovered design face reads as the forms name it; a pick into an open form makes no toast.
    #[test]
    fn faces_read_in_words_and_form_picks_make_no_toast() {
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": test_design("hollow-box")})).unwrap();
        let face = app.session.design.as_ref().unwrap().body("Case").unwrap().faces()[0].name.clone();
        let item = selection::Item::Geometry(fieldcraft_model::GeometryRef::face("Case", face.as_str()).unwrap());
        app.display();
        let words = app.item_words(&item);
        assert!(words.starts_with("Face 1") && words.ends_with(" of Case") && !words.contains(&face), "{words}");
        let case = app.pick.names.iter().find(|n| n.name == "Case").cloned().unwrap();
        let edge =
            selection::Item::Geometry(fieldcraft_model::GeometryRef::new("Case", fieldcraft_model::Entity::Edge(case.edges[0].clone())).unwrap());
        let words = app.item_words(&edge);
        assert!(words.starts_with("Edge between Face ") && words.ends_with(" mm of Case") && !words.contains('|'), "{words}");
        let vertex = fieldcraft_model::Entity::Vertex(case.vertices[0].0.clone());
        let words = app.item_words(&selection::Item::Geometry(fieldcraft_model::GeometryRef::new("Case", vertex).unwrap()));
        assert!(words.starts_with("Corner of Face ") && words.ends_with(" of Case") && !words.contains('|'), "{words}");
        app.start("geometry.faces.merge").unwrap();
        app.status = None;
        app.select([item.clone()], selection::Mode::Replace);
        assert!(app.status.as_ref().is_none_or(|s| !s.text.starts_with("Selected")), "{:?}", app.status.as_ref().map(|s| &s.text));
        app.close_dialog();
        app.select([item], selection::Mode::Replace);
        assert!(app.status.as_ref().is_some_and(|s| s.text.starts_with("Selected")));
    }

    /// Quad Surface Mesh on a body with a volume mesh asks first, and Cancel keeps both the form
    /// and the mesh; the command from a script replaces it without asking.
    #[test]
    fn a_surface_mesh_over_a_volume_mesh_asks_first() {
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": test_design("hollow-box")})).unwrap();
        let corners = json!([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [0, 0, 2], [2, 0, 2], [2, 2, 2], [0, 2, 2]]);
        app.run("mesh.block", json!({"body": "Case", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})).unwrap();
        app.start("mesh.shell.quad").unwrap();
        app.submit_dialog();
        let Some(crate::files::Prompt::ReplaceMesh(r, _)) = app.prompt.clone() else { panic!("no question: {:?}", app.prompt) };
        assert_eq!(r.question, "Case has a hex mesh (8 hex8). Replace it with a surface mesh?");
        app.answer_replace_mesh(false);
        assert!(app.prompt.is_none() && app.dialog.is_some(), "Cancel leaves the form open");
        assert_eq!(app.session.model.element_counts(), vec![(fieldcraft_model::ElementKind::Hex8, 8)]);
        app.close_dialog();
        app.run("mesh.shell", json!({"body": "Case", "kind": "quad4"})).unwrap();
        assert!(app.prompt.is_none() && app.session.model.elements().values().all(|e| e.kind == fieldcraft_model::ElementKind::Quad4));
    }

    /// A model made by opening a design as a new model is named after the design until it is saved.
    #[test]
    fn a_model_opened_from_a_design_is_named_after_it() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-design-name-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("p9-bracket.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy(), "model": "new"})).unwrap();
        assert_eq!(app.model_name(), "p9-bracket");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Partition from its form asks before it drops the mesh of a body it cuts, as a mesher asks;
    /// Cancel keeps the form and the mesh; the command from a script cuts without asking.
    #[test]
    fn a_control_click_on_a_mac_is_the_secondary_click() {
        let at = egui::pos2(10.0, 10.0);
        let ctrl = egui::Modifiers { ctrl: true, ..Default::default() };
        let cmd = egui::Modifiers { mac_cmd: true, command: true, ..Default::default() };
        let click =
            |modifiers| [true, false].map(|pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers });
        let buttons = |raw: &egui::RawInput| -> Vec<egui::PointerButton> {
            raw.events.iter().filter_map(|e| if let egui::Event::PointerButton { button, .. } = e { Some(*button) } else { None }).collect()
        };
        let mut app = ModelApp::new(Session::default());
        // Control: press and release are the secondary button, on a Mac only.
        let mut raw = egui::RawInput { events: click(ctrl).to_vec(), ..Default::default() };
        app.control_click_is_secondary(&mut raw, true);
        assert_eq!(buttons(&raw), [egui::PointerButton::Secondary; 2]);
        let mut raw = egui::RawInput { events: click(ctrl).to_vec(), ..Default::default() };
        app.control_click_is_secondary(&mut raw, false);
        assert_eq!(buttons(&raw), [egui::PointerButton::Primary; 2]);
        // Command (adding to a selection) and a plain click stay primary.
        for m in [cmd, egui::Modifiers::default()] {
            let mut raw = egui::RawInput { events: click(m).to_vec(), ..Default::default() };
            app.control_click_is_secondary(&mut raw, true);
            assert_eq!(buttons(&raw), [egui::PointerButton::Primary; 2], "{m:?}");
        }
        // A release in a later frame, after Control came up, still ends the secondary press.
        let mut raw = egui::RawInput { events: vec![click(ctrl)[0].clone()], ..Default::default() };
        app.control_click_is_secondary(&mut raw, true);
        let mut raw = egui::RawInput { events: vec![click(egui::Modifiers::default())[1].clone()], ..Default::default() };
        app.control_click_is_secondary(&mut raw, true);
        assert_eq!(buttons(&raw), [egui::PointerButton::Secondary]);
    }

    #[test]
    fn a_partition_over_a_mesh_asks_first() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-partition-asks-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].name.clone();
        let corners = json!([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [0, 0, 2], [2, 0, 2], [2, 2, 2], [0, 2, 2]]);
        app.run("mesh.block", json!({"body": body, "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})).unwrap();
        app.run("geometry.datum", json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 15}})).unwrap();
        app.open_form("geometry.partition", json!({"name": "Half", "datum": "Mid"}));
        app.submit_dialog();
        let Some(crate::files::Prompt::ReplaceMesh(r, _)) = app.prompt.clone() else { panic!("no question: {:?}", app.prompt) };
        assert_eq!(r.question, format!("{body} (8 hex8) has a mesh; partitioning cuts it into cells to mesh again. Replace it?"));
        app.answer_replace_mesh(false);
        assert!(app.prompt.is_none() && app.dialog.is_some(), "Cancel leaves the form open");
        assert_eq!(app.session.model.elements().len(), 8);
        app.submit_dialog();
        app.answer_replace_mesh(true);
        // Partition runs as a job (`files::BACKGROUND`).
        app.wait_loaded();
        assert!(app.session.model.partitions().iter().any(|p| p.name == "Half"));
        assert!(app.session.model.elements().is_empty(), "the cut body's mesh went");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A face the engine names in backticks reads in the window's words in the status line.
    #[test]
    fn engine_text_names_faces_in_words() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-in-words-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let _ = app.display();
        let bodies = app.run("geometry.bodies", json!({})).unwrap();
        let (body, face) = (bodies[0]["name"].as_str().unwrap().to_string(), bodies[0]["faces"][0]["name"].as_str().unwrap().to_string());
        let word = app.face_words().get(&(body, face.clone())).cloned().unwrap();
        assert_eq!(app.in_words(&format!("face `{face}` is refused")), format!("face {word} is refused"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A datum made by an offset reads and edits as that offset, under a later name too; one
    /// redefined by its point and normal reads as that.
    #[test]
    fn a_datum_reads_as_it_was_made() {
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.datum", json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 15}})).unwrap();
        app.run("model.rename", json!({"kind": "datum", "from": "Mid", "to": "Centre"})).unwrap();
        let (command, params) = app.def_edit(browser::Def::Datum, "Centre").unwrap();
        assert_eq!(
            (command.as_str(), params["by"]["type"].as_str(), params["name"].as_str()),
            ("geometry.datum.edit", Some("offset"), Some("Centre"))
        );
        app.run("geometry.datum.edit", json!({"name": "Centre", "by": {"type": "point_normal", "point": [1, 0, 0], "normal": [0, 0, 1]}})).unwrap();
        assert_eq!(app.datum_made("Centre").unwrap().1["by"]["type"], "point_normal");
    }

    /// Each form that makes a named thing starts with the next free name of its kind.
    #[test]
    fn named_things_start_with_a_name_of_their_kind() {
        let mut app = ModelApp::new(Session::default());
        for (id, name) in [
            ("geometry.datum", "Plane-1"),
            ("geometry.datum.axis", "Axis-1"),
            ("geometry.datum.point", "Point-1"),
            ("geometry.faces.merge", "Merge-1"),
            ("geometry.face.absorb", "Absorb-1"),
            ("geometry.face.split", "Split-1"),
            ("model.reference_point.create", "RP-1"),
            ("geometry.midsurface", "Mid"),
        ] {
            assert_eq!(app.default_name(id).as_deref(), Some(name), "{id}");
        }
        app.run("model.reference_point.create", json!({"name": "RP-1", "xyz": [0, 0, 0]})).unwrap();
        assert_eq!(app.default_name("model.reference_point.create").as_deref(), Some("RP-2"));
    }

    /// Sweep Hex opens the Hex form on Sweep, as Revolve Hex opens it on Revolve.
    #[test]
    fn sweep_hex_opens_the_hex_form_on_sweep() {
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": test_design("hollow-box")})).unwrap();
        for (entry, method) in [("mesh.hex.sweep", "sweep"), ("mesh.hex.revolve", "revolve")] {
            app.start(entry).unwrap();
            let d = app.dialog.as_ref().unwrap();
            let params: Value = serde_json::from_str(&d.text).unwrap();
            assert_eq!((d.command, params["method"].as_str()), ("mesh.hex.generate", Some(method)), "{entry}");
            app.close_dialog();
        }
    }

    /// The open tray with a post: five walls, and the post's faces, which no wall stands for, in
    /// the Not covered box with what to do.
    #[test]
    fn the_midsurface_form_says_what_it_cannot_cover() {
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": test_design("open-tray-post")})).unwrap();
        app.start("geometry.midsurface").unwrap();
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        let proposed = app.midsurface_proposal().unwrap();
        let words = app.face_words();
        let card = midsurface_form::card(Some(&*proposed), params.as_object().unwrap(), app.session.units(), &words);
        assert_eq!(card.walls.iter().filter(|w| w.chosen).count(), 5, "{card:?}");
        assert!(!card.uncovered.is_empty(), "the post's side faces nothing: {card:?}");
        assert!(card.advice.is_some() && card.uncovered.iter().all(|u| !u.why.contains('_')), "{card:?}");
        assert_eq!(card.run_label.as_deref(), Some("Make 5 surfaces"));
    }

    /// A sweep's label sits halfway along its path by length, not between its ends.
    #[test]
    fn a_path_label_sits_halfway_along_it() {
        let path = [Vec3::from([0.0, 0.0, 0.0]), Vec3::from([0.0, 0.0, 1.0]), Vec3::from([3.0, 0.0, 1.0])];
        assert_eq!(polyline_middle(&path), Some(Vec3::from([1.0, 0.0, 1.0])));
        assert_eq!(polyline_middle(&[]), None);
    }

    /// The Hex form's Extrude draws its grid: the source grid and layer lines over the model, its
    /// label and arrowhead in screen space (no scene label), and Run makes the hexes drawn, as
    /// mesh.hex.extrude once a target surface is picked.
    #[test]
    fn the_hex_form_extrude_draws_its_grid_and_makes_it() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-hex-grid-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.start("mesh.hex.generate").unwrap();
        let set_form = |app: &mut ModelApp, p: Value| {
            if let Some(d) = app.dialog.as_mut() {
                d.text = p.to_string();
            }
        };
        set_form(&mut app, json!({"method": "extrude"}));
        let found = app.hex_detect().unwrap();
        let extrusion = found.as_ref().as_ref().unwrap()["bodies"][0]["methods"]["extrude"].clone();
        let grid = &extrusion["grid"];
        assert!(grid["drawn"] == true && grid["hexes"].as_u64().is_some_and(|n| n > 0), "{grid}");
        let (_, overlay) = app.overlay();
        assert!(overlay.labels.is_empty(), "the label is drawn in screen space");
        assert!(overlay.on_top.len() as u64 > grid["quads"].as_u64().unwrap(), "the grid and its layer lines");
        assert!(app.hex_marks.len() == 1 && app.hex_marks[0].label.starts_with("Extrude · "), "{:?}", app.hex_marks);
        let (command, params) = app.form_command().unwrap();
        assert_eq!(command, "mesh.hex.generate");
        app.run(command, params).unwrap();
        assert_eq!(app.session.model.elements().len() as u64, grid["hexes"].as_u64().unwrap());
        // A target surface picked: Run is mesh.hex.extrude, and makes what the grid counts.
        let top = extrusion["target"][0].clone();
        set_form(&mut app, json!({"method": "extrude", "body": "Body1", "to_surface": [{"body": "Body1", "face": top}]}));
        let found = app.hex_detect().unwrap();
        let grid = found.as_ref().as_ref().unwrap()["bodies"][0]["methods"]["extrude"]["grid"].clone();
        let (command, params) = app.form_command().unwrap();
        assert_eq!(command, "mesh.hex.extrude", "{grid}");
        let r = app.run(command, params).unwrap();
        assert_eq!(r["elements"], grid["hexes"], "{r}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The Hex form's OK with the extrusion's target on its own source face does not run while
    /// Run is greyed: the form says why, and nothing is meshed.
    #[test]
    fn a_greyed_run_never_submits() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-greyed-run-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.start("mesh.hex.generate").unwrap();
        app.dialog.as_mut().unwrap().text = json!({"method": "extrude"}).to_string();
        let found = app.hex_detect().unwrap();
        let source = found.as_ref().as_ref().unwrap()["bodies"][0]["methods"]["extrude"]["source"][0].clone();
        let onto_source = json!({"method": "extrude", "body": "Body1", "source": source, "to_surface": [{"body": "Body1", "face": source}]});
        app.dialog.as_mut().unwrap().text = onto_source.to_string();
        let why = app.run_waits();
        assert!(why.is_some());
        app.submit_dialog();
        app.wait_loaded();
        assert!(app.session.model.elements().is_empty());
        assert_eq!(app.dialog.as_ref().and_then(|d| d.error.clone()), why);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A mesher's Size box says the global size it will mesh at; Change in Seed opens Global Size
    /// over the mesher's form, which comes back when Global Size closes or sets.
    #[test]
    fn a_mesher_form_opens_global_size_over_itself() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-global-size-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let line = crate::mesher_form::size_line(&app);
        assert!(line.global.is_none());
        app.start("mesh.hex.generate").unwrap();
        let line = crate::mesher_form::size_line(&app);
        assert!(line.automatic.0.starts_with("Automatic: ") && line.automatic.1 == Some("from the part's size"), "{:?}", line.automatic);
        app.close_dialog();
        app.start("mesh.tet.generate").unwrap();
        let params = app.global_size_params();
        assert_eq!(params, json!({}));
        app.open_form_over("mesh.size.global", params);
        assert!(app.dialog.as_ref().is_some_and(|d| d.command == "mesh.size.global" && d.back.is_some()));
        app.close_dialog();
        assert!(app.dialog.as_ref().is_some_and(|d| d.command == "mesh.tet.generate"), "Cancel goes back to the mesher");
        app.open_form_over("mesh.size.global", json!({"size": 5}));
        app.submit_dialog();
        assert!(app.dialog.as_ref().is_some_and(|d| d.command == "mesh.tet.generate"), "Set goes back to the mesher");
        let line = crate::mesher_form::size_line(&app);
        assert!(line.global.as_deref().is_some_and(|g| g.starts_with("Global 5")), "{:?}", line.global);
        assert_eq!(app.global_size_params(), json!({"size": 5.0}));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A seed tool opened from the Hex form goes over it; the Hex form comes back with its method,
    /// picks and active box when the tool closes or runs, and its detection then sees the seed.
    #[test]
    fn a_seed_tool_opens_over_the_hex_form_and_keeps_its_setup() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-seed-over-hex-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let bodies = app.run("geometry.bodies", json!({})).unwrap();
        let (body, face) = (bodies[0]["name"].clone(), bodies[0]["faces"][0]["name"].clone());
        let edge = json!({"body": body, "edge": bodies[0]["edges"][0]["name"]});
        app.start("mesh.hex.generate").unwrap();
        let setup = json!({"method": "extrude", "body": body, "source": face}).to_string();
        if let Some(d) = app.dialog.as_mut() {
            d.text = setup.clone();
        }
        app.set_hex_slot(selection::Slot::Surface, None);
        let opening = app.dialog.as_ref().unwrap().opening;
        app.start("mesh.seed.edge").unwrap();
        assert!(app.dialog.as_ref().is_some_and(|d| d.command == "mesh.seed.edge" && d.back.is_some()));
        app.close_dialog();
        let d = app.dialog.as_ref().unwrap();
        assert_eq!((d.command, d.text.as_str(), d.opening), ("mesh.hex.generate", setup.as_str(), opening), "Cancel brings the Hex form back as set");
        assert_eq!(app.hex_slot(), Some(selection::Slot::Surface));
        assert!(app.pick.selection.items().iter().any(|i| matches!(i, selection::Item::Geometry(g) if g.entity.name() == face.as_str())));
        let before = app.session.revision();
        app.start("mesh.seed.edge").unwrap();
        if let Some(d) = app.dialog.as_mut() {
            d.text = json!({"edges": [edge], "count": 6}).to_string();
        }
        app.submit_dialog();
        let d = app.dialog.as_ref().unwrap();
        assert_eq!((d.command, d.text.as_str()), ("mesh.hex.generate", setup.as_str()), "a run brings it back too");
        assert_eq!(app.hex_slot(), Some(selection::Slot::Surface));
        assert!(app.session.revision() > before && app.session.model.seeds().len() == 1);
        assert!(app.hex_detect().is_some(), "the detection runs again on the seeded model");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Local Size takes the faces picked while it is open, with no button, and lets them go when the
    /// picks are cleared; Run waits with a plain hint meanwhile, and Bodies takes picked bodies.
    #[test]
    fn local_size_takes_the_picks_as_they_are_made() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-size-picks-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].clone();
        let face = body.faces()[0].name.clone();
        let ctx = egui::Context::default();
        let params = |app: &ModelApp| serde_json::from_str::<Value>(&app.dialog.as_ref().unwrap().text).unwrap();
        let waits = |app: &ModelApp| {
            let p = params(app);
            crate::pick_form::waits("mesh.size.set", selection::target("mesh.size.set", &p), p.as_object().unwrap(), false)
        };
        app.start("mesh.size.set").unwrap();
        app.logic(&ctx);
        assert_eq!(app.pick.filter, selection::Filter::Faces, "the region starts on faces");
        assert_eq!(waits(&app), Some("Click the faces to refine in the view."));
        let picked = fieldcraft_model::geometry::GeometryRef::face(body.name.clone(), face.clone()).unwrap();
        app.select([selection::Item::Geometry(picked)], selection::Mode::Replace);
        app.logic(&ctx);
        assert_eq!(params(&app)["faces"], json!([{"body": body.name, "face": face}]));
        assert_eq!(waits(&app), None);
        app.clear_selection();
        app.logic(&ctx);
        assert!(params(&app).get("faces").is_none(), "{}", params(&app));
        // Bodies: the filter follows, and a picked body goes into `bodies`.
        if let Some(d) = app.dialog.as_mut() {
            d.text = json!({"name": "Size1", "size": 2.0, "bodies": []}).to_string();
        }
        app.logic(&ctx);
        assert_eq!(app.pick.filter, selection::Filter::Bodies);
        assert_eq!(waits(&app), Some("Click the bodies to refine in the view."));
        let whole = fieldcraft_model::GeometryRef::body(body.name.clone()).unwrap();
        app.select([selection::Item::Geometry(whole)], selection::Mode::Replace);
        app.logic(&ctx);
        assert_eq!(params(&app)["bodies"], json!([body.name]));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Clearing the picks takes out what they put in a form: the set target they named, one that
    /// already existed too, and an extrusion's faces; a source picked before the target stays.
    #[test]
    fn clearing_the_picks_takes_out_what_they_put_in() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-clear-picks-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.run("mesh.tet.generate", json!({"size": 4.0})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].clone();
        let face = |i: usize| fieldcraft_model::geometry::GeometryRef::face(body.name.clone(), body.faces()[i].name.clone()).unwrap();
        let ctx = egui::Context::default();
        let params = |app: &ModelApp| serde_json::from_str::<Value>(&app.dialog.as_ref().unwrap().text).unwrap();
        let pick = |app: &mut ModelApp, g: fieldcraft_model::geometry::GeometryRef| {
            app.select([selection::Item::Geometry(g)], selection::Mode::Replace);
            app.logic(&ctx);
        };
        app.run("model.set.create", json!({"name": "Top", "geometry": [face(0)]})).unwrap();
        app.select([selection::Item::Geometry(face(0))], selection::Mode::Replace);
        app.start("model.boundary_condition.create").unwrap();
        // A frame with the form open, as before any click on Clear.
        app.logic(&ctx);
        assert_eq!(params(&app)["target"], json!({"set": "Top"}), "the picks name the set they are");
        app.clear_selection();
        app.logic(&ctx);
        assert!(params(&app).get("target").is_none(), "{}", params(&app));
        app.close_dialog();
        app.start("mesh.hex.extrude").unwrap();
        app.logic(&ctx);
        let faces = |g: fieldcraft_model::geometry::GeometryRef| json!([g]);
        pick(&mut app, face(0));
        assert_eq!(params(&app)["source"], faces(face(0)));
        app.clear_selection();
        app.logic(&ctx);
        assert!(params(&app).get("source").is_none(), "{}", params(&app));
        pick(&mut app, face(0));
        pick(&mut app, face(1));
        assert_eq!((params(&app)["source"].clone(), params(&app)["to_surface"].clone()), (faces(face(0)), faces(face(1))));
        app.clear_selection();
        app.logic(&ctx);
        assert_eq!((params(&app)["source"].clone(), params(&app).get("to_surface").cloned()), (faces(face(0)), None));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Pick a face or a curve, click Boundary Condition on the ribbon: the form already targets
    /// a set of the pick, which OK makes as an ordinary set (#1459). Cancel leaves no set.
    #[test]
    fn a_ribbon_form_targets_the_picked_face_or_curve() {
        let mut app = ModelApp::new(Session::default());
        let dir = std::env::temp_dir().join(format!("fieldcraft-ribbon-pick-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.run("mesh.tet.generate", json!({"size": 4.0})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].clone();
        let face = fieldcraft_model::geometry::GeometryRef::face(body.name.clone(), body.faces()[0].name.clone()).unwrap();
        let edge = fieldcraft_model::geometry::GeometryRef::new(
            body.name.clone(),
            fieldcraft_model::geometry::Entity::Edge(body.edges().unwrap()[0].name.clone()),
        )
        .unwrap();
        // No set yet: the ribbon entry needs one, or a pick to make one of.
        assert!(app.session.model.sets().is_empty());
        assert!(app.unavailable("model.boundary_condition.create").is_some());
        for (n, picked) in [face, edge].into_iter().enumerate() {
            let sets = app.session.model.sets().len();
            app.select([selection::Item::Geometry(picked.clone())], selection::Mode::Replace);
            assert!(app.unavailable("model.boundary_condition.create").is_none());
            // Cancel: the set named in the form is never made.
            app.start("model.boundary_condition.create").unwrap();
            assert!(app.dialog.as_ref().unwrap().pending_set.is_some());
            app.close_dialog();
            assert_eq!(app.session.model.sets().len(), sets);
            // OK: the condition holds a new, ordinary set of exactly the pick.
            app.start("model.boundary_condition.create").unwrap();
            let d = app.dialog.as_mut().unwrap();
            let mut params: Value = serde_json::from_str(&d.text).unwrap();
            let target = params["target"]["set"].as_str().unwrap_or_else(|| panic!("no target set: {params}")).to_string();
            params["name"] = json!(format!("Hold{n}"));
            params["type"] = json!("fixed");
            d.text = params.to_string();
            app.run_dialog().unwrap();
            assert_eq!(app.session.model.sets().len(), sets + 1);
            let set = app.session.model.set(&target).unwrap();
            assert_eq!(set.geometry, vec![picked], "{target}");
        }
        // An edit keeps the region it has, whatever is picked.
        for edit in ["model.boundary_condition.edit", "model.load.edit", "model.section.edit"] {
            assert!(!app.selection_targets(edit), "{edit}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Mesh Quality reads as a sentence in the status bar, not as its JSON report.
    #[test]
    fn mesh_quality_reports_in_a_line() {
        let mut app = ModelApp::new(Session::default());
        // Nothing to measure: the command needs a mesh and says so.
        assert!(app.run("mesh.quality", json!({})).is_err());
        app.run_script(&fieldcraft_engine::sample::script()).unwrap();
        app.run("mesh.quality", json!({})).unwrap();
        let status = app.status.clone().unwrap();
        assert!(status.text.starts_with("226 elements, all valid; scaled Jacobian min "), "{}", status.text);
        assert!(!status.error && !status.text.contains('{'));
    }

    /// Mark Bad Elements draws the marked elements' faces in the error colour, and only while
    /// they are marked.
    #[test]
    fn marked_elements_draw_in_the_error_colour() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::script()).unwrap();
        let error = theme::rgb(theme::Tokens::get(app.ui.dark).error);
        let red = |app: &mut ModelApp| app.scene().1.tris.iter().filter(|t| t.color == error).count();
        assert_eq!(red(&mut app), 0);
        let some = app.session.model.elements().keys().take(3).copied().collect::<Vec<_>>();
        app.run("mesh.quality.mark", json!({"elements": some, "limits": {"scaled_jacobian": 1.5}})).unwrap();
        let marked = red(&mut app);
        assert!(marked > 0 && marked < app.scene().1.tris.len(), "{marked}");
        app.run("mesh.quality.mark", json!({})).unwrap();
        assert_eq!(red(&mut app), 0);
    }

    /// Check Geometry's findings draw in the error colour (faces, and a dot at each over
    /// everything) until a check with `mark: false`.
    #[test]
    fn geometry_check_findings_draw_in_the_error_colour() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-check-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        let bytes = fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap();
        std::fs::write(&design, bytes).unwrap();
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let error = theme::rgb(theme::Tokens::get(app.ui.dark).error);
        let red = |app: &mut ModelApp| {
            let s = app.scene().1;
            (s.tris.iter().filter(|t| t.color == error).count(), s.on_top.iter().filter(|l| l.color == error && l.a == l.b).count())
        };
        assert_eq!(red(&mut app), (0, 0));
        // Against a 1 m element every face of the plate is small.
        let r = app.run("geometry.check", json!({"size": 1000})).unwrap();
        let (faces, dots) = red(&mut app);
        assert!(faces > 0, "{r}");
        assert_eq!(dots, r["findings"].as_array().unwrap().len());
        app.run("geometry.check", json!({"size": 1000, "mark": false})).unwrap();
        assert_eq!(red(&mut app), (0, 0));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn starting_a_command_opens_its_form_and_running_it_closes_the_form() {
        let mut app = ModelApp::new(Session::default());
        app.start("model.info").unwrap();
        assert!(app.dialog.is_none());
        app.start("mesh.node.add").unwrap();
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("mesh.node.add"));
        app.dialog.as_mut().unwrap().text = "not json".into();
        assert!(app.run_dialog().is_err());
        assert!(app.dialog.as_ref().is_some_and(|d| d.error.is_some()));
        app.dialog.as_mut().unwrap().text = r#"{"label": 7, "xyz": [1, 2, 3]}"#.into();
        app.run_dialog().unwrap();
        assert!(app.dialog.is_none());
        assert!(app.session.model.node(7).is_some());
        assert!(app.start("no.such").is_err());
    }

    /// Opening a form drops the "not yet" card of an earlier attempt: it concerns another
    /// command, and would sit under every later form (A3-4).
    #[test]
    fn a_new_form_drops_an_earlier_refusal() {
        let mut app = ModelApp::new(Session::default());
        assert!(app.start("model.section.create").is_err(), "a section needs a material first");
        assert!(app.refused.is_some());
        app.start("model.material.create").unwrap();
        assert!(app.dialog.is_some() && app.refused.is_none(), "the earlier refusal is gone");
    }

    /// Shell thicknesses are findable on a shell-only model (#1355): the next step and the greyed
    /// Section name the material, the search finds Section by "thickness", and the Section form
    /// starts on Shell for faces that shells fill, from a set or from picked faces, until Kind
    /// is chosen.
    #[test]
    fn a_shell_model_finds_its_thickness() {
        use fieldcraft_engine::progress::{Stage, Status};
        let params = |app: &ModelApp| serde_json::from_str::<Value>(&app.dialog.as_ref().unwrap().text).unwrap();
        let mut app = ModelApp::new(Session::default());
        // A tank wall: a patch made in the XY plane and stood up off it.
        let square = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0]];
        app.run("mesh.block", json!({"body": "Tank", "kind": "tri3", "corners": square, "divisions": [2, 2], "face": "wall"})).unwrap();
        let nodes: Vec<(u32, [f64; 3])> = app.session.model.nodes().iter().map(|(&l, n)| (l, n.xyz)).collect();
        for (label, [x, y, _]) in nodes {
            app.session.model.set_node(label, [x, 0.0, y]).unwrap();
        }
        // No material yet: it is the next step, and the greyed Section says it waits for one.
        let next = app.session.progress().into_iter().find(|s| s.status == Status::Next).unwrap();
        assert_eq!(next.stage, Stage::Material);
        let u = app.unavailable("model.section.create").unwrap();
        assert!(refusal_text(&u).contains("a material"), "{}", refusal_text(&u));
        for query in ["thickness", "shell thickness"] {
            let hits: Vec<&str> = palette::matches(query).into_iter().map(|h| h.id).take(3).collect();
            assert!(hits.contains(&"model.section.create"), "{query}: {hits:?}");
        }

        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        // A set of the faces: its form starts on Shell, the set picked (a face set fits a section
        // when shells fill it).
        app.run("model.set.create", json!({"name": "walls", "geometry": [{"body": "Tank", "face": "wall"}]})).unwrap();
        app.start("model.section.create").unwrap();
        let opened = params(&app);
        assert_eq!(opened["set"], "walls");
        assert_eq!(opened["kind"]["type"], "shell", "{opened}");
        assert_eq!(opened["kind"]["points"], 5, "the shell's own defaults are filled in: {opened}");
        app.close_dialog();

        // Picked faces: the form takes them as its region, made on OK, and starts on Shell.
        app.select(
            [selection::Item::Geometry(fieldcraft_model::GeometryRef::new("Tank", fieldcraft_model::Entity::Face("wall".into())).unwrap())],
            selection::Mode::Replace,
        );
        app.start("model.section.create").unwrap();
        let picked = params(&app);
        assert_eq!(picked["kind"]["type"], "shell", "{picked}");
        assert!(app.dialog.as_ref().unwrap().pending_set.is_some() || picked["set"] == "walls", "{picked}");
        app.close_dialog();
        app.select(Vec::new(), selection::Mode::Replace);

        // Kind chosen in the form stays when the region changes.
        let cube = [[20, 0, 0], [21, 0, 0], [21, 1, 0], [20, 1, 0], [20, 0, 1], [21, 0, 1], [21, 1, 1], [20, 1, 1]];
        app.run("mesh.block", json!({"body": "Block", "kind": "hex8", "corners": cube, "divisions": [1, 1, 1], "faces": {"1": "bottom"}})).unwrap();
        app.run("model.set.create", json!({"name": "block", "geometry": [{"body": "Block"}]})).unwrap();
        app.open_form("model.section.create", json!({"set": "block"}));
        assert_eq!(params(&app)["kind"]["type"], "solid");
        let mut p = params(&app);
        p["set"] = json!("walls");
        app.dialog.as_mut().unwrap().text = p.to_string();
        app.follow_section_kind();
        assert_eq!(params(&app)["kind"]["type"], "shell", "the region moved to shells: Kind follows");
        let mut p = params(&app);
        p["kind"] = json!({"type": "beam"});
        p["set"] = json!("block");
        let d = app.dialog.as_mut().unwrap();
        d.text = p.to_string();
        d.touched.insert("kind".into());
        app.follow_section_kind();
        assert_eq!(params(&app)["kind"]["type"], "beam", "a Kind chosen is kept");
        app.close_dialog();

        // A Kind given as the form opens (a duplicate's) is kept too.
        app.open_form("model.section.create", json!({"set": "walls", "kind": {"type": "solid"}}));
        assert_eq!(params(&app)["kind"]["type"], "solid");
        app.close_dialog();

        // A model change refits an open form: once the model has a plane strain section it is
        // 2D, and its triangles and quadrilaterals start on that kind.
        app.open_form("model.section.create", json!({"set": "walls"}));
        assert_eq!(params(&app)["kind"]["type"], "shell");
        let slice = [[30, 0, 0], [31, 0, 0], [31, 1, 0], [30, 1, 0]];
        app.run("mesh.block", json!({"body": "Slice", "kind": "quad4", "corners": slice, "divisions": [1, 1]})).unwrap();
        app.run("model.set.create", json!({"name": "slice", "geometry": [{"body": "Slice"}]})).unwrap();
        app.run("model.section.create", json!({"name": "Slice", "set": "slice", "material": "Steel", "kind": {"type": "plane_strain"}})).unwrap();
        app.follow_section_kind();
        assert_eq!(params(&app)["kind"]["type"], "plane_strain");
        app.close_dialog();
        app.run("model.section.delete", json!({"name": "Slice"})).unwrap();

        // A History edit keeps the Kind it was made with.
        app.run("model.section.create", json!({"name": "Wall", "set": "walls", "material": "Steel", "kind": {"type": "shell", "thickness": 4}}))
            .unwrap();
        let index = app.session.journal.iter().rposition(|(c, _)| c == "model.section.create").unwrap();
        assert!(app.open_journal_step_edit(index));
        app.follow_section_kind();
        assert_eq!(params(&app)["kind"]["type"], "shell", "{}", params(&app));
        app.close_dialog();

        // A shell face picked with a solid's face is not a section's region.
        let block_face = fieldcraft_model::GeometryRef::new("Block", fieldcraft_model::Entity::Face("bottom".into())).unwrap();
        let wall = fieldcraft_model::GeometryRef::new("Tank", fieldcraft_model::Entity::Face("wall".into())).unwrap();
        app.select([selection::Item::Geometry(wall), selection::Item::Geometry(block_face)], selection::Mode::Replace);
        assert!(!app.selection_targets("model.section.create"));
        app.open_form("model.section.create", json!({}));
        let before = params(&app);
        assert!(app.use_selection_in_dialog().is_err(), "nor is it taken into an open form");
        assert_eq!(params(&app), before);
    }

    /// The window's outer hosts (title bar, ribbon, History, status bar, command search, viewport,
    /// loading notice)
    /// are the kit's `Container`s with a semantic `Surface`, never raw egui panels or areas
    /// (SolidCraft docs/ui-container-audit.md).
    #[test]
    fn outer_hosts_are_kit_containers() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        let raw = ["egui::Panel::", "egui::CentralPanel", "egui::Area::new", "egui::TopBottomPanel", "egui::SidePanel"];
        let mut bad = Vec::new();
        for file in ["appbar.rs", "toolbar.rs", "timeline.rs", "palette.rs", "lib.rs", "viewport.rs", "files.rs"] {
            let text = std::fs::read_to_string(dir.join(file)).unwrap();
            let code = text.split("#[cfg(test)]").next().unwrap_or_default();
            bad.extend(raw.iter().filter(|r| code.contains(*r)).map(|r| format!("{file}: {r}")));
        }
        assert!(bad.is_empty(), "raw outer hosts: {bad:?}");
    }

    /// The hosts, overlays and badges these files draw take their text sizes from the theme's
    /// `font_*` tokens, never a literal point size.
    #[test]
    fn host_text_sizes_come_from_the_theme() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        let mut bad = Vec::new();
        for file in ["appbar.rs", "toolbar.rs", "timeline.rs", "palette.rs", "lib.rs", "viewport.rs", "files.rs", "updates.rs", "report.rs"] {
            let text = std::fs::read_to_string(dir.join(file)).unwrap();
            let code = text.split("#[cfg(test)]").next().unwrap_or_default();
            for call in ["proportional(", "monospace(", ".size("] {
                for (at, _) in code.match_indices(call) {
                    if code[at + call.len()..].starts_with(|c: char| c.is_ascii_digit()) {
                        bad.push(format!("{file}: {call}…"));
                    }
                }
            }
        }
        assert!(bad.is_empty(), "literal text sizes: {bad:?}");
    }

    /// A command whose schema has no fields runs on click, whatever its parameter doc says: an
    /// empty form that needs OK is a dead step.
    #[test]
    fn a_command_with_no_fields_runs_on_click() {
        let mut app = ModelApp::new(Session::default());
        for id in ["geometry.bodies", "view.list", "mesh.seed.list", "mesh.size.list"] {
            let spec = fieldcraft_engine::find_command(id).unwrap();
            assert!(spec.form.is_some_and(<[_]>::is_empty) && spec.params.trim() != "{}", "{id}");
            app.start(id).unwrap();
            assert!(app.dialog.is_none(), "{id} opened a form");
        }
    }

    /// A parameter the command refuses is named by its field's label in the form and the status
    /// bar; the command itself (agents) still names the key.
    #[test]
    fn a_refused_parameter_is_named_by_its_label() {
        let mut app = ModelApp::new(Session::default());
        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        app.start("model.material.plasticity").unwrap();
        app.dialog.as_mut().unwrap().text = r#"{"name": 7}"#.into();
        let e = app.run_dialog().unwrap_err();
        assert_eq!(e, "Material: must be a name");
        let d = app.dialog.as_ref().unwrap();
        assert_eq!(d.refused, Some(("name".to_string(), "Material: must be a name".to_string())));
        assert!(app.status.as_ref().is_some_and(|s| s.text == "Plasticity: Material: must be a name"));
        let raw = app.session.execute("model.material.plasticity", &json!({"name": 7})).unwrap_err();
        assert_eq!(raw.to_string(), "`name` must be a name");
    }

    /// A required reference with one candidate starts picked (the browser's selection wins); with
    /// none, "Create …" opens the providing command over the form, which comes back with the new
    /// item picked (or as it was, when that command is cancelled).
    #[test]
    fn reference_fields_pick_the_only_candidate_and_create_a_missing_one() {
        use fieldcraft_engine::schema::Collection;
        let params = |app: &ModelApp| serde_json::from_str::<Value>(&app.dialog.as_ref().unwrap().text).unwrap();
        let steel = json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}});
        let mut app = ModelApp::new(Session::default());
        let cube = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        app.run("mesh.block", json!({"body": "Block", "kind": "hex8", "corners": cube, "divisions": [1, 1, 1]})).unwrap();
        // A section's set holds elements (a set of nodes is never offered to it).
        app.run("model.set.create", json!({"name": "all", "elements": [1]})).unwrap();
        // (Opened directly: from the toolbar, Section waits for a material.)
        app.open_form("model.section.create", json!({}));
        let opened = params(&app);
        assert_eq!(opened["set"], "all");
        assert!(opened.get("material").is_none());

        // Cancelled: back to the section form as it was.
        app.create_from_form(Collection::Material, "material".into());
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("model.material.library.add"));
        app.close_dialog();
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("model.section.create"));
        assert_eq!(params(&app), opened);

        // Made: back with it picked.
        app.create_from_form(Collection::Material, "material".into());
        app.swap_form("model.material.create");
        app.dialog.as_mut().unwrap().text = steel.to_string();
        app.run_dialog().unwrap();
        let d = app.dialog.as_ref().unwrap();
        assert_eq!(d.command, "model.section.create");
        assert!(d.back.is_none());
        assert_eq!(params(&app)["material"], "Steel");
        app.close_dialog();
        assert!(app.dialog.is_none());
        // What a form made is selected (#360); the rest of the test starts with nothing selected.
        assert_eq!(app.selected, Some((browser::Def::Material, "Steel".into())));
        app.selected = None;

        // One material: Plasticity starts with it.
        app.start("model.material.plasticity").unwrap();
        assert_eq!(params(&app)["name"], "Steel");
        // Two: the one selected in the browser, else nothing.
        app.run("model.material.create", json!({"name": "Al", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.33}})).unwrap();
        app.start("model.material.plasticity").unwrap();
        assert!(params(&app).get("name").is_none());
        app.selected = Some((browser::Def::Material, "Steel".into()));
        app.start("model.material.plasticity").unwrap();
        assert_eq!(params(&app)["name"], "Steel");
    }

    #[test]
    fn toolbar_entries_start_their_command_and_planned_ones_do_nothing() {
        let mut app = ModelApp::new(Session::default());
        app.start("model.material.create").unwrap();
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("model.material.create"));
        app.dialog = None;
        let journal = app.session.journal.len();
        let err = app.start("mesh.order.quadratic").unwrap_err();
        assert_eq!(err, "Quadratic is coming soon (M2)");
        assert!(app.dialog.is_none());
        assert_eq!(app.session.journal.len(), journal);
        assert_eq!(app.status.as_ref().map(|s| s.error), Some(false));
        // An entry whose command misses what it needs opens nothing and says what is missing.
        let err = app.start("deck.write.abaqus").unwrap_err();
        assert_eq!(err, "deck.write cannot run yet. Needs a mesh — Mesh › Tet Mesh");
        assert!(app.dialog.is_none());
        let status = "Write Solver Deck cannot run yet: it needs a mesh.";
        assert_eq!(app.status.as_ref().map(|s| (s.error, s.text.as_str())), Some((true, status)));
        // The panel lists what is missing (#323), until the command can run.
        assert_eq!(app.refused.as_ref().map(|u| u.command), Some("deck.write"));
        // With a model, a deck entry opens deck.write's form with its format filled in.
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        app.start("deck.write.abaqus").unwrap();
        app.logic(&egui::Context::default());
        assert!(app.refused.is_none());
        let d = app.dialog.as_ref().unwrap();
        assert_eq!((d.command, d.text.as_str()), ("deck.write", r#"{"format":"abaqus"}"#));
    }

    /// The ribbon, the command search and Solve grey what the model cannot run yet, and say why.
    #[test]
    fn entries_missing_what_they_need_are_greyed_with_the_reason() {
        let mut app = ModelApp::new(Session::default());
        let entry =
            |app: &ModelApp, id: &str| crate::toolbar::describe(app)["entries"].as_array().unwrap().iter().find(|e| e["id"] == id).unwrap().clone();
        let plasticity = entry(&app, "model.material.plasticity");
        assert_eq!(plasticity["enabled"], false);
        assert_eq!(plasticity["unavailable"]["reason"], "Needs a material — Materials › Material");
        assert_eq!(plasticity["unavailable"]["missing"][0]["provider"], "model.material.create");
        assert_eq!(entry(&app, "model.material.create")["enabled"], true);
        assert_eq!(entry(&app, "mesh.order.quadratic")["enabled"], false, "coming soon");
        let solve = app.unavailable("solve.run").unwrap();
        assert_eq!(solve.lines(), "Needs a mesh — Mesh › Tet Mesh\nNeeds a step — Steps › Step");

        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        assert_eq!(entry(&app, "model.material.plasticity")["enabled"], true);
        assert!(app.unavailable("solve.run").is_none());
        assert_eq!(entry(&app, "results.contour")["unavailable"]["reason"], "Needs a solved step — Steps › Solve");
    }

    #[test]
    fn the_sample_fills_the_view_and_renders() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::script()).unwrap();
        let d = app.display().clone();
        assert!(!d.tris.is_empty() && !d.edges.is_empty());
        // Framed when the viewport first draws.
        draw(&mut app, &egui::Context::default(), 1280.0, 800.0);
        assert!(app.framed(), "{:?}", app.cam);
        let png = app.render_png(64, 48, 1.0).unwrap().0;
        assert!(png.starts_with(&[0x89, b'P', b'N', b'G']));
    }

    /// The window and the headless pictures build one scene: the same session gives the same
    /// faces, lines and points from the app's viewport and from `engine::view` (the light theme
    /// is `Palette::LIGHT`), meshed or not.
    #[test]
    fn the_window_and_headless_pictures_build_one_scene() {
        use fieldcraft_engine::view::{self, Palette};
        assert_eq!(theme::Tokens::light().palette(), Palette::LIGHT);
        let mut app = ModelApp::new(Session::default());
        app.ui.dark = false;
        app.run_script(&fieldcraft_engine::sample::script()).unwrap();
        draw(&mut app, &egui::Context::default(), 1280.0, 800.0);
        let headless =
            view::frame(&app.session, &fieldcraft_render::Orientation::of(fieldcraft_render::StandardView::Iso), 320, 200, &Palette::LIGHT, None);
        let window = app.scene().1.clone();
        assert!(!window.tris.is_empty() && !window.lines.is_empty());
        assert_eq!(window.tris, headless.scene.tris);
        assert_eq!(window.lines, headless.scene.lines);
        assert_eq!(window.points, headless.scene.points);
        assert_eq!(window.fills, headless.scene.fills);
        assert_eq!(window.background, headless.scene.background);
    }

    /// `ui.render` draws with the viewport's pipelines on the window's device when there is one
    /// (here a device the `FIELDCRAFT_GPU` policy opens, as the app's), says so, and draws on
    /// the CPU with the reason when the GPU could not be set up.
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn renders_on_the_windows_gpu() {
        use fieldcraft_gpu::{Renderer, capture::Capturer, select};
        let _turn = crate::gpu_turn();
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::script()).unwrap();
        draw(&mut app, &egui::Context::default(), 1280.0, 800.0);
        let size = |png: &[u8]| (u32::from_be_bytes(png[16..20].try_into().unwrap()), u32::from_be_bytes(png[20..24].try_into().unwrap()));
        match Capturer::open(select::Policy::from_env().unwrap()) {
            Ok(Some(c)) => {
                app.capturer = Ok(Some(c));
                let (png, drawn) = app.render_png(160, 100, 2.0).unwrap();
                assert!(matches!(drawn, Renderer::Gpu { .. }), "{drawn:?}");
                assert_eq!(size(&png), (160, 100));
                let (gpu, _) = app.render_png(160, 100, 1.0).unwrap();
                assert_ne!(png, gpu, "the scale changes the marks");
                assert!(app.render_png(0, 100, 1.0).is_err());
            }
            Ok(None) | Err(_) if select::gpu_required() => panic!("FIELDCRAFT_REQUIRE_GPU=1 but no GPU"),
            Ok(None) | Err(_) => eprintln!("no GPU adapter: the GPU half skipped"),
        }
        app.capturer = Err("no device".into());
        let (png, drawn) = app.render_png(160, 100, 1.0).unwrap();
        assert_eq!(drawn, Renderer::Cpu { why: Some("no device".into()) });
        assert_eq!(size(&png), (160, 100));
    }

    #[test]
    fn the_open_design_and_imported_surfaces_are_drawn() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-design-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        let bytes = fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap();
        std::fs::write(&design, bytes).unwrap();
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let d = app.display().clone();
        assert!(!d.surface_tris.is_empty() && !d.surface_edges.is_empty(), "the design's bodies are drawn");
        assert!(d.tris.is_empty());
        // Without elements, geometry draws as faces with their boundaries; the camera frames it.
        let t = theme::Tokens::dark();
        let s = scene::build(&d, Style::ShadedEdges, scene::Show::DEFAULT, &t);
        assert_eq!(s.tris.len(), d.surface_tris.len());
        assert!(s.tris.iter().all(|tri| tri.color == theme::rgb(t.geometry)));
        assert!(!d.bounds.is_empty());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Zoom to part moves the camera to the named body and refuses an unknown one.
    #[test]
    fn fit_bodies() {
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [
                {"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "A"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 60, "body_name": "B", "operation": "new"}},
            ]})
            .to_string(),
        )
        .unwrap();
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-fit-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("two.solidcraft");
        std::fs::write(&path, bytes).unwrap();
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": path.to_string_lossy()})).unwrap();
        app.fit_view();
        let whole = app.cam;
        assert!(app.fit_bodies(&["Nope".to_string()]).is_err());
        assert_eq!(app.cam.target, whole.target);
        app.fit_bodies(&["B".to_string()]).unwrap();
        assert!(app.cam.target.dist(whole.target) > 1e-4, "{:?}", app.cam);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The sample cantilever in an app, solved (static step `Load`, frequency step `Modes`).
    fn solved_app() -> ModelApp {
        ModelApp::new(results::tests::solved_cantilever())
    }

    fn node_at(app: &ModelApp, xyz: [f64; 3]) -> u32 {
        results::tests::node_at(&app.session, xyz)
    }

    #[test]
    fn setup_symbols_show_with_their_toggles_and_fade_over_results() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let t = theme::Tokens::get(app.ui.dark);
        let count = |app: &mut ModelApp, c: egui::Color32| app.symbols().1.lines.iter().filter(|x| x.color == theme::rgb(c)).count();
        assert!(count(&mut app, t.glyph_constraint) > 0, "the clamp's triangles");
        assert!(count(&mut app, t.glyph_load) > 0, "the push's arrows");
        // Wireframes, in a layer of their own.
        assert!(app.symbols().1.tris.is_empty());
        assert!(!app.scene().1.lines.iter().any(|l| l.color == theme::rgb(t.glyph_constraint)));
        // The symbols reach beyond the model: the clipping radius holds them.
        let radius = app.scene().1.radius;
        app.ui.show_loads = false;
        assert_eq!(count(&mut app, t.glyph_constraint), 0);
        assert!(app.scene().1.radius <= radius);
        app.ui.show_loads = true;
        // Selecting the clamp in the browser highlights its symbols.
        app.selected = Some((browser::Def::BoundaryCondition, "Clamp".into()));
        assert_eq!(count(&mut app, t.glyph_constraint), 0);
        assert!(count(&mut app, t.pick_selected) > 0);
        assert!(count(&mut app, t.glyph_load) > 0);
        app.selected = None;
        // Over a results plot they are off until asked for (#327), then muted.
        app.run("solve.static", json!({})).unwrap();
        app.run("results.deformed", json!({"step": "Load"})).unwrap();
        assert!(app.symbols().1.lines.is_empty());
        app.ui.result_symbols = true;
        assert_eq!(count(&mut app, t.glyph_constraint), 0);
        let muted = t.glyph_colors().over_results(theme::rgb(t.viewport_bottom));
        assert!(app.symbols().1.lines.iter().any(|x| x.color == muted.constraint));
        assert!(app.glyph_notes().is_empty());
    }

    /// Zooming resizes the symbols (a layer of their own) and leaves the mesh's scene alone; the
    /// symbols measure the size setting on screen at any zoom.
    #[test]
    fn zooming_rebuilds_the_symbols_only_and_keeps_their_size_on_screen() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        app.set_view(StandardView::Front);
        let h = 600.0;
        // The length of the longest constraint line on screen: a triangle's side, about its
        // length (a symbol unit) long.
        let measure = |app: &mut ModelApp| {
            let cam = app.cam;
            let lines = app.symbols_for(h, 1.0).1.lines.clone();
            let t = theme::Tokens::get(app.ui.dark);
            let at = |p: Vec3| cam.to_screen(p, 800.0, h, 1e6).unwrap();
            lines
                .iter()
                .filter(|l| l.color == theme::rgb(t.glyph_constraint))
                .map(|l| {
                    let (a, b) = (at(l.a), at(l.b));
                    ((a.0 - b.0).powi(2) + (a.1 - b.1).powi(2)).sqrt()
                })
                .fold(0.0, f64::max)
        };
        let scene = app.scene_key();
        let (symbols, _) = app.symbols_for(h, 1.0);
        let mut sizes = Vec::new();
        for distance in [40.0, 150.0, 900.0, 5000.0] {
            app.cam.distance = distance;
            sizes.push(measure(&mut app));
        }
        assert_eq!(app.scene_key(), scene, "the camera is not in the scene's key");
        assert_ne!(app.symbols_for(h, 1.0).0, symbols, "zooming resizes the symbols");
        let (lo, hi) = sizes.iter().fold((f64::MAX, 0.0f64), |(lo, hi), s| (lo.min(*s), hi.max(*s)));
        assert!(lo > 10.0 && hi / lo < 1.2, "{sizes:?}");
        // The size setting scales them.
        let before = measure(&mut app);
        app.ui.symbol_size = 2.0 * glyphs::DEFAULT_SIZE;
        let after = measure(&mut app);
        assert!((after / before - 2.0).abs() < 0.2, "{before} -> {after}");
        assert_eq!(app.scene_key(), scene);
    }

    #[test]
    fn solving_shows_the_result_on_the_results_tab() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        app.start("solve.static").unwrap();
        app.run_dialog().unwrap();
        let view = app.session.results_view.clone().unwrap();
        // A static step first shows its contours on the undeformed shape (#77).
        assert_eq!((view.step.as_str(), view.contour, view.deformed), ("Load", Some(fieldcraft_engine::results::Field::VonMises), false));
        app.logic(&egui::Context::default());
        assert_eq!(app.ui.tab, Tab::View);
        app.run("solve.frequency", json!({})).unwrap();
        app.run("results.deformed", json!({"step": "Modes"})).unwrap();
        let view = app.session.results_view.clone().unwrap();
        assert_eq!((view.step.as_str(), view.mode, view.contour), ("Modes", 1, Some(fieldcraft_engine::results::Field::Displacement)));
        // The plot draws contour bands: more triangles than the model's faces.
        let faces = app.display().tris.len();
        assert!(app.scene().1.tris.len() > faces);
        app.run("results.clear", json!({})).unwrap();
        assert!(app.plot().is_none());
        // The model's faces again (without the setup's symbols).
        app.ui.show_loads = false;
        assert_eq!(app.scene().1.tris.len(), faces);
    }

    /// One frame of the window at `w` × `h` points.
    fn draw(app: &mut ModelApp, ctx: &egui::Context, w: f32, h: f32) {
        let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(w, h))), ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| {
            app.logic(ui.ctx());
            app.ui(ui);
        });
        out.textures_delta.clear();
    }

    /// XY Plot from the ribbon opens the plot in the results panel, which runs results.xy for
    /// its quantity and keeps the series; a nodal field waits for a probed node (#94).
    #[test]
    fn the_xy_plot_runs_results_xy() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.open_sample("impact");
        app.wait_loaded();
        app.run("solve.run", json!({})).unwrap();
        app.start("results.xy").unwrap();
        assert!(app.dialog.is_none(), "the plot opens in the panel, not a form");
        draw(&mut app, &ctx, 1280.0, 800.0);
        let s = app.xy.as_ref().and_then(|x| x.series.clone()).expect("the panel ran results.xy");
        assert_eq!((s["step"].as_str(), s["x"]["axis"].as_str()), (Some("Impact"), Some("time")));
        assert!(s["points"].as_u64().unwrap_or(0) > 1, "{s}");
        // A nodal field needs a node: the probed one.
        app.xy.as_mut().unwrap().y = Some(json!({"field": "velocity"}));
        draw(&mut app, &ctx, 1280.0, 800.0);
        assert!(app.xy.as_ref().unwrap().series.is_none());
        app.probe_node(1).unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        let s = app.xy.as_ref().and_then(|x| x.series.clone()).expect("read at the probed node");
        assert_eq!(s["frames"].as_array().map(Vec::len), Some(11), "{s}");
        // A linear static step offers nothing; a frequency step its frequencies.
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        app.run("solve.run", json!({})).unwrap();
        app.run("results.modes", json!({"step": "Modes"})).unwrap();
        app.start("results.xy").unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        let s = app.xy.as_ref().and_then(|x| x.series.clone()).expect("the frequencies");
        assert_eq!(s["x"]["axis"], "mode");
    }

    /// A nonlinear static step's XY plot offers the force–travel curve of each boundary-condition
    /// set (#204): picked, the panel runs results.xy with the set's travel as x.
    #[test]
    fn the_xy_plot_offers_force_travel_curves() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.open_sample("rubber-seal");
        app.wait_loaded();
        app.run("solve.run", json!({})).unwrap();
        app.start("results.xy").unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        let result = app.session.latest_result("Squeeze").unwrap().0.clone();
        let options = crate::results_panel::xy_options(&app.session, &result);
        let (_, y, x) = options.iter().find(|(l, ..)| l == "Force–travel Z: top").expect("the top's force–travel curve").clone();
        let xy = app.xy.as_mut().unwrap();
        (xy.y, xy.x) = (Some(y), x);
        draw(&mut app, &ctx, 1280.0, 800.0);
        let s = app.xy.as_ref().and_then(|x| x.series.clone()).expect("the panel ran results.xy");
        assert_eq!(s["x"]["axis"], "displacement", "{s}");
        assert!(s["points"].as_u64().unwrap_or(0) > 5, "{s}");
    }

    fn is_iso(cam: &Camera) -> bool {
        let (yaw, pitch) = StandardView::Iso.angles();
        (cam.yaw - yaw).abs() < 1e-9 && (cam.pitch - pitch).abs() < 1e-9
    }

    #[test]
    fn home_and_fit_frame_legacy_planar_elements_until_nodes_are_shown() {
        let mut session = Session::default();
        for (label, xyz) in
            [(1, [0., 0., 0.]), (2, [10., 0., 0.]), (3, [0., 10., 0.]), (4, [-195., -95., 0.]), (5, [205., -95., 0.]), (6, [5., 205., 0.])]
        {
            session.model.set_node(label, xyz).unwrap();
        }
        let mut nodes_only = ModelApp::new(Session::default());
        nodes_only.session.model.set_node(1, [10., 20., 30.]).unwrap();
        nodes_only.fit_view();
        assert_eq!(nodes_only.cam.target, Vec3::new(10., 20., 30.));

        session.model.set_element(1, fieldcraft_model::ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        let mut app = ModelApp::new(session);
        app.home_view();
        let mesh_center = Vec3::new(5., 5., 0.);
        assert!(app.cam.target.dist(mesh_center) < 1e-9);
        assert_eq!(app.drawn_centre(), mesh_center);
        let mesh_distance = app.cam.distance;

        let aim = fieldcraft_engine::view::camera(&json!({"yaw": 45, "pitch": 30, "target": {"center_of": "bbox"}, "fit": true})).unwrap();
        app.aim_camera(&aim).unwrap();
        assert_eq!(app.cam.target, mesh_center);
        assert!(app.cam.distance < 20.0 * mesh_distance);

        app.ui.show_nodes = true;
        app.fit_view();
        assert!(app.cam.target.dist(Vec3::new(5., 55., 0.)) < 1e-9);
        assert!(app.cam.distance > 10. * mesh_distance);

        app.ui.show_nodes = false;
        app.home_view();
        assert!(app.cam.target.dist(mesh_center) < 1e-9);
        assert_eq!(app.cam.distance, mesh_distance);
    }

    #[test]
    fn fit_and_orbit_include_a_standalone_constraint_while_shown() {
        use fieldcraft_model::{BoundaryCondition, ElementKind, Set, Target};

        let mut session = Session::default();
        for (label, xyz) in [(1, [0., 0., 0.]), (2, [10., 0., 0.]), (3, [0., 10., 0.]), (4, [200., 0., 0.])] {
            session.model.set_node(label, xyz).unwrap();
        }
        session.model.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        session.model.add_set("Tip", Set { nodes: vec![4], ..Set::default() }).unwrap();
        session.model.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: Target::Set("Tip".into()) }).unwrap();

        let mut app = ModelApp::new(session);
        app.fit_view();
        let centre = Vec3::new(100., 5., 0.);
        assert!(app.cam.target.dist(centre) < 1e-9);
        assert_eq!(app.drawn_centre(), centre);
        let distance = app.cam.distance;

        app.ui.show_loads = false;
        app.fit_view();
        let centre = Vec3::new(5., 5., 0.);
        assert!(app.cam.target.dist(centre) < 1e-9);
        assert_eq!(app.drawn_centre(), centre);
        assert!(app.cam.distance < distance);
    }

    /// On a design of sketches alone the Line Mesh form's first drawing frames its curves, but not over a camera
    /// asked for before it.
    #[test]
    fn a_camera_set_before_the_line_mesh_preview_is_kept() {
        let recipe = json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Frame"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [3000, 0]]}},
            {"command": "sketch.finish", "params": {}},
        ]);
        let dir = std::env::temp_dir().join(format!("fieldcraft-line-camera-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("frame.solidcraft");
        std::fs::write(&path, fieldcraft_geometry::script_design(&recipe.to_string()).unwrap()).unwrap();
        let app = || {
            let mut s = Session::default();
            s.execute("geometry.open", &json!({"path": path})).unwrap();
            let mut app = ModelApp::new(s);
            app.open_form("mesh.line.generate", json!({"sketch": "Frame"}));
            app.reframe = None;
            app
        };
        let mut framed = app();
        framed.overlay();
        assert!(framed.reframe.is_some());
        let mut aimed = app();
        let aim = fieldcraft_engine::view::camera(&json!({"yaw": 10, "pitch": 20, "target": [1, 2, 3], "distance": 5})).unwrap();
        aimed.aim_camera(&aim).unwrap();
        aimed.overlay();
        assert_eq!(aimed.reframe, None);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_named_camera_uses_the_visible_viewport_extent() {
        use fieldcraft_geometry::tagged_mesh::TaggedSurface;

        let mut s = Session::default();
        for (label, xyz) in [(1, [100., 0., 0.]), (2, [101., 0., 0.]), (3, [100., 1., 0.])] {
            s.model.set_node(label, xyz).unwrap();
        }
        s.model.set_element(1, fieldcraft_model::ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        s.surfaces.push(Arc::new(TaggedSurface {
            name: "Local".into(),
            file: String::new(),
            mesh: fieldcraft_geometry::SurfaceMesh {
                positions: vec![[0., 0., 0.], [10., 0., 0.], [0., 10., 0.]],
                triangles: vec![[0, 1, 2]],
                tri_face: vec![0],
                ..Default::default()
            },
            faces: 1,
            original: None,
        }));
        let mut app = ModelApp::new(s);
        let aim = fieldcraft_engine::view::camera(&json!({"yaw": 0, "pitch": 0, "target": {"center_of": "bbox", "bodies": ["Local"]}})).unwrap();
        app.aim_camera(&aim).unwrap();
        let with_mesh = app.cam;
        app.ui.show_mesh = false;
        app.aim_camera(&aim).unwrap();
        assert_eq!(app.cam.target, with_mesh.target);
        assert!(app.cam.distance < with_mesh.distance * 0.1);
    }

    #[test]
    fn results_fit_and_camera_follow_the_deformed_mesh_until_nodes_are_shown() {
        let mut s = Session::default();
        s.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        s.execute("solve.static", &json!({})).unwrap();
        s.execute("results.deformed", &json!({"step": "Load", "show": true, "scale": "auto"})).unwrap();
        s.model.set_node(s.model.nodes().last_key_value().unwrap().0 + 1, [200., -100., 0.]).unwrap();
        let mut app = ModelApp::new(s);
        app.ui.select_workspace(Workspace::Results);
        app.fit_view();
        let fitted = app.cam;
        assert!(fitted.distance < 1.0);
        assert!(app.plot.1.is_some());
        assert_ne!(app.drawn_centre(), scene::Show::DEFAULT.extent(&app.display.1).center());

        let aim = fieldcraft_engine::view::camera(&json!({"yaw": 45, "pitch": 30, "target": {"center_of": "bbox"}, "fit": true})).unwrap();
        app.aim_camera(&aim).unwrap();
        assert!(app.cam.distance < 1.0);
        app.ui.show_nodes = true;
        app.aim_camera(&aim).unwrap();
        assert!(app.cam.distance > 100.0 * fitted.distance);
    }

    /// Fit and home never frame datums (#295); a hidden datum selected in the browser is drawn,
    /// highlighted, until the selection moves on.
    #[test]
    fn datums_are_not_framed_and_a_selected_one_shows() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        app.home_view();
        let home = app.cam;
        app.run("geometry.datum", json!({"name": "Far", "by": {"type": "offset", "plane": "xy", "offset": 5000}})).unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        app.home_view();
        // What framing sees is the model alone; the view stays as close as before (the overlays
        // may differ a little after a command).
        assert_eq!(app.drawn_bounds(), app.display.1.bounds, "a datum far off is not framed");
        assert!(app.cam.distance < home.distance * 1.2, "{:?} vs {:?}", app.cam, home);
        app.fit_view();
        assert!(app.cam.distance < home.distance * 1.2);
        let highlight = theme::Tokens::get(app.ui.dark).glyph_colors().highlight;
        let lit = |app: &mut ModelApp| app.scene().1.on_top.iter().filter(|l| l.color == highlight).count();
        app.run("view.hide", json!({"items": [{"kind": "datum", "name": "Far"}]})).unwrap();
        assert_eq!(lit(&mut app), 0);
        app.selected = Some((browser::Def::Datum, "Far".into()));
        assert!(lit(&mut app) > 0, "the selected datum is drawn though hidden");
        app.selected = None;
        assert_eq!(lit(&mut app), 0);
    }

    /// Opening a sample, then another, frames each in the home view; an edit keeps the camera
    /// (#233, #223).
    #[test]
    fn opening_another_sample_frames_it_and_an_edit_keeps_the_camera() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.run("file.sample", json!({"name": "crank-arm"})).unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        assert!(is_iso(&app.cam) && app.framed(), "{:?}", app.cam);
        // Looked at from elsewhere, an edit keeps that camera.
        app.cam.orbit(120.0, -40.0);
        app.cam.zoom_at(0.2, None);
        let turned = app.cam;
        app.run("model.material.create", json!({"name": "Al", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.33}})).unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        assert_eq!(app.cam, turned);
        // Another sample: a fresh start's home view, all of it in sight.
        app.run("file.sample", json!({"name": "bracket-hex"})).unwrap();
        draw(&mut app, &ctx, 1280.0, 800.0);
        assert!(is_iso(&app.cam) && app.framed(), "{:?}", app.cam);
    }

    /// After a solve the model is in sight, clear of the legend, at the window sizes people use;
    /// a fit leaves the legend free with the deformed shape too (#223, #76).
    #[test]
    fn results_come_up_framed_clear_of_the_legend() {
        for (w, h) in [(1280.0, 800.0), (700.0, 1000.0)] {
            let mut app = ModelApp::new(Session::default());
            let ctx = egui::Context::default();
            app.run("file.sample", json!({"name": "crank-arm"})).unwrap();
            draw(&mut app, &ctx, w, h);
            // Zoomed in on a corner before solving: the results bring it all back.
            let corner = app.display().bounds.max;
            app.cam.zoom_at(0.3, Some(corner));
            app.run("solve.run", json!({})).unwrap();
            draw(&mut app, &ctx, w, h);
            draw(&mut app, &ctx, w, h);
            let legend = *app.layout.get("legend").expect("the legend is placed");
            assert!(app.framed(), "{w}×{h}: {:?}", app.cam);
            app.run("results.deformed", json!({"show": true, "scale": 200})).unwrap();
            draw(&mut app, &ctx, w, h);
            app.fit_view();
            assert!(app.framed(), "{w}×{h} deformed");
            let view = app.viewport.rect.unwrap();
            let b = app.framing_bounds();
            for (k, c) in b.corners().into_iter().enumerate() {
                let at = crate::viewport::to_screen(&app, c).unwrap();
                assert!(!legend.contains(at) && view.contains(at), "{w}×{h}: corner {k} at {at:?}, legend {legend:?}");
            }
        }
    }

    /// A section's form starts with a set of elements or bodies, never with a set of faces
    /// selected in the browser (A4-4).
    #[test]
    fn a_section_form_never_starts_with_a_face_set() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-section-set-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        let mut app = ModelApp::new(Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].clone();
        let face = body.faces()[0].name.clone();
        app.run("model.set.create", json!({"name": "end", "geometry": [{"body": body.name, "face": face}]})).unwrap();
        app.run("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        app.selected = Some((browser::Def::Set, "end".into()));
        let set = |app: &mut ModelApp| {
            app.start("model.section.create").unwrap();
            let params: Value = serde_json::from_str(&app.dialog.take().unwrap().text).unwrap();
            params.get("set").cloned().unwrap_or(Value::Null)
        };
        assert!(set(&mut app).as_str().is_none_or(str::is_empty), "the face set is not offered");
        app.run("model.set.create", json!({"name": "solid", "geometry": [{"body": body.name}]})).unwrap();
        app.selected = Some((browser::Def::Set, "solid".into()));
        assert_eq!(set(&mut app), "solid");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The first step's form starts with every boundary condition and load active, so the step
    /// a person accepts is not one that constrains nothing (A4-3); a later step starts empty.
    #[test]
    fn the_first_step_form_activates_every_bc_and_load() {
        let mut app = ModelApp::new(Session::default());
        let script: Vec<Value> = fieldcraft_engine::sample::cantilever_mesh()
            .as_array()
            .unwrap()
            .iter()
            .filter(|c| c["command"] != "model.step.create")
            .cloned()
            .collect();
        app.run_script(&Value::Array(script)).unwrap();
        assert!(app.session.model.steps().is_empty() && !app.session.model.loads().is_empty());
        app.start("model.step.create").unwrap();
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        let bcs: Vec<&String> = app.session.model.boundary_conditions().keys().collect();
        let loads: Vec<&String> = app.session.model.loads().keys().collect();
        assert_eq!((params["boundary_conditions"].clone(), params["loads"].clone()), (json!(bcs), json!(loads)), "{params}");
        app.dialog = None;
        app.run("model.step.create", json!({"name": "Load", "procedure": {"type": "static"}})).unwrap();
        app.start("model.step.create").unwrap();
        let params: Value = serde_json::from_str(&app.dialog.as_ref().unwrap().text).unwrap();
        assert!(params.get("loads").is_none_or(|l| l.as_array().is_some_and(Vec::is_empty)), "{params}");
    }

    /// A window made smaller frames a model it would cut off, and another mode shown frames its
    /// shape (A3-19).
    #[test]
    fn a_resize_or_another_mode_keeps_the_model_framed() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        for _ in 0..3 {
            draw(&mut app, &ctx, 1680.0, 1050.0);
        }
        assert!(app.framed(), "framed at first");
        for _ in 0..3 {
            draw(&mut app, &ctx, 1024.0, 700.0);
        }
        assert!(app.framed(), "framed after the resize: {:?}", app.cam);
        app.run("solve.run", json!({})).unwrap();
        for mode in 1..=6 {
            app.run("results.modes", json!({"step": "Modes", "mode": mode})).unwrap();
            for _ in 0..2 {
                draw(&mut app, &ctx, 1280.0, 800.0);
            }
            assert!(app.framed(), "mode {mode}: {:?}", app.cam);
        }
    }

    /// At the smallest window the legend goes below the selection bar instead of under it; a wide
    /// one keeps it at the top (#559).
    #[test]
    fn the_legend_stays_clear_of_the_selection_bar() {
        for (w, h, at_top) in [(960.0, 600.0, false), (1800.0, 1000.0, true)] {
            let mut app = ModelApp::new(Session::default());
            let ctx = egui::Context::default();
            app.run("file.sample", json!({"name": "cantilever"})).unwrap();
            app.run("solve.run", json!({})).unwrap();
            for _ in 0..3 {
                draw(&mut app, &ctx, w, h);
            }
            let (legend, bar) = (region(&app, "legend"), region(&app, "selection_bar"));
            assert!(!legend.intersects(bar), "{w}×{h}: legend {legend:?}, selection bar {bar:?}");
            let view = app.viewport.rect.unwrap();
            assert!(view.contains_rect(legend), "{w}×{h}: legend {legend:?} outside the viewport {view:?}");
            let content = viewport::beside_card(&app, view);
            assert_eq!(legend.top() == content.top() + 12.0, at_top, "{w}×{h}: legend {legend:?}, content {content:?}");
        }
    }

    /// The display menu's Show rows are menu rows as its Projection rows are, so their text starts
    /// at one inset (A3-16).
    #[test]
    fn the_view_menu_rows_share_one_inset() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        for _ in 0..3 {
            app.ui.menu = Some("view".into());
            draw(&mut app, &ctx, 1280.0, 800.0);
        }
        let (show, projection) = (region(&app, "view_menu:show"), region(&app, "view_menu:perspective"));
        assert!(
            (projection.left() - show.left()).abs() < 0.5 && (projection.width() - show.width()).abs() < 0.5,
            "projection {projection:?}, show {show:?}"
        );
    }

    /// The selection bar's "Select" sits on the middle of its drop-down, not on its top (A3-11).
    #[test]
    fn the_selection_bar_label_is_centred_on_its_drop_down() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        for _ in 0..3 {
            draw(&mut app, &ctx, 1280.0, 800.0);
        }
        let (label, filter) = (region(&app, "selection_bar:label"), region(&app, "selection_bar:filter"));
        assert!((label.center().y - filter.center().y).abs() <= 0.5, "label {label:?}, drop-down {filter:?}");
    }

    /// #610: resizing a clamped 24-band plot keeps the complete legend clear of navigation.
    #[test]
    fn the_full_legend_fits_when_the_window_shrinks() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.run("file.sample", json!({"name": "cantilever"})).unwrap();
        app.run("solve.run", json!({})).unwrap();
        app.run("results.contour", json!({"field": "von_mises", "bands": 24, "range": {"min": 0, "max": 10}})).unwrap();
        for (w, h) in [(960.0, 600.0), (1400.0, 900.0), (960.0, 600.0)] {
            for _ in 0..3 {
                draw(&mut app, &ctx, w, h);
            }
            let legend = region(&app, "legend");
            let view = region(&app, "viewport");
            assert!(view.contains_rect(legend), "{w}×{h}: {legend:?} outside {view:?}");
            for overlay in ["selection_bar", "nav_bar"] {
                assert!(!legend.intersects(region(&app, overlay)), "{w}×{h}: legend covers {overlay}");
            }
            let plot = app.plot().unwrap();
            let bands = plot.contour.as_ref().unwrap().bands;
            assert_eq!(bands.count, 24);
            assert!(bands.over, "the extra over-limit colour is retained");
        }
    }

    /// Every standard view frames the whole model: the cantilever's front view keeps both ends
    /// (#147), in orthographic and perspective.
    #[test]
    fn standard_views_frame_the_whole_model() {
        for perspective in [false, true] {
            let mut app = ModelApp::new(Session::default());
            app.ui.perspective = perspective;
            let ctx = egui::Context::default();
            app.run("file.sample", json!({"name": "cantilever"})).unwrap();
            draw(&mut app, &ctx, 1280.0, 800.0);
            for v in StandardView::ALL {
                app.set_view(v);
                assert!(app.framed(), "{} view, perspective {perspective}: {:?}", v.label(), app.cam);
            }
        }
    }

    /// On a section view over a result plot, the point under the cursor (where zoom and orbit
    /// anchor) is on the plot's faces or caps with the Mesh toggle off too: it hides only their
    /// edges (review of #1620).
    #[test]
    fn a_sectioned_plot_anchors_on_its_faces_with_the_mesh_toggle_off() {
        let mut app = solved_app();
        app.run("results.contour", json!({"step": "Load", "field": "von_mises"})).unwrap();
        assert!(app.plot().is_some());
        let rect = egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(800.0, 600.0));
        app.viewport.rect = Some(rect);
        app.set_view(StandardView::Iso);
        app.fit_view();
        app.run("view.section", json!({"plane": "x"})).unwrap();
        assert!(app.session.section.is_some());
        let on = app.surface_point(rect.center()).expect("the cut plot is under the centre");
        app.ui.show_mesh = false;
        let off = app.surface_point(rect.center());
        assert!(off.is_some_and(|p| p.dist(on) < 1e-9), "{on:?} -> {off:?}");
    }

    /// Looking into a cut, the point under the cursor is on the cap that closes it, not on the
    /// skin behind: an unmeshed body's, and a grid result's sampled surface's, whose cap is drawn
    /// with the Mesh toggle on only (review of #1620).
    #[test]
    fn a_cut_surface_anchors_on_its_cap() {
        let mut app = ModelApp::new(results::tests::hanging_block());
        let centre = |app: &mut ModelApp| {
            let rect = egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(800.0, 600.0));
            app.viewport.rect = Some(rect);
            let plane = app.session.section.unwrap();
            let p = app.surface_point(rect.center()).expect("the cut body is under the centre");
            plane.distance(p).abs()
        };
        app.set_view(StandardView::Right);
        app.fit_view();
        app.run("view.section", json!({"plane": "x"})).unwrap();
        let on_cap = centre(&mut app);
        assert!(on_cap < 1e-9, "{on_cap} from the cut");
        app.run("view.section", json!({"off": true})).unwrap();
        app.run("solve.static.grid", json!({"cell_size": 5, "degree": 2, "max_dofs": 4000})).unwrap();
        app.run("results.contour", json!({"step": "Hang", "field": "von_mises"})).unwrap();
        app.run("results.deformed", json!({"show": false})).unwrap();
        assert!(app.plot().is_some());
        app.run("view.section", json!({"plane": "x"})).unwrap();
        let on_cap = centre(&mut app);
        assert!(on_cap < 1e-9, "{on_cap} from the cut");
        app.ui.show_mesh = false;
        let behind = centre(&mut app);
        assert!(behind > 1e-4, "no cap is drawn: the skin behind shows, {behind} from the cut");
    }

    /// A selection over result contours is drawn as an outline, as the hover is (#207): its
    /// fill would hide the colours (A4-7). Without contours it is filled.
    #[test]
    fn a_selection_over_contours_is_an_outline() {
        let mut app = solved_app();
        let t = theme::Tokens::get(app.ui.dark);
        let element = *app.session.model.elements().keys().next().unwrap();
        app.select([selection::Item::Element(element)], selection::Mode::Replace);
        let filled = |app: &mut ModelApp| app.overlay().1.tris.iter().filter(|x| x.color == theme::rgb(t.pick_selected)).count();
        let outlined = |app: &mut ModelApp| app.overlay().1.lines.iter().filter(|x| x.color == theme::rgb(t.pick_selected)).count();
        assert!(filled(&mut app) > 0 && outlined(&mut app) > 0);
        app.run("results.contour", json!({"step": "Load", "field": "von_mises"})).unwrap();
        assert!(app.plot().is_some());
        assert_eq!(filled(&mut app), 0);
        assert!(outlined(&mut app) > 0);
    }

    /// Rendered on the CPU from the front, undeformed, with Z displacement contours: the free end
    /// (lowest band) is blue, the clamped end (highest band) red.
    #[test]
    fn contours_render_with_known_colours_at_known_nodes() {
        let mut app = solved_app();
        app.run("results.contour", json!({"step": "Load", "field": "displacement_z", "bands": 6})).unwrap();
        app.run("results.deformed", json!({"show": false})).unwrap();
        app.ui.style = Style::Shaded;
        app.set_view(StandardView::Front);
        app.fit_view();
        let (w, h) = (400, 200);
        let cam = app.cam;
        let radius = app.scene().1.radius;
        let canvas = fieldcraft_render::render(app.scene().1, &cam, w, h).unwrap();
        let pixel = |p: Vec3| {
            let (x, y, _) = cam.to_screen(p, w as f64, h as f64, radius).unwrap();
            let i = (y as usize * w + x as usize) * 4;
            [canvas.rgba[i], canvas.rgba[i + 1], canvas.rgba[i + 2]]
        };
        // Cell centres on the front face (y = 0), one at each end.
        let tip = pixel(results::tests::mm([97.5, 0.0, 12.5]));
        let root = pixel(results::tests::mm([2.5, 0.0, 12.5]));
        assert!(tip[2] > tip[0] + 60, "the free end is blue: {tip:?}");
        assert!(root[0] > root[2] + 60, "the clamped end is red: {root:?}");
    }

    #[test]
    fn static_animation_updates_contours_with_one_fixed_legend() {
        let mut app = solved_app();
        app.run("results.contour", json!({"step": "Load", "field": "von_mises", "bands": 6})).unwrap();
        app.run("results.animate", json!({})).unwrap();
        app.now = 0.0;
        let zero = app.plot().unwrap();
        let cached = app.prepared.1.contour.clone().unwrap();
        assert!(zero.contour.as_ref().unwrap().values.iter().all(|v| *v == 0.0));
        app.now = results::PERIOD * 0.25;
        let half = app.plot().unwrap();
        let node = half.contour.as_ref().unwrap().max.0;
        app.probe_node(node).unwrap();
        let probe = app.probe.as_ref().unwrap();
        assert!(probe.rows.contains(&("Probe values".into(), "Solved final state".into())));
        let field = fieldcraft_engine::results::Field::VonMises;
        let solved = fieldcraft_engine::results::field_values(&app.session.model, &half.result, field, half.pick).unwrap();
        let at = half.result.nodes().binary_search(&node).unwrap();
        let expected = field.shown(&half.result, solved[at], &half.units);
        assert!(
            probe.rows.contains(&("Mises".into(), results::with_unit(results::number(expected), field.unit(&half.result, &half.units).as_deref())))
        );
        assert!((half.contour.as_ref().unwrap().max.1 - expected * 0.5).abs() < expected * 1e-12);
        app.now = results::PERIOD * 0.5;
        let full = app.plot().unwrap();
        assert!(Arc::ptr_eq(&cached, app.prepared.1.contour.as_ref().unwrap()), "reuse solved nodal values");
        let (zero_c, half_c, full_c) = (zero.contour.as_ref().unwrap(), half.contour.as_ref().unwrap(), full.contour.as_ref().unwrap());
        assert_eq!(zero_c.bands, full_c.bands);
        assert_eq!(half_c.bands, full_c.bands);
        assert_eq!(full_c.bands.min, 0.0);
        assert!(full_c.max.1 > 0.0);
        for (half, full) in half_c.values.iter().zip(&full_c.values) {
            assert!((half - full * 0.5).abs() < full.abs().max(1.0) * 1e-12);
        }
        let colors = |p: &results::Plot| {
            results::scene(p, Style::Shaded, crate::scene::Show::DEFAULT, &theme::Tokens::dark(), None)
                .tris
                .into_iter()
                .map(|t| t.color)
                .collect::<Vec<_>>()
        };
        assert_ne!(colors(&zero), colors(&full), "the rendered stress bands change too");
        app.run("results.deformed", json!({"show": false})).unwrap();
        app.now = 0.0;
        let flat_zero = app.plot().unwrap();
        app.now = results::PERIOD * 0.5;
        let flat_full = app.plot().unwrap();
        assert_eq!(flat_zero.display.tris, flat_full.display.tris);
        assert_ne!(colors(&flat_zero), colors(&flat_full), "contours animate on the undeformed mesh");
        app.run("results.animate", json!({"on": false})).unwrap();
        let stopped = app.plot().unwrap();
        assert_eq!(stopped.contour.as_ref().unwrap().values, full_c.values);
        assert!(stopped.amplitude.is_none());
    }

    #[test]
    fn heat_contours_reuse_the_plot_when_animate_has_nothing_to_change() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        app.run_script(&json!([
            {"command": "model.material.edit", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3},
                "density": 7.85e-9, "thermal": {"conductivity": 2, "specific_heat": 3}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Cold", "type": "temperature", "target": {"set": "root"}, "value": 0}},
            {"command": "model.boundary_condition.create", "params": {"name": "Hot", "type": "temperature", "target": {"set": "tip"}, "value": 100}},
            {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["Cold", "Hot"]}},
            {"command": "model.step.create", "params": {"name": "Warm", "procedure": {"type": "heat_transfer", "transient": {"end_time": 2, "increment": 1}},
                "boundary_conditions": ["Cold", "Hot"]}}
        ])).unwrap();
        for step in ["Heat", "Warm"] {
            app.run("solve.heat", json!({"step": step})).unwrap();
            for field in ["temperature", "heat_flux"] {
                app.run("results.contour", json!({"step": step, "field": field})).unwrap();
                app.run("results.animate", json!({"on": true})).unwrap();
                // A stale Deformed setting cannot make a heat-only result move either.
                for deformed in [false, true] {
                    app.session.results_view.as_mut().unwrap().deformed = deformed;
                    app.now = 0.0;
                    let first = app.plot().unwrap();
                    app.now = results::PERIOD * 0.25;
                    assert!(Arc::ptr_eq(&first, &app.plot().unwrap()), "{step}/{field}: idle playback must reuse the plot");
                }
            }
        }
        // Explicit frame selections in a heat view still invalidate the plot cache.
        app.run("results.contour", json!({"step": "Warm", "field": "temperature"})).unwrap();
        app.session.results_view.as_mut().unwrap().frame = Some(0);
        let initial = app.plot().unwrap();
        app.session.results_view.as_mut().unwrap().frame = Some(2);
        let final_frame = app.plot().unwrap();
        assert!(!Arc::ptr_eq(&initial, &final_frame));
        assert_ne!(initial.contour.as_ref().unwrap().values, final_frame.contour.as_ref().unwrap().values);
    }

    /// A solve run from the Model workspace opens Results with Study on its Results tab, the
    /// first solve and a solve again over results already shown.
    #[test]
    fn a_finished_solve_opens_results() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        for _ in 0..2 {
            app.ui.select_workspace(Workspace::Model);
            app.ui.study_tab = study::Tab::Activity;
            app.run("solve.run", json!({})).unwrap();
            assert_eq!((app.ui.workspace, study::shown_tab(&app)), (Workspace::Results, study::Tab::Results));
            assert!(app.plot().is_some());
        }
    }

    /// With results on show, the Model workspace draws the model alone: no contour, legend or
    /// Max/Min labels, and Study has no Results tab; Results draws them again.
    #[test]
    fn results_are_drawn_in_the_results_workspace_only() {
        let mut app = solved_app();
        app.run("results.contour", json!({"step": "Load", "field": "von_mises"})).unwrap();
        let ctx = egui::Context::default();
        // The window's first frames have seen the results come up (they bring Results once).
        draw(&mut app, &ctx, 1400.0, 900.0);
        for (workspace, drawn) in [(Workspace::Model, false), (Workspace::Results, true)] {
            app.ui.select_workspace(workspace);
            for _ in 0..3 {
                draw(&mut app, &ctx, 1400.0, 900.0);
            }
            assert_eq!(app.plot().is_some(), drawn, "{workspace:?}: the contour plot");
            assert_eq!(app.layout.contains_key("legend"), drawn, "{workspace:?}: the legend");
            assert_eq!(study::tabs(&app).contains(&study::Tab::Results), drawn, "{workspace:?}: Study's Results tab");
        }
    }

    #[test]
    fn probing_a_node_reads_its_values_and_stale_results_say_so() {
        let mut app = solved_app();
        app.run("results.deformed", json!({"step": "Load"})).unwrap();
        // The window has framed its document, as it does on its first frame.
        app.model_changed();
        let tip = node_at(&app, [100.0, 0.0, 0.0]);
        app.probe_node(tip).unwrap();
        let probe = app.probe.clone().unwrap();
        assert_eq!((probe.node, probe.step.as_str()), (tip, "Load"));
        assert!(probe.lines.iter().any(|l| l.starts_with("U ")) && probe.lines.iter().any(|l| l.starts_with("Mises")), "{probe:?}");
        // Units, and round-off shown as 0 (#329).
        assert!(probe.lines.iter().any(|l| l.starts_with("U [mm] ")) && probe.lines.iter().any(|l| l.ends_with(" MPa")), "{probe:?}");
        // Other display units read the probe again in them.
        app.run("model.units", json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let si = app.probe.clone().unwrap();
        assert!(si.node == tip && si.lines.iter().any(|l| l.starts_with("U [m] ")) && si.lines.iter().any(|l| l.ends_with(" Pa")), "{si:?}");
        app.run("model.units", json!({"system": "mm-t-s-N-MPa"})).unwrap();
        assert_eq!(app.probe.as_ref().map(|p| &p.lines), Some(&probe.lines), "and back");
        // A root node carries a reaction.
        app.probe_node(node_at(&app, [0.0, 0.0, 0.0])).unwrap();
        assert!(app.probe.as_ref().unwrap().lines.iter().any(|l| l.starts_with("RF ")));
        // The plot under a click: a ray onto the tip's end face picks a node there.
        let plot = app.plot().unwrap();
        let (node, _) = plot.display.pick(results::tests::mm([1000.0, 0.5, 0.5]), Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        assert_eq!(app.session.model.node(node).unwrap().xyz[0], 0.1);
        // An edit leaves the plot shown but stale; probing it is refused.
        app.run(
            "model.material.edit",
            json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.33}, "density": 2.7e-9}),
        )
        .unwrap();
        // The edit turned to Model; back in Results the plot shows, stale.
        app.ui.select_workspace(Workspace::Results);
        assert!(app.plot().is_some_and(|p| p.stale));
        let e = app.probe_node(tip).unwrap_err();
        assert!(e.contains("stale") && app.probe.is_none(), "{e}");
    }

    #[test]
    fn explicit_frames_are_drawn_and_animated() {
        let mut app = ModelApp::new(Session::default());
        app.run_script(&fieldcraft_engine::sample::impact_mesh()).unwrap();
        app.run("solve.explicit", json!({})).unwrap();
        // The last frame at true scale: the bar has moved back off the wall's side (x < 0 is
        // the wall, so nothing passes it) and carries stress contours.
        let last = app.plot().unwrap();
        assert_eq!(last.frame().map(|(k, _, n)| (k, n)), Some((10, 11)));
        assert!(last.contour.as_ref().is_some_and(|c| c.field == fieldcraft_engine::results::Field::VonMises));
        assert!(last.display.bounds.min.x > -1e-9, "{:?}", last.display.bounds);
        // Frame 0 is the undeformed bar at rest on its initial velocity.
        app.run("results.frame", json!({"frame": 0})).unwrap();
        let first = app.plot().unwrap();
        assert_eq!(first.display.tris, app.display().tris);
        // Animated, the frames run through once per cycle.
        app.run("results.animate", json!({})).unwrap();
        app.now = results::PERIOD * 0.5;
        let animated = app.plot().unwrap();
        assert_eq!(animated.pick.frame, Some(5));
        assert!(animated.amplitude.is_none(), "saved frames are not proportionally scaled");
        let expected = fieldcraft_engine::results::field_values(
            &app.session.model,
            &animated.result,
            fieldcraft_engine::results::Field::VonMises,
            animated.pick,
        )
        .unwrap()
        .into_iter()
        .map(|v| fieldcraft_engine::results::Field::VonMises.shown(&animated.result, v, &animated.units))
        .collect::<Vec<_>>();
        assert_eq!(animated.contour.as_ref().unwrap().values, expected);
        let image = app.capture(capture::CaptureSize { width: 1200.0, height: 800.0, scale: 1.0 }).unwrap();
        assert_eq!(image.resolution(), [1200, 800]);
        // Probing reads the frame drawn.
        app.run("results.animate", json!({"on": false})).unwrap();
        app.run("results.frame", json!({"frame": 4})).unwrap();
        app.probe_node(node_at(&app, [100.0, 0.0, 0.0])).unwrap();
        let probe = app.probe.clone().unwrap();
        assert_eq!(probe.frame, Some(4));
        assert!(probe.lines.iter().any(|l| l.starts_with("U ")), "{probe:?}");
    }

    #[test]
    fn the_capture_shows_the_legend_and_panel_over_the_plot() {
        let mut app = solved_app();
        app.run("results.deformed", json!({"step": "Load"})).unwrap();
        let image = app.capture(capture::CaptureSize { width: 1200.0, height: 800.0, scale: 1.0 }).unwrap();
        let t = theme::Tokens::dark();
        // The legend's top swatch (the highest band, red) is drawn left of the middle.
        let red = t.contour[4];
        let near = |c: egui::Color32, d: egui::Color32| {
            (i32::from(c.r()) - i32::from(d.r())).abs() < 30
                && (i32::from(c.g()) - i32::from(d.g())).abs() < 40
                && (i32::from(c.b()) - i32::from(d.b())).abs() < 30
        };
        let found = (0..600).any(|x| (150..400).any(|y| near(image.pixels()[y * 1200 + x], red)));
        assert!(found, "a red legend swatch");
    }

    /// The start page hides the workspace, so the workspace's keys do nothing while it is up
    /// (review of S1): Esc goes Back without clearing the hidden selection, Delete asks about
    /// nothing, undo leaves the model, S opens no command search. Frames run `logic` before `ui`
    /// as the window does.
    #[test]
    fn the_start_page_leaves_the_hidden_workspace_alone() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        let ctx = egui::Context::default();
        let key = |key| egui::Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::NONE };
        let draw = |app: &mut ModelApp, events: Vec<egui::Event>| {
            let raw = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))),
                events,
                ..Default::default()
            };
            let mut out = ctx.run_ui(raw, |ui| {
                app.logic(&ui.ctx().clone());
                app.ui(ui);
            });
            out.textures_delta.clear();
        };
        app.select([selection::Item::Node(1)], selection::Mode::Replace);
        let step = app.session.model.steps().first().map(|s| s.name.clone()).expect("the sample's step");
        app.select_definition(Some((browser::Def::Step, step)));
        app.run("model.reference_point.create", serde_json::json!({"name": "RP", "xyz": [0, 0, 0]})).unwrap();
        let journal = app.session.journal.len();
        app.open_start();
        for _ in 0..2 {
            draw(&mut app, vec![]);
        }
        let ctrl_z = egui::Event::Key { key: egui::Key::Z, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::COMMAND };
        for event in [key(egui::Key::Delete), key(egui::Key::S), ctrl_z] {
            draw(&mut app, vec![event]);
            draw(&mut app, vec![]);
        }
        assert!(app.start_shown(), "the page stays up");
        assert!(app.prompt.is_none(), "Delete asks about nothing hidden");
        assert!(!app.ui.palette, "S opens no command search");
        assert_eq!(app.session.journal.len(), journal, "undo leaves the hidden model");
        draw(&mut app, vec![key(egui::Key::Escape)]);
        draw(&mut app, vec![]);
        assert!(!app.start_shown(), "one Esc goes Back");
        assert!(!app.pick.selection.is_empty(), "the hidden selection is still there");
    }

    /// The results probe closes: Esc, a click on its close button and Clear selection close it,
    /// as they clear a selection; a click on the model probes again. A probe of another step is
    /// not drawn, so Esc leaves it and cancels an open form instead.
    #[test]
    fn the_probe_closes() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        app.run("solve.run", json!({})).unwrap();
        app.run("results.contour", json!({"step": "Load", "field": "von_mises"})).unwrap();
        let ctx = egui::Context::default();
        let draw = |app: &mut ModelApp, events: Vec<egui::Event>| {
            let raw = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))),
                events,
                ..Default::default()
            };
            let mut out = ctx.run_ui(raw, |ui| {
                app.logic(&ui.ctx().clone());
                app.ui(ui);
            });
            out.textures_delta.clear();
        };
        let click = |app: &mut ModelApp, at: egui::Pos2| {
            let press =
                |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: egui::Modifiers::NONE };
            draw(app, vec![egui::Event::PointerMoved(at)]);
            draw(app, vec![press(true)]);
            draw(app, vec![press(false)]);
            draw(app, vec![]);
        };
        for _ in 0..3 {
            draw(&mut app, vec![]);
        }
        assert!(app.plot().is_some(), "results are shown");
        let tip = node_at(&app, [100.0, 0.0, 0.0]);
        // Esc closes it, with nothing selected.
        app.probe_node(tip).unwrap();
        draw(&mut app, vec![]);
        assert!(app.pick.selection.is_empty());
        draw(
            &mut app,
            vec![egui::Event::Key { key: egui::Key::Escape, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::NONE }],
        );
        assert!(app.probe.is_none(), "Esc closes the probe");
        // Its close button closes it.
        app.probe_node(tip).unwrap();
        draw(&mut app, vec![]);
        draw(&mut app, vec![]);
        let close = region(&app, "probe:close");
        assert!(region(&app, "viewport").contains_rect(close), "{close:?}");
        click(&mut app, close.center());
        assert!(app.probe.is_none(), "the close button closes the probe");
        // Clear selection closes it, and the selection with it.
        app.probe_node(tip).unwrap();
        app.select([selection::Item::Node(tip)], selection::Mode::Replace);
        app.clear_picks();
        assert!(app.probe.is_none() && app.pick.selection.is_empty());
        assert_eq!(app.status.as_ref().map(|s| s.text.as_str()), Some("Selection cleared, probe closed"));
        // A probe of another step is hidden: Esc cancels the open form, not the probe.
        app.probe_node(tip).unwrap();
        app.run("results.deformed", json!({"step": "Modes"})).unwrap();
        assert!(app.shown_probe().is_none(), "the Load probe is not drawn on Modes");
        app.open_form("model.reference_point.create", json!({}));
        draw(&mut app, vec![]);
        assert!(app.dialog.is_some(), "a form is open");
        draw(
            &mut app,
            vec![egui::Event::Key { key: egui::Key::Escape, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::NONE }],
        );
        draw(&mut app, vec![]);
        assert!(app.dialog.is_none(), "Esc cancels the form");
        assert!(app.probe.is_some(), "and leaves the hidden probe");
    }

    fn region(app: &ModelApp, name: &str) -> egui::Rect {
        app.layout.get(name).copied().unwrap_or_else(|| panic!("no {name} in {:?}", app.layout.keys()))
    }

    /// The family layout: title bar, ribbon, browser left, viewport and the History card at the
    /// bottom; the context cards over the viewport's right only while there is context.
    #[test]
    fn the_window_is_laid_out_like_the_other_crafts() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        let size = capture::CaptureSize { width: 1400.0, height: 900.0, scale: 1.0 };
        // `layout` is the live window's; a capture leaves it, so draw a frame of the UI directly.
        let frame = |app: &mut ModelApp| {
            let ctx = egui::Context::default();
            for _ in 0..2 {
                let raw = egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(size.width, size.height))),
                    ..Default::default()
                };
                let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
                out.textures_delta.clear();
            }
        };
        frame(&mut app);
        let (bar, ribbon, browser, view) = (region(&app, "app_bar"), region(&app, "ribbon"), region(&app, "browser"), region(&app, "viewport"));
        let timeline = region(&app, "timeline");
        assert_eq!((bar.top(), bar.height()), (0.0, appbar::HEIGHT));
        assert!((ribbon.top() - bar.bottom()).abs() < 1.0 && (ribbon.height() - toolbar::height()).abs() < 1.0, "{ribbon:?}");
        // The browser is a card over the viewport's top left; the viewport fills the window below
        // the app bar (the status bar is off), under the ribbon's cards and History too.
        assert!(browser.left() < 8.0 && (browser.width() - browser::WIDTH).abs() < 0.5, "{browser:?}");
        assert!(
            view.contains_rect(browser) && view.left() <= 0.5 && view.top() <= ribbon.top() + 1.0 && view.bottom() >= 900.0 - 1.0,
            "{view:?} {browser:?} {ribbon:?}"
        );
        assert!((timeline.bottom() - (900.0 - solidcraft_ui_kit::SHELL_GAP)).abs() < 1.0 && view.contains_rect(timeline), "{timeline:?}");
        assert!((view.right() - 1400.0).abs() < 1.0, "no context: the viewport reaches the right edge");
        assert!(!app.layout.contains_key("context"));
        for chrome in ["nav_bar", "axis_view", "workspace_switcher", "document_tab", "app_bar:report"] {
            let r = region(&app, chrome);
            assert!(r.is_positive(), "{chrome}");
        }
        assert!(view.contains_rect(region(&app, "nav_bar")) && view.contains_rect(region(&app, "axis_view")));
        // A form takes the browser's place in the left column; the viewport keeps the width.
        app.start("model.material.create").unwrap();
        frame(&mut app);
        let context = region(&app, "context:form");
        assert!(!app.layout.contains_key("browser"), "the browser gives the form its place");
        assert!(
            (context.left() - browser.left()).abs() < 1.0 && (context.width() - context::FORM_WIDTH).abs() < 1.0 && view.contains_rect(context),
            "{context:?} at {browser:?}"
        );
        assert!((region(&app, "viewport").right() - 1400.0).abs() < 1.0);
        // The search and a drop-down are drawn when their state says so.
        app.dialog = None;
        app.ui.palette = true;
        app.ui.menu = Some("mesh/Volume".into());
        app.ui.select_tab(Tab::Mesh);
        frame(&mut app);
        assert!(app.layout.contains_key("palette") && app.layout.contains_key("toolbar_dropdown"), "{:?}", app.layout.keys());
        assert_eq!(app.ui.workspace, Workspace::Mesh);
    }

    /// A click on the ribbon's closed search field opens the search from the next frame, so the
    /// kit's one search editor is never drawn in the ribbon and in the popup in the same frame: on
    /// two layers in one frame egui stops a debug build ("Widget … changed layer_id during the
    /// frame"). The test profile has no debug assertions, so the frame order is checked instead.
    #[test]
    fn the_search_opens_the_frame_after_its_field_is_clicked() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        let draw = |app: &mut ModelApp, events: Vec<egui::Event>| {
            let raw = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1400.0, 900.0))),
                events,
                ..Default::default()
            };
            let mut out = ctx.run_ui(raw, |ui| {
                app.logic(&ui.ctx().clone());
                app.ui(ui);
            });
            out.textures_delta.clear();
            out.viewport_output.get(&egui::ViewportId::ROOT).map(|v| v.repaint_delay)
        };
        draw(&mut app, vec![]);
        draw(&mut app, vec![]);
        let at = region(&app, "ribbon:search").center();
        let press = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: egui::Modifiers::NONE };
        draw(&mut app, vec![egui::Event::PointerMoved(at)]);
        draw(&mut app, vec![press(true)]);
        // The click lands in this frame, after the ribbon has drawn its closed field.
        let delay = draw(&mut app, vec![press(false)]);
        assert!(!app.ui.palette && !app.layout.contains_key("palette"), "the search opened in the frame of the click");
        assert_eq!(delay, Some(std::time::Duration::ZERO), "the next frame is asked for at once");
        draw(&mut app, vec![]);
        assert!(app.ui.palette && app.layout.contains_key("palette"), "the next frame opens the search: {:?}", app.layout.keys());
        // Drawn once from then on: the ribbon leaves its field to the open search.
        draw(&mut app, vec![]);
        assert!(app.ui.palette, "the search stays open");
    }

    /// No entry is lost: on every tab, at a wide and a narrow window, every catalogue entry is a
    /// button, a collapsed panel or a » panel, and a row of its panel's drop-down once it is open.
    #[test]
    fn every_catalogue_entry_is_reachable_from_its_tab() {
        for width in [1400.0, 960.0] {
            for tab in Tab::ALL {
                let mut app = ModelApp::new(Session::default());
                app.ui.select_tab(tab);
                let ctx = egui::Context::default();
                let run = |app: &mut ModelApp| {
                    let raw = egui::RawInput {
                        screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(width, 800.0))),
                        ..Default::default()
                    };
                    let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
                    out.textures_delta.clear();
                };
                run(&mut app);
                for c in catalogue::tab_entries(tab) {
                    assert!(app.toolbar_rects.iter().any(|(id, ..)| *id == c.id), "{width}: {} is not on the {tab:?} tab", c.id);
                }
                for p in catalogue::panels(tab) {
                    let Some(panel) = p.first().map(|c| c.panel) else { continue };
                    let collapsed_or_more = app.toolbar_rects.iter().any(|(id, _, f)| *id == p[0].id && matches!(f, toolbar::Fit::More));
                    if collapsed_or_more {
                        continue;
                    }
                    app.ui.menu = Some(toolbar::panel_key(tab, panel));
                    run(&mut app);
                    run(&mut app);
                    for c in p {
                        let row = app.toolbar_rects.iter().any(|(id, r, f)| *id == c.id && *f == toolbar::Fit::Menu && r.is_positive());
                        assert!(row, "{width}: {} has no row in the {panel} drop-down", c.id);
                    }
                    app.ui.menu = None;
                }
            }
        }
    }

    /// A set selected in the browser loses its highlight with a plain click in the view, on
    /// nothing or on something else, and with Esc's clear; Shift clicks and an open form keep it.
    #[test]
    fn a_click_in_the_view_deselects_the_browser_set() {
        let mut app = ModelApp::new(Session::default());
        let corners = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]];
        app.run("mesh.block", json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2], "faces": {"4": "tip"}})).unwrap();
        app.run("model.set.create", json!({"name": "Tip", "geometry": [{"body": "Bar", "face": "tip"}]})).unwrap();
        app.viewport.rect = Some(egui::Rect::from_min_size(egui::pos2(100.0, 50.0), egui::vec2(800.0, 600.0)));
        app.set_view(StandardView::Right);
        app.fit_view();
        let on = viewport::to_screen(&app, results::tests::mm([10.0, 5.5, 4.5])).unwrap();
        let beside = egui::pos2(105.0, 55.0);
        let drawn = |app: &mut ModelApp| {
            let s = app.overlay().1;
            !(s.tris.is_empty() && s.lines.is_empty())
        };
        let tip = || Some((browser::Def::Set, "Tip".to_string()));
        app.select_definition(tip());
        assert!(drawn(&mut app), "the set is highlighted");
        app.select_at(beside, selection::Mode::Add);
        assert_eq!(app.selected, tip(), "a Shift click on nothing changes nothing");
        assert_eq!(app.select_at(beside, selection::Mode::Replace), None);
        assert!(app.selected.is_none() && !drawn(&mut app), "a click on nothing clears the highlight");
        app.select_definition(tip());
        assert!(app.select_at(on, selection::Mode::Replace).is_some());
        assert!(app.selected.is_none() && !app.pick.selection.is_empty(), "a pick replaces the set");
        app.select_definition(tip());
        app.clear_picks();
        assert!(app.selected.is_none() && !drawn(&mut app));
        app.select_definition(tip());
        app.start("model.load.create").unwrap();
        app.select_at(beside, selection::Mode::Replace);
        assert_eq!(app.selected, tip(), "an open form keeps it");
    }

    /// A face picked by name stays selected through a remesh and highlights the new mesh's faces;
    /// the set made from it resolves on the new mesh.
    #[test]
    fn a_geometry_pick_survives_a_remesh() {
        let block = |n: u32| {
            let corners = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]];
            json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [n, n, n], "faces": {"4": "tip"}})
        };
        let mut app = ModelApp::new(Session::default());
        app.run("mesh.block", block(2)).unwrap();
        app.viewport.rect = Some(egui::Rect::from_min_size(egui::pos2(100.0, 50.0), egui::vec2(800.0, 600.0)));
        app.set_view(StandardView::Right);
        app.fit_view();
        let at = viewport::to_screen(&app, results::tests::mm([10.0, 5.5, 4.5])).unwrap();
        let tip = selection::Item::Geometry(fieldcraft_model::GeometryRef::face("Bar", "tip").unwrap());
        assert_eq!(app.select_at(at, selection::Mode::Replace), Some(tip.clone()));
        assert_eq!(app.overlay().1.tris.len(), 2 * 2 * 2);
        // A click beside the model clears the selection; a Shift click adds back.
        assert_eq!(app.select_at(egui::pos2(105.0, 55.0), selection::Mode::Replace), None);
        assert!(app.pick.selection.is_empty());
        app.select_at(at, selection::Mode::Add);
        // Remeshed finer: the tip is still selected and highlights the new faces.
        app.run("edit.undo", json!({})).unwrap();
        app.run("mesh.block", block(4)).unwrap();
        app.logic(&egui::Context::default());
        assert_eq!(app.pick.selection.items().iter().collect::<Vec<_>>(), vec![&tip]);
        assert_eq!(app.overlay().1.tris.len(), 4 * 4 * 2);
        app.create_set_from_selection().unwrap();
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("model.set.create"));
        app.run_dialog().unwrap();
        assert_eq!(app.session.model.resolve_set("Set-1").unwrap().faces.len(), 16);
        // Mesh labels that are gone leave the selection.
        app.select([selection::Item::Node(1), selection::Item::Element(9999)], selection::Mode::Replace);
        app.run("mesh.node.add", json!({"label": 100_000, "xyz": [50, 50, 50]})).unwrap();
        app.logic(&egui::Context::default());
        assert_eq!(app.pick.selection.items().iter().collect::<Vec<_>>(), vec![&selection::Item::Node(1)]);
    }

    /// A job builds the display data of the session it brings on its worker (the model drawn,
    /// a new design tessellated), and the window adopts it as it is: the same as building it in a
    /// frame, which a large part would stall (#552). A change before it is drawn drops it.
    #[test]
    fn a_job_brings_its_display_data() {
        let mut app = ModelApp::new(Session::default());
        app.open_sample("ibeam");
        app.wait_loaded();
        assert!(app.prebuilt.is_some(), "built with the session");
        let adopted = app.display().clone();
        assert!(app.prebuilt.is_none() && !app.bodies.1.is_empty());
        let mut framed = ModelApp::new(app.session.clone());
        assert_eq!(&adopted, framed.display(), "the same as built in a frame");
        assert_eq!(app.bodies.1, framed.bodies.1);
        // A job on the same design (a solve, a mesher) does not tessellate it again.
        assert!(Prebuilt::of(&app.session, &app.bodies.0).bodies.is_none());
        assert!(Prebuilt::of(&app.session, &None).bodies.is_some_and(|(b, _)| b == app.bodies.1));
        app.open_sample("ibeam");
        app.wait_loaded();
        app.run("mesh.node.add", json!({"label": 900000, "xyz": [0, 0, 0]})).unwrap();
        assert!(app.prebuilt.is_none(), "the model changed after the job");
        assert!(app.display().nodes.len() > adopted.nodes.len());
    }

    /// Sampling a path in the background only reads the model: the window keeps its session and
    /// its display (no session copy replaces it, nothing is rebuilt) and takes just the plot.
    #[test]
    fn a_path_job_keeps_the_session() {
        let mut session = Session::default();
        session.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        session.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let mut app = ModelApp::new(session);
        app.open_path_plot();
        app.path_editor.as_mut().unwrap().points = vec![[0.02, 0.005, 0.02], [0.08, 0.005, 0.02]];
        let _ = app.display();
        let revision = app.revision;
        let journal = app.session.journal.len();
        app.sample_path().unwrap();
        app.wait_loaded();
        assert_eq!(app.revision, revision, "the model did not change");
        assert_eq!(app.session.journal.len(), journal);
        let plot = app.session.path_plot.clone().unwrap();
        assert!(plot.current(&app.session));
        assert_eq!(plot.values.len(), 101);
        assert!(plot.values.iter().all(Option::is_some));
    }

    #[test]
    fn graphics_device_errors_reach_the_status_bar() {
        let mut app = ModelApp::new(Session::default());
        if let Ok(mut e) = app.viewport.gpu_errors.lock() {
            *e = Some("Out of Memory".into());
        }
        app.show_gpu_errors();
        assert_eq!(app.status, Some(Status { text: "Graphics: Out of Memory".into(), error: true, warning: false, feed: None, at: app.now }));
        assert!(app.viewport.gpu_errors.lock().unwrap().is_none(), "each error is shown once");
    }

    #[test]
    fn a_lost_graphics_device_is_told_to_the_host_once() {
        let mut app = ModelApp::new(Session::default());
        assert_eq!(app.take_graphics_loss(), None);
        *app.viewport.gpu_lost.lock().unwrap() = Some("the graphics device was lost".into());
        assert_eq!(app.take_graphics_loss().as_deref(), Some("the graphics device was lost"));
        assert_eq!(app.status.as_ref().map(|s| (s.text.as_str(), s.error)), Some(("Graphics: the graphics device was lost", true)));
        app.set_status("Saved", false);
        assert_eq!(app.graphics_lost.as_deref(), Some("the graphics device was lost"), "a later status does not hide it");
        assert_eq!(app.take_graphics_loss(), None);
    }

    /// An orbit pivots on the model point under the press (the pick ray's first hit, on the
    /// face toward the eye) and keeps it still on screen; from empty space it pivots on the
    /// centre of what is drawn (#262).
    #[test]
    fn orbit_pivots_on_the_point_under_the_cursor_or_the_drawn_centre() {
        let corners = [[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]];
        let mut app = ModelApp::new(Session::default());
        app.run("mesh.block", json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})).unwrap();
        app.viewport.rect = Some(egui::Rect::from_min_size(egui::pos2(100.0, 50.0), egui::vec2(800.0, 600.0)));
        app.set_view(StandardView::Right);
        app.fit_view();
        // The right view looks along −X: the face under the cursor is x = 10.
        let on = results::tests::mm([10.0, 7.0, 3.0]);
        let at = viewport::to_screen(&app, on).unwrap();
        let pivot = app.surface_point(at).unwrap();
        assert!(pivot.dist(on) < 1e-9, "{pivot:?}");
        app.cam.orbit_about(pivot, 60.0, -30.0);
        let after = viewport::to_screen(&app, pivot).unwrap();
        assert!((after - at).length() < 1e-3, "{at:?} -> {after:?}");
        // Empty space: the centre of the drawn bounds.
        let pivot = app.drawn_centre();
        assert!(pivot.dist(results::tests::mm([5.0, 5.0, 5.0])) < 1e-9, "{pivot:?}");
        assert!(app.surface_point(egui::pos2(105.0, 55.0)).is_none());
        // Nothing drawn: the target.
        let mut empty = ModelApp::new(Session::default());
        empty.cam.target = Vec3::new(1.0, 2.0, 3.0);
        assert_eq!(empty.drawn_centre(), Vec3::new(1.0, 2.0, 3.0));
    }

    #[test]
    fn with_services_restores_closed_browser_and_history_visibility() {
        let dir = std::env::temp_dir().join(format!("fc-panel-vis-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("prefs.json");
        let services = || files::Services { prefs: Some(files::PrefsStore::file(file.clone())), ..Default::default() };

        let mut app = ModelApp::new(Session::default()).with_services(services());
        app.ui.show_tree = false;
        app.ui.show_timeline = false;
        app.with_panels(|_, panels| {
            panels.set_panel_visible(panels::PANEL_BROWSER, false).unwrap();
            panels.set_panel_visible(panels::PANEL_HISTORY, false).unwrap();
        });
        app.save_prefs();

        let mut reloaded = ModelApp::new(Session::default()).with_services(services());
        assert!(!reloaded.ui.show_tree);
        assert!(!reloaded.ui.show_timeline);

        let ctx = egui::Context::default();
        for _ in 0..2 {
            let raw =
                egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))), ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| reloaded.ui(ui));
            out.textures_delta.clear();
        }
        assert!(!reloaded.ui.show_tree);
        assert!(!reloaded.ui.show_timeline);
        assert!(!reloaded.panels.as_ref().unwrap().is_open(panels::PANEL_BROWSER));
        assert!(!reloaded.panels.as_ref().unwrap().is_open(panels::PANEL_HISTORY));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn save_prefs_keeps_dirty_and_retries_after_failure_and_acks_budget_omission() {
        use std::cell::RefCell;
        use std::rc::Rc;

        let fail = Rc::new(RefCell::new(true));
        let writes = Rc::new(RefCell::new(Vec::<Vec<u8>>::new()));
        let fail_save = fail.clone();
        let writes_save = writes.clone();
        let store = files::PrefsStore {
            load: Box::new(|| None),
            save: Box::new(move |bytes| {
                if *fail_save.borrow() {
                    return Err("disk full".into());
                }
                writes_save.borrow_mut().push(bytes.to_vec());
                Ok(())
            }),
        };

        let mut app = ModelApp::new(Session::default()).with_services(files::Services { prefs: Some(store), ..Default::default() });
        app.ui.reverse_zoom = true;
        app.with_panels(|_, panels| {
            panels.set_browser_width(320.0).unwrap();
        });
        assert!(app.panels.as_ref().unwrap().is_dirty());

        let t0 = web_time::Instant::now();
        app.save_prefs_at(t0);
        assert!(app.panels.as_ref().unwrap().is_dirty(), "dirty flag retained on failed write");
        assert!(!app.prefs.reverse_zoom, "in-memory prefs unchanged on failed write");
        assert!(writes.borrow().is_empty());

        // Store recovers, but backoff window has not elapsed yet: write is skipped.
        *fail.borrow_mut() = false;
        app.save_prefs_at(t0 + web_time::Duration::from_millis(50));
        assert!(app.panels.as_ref().unwrap().is_dirty());
        assert!(writes.borrow().is_empty());

        // Once backoff elapses, retry persists both UI and panel layout and clears dirty.
        app.save_prefs_at(t0 + web_time::Duration::from_millis(150));
        assert!(!app.panels.as_ref().unwrap().is_dirty());
        assert!(app.prefs.reverse_zoom);
        assert!(app.prefs.panel_layout.is_some());
        assert_eq!(writes.borrow().len(), 1);

        // Oversized payload triggers SavedWithoutLayout, clears dirty, and does not loop.
        let huge = format!("\"{}\"", "a".repeat(66_000));
        app.prefs.panel_layout = Some(files::RawJson::from_json_string(huge).unwrap());
        app.ui.status_bar = true;
        app.save_prefs_at(t0 + web_time::Duration::from_millis(200));
        assert_eq!(writes.borrow().len(), 2);
        assert!(app.prefs.status_bar);
        assert_eq!(app.prefs.panel_layout, None);
        assert!(!app.panels.as_ref().unwrap().is_dirty());

        app.save_prefs_at(t0 + web_time::Duration::from_millis(250));
        assert_eq!(writes.borrow().len(), 2, "no repeated write after budget omission");
    }
}
