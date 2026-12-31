//! The navigation bar, and the mouse navigation presets: which mouse button, with which keys
//! held, orbits, pans or zooms.
//!
//! The bar holds SolidCraft's default slots where FieldCraft has them (SolidCraft's
//! `crates/ui-egui/src/navigation_slots.rs` `default_bar` and `navigation_bar_view.rs`; MIT OR
//! Apache-2.0, see ATTRIBUTION.md): orbit, pan and zoom; fit and home; the visual style and the
//! display menu, which ends the bar. The kit paints the bar and its slots
//! (`solidcraft_ui_kit::nav_bar`); the display menu is FieldCraft's own (its switches and slider
//! are more than the kit's slot menus hold).
//!
//! The presets after FieldCraft's own are SolidCraft's, all fourteen, with their bindings, chords
//! and what choosing one sets (`crates/ui-egui/src/prefs.rs`: `NavPreset`, `NAV_PRESETS`,
//! `choose_nav_preset`, `nav_mode`, `nav_chord`; MIT OR Apache-2.0), see ATTRIBUTION.md. In every
//! preset a left drag the preset does not bind does what the navigation bar's mode says (orbit
//! by default), and a Ctrl (Cmd) + left drag that starts on empty space orbits, unless the
//! preset binds Ctrl + left itself (SolidCraft #471).
//!
//! [`NavSettings`] holds the rest of SolidCraft's Navigation preferences that FieldCraft's view
//! puts into effect (orbit around, orbit style, the free-orbit and roll keys, each button's own
//! drag, the wheel and the trackpad), under SolidCraft's names and saved values. It and the preset
//! table stand in for the UI kit's navigation model until FieldCraft's SolidCraft pin carries it
//! (SolidCraft #19540): then both go, and the kit's `NavigationSettings` takes their place.

use std::collections::BTreeMap;

use egui::{Rect, pos2, vec2};
use serde::{Deserialize, Serialize};
use solidcraft_ui_kit::{self as kit, BackingTooltipExt as _};

use crate::{BarMode, ModelApp, NavMode, Style};

/// The bar's slots: (key, kind, name, tooltip, shortcut), in SolidCraft's default bar's order
/// where FieldCraft has the slot (it has no look-at-a-face, between fit and home).
const BAR: [(&str, kit::NavigationKind, &str, &str, Option<&str>); 10] = [
    ("select", kit::NavigationKind::Tool, "Select", "Select: a click picks, a left drag draws a box (middle drag orbits)", None),
    ("orbit", kit::NavigationKind::Tool, "Orbit", "Orbit: left drag turns the view", None),
    ("pan", kit::NavigationKind::Tool, "Pan", "Pan: left drag moves the view (or right or middle drag)", None),
    ("zoom", kit::NavigationKind::Tool, "Zoom", "Zoom: left drag up and down (or the wheel)", None),
    ("separator", kit::NavigationKind::Separator, "", "", None),
    ("fit", kit::NavigationKind::Action, "Fit", "Fit the model (or a double click)", Some("F")),
    ("home", kit::NavigationKind::Action, "Home view", "Home view", None),
    ("separator", kit::NavigationKind::Separator, "", "", None),
    ("visual_style", kit::NavigationKind::Menu, "Visual style", "Visual style", None),
    ("display", kit::NavigationKind::Menu, "Display", "Display: what the view shows, the projection, the panels and the mouse", None),
];

/// A slot's icon (SolidCraft's artwork): the visual style's is the current style's, as
/// SolidCraft's `navigation_slots::visual_style_icon`.
fn icon(key: &str, style: Style) -> &'static str {
    match key {
        "select" => "ui.select",
        "orbit" => "ui.orbit",
        "pan" => "ui.pan",
        "zoom" => "ui.zoom",
        "fit" => "ui.fit",
        "home" => "ui.home",
        "visual_style" => style_icon(style),
        "display" => "display",
        _ => "",
    }
}

/// Each visual style's icon: SolidCraft's for the same style.
fn style_icon(style: Style) -> &'static str {
    match style {
        Style::ShadedEdges => "ui.style",
        Style::Shaded => "style_shaded",
        Style::Wireframe => "style_wireframe",
    }
}

/// Where a slot is published in the window's layout (`ui.inspect`'s `layout`).
fn region(key: &str) -> Option<&'static str> {
    Some(match key {
        "select" => "nav_bar:select",
        "orbit" => "nav_bar:orbit",
        "pan" => "nav_bar:pan",
        "zoom" => "nav_bar:zoom",
        "fit" => "nav_bar:fit",
        "home" => "nav_bar:home",
        "visual_style" => "nav_bar:visual_style",
        "display" => "nav_bar:display",
        _ => return None,
    })
}

/// The menu key ([`crate::UiState::menu`]) a menu slot opens.
fn menu_key(key: &str) -> Option<&'static str> {
    match key {
        "visual_style" => Some("visual_style"),
        "display" => Some("view"),
        _ => None,
    }
}

/// How wide a slot of `kind` is on the bar.
fn slot_width(kind: kit::NavigationKind) -> f32 {
    let m = kit::NavigationMetrics::for_size(kit::NavigationSize::Regular);
    match kind {
        kit::NavigationKind::Separator => kit::NAV_SEPARATOR,
        kit::NavigationKind::Menu => m.icon + kit::NAV_MENU_LEFT + kit::NAV_MENU_RIGHT + kit::NAV_CHEVRON + kit::NAV_MENU_GAP,
        _ => m.button,
    }
}

/// The bar's rect: bottom centre of the viewport `view`, which the cards float over, moved only as
/// far as it must to keep to `content`, the part of the view clear of them
/// ([`crate::viewport::beside_card`]): its sides [`kit::NAV_EDGE`] inside, its bottom
/// [`kit::NAV_BOTTOM`] above. SolidCraft measures the kit's centred row on the whole view
/// (`navigation_bar_view::measured`, `nav_bar_layout::measure`) and places it at the nearest
/// spot clear of the panels.
pub(crate) fn bar_rect(view: Rect, content: Rect) -> Rect {
    let m = kit::NavigationMetrics::for_size(kit::NavigationSize::Regular);
    let inner = BAR.iter().map(|s| slot_width(s.1)).sum::<f32>() + kit::NAV_GAP * (BAR.len() - 1) as f32;
    let width = inner + 2.0 * (kit::NAV_BORDER + kit::NAV_PADDING);
    let left = kit::within(view.center().x - width / 2.0, content.left() + kit::NAV_EDGE, content.right() - kit::NAV_EDGE - width);
    Rect::from_min_size(pos2(left, content.bottom() - m.height() - kit::NAV_BOTTOM), vec2(width, m.height()))
}

/// The navigation bar at the bottom centre of the viewport, in the part of it clear of the cards
/// (`rect`, [`bar_rect`]), and its two menus.
pub(crate) fn bar(app: &mut ModelApp, ui: &mut egui::Ui, rect: Rect) {
    let bar = bar_rect(app.viewport.rect.unwrap_or(rect), rect);
    if !rect.contains_rect(bar) {
        return;
    }
    app.place("nav_bar", bar);
    let m = kit::NavigationMetrics::for_size(kit::NavigationSize::Regular);
    let mut x = bar.left() + kit::NAV_BORDER + kit::NAV_PADDING;
    let slots: Vec<kit::nav_bar::SlotView> = BAR
        .iter()
        .enumerate()
        .map(|(index, &(key, kind, name, tip, shortcut))| {
            let rect = Rect::from_min_size(pos2(x, bar.top() + kit::NAV_BORDER + kit::NAV_PADDING), vec2(slot_width(kind), m.button));
            x = rect.right() + kit::NAV_GAP;
            let selected = match key {
                "select" => app.nav == BarMode::Select,
                "orbit" => app.nav == BarMode::Orbit,
                "pan" => app.nav == BarMode::Pan,
                "zoom" => app.nav == BarMode::Zoom,
                _ => menu_key(key).is_some_and(|k| app.ui.menu.as_deref() == Some(k)),
            };
            let tip = if key == "visual_style" { format!("{tip}: {}", app.ui.style.label()) } else { tip.into() };
            kit::nav_bar::SlotView {
                index,
                id: key,
                kind,
                icon: icon(key, app.ui.style),
                text: name.into(),
                name: name.into(),
                tip,
                key: shortcut.map(str::to_string),
                selected,
                enabled: true,
                hidden: false,
                show_text: false,
                rect,
                alias: None,
                dot: false,
                context: Vec::new(),
            }
        })
        .collect();
    let responses = kit::nav_bar::paint_slots(ui, bar, kit::NavigationSize::Regular, kit::NavigationEdge::Bottom, &slots, None);
    for (slot, resp) in slots.iter().zip(&responses) {
        if let Some(region) = region(slot.id) {
            app.place(region, slot.rect);
        }
        if resp.clicked() {
            match slot.id {
                "select" => app.nav = BarMode::Select,
                "orbit" => app.nav = BarMode::Orbit,
                "pan" => app.nav = BarMode::Pan,
                "zoom" => app.nav = BarMode::Zoom,
                "fit" => app.fit_view(),
                "home" => app.home_view(),
                key => {
                    if let Some(k) = menu_key(key) {
                        app.toggle_menu(k);
                    }
                }
            }
        }
    }
    let at = |key: &str| slots.iter().find(|s| s.id == key).map(|s| s.rect);
    if let Some(anchor) = at("visual_style") {
        crate::frame::settings_menu(app, ui, "visual_style", anchor, style_menu);
    }
    if let Some(anchor) = at("display") {
        crate::frame::settings_menu(app, ui, "view", anchor, display_menu);
    }
}

/// The visual style menu: the styles, the current one checked (SolidCraft's `style_menu`).
fn style_menu(app: &mut ModelApp, ui: &mut egui::Ui) {
    for s in Style::ALL {
        let mut row = kit::MenuItem::new(s.label(), s.label(), style_icon(s));
        row.checked = Some(app.ui.style == s);
        let r = row.show(ui);
        if s == Style::ALL[0] {
            app.place("view_menu:style", r.rect);
        }
        if r.clicked() {
            app.ui.style = s;
            app.ui.menu = None;
        }
    }
}

/// The display menu (SolidCraft's View menu at the bar's end), drawn as the design's Display
/// card: a switch with its count for each thing the model has (a row only once it has one), the
/// visual style and Reset on top; then the symbols' size while there are symbols, the projection,
/// the panels, and the mouse preset.
fn display_menu(app: &mut ModelApp, ui: &mut egui::Ui) {
    display_head(app, ui);
    let model = &app.session.model;
    let (elements, nodes) = (model.elements().len(), model.nodes().len());
    let bodies = app.session.design.as_ref().map_or(0, |d| d.bodies.len()) + app.session.surfaces.len();
    let (loads, interactions) = (crate::browser::group_len(model, "loads"), crate::browser::group_len(model, "interactions"));
    let sections = model.sections().len();
    let mut rows = Vec::new();
    if elements > 0 {
        rows.push(show_row(ui, "Mesh", &count_note(elements, "element", "elements"), &mut app.ui.show_mesh).rect);
    }
    style_segments(app, ui);
    if elements > 0 {
        use fieldcraft_engine::section_colors::ColorBy;
        let mut by_section = app.session.color_by == ColorBy::Section;
        let note = if sections == 0 { "none yet".to_string() } else { count_note(sections, "section", "sections") };
        rows.push(show_row(ui, "Colour by section", &note, &mut by_section).rect);
        app.session.color_by = if by_section { ColorBy::Section } else { ColorBy::Type };
    }
    crate::frame::menu_separator(ui);
    if bodies > 0 {
        rows.push(show_row(ui, "Geometry", &count_note(bodies, "body", "bodies"), &mut app.ui.show_geometry).rect);
    }
    if nodes > 0 {
        rows.push(show_row(ui, "Nodes", &count_note(nodes, "node", "nodes"), &mut app.ui.show_nodes).rect);
    }
    if loads > 0 {
        rows.push(show_row(ui, "Loads & BCs", &count_note(loads, "symbol", "symbols"), &mut app.ui.show_loads).rect);
    }
    if interactions > 0 {
        rows.push(show_row(ui, "Interactions", &count_note(interactions, "symbol", "symbols"), &mut app.ui.show_interactions).rect);
    }
    if let Some(first) = rows.first() {
        app.place("view_menu:show", *first);
    }
    if loads + interactions > 0 {
        kit::scope(ui, |ui| {
            let (lo, hi) = fieldcraft_render::glyphs::SIZE_RANGE;
            kit::row(ui, "Symbol size", |ui| {
                kit::slider(
                    ui,
                    &mut app.ui.symbol_size,
                    lo..=hi,
                    kit::Slider { step: Some(1.0), format: |v| format!("{v:.0} pt"), ..Default::default() },
                )
            })
            .backing_on_hover_text("The size of boundary condition, load and interaction symbols on screen, at any zoom");
        });
    }
    crate::frame::menu_separator(ui);
    crate::frame::menu_heading(ui, "Projection");
    for (perspective, label) in [(false, "Orthographic"), (true, "Perspective")] {
        let mut row = kit::MenuItem::new(label, label, "ui.perspective");
        row.checked = Some(app.ui.perspective == perspective);
        let r = row.show(ui);
        if perspective {
            app.place("view_menu:perspective", r.rect);
        }
        if r.clicked() {
            app.ui.perspective = perspective;
        }
    }
    crate::frame::menu_separator(ui);
    toggle_row(ui, "Browser", &mut app.ui.show_tree);
    toggle_row(ui, "Timeline", &mut app.ui.show_timeline);
    if crate::frame::menu_row(ui, "reset_layout", solidcraft_ui_text::tr("menu.view.reset_layout"), None, true).clicked() {
        let _ = app.reset_panel_layout();
        app.ui.menu = None;
    }
    crate::frame::menu_separator(ui);
    crate::frame::menu_heading(ui, "Navigation");
    kit::scope(ui, |ui| {
        preset_row(ui, app, "Preset");
        kit::checkbox(ui, "Reverse zoom", &mut app.ui.reverse_zoom).backing_on_hover_text("The wheel zooms the other way");
    });
}

/// The Display card's title and its Reset, which puts what the view shows and the visual style
/// back to their defaults.
fn display_head(app: &mut ModelApp, ui: &mut egui::Ui) {
    let t = crate::theme::Tokens::get(app.ui.dark);
    let k = solidcraft_theme::Tokens::get();
    ui.horizontal(|ui| {
        ui.label(egui::RichText::new("Display").font(kit::type_face::semibold(k.font_label)).color(t.text));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let reset = ui.add(egui::Label::new(egui::RichText::new("Reset").size(k.font_small).color(t.accent_ink)).sense(egui::Sense::click()));
            if reset.on_hover_cursor(egui::CursorIcon::PointingHand).backing_on_hover_text("Show everything in the default style").clicked() {
                let d = crate::UiState::default();
                (app.ui.show_mesh, app.ui.show_geometry, app.ui.show_nodes) = (d.show_mesh, d.show_geometry, d.show_nodes);
                (app.ui.show_loads, app.ui.show_interactions, app.ui.style) = (d.show_loads, d.show_interactions, d.style);
            }
        });
    });
}

/// "1 node", "3 nodes".
fn count_note(n: usize, one: &str, many: &str) -> String {
    if n == 1 { format!("1 {one}") } else { format!("{} {many}", fieldcraft_engine::thousands(n)) }
}

/// A Display card row: the label, its count dim beside it, and a switch at the right that turns
/// `on`.
fn show_row(ui: &mut egui::Ui, label: &str, note: &str, on: &mut bool) -> egui::Response {
    let k = solidcraft_theme::Tokens::get();
    let t = crate::theme::Tokens::get(ui.visuals().dark_mode);
    ui.horizontal(|ui| {
        ui.label(egui::RichText::new(label).size(k.font_body).color(t.text));
        ui.label(egui::RichText::new(note).size(k.font_small).color(t.text_dim));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let (rect, _) = ui.allocate_exact_size(kit::switch_size(), egui::Sense::hover());
            kit::switch_at(ui, rect, label, on);
        });
    })
    .response
}

/// The mesh's visual style as the Display card's segments (the visual style menu's choice).
fn style_segments(app: &mut ModelApp, ui: &mut egui::Ui) {
    let mut index = Style::ALL.iter().position(|s| *s == app.ui.style).unwrap_or(0);
    if kit::segmented(ui, &mut index, &["Edges", "Shaded", "Wire"], kit::Segments { targets: &["edges", "shaded", "wire"], ..Default::default() })
        && let Some(s) = Style::ALL.get(index)
    {
        app.ui.style = *s;
    }
}

/// The mouse mapping's row, `label` and its presets, each with its help on hover; choosing one
/// does what [`choose_preset`] does. The display menu and Settings › Navigation share it.
pub(crate) fn preset_row(ui: &mut egui::Ui, app: &mut ModelApp, label: &str) {
    let current = preset(&app.ui.nav_preset);
    let labels: Vec<&str> = NAV_PRESETS.iter().map(|p| p.label).collect();
    let mut selected = NAV_PRESETS.iter().position(|p| p.id == current.id).unwrap_or(0);
    kit::choice_row(ui, label, "fc_nav_preset", &mut selected, &labels).backing_on_hover_text(current.help);
    if let Some(p) = NAV_PRESETS.get(selected).filter(|p| p.id != current.id) {
        choose_preset(&mut app.ui.nav_preset, &mut app.ui.reverse_zoom, &mut app.ui.navigation, p);
    }
}

/// A menu row that shows or hides something: a checked menu row, flipped by a click.
fn toggle_row(ui: &mut egui::Ui, label: &str, on: &mut bool) -> egui::Response {
    let mut row = kit::MenuItem::new(label, label, "");
    row.checked = Some(*on);
    let r = row.show(ui);
    if r.clicked() {
        *on = !*on;
    }
    r
}

/// A mouse button that can drag the camera: the three every mouse has and the two side buttons
/// (SolidCraft's `NavButton` less its buttons 6 to 16, which egui does not report).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NavButton {
    Left,
    Middle,
    Right,
    /// The side "back" button.
    Extra1,
    /// The side "forward" button.
    Extra2,
}

impl NavButton {
    /// Every button, in the order the Navigation page lists them.
    pub const ALL: [NavButton; 5] = [NavButton::Left, NavButton::Middle, NavButton::Right, NavButton::Extra1, NavButton::Extra2];

    /// The name the setting (`nav_button_map`) and the control channel use, as SolidCraft's.
    pub fn id(self) -> &'static str {
        match self {
            NavButton::Left => "left",
            NavButton::Middle => "middle",
            NavButton::Right => "right",
            NavButton::Extra1 => "extra1",
            NavButton::Extra2 => "extra2",
        }
    }

    /// The button a setting's name names.
    pub fn from_id(id: &str) -> Option<NavButton> {
        Self::ALL.into_iter().find(|b| b.id() == id)
    }

    /// The button egui reports for this one.
    pub fn pointer(self) -> egui::PointerButton {
        match self {
            NavButton::Left => egui::PointerButton::Primary,
            NavButton::Middle => egui::PointerButton::Middle,
            NavButton::Right => egui::PointerButton::Secondary,
            NavButton::Extra1 => egui::PointerButton::Extra1,
            NavButton::Extra2 => egui::PointerButton::Extra2,
        }
    }
}

/// Modifier keys a binding needs held (others may be held too).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct NavKeys {
    pub shift: bool,
    pub ctrl: bool,
    pub alt: bool,
}

impl NavKeys {
    pub const NONE: NavKeys = NavKeys { shift: false, ctrl: false, alt: false };
    pub const SHIFT: NavKeys = NavKeys { shift: true, ctrl: false, alt: false };
    pub const CTRL: NavKeys = NavKeys { shift: false, ctrl: true, alt: false };
    pub const ALT: NavKeys = NavKeys { shift: false, ctrl: false, alt: true };
    pub const SHIFT_ALT: NavKeys = NavKeys { shift: true, ctrl: false, alt: true };

    /// All of these keys are held (Ctrl is Cmd on macOS).
    pub fn held(self, m: egui::Modifiers) -> bool {
        (!self.shift || m.shift) && (!self.ctrl || m.ctrl || m.command) && (!self.alt || m.alt)
    }
}

/// What the user chose for dragging a button on the Navigation page: the keys that must be held
/// and the camera move (`None`: Nothing). Saved as SolidCraft saves it, `shift+orbit`, `pan`,
/// `ctrl+alt+zoom`, `none`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NavChoice {
    pub keys: NavKeys,
    pub mode: Option<NavMode>,
}

impl NavChoice {
    /// The choice a setting's text names.
    pub fn parse(text: &str) -> Option<NavChoice> {
        let mut keys = NavKeys::NONE;
        let mut rest = text;
        loop {
            if let Some(r) = rest.strip_prefix("shift+") {
                keys.shift = true;
                rest = r;
            } else if let Some(r) = rest.strip_prefix("ctrl+") {
                keys.ctrl = true;
                rest = r;
            } else if let Some(r) = rest.strip_prefix("alt+") {
                keys.alt = true;
                rest = r;
            } else {
                break;
            }
        }
        let mode = match rest {
            "orbit" => Some(Orbit),
            "pan" => Some(Pan),
            "zoom" => Some(Zoom),
            "none" => None,
            _ => return None,
        };
        Some(NavChoice { keys, mode })
    }

    /// The setting's text.
    pub fn text(self) -> String {
        let mut out = String::new();
        for (on, name) in [(self.keys.shift, "shift+"), (self.keys.ctrl, "ctrl+"), (self.keys.alt, "alt+")] {
            if on {
                out.push_str(name);
            }
        }
        out.push_str(match self.mode {
            Some(Orbit) => "orbit",
            Some(Pan) => "pan",
            Some(Zoom) => "zoom",
            None => "none",
        });
        out
    }
}

/// One camera binding: dragging `button` with `keys` held does `mode`.
#[derive(Clone, Copy, Debug)]
pub struct NavBinding {
    pub button: NavButton,
    pub keys: NavKeys,
    pub mode: NavMode,
}

const fn bind(button: NavButton, keys: NavKeys, mode: NavMode) -> NavBinding {
    NavBinding { button, keys, mode }
}

/// What a two-finger trackpad scroll does in a preset, with Two-finger scroll pans on
/// (SolidCraft's `TrackpadScroll`, #15079 there).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrackpadScroll {
    /// Bare and Shift scrolls both pan.
    Pans,
    /// Shift + two fingers orbits; bare two fingers pan (Fusion).
    ShiftOrbits,
    /// Bare two fingers orbit; Shift + two fingers pans (Blender).
    BareOrbits,
}

impl TrackpadScroll {
    /// Whether a two-finger scroll with `shift` held orbits.
    pub fn orbits(self, shift: bool) -> bool {
        match self {
            TrackpadScroll::Pans => false,
            TrackpadScroll::ShiftOrbits => shift,
            TrackpadScroll::BareOrbits => !shift,
        }
    }
}

/// A mouse mapping: its bindings, most specific first (the first one whose button is dragged
/// with all its keys held wins), and what choosing it sets.
pub struct NavPreset {
    pub id: &'static str,
    pub label: &'static str,
    /// What the mouse does, for the settings.
    pub help: &'static str,
    /// Choosing the preset turns the wheel the other way.
    pub reverse_zoom: bool,
    /// Dragging down zooms in instead of out.
    pub reverse_drag_zoom: bool,
    /// Choosing the preset sets what a middle double-click does (`None` leaves it).
    pub middle_double_click: Option<MiddleDoubleClick>,
    /// Choosing the preset sets Right drag orbits (`None` leaves it).
    pub right_drag_orbits: Option<bool>,
    pub bindings: &'static [NavBinding],
    /// While the middle button drags, holding one of these buttons too does its mode instead (NX:
    /// middle + right pans, middle + left zooms). Empty: a second button changes nothing.
    pub chords: &'static [(NavButton, NavMode)],
    /// Once a chord's second button has been held during a middle drag, letting it go turns the
    /// rest of the drag into this mode, until it is held again (CATIA: zoom). `None`: the drag
    /// goes back to its own mode.
    pub chord_release: Option<NavMode>,
    /// A middle click brings the point under the pointer to the middle of the view, and orbits
    /// turn about it from then on, until the view is framed again (CATIA).
    pub middle_click_centres: bool,
    /// What a two-finger scroll does.
    pub trackpad: TrackpadScroll,
    /// Moving the pointer with no button pressed navigates, by the keys held (Touchpad).
    pub buttonless: bool,
    /// The preset's zoom drag can go sideways, right to zoom in (Maya, with Maya: horizontal drag
    /// zoom on).
    pub sideways_zoom: bool,
}

impl NavPreset {
    /// What dragging `button` with `mods` held does, if the preset binds it.
    pub fn mode(&self, button: NavButton, mods: egui::Modifiers) -> Option<NavMode> {
        self.bindings.iter().find(|b| b.button == button && b.keys.held(mods)).map(|b| b.mode)
    }

    /// What moving the pointer with no button does (the Touchpad preset): Shift alone pans,
    /// Alt (Option) alone orbits; any other keys, or any other preset, nothing.
    pub fn motion_mode(&self, mods: egui::Modifiers) -> Option<NavMode> {
        if !self.buttonless || mods.ctrl || mods.command || mods.mac_cmd {
            return None;
        }
        match (mods.shift, mods.alt) {
            (true, false) => Some(Pan),
            (false, true) => Some(Orbit),
            _ => None,
        }
    }
}

use NavButton::{Left, Middle, Right};
use NavMode::{Orbit, Pan, Zoom};

/// The id of the default preset.
pub const DEFAULT_PRESET: &str = "fieldcraft";

/// A preset with the fields most presets leave alone.
const fn preset_of(id: &'static str, label: &'static str, help: &'static str, bindings: &'static [NavBinding]) -> NavPreset {
    NavPreset {
        id,
        label,
        help,
        reverse_zoom: false,
        reverse_drag_zoom: false,
        middle_double_click: None,
        right_drag_orbits: None,
        bindings,
        chords: &[],
        chord_release: None,
        middle_click_centres: false,
        trackpad: TrackpadScroll::Pans,
        buttonless: false,
        sideways_zoom: false,
    }
}

/// The mouse mappings: FieldCraft's own first (the default), then SolidCraft's, in its order and
/// with its bindings (`crates/ui-egui/src/prefs.rs`, `NAV_PRESETS`). Each follows the product's
/// public navigation documentation; no product code or assets are used.
pub const NAV_PRESETS: [NavPreset; 15] = [
    preset_of(
        DEFAULT_PRESET,
        "FieldCraft",
        "Left drag does the navigation bar's mode (select, orbit, pan or zoom); middle drag orbits; right or Shift+middle drag pans",
        &[bind(Middle, NavKeys::SHIFT, Pan), bind(Middle, NavKeys::NONE, Orbit), bind(Right, NavKeys::NONE, Pan)],
    ),
    NavPreset {
        trackpad: TrackpadScroll::ShiftOrbits,
        ..preset_of(
            "fusion",
            "Fusion",
            "Middle drag pans, Shift+middle orbits, right drag orbits",
            &[bind(Middle, NavKeys::SHIFT, Orbit), bind(Middle, NavKeys::NONE, Pan), bind(Right, NavKeys::NONE, Orbit)],
        )
    },
    NavPreset {
        right_drag_orbits: Some(true),
        ..preset_of(
            "right-drag-orbit",
            "Onshape (Right-drag orbit)",
            "Right drag orbits; middle drag or Ctrl/Cmd+right drag pans; wheel zooms",
            &[bind(Right, NavKeys::CTRL, Pan), bind(Right, NavKeys::NONE, Orbit), bind(Middle, NavKeys::NONE, Pan)],
        )
    },
    NavPreset {
        reverse_zoom: true,
        middle_double_click: Some(MiddleDoubleClick::Fit),
        right_drag_orbits: Some(false),
        ..preset_of(
            "solidworks",
            "SolidWorks",
            "Middle drag orbits, Ctrl+middle pans, Shift+middle zooms; right drag orbits with Right drag orbits on (choosing SolidWorks turns it off)",
            &[
                bind(Middle, NavKeys::CTRL, Pan),
                bind(Middle, NavKeys::SHIFT, Zoom),
                bind(Middle, NavKeys::NONE, Orbit),
                bind(Right, NavKeys::NONE, Orbit),
            ],
        )
    },
    NavPreset {
        reverse_drag_zoom: true,
        ..preset_of(
            "creo",
            "Creo",
            "Middle drag orbits, Shift+middle pans, Ctrl+middle drag vertically zooms (down to zoom in); scroll the wheel to zoom",
            &[bind(Middle, NavKeys::CTRL, Zoom), bind(Middle, NavKeys::SHIFT, Pan), bind(Middle, NavKeys::NONE, Orbit)],
        )
    },
    NavPreset {
        middle_double_click: Some(MiddleDoubleClick::Fit),
        chords: &[(Left, Orbit), (Right, Orbit)],
        chord_release: Some(Zoom),
        middle_click_centres: true,
        ..preset_of(
            "catia",
            "CATIA",
            "Middle drag pans; hold middle and hold left or right to orbit, let that button go with middle still held to zoom; Shift+middle orbits and Ctrl+middle zooms; a middle click centres the view on the point",
            &[bind(Middle, NavKeys::SHIFT, Orbit), bind(Middle, NavKeys::CTRL, Zoom), bind(Middle, NavKeys::NONE, Pan)],
        )
    },
    NavPreset {
        middle_double_click: Some(MiddleDoubleClick::Fit),
        right_drag_orbits: Some(false),
        chords: &[(Right, Pan), (Left, Zoom)],
        ..preset_of(
            "nx",
            "NX",
            "Middle drag orbits, middle + right drag or Shift+middle pans, middle + left drag or Ctrl+middle zooms; right drag leaves the camera",
            &[bind(Middle, NavKeys::SHIFT, Pan), bind(Middle, NavKeys::CTRL, Zoom), bind(Middle, NavKeys::NONE, Orbit)],
        )
    },
    preset_of(
        "inventor",
        "Inventor",
        "Middle drag pans, Shift+middle orbits, Ctrl+middle zooms, right drag orbits",
        &[
            bind(Middle, NavKeys::SHIFT, Orbit),
            bind(Middle, NavKeys::CTRL, Zoom),
            bind(Middle, NavKeys::NONE, Pan),
            bind(Right, NavKeys::NONE, Orbit),
        ],
    ),
    preset_of(
        "alias",
        "Alias",
        "Shift+Alt+left drag orbits, Shift+Alt+middle pans, Shift+Alt+right zooms; middle drag also pans and right drag orbits",
        &[
            bind(Left, NavKeys::SHIFT_ALT, Orbit),
            bind(Middle, NavKeys::SHIFT_ALT, Pan),
            bind(Right, NavKeys::SHIFT_ALT, Zoom),
            bind(Middle, NavKeys::CTRL, Zoom),
            bind(Middle, NavKeys::NONE, Pan),
            bind(Right, NavKeys::NONE, Orbit),
        ],
    ),
    NavPreset {
        sideways_zoom: true,
        ..preset_of(
            "maya",
            "Maya",
            "Alt+left drag orbits, Alt+middle pans, Alt+right zooms; middle drag also pans",
            &[bind(Left, NavKeys::ALT, Orbit), bind(Middle, NavKeys::ALT, Pan), bind(Right, NavKeys::ALT, Zoom), bind(Middle, NavKeys::NONE, Pan)],
        )
    },
    NavPreset {
        trackpad: TrackpadScroll::BareOrbits,
        ..preset_of(
            "blender",
            "Blender",
            "Middle drag orbits, Shift+middle pans, Ctrl+middle zooms; right drag leaves the camera alone",
            &[bind(Middle, NavKeys::SHIFT, Pan), bind(Middle, NavKeys::CTRL, Zoom), bind(Middle, NavKeys::NONE, Orbit)],
        )
    },
    preset_of(
        "tinkercad",
        "Tinkercad",
        "Right drag orbits, middle or Shift+right drag pans",
        &[bind(Right, NavKeys::SHIFT, Pan), bind(Right, NavKeys::NONE, Orbit), bind(Middle, NavKeys::NONE, Pan)],
    ),
    preset_of(
        "openscad",
        "OpenSCAD",
        "Left drag orbits; right or middle drag pans, Shift+right or Shift+middle drag zooms",
        &[
            bind(Left, NavKeys::NONE, Orbit),
            bind(Right, NavKeys::SHIFT, Zoom),
            bind(Middle, NavKeys::SHIFT, Zoom),
            bind(Right, NavKeys::NONE, Pan),
            bind(Middle, NavKeys::NONE, Pan),
        ],
    ),
    // Ctrl+left orbit is the drag from empty space every preset has: as a binding it would also
    // take a Ctrl+click on the model, which adds to the selection.
    preset_of(
        "hfss",
        "HFSS",
        "Alt+left drag pans, Shift+Alt+left zooms, Ctrl+left drag on empty space orbits",
        &[bind(Left, NavKeys::SHIFT_ALT, Zoom), bind(Left, NavKeys::ALT, Pan)],
    ),
    NavPreset {
        buttonless: true,
        ..preset_of(
            "touchpad",
            "Touchpad",
            "Hold Shift and move the pointer to pan; hold Alt/Option and move it to orbit. No mouse button is needed. Vertical scroll zooms.",
            &[bind(Middle, NavKeys::NONE, Pan), bind(Right, NavKeys::NONE, Orbit)],
        )
    },
];

/// The preset with this id (the default for an unknown one).
pub fn preset(id: &str) -> &'static NavPreset {
    NAV_PRESETS.iter().find(|p| p.id == id).unwrap_or(&NAV_PRESETS[0])
}

/// What an orbit turns about (Orbit around). The names are SolidCraft's.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OrbitAround {
    /// The world origin, kept still on screen.
    Origin,
    /// The view's centre: what Pan moves and Fit frames.
    ViewCentre,
    /// The model point under the cursor when the drag began, or the centre of what is drawn from
    /// empty space (FieldCraft's default, as it always was; SolidCraft's is the view's centre).
    Cursor,
}

/// What a middle-button double-click in the view does. Saved as SolidCraft saves it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MiddleDoubleClick {
    /// The home view, framing the model.
    Home,
    /// Frame the model, keeping the orientation.
    Fit,
    Off,
}

/// A key held as an orbit drag starts that changes it (Free orbit while holding, Roll while
/// holding). Saved as SolidCraft saves it: `none`, `alt`, `ctrl`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OrbitKey {
    None,
    Alt,
    Ctrl,
}

impl OrbitKey {
    pub const ALL: [OrbitKey; 3] = [OrbitKey::None, OrbitKey::Alt, OrbitKey::Ctrl];

    /// Whether this key is down in `mods` (Ctrl is Cmd on macOS). No key is never held.
    pub fn held(self, mods: egui::Modifiers) -> bool {
        match self {
            OrbitKey::None => false,
            OrbitKey::Alt => mods.alt,
            OrbitKey::Ctrl => mods.ctrl || mods.command,
        }
    }

    /// `mods` with this key let go.
    pub fn released(self, mods: egui::Modifiers) -> egui::Modifiers {
        match self {
            OrbitKey::None => mods,
            OrbitKey::Alt => egui::Modifiers { alt: false, ..mods },
            OrbitKey::Ctrl => egui::Modifiers { ctrl: false, command: false, mac_cmd: false, ..mods },
        }
    }
}

/// The key that alone turns a two-finger vertical scroll into a zoom (Zoom with two-finger scroll
/// while holding). Saved as SolidCraft saves it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TrackpadZoomModifier {
    Cmd,
    Alt,
    Ctrl,
    Off,
}

impl TrackpadZoomModifier {
    pub const ALL: [TrackpadZoomModifier; 4] = [Self::Cmd, Self::Alt, Self::Ctrl, Self::Off];

    /// Whether this key, and only it, is held.
    pub fn held_alone(self, mods: egui::Modifiers) -> bool {
        let want = match self {
            Self::Cmd => egui::Modifiers::COMMAND,
            Self::Alt => egui::Modifiers::ALT,
            Self::Ctrl => egui::Modifiers::CTRL,
            Self::Off => return false,
        };
        mods.matches_exact(want)
    }
}

/// The slowest and fastest Mouse wheel zoom speed (SolidCraft's range).
pub const WHEEL_ZOOM_SPEED: (f32, f32) = (0.25, 4.0);

/// The Navigation settings FieldCraft's view puts into effect beyond the preset and the wheel's
/// direction (which keep their own keys, `nav_preset` and `reverse_zoom`). Every name and saved
/// value is SolidCraft's (its `NavigationSettings`, moving into the UI kit in SolidCraft #19540),
/// so FieldCraft can take the kit's model in this one's place once it lands. Saved under
/// `navigation` in the preferences; a value this version cannot read gives that field's default.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct NavSettings {
    /// A right drag that the mouse mapping makes an orbit orbits; off, it leaves the camera alone.
    pub right_drag_orbits: bool,
    /// The user's own drag for a button, by its [`NavButton::id`], as [`NavChoice::text`]; a
    /// button not listed does what the preset says.
    pub nav_button_map: BTreeMap<String, String>,
    /// What a middle-button double-click does.
    pub middle_double_click: MiddleDoubleClick,
    /// What an orbit turns about.
    pub orbit_around: OrbitAround,
    /// Mark the point an orbit turns about while it turns (not the view's centre).
    pub mark_orbit_point: bool,
    /// Orbit over the poles, keeping the roll, instead of the turntable's yaw and pitch.
    pub free_orbit: bool,
    /// In a free orbit, sideways drags turn about the world's vertical axis.
    pub free_orbit_upright: bool,
    /// A turntable orbit stands a rolled view upright as the pointer moves.
    pub upright_orbit_unrolls: bool,
    /// Held as an orbit drag starts, the drag takes the other orbit style.
    pub free_orbit_key: OrbitKey,
    /// Held as an orbit drag starts, the drag rolls the view about the line of sight.
    pub roll_key: OrbitKey,
    /// A drag keeps what it started as (its mode and orbit style) until the button is released.
    pub nav_drag_keeps_mode: bool,
    /// A multiplier on how far a wheel notch zooms ([`WHEEL_ZOOM_SPEED`]).
    pub wheel_zoom_speed: f32,
    /// The wheel and a pinch zoom toward the point under the cursor; off, toward the view's centre.
    pub zoom_to_cursor: bool,
    /// A two-finger scroll pans (or orbits, by the preset) instead of zooming. Off by default in
    /// FieldCraft, where scrolling has always zoomed (on in SolidCraft).
    pub trackpad_pan: bool,
    /// The key that alone makes a two-finger vertical scroll zoom.
    pub trackpad_zoom_modifier: TrackpadZoomModifier,
    /// Horizontal two-finger scrolling pans the other way.
    pub pan_reverse_x: bool,
    /// Vertical two-finger scrolling pans the other way.
    pub pan_reverse_y: bool,
    /// A two-finger scroll that orbits turns the other way.
    pub orbit_reverse: bool,
    /// Maya's Alt+right drag zooms with sideways motion (right zooms in).
    pub maya_horizontal_zoom: bool,
}

impl Default for NavSettings {
    fn default() -> Self {
        NavSettings {
            right_drag_orbits: true,
            nav_button_map: BTreeMap::new(),
            middle_double_click: MiddleDoubleClick::Home,
            orbit_around: OrbitAround::Cursor,
            mark_orbit_point: true,
            free_orbit: false,
            free_orbit_upright: false,
            upright_orbit_unrolls: true,
            free_orbit_key: OrbitKey::None,
            roll_key: OrbitKey::None,
            nav_drag_keeps_mode: true,
            wheel_zoom_speed: 1.0,
            zoom_to_cursor: true,
            trackpad_pan: false,
            trackpad_zoom_modifier: TrackpadZoomModifier::Off,
            pan_reverse_x: false,
            pan_reverse_y: false,
            orbit_reverse: false,
            maya_horizontal_zoom: true,
        }
    }
}

impl NavSettings {
    /// Whether the settings are ones the page could have made, naming the first rule broken: the
    /// zoom speed in its range, each button entry a button and a drag this version reads, and the
    /// Roll key not the free-orbit key (both may be none). The control channel's changes are
    /// checked with it.
    pub fn validate(&self) -> Result<(), String> {
        let (lo, hi) = WHEEL_ZOOM_SPEED;
        if !(lo..=hi).contains(&self.wheel_zoom_speed) {
            return Err(format!("`wheel_zoom_speed` must be {lo}–{hi}: {}", self.wheel_zoom_speed));
        }
        if let Some((button, choice)) = self.nav_button_map.iter().find(|(b, c)| NavButton::from_id(b).is_none() || NavChoice::parse(c).is_none()) {
            let buttons = NavButton::ALL.map(NavButton::id).join(", ");
            return Err(format!("`nav_button_map` entries are a button ({buttons}) and a drag such as \"shift+orbit\": {button:?}: {choice:?}"));
        }
        if self.roll_key == self.free_orbit_key && self.roll_key != OrbitKey::None {
            return Err("`roll_key` can't be the `free_orbit_key`".into());
        }
        Ok(())
    }

    /// These settings with what a hand-edited or newer file may hold made usable ([`Self::validate`]'s
    /// rules): the zoom speed held to its range, only button entries this version reads, and the
    /// Roll key giving way to the free-orbit key.
    pub fn sanitized(mut self) -> NavSettings {
        let (lo, hi) = WHEEL_ZOOM_SPEED;
        self.wheel_zoom_speed = if self.wheel_zoom_speed.is_finite() { self.wheel_zoom_speed.clamp(lo, hi) } else { 1.0 };
        self.nav_button_map.retain(|button, choice| NavButton::from_id(button).is_some() && NavChoice::parse(choice).is_some());
        if self.roll_key == self.free_orbit_key {
            self.roll_key = OrbitKey::None;
        }
        self
    }

    /// The user's own drag for `button`, if they chose one.
    pub fn choice(&self, button: NavButton) -> Option<NavChoice> {
        self.nav_button_map.get(button.id()).and_then(|t| NavChoice::parse(t))
    }

    /// Set (or, with `None`, clear) the user's own drag for `button`.
    pub fn set_choice(&mut self, button: NavButton, choice: Option<NavChoice>) {
        match choice {
            Some(c) => self.nav_button_map.insert(button.id().into(), c.text()),
            None => self.nav_button_map.remove(button.id()),
        };
    }
}

/// Pick `preset` as the Navigation page does: it, the wheel's direction, and, where the preset
/// names them, Middle double-click and Right drag orbits (SolidCraft's `choose_nav_preset`).
pub fn choose_preset(preset_id: &mut String, reverse_zoom: &mut bool, nav: &mut NavSettings, p: &NavPreset) {
    *preset_id = p.id.into();
    *reverse_zoom = p.reverse_zoom;
    if let Some(double_click) = p.middle_double_click {
        nav.middle_double_click = double_click;
    }
    if let Some(orbits) = p.right_drag_orbits {
        nav.right_drag_orbits = orbits;
    }
}

/// What dragging `button` with `mods` held does under the settings, before the left button's own
/// rules: the user's choice for the button when there is one, else the preset's binding, with
/// Right drag orbits off leaving the right button alone (SolidCraft's `nav_mode`).
pub fn button_mode(nav: &NavSettings, preset: &NavPreset, button: NavButton, mods: egui::Modifiers) -> Option<NavMode> {
    if let Some(choice) = nav.choice(button) {
        return choice.mode.filter(|_| choice.keys.held(mods));
    }
    let mode = preset.mode(button, mods);
    if button == Right && mode == Some(Orbit) && !nav.right_drag_orbits {
        return None;
    }
    mode
}

/// What a middle drag with `other` held too does: the preset's chord, unless the user mapped the
/// middle button themselves.
pub fn chord_mode(nav: &NavSettings, preset: &NavPreset, other: NavButton) -> Option<NavMode> {
    if nav.choice(Middle).is_some() {
        return None;
    }
    preset.chords.iter().find(|(b, _)| *b == other).map(|(_, m)| *m)
}

/// What a drag of `button` with `mods` held does: [`button_mode`]; else, for the left button, an
/// orbit when only Ctrl (Cmd) is held and the drag starts off the model, nothing in box selection
/// (the drag draws the box), and the navigation bar's camera mode `bar` otherwise (`None` in
/// Select). `None`: the drag does not move the camera.
pub fn drag_mode(
    nav: &NavSettings,
    preset: &NavPreset,
    button: NavButton,
    mods: egui::Modifiers,
    bar: Option<NavMode>,
    boxing: bool,
    on_model: bool,
) -> Option<NavMode> {
    if let Some(m) = button_mode(nav, preset, button, mods) {
        return Some(m);
    }
    if button != Left || nav.choice(Left).is_some() {
        return None;
    }
    let ctrl_only = NavKeys::CTRL.held(mods) && !mods.shift && !mods.alt;
    if ctrl_only && !on_model {
        Some(Orbit)
    } else if boxing {
        None
    } else {
        bar
    }
}

/// Whether `key` is held in `mods` and spare for an orbit drag of `button`: the drag would still
/// orbit with it let go, so the binding itself doesn't need it (Alt for Maya's Alt+left orbit).
pub fn spare_key(nav: &NavSettings, preset: &NavPreset, key: OrbitKey, button: NavButton, mods: egui::Modifiers, bar: Option<NavMode>) -> bool {
    key.held(mods) && drag_mode(nav, preset, button, key.released(mods), bar, false, true) == Some(Orbit)
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::Modifiers;

    /// The bar holds SolidCraft's default slots where FieldCraft has them, in its order: orbit,
    /// pan, zoom, fit, home, the visual style, and the display menu at the end. The display menu
    /// holds the projection, as SolidCraft's does.
    #[test]
    fn the_bar_holds_solidcrafts_slots_ending_with_display() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let frame = |app: &mut ModelApp, events: Vec<egui::Event>| {
            let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(pos2(0.0, 0.0), vec2(1400.0, 900.0))), events, ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
            out.textures_delta.clear();
        };
        let draw = |app: &mut ModelApp| (0..3).for_each(|_| frame(app, Vec::new()));
        draw(&mut app);
        let at = |app: &ModelApp, k: &str| app.layout.get(k).copied().unwrap_or_else(|| panic!("{k} not drawn"));
        let order = ["select", "orbit", "pan", "zoom", "fit", "home", "visual_style", "display"];
        let slots: Vec<Rect> = order.iter().map(|k| at(&app, region(k).unwrap_or_default())).collect();
        for (pair, keys) in slots.windows(2).zip(order.windows(2)) {
            assert!(pair[0].right() <= pair[1].left(), "{keys:?}: {pair:?}");
        }
        let bar = at(&app, "nav_bar");
        let last = slots.last().copied().unwrap_or(Rect::NOTHING);
        assert!(bar.right() - last.right() < 2.0 * (kit::NAV_BORDER + kit::NAV_PADDING) + 0.5, "display ends the bar: {last:?} in {bar:?}");
        assert_eq!(BAR.iter().filter(|s| s.1 != kit::NavigationKind::Separator).count(), order.len(), "no other slot");
        app.ui.menu = Some("view".into());
        draw(&mut app);
        let perspective = at(&app, "view_menu:perspective");
        app.ui.perspective = false;
        let press = |pressed| egui::Event::PointerButton {
            pos: perspective.center(),
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Modifiers::default(),
        };
        frame(&mut app, vec![egui::Event::PointerMoved(perspective.center())]);
        frame(&mut app, vec![press(true)]);
        frame(&mut app, vec![press(false)]);
        assert!(app.ui.perspective, "the display menu's Perspective row");
    }

    /// The display menu is the design's Display card: a switch per thing shown with its count, the
    /// mesh's style as segments, and Reset putting the defaults back.
    #[test]
    fn the_display_menu_is_the_display_card() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        app.ui.menu = Some("view".into());
        let mut texts = Vec::new();
        for _ in 0..3 {
            let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(pos2(0.0, 0.0), vec2(1400.0, 900.0))), ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
            out.textures_delta.clear();
            texts = crate::components::test_support::texts(&out.shapes.iter().map(|c| c.shape.clone()).collect::<Vec<_>>());
        }
        for want in ["Display", "Reset", "Edges", "Shaded", "Wire", "Mesh", "Geometry", "Nodes"] {
            assert!(texts.iter().any(|t| t == want), "{want} in {texts:?}");
        }
        assert!(texts.iter().any(|t| t.ends_with(" elements")), "the mesh's count: {texts:?}");
        assert_eq!((count_note(3, "body", "bodies"), count_note(1, "node", "nodes")), ("3 bodies".into(), "1 node".into()));
    }

    /// The Display card has a row only for what the model has: none on an empty model, Nodes
    /// once there is a node, Loads & BCs and the symbol size once there is a load.
    #[test]
    fn the_display_card_lists_only_what_the_model_has() {
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let card = |app: &mut ModelApp| {
            app.ui.menu = Some("view".into());
            let mut texts = Vec::new();
            for _ in 0..3 {
                let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(pos2(0.0, 0.0), vec2(1400.0, 900.0))), ..Default::default() };
                let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
                out.textures_delta.clear();
                texts = crate::components::test_support::texts(&out.shapes.iter().map(|c| c.shape.clone()).collect::<Vec<_>>());
            }
            texts
        };
        // A row shows its count beside its name; the ribbon carries no counts.
        let counted = |texts: &[String], many: &str, one: &str| texts.iter().any(|t| t.ends_with(&format!(" {many}")) || t == &format!("1 {one}"));
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let empty = card(&mut app);
        assert!(empty.iter().any(|t| t == "Display"), "the card is drawn: {empty:?}");
        for (many, one) in [("elements", "element"), ("bodies", "body"), ("nodes", "node"), ("symbols", "symbol")] {
            assert!(!counted(&empty, many, one), "no {many} row: {empty:?}");
        }
        assert!(!empty.iter().any(|t| t == "Symbol size") && !app.layout.contains_key("view_menu:show"), "{empty:?}");
        app.run("mesh.node.add", serde_json::json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        let nodes = card(&mut app);
        assert!(counted(&nodes, "nodes", "node") && !counted(&nodes, "symbols", "symbol") && !nodes.iter().any(|t| t == "Symbol size"), "{nodes:?}");
        let mut loaded = ModelApp::new(fieldcraft_engine::Session::default());
        loaded.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let loads = card(&mut loaded);
        assert!(
            loads.iter().any(|t| t == "Loads & BCs") && counted(&loads, "symbols", "symbol") && loads.iter().any(|t| t == "Symbol size"),
            "{loads:?}"
        );
    }

    /// ux1 N1: the bar sits bottom centre of the viewport the cards float over, as SolidCraft's
    /// (`navigation_bar_view::measured` on the whole view): the browser card beside it does not
    /// push it off the window's centre, and it stays above History.
    #[test]
    fn the_bar_is_centred_on_the_viewport() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let frame = |app: &mut ModelApp| {
            let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(pos2(0.0, 0.0), vec2(2000.0, 1200.0))), ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
            out.textures_delta.clear();
        };
        (0..3).for_each(|_| frame(&mut app));
        let at = |app: &ModelApp, k: &str| app.layout.get(k).copied().unwrap_or_else(|| panic!("{k} not drawn"));
        let (view, bar) = (at(&app, "viewport"), at(&app, "nav_bar"));
        let browser = at(&app, "browser");
        assert!(browser.intersects(view), "the browser card is over the view");
        assert!((bar.center().x - view.center().x).abs() <= 0.5, "{bar:?} centred on {view:?}");
        if let Some(bottom) = app.shell.bottom_dock_top {
            assert!(bar.bottom() < bottom, "{bar:?} above History {bottom:?}");
        }
        // A card on the right that leaves room keeps it where it is; a card it would run under
        // moves it only as far as it must.
        let content = crate::viewport::beside_card(&app, view);
        let right_card = Rect::from_min_max(content.min, pos2(view.right() - 400.0, content.bottom()));
        assert_eq!(bar_rect(view, right_card), bar_rect(view, content), "it stays put");
        let wide_browser = Rect::from_min_max(pos2(view.center().x, content.top()), content.max);
        let moved = bar_rect(view, wide_browser);
        assert!((moved.left() - (wide_browser.left() + kit::NAV_EDGE)).abs() <= 0.5 && moved.width() == bar.width(), "{moved:?}");
    }

    const SHIFT: Modifiers = Modifiers::SHIFT;
    const CTRL: Modifiers = Modifiers::CTRL;
    const NONE: Modifiers = Modifiers::NONE;

    /// Each preset maps its buttons and keys as its help says.
    #[test]
    fn presets_bind_as_listed() {
        let shift_alt = Modifiers { shift: true, alt: true, ..NONE };
        let alt = Modifiers::ALT;
        let cases: [(&str, &[(NavButton, Modifiers, Option<NavMode>)]); 15] = [
            ("fieldcraft", &[(Middle, NONE, Some(Orbit)), (Middle, SHIFT, Some(Pan)), (Right, NONE, Some(Pan)), (Left, NONE, None)]),
            ("fusion", &[(Middle, NONE, Some(Pan)), (Middle, SHIFT, Some(Orbit)), (Right, NONE, Some(Orbit)), (Left, NONE, None)]),
            ("right-drag-orbit", &[(Right, NONE, Some(Orbit)), (Right, CTRL, Some(Pan)), (Middle, NONE, Some(Pan))]),
            ("solidworks", &[(Middle, NONE, Some(Orbit)), (Middle, CTRL, Some(Pan)), (Middle, SHIFT, Some(Zoom)), (Right, NONE, Some(Orbit))]),
            ("creo", &[(Middle, NONE, Some(Orbit)), (Middle, SHIFT, Some(Pan)), (Middle, CTRL, Some(Zoom)), (Right, NONE, None)]),
            ("catia", &[(Middle, NONE, Some(Pan)), (Middle, SHIFT, Some(Orbit)), (Middle, CTRL, Some(Zoom)), (Right, NONE, None)]),
            ("nx", &[(Middle, NONE, Some(Orbit)), (Middle, SHIFT, Some(Pan)), (Middle, CTRL, Some(Zoom)), (Right, NONE, None)]),
            ("inventor", &[(Middle, NONE, Some(Pan)), (Middle, SHIFT, Some(Orbit)), (Middle, CTRL, Some(Zoom)), (Right, NONE, Some(Orbit))]),
            ("alias", &[(Left, shift_alt, Some(Orbit)), (Middle, shift_alt, Some(Pan)), (Right, shift_alt, Some(Zoom)), (Middle, NONE, Some(Pan))]),
            ("maya", &[(Left, alt, Some(Orbit)), (Middle, alt, Some(Pan)), (Right, alt, Some(Zoom)), (Middle, NONE, Some(Pan)), (Left, NONE, None)]),
            ("blender", &[(Middle, NONE, Some(Orbit)), (Middle, SHIFT, Some(Pan)), (Middle, CTRL, Some(Zoom)), (Right, NONE, None)]),
            ("tinkercad", &[(Right, NONE, Some(Orbit)), (Right, SHIFT, Some(Pan)), (Middle, NONE, Some(Pan)), (Left, NONE, None)]),
            ("openscad", &[(Left, NONE, Some(Orbit)), (Right, NONE, Some(Pan)), (Right, SHIFT, Some(Zoom)), (Middle, SHIFT, Some(Zoom))]),
            ("hfss", &[(Left, alt, Some(Pan)), (Left, shift_alt, Some(Zoom)), (Left, CTRL, None), (Middle, NONE, None)]),
            ("touchpad", &[(Middle, NONE, Some(Pan)), (Right, NONE, Some(Orbit))]),
        ];
        for (id, binds) in cases {
            let p = preset(id);
            assert_eq!(p.id, id);
            for &(button, mods, want) in binds {
                assert_eq!(p.mode(button, mods), want, "{id}: {button:?} {mods:?}");
            }
        }
        let mut ids: Vec<&str> = NAV_PRESETS.iter().map(|p| p.id).collect();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), NAV_PRESETS.len(), "ids are unique");
        assert_eq!(preset("no such preset").id, DEFAULT_PRESET);
        assert!(preset("solidworks").reverse_zoom && preset("creo").reverse_drag_zoom);
        assert_eq!(preset("nx").chords, &[(Right, Pan), (Left, Zoom)]);
        assert_eq!((preset("catia").chords, preset("catia").chord_release), (&[(Left, Orbit), (Right, Orbit)][..], Some(Zoom)));
        assert_eq!(preset("touchpad").motion_mode(SHIFT), Some(Pan));
        assert_eq!(preset("touchpad").motion_mode(alt), Some(Orbit));
        assert_eq!(preset("touchpad").motion_mode(Modifiers { shift: true, ctrl: true, ..NONE }), None);
        assert_eq!(preset("fusion").motion_mode(SHIFT), None);
    }

    /// An unbound left drag does the bar's mode; Ctrl+left off the model orbits in every preset
    /// (in box selection too); box selection keeps the plain left drag for the box.
    #[test]
    fn left_drag_follows_the_bar_and_ctrl_orbits_from_empty_space() {
        let nav = NavSettings::default();
        for p in &NAV_PRESETS {
            assert_eq!(drag_mode(&nav, p, Left, CTRL, Some(Pan), true, false), Some(Orbit), "{}", p.id);
            assert_eq!(drag_mode(&nav, p, Left, CTRL, Some(Pan), false, true), Some(p.mode(Left, CTRL).unwrap_or(Pan)), "{}", p.id);
        }
        let fc = preset(DEFAULT_PRESET);
        assert_eq!(drag_mode(&nav, fc, Left, NONE, Some(Zoom), false, true), Some(Zoom));
        assert_eq!(drag_mode(&nav, fc, Left, NONE, Some(Orbit), true, false), None);
        assert_eq!(drag_mode(&nav, fc, Left, NONE, None, false, true), None, "Select leaves the camera");
        assert_eq!(drag_mode(&nav, fc, Left, SHIFT, None, true, false), None, "Shift adds to the box");
        assert_eq!(drag_mode(&nav, fc, Middle, NONE, None, true, true), Some(Orbit));
        assert_eq!(drag_mode(&nav, fc, Middle, SHIFT, None, true, true), Some(Pan));
        assert_eq!(drag_mode(&nav, preset("fusion"), Right, CTRL, Some(Orbit), false, false), Some(Orbit));
    }

    /// A button the user mapped does their choice (with its key, or nothing without it) in every
    /// preset; Right drag orbits off leaves a preset's right orbit to the menu; NX's chords give
    /// way to a middle button of the user's own.
    #[test]
    fn the_users_own_buttons_and_right_drag_orbits() {
        let mut nav = NavSettings::default();
        let fusion = preset("fusion");
        nav.set_choice(NavButton::Extra1, Some(NavChoice { keys: NavKeys::NONE, mode: Some(Orbit) }));
        nav.set_choice(Middle, Some(NavChoice { keys: NavKeys::SHIFT, mode: Some(Zoom) }));
        assert_eq!(drag_mode(&nav, fusion, NavButton::Extra1, NONE, Some(Pan), false, false), Some(Orbit));
        assert_eq!(drag_mode(&nav, fusion, Middle, SHIFT, Some(Pan), false, false), Some(Zoom));
        assert_eq!(drag_mode(&nav, fusion, Middle, NONE, Some(Pan), false, false), None, "the key is needed");
        assert_eq!(drag_mode(&nav, fusion, NavButton::Extra2, NONE, Some(Pan), false, false), None, "unmapped side button");
        assert_eq!(chord_mode(&nav, preset("nx"), Right), None);
        nav.set_choice(Middle, None);
        assert_eq!(chord_mode(&nav, preset("nx"), Right), Some(Pan));
        assert_eq!(chord_mode(&nav, fusion, Right), None);
        nav.right_drag_orbits = false;
        assert_eq!(drag_mode(&nav, fusion, Right, NONE, Some(Pan), false, false), None);
        assert_eq!(drag_mode(&nav, preset(DEFAULT_PRESET), Right, NONE, Some(Pan), false, false), Some(Pan), "a right pan stays");
        nav.set_choice(Left, Some(NavChoice { keys: NavKeys::ALT, mode: Some(Pan) }));
        assert_eq!(drag_mode(&nav, fusion, Left, NONE, Some(Orbit), false, true), None, "a mapped left button is the user's");
        for text in ["shift+orbit", "pan", "ctrl+alt+zoom", "none", "shift+ctrl+alt+pan"] {
            assert_eq!(NavChoice::parse(text).map(NavChoice::text).as_deref(), Some(text));
        }
        assert_eq!(NavChoice::parse("meta+orbit"), None);
    }

    /// Choosing a preset sets the wheel and, where the preset names them, the middle double-click
    /// and Right drag orbits, as SolidCraft's Preferences does.
    #[test]
    fn choosing_a_preset_sets_what_it_names() {
        let (mut id, mut reverse, mut nav) = (String::new(), false, NavSettings::default());
        choose_preset(&mut id, &mut reverse, &mut nav, preset("solidworks"));
        assert_eq!((id.as_str(), reverse, nav.middle_double_click, nav.right_drag_orbits), ("solidworks", true, MiddleDoubleClick::Fit, false));
        choose_preset(&mut id, &mut reverse, &mut nav, preset("fusion"));
        assert_eq!((id.as_str(), reverse, nav.middle_double_click, nav.right_drag_orbits), ("fusion", false, MiddleDoubleClick::Fit, false), "kept");
        choose_preset(&mut id, &mut reverse, &mut nav, preset("right-drag-orbit"));
        assert!(nav.right_drag_orbits);
    }

    /// A free-orbit or roll key is spare only when the drag still orbits without it: Alt can't
    /// change Maya's Alt+left orbit, but can change Fusion's right-drag orbit.
    #[test]
    fn an_orbit_key_the_binding_needs_does_nothing() {
        let nav = NavSettings::default();
        let alt = Modifiers::ALT;
        assert!(!spare_key(&nav, preset("maya"), OrbitKey::Alt, Left, alt, Some(Pan)));
        assert!(spare_key(&nav, preset("fusion"), OrbitKey::Alt, Right, alt, Some(Pan)));
        assert!(!spare_key(&nav, preset("fusion"), OrbitKey::Ctrl, Right, alt, Some(Pan)), "not held");
        assert!(!spare_key(&nav, preset("fusion"), OrbitKey::None, Right, alt, Some(Pan)));
        assert!(spare_key(&nav, preset(DEFAULT_PRESET), OrbitKey::Alt, Left, alt, Some(Orbit)), "the bar's orbit");
    }

    /// The settings save under SolidCraft's names and values, read a file from before they existed
    /// (defaults), and make hostile values usable.
    #[test]
    fn settings_save_under_solidcrafts_names() {
        let v = serde_json::to_value(NavSettings::default()).unwrap();
        for key in [
            "right_drag_orbits",
            "nav_button_map",
            "middle_double_click",
            "orbit_around",
            "mark_orbit_point",
            "free_orbit",
            "free_orbit_upright",
            "upright_orbit_unrolls",
            "free_orbit_key",
            "roll_key",
            "nav_drag_keeps_mode",
            "wheel_zoom_speed",
            "zoom_to_cursor",
            "trackpad_pan",
            "trackpad_zoom_modifier",
            "pan_reverse_x",
            "pan_reverse_y",
            "orbit_reverse",
            "maya_horizontal_zoom",
        ] {
            assert!(v.get(key).is_some(), "{key}");
        }
        assert_eq!(
            (v["middle_double_click"].as_str(), v["orbit_around"].as_str(), v["free_orbit_key"].as_str()),
            (Some("home"), Some("cursor"), Some("none"))
        );
        assert_eq!(serde_json::from_str::<NavSettings>("{}").unwrap(), NavSettings::default());
        let odd: NavSettings = serde_json::from_value(serde_json::json!({
            "wheel_zoom_speed": 1e30,
            "nav_button_map": {"left": "shift+orbit", "button9": "pan", "right": "spin"},
            "free_orbit_key": "alt",
            "roll_key": "alt",
            "orbit_around": "view_centre",
        }))
        .unwrap();
        assert!(odd.validate().is_err() && NavSettings::default().validate().is_ok());
        let odd = odd.sanitized();
        assert_eq!(odd.validate(), Ok(()));
        assert_eq!(odd.wheel_zoom_speed, WHEEL_ZOOM_SPEED.1);
        assert_eq!(odd.nav_button_map.len(), 1);
        assert_eq!((odd.free_orbit_key, odd.roll_key, odd.orbit_around), (OrbitKey::Alt, OrbitKey::None, OrbitAround::ViewCentre));
        let nan = NavSettings { wheel_zoom_speed: f32::NAN, ..NavSettings::default() }.sanitized();
        assert_eq!(nan.wheel_zoom_speed, 1.0);
    }
}
