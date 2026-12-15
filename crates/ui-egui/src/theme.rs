//! Colours and widget style. The interface draws with SolidCraft's UI kit, whose controls take
//! their colours from `solidcraft_theme::Tokens`: FieldCraft gives the kit SolidCraft's dark and
//! light chrome with FieldCraft's one colour, the palette's purple its icons draw in, in every
//! accent slot, and neutral greys for selection and hover ([`kit`]), and installs them with the
//! kit's theme state ([`apply`]). [`Tokens`] are
//! FieldCraft's: the chrome read from the kit's tokens, and what is FieldCraft's own (the
//! viewport, elements, results, setup symbols and selection). Every colour the UI uses comes from
//! one or the other.
//!
//! The token structure was adapted from SolidCraft's `crates/ui-egui/src/theme.rs` (MIT OR
//! Apache-2.0), see ATTRIBUTION.md.

use egui::Color32;
use fieldcraft_engine::view::Palette;
use fieldcraft_model::ElementKind;
use fieldcraft_render::Rgb;
use fieldcraft_render::glyphs::GlyphColors;
use solidcraft_theme as kit_theme;
use solidcraft_ui_kit::icons as kit_icons;
use solidcraft_ui_kit::prefs_appearance::{AppearanceSettings, SYSTEM_THEME, apply_ui_scale};
use solidcraft_ui_kit::prefs_appearance_themes::{self as themes, AppliedAppearance};
use solidcraft_ui_kit::theme_files::{self, ThemeFile};
use solidcraft_ui_kit::type_face;
use std::collections::BTreeMap;

/// How far a selected row or pressed control moves from the panel toward the text, in the dark and
/// light themes: a neutral grey with the lightness step SolidCraft's dark selection takes from its
/// panel (mean channel 45 to 74 of the 227 its text reaches: 0.16), without its hue.
const NEUTRAL_SELECTED_DARK: f32 = 0.16;
const NEUTRAL_SELECTED_LIGHT: f32 = 0.10;
/// How far a hovered row or control moves toward the text: about half the selected step.
const NEUTRAL_HOVER_DARK: f32 = 0.07;
const NEUTRAL_HOVER_LIGHT: f32 = 0.05;
/// How far the dark theme's Form ink (#B39BEE) moves toward white for text in the accent: it reads
/// 3.9:1 on the selection grey as it is, 4.7:1 lifted this far (WCAG AA 4.5:1).
const DARK_INK_LIFT: f32 = 0.22;
/// How far the light theme's Form ink moves toward black for text in the accent: it reads 4.4:1 on
/// the selection grey as it is, above 4.5:1 deepened this far.
const LIGHT_INK_DEEPEN: f32 = 0.15;
/// How far a hovered accent fill moves toward black: darker keeps white on it legible.
pub(crate) const ACCENT_HOVER: f32 = 0.12;
/// How far the selected document tab moves from the title bar toward white: the dark theme's
/// step, (53 − 28) / (255 − 28). The bar is dark in both themes, and the light theme's own tab
/// colour is almost the bar's.
const TAB_ON_BAR: f32 = 0.11;
/// How far the start page's rail moves from the accent toward the title bar: halfway, a deep band
/// of the accent with white on it at 7:1 or more (WCAG AAA) in both themes, and the
/// accent-coloured hovered row standing out on it.
const RAIL_DEPTH: f32 = 0.5;
/// How far the agent's busy mark moves from the dark theme's accent ink toward white: halfway, as
/// the rail moves halfway toward the bar. What tells an accent near green from the ready mark's
/// green is mostly blue-yellow, which tritan vision loses (Machado, Oliveira and Fernandes 2009);
/// the lift parts them by lightness, which every dichromacy keeps (the colour tests check the
/// status floor).
const AGENT_BUSY_LIFT: f32 = 0.5;

/// How far the warning wash moves from the panel toward the warning: the kit's own warning wash
/// (`AssistantTone::Warning`, the warning at 12 % over its ground).
const WARNING_WASH: f32 = 0.12;

/// `a` moved the fraction `t` of the way to `b`, channel by channel: `Color32::lerp_to_gamma` for
/// opaque colours, as a `const fn` so the themes stay constants.
pub(crate) const fn mix(a: Color32, b: Color32, t: f32) -> Color32 {
    const fn channel(a: u8, b: u8, t: f32) -> u8 {
        let v = a as f32 + (b as f32 - a as f32) * t;
        // In range for t in 0..=1; `as` saturates otherwise.
        (v + 0.5) as u8
    }
    Color32::from_rgb(channel(a.r(), b.r(), t), channel(a.g(), b.g(), t), channel(a.b(), b.b(), t))
}

/// FieldCraft's accent and the colours made from it, on SolidCraft's chrome of one theme.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Accent {
    /// The primary action, the current tab, focus.
    fill: Color32,
    /// Text in the accent on a panel or form.
    ink: Color32,
    /// Text and marks on an accent fill.
    on: Color32,
    /// An accent fill under the pointer.
    hover: Color32,
    /// Selected rows and pressed controls: a neutral step from the panel toward the text, no
    /// accent in it (the owner, 2026-12-11: the accent only as a fill, never as an overlay).
    soft: Color32,
    /// A hovered row or control: a smaller neutral step.
    row_hover: Color32,
}

/// SolidCraft's chrome of a theme, before any accent.
const fn chrome(dark: bool) -> kit_theme::Tokens {
    if dark { kit_theme::Tokens::dark() } else { kit_theme::Tokens::light() }
}

/// The colours made from the accent `fill` on the chrome of a theme, with the ink `ink` for text
/// in it.
const fn accent_with(fill: Color32, ink: Color32, on: Color32, dark: bool) -> Accent {
    let chrome = chrome(dark);
    Accent {
        fill,
        ink,
        on,
        hover: mix(fill, Color32::BLACK, ACCENT_HOVER),
        soft: mix(chrome.panel, chrome.text, if dark { NEUTRAL_SELECTED_DARK } else { NEUTRAL_SELECTED_LIGHT }),
        row_hover: mix(chrome.panel, chrome.text, if dark { NEUTRAL_HOVER_DARK } else { NEUTRAL_HOVER_LIGHT }),
    }
}

/// FieldCraft's one colour, for the interface and the icons alike (the owner, 2026-12-11): the
/// palette's purple, the ramp the icons draw in (`crate::icons::ACCENT`, SolidCraft's Form
/// accent). The fill is the ramp's strongest shade in each theme (light #7349CD, white on it 5.9:1;
/// dark #7B63A6, 5.0:1); text in the accent is the theme's Form ink, lifted toward white in the dark theme
/// ([`DARK_INK_LIFT`]) and deepened in the light ([`LIGHT_INK_DEEPEN`]) so it reads on the selection grey.
const fn accent(dark: bool) -> Accent {
    let theme = chrome(dark);
    if dark {
        accent_with(theme.form_accent, mix(theme.form_tab_ink, Color32::WHITE, DARK_INK_LIFT), Color32::WHITE, dark)
    } else {
        accent_with(theme.form_fill, mix(theme.form_tab_ink, Color32::BLACK, LIGHT_INK_DEEPEN), Color32::WHITE, dark)
    }
}

/// The tokens the kit draws with: SolidCraft's chrome, FieldCraft's purple in every slot that carries an
/// accent (the primary action, focus, links, the start page and its rail, the agent's busy mark and
/// the accents SolidCraft gives its own workspaces, which FieldCraft's tabs do not have), and
/// neutral greys for selection and hover.
pub const fn kit(dark: bool) -> kit_theme::Tokens {
    kit_with(dark, accent(dark), accent(true).ink)
}

/// SolidCraft's chrome for the theme with the accent `a` in every slot that carries an accent;
/// the agent's busy mark is made from `bar_ink`, the accent's ink in the dark theme.
const fn kit_with(dark: bool, a: Accent, bar_ink: Color32) -> kit_theme::Tokens {
    let mut k = chrome(dark);
    k.accent = a.fill;
    k.accent_soft = a.soft;
    k.hover = a.row_hover;
    k.on_accent = a.on;
    k.pref_on_accent = a.on;
    k.selected_ink = a.ink;
    k.selected_bg = a.soft;
    k.form_primary = a.ink;
    k.form_primary_fill = a.fill;
    k.figure_accent = a.ink;
    k.file_primary = a.soft;
    k.file_primary_ink = a.ink;
    k.file_primary_border = a.fill;
    k.file_rail = mix(a.fill, k.app_bar, RAIL_DEPTH);
    k.file_rail_ink = a.on;
    k.file_rail_hover = a.hover;
    k.chip = a.fill;
    // The agent's status sits on the title bar, dark in both themes: the dark theme's accent ink,
    // lifted toward white to stay apart from the ready mark.
    k.agent_busy = mix(bar_ink, Color32::WHITE, AGENT_BUSY_LIFT);
    // SolidCraft's workspaces each have an accent; FieldCraft's tabs all take its own.
    k.sketch_accent = a.fill;
    k.sketch_ink = a.ink;
    k.sketch_soft = a.soft;
    k.surface_accent = a.fill;
    k.surface_fill = a.fill;
    k.surface_ink = a.ink;
    k.surface_soft = a.soft;
    k.mesh_accent = a.fill;
    k.mesh_fill = a.fill;
    k.mesh_ink = a.ink;
    k.mesh_soft = a.soft;
    k.form_accent = a.fill;
    k.form_fill = a.fill;
    k.form_tab_ink = a.ink;
    k.form_soft = a.soft;
    k.sheet_fill = a.fill;
    k.sheet_ink = a.ink;
    k.sheet_soft = a.soft;
    k.render_accent = a.fill;
    k.render_fill = a.fill;
    k.render_ink = a.ink;
    k.render_soft = a.soft;
    if !dark {
        k.app_bar_tab_active = mix(k.app_bar, Color32::WHITE, TAB_ON_BAR);
    }
    k
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tokens {
    /// The title bar (dark in both themes).
    pub app_bar: Color32,
    /// The ribbon.
    pub toolbar: Color32,
    pub panel: Color32,
    pub panel_header: Color32,
    /// Command forms and the context panel.
    pub dialog_bg: Color32,
    /// Band behind a panel's heading and, lighter, behind its section headings.
    pub heading_bg: Color32,
    pub subheading_bg: Color32,
    pub border: Color32,
    pub field: Color32,
    pub text: Color32,
    pub text_dim: Color32,
    /// FieldCraft's purple: the primary action, the current tab, focus and links.
    pub accent: Color32,
    /// Text in the accent on a panel or form (links, the next step, required marks): the accent
    /// where it reads at 4.5:1, lighter where it does not (the dark theme).
    pub accent_ink: Color32,
    /// Text and marks drawn on an accent fill (at least 4.5:1 against it, WCAG 2.x).
    pub on_accent: Color32,
    /// An accent fill under the pointer.
    pub accent_hover: Color32,
    /// The accent faintly over the panel: selected rows and pressed controls.
    pub accent_soft: Color32,
    /// A hovered row or control: the accent more faintly still.
    pub hover: Color32,
    pub error: Color32,
    pub ok: Color32,
    /// Warnings, loads and heat in icons.
    pub warm: Color32,
    /// Washes of the status colours behind their marks and rows (the Study feed's badges and
    /// check rows): the kit's success and error fills, and the warning laid faintly over the panel.
    pub ok_soft: Color32,
    pub warm_soft: Color32,
    pub error_soft: Color32,
    /// Icon line work.
    pub icon: Color32,
    /// The journal timeline: its strip, its items and the current-position marker.
    pub timeline: Color32,
    pub timeline_item: Color32,
    pub timeline_marker: Color32,
    // ---- viewport ----
    /// Background gradient, top and bottom (equal for a flat fill).
    pub viewport_top: Color32,
    pub viewport_bottom: Color32,
    /// Chips drawn over the viewport (navigation bar, legend, start screen).
    pub overlay: Color32,
    pub overlay_text: Color32,
    pub axis_x: Color32,
    pub axis_y: Color32,
    pub axis_z: Color32,
    // ---- elements ----
    pub hex: Color32,
    pub tet: Color32,
    pub wedge: Color32,
    pub pyramid: Color32,
    pub shell: Color32,
    pub line_element: Color32,
    /// Element edges (the mesh wireframe).
    pub mesh_edge: Color32,
    /// Streamlines when the legend shows another field than velocity: stands out from the
    /// viewport background.
    pub streamline: Color32,
    pub node: Color32,
    // ---- geometry ----
    /// Faces of the open design and imported surfaces: the kit's body colour, SolidCraft's.
    pub geometry: Color32,
    /// Their face boundaries: the kit's body edge colour (in wireframe, the text colour).
    pub geometry_edge: Color32,
    /// The bodies of a design with several (the cells of a partitioned part), in turn.
    pub bodies: [Color32; 8],
    // ---- results ----
    /// The contour colour scale, low to high (the same in both themes).
    pub contour: [Color32; 5],
    /// Faces with no result at a node.
    pub no_result: Color32,
    /// Values above a clamped legend's maximum (the same in both themes).
    pub contour_over: Color32,
    // ---- analysis setup symbols ----
    /// Boundary conditions and rigid walls.
    pub glyph_constraint: Color32,
    /// Forces, moments, pressures, body loads and initial velocities.
    pub glyph_load: Color32,
    /// Reference points and couplings.
    pub glyph_interaction: Color32,
    /// Contact and tie surface symbols.
    pub glyph_contact: Color32,
    /// Temperatures, heat fluxes, convection and heat sources.
    pub glyph_thermal: Color32,
    /// Datum planes and axes.
    pub glyph_datum: Color32,
    // ---- selection ----
    /// What is selected in the viewport, and what a click would pick under the pointer.
    pub pick_selected: Color32,
    pub pick_hover: Color32,
}

/// The contour colour scale: blue, cyan, green, yellow, red.
const CONTOUR: [Color32; 5] = [
    Color32::from_rgb(0x2b, 0x4f, 0xd8),
    Color32::from_rgb(0x2f, 0xb8, 0xe0),
    Color32::from_rgb(0x3c, 0xc8, 0x64),
    Color32::from_rgb(0xf0, 0xd2, 0x3c),
    Color32::from_rgb(0xe0, 0x40, 0x2e),
];

impl Tokens {
    /// Both themes, evaluated at compile time.
    const LIGHT: Tokens = Tokens::light();
    const DARK: Tokens = Tokens::dark();

    /// The colours in effect for a dark or light theme: FieldCraft's own ([`Tokens::own`]), or,
    /// while a theme file or a colour vision mode is in effect ([`apply_appearance`]), these with that
    /// theme's chrome and accent.
    pub fn get(dark: bool) -> Tokens {
        match LIVE.get() {
            Some((live_dark, tokens)) if live_dark == dark => tokens,
            _ => Tokens::own(dark),
        }
    }

    /// FieldCraft's own Light (`dark` false) or Dark.
    pub fn own(dark: bool) -> Tokens {
        if dark { Tokens::DARK } else { Tokens::LIGHT }
    }

    /// These tokens with the chrome and accent of the kit's tokens `k` (the theme in effect): for
    /// FieldCraft's own ([`kit`]) the same as [`Tokens::with_chrome`].
    pub fn with_theme(self, k: &kit_theme::Tokens) -> Tokens {
        let mut t = self.with_kit_chrome(k);
        t.accent = k.accent;
        t.accent_ink = k.selected_ink;
        t.on_accent = k.on_accent;
        t.accent_hover = mix(k.accent, Color32::BLACK, ACCENT_HOVER);
        t.accent_soft = k.accent_soft;
        t.hover = k.hover;
        t
    }

    /// These tokens with the chrome of a theme: the kit's ([`kit`]), with FieldCraft's accent.
    const fn with_chrome(self, dark: bool) -> Tokens {
        let a = accent(dark);
        let mut t = self.with_kit_chrome(&kit(dark));
        t.accent = a.fill;
        t.accent_ink = a.ink;
        t.on_accent = a.on;
        t.accent_hover = a.hover;
        t.accent_soft = a.soft;
        t.hover = a.row_hover;
        t
    }

    /// These tokens with the chrome (all but the accent) of the kit's tokens `k`.
    const fn with_kit_chrome(mut self, k: &kit_theme::Tokens) -> Tokens {
        self.app_bar = k.app_bar;
        self.toolbar = k.toolbar;
        self.panel = k.panel;
        self.panel_header = k.panel_header;
        self.dialog_bg = k.dialog_body;
        self.border = k.border;
        self.field = k.control_fill;
        self.text = k.text;
        self.text_dim = k.text_dim;
        self.error = k.error;
        self.warm = k.warning;
        self.ok_soft = k.form_success_fill;
        self.warm_soft = mix(k.panel, k.warning, WARNING_WASH);
        self.error_soft = k.form_error_fill;
        self.icon = k.icon;
        self.timeline = k.timeline;
        self.timeline_item = k.timeline_item;
        self.timeline_marker = k.timeline_marker;
        self.viewport_top = k.viewport_top;
        self.viewport_bottom = k.viewport_bottom;
        // The design's bodies as SolidCraft draws them, theme files and colour vision included.
        self.geometry = k.body;
        self.geometry_edge = k.body_edge;
        self.overlay = k.overlay;
        self.overlay_text = k.text;
        self
    }

    /// The light theme: the kit's light chrome and FieldCraft's own colours.
    pub const fn light() -> Tokens {
        // The chrome is filled in by `with_chrome`.
        let chrome = Color32::PLACEHOLDER;
        Tokens {
            app_bar: chrome,
            toolbar: chrome,
            panel: chrome,
            panel_header: chrome,
            dialog_bg: chrome,
            heading_bg: Color32::from_rgb(218, 223, 231),
            subheading_bg: Color32::from_rgb(234, 237, 242),
            border: chrome,
            field: chrome,
            text: chrome,
            text_dim: chrome,
            accent: chrome,
            accent_ink: chrome,
            on_accent: chrome,
            accent_hover: chrome,
            accent_soft: chrome,
            hover: chrome,
            error: chrome,
            // Darker than the kit's green so an accent near green stays apart from it for tritan
            // vision (the colour tests check the floor).
            ok: Color32::from_rgb(0x23, 0x5f, 0x2e),
            warm: chrome,
            ok_soft: chrome,
            warm_soft: chrome,
            error_soft: chrome,
            icon: chrome,
            timeline: chrome,
            timeline_item: chrome,
            timeline_marker: chrome,
            viewport_top: chrome,
            viewport_bottom: chrome,
            overlay: chrome,
            overlay_text: chrome,
            axis_x: Color32::from_rgb(0xc8, 0x3c, 0x32),
            axis_y: Color32::from_rgb(0x3c, 0x96, 0x32),
            axis_z: Color32::from_rgb(0x2c, 0x64, 0xc8),
            hex: Color32::from_rgb(0x78, 0x9c, 0xc0),
            tet: Color32::from_rgb(0x80, 0xb4, 0x8a),
            wedge: Color32::from_rgb(0xc0, 0xaa, 0x78),
            pyramid: Color32::from_rgb(0x8c, 0x80, 0xb0),
            shell: Color32::from_rgb(0xc0, 0x8c, 0x78),
            line_element: Color32::from_rgb(0xc8, 0x8c, 0x1e),
            mesh_edge: Color32::from_rgb(0x1e, 0x23, 0x2a),
            streamline: Color32::from_rgb(0x28, 0x2e, 0x38),
            node: Color32::from_rgb(0xb4, 0x3c, 0x8c),
            geometry: chrome,
            geometry_edge: chrome,
            bodies: [
                Color32::from_rgb(0x8f, 0xb4, 0xd9),
                Color32::from_rgb(0xe0, 0xa4, 0x6c),
                Color32::from_rgb(0x8c, 0xc4, 0x8a),
                Color32::from_rgb(0xd6, 0x8c, 0x96),
                Color32::from_rgb(0xb0, 0x9c, 0xd8),
                Color32::from_rgb(0xd8, 0xc8, 0x70),
                Color32::from_rgb(0x7c, 0xc4, 0xc0),
                Color32::from_rgb(0xc0, 0xa0, 0x84),
            ],
            contour: CONTOUR,
            no_result: Color32::from_rgb(0x9a, 0xa0, 0xaa),
            contour_over: Color32::from_rgb(0x6e, 0x2c, 0x80),
            glyph_constraint: Color32::from_rgb(0x00, 0x8a, 0xa8),
            glyph_load: Color32::from_rgb(0xd0, 0x24, 0x24),
            glyph_interaction: Color32::from_rgb(0x9a, 0x30, 0xc0),
            glyph_contact: Color32::from_rgb(0x6a, 0x8a, 0x00),
            glyph_thermal: Color32::from_rgb(0xe8, 0x4c, 0x00),
            glyph_datum: Color32::from_rgb(0x1e, 0x8c, 0x6e),
            pick_selected: Color32::from_rgb(0xd6, 0x00, 0x7f),
            pick_hover: Color32::from_rgb(0xf0, 0x7c, 0xc0),
        }
        .with_chrome(false)
    }

    /// The dark theme: the kit's dark chrome (the viewport #2e3440, the chrome a little darker,
    /// light text) and FieldCraft's own colours.
    pub const fn dark() -> Tokens {
        let mut t = Tokens::light().with_chrome(true);
        t.heading_bg = Color32::from_rgb(26, 29, 35);
        t.subheading_bg = Color32::from_rgb(31, 35, 42);
        t.ok = Color32::from_rgb(0x8c, 0xc8, 0x8c);
        t.axis_x = Color32::from_rgb(0xe0, 0x5a, 0x50);
        t.axis_y = Color32::from_rgb(0x6c, 0xc0, 0x5a);
        t.axis_z = Color32::from_rgb(0x52, 0x8c, 0xe6);
        t.hex = Color32::from_rgb(0x82, 0xa6, 0xc8);
        t.tet = Color32::from_rgb(0x8c, 0xc0, 0x96);
        t.wedge = Color32::from_rgb(0xc8, 0xb4, 0x82);
        t.pyramid = Color32::from_rgb(0x8c, 0x82, 0xb4);
        t.shell = Color32::from_rgb(0xc8, 0x96, 0x82);
        t.line_element = Color32::from_rgb(0xf0, 0xc0, 0x50);
        t.mesh_edge = Color32::from_rgb(0x14, 0x18, 0x1e);
        t.streamline = Color32::from_rgb(0xd8, 0xde, 0xe8);
        t.node = Color32::from_rgb(0xf2, 0xe6, 0x6e);
        t.bodies = [
            Color32::from_rgb(0x6c, 0x92, 0xb8),
            Color32::from_rgb(0xbc, 0x84, 0x50),
            Color32::from_rgb(0x6c, 0xa2, 0x6a),
            Color32::from_rgb(0xb4, 0x6e, 0x78),
            Color32::from_rgb(0x90, 0x7e, 0xb6),
            Color32::from_rgb(0xb6, 0xa6, 0x54),
            Color32::from_rgb(0x5c, 0xa2, 0x9e),
            Color32::from_rgb(0xa0, 0x82, 0x66),
        ];
        t.no_result = Color32::from_rgb(0x70, 0x76, 0x80);
        t.glyph_constraint = Color32::from_rgb(0x3c, 0xdc, 0xf0);
        t.glyph_load = Color32::from_rgb(0xff, 0x5a, 0x4c);
        t.glyph_interaction = Color32::from_rgb(0xd2, 0x82, 0xff);
        t.glyph_contact = Color32::from_rgb(0xa0, 0xe6, 0x28);
        t.glyph_thermal = Color32::from_rgb(0xff, 0x8c, 0x00);
        t.glyph_datum = Color32::from_rgb(0x5a, 0xd8, 0xaa);
        t.pick_selected = Color32::from_rgb(0xff, 0x3f, 0xb4);
        t.pick_hover = Color32::from_rgb(0xff, 0xa6, 0xdc);
        t
    }
    /// Text for a fill of any colour (a button in a status tone): the theme's text or the ink
    /// drawn on the accent, whichever has the higher WCAG 2.x contrast with `fill`.
    pub fn ink_on(&self, fill: Color32) -> Color32 {
        let contrast = |ink| solidcraft_theme::contrast_ratio(ink, fill);
        if contrast(self.text) >= contrast(self.on_accent) { self.text } else { self.on_accent }
    }

    /// The contour colour scale for the renderer, low to high.
    pub fn contour_stops(&self) -> [Rgb; 5] {
        self.contour.map(rgb)
    }

    /// The colours of the analysis setup's symbols; their names in the overlay text colour, the
    /// selected definition's in the selection colour.
    pub fn glyph_colors(&self) -> GlyphColors {
        GlyphColors {
            constraint: rgb(self.glyph_constraint),
            load: rgb(self.glyph_load),
            interaction: rgb(self.glyph_interaction),
            contact: rgb(self.glyph_contact),
            highlight: rgb(self.pick_selected),
            thermal: rgb(self.glyph_thermal),
            label: rgb(self.overlay_text),
            datum: rgb(self.glyph_datum),
        }
    }

    /// The viewport's colours for the scene builder ([`fieldcraft_engine::view::build`]).
    pub fn palette(&self) -> Palette {
        Palette {
            background: (rgb(self.viewport_top), rgb(self.viewport_bottom)),
            hex: rgb(self.hex),
            tet: rgb(self.tet),
            wedge: rgb(self.wedge),
            pyramid: rgb(self.pyramid),
            shell: rgb(self.shell),
            line_element: rgb(self.line_element),
            mesh_edge: rgb(self.mesh_edge),
            streamline: rgb(self.streamline),
            node: rgb(self.node),
            geometry: rgb(self.geometry),
            geometry_edge: rgb(self.geometry_edge),
            wire_edge: rgb(self.text),
            bodies: self.bodies.map(rgb),
            no_result: rgb(self.no_result),
            contour: self.contour_stops(),
            contour_over: rgb(self.contour_over),
            marked: rgb(self.error),
            merged: rgb(self.warm),
            glyphs: self.glyph_colors(),
        }
    }

    /// The colour elements of this kind are drawn in.
    pub fn element(&self, kind: ElementKind) -> Color32 {
        match kind {
            ElementKind::Hex8 | ElementKind::Hex20 => self.hex,
            ElementKind::Tet4 | ElementKind::Tet10 => self.tet,
            ElementKind::Wedge6 => self.wedge,
            ElementKind::Pyramid5 | ElementKind::Pyramid13 => self.pyramid,
            ElementKind::Tri3 | ElementKind::Tri6 | ElementKind::Quad4 | ElementKind::Quad8 => self.shell,
            ElementKind::Rod2 | ElementKind::Rod3 | ElementKind::Beam2 | ElementKind::Beam3 => self.line_element,
        }
    }
}

/// A colour for the renderer.
pub fn rgb(c: Color32) -> Rgb {
    Rgb(c.r(), c.g(), c.b())
}

/// The label font at `size`: the kit's semibold once the context has it (fonts set with [`apply`]
/// take effect from the next pass), the default proportional font until then.
pub fn label_font(ctx: &egui::Context, size: f32) -> egui::FontId {
    let font = type_face::semibold(size);
    if ctx.fonts(|f| f.families().contains(&font.family)) { font } else { egui::FontId::proportional(size) }
}

/// The ids FieldCraft words its own way although the kit's shared catalogue has them: the window
/// is Settings in FieldCraft, Preferences in SolidCraft. Every other id is in FieldCraft's
/// catalogue or in the kit's, never in both.
pub const SHARED_OVERRIDES: [&str; 3] = ["prefs.restore_page_defaults", "prefs.search", "prefs.search_empty"];

/// A language's catalogue text: FieldCraft's `messages` with the kit's shared messages for
/// `language` merged in (`solidcraft_ui_text::merge_shared`: the words of the kit's Preferences
/// pages, the Appearance page among them); FieldCraft's own text wins for an id both have
/// ([`SHARED_OVERRIDES`]).
fn with_shared(language: &str, mut messages: solidcraft_ui_text::Messages) -> String {
    let _ = solidcraft_ui_text::merge_shared(language, &mut messages);
    serde_json::to_string(&messages).unwrap_or_default()
}

/// A translation's catalogue text: its `locales/<language>.json` and the kit's shared messages.
fn translation(language: &str, own: &str) -> String {
    with_shared(language, serde_json::from_str(own).unwrap_or_default())
}

/// FieldCraft's English text for the kit's message ids (its tooltips, history controls, view
/// compass): the kit reads every one through `solidcraft_ui_text`, and an id with no catalogue
/// reads as itself.
/// The catalogue's text: `locales/en.json`, with the workspaces' lines and tab lists from the
/// capability catalogue (`crate::toolbar::workspace_ids`) and the kit's shared English.
static ENGLISH_SOURCE: std::sync::LazyLock<String> = std::sync::LazyLock::new(|| {
    let mut messages: solidcraft_ui_text::Messages = serde_json::from_str(include_str!("../locales/en.json")).unwrap_or_default();
    for w in fieldcraft_engine::catalogue::Workspace::ALL {
        let (about, tabs) = crate::toolbar::workspace_ids(w);
        messages.insert(about.into(), w.about().into());
        messages.insert(tabs.into(), w.tabs().iter().map(|t| t.label()).collect::<Vec<_>>().join(" · "));
    }
    with_shared("en", messages)
});
static FRENCH_SOURCE: std::sync::LazyLock<String> = std::sync::LazyLock::new(|| translation("fr", include_str!("../locales/fr.json")));
static HEBREW_SOURCE: std::sync::LazyLock<String> = std::sync::LazyLock::new(|| translation("he", include_str!("../locales/he.json")));
#[cfg(not(target_arch = "wasm32"))]
static KOREAN_SOURCE: std::sync::LazyLock<String> = std::sync::LazyLock::new(|| translation("ko", include_str!("../locales/ko.json")));
static ENGLISH: std::sync::LazyLock<solidcraft_ui_text::Catalog> =
    std::sync::LazyLock::new(|| solidcraft_ui_text::Catalog::new("en", "English", ENGLISH_SOURCE.as_str()));
static FRENCH: std::sync::LazyLock<solidcraft_ui_text::Catalog> =
    std::sync::LazyLock::new(|| solidcraft_ui_text::Catalog::new("fr", "Français", FRENCH_SOURCE.as_str()));
static HEBREW: std::sync::LazyLock<solidcraft_ui_text::Catalog> =
    std::sync::LazyLock::new(|| solidcraft_ui_text::Catalog::new("he", "עברית", HEBREW_SOURCE.as_str()));
#[cfg(not(target_arch = "wasm32"))]
static KOREAN: std::sync::LazyLock<solidcraft_ui_text::Catalog> =
    std::sync::LazyLock::new(|| solidcraft_ui_text::Catalog::new("ko", "한국어", KOREAN_SOURCE.as_str()));
/// The catalogues installed, as `i18n::LANGUAGES` lists them: Korean on the desktop only.
#[cfg(not(target_arch = "wasm32"))]
static MESSAGES: std::sync::LazyLock<[&'static solidcraft_ui_text::Catalog; 4]> =
    std::sync::LazyLock::new(|| [&*ENGLISH, &*FRENCH, &*HEBREW, &*KOREAN]);
#[cfg(target_arch = "wasm32")]
static MESSAGES: std::sync::LazyLock<[&'static solidcraft_ui_text::Catalog; 3]> = std::sync::LazyLock::new(|| [&*ENGLISH, &*FRENCH, &*HEBREW]);

/// Noto Sans Hebrew Regular (SIL OFL 1.1, `fonts/NotoSansHebrew-OFL.txt`), embedded on every
/// platform so Hebrew text draws the same on desktop and web.
const NOTO_SANS_HEBREW: &[u8] = include_bytes!("../fonts/NotoSansHebrew-Regular.ttf");

/// Add the embedded Hebrew face to `fonts` as the kit's Hebrew fallback, last in every sans family
/// and in the monospace family.
fn install_hebrew_fallback(fonts: &mut egui::FontDefinitions) {
    fonts.font_data.insert(type_face::HEBREW_FALLBACK.to_owned(), std::sync::Arc::new(egui::FontData::from_static(NOTO_SANS_HEBREW)));
    for family in type_face::sans_families().into_iter().chain(std::iter::once(egui::FontFamily::Monospace)) {
        fonts.families.entry(family).or_default().push(type_face::HEBREW_FALLBACK.to_owned());
    }
}

/// SolidCraft's look installed into the kit, once per process: FieldCraft's icon set (SolidCraft's
/// with ours, [`crate::icons::SET`]), SolidCraft's code-drawn glyphs and its built-in themes, and
/// FieldCraft's text for the kit's messages.
pub fn install_look() {
    solidcraft_ui_text::install(&*MESSAGES);
    crate::icons::install();
    solidcraft_look::glyphs::install();
    solidcraft_look::themes::install();
}

/// Style the context for FieldCraft's own dark or light theme: SolidCraft's look installed in the
/// kit, with FieldCraft's tokens (SolidCraft's chrome, FieldCraft's purple, neutral selection and
/// hover) and the icons in their artwork's own colours, each in FieldCraft's purple accent;
/// the kit's visuals from them, and SolidCraft's interface faces (IBM Plex) plus Hebrew font
/// fallback ([`style`]). A helper for tests and simple hosts (a test's context, a tool that draws
/// one theme): it takes no Appearance settings, sets no colour vision, scale or window
/// theme, and resets what [`apply_appearance`] set. The window puts the Appearance settings into
/// effect with [`apply_appearance`], which gives the same for the default ones.
pub fn apply(ctx: &egui::Context, dark: bool) {
    install_look();
    kit_theme::set_dark(dark);
    kit_theme::set_custom(Some(kit_theme::Custom { dark, tokens: kit(dark) }));
    kit_theme::set_vision(kit_theme::ColorVision::Off);
    kit_icons::set_theme_palette(None);
    set_live(None);
    style(ctx, dark);
}

/// Give `ctx` the visuals of the theme the kit's state holds now ([`apply`] or
/// [`apply_appearance`] set it), with SolidCraft's interface faces and the Hebrew fallback. egui
/// draws selected labels' text and links in the accent's ink, which reads on the selection fill and
/// on panels. An offscreen context (`ui.capture`) is styled with it too.
pub fn style(ctx: &egui::Context, dark: bool) {
    let mut fonts = solidcraft_look::fonts::definitions();
    install_hebrew_fallback(&mut fonts);
    solidcraft_look::fonts::apply(ctx, fonts);
    kit_theme::apply(ctx);
    let (k, ink) = (kit_theme::Tokens::get(), Tokens::get(dark).accent_ink);
    ctx.global_style_mut(|s| {
        s.visuals.selection.stroke.color = ink;
        s.visuals.hyperlink_color = ink;
        // A plain egui field outside the kit's forms keeps an outline at rest, as the kit's do.
        s.visuals.widgets.inactive.bg_stroke = k.control_border_stroke(k.control_border);
    });
    ctx.data_mut(|d| d.insert_temp(styled_id(), Styled::now(dark)));
}

/// Where a context records what [`style`] styled it with ([`Styled`]).
fn styled_id() -> egui::Id {
    egui::Id::unique("fc_appearance_styled")
}

/// What a context was styled with. The theme state is the thread's, shared by every context on
/// it, so a context is styled again whenever the state differs from what it was styled with, not
/// only when this frame changed it: the offscreen capture's context, reused after the window's
/// context took a new theme; a test's context made after the state was set.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Styled {
    dark: bool,
    custom: Option<kit_theme::Custom>,
    vision: kit_theme::ColorVision,
    icons: Option<(bool, kit_icons::Palette)>,
    revision: u64,
}

impl Styled {
    /// The thread's theme state now.
    fn now(dark: bool) -> Styled {
        Styled { dark, custom: kit_theme::custom(), vision: kit_theme::vision(), icons: kit_icons::theme_palette_state(), revision: revision() }
    }
}

thread_local! {
    /// FieldCraft's own colours with the chrome of the theme in effect, while a theme file or a
    /// colour vision mode stands in for FieldCraft's Light or Dark ([`apply_appearance`]); `None`
    /// while FieldCraft's own palettes are in effect, which [`Tokens::get`] gives as constants.
    static LIVE: std::cell::Cell<Option<(bool, Tokens)>> = const { std::cell::Cell::new(None) };
    /// Counts the changes of [`LIVE`] ([`revision`]).
    static REVISION: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// Put `live` in effect as [`Tokens::get`]'s colours; whether that changed them.
fn set_live(live: Option<(bool, Tokens)>) -> bool {
    let changed = LIVE.replace(live) != live;
    if changed {
        REVISION.set(REVISION.get().wrapping_add(1));
    }
    changed
}

/// Which colours [`Tokens::get`] gives, as a number that changes with them: what is built in
/// FieldCraft's colours (the scene, the symbols) keys on it with the theme's dark or light.
pub fn revision() -> u64 {
    REVISION.get()
}

/// Thread-local theme state saved around an offscreen capture so the live window's palette stays
/// intact when the capture renders a pending Appearance change.
#[derive(Clone, Copy)]
pub(crate) struct LiveState {
    dark: bool,
    custom: Option<kit_theme::Custom>,
    vision: kit_theme::ColorVision,
    icons: Option<(bool, kit_icons::Palette)>,
    live: Option<(bool, Tokens)>,
}

/// Snapshot the thread-local theme and icon palette before an offscreen capture.
pub(crate) fn snapshot_live() -> LiveState {
    LiveState {
        dark: kit_theme::is_dark(),
        custom: kit_theme::custom(),
        vision: kit_theme::vision(),
        icons: kit_icons::theme_palette_state(),
        live: LIVE.get(),
    }
}

/// Restore the thread-local theme and icon palette after an offscreen capture.
pub(crate) fn restore_live(state: LiveState) {
    kit_theme::set_dark(state.dark);
    kit_theme::set_custom(state.custom);
    kit_theme::set_vision(state.vision);
    kit_icons::set_theme_palette(state.icons);
    set_live(state.live);
}

/// Where the kit's [`themes::apply_appearance`] keeps the appearance it last asked of a native
/// window (`prefs_appearance_themes.rs`, `WINDOW_THEME`). FieldCraft's own Light and Dark tell the
/// window through the same record, so switching between them and a theme file never leaves the
/// window on a stale appearance.
const WINDOW_THEME: &str = "sc_appearance_window_theme";

/// `settings` as this version can put them into effect: a theme it does not have (a hand-edited
/// id, or a theme file a newer FieldCraft offers) reads as the default theme, Dark.
fn known(settings: &AppearanceSettings) -> AppearanceSettings {
    let mut s = settings.clone();
    if !theme_known(&s.theme, true) {
        s.theme = AppearanceSettings::default().theme;
    }
    s
}

/// Whether `id` names a theme FieldCraft offers: Light, Dark, a built-in theme file, and, where a
/// theme may follow the operating system (`system`), that.
pub fn theme_known(id: &str, system: bool) -> bool {
    install_look();
    matches!(id, "light" | "dark") || (system && id == SYSTEM_THEME) || theme_files::find(id, &[]).is_some()
}

/// Whether the theme `settings` choose is dark, the operating system being dark (`system_dark`)
/// or light: the kit's rule ([`themes::theme_dark`]).
pub fn appearance_dark(settings: &AppearanceSettings, system_dark: bool) -> bool {
    let s = known(settings);
    themes::theme_dark(themes::active_id(&s, &[], system_dark), &[])
}

/// The icon palette for the theme in effect: a theme file's own; FieldCraft's Light and Dark draw
/// every icon in its artwork's colours, as the icon library has them (the owner, 2026-12-11).
fn theme_icons(dark: bool, file: Option<&ThemeFile>) -> Option<(bool, kit_icons::Palette)> {
    file.and_then(|file| theme_files::resolve_icon_palette(file, &BTreeMap::new())).map(|p| (dark, p))
}

/// Tell the native window of `ctx`'s viewport to follow the system while `settings` follow it,
/// else to take the theme's tone (`dark`), and only when that changes: the kit's
/// [`themes::sync_window_theme`], with what was last asked kept per viewport in the record the
/// kit's [`themes::apply_appearance`] keeps. `sync_window_theme` turns egui's own window sync off
/// for every window, so each native window FieldCraft opens (a popped-out panel) is told too.
pub fn sync_window(ctx: &egui::Context, settings: &AppearanceSettings, dark: bool) {
    let key = egui::Id::unique((WINDOW_THEME, ctx.viewport_id()));
    let mut window = ctx.data(|d| d.get_temp::<egui::SystemTheme>(key));
    let asked = window;
    themes::sync_window_theme(ctx, known(settings).follows_system(), dark, &mut window);
    if window != asked
        && let Some(window) = window
    {
        ctx.data_mut(|d| d.insert_temp(key, window));
    }
}

/// FieldCraft's own Light or Dark, put into effect as the kit's [`themes::apply_appearance`] puts a
/// theme in: SolidCraft's chrome with FieldCraft's purple ([`kit`]) as its palette; colour
/// vision, the native window's appearance and the interface scale. The visuals are set again only
/// when what they follow changed.
fn own_theme(ctx: &egui::Context, settings: &AppearanceSettings, system_dark: bool) -> AppliedAppearance {
    let dark = themes::theme_dark(themes::active_id(settings, &[], system_dark), &[]);
    let changed = kit_theme::set_custom(Some(kit_theme::Custom { dark, tokens: kit(dark) }));
    let restyled = changed || kit_theme::is_dark() != dark || kit_theme::vision() != settings.color_vision;
    if restyled {
        kit_theme::set_dark(dark);
        kit_theme::set_vision(settings.color_vision);
        kit_theme::apply(ctx);
    }
    sync_window(ctx, settings, dark);
    apply_ui_scale(ctx, settings.ui_scale);
    AppliedAppearance { dark, restyled }
}

/// The host's look put into effect as [`own_theme`] puts FieldCraft's in: its tokens as the kit's
/// palette, dark or light as it is, and no colour vision mode of FieldCraft's on top (the host's is
/// in its colours already).
/// The look of the app FieldCraft is docked in (craft-dock feature `look`): its palette, and its
/// icon colours (`None`: the built-in ones).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HostLook {
    pub custom: kit_theme::Custom,
    pub icons: Option<kit_icons::Palette>,
}

fn host_theme(ctx: &egui::Context, settings: &AppearanceSettings, host: &kit_theme::Custom) -> AppliedAppearance {
    let dark = host.dark;
    let changed = kit_theme::set_custom(Some(*host));
    let restyled = changed || kit_theme::is_dark() != dark || kit_theme::vision() != kit_theme::ColorVision::Off;
    if restyled {
        kit_theme::set_dark(dark);
        kit_theme::set_vision(kit_theme::ColorVision::Off);
        kit_theme::apply(ctx);
    }
    sync_window(ctx, settings, dark);
    apply_ui_scale(ctx, settings.ui_scale);
    AppliedAppearance { dark, restyled }
}

/// Put the Appearance page's `settings` into effect on `ctx`, once a frame, the operating system
/// being dark (`system_dark`) or light. A built-in theme file (SolidCraft's look) goes through the
/// kit's [`themes::apply_appearance`]; Light and Dark are FieldCraft's own ([`kit`]: SolidCraft's
/// chrome with FieldCraft's purple and neutral selection and hover), put in by the same rules, so the default settings look as FieldCraft
/// always has. Either way: colour vision, the native
/// window following the system while the theme does, the interface scale, the icons' palette,
/// and [`Tokens::get`] reading the theme's chrome while a file or a colour vision mode is in
/// effect. FieldCraft's own colours (the result contours, elements, setup symbols and
/// selection) keep theirs in every mode. `restyled` says the visuals were set again on `ctx` this
/// frame: when the state changed, or `ctx` was styled with another (a reused offscreen context).
pub fn apply_appearance(ctx: &egui::Context, settings: &AppearanceSettings, system_dark: bool) -> AppliedAppearance {
    apply_appearance_in(ctx, settings, system_dark, None)
}

/// [`apply_appearance`] inside another app that gives FieldCraft its look (`host`, craft-dock
/// feature `look`: the host's kit tokens as it resolved them, its colour vision mode in them): that
/// look takes the place of the Appearance page's theme and colour vision, as a theme file's would,
/// and FieldCraft's own colours keep theirs. The interface scale and the window are still the
/// page's.
pub fn apply_appearance_in(ctx: &egui::Context, settings: &AppearanceSettings, system_dark: bool, host: Option<&HostLook>) -> AppliedAppearance {
    install_look();
    let settings = known(settings);
    let file = themes::theme_file_in_effect(&settings, &[], None, system_dark).filter(|_| host.is_none());
    let applied = match (host, file) {
        (Some(host), _) => host_theme(ctx, &settings, &host.custom),
        (None, Some(_)) => themes::apply_appearance(ctx, &settings, &[], None, system_dark, |_| BTreeMap::new()),
        (None, None) => own_theme(ctx, &settings, system_dark),
    };
    let dark = applied.dark;
    let icons = kit_icons::set_theme_palette(match host {
        Some(host) => host.icons.map(|icons| (dark, icons)),
        None => theme_icons(dark, file),
    });
    let themed = host.is_some() || file.is_some() || settings.color_vision != kit_theme::ColorVision::Off;
    let live = themed.then(|| (dark, Tokens::own(dark).with_theme(&kit_theme::Tokens::get())));
    let live_changed = set_live(live);
    let stale = ctx.data(|d| d.get_temp::<Styled>(styled_id())) != Some(Styled::now(dark));
    let restyled = applied.restyled || icons || live_changed || stale;
    if restyled {
        style(ctx, dark);
    }
    AppliedAppearance { dark, restyled }
}

#[cfg(test)]
#[path = "theme_colour_tests.rs"]
mod colour_tests;

#[cfg(test)]
mod tests {
    use super::*;

    /// The visuals [`apply`] gives a context in a theme.
    pub(super) fn visuals(dark: bool) -> egui::Visuals {
        let ctx = egui::Context::default();
        apply(&ctx, dark);
        ctx.global_style().visuals.clone()
    }

    /// Empty, unfocused fields still draw an outline in either theme.
    #[test]
    fn empty_text_fields_have_a_visible_outline() {
        for dark in [false, true] {
            let ctx = egui::Context::default();
            apply(&ctx, dark);
            let mut field_rect = egui::Rect::NOTHING;
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                field_rect = ui.text_edit_singleline(&mut String::new()).rect;
            });
            out.textures_delta.clear();
            assert!(
                out.shapes.iter().any(|shape| {
                    matches!(&shape.shape, egui::Shape::Rect(rect)
                    if rect.rect == field_rect
                        && rect.stroke.width >= 1.0
                        && rect.stroke.color != Color32::TRANSPARENT
                        && rect.stroke.color != Tokens::get(dark).panel)
                }),
                "empty field has no visible outline: dark={dark}"
            );
        }
    }

    /// Title and section bands stand out from the form behind them, the title more than its
    /// sections.
    #[test]
    fn heading_bands_stand_out_in_order() {
        let luma = |c: Color32| i32::from(c.r()) * 3 + i32::from(c.g()) * 6 + i32::from(c.b());
        for t in [Tokens::light(), Tokens::dark()] {
            let off = |c: Color32| (luma(c) - luma(t.dialog_bg)).abs();
            assert!(off(t.heading_bg) > off(t.subheading_bg), "{t:?}");
            assert!(off(t.subheading_bg) > 60, "{t:?}");
        }
    }

    /// The kit's messages read as FieldCraft's text, not as their ids (the browser's eye and fold
    /// tooltips, the history controls).
    #[test]
    fn the_kits_messages_read_as_text() {
        install_look();
        for (id, text) in [("ui.hide", "Hide"), ("ui.expand", "Expand"), ("ui.history_back", "One step back (undo)")] {
            assert_eq!(solidcraft_ui_text::tr(id), text);
        }
        assert_eq!(solidcraft_ui_text::format("ui.viewport_status_clear", &[("name", "Mesh")]), "Clear Mesh");
    }

    /// The sources of the packages `crate_names` at the revision Cargo.lock pins (found through
    /// `cargo metadata` for the target being built), outside their tests (their `*_tests.rs` files
    /// and each file's `#[cfg(test)]` module, which ends the file): `(file name, code)`.
    fn kit_sources(crate_names: &[&str]) -> Vec<(String, String)> {
        let out = std::process::Command::new(env!("CARGO"))
            // Only this target's packages: an offline resolve of every platform's would need packages
            // no build here downloads (a dependency used only on another OS).
            .args([
                "metadata",
                "--format-version",
                "1",
                "--offline",
                "--filter-platform",
                env!("FIELDCRAFT_BUILD_TARGET"),
                "--manifest-path",
                concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml"),
            ])
            .output()
            .expect("cargo metadata runs");
        assert!(
            out.status.success(),
            "cargo metadata --offline needs every locked package downloaded: run `cargo fetch --locked` first ({})",
            String::from_utf8_lossy(&out.stderr)
        );
        let metadata: serde_json::Value = serde_json::from_slice(&out.stdout).expect("cargo metadata is JSON");
        let mut dirs: Vec<std::path::PathBuf> = crate_names
            .iter()
            .map(|crate_name| {
                let manifest = metadata["packages"]
                    .as_array()
                    .and_then(|p| p.iter().find(|p| p["name"] == *crate_name))
                    .and_then(|p| p["manifest_path"].as_str())
                    .unwrap_or_else(|| panic!("{crate_name} is a dependency"));
                std::path::Path::new(manifest).with_file_name("src")
            })
            .collect();
        let mut sources = Vec::new();
        while let Some(dir) = dirs.pop() {
            for entry in std::fs::read_dir(&dir).expect("the kit's sources read") {
                let path = entry.expect("a directory entry").path();
                if path.is_dir() {
                    dirs.push(path);
                    continue;
                }
                let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default().to_owned();
                if !name.ends_with(".rs") || name.ends_with("_tests.rs") || name == "tests.rs" {
                    continue;
                }
                let source = std::fs::read_to_string(&path).expect("a kit source reads");
                let code = source.split("#[cfg(test)]").next().unwrap_or_default().to_owned();
                sources.push((name, code));
            }
        }
        sources
    }

    /// The message ids starting with `prefix` (`"ui."`) written as string literals in `code`.
    fn ids_in(code: &str, prefix: &str) -> Vec<String> {
        let quoted = format!("\"{prefix}");
        let mut ids = Vec::new();
        for (at, _) in code.match_indices(&quoted) {
            let id: String = code[at + 1..].chars().take_while(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '.')).collect();
            if code[at + 1 + id.len()..].starts_with('"') {
                ids.push(id);
            }
        }
        ids
    }

    /// The `ui.…` message ids `solidcraft-ui-kit` and `solidcraft-theme` read: each `"ui.…"`
    /// literal in their sources ([`kit_sources`]).
    fn kit_message_ids() -> std::collections::BTreeSet<String> {
        // The kit's widgets and the theme's settings (colour vision) both read FieldCraft's catalogue.
        kit_sources(&["solidcraft-ui-kit", "solidcraft-theme"]).iter().flat_map(|(_, code)| ids_in(code, "ui.")).collect()
    }

    /// Every message id the kit and the theme read has English, in FieldCraft's `locales/en.json`
    /// or the kit's shared catalogue: an id with none reads as itself (`ui.history_back` on a
    /// button's tooltip).
    #[test]
    fn every_kit_message_id_has_english() {
        let mut english: solidcraft_ui_text::Messages = serde_json::from_str(include_str!("../locales/en.json")).expect("en.json is JSON");
        solidcraft_ui_text::merge_shared("en", &mut english);
        let ids = kit_message_ids();
        assert!(!ids.is_empty(), "no message id found in the kit's sources");
        let missing: Vec<&String> = ids.iter().filter(|id| !english.contains_key(id.as_str())).collect();
        assert!(missing.is_empty(), "kit message ids without English in locales/en.json or the kit's shared catalogue: {missing:?}");
    }

    /// FieldCraft's catalogues hold the kit's shared words once: an id is FieldCraft's or the
    /// kit's, but for the few FieldCraft words its own way ([`SHARED_OVERRIDES`]), in every
    /// language it has.
    #[test]
    fn the_kits_shared_words_are_merged_once() {
        for (language, own) in [
            ("en", include_str!("../locales/en.json")),
            ("fr", include_str!("../locales/fr.json")),
            ("he", include_str!("../locales/he.json")),
            ("ko", include_str!("../locales/ko.json")),
        ] {
            let mut messages: solidcraft_ui_text::Messages = serde_json::from_str(own).expect("a catalogue is JSON");
            let both = solidcraft_ui_text::merge_shared(language, &mut messages);
            let unexpected: Vec<&String> = both.iter().filter(|id| !SHARED_OVERRIDES.contains(&id.as_str())).collect();
            assert!(unexpected.is_empty(), "locales/{language}.json repeats the kit's shared ids: {unexpected:?}");
        }
    }

    /// The words of the Appearance page (each id the kit's `prefs_appearance*` sources name, and
    /// the colour vision modes), and those of the window's groups and the Navigation page that
    /// come from the kit, are installed in every language FieldCraft has, with text, translated
    /// but for the words the language spells as English does. FieldCraft's catalogues fill what
    /// the kit's shared catalogue lacks (French's theme browser).
    #[test]
    fn the_appearance_pages_words_are_in_every_language() {
        install_look();
        let mut ids: std::collections::BTreeSet<String> = kit_sources(&["solidcraft-ui-kit"])
            .iter()
            .filter(|(name, _)| name.starts_with("prefs_appearance"))
            .flat_map(|(_, code)| ["ui.", "prefs.", "policy."].into_iter().flat_map(|prefix| ids_in(code, prefix)))
            .collect();
        assert!(ids.contains("prefs.structure.appearance") && ids.contains("prefs.appearance.interface_scale"), "the page's ids are found: {ids:?}");
        ids.extend(kit_theme::ColorVision::ALL.iter().map(|m| m.label_id().to_owned()));
        ids.extend(["prefs.structure.look", "prefs.input", "prefs.mouse_heading", "prefs.wheel"].map(str::to_owned));
        let english = solidcraft_ui_text::Locale::for_language("en").catalog().messages();
        let same_as_english: [(&str, &[&str]); 3] = [
            (
                "fr",
                &[
                    "prefs.picker.standard",
                    "prefs.theme_options_badge",
                    "ui.axes",
                    "ui.colour_vision_deutan",
                    "ui.colour_vision_mode",
                    "ui.colour_vision_protan",
                    "ui.colour_vision_tritan",
                ],
            ),
            ("he", &["prefs.structure.scale_percent"]),
            ("ko", &["prefs.structure.scale_percent"]),
        ];
        for id in &ids {
            assert!(english.get(id).is_some_and(|t| !t.trim().is_empty()), "{id} has no English");
        }
        for (language, same) in same_as_english {
            let messages = solidcraft_ui_text::Locale::for_language(language).catalog().messages();
            for id in &ids {
                let text = messages.get(id).unwrap_or_else(|| panic!("{id} has no {language} text"));
                assert!(!text.trim().is_empty(), "{id} is empty in {language}");
                if !same.contains(&id.as_str()) {
                    assert_ne!(english.get(id), Some(text), "{id} is not translated in {language}");
                }
            }
        }
    }

    /// The label font is used only once the context has it; before that, the default font.
    #[test]
    fn the_label_font_falls_back_until_it_is_installed() {
        let ctx = egui::Context::default();
        let run = |ctx: &egui::Context| {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                let f = label_font(ui.ctx(), 12.0);
                // Laying text out in it never panics.
                let _ = ui.painter().layout_no_wrap("PREPARE".into(), f, Color32::WHITE);
            });
            out.textures_delta.clear();
        };
        run(&ctx);
        assert_eq!(label_font(&ctx, 12.0).family, egui::FontFamily::Proportional);
        apply(&ctx, true);
        run(&ctx);
        assert_eq!(label_font(&ctx, 12.0), type_face::semibold(12.0));
        run(&ctx);
    }

    /// Applying the theme registers the embedded Hebrew face: Hebrew draws with a glyph, never a box.
    #[test]
    fn embedded_hebrew_font_has_hebrew_glyphs() {
        let ctx = egui::Context::default();
        apply(&ctx, false);
        // Fonts take effect from the next frame.
        for _ in 0..2 {
            ctx.run_ui(egui::RawInput::default(), |_ui| {}).textures_delta.clear();
        }
        for c in 'א'..='ת' {
            assert!(ctx.fonts_mut(|f| f.has_glyph(&egui::FontId::proportional(14.0), c)), "no glyph for {c}");
        }
    }

    /// The kit draws with FieldCraft's colours once they are applied: its tokens are [`kit`]'s,
    /// in the theme applied, and the chrome FieldCraft draws itself is the same.
    #[test]
    fn the_kit_draws_with_fieldcrafts_tokens() {
        let ctx = egui::Context::default();
        for dark in [false, true] {
            apply(&ctx, dark);
            let (k, t) = (kit_theme::Tokens::get(), Tokens::get(dark));
            assert_eq!(k, kit(dark), "dark={dark}");
            assert!(kit_theme::is_dark() == dark);
            for (a, b) in [(k.accent, t.accent), (k.panel, t.panel), (k.text, t.text), (k.dialog_body, t.dialog_bg), (k.selected_ink, t.accent_ink)] {
                assert_eq!(a, b, "dark={dark}");
            }
            assert_eq!(ctx.global_style().visuals.panel_fill, t.panel, "dark={dark}");
        }
    }

    /// FieldCraft's own Light and Dark read the same from the kit's tokens as from its constants,
    /// so the colours [`Tokens::get`] gives while a theme file or a colour vision mode is in effect are made
    /// the same way as FieldCraft's own.
    #[test]
    fn fieldcrafts_tokens_read_back_from_the_kits() {
        for dark in [false, true] {
            assert_eq!(Tokens::own(dark).with_theme(&kit(dark)), Tokens::own(dark), "dark={dark}");
        }
    }

    /// One frame of `ctx` that puts `settings` into effect (the operating system dark or not):
    /// what was applied, and the appearances the native window was told to take.
    fn appearance_frame(ctx: &egui::Context, settings: &AppearanceSettings, system_dark: bool) -> (AppliedAppearance, Vec<egui::SystemTheme>) {
        let mut applied = None;
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            applied = Some(apply_appearance(ui.ctx(), settings, system_dark));
        });
        out.textures_delta.clear();
        let told = out
            .viewport_output
            .values()
            .flat_map(|v| v.commands.iter())
            .filter_map(|c| match c {
                egui::ViewportCommand::SetTheme(t) => Some(*t),
                _ => None,
            })
            .collect();
        (applied.expect("the frame ran"), told)
    }

    /// The default Appearance settings (a fresh install, an old preferences file) keep
    /// FieldCraft's look: its Dark theme (SolidCraft's chrome, FieldCraft's purple), the kit drawing with
    /// FieldCraft's tokens and FieldCraft's own colours as they were. Light likewise.
    #[test]
    fn the_default_appearance_keeps_the_dark_theme() {
        let ctx = egui::Context::default();
        let (applied, _) = appearance_frame(&ctx, &AppearanceSettings::default(), false);
        assert!(applied.dark && applied.restyled, "{applied:?}");
        assert_eq!(kit_theme::Tokens::get(), kit(true));
        assert_eq!(kit_theme::Tokens::get().accent, kit_theme::Tokens::dark().form_accent);
        assert_eq!(kit_theme::custom(), Some(kit_theme::Custom { dark: true, tokens: kit(true) }));
        assert_eq!(Tokens::get(true), Tokens::dark());
        assert_eq!(ctx.global_style().visuals.panel_fill, Tokens::dark().panel);
        assert_eq!(ctx.global_style().visuals.hyperlink_color, Tokens::dark().accent_ink);
        assert!(kit_icons::theme_palette(true).is_none(), "icons in their artwork's colours");
        let (again, _) = appearance_frame(&ctx, &AppearanceSettings::default(), false);
        assert!(!again.restyled, "nothing changed: the visuals are not set again");
        let light = AppearanceSettings { theme: "light".into(), ..AppearanceSettings::default() };
        assert!(!appearance_frame(&ctx, &light, true).0.dark);
        assert_eq!(kit_theme::Tokens::get(), kit(false));
        assert_eq!(kit_theme::Tokens::get().accent, kit_theme::Tokens::light().form_fill);
        assert_eq!(Tokens::get(false), Tokens::light());
    }

    /// What [`apply_appearance`] puts into effect follows the settings: Light or Dark, the day or
    /// night theme while the theme follows the system, colour vision, the interface scale, and a
    /// built-in theme file, whose chrome FieldCraft's own colours then read. A theme this version
    /// does not have reads as Dark.
    #[test]
    fn apply_appearance_follows_the_setting() {
        let ctx = egui::Context::default();
        let d = AppearanceSettings::default();
        let system = AppearanceSettings { theme: SYSTEM_THEME.into(), ..d.clone() };
        assert!(appearance_frame(&ctx, &system, true).0.dark, "the night theme while the system is dark");
        assert!(!appearance_frame(&ctx, &system, false).0.dark, "the day theme while it is light");
        assert!(appearance_frame(&ctx, &AppearanceSettings { theme: "neon".into(), ..d.clone() }, false).0.dark, "an unknown theme reads as Dark");

        let deutan = AppearanceSettings { color_vision: kit_theme::ColorVision::Deutan, ..d.clone() };
        assert!(appearance_frame(&ctx, &deutan, false).0.restyled);
        assert_eq!(kit_theme::vision(), kit_theme::ColorVision::Deutan);
        appearance_frame(&ctx, &d, false);
        assert_eq!(kit_theme::vision(), kit_theme::ColorVision::Off);

        // The scale takes effect at the start of the next frame (egui's zoom factor).
        let scaled = AppearanceSettings { ui_scale: 1.5, ..d.clone() };
        appearance_frame(&ctx, &scaled, false);
        appearance_frame(&ctx, &scaled, false);
        assert!((ctx.zoom_factor() - 1.5).abs() < 1e-6, "{}", ctx.zoom_factor());
        appearance_frame(&ctx, &d, false);
        appearance_frame(&ctx, &d, false);
        assert!((ctx.zoom_factor() - 1.0).abs() < 1e-6, "{}", ctx.zoom_factor());

        let file = theme_files::builtin().first().expect("solidcraft-look installs built-in themes").clone();
        let themed = AppearanceSettings { theme: file.id.clone(), ..d.clone() };
        let (applied, _) = appearance_frame(&ctx, &themed, false);
        assert_eq!(applied.dark, file.base.is_dark());
        assert!(kit_theme::custom().is_some_and(|c| c.tokens != kit(applied.dark)), "the file's palette, not FieldCraft's");
        assert_eq!(Tokens::get(applied.dark).panel, kit_theme::Tokens::get().panel, "FieldCraft's chrome reads the file's");
        appearance_frame(&ctx, &d, false);
        assert_eq!(kit_theme::custom(), Some(kit_theme::Custom { dark: true, tokens: kit(true) }), "FieldCraft's Dark again");
        assert_eq!(Tokens::get(true), Tokens::dark());
    }

    /// The native window follows the system while the theme does, else takes the theme's tone,
    /// and is told only when that changes, through the record the kit keeps for a theme file too:
    /// after a dark theme file, FieldCraft's Dark tells it nothing again.
    #[test]
    fn the_window_follows_the_theme_and_is_told_once() {
        install_look();
        let ctx = egui::Context::default();
        let d = AppearanceSettings::default();
        let told = |s: &AppearanceSettings| appearance_frame(&ctx, s, true).1;
        assert_eq!(told(&d), [egui::SystemTheme::Dark]);
        assert!(told(&d).is_empty(), "told again with nothing changed");
        assert_eq!(told(&AppearanceSettings { theme: SYSTEM_THEME.into(), ..d.clone() }), [egui::SystemTheme::SystemDefault]);
        let dark_file = theme_files::builtin().iter().find(|f| f.base.is_dark()).expect("a dark built-in theme").clone();
        assert_eq!(told(&AppearanceSettings { theme: dark_file.id.clone(), ..d.clone() }), [egui::SystemTheme::Dark]);
        assert!(told(&d).is_empty(), "the kit's record says the window is dark already");
        assert_eq!(told(&AppearanceSettings { theme: "light".into(), ..d.clone() }), [egui::SystemTheme::Light]);
    }

    /// A native window FieldCraft opens itself (a popped-out panel) is told the theme as the main
    /// window is, once, through the record [`apply_appearance`] reads.
    #[test]
    fn each_native_window_is_told_the_theme_once() {
        install_look();
        let ctx = egui::Context::default();
        let d = AppearanceSettings::default();
        let told = |settings: &AppearanceSettings, dark: bool| {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| sync_window(ui.ctx(), settings, dark));
            out.textures_delta.clear();
            out.viewport_output
                .values()
                .flat_map(|v| v.commands.iter())
                .filter_map(|c| match c {
                    egui::ViewportCommand::SetTheme(t) => Some(*t),
                    _ => None,
                })
                .collect::<Vec<egui::SystemTheme>>()
        };
        assert_eq!(told(&d, true), [egui::SystemTheme::Dark]);
        assert!(told(&d, true).is_empty(), "told once");
        let system = AppearanceSettings { theme: SYSTEM_THEME.into(), ..d.clone() };
        assert_eq!(told(&system, false), [egui::SystemTheme::SystemDefault]);
        assert!(appearance_frame(&ctx, &system, false).1.is_empty(), "the same record: not told again");
    }

    /// Every context on the thread is styled with the theme in effect, whichever context's frame
    /// changed it: the offscreen capture's, reused after the window took another theme, is styled
    /// again at its next frame, and once only.
    #[test]
    fn a_second_context_follows_a_theme_change() {
        let (window, offscreen) = (egui::Context::default(), egui::Context::default());
        let d = AppearanceSettings::default();
        appearance_frame(&window, &d, false);
        appearance_frame(&offscreen, &d, false);
        assert_eq!(offscreen.global_style().visuals.panel_fill, Tokens::dark().panel);
        let light = AppearanceSettings { theme: "light".into(), ..d.clone() };
        appearance_frame(&window, &light, false);
        let (applied, _) = appearance_frame(&offscreen, &light, false);
        assert!(applied.restyled, "the state changed since the offscreen context was styled");
        assert_eq!(offscreen.global_style().visuals.panel_fill, Tokens::light().panel);
        assert!(!appearance_frame(&offscreen, &light, false).0.restyled, "once only");
        appearance_frame(&window, &d, false);
    }

    /// Colour vision changes the interface's colours, the kit's and FieldCraft's own chrome
    /// (what is drawn in them is built again), not the results' colour scale.
    #[test]
    fn colour_vision_changes_the_interface_not_the_results() {
        let ctx = egui::Context::default();
        let d = AppearanceSettings::default();
        appearance_frame(&ctx, &d, false);
        let before = revision();
        let tritan = AppearanceSettings { color_vision: kit_theme::ColorVision::Tritan, ..d.clone() };
        assert!(appearance_frame(&ctx, &tritan, false).0.restyled);
        assert_ne!(revision(), before, "what is drawn in FieldCraft's colours is built again");
        let (t, k) = (Tokens::get(true), kit_theme::Tokens::get());
        assert_eq!((t.error, t.warm), (k.error, k.warning), "FieldCraft's chrome reads the mode's");
        assert_eq!((t.contour, t.contour_over), (Tokens::dark().contour, Tokens::dark().contour_over), "the results' scale is kept");
        appearance_frame(&ctx, &d, false);
        assert_eq!(Tokens::get(true), Tokens::dark());
    }

    /// `apply` resets the kit's colour-vision mode after `apply_appearance` enabled one on the
    /// same thread, so both the kit's and FieldCraft's token lookups use the built-in palette.
    #[test]
    fn apply_clears_color_vision_after_apply_appearance() {
        let ctx = egui::Context::default();
        let tritan = AppearanceSettings { color_vision: kit_theme::ColorVision::Tritan, ..AppearanceSettings::default() };
        appearance_frame(&ctx, &tritan, false);
        assert_eq!(kit_theme::vision(), kit_theme::ColorVision::Tritan);

        let simple = egui::Context::default();
        apply(&simple, true);
        assert_eq!(kit_theme::vision(), kit_theme::ColorVision::Off);
        assert_eq!(kit_theme::Tokens::get(), kit(true));
        assert_eq!(Tokens::get(true), Tokens::dark());
    }

    /// Setup symbols differ from every element colour and from each other, and stand out from
    /// the viewport background.
    #[test]
    fn symbol_colours_stand_out() {
        let luma = |c: Color32| i32::from(c.r()) * 3 + i32::from(c.g()) * 6 + i32::from(c.b());
        let far = |a: Color32, b: Color32| {
            (i32::from(a.r()) - i32::from(b.r())).abs() + (i32::from(a.g()) - i32::from(b.g())).abs() + (i32::from(a.b()) - i32::from(b.b())).abs()
        };
        for dark in [true, false] {
            let t = Tokens::get(dark);
            let symbols = [t.glyph_constraint, t.glyph_load, t.glyph_interaction, t.glyph_contact, t.glyph_thermal];
            for (i, s) in symbols.iter().enumerate() {
                assert!((luma(*s) - luma(t.viewport_bottom)).abs() > 400 || far(*s, t.viewport_bottom) > 250, "{s:?} dark={dark}");
                for k in ElementKind::ALL {
                    assert!(far(*s, t.element(k)) > 90, "{s:?} vs {k:?} dark={dark}");
                }
                for o in symbols.iter().skip(i + 1) {
                    assert!(far(*s, *o) > 90, "{s:?} vs {o:?} dark={dark}");
                }
            }
        }
    }

    /// Streamlines in one colour (the legend showing pressure) stand out from the viewport
    /// background in both themes (#193 review: they were near-black on the dark one).
    #[test]
    fn streamlines_stand_out_from_the_background() {
        let luma = |c: Color32| i32::from(c.r()) * 3 + i32::from(c.g()) * 6 + i32::from(c.b());
        for dark in [true, false] {
            let t = Tokens::get(dark);
            for bg in [t.viewport_top, t.viewport_bottom] {
                assert!((luma(t.streamline) - luma(bg)).abs() > 1200, "dark={dark}");
            }
            assert_eq!(t.palette().streamline, rgb(t.streamline));
        }
    }

    /// The selection and hover colours differ from each other, from every element, geometry,
    /// node and symbol colour, and from the background.
    #[test]
    fn selection_colours_stand_out() {
        let far = |a: Color32, b: Color32| {
            (i32::from(a.r()) - i32::from(b.r())).abs() + (i32::from(a.g()) - i32::from(b.g())).abs() + (i32::from(a.b()) - i32::from(b.b())).abs()
        };
        for dark in [true, false] {
            let t = Tokens::get(dark);
            assert!(far(t.pick_selected, t.pick_hover) > 90, "dark={dark}");
            for c in [t.pick_selected, t.pick_hover] {
                let others = [
                    t.geometry,
                    t.node,
                    t.glyph_constraint,
                    t.glyph_load,
                    t.glyph_interaction,
                    t.glyph_contact,
                    t.glyph_thermal,
                    t.viewport_bottom,
                    t.mesh_edge,
                ];
                for o in others.into_iter().chain(ElementKind::ALL.map(|k| t.element(k))) {
                    assert!(far(c, o) > 100, "{c:?} vs {o:?} dark={dark}");
                }
            }
        }
    }

    /// Every element kind has a colour, and edges stand out from the faces they lie on.
    #[test]
    fn element_colours_contrast_with_edges() {
        let luma = |c: Color32| u32::from(c.r()) * 3 + u32::from(c.g()) * 6 + u32::from(c.b());
        for dark in [true, false] {
            let t = Tokens::get(dark);
            for k in ElementKind::ALL {
                assert!(luma(t.element(k)) > luma(t.mesh_edge) + 600, "{k:?} dark={dark}");
            }
        }
    }
}
