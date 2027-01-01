//! Settings › 3D Mouse: switching the 3D mouse (SpaceMouse) on and off, its speed and
//! sensitivities, what each button does, per-motion invert, sensitivity and off switches with a
//! live meter of what the cap reads, the response curve, dead zone and smoothing, dominant axis,
//! locks and the axis mapping.
//!
//! The Buttons section lists the connected device's buttons by what is printed on them (for the
//! devices SolidCraft's table measured; a number otherwise), every button that has a default or a
//! choice, and every button up to the highest one pressed since the device connected, so a
//! two-button SpaceMouse shows two rows and an Enterprise its keys up to 32. Each row picks a
//! [`ButtonAction`]; picking the device's default removes the choice.
//!
//! The settings are [`DevicePrefs`] (`fieldcraft-spacemouse`): kept in the preferences file
//! ([`crate::files::Prefs::spacemouse`]), mirrored in the session for the `view.spacemouse.*`
//! commands ([`fieldcraft_engine::Session::spacemouse`]) and applied to the device's navigator
//! live ([`crate::spacemouse::Nav::configure`]): a change takes effect on the next frame without a
//! jump, since the motion processor keeps its smoothing state. A command's change reaches the
//! window through [`ModelApp::sync_spacemouse`] once a frame.
//!
//! The page is drawn with the kit's `settings_*` helpers only, like every Settings page, in words
//! from `locales/en.json` (`settings.mouse3d*`). What the page decides (the sensitivity groups, the
//! meter, the device's status) are plain functions, tested without a window.

use fieldcraft_spacemouse::{AxisMapping, ButtonAction, ButtonDefaults, ButtonMap, DevicePrefs, DominantAxis, MotionLock, Settings};
use serde_json::{Value, json};
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;
use solidcraft_ui_text::{tr, tr_by_id};

use crate::ModelApp;

/// What a button is called on the page.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ButtonName {
    /// The text printed on the key (`Fit`, `T`, `Esc`): shown as it is printed.
    Text(&'static str),
    /// The roll arrow.
    Roll,
    /// The padlock.
    Lock,
    /// A key that was not measured: its number.
    Number(u8),
}

impl ButtonName {
    /// The name in the user's language.
    pub fn shown(self) -> String {
        match self {
            ButtonName::Text(text) => text.to_string(),
            ButtonName::Roll => tr("settings.mouse3d_button_roll").to_string(),
            ButtonName::Lock => tr("settings.mouse3d_button_lock").to_string(),
            ButtonName::Number(n) => solidcraft_ui_text::format("settings.mouse3d_button_number", &[("n", &n.to_string())]),
        }
    }
}

/// The words for an action (the Buttons list and the 3D mouse menu).
pub const fn action_label(a: ButtonAction) -> &'static str {
    match a {
        ButtonAction::None => "settings.mouse3d_action_none",
        ButtonAction::Menu => "settings.mouse3d_action_menu",
        ButtonAction::Fit => "settings.mouse3d_action_fit",
        ButtonAction::ViewFront => "settings.mouse3d_action_view_front",
        ButtonAction::ViewBack => "settings.mouse3d_action_view_back",
        ButtonAction::ViewTop => "settings.mouse3d_action_view_top",
        ButtonAction::ViewBottom => "settings.mouse3d_action_view_bottom",
        ButtonAction::ViewLeft => "settings.mouse3d_action_view_left",
        ButtonAction::ViewRight => "settings.mouse3d_action_view_right",
        ButtonAction::ViewIso => "settings.mouse3d_action_view_iso",
        ButtonAction::RotationLock => "settings.mouse3d_action_rotation_lock",
        ButtonAction::PanLock => "settings.mouse3d_action_pan_lock",
    }
}

/// One row of the Buttons list.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ButtonRow {
    pub number: u8,
    pub name: ButtonName,
    /// What it does now (the user's choice, else the default).
    pub action: ButtonAction,
    /// What the device does with it by default.
    pub default: ButtonAction,
    /// Held down now.
    pub held: bool,
}

/// The device's buttons as the Buttons list shows them, lowest first: its `measured` keys, the
/// buttons with a default or a choice, and every button up to `highest` (the highest pressed).
/// `name` names a button; `held` says whether one is down.
pub fn button_rows(
    measured: &[u8],
    highest: u8,
    map: &ButtonMap,
    defaults: &ButtonDefaults,
    name: impl Fn(u8) -> ButtonName,
    held: impl Fn(u8) -> bool,
) -> Vec<ButtonRow> {
    let max = highest.min(fieldcraft_spacemouse::MAX_BUTTON);
    let mut numbers: Vec<u8> = measured
        .iter()
        .copied()
        .chain(defaults.assigned())
        .chain(map.iter().map(|(n, _)| n))
        .chain(1..=max)
        .filter(|n| (1..=fieldcraft_spacemouse::MAX_BUTTON).contains(n))
        .collect();
    numbers.sort_unstable();
    numbers.dedup();
    numbers
        .into_iter()
        .map(|n| ButtonRow { number: n, name: name(n), action: map.action(n, defaults), default: defaults.get(n), held: held(n) })
        .collect()
}

/// `map` with button `number` set to `action`: picking the default removes the choice, so a
/// later change of the device's defaults still reaches it.
pub fn choose(map: &mut ButtonMap, number: u8, action: ButtonAction, default: ButtonAction) {
    let _ = map.set(number, (action != default).then_some(action));
}

/// The channels one sensitivity slider sets together.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Group {
    Pan,
    Zoom,
    Rotate,
}

impl Group {
    pub const ALL: [Group; 3] = [Group::Pan, Group::Zoom, Group::Rotate];

    /// Its channels, as indices into [`fieldcraft_spacemouse::Channels::to_array`].
    pub const fn channels(self) -> &'static [usize] {
        match self {
            Group::Pan => &[0, 1],
            Group::Zoom => &[2],
            Group::Rotate => &[3, 4, 5],
        }
    }

    fn label(self) -> &'static str {
        match self {
            Group::Pan => "settings.mouse3d_pan",
            Group::Zoom => "settings.mouse3d_zoom",
            Group::Rotate => "settings.mouse3d_rotate",
        }
    }

    fn hint(self) -> &'static str {
        match self {
            Group::Pan => "settings.mouse3d_pan_hint",
            Group::Zoom => "settings.mouse3d_zoom_hint",
            Group::Rotate => "settings.mouse3d_rotate_hint",
        }
    }
}

/// Largest sensitivity (and overall speed), as [`Settings::validate`] takes it.
pub const MAX_GAIN: f64 = 10.0;

/// A group's sensitivity as its slider shows it: the mean of its channels' (they differ only
/// when set one by one in the motion table or by `view.spacemouse.set`).
pub fn group_gain(s: &Settings, group: Group) -> f64 {
    let gain = s.gain.to_array();
    let channels = group.channels();
    channels.iter().map(|c| gain[*c]).sum::<f64>() / channels.len() as f64
}

/// Set every channel of `group` to `value` (clamped to 0 to [`MAX_GAIN`]; a non-finite value
/// changes nothing).
pub fn set_group_gain(s: &mut Settings, group: Group, value: f64) {
    if !value.is_finite() {
        return;
    }
    let mut gain = s.gain.to_array();
    for c in group.channels() {
        gain[*c] = value.clamp(0.0, MAX_GAIN);
    }
    s.gain = fieldcraft_spacemouse::Channels::from_array(gain);
}

/// The motions of the table, in channel order, with their hover text.
pub const MOTIONS: [(&str, &str); 6] = [
    ("settings.mouse3d_pan_x", "settings.mouse3d_pan_x_hint"),
    ("settings.mouse3d_pan_y", "settings.mouse3d_pan_y_hint"),
    ("settings.mouse3d_zoom_axis", "settings.mouse3d_zoom_axis_hint"),
    ("settings.mouse3d_tilt", "settings.mouse3d_tilt_hint"),
    ("settings.mouse3d_spin", "settings.mouse3d_spin_hint"),
    ("settings.mouse3d_roll", "settings.mouse3d_roll_hint"),
];

/// The roll channel: it rolls the view only with Settings › Navigation's Free orbit style; with
/// the turntable the view stays upright and the row is not shown.
pub const ROLL: usize = 5;

/// What each motion's meter shows for the device axes `axes` (`[tx, ty, tz, rx, ry, rz]`,
/// 1.0 = a firm push): the axis that drives the motion under `s.mapping`, with its sign and the
/// motion's invert, so the bar moves the way the view will. Clamped to -1..1; non-finite reads 0.
pub fn meters(axes: [f64; 6], s: &Settings) -> [f32; 6] {
    let mapped = s.mapping.map(axes);
    let invert = s.invert.to_array();
    std::array::from_fn(|c| {
        let v = if invert[c] { -mapped[c] } else { mapped[c] };
        if v.is_finite() { v.clamp(-1.0, 1.0) as f32 } else { 0.0 }
    })
}

/// Where the 3D mouse stands, for the page and `ui.inspect`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DeviceStatus {
    /// This build reads no device (the browser, tests).
    Unavailable,
    /// Switched off in Settings: no device is opened.
    Off,
    /// On, but no device is connected (the reader keeps looking).
    Searching,
    /// On, but the device reader could not be started (nothing is looking); changing a setting,
    /// or switching the 3D mouse off and on, tries again.
    Failed,
    /// On and reading this device.
    Connected(String),
}

impl DeviceStatus {
    /// What it is called in `ui.inspect`.
    pub fn id(&self) -> &'static str {
        match self {
            DeviceStatus::Unavailable => "unavailable",
            DeviceStatus::Off => "off",
            DeviceStatus::Searching => "searching",
            DeviceStatus::Failed => "failed",
            DeviceStatus::Connected(_) => "connected",
        }
    }

    /// The device row's text and badge.
    fn shown(&self) -> (String, &'static str, kit::SettingsBadgeTone) {
        match self {
            DeviceStatus::Unavailable => (tr("settings.mouse3d_none").into(), "settings.mouse3d_unavailable", kit::SettingsBadgeTone::Neutral),
            DeviceStatus::Off => (tr("settings.mouse3d_none").into(), "settings.mouse3d_off", kit::SettingsBadgeTone::Neutral),
            DeviceStatus::Searching => (tr("settings.mouse3d_none").into(), "settings.mouse3d_searching", kit::SettingsBadgeTone::Warning),
            DeviceStatus::Failed => (tr("settings.mouse3d_none").into(), "settings.mouse3d_failed", kit::SettingsBadgeTone::Warning),
            DeviceStatus::Connected(name) => (name.clone(), "settings.mouse3d_connected", kit::SettingsBadgeTone::Success),
        }
    }
}

/// The device's status from what the app knows: whether it reads a device at all, whether the
/// user switched it on, and the device connected now.
pub fn device_status(available: bool, enabled: bool, device: Option<&str>) -> DeviceStatus {
    match (available, enabled, device) {
        (false, ..) => DeviceStatus::Unavailable,
        (true, false, _) => DeviceStatus::Off,
        (true, true, None) => DeviceStatus::Searching,
        (true, true, Some(name)) => DeviceStatus::Connected(name.to_string()),
    }
}

impl ModelApp {
    /// The 3D mouse settings in effect.
    pub fn spacemouse_prefs(&self) -> &DevicePrefs {
        &self.prefs.spacemouse
    }

    /// Take these 3D mouse settings (sanitised): in the session, in the device's navigator at once
    /// (on or off, full scale, motion) and in the preferences file.
    pub fn set_spacemouse_prefs(&mut self, prefs: DevicePrefs) {
        self.preview_spacemouse_prefs(prefs);
        // A failed write stays pending and is tried again at the next settle or Apply.
        let _ = self.settle_spacemouse_prefs();
    }

    /// [`ModelApp::set_spacemouse_prefs`] without writing the file yet (a slider being dragged);
    /// [`ModelApp::settle_spacemouse_prefs`] writes it.
    pub(crate) fn preview_spacemouse_prefs(&mut self, prefs: DevicePrefs) {
        let prefs = prefs.sanitised();
        self.session.spacemouse = prefs;
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(nav) = self.spacemouse.as_mut() {
            nav.configure(&prefs);
        }
        if self.prefs.spacemouse != prefs {
            self.prefs.spacemouse = prefs;
            self.spacemouse_unsaved = true;
        }
    }

    /// Write the 3D mouse settings previewed since the last write, now.
    pub(crate) fn settle_spacemouse_prefs(&mut self) -> Result<(), String> {
        if std::mem::take(&mut self.spacemouse_unsaved) && self.prefs.save(self.services.prefs.as_ref()) == crate::files::PrefsSaveOutcome::Failed {
            // Kept pending: the next settle (or OK, Apply) writes it again, and they report it.
            self.spacemouse_unsaved = true;
            let failures = self.spacemouse_retry.map_or(1, |(n, _)| n.saturating_add(1));
            self.spacemouse_retry = Some((failures, web_time::Instant::now() + crate::prefs_retry_backoff(failures)));
            return Err("the 3D mouse settings could not be saved".into());
        }
        self.spacemouse_retry = None;
        Ok(())
    }

    /// [`ModelApp::settle_spacemouse_prefs`] unless a write failed a moment ago: the page settles
    /// every frame, so after a failure it waits out a growing pause before it tries again.
    pub(crate) fn settle_spacemouse_prefs_soon(&mut self, now: web_time::Instant) {
        if self.spacemouse_retry.is_none_or(|(_, next)| now >= next) {
            let _ = self.settle_spacemouse_prefs();
        }
    }

    /// Keep and apply settings a command changed in the session (`view.spacemouse.set`).
    pub(crate) fn sync_spacemouse(&mut self) {
        if self.session.spacemouse != self.prefs.spacemouse {
            let before = self.prefs.spacemouse;
            self.set_spacemouse_prefs(self.session.spacemouse);
            // A command's change while Settings is open is not the window's to undo: Cancel
            // keeps the fields it changed, and still undoes the page's own (`Edited::spacemouse`).
            if self.settings.open {
                crate::settings::record_command_spacemouse(self, &before);
            }
        }
    }

    /// Where the 3D mouse stands.
    pub fn spacemouse_status(&self) -> DeviceStatus {
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(nav) = &self.spacemouse {
            if nav.enabled() && nav.start_failed() {
                return DeviceStatus::Failed;
            }
            return device_status(true, nav.enabled(), nav.device().map(|d| d.name.as_str()));
        }
        device_status(false, self.prefs.spacemouse.enabled, None)
    }

    /// The device axes as they read now (all zero without a device).
    fn spacemouse_axes(&self) -> [f64; 6] {
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(nav) = &self.spacemouse {
            return nav.live_axes(std::time::Instant::now());
        }
        [0.0; 6]
    }

    /// The Buttons list for the device connected now ([`button_rows`]); without a device (or a
    /// build that reads none), the buttons of [`ButtonDefaults::GENERIC`] and the choices made.
    pub fn spacemouse_button_rows(&self) -> Vec<ButtonRow> {
        let map = self.prefs.spacemouse.buttons;
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(nav) = &self.spacemouse {
            let held = nav.held();
            let ids = nav.device().map(|d| (d.vendor_id, d.product_id));
            let measured = ids.map(|(v, p)| crate::spacemouse::measured_buttons(v, p)).unwrap_or_default();
            let name = |n| ids.map_or(ButtonName::Number(n), |(v, p)| crate::spacemouse::button_name(v, p, n));
            return button_rows(&measured, nav.highest_pressed(), &map, nav.button_defaults(), name, |n| held.contains(n));
        }
        button_rows(&[], 0, &map, &ButtonDefaults::GENERIC, ButtonName::Number, |_| false)
    }
}

/// The 3D mouse for `ui.inspect`: its status, the device and the settings in effect.
pub fn describe(app: &ModelApp) -> Value {
    let status = app.spacemouse_status();
    let device = match &status {
        DeviceStatus::Connected(name) => Some(name.clone()),
        _ => None,
    };
    let buttons: Vec<Value> = app
        .spacemouse_button_rows()
        .iter()
        .map(|r| json!({"button": r.number, "name": r.name.shown(), "action": r.action.id(), "default": r.default.id(), "held": r.held}))
        .collect();
    json!({"status": status.id(), "device": device, "axes": app.spacemouse_axes(), "buttons": buttons, "settings": app.spacemouse_prefs()})
}

/// The words for the 3Dconnexion driver's state (`view.spacemouse.driver.status`): what the row
/// says, `None` where there is no driver to speak of.
#[cfg(any(windows, test))]
fn driver_note(status: &str) -> Option<&'static str> {
    match status {
        "no_profile" | "profile_other" => Some("settings.mouse3d_driver_handles"),
        "profile_leaves_buttons_to_fieldcraft" => Some("settings.mouse3d_driver_leaves"),
        _ => None,
    }
}

/// What the Buttons section knows of the 3Dconnexion driver (Windows): the last status asked of
/// the engine (re-asked every few seconds, since it reads a folder). FieldCraft only reads it: the
/// user changes the driver's settings in the driver's own window.
#[cfg(windows)]
#[derive(Clone, Default)]
struct DriverState {
    at: f64,
    status: String,
}

#[cfg(windows)]
#[allow(clippy::disallowed_methods, reason = "a read of one small folder, not a long command; ModelApp::run would put every poll in the status bar")]
fn driver_state(app: &mut ModelApp, ctx: &egui::Context) -> DriverState {
    let id = egui::Id::unique("fc_mouse3d_driver_state");
    let now = ctx.input(|i| i.time);
    let mut state: DriverState = ctx.data_mut(|d| d.get_temp(id)).unwrap_or_default();
    if state.status.is_empty() || now - state.at > 3.0 {
        state.status = app
            .session
            .execute("view.spacemouse.driver.status", &json!({}))
            .ok()
            .and_then(|v| v["status"].as_str().map(str::to_string))
            .unwrap_or_else(|| "not_installed".into());
        state.at = now;
        ctx.data_mut(|d| d.insert_temp(id, state.clone()));
    }
    state
}

/// A slider row with its hover; true when it changed the value.
fn slider_row(ui: &mut egui::Ui, label: &str, hint: &str, value: &mut f64, range: std::ops::RangeInclusive<f64>, slider: kit::Slider) -> bool {
    kit::row(ui, tr(label), |ui| kit::slider(ui, value, range, slider).backing_on_hover_text(tr_by_id(hint)).changed())
}

/// Segments in a row; the chosen one is `options[selected]`. True when another was chosen.
fn segments_row(ui: &mut egui::Ui, label: &str, hint: &str, selected: &mut usize, options: &[&str]) -> bool {
    let label = tr(label);
    let changed = kit::row(ui, label, |ui| kit::settings_segments(ui, label, selected, options));
    kit::text(ui, tr(hint), kit::Text::Note(hint));
    changed
}

fn times(v: f64) -> String {
    format!("{v:.2}×")
}

fn percent(v: f64) -> String {
    format!("{:.0} %", v * 100.0)
}

const LOCKS: [MotionLock; 3] = [MotionLock::None, MotionLock::RotationOnly, MotionLock::PanOnly];
const DOMINANCE: [DominantAxis; 3] = [DominantAxis::Off, DominantAxis::Soft, DominantAxis::Strongest];
const MAPPINGS: [AxisMapping; 2] = [AxisMapping::Physical, AxisMapping::TiltTurns];

/// The Buttons section: a row per button with its action, a note, and Restore Defaults for the
/// buttons alone.
fn buttons_section(ui: &mut egui::Ui, rows: &[ButtonRow], map: &mut ButtonMap) {
    let labels: Vec<&str> = ButtonAction::ALL.iter().map(|a| tr(action_label(*a))).collect();
    let names: Vec<String> = rows.iter().map(|r| r.name.shown()).collect();
    let width = names.iter().map(|n| kit::ContentWidth::label(ui, n)).fold(0.0, f32::max);
    kit::settings_form(ui, width, |ui| {
        for (row, name) in rows.iter().zip(&names) {
            ui.push_id(("fc_mouse3d_button", row.number), |ui| {
                let mut selected = ButtonAction::ALL.iter().position(|a| *a == row.action).unwrap_or(0);
                let hint = solidcraft_ui_text::format("settings.mouse3d_button_hint", &[("default", tr(action_label(row.default)))]);
                let changed = kit::row(ui, name, |ui| {
                    let r = crate::settings::dropdown(ui, &format!("fc_settings_mouse3d_button_{}", row.number), &mut selected, &labels)
                        .backing_on_hover_text(hint);
                    if row.held {
                        kit::settings_state_badge(ui, tr("settings.mouse3d_button_held"), kit::SettingsBadgeTone::Success);
                    }
                    r.changed()
                });
                if changed && let Some(action) = ButtonAction::ALL.get(selected) {
                    choose(map, row.number, *action, row.default);
                }
            });
        }
    });
    kit::text(ui, tr("settings.mouse3d_buttons_note"), kit::Text::Note("settings.mouse3d_buttons_note"));
    kit::row(ui, "", |ui| {
        let r = kit::button(ui, tr("settings.mouse3d_buttons_reset"), kit::Button::Normal)
            .backing_on_hover_text(tr("settings.mouse3d_buttons_reset_hint"));
        if r.clicked() {
            *map = ButtonMap::EMPTY;
        }
    });
}

/// The page.
pub(crate) fn page(ui: &mut egui::Ui, app: &mut ModelApp) {
    let mut p = *app.spacemouse_prefs();
    let before = p;
    let axes = app.spacemouse_axes();
    let status = app.spacemouse_status();
    // The cap rolls the view only with Free orbit (Settings › Navigation).
    #[cfg(not(target_arch = "wasm32"))]
    let rolls = crate::spacemouse::Rotation::of(&app.ui.navigation).rolls();
    #[cfg(target_arch = "wasm32")]
    let rolls = false;
    let button_list = app.spacemouse_button_rows();
    let mut reset = false;
    #[cfg(windows)]
    let driver = driver_state(app, ui.ctx());
    kit::settings_page(ui, |ui| {
        kit::settings_heading(ui, tr("settings.mouse3d"), tr("settings.mouse3d_note"));
        kit::settings_section(ui, "device", tr("settings.mouse3d_device"), |ui| {
            kit::checkbox(ui, tr("settings.mouse3d_enabled"), &mut p.enabled).backing_on_hover_text(tr("settings.mouse3d_enabled_hint"));
            let (name, badge, tone) = status.shown();
            kit::row(ui, tr("settings.mouse3d_device_name"), |ui| {
                kit::text(ui, &name, kit::Text::Inline);
                kit::settings_state_badge(ui, tr(badge), tone);
            });
            if status == DeviceStatus::Unavailable {
                kit::text(ui, tr("settings.mouse3d_unavailable_note"), kit::Text::Note("settings.mouse3d_unavailable_note"));
            }
        });
        kit::settings_section(ui, "buttons", tr("settings.mouse3d_buttons"), |ui| {
            buttons_section(ui, &button_list, &mut p.buttons);
            #[cfg(windows)]
            {
                // 3DxWare runs its own Menu and Fit on the buttons FieldCraft also reads, unless
                // its profile for FieldCraft turns them off.
                if let Some(note) = driver_note(&driver.status) {
                    kit::row(ui, tr("settings.mouse3d_driver"), |ui| kit::text(ui, tr(note), kit::Text::Inline));
                    if note == "settings.mouse3d_driver_handles" {
                        kit::text(ui, tr("settings.mouse3d_driver_howto"), kit::Text::Note("settings.mouse3d_driver_howto"));
                    }
                }
            }
        });
        kit::settings_section(ui, "speed", tr("settings.mouse3d_speed"), |ui| {
            let labels = ["settings.mouse3d_overall", "settings.mouse3d_pan", "settings.mouse3d_zoom", "settings.mouse3d_rotate"];
            let width = labels.iter().map(|l| kit::ContentWidth::label(ui, tr_by_id(l))).fold(0.0, f32::max);
            kit::settings_form(ui, width, |ui| {
                let speed = kit::Slider { step: Some(0.05), format: times, ..Default::default() };
                slider_row(ui, "settings.mouse3d_overall", "settings.mouse3d_overall_hint", &mut p.motion.speed, 0.0..=MAX_GAIN, speed);
                for group in Group::ALL {
                    let mut gain = group_gain(&p.motion, group);
                    let slider = kit::Slider { step: Some(0.05), format: times, ..Default::default() };
                    if slider_row(ui, group.label(), group.hint(), &mut gain, 0.0..=MAX_GAIN, slider) {
                        set_group_gain(&mut p.motion, group, gain);
                    }
                }
            });
        });
        kit::settings_section(ui, "axes", tr("settings.mouse3d_axes"), |ui| {
            // A table of its own: each row is a motion, its live meter, then Invert, its
            // sensitivity and whether it is on (the kit's table, as SolidCraft v0.51.2 draws its
            // axes; the kit no longer has a dedicated axis row).
            let t = solidcraft_theme::Tokens::get();
            let columns = [
                kit::Column::new(tr("settings.mouse3d_motion"), 1.5).flex(),
                kit::Column::new(tr("settings.mouse3d_live"), 1.0).flex(),
                kit::Column::new(tr("settings.mouse3d_invert"), 0.5).flex(),
                kit::Column::new(tr("settings.mouse3d_sensitivity"), 0.0).min_content_width(t.space_24 * 2.0 + t.space_16),
                kit::Column::new(tr("settings.mouse3d_on"), 0.5).flex(),
            ];
            let shown = meters(axes, &p.motion);
            let zone = [p.motion.dead_zone as f32; 2];
            let (mut invert, mut gain, mut muted) = (p.motion.invert.to_array(), p.motion.gain.to_array(), p.motion.muted.to_array());
            kit::table_fitted(ui, "fc_mouse3d_axes", &columns, "", |ui, table| {
                table.headers(ui, |_, _| false);
                // Roll has a row only while it rolls the view (Free orbit): with the turntable it
                // would be a control that does nothing (the note under the table says so).
                for (c, (label, hint)) in MOTIONS.iter().enumerate().filter(|(c, _)| *c != ROLL || rolls) {
                    let name = tr_by_id(label);
                    ui.push_id(("fc_mouse3d_axis", c), |ui| {
                        table.row(ui, &c.to_string(), false, |row| {
                            row.cell(|ui| kit::text(ui, name, kit::Text::Cell));
                            row.cell(|ui| {
                                let (rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), t.space_14), egui::Sense::hover());
                                kit::live_axis_bar_in(ui, rect, shown[c], zone);
                            });
                            row.cell(|ui| {
                                kit::checkbox(ui, "", &mut invert[c]).backing_on_hover_text(tr_by_id(hint));
                            });
                            row.cell(|ui| {
                                kit::settings_number(ui, &mut gain[c], 0.0..=MAX_GAIN, 0.05)
                                    .backing_on_hover_text(tr("settings.mouse3d_sensitivity_hint"));
                            });
                            row.cell(|ui| {
                                let mut on = !muted[c];
                                if kit::checkbox(ui, "", &mut on).backing_on_hover_text(tr("settings.mouse3d_on_hint")).changed() {
                                    muted[c] = !on;
                                }
                            });
                        });
                    });
                }
            });
            p.motion.invert = fieldcraft_spacemouse::Channels::from_array(invert);
            p.motion.gain = fieldcraft_spacemouse::Channels::from_array(gain);
            p.motion.muted = fieldcraft_spacemouse::Channels::from_array(muted);
            let note = if rolls { "settings.mouse3d_roll_note_free" } else { "settings.mouse3d_roll_note" };
            kit::text(ui, tr_by_id(note), kit::Text::Note(note));
        });
        kit::settings_section(ui, "response", tr("settings.mouse3d_response"), |ui| {
            let labels = ["settings.mouse3d_curve", "settings.mouse3d_dead_zone"];
            let width = labels.iter().map(|l| kit::ContentWidth::label(ui, tr_by_id(l))).fold(0.0, f32::max);
            kit::settings_form(ui, width, |ui| {
                let curve = kit::Slider { step: Some(0.05), ..Default::default() };
                slider_row(ui, "settings.mouse3d_curve", "settings.mouse3d_curve_hint", &mut p.motion.curve, 0.0..=1.0, curve);
                let zone = kit::Slider { step: Some(0.01), format: percent, ..Default::default() };
                let max = fieldcraft_spacemouse::MAX_DEAD_ZONE;
                slider_row(ui, "settings.mouse3d_dead_zone", "settings.mouse3d_dead_zone_hint", &mut p.motion.dead_zone, 0.0..=max, zone);
            });
            kit::checkbox(ui, tr("settings.mouse3d_smoothing"), &mut p.motion.smoothing.enabled)
                .backing_on_hover_text(tr("settings.mouse3d_smoothing_hint"));
        });
        kit::settings_section(ui, "constraints", tr("settings.mouse3d_constraints"), |ui| {
            let options = [tr("settings.mouse3d_dominant_off"), tr("settings.mouse3d_dominant_soft"), tr("settings.mouse3d_dominant_strongest")];
            let mut selected = DOMINANCE.iter().position(|d| *d == p.motion.dominant).unwrap_or(0);
            if segments_row(ui, "settings.mouse3d_dominant", "settings.mouse3d_dominant_hint", &mut selected, &options) {
                p.motion.dominant = DOMINANCE.get(selected).copied().unwrap_or_default();
            }
            let options = [tr("settings.mouse3d_lock_none"), tr("settings.mouse3d_lock_rotate"), tr("settings.mouse3d_lock_pan")];
            let mut selected = LOCKS.iter().position(|l| *l == p.motion.lock).unwrap_or(0);
            if segments_row(ui, "settings.mouse3d_lock", "settings.mouse3d_lock_hint", &mut selected, &options) {
                p.motion.lock = LOCKS.get(selected).copied().unwrap_or_default();
            }
            let labels = [tr("settings.mouse3d_mapping_physical"), tr("settings.mouse3d_mapping_tilt")];
            let mut selected = MAPPINGS.iter().position(|m| *m == p.motion.mapping).unwrap_or(0);
            kit::row(ui, tr("settings.mouse3d_mapping"), |ui| {
                crate::settings::dropdown(ui, "fc_settings_mouse3d_mapping", &mut selected, &labels)
                    .backing_on_hover_text(tr("settings.mouse3d_mapping_hint"))
            });
            p.motion.mapping = MAPPINGS.get(selected).copied().unwrap_or_default();
        });
        kit::row(ui, "", |ui| {
            let r = kit::button(ui, tr("settings.mouse3d_reset"), kit::Button::Normal).backing_on_hover_text(tr("settings.mouse3d_reset_hint"));
            reset = r.clicked();
        });
    });
    if reset {
        p = DevicePrefs::default();
    }
    if p != before {
        app.preview_spacemouse_prefs(p);
    }
    // A slider being dragged writes the file once, when it is let go.
    if !ui.ctx().input(|i| i.pointer.any_down()) {
        // A failure stays pending, tried again after a pause (the window wakes for it); OK and
        // Apply report it.
        let now = web_time::Instant::now();
        app.settle_spacemouse_prefs_soon(now);
        if let Some((_, next)) = app.spacemouse_retry {
            ui.ctx().request_repaint_after(next.saturating_duration_since(now));
        }
    }
    // The meter follows the cap: each report wakes the window, and a reading going stale
    // (the device sends nothing at rest) needs one more frame to fall back to zero.
    if axes.iter().any(|a| *a != 0.0) {
        ui.ctx().request_repaint_after(std::time::Duration::from_millis(150));
    }
}

/// Restore Defaults on this page: every 3D mouse setting, on or off included.
pub(crate) fn defaults(app: &mut ModelApp) {
    app.set_spacemouse_prefs(DevicePrefs::default());
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_spacemouse::Channels;

    #[test]
    fn the_driver_row_says_what_the_status_means() {
        assert_eq!(driver_note("no_profile"), Some("settings.mouse3d_driver_handles"));
        assert_eq!(driver_note("profile_other"), Some("settings.mouse3d_driver_handles"));
        assert_eq!(driver_note("profile_leaves_buttons_to_fieldcraft"), Some("settings.mouse3d_driver_leaves"));
        // No driver (or an answer nobody knows): no row.
        assert_eq!(driver_note("not_installed"), None);
        assert_eq!(driver_note(""), None);
        // Every word the row uses is in both catalogues (read from the files, so the check does not
        // depend on the language the machine is set to).
        for file in [include_str!("../locales/en.json"), include_str!("../locales/he.json")] {
            let words: std::collections::HashMap<String, String> = serde_json::from_str(file).unwrap();
            for key in ["", "_handles", "_leaves", "_howto"] {
                let key = format!("settings.mouse3d_driver{key}");
                assert!(words.get(&key).is_some_and(|w| !w.is_empty()), "{key} has no words");
            }
        }
    }

    #[test]
    fn a_group_slider_sets_its_channels_and_shows_their_mean() {
        let mut s = Settings::default();
        set_group_gain(&mut s, Group::Pan, 2.5);
        assert_eq!((s.gain.pan_x, s.gain.pan_y, s.gain.zoom), (2.5, 2.5, 1.0));
        set_group_gain(&mut s, Group::Rotate, 0.5);
        assert_eq!(s.gain.to_array(), [2.5, 2.5, 1.0, 0.5, 0.5, 0.5]);
        set_group_gain(&mut s, Group::Zoom, 99.0);
        assert_eq!(s.gain.zoom, MAX_GAIN, "clamped");
        set_group_gain(&mut s, Group::Zoom, f64::NAN);
        assert_eq!(s.gain.zoom, MAX_GAIN, "a non-finite value changes nothing");
        set_group_gain(&mut s, Group::Pan, -1.0);
        assert_eq!(s.gain.pan_x, 0.0);
        s.gain = Channels::from_array([1.0, 3.0, 1.0, 1.0, 2.0, 3.0]);
        assert_eq!(group_gain(&s, Group::Pan), 2.0);
        assert_eq!(group_gain(&s, Group::Rotate), 2.0);
        assert_eq!(group_gain(&s, Group::Zoom), 1.0);
    }

    #[test]
    fn the_meter_shows_the_axis_that_drives_each_motion() {
        let s = Settings::default();
        // Push right, lift up (tz negative), push forward (ty negative).
        let m = meters([0.5, -0.25, -0.75, 0.0, 0.0, 0.0], &s);
        assert_eq!(m[0], 0.5, "pan right");
        assert_eq!(m[1], 0.75, "lifting pans up");
        assert_eq!(m[2], -0.25, "zoom follows y");
        // Twist (rz) spins in the physical mapping, tilt right (ry) in the tilt-turns one.
        let twist = meters([0.0, 0.0, 0.0, 0.0, 0.0, 0.5], &s);
        assert_eq!((twist[4], twist[5]), (-0.5, 0.0));
        let tilt_turns = Settings { mapping: AxisMapping::TiltTurns, ..s };
        let tilt = meters([0.0, 0.0, 0.0, 0.0, 0.5, 0.0], &tilt_turns);
        assert_eq!((tilt[4], tilt[5]), (0.5, 0.0));
        // Invert flips the bar; extremes and hostile values stay on the bar.
        let mut inverted = s;
        inverted.invert.pan_x = true;
        assert_eq!(meters([0.5, 0.0, 0.0, 0.0, 0.0, 0.0], &inverted)[0], -0.5);
        let m = meters([1.5, f64::NAN, f64::INFINITY, -9.0, 0.0, 0.0], &s);
        assert_eq!((m[0], m[1], m[2], m[3]), (1.0, 0.0, 0.0, -1.0));
    }

    #[test]
    fn the_device_status_follows_the_switch_and_the_device() {
        assert_eq!(device_status(false, true, Some("SpaceMouse")), DeviceStatus::Unavailable);
        assert_eq!(device_status(true, false, Some("SpaceMouse")), DeviceStatus::Off);
        assert_eq!(device_status(true, true, None), DeviceStatus::Searching);
        assert_eq!(device_status(true, true, Some("SpaceMouse Wireless")), DeviceStatus::Connected("SpaceMouse Wireless".into()));
        assert_eq!(DeviceStatus::Off.id(), "off");
    }

    fn temp_file(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("fieldcraft-mouse3d-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir.join("prefs.json")
    }

    fn app_on(file: &std::path::Path) -> ModelApp {
        let services = crate::files::Services { prefs: Some(crate::files::PrefsStore::file(file.to_path_buf())), ..Default::default() };
        ModelApp::new(fieldcraft_engine::Session::default()).with_services(services)
    }

    /// The settings survive a restart, in the preferences file and in the session.
    #[test]
    fn settings_are_kept_between_runs() {
        let file = temp_file("keep");
        let mut app = app_on(&file);
        assert_eq!(*app.spacemouse_prefs(), DevicePrefs::default());
        let mut p = DevicePrefs { enabled: false, full_scale: 420.0, ..DevicePrefs::default() };
        p.motion.speed = 3.0;
        p.motion.mapping = AxisMapping::TiltTurns;
        p.motion.lock = MotionLock::PanOnly;
        p.motion.invert.rot_y = true;
        set_group_gain(&mut p.motion, Group::Rotate, 0.5);
        app.set_spacemouse_prefs(p);
        let again = app_on(&file);
        assert_eq!(*again.spacemouse_prefs(), p);
        assert_eq!(again.session.spacemouse, p, "the commands see them too");
        // A command's change is kept the same way.
        let mut app = again;
        app.session.execute("view.spacemouse.set", &json!({"dead_zone": 0.2})).unwrap();
        app.sync_spacemouse();
        assert_eq!(app_on(&file).spacemouse_prefs().motion.dead_zone, 0.2);
        let _ = std::fs::remove_dir_all(file.parent().unwrap());
    }

    /// A damaged 3D mouse section loses only what is damaged: every readable value is kept, the
    /// rest takes its default, out-of-range numbers are clamped, and the other preferences are
    /// untouched.
    #[test]
    fn a_corrupted_section_falls_back_field_by_field() {
        let file = temp_file("corrupt");
        std::fs::write(
            &file,
            r#"{"reverse_zoom": true, "spacemouse": {"enabled": "maybe", "full_scale": 9e9, "speed": 2.5, "curve": "steep",
                "dead_zone": -4, "gain": {"zoom": 3, "pan_x": null}, "invert": [true], "lock": "everything", "mapping": "tilt_turns",
                "smoothing": {"enabled": false, "beta": "x"}, "from_the_future": {"a": 1}}}"#,
        )
        .unwrap();
        let app = app_on(&file);
        let p = app.spacemouse_prefs();
        let d = DevicePrefs::default();
        assert!(app.prefs.reverse_zoom, "the other preferences are kept");
        assert_eq!(p.enabled, d.enabled);
        assert_eq!(p.full_scale, fieldcraft_spacemouse::MAX_FULL_SCALE_COUNTS, "clamped");
        assert_eq!(p.motion.speed, 2.5);
        assert_eq!(p.motion.curve, d.motion.curve);
        assert_eq!(p.motion.dead_zone, 0.0, "clamped");
        assert_eq!((p.motion.gain.zoom, p.motion.gain.pan_x), (3.0, 1.0));
        assert_eq!(p.motion.invert, d.motion.invert);
        assert_eq!(p.motion.lock, MotionLock::None);
        assert_eq!(p.motion.mapping, AxisMapping::TiltTurns);
        assert!(!p.motion.smoothing.enabled);
        assert_eq!(p.motion.smoothing.beta, d.motion.smoothing.beta);
        assert_eq!(p.validate(), Ok(()));
        // A section that is no object at all reads as the defaults; the rest is still kept.
        for section in ["3", "\"fast\"", "[1, 2]", "null", "true"] {
            std::fs::write(&file, format!(r#"{{"reverse_zoom": true, "spacemouse": {section}}}"#)).unwrap();
            let app = app_on(&file);
            assert_eq!((*app.spacemouse_prefs(), app.prefs.reverse_zoom), (d, true), "{section}");
        }
        let _ = std::fs::remove_dir_all(file.parent().unwrap());
    }

    /// A dragged slider applies at once but writes the file once, when it is let go.
    #[test]
    fn a_preview_applies_now_and_is_written_when_settled() {
        let file = temp_file("settle");
        let mut app = app_on(&file);
        let mut p = DevicePrefs::default();
        p.motion.speed = 4.0;
        app.preview_spacemouse_prefs(p);
        assert_eq!(app.session.spacemouse.motion.speed, 4.0);
        assert_eq!(app_on(&file).spacemouse_prefs().motion.speed, 1.0, "not written yet");
        app.settle_spacemouse_prefs().unwrap();
        assert_eq!(app_on(&file).spacemouse_prefs().motion.speed, 4.0);
        let _ = std::fs::remove_dir_all(file.parent().unwrap());
    }

    #[test]
    fn the_table_names_every_channel_and_roll_is_last() {
        assert_eq!(MOTIONS.len(), Channels::splat(0).to_array().len());
        assert_eq!(MOTIONS[ROLL].0, "settings.mouse3d_roll");
        let all: Vec<usize> = Group::ALL.iter().flat_map(|g| g.channels().iter().copied()).collect();
        assert_eq!(all, [0, 1, 2, 3, 4, 5], "the groups cover every channel once");
    }
}
