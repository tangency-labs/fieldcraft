//! Settings: SolidCraft's Preferences window from the kit ([`kit::prefs_window`]) over
//! FieldCraft's own pages. The kit draws the window (page list, search with outline, Restore
//! Defaults, OK / Cancel / Apply over a snapshot); [`ModelApp`] is its [`Host`]. The pages are
//! drawn only with the kit's `settings_*` helpers, in FieldCraft's words (`locales/en.json`,
//! `settings.*`), and are grouped as SolidCraft's window groups its pages: General first on its
//! own; Appearance under Look; then Navigation ([`crate::settings_navigation`], SolidCraft's
//! Navigation page with the rows FieldCraft's view puts into effect) and the 3D Mouse page
//! ([`crate::spacemouse_settings`]); then a group of FieldCraft's own (Privacy, Updates).
//!
//! Appearance is the kit's page ([`kit::prefs_appearance_page`]): [`ModelApp`] is its
//! [`AppearanceHost`], with the settings kept in FieldCraft's preferences under the kit's keys
//! ([`Prefs::appearance`]). FieldCraft offers what it puts into effect ([`APPEARANCE_OFFERED`]):
//! the theme (Light and Dark are FieldCraft's own, then SolidCraft's built-in theme files),
//! the interface scale and colour vision; not the interface font (it has no font
//! chooser), and no theme file import (it keeps no theme files) or theme options. SolidCraft's
//! Layout and Graphics pages are CAD pages FieldCraft has no counterpart for.
//!
//! A change takes effect and is kept as it is made, through the same setters the rest of the
//! window uses ([`ModelApp::set_default_units`], [`ModelApp::set_usage`],
//! [`ModelApp::set_update_prefs`], [`ModelApp::keep_appearance`], and the preferences
//! [`ModelApp::save_prefs`] keeps); Cancel puts the snapshot back through them.

use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::{AUTO, Preset, Quantity, choices};
use serde_json::{Value, json};
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;
use solidcraft_ui_kit::prefs_appearance::{AppearanceSettings, SYSTEM_THEME, UI_SCALE};
use solidcraft_ui_kit::prefs_appearance_page::AppearanceHost;
use solidcraft_ui_kit::prefs_window::{self as window, Button, Host, HostPage, Labels, Options, Page, State};
use solidcraft_ui_text::tr;

use crate::ModelApp;
use crate::files::Prefs;
use crate::shell::{HistoryDock, WorkspaceMode};

/// The prefix of every name the window publishes (`prefs:window`, `prefs:page:General`, …): the
/// kit's settings helpers publish theirs under `prefs:` too.
pub const PREFIX: &str = "prefs";

/// The pages, in the list's order. A page's control-channel name is its handle's last part,
/// lower-cased (`general`, `appearance`, `navigation`, `mouse3d`, `privacy`, `updates`).
pub const PAGES: &[Page<ModelApp>] = &[
    Page::Host(HostPage {
        icon: kit::Icon::Kit("prefs_general"),
        label: "settings.general",
        group: None,
        handle: "prefs:page:General",
        scroll: true,
        draw: general,
        defaults: general_defaults,
    }),
    Page::Host(HostPage {
        icon: kit::Icon::Kit("prefs_appearance"),
        label: "prefs.structure.appearance",
        group: Some("prefs.structure.look"),
        handle: "prefs:page:Appearance",
        scroll: true,
        draw: appearance,
        defaults: appearance_defaults,
    }),
    Page::Host(HostPage {
        icon: kit::Icon::Kit("prefs_navigation"),
        label: "settings.navigation",
        group: Some("prefs.input"),
        handle: "prefs:page:Navigation",
        scroll: true,
        draw: crate::settings_navigation::page,
        defaults: crate::settings_navigation::defaults,
    }),
    Page::Host(HostPage {
        icon: kit::Icon::Kit("prefs_mouse3d"),
        label: "settings.mouse3d",
        group: None,
        handle: "prefs:page:Mouse3d",
        scroll: true,
        draw: crate::spacemouse_settings::page,
        defaults: crate::spacemouse_settings::defaults,
    }),
    Page::Host(HostPage {
        icon: kit::Icon::Kit("shield"),
        label: "settings.privacy",
        group: Some("settings.group_app"),
        handle: "prefs:page:Privacy",
        scroll: true,
        draw: privacy,
        defaults: privacy_defaults,
    }),
    Page::Host(HostPage {
        icon: kit::Icon::Kit("update"),
        label: "settings.updates",
        group: None,
        handle: "prefs:page:Updates",
        scroll: true,
        draw: updates,
        defaults: updates_defaults,
    }),
];

/// Pre-edit History placement baseline recorded before Settings mutates `history_dock`.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct HistoryBaseline {
    pub(crate) dock: HistoryDock,
    pub(crate) placement: Option<crate::panels::HistoryPlacement>,
}

/// Per-field pre-edit Appearance baseline recorded while Settings is open: Cancel puts back only
/// the Appearance fields Settings changed (and still owns), leaving external changes (the app
/// bar's theme, `ui.set {dark}`, or zoom shortcuts) intact.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct AppearanceBaseline {
    pub(crate) color_vision: Option<solidcraft_theme::ColorVision>,
    pub(crate) theme: Option<String>,
    pub(crate) theme_day: Option<String>,
    pub(crate) theme_night: Option<String>,
    pub(crate) ui_font: Option<String>,
    pub(crate) ui_scale: Option<f32>,
}

impl AppearanceBaseline {
    fn record(&mut self, prev: &AppearanceSettings, next: &AppearanceSettings) {
        if next.color_vision != prev.color_vision {
            self.color_vision.get_or_insert(prev.color_vision);
        }
        if next.theme != prev.theme {
            self.theme.get_or_insert_with(|| prev.theme.clone());
        }
        if next.theme_day != prev.theme_day {
            self.theme_day.get_or_insert_with(|| prev.theme_day.clone());
        }
        if next.theme_night != prev.theme_night {
            self.theme_night.get_or_insert_with(|| prev.theme_night.clone());
        }
        if next.ui_font != prev.ui_font {
            self.ui_font.get_or_insert_with(|| prev.ui_font.clone());
        }
        if next.ui_scale != prev.ui_scale {
            self.ui_scale.get_or_insert(prev.ui_scale);
        }
    }

    fn apply_to(self, target: &mut AppearanceSettings) -> bool {
        let mut changed = false;
        if let Some(v) = self.color_vision {
            target.color_vision = v;
            changed = true;
        }
        if let Some(v) = self.theme {
            target.theme = v;
            changed = true;
        }
        if let Some(v) = self.theme_day {
            target.theme_day = v;
            changed = true;
        }
        if let Some(v) = self.theme_night {
            target.theme_night = v;
            changed = true;
        }
        if let Some(v) = self.ui_font {
            target.ui_font = v;
            changed = true;
        }
        if let Some(v) = self.ui_scale {
            target.ui_scale = v;
            changed = true;
        }
        changed
    }

    fn matches(&self, current: &AppearanceSettings) -> bool {
        self.color_vision.is_none_or(|v| current.color_vision == v)
            && self.theme.as_ref().is_none_or(|v| current.theme == *v)
            && self.theme_day.as_ref().is_none_or(|v| current.theme_day == *v)
            && self.theme_night.as_ref().is_none_or(|v| current.theme_night == *v)
            && self.ui_font.as_ref().is_none_or(|v| current.ui_font == *v)
            && self.ui_scale.is_none_or(|v| current.ui_scale == v)
    }
}

/// Which Settings-owned `UiState` fields were edited while Preferences is open, storing each
/// field's pre-edit baseline so Reset Layout can reset the baseline and Cancel restores back to
/// the post-reset state rather than undoing the reset.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Edited {
    pub(crate) history_dock: Option<HistoryBaseline>,
    pub(crate) browser_float: Option<bool>,
    pub(crate) browser_eye_left: Option<bool>,
    pub(crate) status_bar: Option<bool>,
    /// The Appearance fields Settings changed before external actions took ownership.
    pub(crate) appearance: AppearanceBaseline,
    /// The 3D mouse settings a command (`view.spacemouse.set`, `.button.set`) set while the window
    /// was open: Cancel puts these back rather than the window's snapshot, so it never undoes a
    /// change that succeeded outside the window.
    pub(crate) spacemouse: Option<fieldcraft_spacemouse::DevicePrefs>,
}

/// Change the Appearance settings from Settings, recording each field Settings actually changed.
fn edit_appearance(app: &mut ModelApp, settings: AppearanceSettings) {
    let prev = app.appearance.clone();
    app.keep_appearance(settings);
    app.settings_edited.appearance.record(&prev, &app.appearance);
}

/// A command changed the 3D mouse settings from `before` to what `app` now has while Settings is
/// open: Cancel's baseline takes the fields the command changed, and keeps the rest (so a change
/// made on the page before the command is still put back).
pub(crate) fn record_command_spacemouse(app: &mut ModelApp, before: &fieldcraft_spacemouse::DevicePrefs) {
    let Some(base) = app.settings_edited.spacemouse.or_else(|| app.settings.snapshot().map(|s| s.spacemouse)) else { return };
    let (Ok(mut merged), Ok(before), Ok(after)) =
        (serde_json::to_value(base), serde_json::to_value(before), serde_json::to_value(app.prefs.spacemouse))
    else {
        return;
    };
    take_changes(&mut merged, &before, &after);
    // Field by field from two valid settings: a mix that does not validate keeps the command's whole.
    let merged =
        serde_json::from_value::<fieldcraft_spacemouse::DevicePrefs>(merged).ok().filter(|p| p.validate().is_ok()).unwrap_or(app.prefs.spacemouse);
    app.settings_edited.spacemouse = Some(merged);
}

/// Into `base`, every value that differs between `before` and `after`, object by object.
fn take_changes(base: &mut Value, before: &Value, after: &Value) {
    match (base, before, after) {
        (Value::Object(base), Value::Object(b), Value::Object(a)) => {
            for key in b.keys().chain(a.keys()) {
                let (was, now) = (b.get(key), a.get(key));
                if was == now {
                    continue;
                }
                match (base.get_mut(key), was, now) {
                    (_, _, None) => {
                        base.remove(key);
                    }
                    (Some(slot), Some(was), Some(now)) if slot.is_object() && was.is_object() && now.is_object() => take_changes(slot, was, now),
                    (_, _, Some(now)) => {
                        base.insert(key.clone(), now.clone());
                    }
                }
            }
        }
        (base, before, after) => {
            if before != after {
                *base = after.clone();
            }
        }
    }
}

fn record_history_dock_baseline(app: &mut ModelApp) {
    if app.settings_edited.history_dock.is_none() {
        let dock = app.ui.history_dock;
        let placement = app.panels.as_ref().and_then(crate::panels::PanelHost::history_placement_snapshot);
        app.settings_edited.history_dock = Some(HistoryBaseline { dock, placement });
    }
}

fn restore_history_dock_baseline(app: &mut ModelApp, base: HistoryBaseline) {
    app.ui.history_dock = base.dock;
    if let Some(placement) = base.placement {
        let restored = app.with_panels(|_, panels| panels.restore_history_placement(&placement));
        if matches!(restored, Some(Err(_))) {
            app.set_history_dock(base.dock);
        }
    } else {
        app.set_history_dock(base.dock);
    }
}

/// Everything the pages change, as Cancel puts it back (and `ui.settings` reports it).
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct Snapshot {
    units: DisplaySystem,
    language: String,
    history_dock: HistoryDock,
    #[serde(default)]
    workspace_mode: WorkspaceMode,
    browser_float: bool,
    browser_eye_left: bool,
    status_bar: bool,
    /// The Appearance page's settings, under the kit's keys, as `ui.settings` sets them.
    #[serde(flatten)]
    appearance: AppearanceSettings,
    /// `None` until the first run's question is answered.
    usage_sharing: Option<bool>,
    usage_automation: bool,
    update_check: bool,
    update_skip: String,
    /// The 3D mouse page's settings.
    spacemouse: fieldcraft_spacemouse::DevicePrefs,
    /// The Navigation page's settings.
    navigation: crate::settings_navigation::Values,
}

impl Snapshot {
    fn of(app: &ModelApp) -> Snapshot {
        Snapshot {
            units: app.prefs.units.clone(),
            language: app.prefs.language.clone(),
            history_dock: app.ui.history_dock,
            workspace_mode: app.ui.workspace_mode,
            browser_float: app.ui.browser_float,
            browser_eye_left: app.ui.browser_eye_left,
            status_bar: app.ui.status_bar,
            appearance: app.appearance.clone(),
            usage_sharing: app.prefs.usage_sharing,
            usage_automation: app.prefs.usage_automation,
            update_check: app.prefs.update_check,
            update_skip: app.prefs.update_skip.clone(),
            spacemouse: app.prefs.spacemouse,
            navigation: crate::settings_navigation::Values::of(app),
        }
    }

    /// Put these settings back, each through its setter, and keep them.
    fn put_back(&self, app: &mut ModelApp) {
        if app.prefs.units != self.units {
            app.set_default_units(self.units.clone());
        }
        if app.prefs.language != self.language {
            app.set_language(self.language.clone());
        }
        if app.ui.workspace_mode != self.workspace_mode {
            app.set_workspace_mode(self.workspace_mode);
        }
        let edited = std::mem::take(&mut app.settings_edited);
        if let Some(base) = edited.history_dock {
            restore_history_dock_baseline(app, base);
        }
        if let Some(on) = edited.browser_float {
            app.ui.browser_float = on;
        }
        if let Some(on) = edited.browser_eye_left {
            app.ui.browser_eye_left = on;
        }
        if let Some(on) = edited.status_bar {
            app.ui.status_bar = on;
        }
        let mut restored = app.appearance.clone();
        if edited.appearance.apply_to(&mut restored) {
            app.keep_appearance(restored);
        }
        if (app.prefs.usage_sharing, app.prefs.usage_automation) != (self.usage_sharing, self.usage_automation) {
            app.put_usage(self.usage_sharing, self.usage_automation);
        }
        if (app.prefs.update_check, app.prefs.update_skip.as_str()) != (self.update_check, self.update_skip.as_str()) {
            app.set_update_prefs(self.update_check, Some(self.update_skip.clone()));
        }
        let spacemouse = edited.spacemouse.unwrap_or(self.spacemouse);
        if app.prefs.spacemouse != spacemouse {
            app.set_spacemouse_prefs(spacemouse);
        }
        self.navigation.put_back(app);
        app.save_prefs();
    }
}

impl Host for ModelApp {
    type Snapshot = Snapshot;

    fn window(&mut self) -> &mut State<Snapshot> {
        &mut self.settings
    }

    fn window_ref(&self) -> &State<Snapshot> {
        &self.settings
    }

    fn take_snapshot(&self) -> Snapshot {
        Snapshot::of(self)
    }

    fn matches(&self, snapshot: &Snapshot) -> bool {
        let now = Snapshot::of(self);
        now.units == snapshot.units
            && now.language == snapshot.language
            && self.settings_edited.history_dock.as_ref().is_none_or(|base| {
                now.history_dock == base.dock && self.panels.as_ref().and_then(crate::panels::PanelHost::history_placement_snapshot) == base.placement
            })
            && self.settings_edited.browser_float.is_none_or(|base| now.browser_float == base)
            && self.settings_edited.browser_eye_left.is_none_or(|base| now.browser_eye_left == base)
            && self.settings_edited.status_bar.is_none_or(|base| now.status_bar == base)
            && self.settings_edited.appearance.matches(&now.appearance)
            && now.workspace_mode == snapshot.workspace_mode
            && now.usage_sharing == snapshot.usage_sharing
            && now.usage_automation == snapshot.usage_automation
            && now.update_check == snapshot.update_check
            && now.update_skip == snapshot.update_skip
            && now.spacemouse == self.settings_edited.spacemouse.unwrap_or(snapshot.spacemouse)
            && now.navigation == snapshot.navigation
    }

    fn restore(&mut self, snapshot: &Snapshot) -> Result<(), String> {
        snapshot.put_back(self);
        Ok(())
    }

    /// OK and Apply first write a 3D mouse setting still pending. A failure keeps the window open
    /// and editable with its Cancel snapshot, and the next OK or Apply tries again.
    fn confirm(&mut self) -> Result<(), String> {
        self.settle_spacemouse_prefs()
    }

    /// Every change is kept as it is made; Apply makes sure the window's own preferences are too.
    fn apply(&mut self) -> Result<(), String> {
        self.settings_edited = Edited::default();
        self.save_prefs();
        Ok(())
    }

    fn closed(&mut self) {
        self.settings_edited = Edited::default();
    }
}

impl ModelApp {
    /// Open Settings at the page it last showed (the app bar's gear, Help › Settings…).
    pub fn open_settings(&mut self) {
        let page = self.settings.section;
        self.settings.open_at(page, PAGES.len());
        self.ui.menu = None;
    }

    /// Open Settings at the page `name` (`mouse3d`, as `ui.settings` names it), or at the page it
    /// last showed for a name that is no page.
    pub fn open_settings_page(&mut self, name: &str) {
        if let Some(index) = (0..PAGES.len()).find(|i| page_name(*i).as_deref() == Some(name)) {
            self.settings.section = index;
        }
        self.open_settings();
    }
}

/// The window's frame and words.
fn options() -> Options<'static, ModelApp> {
    Options {
        id: egui::Id::unique("fc_settings"),
        prefix: PREFIX,
        labels: Labels {
            title: tr("settings.title"),
            icon: "settings",
            ok: tr("ui.ok"),
            cancel: tr("ui.cancel"),
            apply: tr("ui.apply"),
            restore_defaults_hint: tr("settings.restore_defaults_hint"),
        },
        sidebar_footer: None,
        above_page: None,
    }
}

/// Draw Settings while it is open; where it stands is `ui.inspect`'s `settings` region.
pub fn show(app: &mut ModelApp, ctx: &egui::Context) {
    window::show(ctx, app, PAGES, &options(), |_| {});
    if app.settings.open
        && let Some(rect) = solidcraft_ui_registry::rect_of(&format!("{PREFIX}:window"))
    {
        app.place("settings", rect);
    }
}

fn page(index: usize) -> Option<&'static HostPage<ModelApp>> {
    PAGES.get(index).map(|Page::Host(page)| page)
}

/// A page's control-channel name: its handle's last part, lower-cased.
fn page_name(index: usize) -> Option<String> {
    page(index).and_then(|p| p.handle.rsplit(':').next()).map(str::to_lowercase)
}

/// The settings as `set` takes them: the snapshot without `ui_font`, which FieldCraft does not offer.
fn values(app: &ModelApp) -> Value {
    let mut v = serde_json::to_value(Snapshot::of(app)).unwrap_or(Value::Null);
    if let Some(map) = v.as_object_mut() {
        map.remove("ui_font");
    }
    v
}

/// Settings for `ui.inspect` and `ui.settings`.
pub fn describe(app: &ModelApp) -> Value {
    json!({
        "open": app.settings.open,
        "page": page_name(app.settings.section),
        "apply_pending": window::apply_pending(app),
        "usage_available": app.usage_available(),
        "updates_available": app.updates_available(),
        "values": values(app),
    })
}

/// A change `ui.settings` makes, as a page's controls make it.
#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Change {
    units: Option<DisplaySystem>,
    language: Option<String>,
    history_dock: Option<HistoryDock>,
    browser_float: Option<bool>,
    browser_eye_left: Option<bool>,
    status_bar: Option<bool>,
    theme: Option<String>,
    theme_day: Option<String>,
    theme_night: Option<String>,
    /// A colour vision mode's id (`off`, `protan`, `deutan`, `tritan`).
    color_vision: Option<String>,
    ui_scale: Option<f32>,
    usage_sharing: Option<bool>,
    usage_automation: Option<bool>,
    update_check: Option<bool>,
    update_skip: Option<String>,
    /// The Navigation page: the preset (by id), the wheel's direction, and the other settings by
    /// SolidCraft's names (`{"free_orbit": true, "orbit_around": "origin"}`).
    nav_preset: Option<String>,
    reverse_zoom: Option<bool>,
    navigation: Option<Value>,
}

impl Change {
    /// The Appearance settings `settings` with this change's.
    fn appearance(&self, settings: &AppearanceSettings) -> AppearanceSettings {
        let mut s = settings.clone();
        if let Some(id) = &self.theme {
            s.theme.clone_from(id);
        }
        if let Some(id) = &self.theme_day {
            s.theme_day.clone_from(id);
        }
        if let Some(id) = &self.theme_night {
            s.theme_night.clone_from(id);
        }
        if let Some(mode) = self.color_vision.as_deref().and_then(solidcraft_theme::ColorVision::from_id) {
            s.color_vision = mode;
        }
        if let Some(scale) = self.ui_scale {
            s.ui_scale = scale;
        }
        s
    }

    /// Refuse what the pages could not set: a theme FieldCraft does not offer, an unknown colour
    /// vision mode, a scale out of the kit's range.
    fn check(&self) -> Result<(), String> {
        if let Some(id) = &self.theme
            && !crate::theme::theme_known(id, true)
        {
            return Err(format!("`theme` must be light, dark, {SYSTEM_THEME} or a built-in theme's id: {id:?}"));
        }
        for (key, id) in [("theme_day", &self.theme_day), ("theme_night", &self.theme_night)] {
            if let Some(id) = id
                && !crate::theme::theme_known(id, false)
            {
                return Err(format!("`{key}` must be light, dark or a built-in theme's id: {id:?}"));
            }
        }
        if let Some(mode) = &self.color_vision
            && solidcraft_theme::ColorVision::from_id(mode).is_none()
        {
            return Err(format!("`color_vision` must be off, protan, deutan or tritan: {mode:?}"));
        }
        if let Some(scale) = self.ui_scale
            && !UI_SCALE.contains(&scale)
        {
            return Err(format!("`ui_scale` must be from {} to {}: {scale}", UI_SCALE.start(), UI_SCALE.end()));
        }
        Ok(())
    }
}

/// `ui.settings`: open Settings (at `page`), change what its pages change (`set`), or press a
/// footer button (`press`). Everything is checked before anything changes.
pub fn from_control(app: &mut ModelApp, p: &Value) -> Result<Value, String> {
    let at = match p.get("page") {
        None => None,
        Some(name) => {
            let name = name.as_str().ok_or("`page` must be a page name: general, appearance, navigation, mouse3d, privacy or updates")?;
            Some(
                (0..PAGES.len())
                    .find(|i| page_name(*i).as_deref() == Some(name))
                    .ok_or_else(|| format!("no Settings page {name:?} (general, appearance, navigation, mouse3d, privacy, updates)"))?,
            )
        }
    };
    let change = match p.get("set") {
        None => None,
        Some(set) => Some(serde_json::from_value::<Change>(set.clone()).map_err(|e| format!("`set`: {e}"))?),
    };
    let navigation = match &change {
        Some(c) if c.nav_preset.is_some() || c.reverse_zoom.is_some() || c.navigation.is_some() => {
            Some(crate::settings_navigation::change(app, c.nav_preset.as_deref(), c.reverse_zoom, c.navigation.as_ref())?)
        }
        _ => None,
    };
    let press = match p.get("press").map(|b| b.as_str()) {
        None => None,
        Some(Some("ok")) => Some(Button::Ok),
        Some(Some("cancel")) => Some(Button::Cancel),
        Some(Some("apply")) => Some(Button::Apply),
        Some(Some("defaults")) => Some(Button::Defaults),
        Some(_) => return Err("`press` must be ok, cancel, apply or defaults".into()),
    };
    if let Some(change) = &change {
        change.check()?;
        if let Some(language) = &change.language {
            crate::i18n::validate_preference(language)?;
        }
        let usage = change.usage_sharing.is_some() || change.usage_automation.is_some();
        if usage && !app.usage_available() {
            return Err("this run cannot share usage (no analytics key, or FIELDCRAFT_TELEMETRY=0, CI or automation)".into());
        }
        if let Some(skip) = &change.update_skip
            && !skip.is_empty()
            && fieldcraft_update::Version::parse(skip).is_none()
        {
            return Err(format!("`update_skip` must be a version such as 1.2.3, or \"\" for none: {skip:?}"));
        }
    }
    if (change.is_some() || press.is_some()) && !app.settings.open && at.is_none() {
        return Err("Settings is not open (`ui.settings {}` opens it)".into());
    }
    if let Some(index) = at {
        app.settings.clear_search();
        app.settings.open_at(index, PAGES.len());
        app.ui.menu = None;
    } else if change.is_none() && press.is_none() {
        app.open_settings();
    }
    // The snapshot Cancel puts back is what the window found, before this request's changes.
    window::hold(app);
    if let Some(change) = change {
        change_to(app, change);
    }
    if let Some(navigation) = navigation {
        navigation.put_back(app);
        app.save_prefs();
    }
    if let Some(button) = press {
        window::press(app, PAGES, button)?;
    }
    Ok(describe(app))
}

fn change_to(app: &mut ModelApp, c: Change) {
    let appearance = c.appearance(&app.appearance);
    if appearance != app.appearance {
        edit_appearance(app, appearance);
    }
    if let Some(units) = c.units {
        app.set_default_units(units);
    }
    if let Some(language) = c.language {
        app.set_language(language);
    }
    if let Some(dock) = c.history_dock {
        record_history_dock_baseline(app);
        app.set_history_dock(dock);
    }
    if let Some(on) = c.browser_float {
        let prev = app.ui.browser_float;
        app.ui.browser_float = on;
        app.settings_edited.browser_float.get_or_insert(prev);
    }
    if let Some(on) = c.browser_eye_left {
        let prev = app.ui.browser_eye_left;
        app.ui.browser_eye_left = on;
        app.settings_edited.browser_eye_left.get_or_insert(prev);
    }
    if let Some(on) = c.status_bar {
        let prev = app.ui.status_bar;
        app.ui.status_bar = on;
        app.settings_edited.status_bar.get_or_insert(prev);
    }
    // Only an explicit `usage_sharing` answers the first run's question; changing what is counted
    // leaves the question as it stands.
    match (c.usage_sharing, c.usage_automation) {
        (Some(sharing), automation) => app.set_usage(sharing, automation.unwrap_or(app.prefs.usage_automation)),
        (None, Some(automation)) => app.put_usage(app.prefs.usage_sharing, automation),
        (None, None) => {}
    }
    if c.update_check.is_some() || c.update_skip.is_some() {
        app.set_update_prefs(c.update_check.unwrap_or(app.prefs.update_check), c.update_skip);
    }
    app.save_prefs();
}

/// A checkbox with its hover; true when it was clicked.
pub(crate) fn check(ui: &mut egui::Ui, label: &str, hint: &str, on: &mut bool) -> bool {
    kit::checkbox(ui, tr(label), on).backing_on_hover_text(tr(hint)).changed()
}

/// A dim paragraph under a page's settings.
pub(crate) fn note(ui: &mut egui::Ui, id: &str) {
    kit::text(ui, tr(id), kit::Text::Note(id));
}

/// `units` on another preset, keeping its overrides (an override the new preset's own unit
/// matches is no longer one, except a per-degree quantity's: `DisplaySystem::with_override`).
fn with_preset(units: &DisplaySystem, preset: Preset) -> DisplaySystem {
    units.overrides().fold(DisplaySystem::new(preset), |d, (q, unit)| d.clone().with_override(q, unit).unwrap_or(d))
}

/// A quantity's name as a row label: `specific_heat` reads "Specific heat".
fn quantity_label(q: Quantity) -> String {
    let words = q.name().replace('_', " ");
    let mut chars = words.chars();
    chars.next().map(|first| first.to_uppercase().chain(chars).collect()).unwrap_or_default()
}

/// A quantity's unit picker: its entries (`None` is the unit the system gives it, which clears
/// the override: the preset's, or the temperature's step for a per-degree quantity under a
/// temperature override), their labels, and the one selected. The other entries are the units
/// it is offered in ([`fieldcraft_model::units::choices`]), the preset's own among them when it
/// differs from the inherited one, and an override typed elsewhere that no picker offers.
fn unit_picker(units: &DisplaySystem, q: Quantity) -> (Vec<Option<String>>, Vec<String>, usize) {
    let inherited = units.clone().without_override(q).symbol(q).to_string();
    let mut values: Vec<Option<String>> = vec![None];
    values.extend(choices(q).into_iter().filter(|u| *u != inherited).map(|u| Some(u.to_string())));
    let current = units.is_overridden(q).then(|| if units.is_auto(q) { AUTO.to_string() } else { units.symbol(q).to_string() });
    if let Some(c) = current.as_ref().filter(|c| !values.iter().any(|v| v.as_ref() == Some(*c))) {
        values.push(Some(c.clone()));
    }
    let labels = values.iter().map(|v| v.clone().unwrap_or_else(|| format!("{inherited} ({})", tr("settings.units_preset_unit")))).collect();
    let selected = current.and_then(|c| values.iter().position(|v| v.as_deref() == Some(c.as_str()))).unwrap_or(0);
    (values, labels, selected)
}

/// A settings row's dropdown, 220 pt wide as SolidCraft's settings pages have them, or wider when
/// an option needs it.
pub(crate) fn dropdown(ui: &mut egui::Ui, id: &str, selected: &mut usize, labels: &[&str]) -> egui::Response {
    let t = solidcraft_theme::Tokens::get();
    dropdown_sized(ui, t.space_24 * 9.0 + t.space_4, id, selected, labels)
}

/// [`dropdown`] at `width`, or wider when an option needs it.
pub(crate) fn dropdown_sized(ui: &mut egui::Ui, width: f32, id: &str, selected: &mut usize, labels: &[&str]) -> egui::Response {
    let width = kit::ContentWidth::dropdown(ui, labels).max(width);
    kit::settings_control_width(ui, width, |ui| kit::dropdown(ui, id, selected, labels))
}

/// One row per quantity with a picker over the units it can be shown in ([`unit_picker`]), the
/// first being the system's own (#1592); the display system with the unit picked, if one was.
fn quantity_units(ui: &mut egui::Ui, units: &DisplaySystem) -> Option<DisplaySystem> {
    let mut changed = None;
    for &q in Quantity::ALL {
        let (values, labels, initial) = unit_picker(units, q);
        let shown: Vec<&str> = labels.iter().map(String::as_str).collect();
        let mut selected = initial;
        let id = format!("fc_settings_unit_{}", q.name());
        kit::row(ui, &quantity_label(q), |ui| dropdown(ui, &id, &mut selected, &shown));
        if selected != initial {
            match values.get(selected) {
                Some(None) => changed = Some(units.clone().without_override(q)),
                Some(Some(unit)) => {
                    if let Ok(next) = units.clone().with_override(q, unit) {
                        changed = Some(next);
                    }
                }
                None => {}
            }
        }
    }
    changed
}

/// General: the display units, where History stands, and the window's own cards and bars.
fn general(ui: &mut egui::Ui, app: &mut ModelApp) {
    kit::settings_page(ui, |ui| {
        kit::settings_heading(ui, tr("settings.general"), tr("settings.general_note"));
        kit::settings_section(ui, "units", tr("settings.units"), |ui| {
            let labels: Vec<&str> = Preset::ALL.iter().map(|p| p.label()).collect();
            let current = app.prefs.units.preset();
            let mut selected = Preset::ALL.iter().position(|p| *p == current).unwrap_or(0);
            kit::row(ui, tr("settings.units_display"), |ui| {
                dropdown(ui, "fc_settings_units", &mut selected, &labels).backing_on_hover_text(tr("settings.units_display_hint"))
            });
            if let Some(preset) = Preset::ALL.get(selected).copied().filter(|p| *p != current) {
                app.set_default_units(with_preset(&app.prefs.units, preset));
            }
        });
        kit::settings_section(ui, "history", tr("settings.history"), |ui| {
            const DOCKS: [HistoryDock; 2] = [HistoryDock::Bottom, HistoryDock::Top];
            let options = [tr("settings.history_bottom"), tr("settings.history_top")];
            let mut selected = DOCKS.iter().position(|d| *d == app.ui.history_dock).unwrap_or(0);
            let label = tr("settings.history_dock");
            let changed = kit::row(ui, label, |ui| kit::settings_segments(ui, label, &mut selected, &options));
            if changed && let Some(dock) = DOCKS.get(selected) {
                record_history_dock_baseline(app);
                app.set_history_dock(*dock);
                app.save_prefs();
            }
            note(ui, "settings.history_dock_hint");
        });
        kit::settings_section(ui, "language", tr("settings.language"), |ui| {
            let choices = crate::i18n::selectable_languages();
            let initial = choices.iter().position(|c| c.pref == app.prefs.language).unwrap_or_default();
            let labels: Vec<&str> = choices.iter().map(|c| c.label.as_str()).collect();
            let mut selected = initial;
            kit::row(ui, tr("settings.language"), |ui| {
                dropdown(ui, "fc_settings_language", &mut selected, &labels).backing_on_hover_text(tr("settings.language_hint"))
            });
            if selected != initial
                && let Some(choice) = choices.get(selected)
            {
                app.set_language(choice.pref.into());
            }
        });
        kit::settings_section(ui, "window", tr("settings.window"), |ui| {
            let prev_float = app.ui.browser_float;
            if check(ui, "settings.browser_float", "settings.browser_float_hint", &mut app.ui.browser_float) {
                app.settings_edited.browser_float.get_or_insert(prev_float);
                app.save_prefs();
            }
            let prev_eye_left = app.ui.browser_eye_left;
            if check(ui, "settings.browser_eye_left", "settings.browser_eye_left_hint", &mut app.ui.browser_eye_left) {
                app.settings_edited.browser_eye_left.get_or_insert(prev_eye_left);
                app.save_prefs();
            }
            let prev_status = app.ui.status_bar;
            if check(ui, "settings.status_bar", "settings.status_bar_hint", &mut app.ui.status_bar) {
                app.settings_edited.status_bar.get_or_insert(prev_status);
                app.save_prefs();
            }
            let reset = kit::row(ui, tr("settings.reset_layout"), |ui| {
                kit::button(ui, tr("settings.reset_layout"), kit::Button::Normal).backing_on_hover_text(tr("settings.reset_layout_hint"))
            });
            if reset.clicked() {
                let _ = app.reset_panel_layout();
            }
        });
        kit::settings_section(ui, "workspace", tr("settings.workspace"), |ui| {
            let options: Vec<&str> = WorkspaceMode::ALL.iter().map(|m| m.label()).collect();
            let mut selected = WorkspaceMode::ALL.iter().position(|m| *m == app.ui.workspace_mode).unwrap_or(0);
            let label = tr("settings.workspace_mode");
            let changed = kit::row(ui, label, |ui| kit::settings_segments(ui, label, &mut selected, &options));
            if changed && let Some(mode) = WorkspaceMode::ALL.get(selected) {
                app.set_workspace_mode(*mode);
            }
            note(ui, "settings.workspace_mode_hint");
        });
        // Last on the page, so the sections above keep their place whether it is open or not.
        kit::settings_section(ui, "units_by_quantity", tr("settings.units_by_quantity"), |ui| {
            note(ui, "settings.units_by_quantity_hint");
            egui::CollapsingHeader::new(tr("settings.units_by_quantity_show")).id_salt("fc_settings_units_by_quantity").show(ui, |ui| {
                if let Some(units) = quantity_units(ui, &app.prefs.units) {
                    app.set_default_units(units);
                }
            });
        });
    });
}

fn general_defaults(app: &mut ModelApp) {
    let d = Prefs::default();
    if app.prefs.units != d.units {
        app.set_default_units(d.units);
    }
    if app.prefs.language != d.language {
        app.set_language(d.language);
    }
    if app.ui.workspace_mode != WorkspaceMode::default() {
        app.set_workspace_mode(WorkspaceMode::default());
    }
    if app.ui.history_dock != d.history_dock {
        record_history_dock_baseline(app);
        app.set_history_dock(d.history_dock);
    }
    if app.ui.browser_float != d.browser_float {
        let prev = app.ui.browser_float;
        app.ui.browser_float = d.browser_float;
        app.settings_edited.browser_float.get_or_insert(prev);
    }
    if app.ui.browser_eye_left != d.browser_eye_left {
        let prev = app.ui.browser_eye_left;
        app.ui.browser_eye_left = d.browser_eye_left;
        app.settings_edited.browser_eye_left.get_or_insert(prev);
    }
    if app.ui.status_bar != d.status_bar {
        let prev = app.ui.status_bar;
        app.ui.status_bar = d.status_bar;
        app.settings_edited.status_bar.get_or_insert(prev);
    }
    app.save_prefs();
}

/// Privacy: anonymous usage sharing (docs/privacy.md).
fn privacy(ui: &mut egui::Ui, app: &mut ModelApp) {
    kit::settings_page(ui, |ui| {
        kit::settings_heading(ui, tr("settings.privacy"), tr("settings.privacy_note"));
        kit::settings_section(ui, "usage", tr("settings.usage"), |ui| {
            let available = app.usage_available();
            let (mut sharing, mut automation) = (app.prefs.usage_sharing == Some(true), app.prefs.usage_automation);
            let mut changed = false;
            ui.add_enabled_ui(available, |ui| {
                changed |= check(ui, "settings.usage_share", "settings.usage_share_hint", &mut sharing);
            });
            ui.add_enabled_ui(available && sharing, |ui| {
                changed |= check(ui, "settings.usage_automation", "settings.usage_automation_hint", &mut automation);
            });
            if changed && available {
                app.set_usage(sharing, automation);
            }
            if !available {
                note(ui, "settings.usage_unavailable");
            }
            note(ui, "settings.usage_detail");
            note(ui, "settings.usage_local");
            let link =
                kit::button(ui, tr("settings.usage_what_is_sent"), kit::Button::Ghost).backing_on_hover_text(tr("settings.usage_what_is_sent_hint"));
            if link.clicked() {
                app.open_link(ui.ctx(), crate::privacy::PRIVACY_URL);
            }
        });
    });
}

/// The defaults never answer the first run's question for the user: sharing goes back to
/// unanswered (the question is asked again at the next start), what is counted to its default.
/// A run that cannot share leaves the choice alone.
fn privacy_defaults(app: &mut ModelApp) {
    if app.usage_available() {
        let d = Prefs::default();
        app.put_usage(d.usage_sharing, d.usage_automation);
    }
}

/// Updates: the automatic check and the skipped version (docs/updates.md).
fn updates(ui: &mut egui::Ui, app: &mut ModelApp) {
    kit::settings_page(ui, |ui| {
        kit::settings_heading(ui, tr("settings.updates"), tr("settings.updates_note"));
        let available = app.updates_available();
        kit::settings_section(ui, "check", tr("settings.updates_check"), |ui| {
            let mut on = app.prefs.update_check;
            let changed =
                ui.add_enabled_ui(available, |ui| check(ui, "settings.updates_automatic", "settings.updates_automatic_hint", &mut on)).inner;
            if changed {
                app.set_update_prefs(on, None);
            }
            note(ui, if available { "settings.updates_request" } else { "settings.updates_unavailable" });
            let now = ui.add_enabled_ui(available, |ui| {
                kit::button(ui, tr("settings.updates_now"), kit::Button::Normal).backing_on_hover_text(tr("settings.updates_now_hint"))
            });
            if now.inner.clicked() {
                app.check_for_updates();
            }
        });
        kit::settings_section(ui, "skipped", tr("settings.updates_skipped"), |ui| {
            if app.prefs.update_skip.is_empty() {
                note(ui, "settings.updates_skipped_none");
                return;
            }
            let version = solidcraft_ui_text::format("settings.updates_skipped_version", &[("version", app.prefs.update_skip.as_str())]);
            let again = kit::row(ui, tr("settings.updates_skipped"), |ui| {
                kit::text(ui, &version, kit::Text::Inline).backing_on_hover_text(tr("settings.updates_skipped_hint"));
                kit::button(ui, tr("settings.updates_offer_again"), kit::Button::Normal).clicked()
            });
            if again {
                app.set_update_prefs(app.prefs.update_check, Some(String::new()));
            }
        });
    });
}

fn updates_defaults(app: &mut ModelApp) {
    let d = Prefs::default();
    app.set_update_prefs(d.update_check, Some(d.update_skip));
}

/// The Appearance page's settings FieldCraft puts into effect, by the kit's keys
/// (`prefs_appearance::FIELDS`): the page leaves out the others' rows. Not `ui_font`: FieldCraft
/// has no font chooser, and keeps the kit's interface faces.
pub const APPEARANCE_OFFERED: [&str; 3] = ["theme", "ui_scale", "color_vision"];

/// Appearance: the kit's page over FieldCraft's settings.
fn appearance(ui: &mut egui::Ui, app: &mut ModelApp) {
    kit::prefs_appearance_page::appearance_page(ui, app);
}

/// The kit's defaults: FieldCraft's Dark theme, 100 %, colours as
/// designed.
fn appearance_defaults(app: &mut ModelApp) {
    kit::prefs_appearance_page::appearance_defaults(app);
    app.save_prefs();
}

/// FieldCraft's side of the kit's Appearance page. The settings are kept in its preferences
/// ([`Prefs::appearance`]) once no pointer is held, and take effect at the next frame
/// ([`crate::theme::apply_appearance`]):
/// FieldCraft's Light and Dark, SolidCraft's built-in theme files from its look,
/// colour vision and the interface scale. It keeps no theme files of its own (no Import, Export or
/// Remove: `theme_files_offered` stays false), edits no theme options (`has_theme_options` stays
/// false) and has no font chooser (`ui_font` is not offered).
impl AppearanceHost for ModelApp {
    fn appearance(&self) -> AppearanceSettings {
        self.appearance.clone()
    }

    /// Only the page changes them through here: Cancel puts back what it changed.
    fn set_appearance(&mut self, settings: AppearanceSettings) {
        edit_appearance(self, settings);
    }

    fn offers(&self, key: &str) -> bool {
        APPEARANCE_OFFERED.contains(&key)
    }

    /// The scale presets' percentages in the interface's language.
    fn language(&self) -> String {
        crate::i18n::resolve_preference(&self.prefs.language).to_owned()
    }

    /// As the window last said, the same reading the theme is put into effect with.
    fn system_dark(&self, _ctx: &egui::Context) -> bool {
        self.system_dark
    }
}

#[cfg(test)]
#[path = "settings_tests.rs"]
mod tests;
