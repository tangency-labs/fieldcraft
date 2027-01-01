//! Settings › Navigation: how the mouse and the trackpad move the view, laid out as SolidCraft's
//! Navigation page (`crates/ui-egui/src/prefs/navigation.rs` there: the mouse mapping beside the
//! kit's mouse figure and legend, each button's own drag, Orbit around with the kit's figures,
//! the orbit style and its keys, the wheel and the trackpad), drawn with the kit's `settings_*`
//! helpers. Every row is one FieldCraft's view puts into effect ([`crate::viewport`],
//! [`crate::orbit`]); the settings are [`NavSettings`], under SolidCraft's names.
//!
//! When the kit's own Navigation page reaches FieldCraft's SolidCraft pin (SolidCraft #19540),
//! this page gives way to it, with a host that offers these rows.

use serde_json::Value;
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;
use solidcraft_ui_kit::settings_search as search;
use solidcraft_ui_text::tr;

use crate::navigation::{
    self, MiddleDoubleClick, NAV_PRESETS, NavButton, NavChoice, NavKeys, NavSettings, OrbitAround, OrbitKey, TrackpadZoomModifier, WHEEL_ZOOM_SPEED,
};
use crate::settings::{check, dropdown_sized, note};
use crate::{ModelApp, NavMode};

/// What the page changes, as Cancel puts it back and `ui.settings` reports it.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub(crate) struct Values {
    pub(crate) nav_preset: String,
    pub(crate) reverse_zoom: bool,
    pub(crate) navigation: NavSettings,
}

impl Values {
    pub(crate) fn of(app: &ModelApp) -> Values {
        Values { nav_preset: app.ui.nav_preset.clone(), reverse_zoom: app.ui.reverse_zoom, navigation: app.ui.navigation.clone() }
    }

    /// Whether `app` still holds these values (no copy made).
    fn held_by(&self, app: &ModelApp) -> bool {
        self.nav_preset == app.ui.nav_preset && self.reverse_zoom == app.ui.reverse_zoom && self.navigation == app.ui.navigation
    }

    pub(crate) fn put_back(&self, app: &mut ModelApp) {
        app.ui.nav_preset = self.nav_preset.clone();
        app.ui.reverse_zoom = self.reverse_zoom;
        app.ui.navigation = self.navigation.clone();
    }
}

/// Restore Defaults on the page.
pub(crate) fn defaults(app: &mut ModelApp) {
    Values { nav_preset: navigation::DEFAULT_PRESET.into(), reverse_zoom: false, navigation: NavSettings::default() }.put_back(app);
    app.save_prefs();
}

/// `ui.settings {set: {nav_preset, reverse_zoom, navigation: {…}}}`: the preset (as choosing it on
/// the page does), the wheel's direction, and any of [`NavSettings`] by name. Checked before
/// anything changes.
pub(crate) fn change(app: &ModelApp, preset: Option<&str>, reverse_zoom: Option<bool>, set: Option<&Value>) -> Result<Values, String> {
    let mut v = Values::of(app);
    if let Some(id) = preset {
        let p = NAV_PRESETS.iter().find(|p| p.id == id).ok_or_else(|| {
            let ids: Vec<&str> = NAV_PRESETS.iter().map(|p| p.id).collect();
            format!("`nav_preset` must be one of {}: {id:?}", ids.join(", "))
        })?;
        navigation::choose_preset(&mut v.nav_preset, &mut v.reverse_zoom, &mut v.navigation, p);
    }
    if let Some(on) = reverse_zoom {
        v.reverse_zoom = on;
    }
    if let Some(set) = set {
        let fields = set.as_object().ok_or("`navigation` must be an object of Navigation settings")?;
        let mut current = serde_json::to_value(&v.navigation).map_err(|e| e.to_string())?;
        let known = current.as_object_mut().ok_or("the Navigation settings are not an object")?;
        for (key, value) in fields {
            if !known.contains_key(key) {
                let names: Vec<&String> = known.keys().collect();
                return Err(format!("no Navigation setting `{key}` (one of {names:?})"));
            }
            known.insert(key.clone(), value.clone());
        }
        let parsed: NavSettings = serde_json::from_value(current).map_err(|e| format!("`navigation`: {e}"))?;
        parsed.validate().map_err(|e| format!("`navigation`: {e}"))?;
        v.navigation = parsed;
    }
    Ok(v)
}

/// A message id's words, or the text itself for a key's name (`Shift`), which no language
/// translates.
fn word(m: &str) -> &str {
    if m.starts_with("settings.") { tr(m) } else { m }
}

/// A dropdown row over `options` (value, message id), `width` wide, with its hover.
fn choose<T: Copy + PartialEq>(ui: &mut egui::Ui, width: f32, id: &str, label: &str, hint: &str, value: &mut T, options: &[(T, &str)]) {
    let labels: Vec<&str> = options.iter().map(|(_, m)| word(m)).collect();
    let mut selected = options.iter().position(|(v, _)| v == value).unwrap_or(0);
    kit::row(ui, tr(label), |ui| dropdown_sized(ui, width, id, &mut selected, &labels).backing_on_hover_text(tr(hint)));
    if let Some((v, _)) = options.get(selected) {
        *value = *v;
    }
}

/// The page.
pub(crate) fn page(ui: &mut egui::Ui, app: &mut ModelApp) {
    let before = Values::of(app);
    kit::settings_page(ui, |ui| {
        kit::settings_heading(ui, tr("settings.navigation"), tr("settings.navigation_note"));
        mouse(ui, app);
        orbit(ui, app);
        wheel(ui, app);
    });
    if !before.held_by(app) {
        app.save_prefs();
    }
}

/// The modifier keys' names, as the legend shows them.
fn key_names(keys: NavKeys) -> Vec<String> {
    let mut out = Vec::new();
    for (on, name) in [(keys.shift, "Shift"), (keys.ctrl, "Ctrl/Cmd"), (keys.alt, "Alt/Option")] {
        if on {
            out.push(name.to_owned());
        }
    }
    out
}

/// A button's drag, as the legend and the button rows name it.
fn button_label(button: NavButton) -> &'static str {
    match button {
        NavButton::Left => "settings.nav.button_left",
        NavButton::Middle => "settings.nav.button_middle",
        NavButton::Right => "settings.nav.button_right",
        NavButton::Extra1 => "settings.nav.button_extra1",
        NavButton::Extra2 => "settings.nav.button_extra2",
    }
}

fn mode_label(mode: Option<NavMode>) -> &'static str {
    match mode {
        Some(NavMode::Orbit) => "settings.nav.orbit",
        Some(NavMode::Pan) => "settings.nav.pan",
        Some(NavMode::Zoom) => "settings.nav.zoom",
        None => "settings.nav.nothing",
    }
}

/// The legend beside the mouse figure: what each button does, with which keys: the user's own
/// drag for a button, else the preset's bindings for it (less a right orbit Right drag orbits
/// turns off, as [`navigation::button_mode`] does).
fn mapping_rows(app: &ModelApp) -> Vec<(Vec<String>, String)> {
    let nav = &app.ui.navigation;
    let preset = navigation::preset(&app.ui.nav_preset);
    let mut drags: Vec<(NavButton, NavKeys, NavMode)> = Vec::new();
    for button in NavButton::ALL {
        match nav.choice(button) {
            Some(choice) => drags.extend(choice.mode.map(|mode| (button, choice.keys, mode))),
            None => drags.extend(
                preset
                    .bindings
                    .iter()
                    .filter(|b| b.button == button && !(button == NavButton::Right && b.mode == NavMode::Orbit && !nav.right_drag_orbits))
                    .map(|b| (button, b.keys, b.mode)),
            ),
        }
    }
    drags
        .into_iter()
        .map(|(button, keys, mode)| {
            let mut names = key_names(keys);
            names.push(tr(button_label(button)).to_owned());
            (names, tr(mode_label(Some(mode))).to_owned())
        })
        .collect()
}

fn mouse(ui: &mut egui::Ui, app: &mut ModelApp) {
    let t = solidcraft_theme::Tokens::get();
    kit::settings_section(ui, "mouse", tr("settings.nav.mouse"), |ui| {
        let rows = mapping_rows(app);
        kit::settings_mouse_mapping(ui, &rows, |ui| {
            navigation::preset_row(ui, app, tr("settings.nav.mouse_mapping"));
            note(ui, "settings.nav.extra");
        });
        let preset = navigation::preset(&app.ui.nav_preset);
        let nav = &mut app.ui.navigation;
        if preset.bindings.iter().any(|b| b.button == NavButton::Right && b.mode == NavMode::Orbit) {
            check(ui, "settings.nav.right_drag_orbits", "settings.nav.right_drag_orbits_hint", &mut nav.right_drag_orbits);
        }
        if preset.sideways_zoom {
            check(ui, "settings.nav.maya_horizontal_zoom", "settings.nav.maya_horizontal_zoom_hint", &mut nav.maya_horizontal_zoom);
        }
        check(ui, "settings.nav.drag_keeps_mode", "settings.nav.drag_keeps_mode_hint", &mut nav.nav_drag_keeps_mode);
        check(ui, "settings.nav.mark_orbit_point", "settings.nav.mark_orbit_point_hint", &mut nav.mark_orbit_point);
        choose(
            ui,
            t.space_24 * 9.0 + t.space_4,
            "fc_nav_middle_double_click",
            "settings.nav.middle_double_click",
            "settings.nav.middle_double_click_hint",
            &mut nav.middle_double_click,
            &[
                (MiddleDoubleClick::Home, "settings.nav.home"),
                (MiddleDoubleClick::Fit, "settings.nav.fit"),
                (MiddleDoubleClick::Off, "settings.nav.off"),
            ],
        );
        button_rows(ui, nav);
    });
}

/// The keys a button's own drag may need: none, or one of them (SolidCraft's choice).
const KEYS: [(NavKeys, &str); 4] =
    [(NavKeys::NONE, "settings.nav.no_key"), (NavKeys::SHIFT, "Shift"), (NavKeys::CTRL, "Ctrl/Cmd"), (NavKeys::ALT, "Alt/Option")];

/// The entry of the action menu in [`button_rows`] that `choice` is: 0 the preset's, then orbit,
/// pan, zoom, nothing.
fn action_index(choice: Option<NavChoice>) -> usize {
    match choice.map(|c| c.mode) {
        None => 0,
        Some(Some(NavMode::Orbit)) => 1,
        Some(Some(NavMode::Pan)) => 2,
        Some(Some(NavMode::Zoom)) => 3,
        Some(None) => 4,
    }
}

/// Publishes where a box of the mouse buttons' table is, unless a search of the settings hides its row.
fn publish(ui: &egui::Ui, name: String, rect: egui::Rect) {
    if ui.is_visible() {
        solidcraft_ui_registry::publish_target(&name, rect);
    }
}

/// The mouse buttons' table: a row per button with what dragging it does (the preset's binding, or
/// the user's own orbit, pan, zoom or nothing) and, for a drag of the user's own, the key held.
fn button_rows(ui: &mut egui::Ui, nav: &mut NavSettings) {
    kit::settings_inline_note(ui, tr("settings.nav.buttons_hint"));
    // The action menu: the preset's (no choice), then the user's own.
    let actions: [(Option<Option<NavMode>>, &str); 5] = [
        (None, "settings.nav.as_preset"),
        (Some(Some(NavMode::Orbit)), "settings.nav.orbit"),
        (Some(Some(NavMode::Pan)), "settings.nav.pan"),
        (Some(Some(NavMode::Zoom)), "settings.nav.zoom"),
        (Some(None), "settings.nav.nothing"),
    ];
    let action_labels: Vec<&str> = actions.iter().map(|(_, m)| tr(*m)).collect();
    let key_labels: Vec<&str> = KEYS.iter().map(|(_, m)| word(m)).collect();
    let names = NavButton::ALL.iter().map(|b| kit::ContentWidth::label(ui, tr(button_label(*b)))).fold(0.0, f32::max);
    let columns = [
        kit::Column::new(tr("settings.nav.button"), 1.0).flex().min_content_width(names),
        kit::Column::new(tr("settings.nav.action"), 1.5).flex().min_content_width(kit::ContentWidth::dropdown(ui, &action_labels)),
        kit::Column::new(tr("settings.nav.held_key"), 1.0).flex().min_content_width(kit::ContentWidth::dropdown(ui, &key_labels)),
    ];
    // The rows a search of the settings shows: each is found by its button's name, as the kit's own
    // rows are by their label.
    let mut shown = Vec::new();
    // A search that finds none of the rows hides the table's card as well. Whether one is found is
    // known only after the rows ran, as a box can match by its value: the last frame's answer.
    let found = egui::Id::unique("fc_nav_buttons_found");
    let card = !search::suppress_chrome(ui) || ui.data(|d| d.get_temp(found)).unwrap_or(false);
    let table = |ui: &mut egui::Ui| {
        kit::table_custom(ui, "fc_nav_buttons", &columns, "", |ui, table| {
            if !search::suppress_chrome(ui) {
                table.headers(ui, |_, _| false);
            }
            for button in NavButton::ALL {
                let name = tr(button_label(button));
                let choice = nav.choice(button);
                let mut action = action_index(choice);
                // Keys the list doesn't hold (`ctrl+alt+zoom`, set through the control channel) are shown
                // as one more entry after it, so the row shows them and keeps them until it is changed.
                let other = choice.map(|c| c.keys).filter(|k| !KEYS.iter().any(|(held, _)| held == k));
                let other_label = other.map(|k| key_names(k).join("+"));
                let mut labels = key_labels.clone();
                labels.extend(other_label.as_deref());
                let mut key = choice.map_or(0, |c| KEYS.iter().position(|(k, _)| *k == c.keys).unwrap_or(KEYS.len()));
                search::set_control(ui, name);
                let show = search::visible(ui, &[name]);
                let draw = |ui: &mut egui::Ui| {
                    table.row(ui, button.id(), false, |row| {
                        row.cell(|ui| kit::text(ui, name, kit::Text::Cell));
                        row.cell(|ui| {
                            let shown = kit::named_control(ui, name, |ui| {
                                kit::dropdown(ui, &format!("fc_nav_button_{}", button.id()), &mut action, &action_labels)
                            });
                            publish(ui, format!("settings:nav_button_{}", button.id()), shown.rect);
                        });
                        row.cell(|ui| {
                            if choice.is_some_and(|c| c.mode.is_some()) {
                                let shown =
                                    kit::named_control(ui, name, |ui| kit::dropdown(ui, &format!("fc_nav_key_{}", button.id()), &mut key, &labels));
                                publish(ui, format!("settings:nav_key_{}", button.id()), shown.rect);
                            }
                        });
                    })
                };
                if show {
                    search::push_passthrough(ui);
                    let row = kit::named_control(ui, name, draw);
                    search::pop_passthrough(ui);
                    shown.push((name, row.rect));
                } else {
                    search::run_hidden(ui, name, draw);
                    search::recheck(ui, &[name]);
                }
                let keys = KEYS.get(key).map(|k| k.0).or(other).unwrap_or(NavKeys::NONE);
                let chosen = actions.get(action).and_then(|(a, _)| *a).map(|mode| NavChoice { keys, mode });
                if chosen != choice {
                    nav.set_choice(button, chosen);
                }
            }
        })
    };
    if card {
        let drawn = ui.scope(table).response.rect;
        publish(ui, "settings:nav_buttons".into(), drawn);
    } else {
        search::run_hidden(ui, "fc_nav_buttons", table);
    }
    if ui.data_mut(|d| std::mem::replace(d.get_temp_mut_or(found, false), !shown.is_empty())) == shown.is_empty() {
        ui.ctx().request_repaint();
    }
    // Here and not in the table: a result scrolls the page, which is around the table.
    for (name, rect) in shown.into_iter().filter(|_| card) {
        search::remember(ui, name, rect);
        search::follow(ui, name, rect);
    }
}

/// The Orbit around figures' proportions, width over height: SolidCraft's Navigation page draws
/// them 120 by 64 (`crates/ui-egui/src/prefs/navigation.rs`, its `PictureChoiceSize`).
const ORBIT_FIGURE_ASPECT: f32 = 120.0 / 64.0;

/// How wide each Orbit around figure is: SolidCraft's Navigation page's width for them, eight
/// 24-point spaces and a 4-point one (196 points in the default theme).
fn orbit_figure_width(t: &solidcraft_theme::Tokens) -> f32 {
    t.space_24 * 8.0 + t.space_4
}

/// The kit's figures of what an orbit turns about.
fn orbit(ui: &mut egui::Ui, app: &mut ModelApp) {
    let nav = &mut app.ui.navigation;
    kit::settings_section(ui, "orbit_pivot", tr("settings.nav.orbit_around"), |ui| {
        let t = solidcraft_theme::Tokens::get();
        let options = [
            kit::PictureChoice { key: "Origin", label: tr("settings.nav.origin"), figure: kit::paint_orbit_origin },
            kit::PictureChoice { key: "View center", label: tr("settings.nav.view_centre"), figure: kit::paint_orbit_centre },
            kit::PictureChoice { key: "Under the cursor", label: tr("settings.nav.under_cursor"), figure: kit::paint_orbit_cursor },
        ];
        const AROUND: [OrbitAround; 3] = [OrbitAround::Origin, OrbitAround::ViewCentre, OrbitAround::Cursor];
        let selected = match nav.orbit_around {
            OrbitAround::Origin => 0,
            OrbitAround::ViewCentre => 1,
            OrbitAround::Cursor => 2,
        };
        let size = kit::PictureChoiceSize { width: orbit_figure_width(&t), aspect: ORBIT_FIGURE_ASPECT, caption: false };
        if let Some(index) = kit::settings_picture_choices_sized(ui, "orbit_around", tr("settings.nav.orbit_around"), &options, selected, true, size)
            && let Some(a) = AROUND.get(index)
        {
            nav.orbit_around = *a;
        }
    });
    kit::settings_section(ui, "orbit_style", tr("settings.nav.orbit_style"), |ui| {
        let options = [tr("settings.nav.turntable"), tr("settings.nav.free")];
        let mut selected = usize::from(nav.free_orbit);
        let label = tr("settings.nav.orbit_style");
        if kit::row(ui, label, |ui| kit::settings_segments(ui, label, &mut selected, &options)) {
            nav.free_orbit = selected == 1;
        }
        note(ui, "settings.nav.orbit_style_hint");
        // Free orbit is reached as the style, or by holding the free-orbit key.
        let free = nav.free_orbit || nav.free_orbit_key != OrbitKey::None;
        ui.add_enabled_ui(free, |ui| {
            check(ui, "settings.nav.free_orbit_upright", "settings.nav.free_orbit_upright_hint", &mut nav.free_orbit_upright)
        });
        check(ui, "settings.nav.upright_orbit_unrolls", "settings.nav.upright_orbit_unrolls_hint", &mut nav.upright_orbit_unrolls);
        let key_width = solidcraft_theme::Tokens::get().space_24 * 4.0;
        let keys = [(OrbitKey::None, "settings.nav.no_key"), (OrbitKey::Alt, "Alt/Option"), (OrbitKey::Ctrl, "Ctrl/Cmd")];
        choose(
            ui,
            key_width,
            "fc_nav_free_orbit_key",
            "settings.nav.free_orbit_key",
            "settings.nav.free_orbit_key_hint",
            &mut nav.free_orbit_key,
            &keys,
        );
        // The Roll key's choices less the key free orbit already uses.
        let taken = nav.free_orbit_key;
        let roll: Vec<(OrbitKey, &str)> = keys.into_iter().filter(|(k, _)| *k == OrbitKey::None || *k != taken).collect();
        choose(ui, key_width, "fc_nav_roll_key", "settings.nav.roll_key", "settings.nav.roll_key_hint", &mut nav.roll_key, &roll);
        if nav.roll_key == nav.free_orbit_key {
            nav.roll_key = OrbitKey::None;
        }
    });
}

fn wheel(ui: &mut egui::Ui, app: &mut ModelApp) {
    let t = solidcraft_theme::Tokens::get();
    kit::settings_section(ui, "wheel_trackpad", tr("settings.nav.wheel"), |ui| {
        check(ui, "settings.nav.zoom_to_cursor", "settings.nav.zoom_to_cursor_hint", &mut app.ui.navigation.zoom_to_cursor);
        check(ui, "settings.nav.reverse_zoom", "settings.nav.reverse_zoom_hint", &mut app.ui.reverse_zoom);
        let nav = &mut app.ui.navigation;
        kit::row(ui, tr("settings.nav.wheel_zoom_speed"), |ui| {
            let (lo, hi) = WHEEL_ZOOM_SPEED;
            kit::slider(
                ui,
                &mut nav.wheel_zoom_speed,
                lo..=hi,
                kit::Slider { step: Some(0.05), format: |v| format!("{v:.2}×"), ..Default::default() },
            )
            .backing_on_hover_text(tr("settings.nav.wheel_zoom_speed_hint"))
        });
        check(ui, "settings.nav.trackpad_pan", "settings.nav.trackpad_pan_hint", &mut nav.trackpad_pan);
        ui.add_enabled_ui(nav.trackpad_pan, |ui| {
            check(ui, "settings.nav.pan_reverse_x", "settings.nav.pan_reverse_x_hint", &mut nav.pan_reverse_x);
            check(ui, "settings.nav.pan_reverse_y", "settings.nav.pan_reverse_y_hint", &mut nav.pan_reverse_y);
            check(ui, "settings.nav.orbit_reverse", "settings.nav.orbit_reverse_hint", &mut nav.orbit_reverse);
            choose(
                ui,
                t.space_24 * 7.0 + t.space_12,
                "fc_nav_trackpad_zoom_modifier",
                "settings.nav.trackpad_zoom_modifier",
                "settings.nav.trackpad_zoom_modifier_hint",
                &mut nav.trackpad_zoom_modifier,
                &[
                    (TrackpadZoomModifier::Off, "settings.nav.off"),
                    (TrackpadZoomModifier::Ctrl, "Ctrl"),
                    (TrackpadZoomModifier::Alt, "Alt/Option"),
                    (TrackpadZoomModifier::Cmd, "⌘ Cmd"),
                ],
            );
        });
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_engine::Session;
    use serde_json::json;

    /// `ui.settings` changes the Navigation settings by SolidCraft's names, picks a preset as the
    /// page does, and refuses what the page can't hold, changing nothing.
    #[test]
    fn changes_are_checked_and_named_as_solidcrafts() {
        let app = ModelApp::new(Session::default());
        let v = change(
            &app,
            Some("solidworks"),
            None,
            Some(&json!({"free_orbit": true, "orbit_around": "origin", "nav_button_map": {"extra1": "alt+orbit"}})),
        )
        .unwrap();
        assert_eq!((v.nav_preset.as_str(), v.reverse_zoom), ("solidworks", true));
        assert!(v.navigation.free_orbit && !v.navigation.right_drag_orbits);
        assert_eq!(v.navigation.orbit_around, OrbitAround::Origin);
        assert_eq!(v.navigation.choice(NavButton::Extra1), Some(NavChoice { keys: NavKeys::ALT, mode: Some(NavMode::Orbit) }));
        for bad in [
            json!({"spin": true}),
            json!({"wheel_zoom_speed": 100.0}),
            json!({"orbit_around": "moon"}),
            json!({"nav_button_map": {"button7": "pan"}}),
            json!({"free_orbit_key": "alt", "roll_key": "alt"}),
            json!(3),
        ] {
            assert!(change(&app, None, None, Some(&bad)).is_err(), "{bad}");
        }
        assert!(change(&app, Some("cad-of-the-future"), None, None).is_err());
        assert_eq!(app.ui.navigation, NavSettings::default());
    }
}
