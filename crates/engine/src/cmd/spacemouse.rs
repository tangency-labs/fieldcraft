//! The 3D mouse (SpaceMouse) settings: `view.spacemouse.settings` reads them,
//! `view.spacemouse.set` changes them and `view.spacemouse.button.set` what a device button does.
//! They are the user's preferences, not the model's: kept in
//! [`Session::spacemouse`] (neither journalled, saved with the model nor undone), which the
//! desktop app keeps in its preferences file and applies to the device live; in a headless
//! session (the CLI, an MCP session without the app) they are checked and kept the same way, so
//! a script can prepare them and read them back. The motion processing they drive is
//! `fieldcraft-spacemouse` (its module docs cite the sources); the app's Settings › 3D Mouse page
//! makes the same changes.

use serde_json::{Map, Value, json};

use crate::schema::{self, Problem, ProblemKind};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const SETTINGS: CommandSpec = CommandSpec {
    id: "view.spacemouse.settings",
    label: "3D Mouse Settings",
    params: r#"{} — the 3D mouse (SpaceMouse) settings in effect: enabled, full_scale (raw counts of a firm push), speed, dead_zone, curve, gain / invert / muted per channel (pan_x, pan_y, zoom, rot_x, rot_y, rot_z), lock, dominant, dominance_threshold, mapping, smoothing and buttons (the choices made per button number, {"1": "fit"}); view.spacemouse.set and view.spacemouse.button.set change them"#,
    form: Some(&[]),
    kind: CommandKind::Session,
    effect: crate::Effect::Works,
    requires: &[],
    run: settings,
};

pub const SET: CommandSpec = CommandSpec {
    id: "view.spacemouse.set",
    label: "Change 3D Mouse Settings",
    params: r#"{"enabled"?: true, "full_scale"?: 350, "speed"?: 1, "dead_zone"?: 0.05, "curve"?: 0.4, "gain"?: {"pan_x"?: 1, "pan_y"?: 1, "zoom"?: 1, "rot_x"?: 1, "rot_y"?: 1, "rot_z"?: 1}, "invert"?: {"zoom"?: true, …}, "muted"?: {"rot_z"?: true, …}, "lock"?: "none" | "rotation_only" | "pan_only", "dominant"?: "off" | "soft" | "strongest", "dominance_threshold"?: 0.5, "mapping"?: "physical" | "tilt_turns", "smoothing"?: {"enabled"?: true, "min_cutoff_hz"?: 2, "beta"?: 4, "derivative_cutoff_hz"?: 1}, "reset"?: true} — changes the 3D mouse settings: only the fields given (`reset` first puts every setting back to its default). Everything is checked before anything changes. They are the user's preferences, not the model's: the desktop app keeps them and applies them to the device at once (`enabled: false` closes the device). Replies with the settings now in effect"#,
    form: Some(super::forms::SPACEMOUSE_SET),
    kind: CommandKind::Session,
    effect: crate::Effect::Works,
    requires: &[],
    run: set,
};

pub const BUTTON_SET: CommandSpec = CommandSpec {
    id: "view.spacemouse.button.set",
    label: "Set a 3D Mouse Button",
    params: r#"{"button"?: 1, "action"?: "default" | "none" | "menu" | "fit" | "view_front" | "view_back" | "view_top" | "view_bottom" | "view_left" | "view_right" | "view_iso" | "rotation_lock" | "pan_lock", "reset"?: true} — what pressing a 3D mouse button does: `button` (1 to 32, as the device numbers it) with its `action`, `default` going back to what the device does by default; `reset` first puts every button back to its default; with neither, nothing changes. A choice is kept for that button number on any device. Everything is checked before anything changes; the desktop app applies it at once (the menu action opens the 3D mouse menu in the window when the button is pressed, never from a command). Replies with the settings now in effect, `buttons` holding the choices"#,
    form: Some(super::forms::SPACEMOUSE_BUTTON_SET),
    kind: CommandKind::Session,
    effect: crate::Effect::Works,
    requires: &[],
    run: button_set,
};

fn button_set(s: &mut Session, p: &Value) -> Result<Value> {
    if let Some(problem) = schema::problems(super::forms::SPACEMOUSE_BUTTON_SET, p).into_iter().next() {
        return Err(EngineError::Param(problem));
    }
    let given = p.as_object().ok_or_else(|| EngineError::Param(Problem::at("", ProblemKind::NotAnObject)))?;
    let present = |k: &str| given.get(k).filter(|v| !v.is_null());
    let reset = present("reset").and_then(Value::as_bool).unwrap_or(false);
    let button =
        present("button").map(|v| v.as_i64().ok_or_else(|| EngineError::invalid("button", "must be a whole number from 1 to 32"))).transpose()?;
    let action = present("action").map(|v| v.as_str().ok_or_else(|| EngineError::invalid("action", "must be an action name"))).transpose()?;
    let mut next = s.spacemouse;
    if reset {
        next.buttons = fieldcraft_spacemouse::ButtonMap::EMPTY;
    }
    match (button, action) {
        (Some(button), Some(action)) => {
            let number = u8::try_from(button).map_err(|_| EngineError::invalid("button", "must be a whole number from 1 to 32"))?;
            let action = match action {
                "default" => None,
                id => Some(fieldcraft_spacemouse::ButtonAction::parse(id).ok_or_else(|| EngineError::invalid("action", "is no button action"))?),
            };
            next.buttons.set(number, action).map_err(|e| EngineError::invalid("button", e.to_string()))?;
        }
        (Some(_), None) => return Err(EngineError::invalid("action", "is needed with `button`: what pressing it does")),
        (None, Some(_)) => return Err(EngineError::invalid("button", "is needed with `action`: which button, 1 to 32")),
        // Nothing given (or only `reset`): nothing more to change.
        (None, None) => {}
    }
    let changed = next != s.spacemouse;
    s.spacemouse = next;
    Ok(json!({ "settings": s.spacemouse, "changed": changed }))
}

fn settings(s: &mut Session, _: &Value) -> Result<Value> {
    Ok(json!({ "settings": s.spacemouse }))
}

/// The nested objects and the keys each takes.
const NESTED: &[(&str, &[&str])] =
    &[("gain", CHANNELS), ("invert", CHANNELS), ("muted", CHANNELS), ("smoothing", &["enabled", "min_cutoff_hz", "beta", "derivative_cutoff_hz"])];
const CHANNELS: &[&str] = &["pan_x", "pan_y", "zoom", "rot_x", "rot_y", "rot_z"];

fn set(s: &mut Session, p: &Value) -> Result<Value> {
    let form = super::forms::SPACEMOUSE_SET;
    if let Some(problem) = schema::problems(form, p).into_iter().next() {
        return Err(EngineError::Param(problem));
    }
    let given = p.as_object().ok_or_else(|| EngineError::Param(Problem::at("", ProblemKind::NotAnObject)))?;
    for (key, keys) in NESTED {
        if let Some(inner) = given.get(*key).and_then(Value::as_object)
            && let Some(unknown) = inner.keys().find(|k| !keys.contains(&k.as_str()))
        {
            let unknown: String = unknown.chars().take(40).collect();
            return Err(EngineError::invalid(*key, format!("has no `{unknown}`; it takes {}", keys.join(", "))));
        }
    }
    let reset = given.get("reset").and_then(Value::as_bool).unwrap_or(false);
    let base = if reset { fieldcraft_spacemouse::DevicePrefs::default() } else { s.spacemouse };
    let next = overlay(base, given)?;
    next.validate().map_err(|e| EngineError::Params(e.to_string()))?;
    let changed = next != s.spacemouse;
    s.spacemouse = next;
    Ok(json!({ "settings": s.spacemouse, "changed": changed }))
}

/// `base` with the values given in `p` (null leaves a value as it is). The values were checked
/// against the form, so each reads back as given.
fn overlay(base: fieldcraft_spacemouse::DevicePrefs, p: &Map<String, Value>) -> Result<fieldcraft_spacemouse::DevicePrefs> {
    let mut merged = serde_json::to_value(base).map_err(|e| EngineError::Params(e.to_string()))?;
    let Some(out) = merged.as_object_mut() else { return Err(EngineError::Params("3D mouse settings did not serialise".into())) };
    for (key, value) in p {
        if key == "reset" || value.is_null() {
            continue;
        }
        match (out.get_mut(key).and_then(Value::as_object_mut), value.as_object()) {
            (Some(inner), Some(given)) => {
                for (k, v) in given.iter().filter(|(_, v)| !v.is_null()) {
                    inner.insert(k.clone(), v.clone());
                }
            }
            _ => {
                out.insert(key.clone(), value.clone());
            }
        }
    }
    serde_json::from_value(merged).map_err(|e| EngineError::Params(e.to_string()))
}

#[cfg(test)]
mod tests {
    use fieldcraft_spacemouse::{AxisMapping, DevicePrefs, DominantAxis, MotionLock};
    use serde_json::json;

    use crate::{EngineError, Session};

    #[test]
    fn reads_the_defaults() {
        let mut s = Session::default();
        let r = s.execute("view.spacemouse.settings", &json!({})).unwrap();
        assert_eq!(r["settings"], serde_json::to_value(DevicePrefs::default()).unwrap());
        assert_eq!(r["settings"]["enabled"], true);
        assert_eq!(r["settings"]["full_scale"], 350.0);
        assert!(s.execute("view.spacemouse.settings", &json!({"speed": 1})).is_err(), "it takes no parameters");
    }

    #[test]
    fn sets_only_what_is_given() {
        let mut s = Session::default();
        let r = s
            .execute(
                "view.spacemouse.set",
                &json!({"speed": 2.5, "gain": {"zoom": 3}, "invert": {"rot_x": true}, "mapping": "tilt_turns", "lock": "rotation_only",
                        "dominant": "soft", "smoothing": {"enabled": false}, "enabled": false, "full_scale": 500}),
            )
            .unwrap();
        assert_eq!(r["changed"], true);
        let m = s.spacemouse.motion;
        assert_eq!((m.speed, m.gain.zoom, m.gain.pan_x), (2.5, 3.0, 1.0));
        assert!(m.invert.rot_x && !m.invert.rot_y);
        assert_eq!((m.mapping, m.lock, m.dominant), (AxisMapping::TiltTurns, MotionLock::RotationOnly, DominantAxis::Soft));
        assert!(!m.smoothing.enabled);
        assert_eq!(m.smoothing.beta, 4.0, "the rest of smoothing is kept");
        assert_eq!((s.spacemouse.enabled, s.spacemouse.full_scale), (false, 500.0));
        assert_eq!(r["settings"]["speed"], 2.5);
        // A second change keeps the first.
        s.execute("view.spacemouse.set", &json!({"curve": 0.9, "gain": {"pan_x": 2}})).unwrap();
        assert_eq!((s.spacemouse.motion.speed, s.spacemouse.motion.gain.zoom, s.spacemouse.motion.gain.pan_x), (2.5, 3.0, 2.0));
        // The same values again change nothing.
        assert_eq!(s.execute("view.spacemouse.set", &json!({"curve": 0.9})).unwrap()["changed"], false);
        // The getter sees what was set.
        assert_eq!(s.execute("view.spacemouse.settings", &json!({})).unwrap()["settings"]["curve"], 0.9);
    }

    #[test]
    fn reset_puts_the_defaults_back_then_applies_the_rest() {
        let mut s = Session::default();
        s.execute("view.spacemouse.set", &json!({"speed": 4, "dead_zone": 0.2, "enabled": false})).unwrap();
        s.execute("view.spacemouse.set", &json!({"reset": true, "curve": 0.1})).unwrap();
        assert_eq!(
            s.spacemouse,
            DevicePrefs { motion: fieldcraft_spacemouse::Settings { curve: 0.1, ..Default::default() }, ..DevicePrefs::default() }
        );
        s.execute("view.spacemouse.set", &json!({"reset": true})).unwrap();
        assert_eq!(s.spacemouse, DevicePrefs::default());
    }

    #[test]
    fn not_journalled_nor_unsaved() {
        let mut s = Session::default();
        let revision = s.revision();
        s.execute("view.spacemouse.set", &json!({"speed": 3})).unwrap();
        assert!(s.journal.is_empty());
        assert_eq!(s.revision(), revision, "a preference is no edit of the model");
        assert!(s.execute("edit.undo", &json!({})).is_err() || s.spacemouse.motion.speed == 3.0);
        assert_eq!(s.spacemouse.motion.speed, 3.0);
    }

    #[test]
    fn hostile_parameters_are_refused_and_change_nothing() {
        let hostile = [
            json!({"speed": -1}),
            json!({"speed": 11}),
            json!({"speed": 1e308}),
            json!({"speed": "fast"}),
            json!({"speed": [1]}),
            json!({"speed": {}}),
            json!({"speed": true}),
            json!({"dead_zone": 0.51}),
            json!({"curve": 2}),
            json!({"dominance_threshold": 0.0}),
            json!({"full_scale": 0}),
            json!({"full_scale": -350}),
            json!({"full_scale": 49.9}),
            json!({"full_scale": 2001}),
            json!({"full_scale": "350"}),
            json!({"enabled": "yes"}),
            json!({"enabled": 1}),
            json!({"reset": "true"}),
            json!({"gain": 3}),
            json!({"gain": [1, 2, 3]}),
            json!({"gain": {"zoom": -0.1}}),
            json!({"gain": {"zoom": 10.5}}),
            json!({"gain": {"zoom": "x"}}),
            json!({"gain": {"roll": 1}}),
            json!({"gain": {"__proto__": 1}}),
            json!({"invert": {"zoom": 1}}),
            json!({"invert": {"tilt": true}}),
            json!({"muted": true}),
            json!({"lock": "zoom_only"}),
            json!({"lock": 1}),
            json!({"dominant": "loudest"}),
            json!({"mapping": "fly"}),
            json!({"mapping": null, "speed": -5}),
            json!({"smoothing": {"beta": -1}}),
            json!({"smoothing": {"min_cutoff_hz": 0}}),
            json!({"smoothing": {"min_cutoff_hz": 51}}),
            json!({"smoothing": {"derivative_cutoff_hz": 1e9}}),
            json!({"smoothing": {"enabled": "on"}}),
            json!({"smoothing": {"window": 3}}),
            json!({"smoothing": []}),
            json!({"nope": 1}),
            json!({"motion": {"speed": 2}}),
            json!([1, 2]),
            json!("speed"),
            json!(null),
            json!(42),
        ];
        let mut s = Session::default();
        s.execute("view.spacemouse.set", &json!({"speed": 2})).unwrap();
        let before = s.spacemouse;
        for p in hostile {
            // A good value next to the bad one is not applied either.
            let p = match p {
                serde_json::Value::Object(mut o) => {
                    o.entry("curve").or_insert(json!(0.95));
                    serde_json::Value::Object(o)
                }
                other => other,
            };
            let e = s.execute("view.spacemouse.set", &p).expect_err(&p.to_string());
            assert!(!e.to_string().is_empty());
            assert_eq!(s.spacemouse, before, "{p} changed something");
        }
        // Problems name their field.
        let e = s.execute("view.spacemouse.set", &json!({"gain": {"zoom": 11}})).unwrap_err();
        match e {
            EngineError::Param(p) => assert_eq!(p.path, "gain/zoom"),
            e => panic!("{e}"),
        }
        let e = s.execute("view.spacemouse.set", &json!({"gain": {"roll": 1}})).unwrap_err().to_string();
        assert!(e.contains("roll") && e.contains("pan_x"), "{e}");
        // Boundary values are accepted.
        for p in [
            json!({"speed": 0}),
            json!({"speed": 10}),
            json!({"dead_zone": 0.5}),
            json!({"full_scale": 50}),
            json!({"full_scale": 2000}),
            json!({"smoothing": {"min_cutoff_hz": 0.05}}),
            json!({"gain": {"rot_z": 0}}),
            json!({"speed": null}),
            json!({}),
        ] {
            s.execute("view.spacemouse.set", &p).unwrap_or_else(|e| panic!("{p}: {e}"));
        }
    }

    #[test]
    fn a_button_takes_an_action_and_default_removes_it() {
        use fieldcraft_spacemouse::ButtonAction;
        let mut s = Session::default();
        let r = s.execute("view.spacemouse.button.set", &json!({"button": 1, "action": "view_top"})).unwrap();
        assert_eq!(r["changed"], true);
        assert_eq!(r["settings"]["buttons"], json!({"1": "view_top"}));
        assert_eq!(s.spacemouse.buttons.get(1), Some(ButtonAction::ViewTop));
        s.execute("view.spacemouse.button.set", &json!({"button": 32, "action": "none"})).unwrap();
        s.execute("view.spacemouse.button.set", &json!({"button": 2, "action": "rotation_lock"})).unwrap();
        assert_eq!(
            s.execute("view.spacemouse.settings", &json!({})).unwrap()["settings"]["buttons"],
            json!({"1": "view_top", "2": "rotation_lock", "32": "none"})
        );
        // The same again changes nothing; `default` removes a choice.
        assert_eq!(s.execute("view.spacemouse.button.set", &json!({"button": 2, "action": "rotation_lock"})).unwrap()["changed"], false);
        s.execute("view.spacemouse.button.set", &json!({"button": 1, "action": "default"})).unwrap();
        assert_eq!(s.spacemouse.buttons.get(1), None);
        // Every action the form offers is a button action (or `default`), and every action is offered.
        let offered: Vec<&str> = super::super::forms::SPACEMOUSE_BUTTON_ACTIONS.iter().map(|(id, _)| *id).collect();
        for a in ButtonAction::ALL {
            assert!(offered.contains(&a.id()), "{a:?}");
            s.execute("view.spacemouse.button.set", &json!({"button": 5, "action": a.id()})).unwrap();
            assert_eq!(s.spacemouse.buttons.get(5), Some(a));
        }
        assert_eq!(offered.len(), ButtonAction::ALL.len() + 1);
        // Reset clears every choice, then applies the one given; the motion settings stay.
        s.execute("view.spacemouse.set", &json!({"speed": 3})).unwrap();
        s.execute("view.spacemouse.button.set", &json!({"reset": true, "button": 3, "action": "fit"})).unwrap();
        assert_eq!(s.spacemouse.buttons.iter().collect::<Vec<_>>(), [(3, ButtonAction::Fit)]);
        assert_eq!(s.spacemouse.motion.speed, 3.0);
        s.execute("view.spacemouse.button.set", &json!({"reset": true})).unwrap();
        assert!(s.spacemouse.buttons.is_empty());
        // view.spacemouse.set's reset puts the buttons back too.
        s.execute("view.spacemouse.button.set", &json!({"button": 3, "action": "fit"})).unwrap();
        s.execute("view.spacemouse.set", &json!({"reset": true})).unwrap();
        assert_eq!(s.spacemouse, DevicePrefs::default());
    }

    #[test]
    fn hostile_button_parameters_are_refused_and_change_nothing() {
        let hostile = [
            json!({"button": 0, "action": "fit"}),
            json!({"button": 33, "action": "fit"}),
            json!({"button": -1, "action": "fit"}),
            json!({"button": 256, "action": "fit"}),
            json!({"button": 1e300, "action": "fit"}),
            json!({"button": 1.5, "action": "fit"}),
            json!({"button": "1", "action": "fit"}),
            json!({"button": [1], "action": "fit"}),
            json!({"button": {"n": 1}, "action": "fit"}),
            json!({"button": true, "action": "fit"}),
            json!({"button": 1}),
            json!({"action": "fit"}),
            json!({"button": 1, "action": "explode"}),
            json!({"button": 1, "action": "Fit"}),
            json!({"button": 1, "action": ""}),
            json!({"button": 1, "action": 3}),
            json!({"button": 1, "action": ["fit"]}),
            json!({"button": 1, "action": null}),
            json!({"button": null, "action": "fit"}),
            json!({"button": 1, "action": "fit", "reset": "yes"}),
            json!({"button": 1, "action": "fit", "buttons": {"2": "fit"}}),
            json!({"buttons": {"1": "fit"}}),
            json!([1, "fit"]),
            json!("fit"),
            json!(null),
            json!(7),
        ];
        let mut s = Session::default();
        s.execute("view.spacemouse.button.set", &json!({"button": 4, "action": "view_iso"})).unwrap();
        let before = s.spacemouse;
        for p in hostile {
            let e = s.execute("view.spacemouse.button.set", &p).expect_err(&p.to_string());
            assert!(!e.to_string().is_empty());
            assert_eq!(s.spacemouse, before, "{p} changed something");
        }
        // view.spacemouse.set takes no buttons: they have their own command.
        assert!(s.execute("view.spacemouse.set", &json!({"buttons": {"1": "fit"}})).is_err());
        assert_eq!(s.spacemouse, before);
        // Problems name their field; the edges are accepted.
        let e = s.execute("view.spacemouse.button.set", &json!({"button": 33, "action": "fit"})).unwrap_err();
        assert!(matches!(&e, EngineError::Param(p) if p.path == "button"), "{e}");
        let e = s.execute("view.spacemouse.button.set", &json!({"button": 1})).unwrap_err().to_string();
        assert!(e.contains("action"), "{e}");
        // Nothing given changes nothing.
        assert_eq!(s.execute("view.spacemouse.button.set", &json!({})).unwrap()["changed"], false);
        assert_eq!(s.execute("view.spacemouse.button.set", &json!({"reset": false})).unwrap()["changed"], false);
        assert_eq!(s.spacemouse, before);
        for n in [1, 32] {
            s.execute("view.spacemouse.button.set", &json!({"button": n, "action": "fit"})).unwrap_or_else(|e| panic!("{n}: {e}"));
        }
    }

    #[test]
    fn a_replaced_session_keeps_them() {
        let mut s = Session::default();
        s.execute("view.spacemouse.set", &json!({"speed": 3})).unwrap();
        assert_eq!(s.empty_like().spacemouse.motion.speed, 3.0);
        s.execute("file.new", &json!({})).ok();
        assert_eq!(s.spacemouse.motion.speed, 3.0);
    }
}
