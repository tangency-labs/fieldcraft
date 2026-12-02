//! What the 3D mouse's buttons do: the [`ButtonAction`]s FieldCraft offers, the user's per-button
//! choices ([`ButtonMap`]), each device's defaults ([`ButtonDefaults`]) and the press edges of a
//! button report ([`presses`]).
//!
//! A button is numbered as the device layer reports it: button `n` is bit `n - 1` of the button
//! mask, which is HID button usage `n` and, on 3Dconnexion's devices, their button id. The device
//! layer reads at most [`MAX_BUTTON`] (32) buttons: the HID report descriptor parser and
//! 3Dconnexion's fixed report 3 both stop there. The SpaceMouse Enterprise's keys past 32 (Enter,
//! Delete, 11, 12, V1 to V3, Tab, Space) arrive in other reports the device layer does not read, so
//! they cannot be assigned here; every key of it with a navigation job (Menu, Fit, T, R, F, ISO,
//! the lock) is below 32.
//!
//! The defaults follow the convention 3Dconnexion's public manuals describe for their devices and
//! that SolidCraft's measured table (`solidcraft_ui_kit::space_mouse::buttons`) confirms on the SpaceMouse
//! Pro and Enterprise: button 1 opens the menu, button 2 fits the view, the T, R, F and ISO keys
//! give their standard views. A device without a measured table (the two-button SpaceMouse
//! Wireless and Compact among them, and any homemade controller) gets [`ButtonDefaults::GENERIC`]:
//! button 1 the menu, button 2 fit, the rest nothing. The device layer turns a measured table into
//! [`ButtonDefaults`]; this crate holds no device ids.
//!
//! A press acts once, on the press edge; holding a button repeats nothing and releasing it does
//! nothing. Long presses are not told apart (only the Enterprise has them, read through a driver).

use serde::de::{Deserialize, Deserializer, MapAccess, Visitor};
use serde::ser::{Serialize, SerializeMap, Serializer};
use std::fmt;

use crate::lenient::{FromSeen, Lenient, LenientMap, Seen, from_seen_by_name};
use crate::settings::MotionLock;

/// The highest button number the device layer reports (bit 31 of the button mask).
pub const MAX_BUTTON: u8 = 32;

/// What pressing a button does.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ButtonAction {
    /// Nothing.
    #[default]
    None,
    /// Opens the 3D mouse menu of view actions in the window, where the button was pressed.
    Menu,
    /// Frames what is drawn, keeping the direction of view.
    Fit,
    ViewFront,
    ViewBack,
    ViewTop,
    ViewBottom,
    ViewLeft,
    ViewRight,
    /// The isometric view.
    ViewIso,
    /// Switches the cap to rotation only, or back to every motion.
    RotationLock,
    /// Switches the cap to pan and zoom only, or back to every motion.
    PanLock,
}

from_seen_by_name!(ButtonAction);

impl ButtonAction {
    /// Every action, in the order a list offers them.
    pub const ALL: [ButtonAction; 12] = [
        ButtonAction::None,
        ButtonAction::Menu,
        ButtonAction::Fit,
        ButtonAction::ViewFront,
        ButtonAction::ViewBack,
        ButtonAction::ViewTop,
        ButtonAction::ViewBottom,
        ButtonAction::ViewLeft,
        ButtonAction::ViewRight,
        ButtonAction::ViewIso,
        ButtonAction::RotationLock,
        ButtonAction::PanLock,
    ];

    /// Its name in commands and the preferences file (`"view_top"`).
    pub const fn id(self) -> &'static str {
        match self {
            ButtonAction::None => "none",
            ButtonAction::Menu => "menu",
            ButtonAction::Fit => "fit",
            ButtonAction::ViewFront => "view_front",
            ButtonAction::ViewBack => "view_back",
            ButtonAction::ViewTop => "view_top",
            ButtonAction::ViewBottom => "view_bottom",
            ButtonAction::ViewLeft => "view_left",
            ButtonAction::ViewRight => "view_right",
            ButtonAction::ViewIso => "view_iso",
            ButtonAction::RotationLock => "rotation_lock",
            ButtonAction::PanLock => "pan_lock",
        }
    }

    /// The action named `id`, `None` for an unknown name.
    pub fn parse(id: &str) -> Option<ButtonAction> {
        ButtonAction::ALL.into_iter().find(|a| a.id() == id)
    }

    /// The lock a lock action switches to, `None` for the other actions.
    pub const fn lock(self) -> Option<MotionLock> {
        match self {
            ButtonAction::RotationLock => Some(MotionLock::RotationOnly),
            ButtonAction::PanLock => Some(MotionLock::PanOnly),
            _ => None,
        }
    }

    /// The lock in effect after pressing this lock action with `current` in effect: the action's
    /// lock, or no lock when it was already on. Other actions leave `current` as it is.
    pub fn toggled_lock(self, current: MotionLock) -> MotionLock {
        match self.lock() {
            Some(lock) if lock == current => MotionLock::None,
            Some(lock) => lock,
            None => current,
        }
    }
}

/// Why a button choice was refused.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ButtonError {
    /// The button number is not 1 to [`MAX_BUTTON`].
    OutOfRange(i64),
}

impl fmt::Display for ButtonError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ButtonError::OutOfRange(n) => write!(f, "button {n} is not a button: buttons are numbered 1 to {MAX_BUTTON}"),
        }
    }
}

impl std::error::Error for ButtonError {}

/// The index of button `number` in a 32-slot table, `None` outside 1 to [`MAX_BUTTON`].
fn slot(number: u8) -> Option<usize> {
    (1..=MAX_BUTTON).contains(&number).then(|| usize::from(number - 1))
}

/// Each device's own default for its buttons, by button number (see the module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ButtonDefaults([ButtonAction; MAX_BUTTON as usize]);

impl ButtonDefaults {
    /// For a device without a measured table: button 1 opens the menu, button 2 fits the view
    /// (the two-button devices' convention), every other button does nothing.
    pub const GENERIC: ButtonDefaults = {
        let mut a = [ButtonAction::None; MAX_BUTTON as usize];
        a[0] = ButtonAction::Menu;
        a[1] = ButtonAction::Fit;
        ButtonDefaults(a)
    };

    /// No default for any button.
    pub const NONE: ButtonDefaults = ButtonDefaults([ButtonAction::None; MAX_BUTTON as usize]);

    /// A measured device's defaults: `rows` give (button, action); a button not in them does
    /// nothing, and a number outside 1 to [`MAX_BUTTON`] is ignored. A later row for the same
    /// button wins.
    pub fn from_rows(rows: impl IntoIterator<Item = (u8, ButtonAction)>) -> ButtonDefaults {
        let mut out = ButtonDefaults::NONE;
        for (number, action) in rows {
            if let Some(cell) = slot(number).and_then(|i| out.0.get_mut(i)) {
                *cell = action;
            }
        }
        out
    }

    /// The default of button `number` (nothing outside 1 to [`MAX_BUTTON`]).
    pub fn get(&self, number: u8) -> ButtonAction {
        slot(number).and_then(|i| self.0.get(i)).copied().unwrap_or_default()
    }

    /// The buttons that have a default other than nothing, lowest first.
    pub fn assigned(&self) -> impl Iterator<Item = u8> + '_ {
        (1..=MAX_BUTTON).filter(|n| self.get(*n) != ButtonAction::None)
    }
}

/// The user's choices: an action per button where it differs from the device's default. A
/// button without a choice does its device's default ([`ButtonMap::action`]); "Restore Defaults"
/// is an empty map.
///
/// JSON: `{"1": "fit", "2": "menu"}`, only the chosen buttons. Loading is tolerant entry by
/// entry: an entry whose number or action is unusable is dropped and the others kept; a value
/// that is no map at all reads as no choices.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ButtonMap([Option<ButtonAction>; MAX_BUTTON as usize]);

impl ButtonMap {
    /// No choices: every button does its default.
    pub const EMPTY: ButtonMap = ButtonMap([None; MAX_BUTTON as usize]);

    /// The user's choice for button `number`, `None` when it does its default (or is no button).
    pub fn get(&self, number: u8) -> Option<ButtonAction> {
        slot(number).and_then(|i| self.0.get(i)).copied().flatten()
    }

    /// Choose `action` for button `number`, or (`None`) go back to the device's default.
    pub fn set(&mut self, number: u8, action: Option<ButtonAction>) -> Result<(), ButtonError> {
        let cell = slot(number).and_then(|i| self.0.get_mut(i)).ok_or(ButtonError::OutOfRange(i64::from(number)))?;
        *cell = action;
        Ok(())
    }

    /// What button `number` does on a device with `defaults`.
    pub fn action(&self, number: u8, defaults: &ButtonDefaults) -> ButtonAction {
        self.get(number).unwrap_or_else(|| defaults.get(number))
    }

    /// Whether no button has a choice.
    pub fn is_empty(&self) -> bool {
        self.0.iter().all(Option::is_none)
    }

    /// The buttons with a choice and the choice, lowest first.
    pub fn iter(&self) -> impl Iterator<Item = (u8, ButtonAction)> + '_ {
        (1..=MAX_BUTTON).filter_map(|n| Some((n, self.get(n)?)))
    }
}

impl Serialize for ButtonMap {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        let mut map = s.serialize_map(None)?;
        for (number, action) in self.iter() {
            map.serialize_entry(&number.to_string(), &action)?;
        }
        map.end()
    }
}

/// A button number as found in a map key: `"7"` (JSON keys are text) or `7`.
struct Number(u8);

impl FromSeen for Number {
    fn from_seen(seen: Seen) -> Option<Self> {
        let n = match seen {
            Seen::Str(s) => s.trim().parse::<u8>().ok()?,
            Seen::Num(x) if x.fract() == 0.0 && (1.0..=f64::from(MAX_BUTTON)).contains(&x) => {
                // In range and integral, so the conversion is exact.
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let n = x as u8;
                n
            }
            _ => return None,
        };
        slot(n).map(|_| Number(n))
    }
}

/// The entries of a map, read one by one.
struct Entries(ButtonMap);

impl<'de> Deserialize<'de> for Entries {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = Entries;
            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("a map of button numbers to actions")
            }
            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Entries, A::Error> {
                let mut out = ButtonMap::EMPTY;
                // The map has at most as many usable entries as there are buttons; a longer one is
                // still read to its end (it must be consumed), but cheaply.
                while let Some((number, action)) = map.next_entry::<Lenient<Number>, Lenient<ButtonAction>>()? {
                    if let (Some(Number(n)), Some(a)) = (number.0, action.0) {
                        // In range by construction.
                        let _ = out.set(n, Some(a));
                    }
                }
                Ok(Entries(out))
            }
        }
        d.deserialize_map(V)
    }
}

impl<'de> Deserialize<'de> for ButtonMap {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        Ok(LenientMap::<Entries>::deserialize(d)?.0.map(|e| e.0).unwrap_or_default())
    }
}

/// The buttons pressed (not released) in one button event: the bits set in both `state` (the
/// buttons down now) and `changed` (the buttons that changed), as numbers, lowest first.
pub fn presses(state: u32, changed: u32) -> impl Iterator<Item = u8> {
    let down = state & changed;
    (1..=MAX_BUTTON).filter(move |n| down & (1_u32 << (n - 1)) != 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_round_trip_and_unknown_names_are_none() {
        for a in ButtonAction::ALL {
            assert_eq!(ButtonAction::parse(a.id()), Some(a));
            assert_eq!(serde_json::to_value(a).unwrap(), a.id(), "the serde name is the id");
        }
        for bad in ["", "Fit", "view", "view_iso ", "toggle", "\u{0}"] {
            assert_eq!(ButtonAction::parse(bad), None, "{bad:?}");
        }
        let mut ids: Vec<_> = ButtonAction::ALL.iter().map(|a| a.id()).collect();
        ids.dedup();
        assert_eq!(ids.len(), ButtonAction::ALL.len());
    }

    #[test]
    fn a_lock_action_toggles_its_lock() {
        use MotionLock::{None as Free, PanOnly, RotationOnly};
        assert_eq!(ButtonAction::RotationLock.toggled_lock(Free), RotationOnly);
        assert_eq!(ButtonAction::RotationLock.toggled_lock(RotationOnly), Free);
        assert_eq!(ButtonAction::RotationLock.toggled_lock(PanOnly), RotationOnly);
        assert_eq!(ButtonAction::PanLock.toggled_lock(Free), PanOnly);
        assert_eq!(ButtonAction::PanLock.toggled_lock(PanOnly), Free);
        assert_eq!(ButtonAction::Fit.toggled_lock(PanOnly), PanOnly);
    }

    #[test]
    fn generic_defaults_suit_a_two_button_device() {
        let d = ButtonDefaults::GENERIC;
        assert_eq!((d.get(1), d.get(2), d.get(3)), (ButtonAction::Menu, ButtonAction::Fit, ButtonAction::None));
        assert_eq!(d.assigned().collect::<Vec<_>>(), [1, 2]);
        for n in [0, 33, 200, u8::MAX] {
            assert_eq!(d.get(n), ButtonAction::None);
        }
    }

    #[test]
    fn measured_rows_become_defaults_and_out_of_range_rows_are_dropped() {
        let d = ButtonDefaults::from_rows([
            (1, ButtonAction::Menu),
            (32, ButtonAction::ViewIso),
            (0, ButtonAction::Fit),
            (33, ButtonAction::Fit),
            (176, ButtonAction::Fit),
        ]);
        assert_eq!(d.get(1), ButtonAction::Menu);
        assert_eq!(d.get(32), ButtonAction::ViewIso);
        assert_eq!(d.assigned().collect::<Vec<_>>(), [1, 32]);
    }

    #[test]
    fn a_choice_overrides_the_default_and_clearing_it_restores_it() {
        let mut m = ButtonMap::EMPTY;
        let d = ButtonDefaults::GENERIC;
        assert_eq!(m.action(1, &d), ButtonAction::Menu);
        m.set(1, Some(ButtonAction::ViewTop)).unwrap();
        m.set(2, Some(ButtonAction::None)).unwrap();
        assert_eq!((m.action(1, &d), m.action(2, &d), m.action(3, &d)), (ButtonAction::ViewTop, ButtonAction::None, ButtonAction::None));
        m.set(32, Some(ButtonAction::Fit)).unwrap();
        assert_eq!(m.iter().collect::<Vec<_>>(), [(1, ButtonAction::ViewTop), (2, ButtonAction::None), (32, ButtonAction::Fit)]);
        m.set(1, None).unwrap();
        assert_eq!(m.action(1, &d), ButtonAction::Menu);
        for bad in [0, 33, u8::MAX] {
            assert_eq!(m.set(bad, Some(ButtonAction::Fit)), Err(ButtonError::OutOfRange(i64::from(bad))));
            assert_eq!(m.get(bad), None);
        }
        assert!(m.set(0, None).unwrap_err().to_string().contains("1 to 32"));
    }

    #[test]
    fn the_map_round_trips_as_numbered_keys() {
        let mut m = ButtonMap::EMPTY;
        m.set(2, Some(ButtonAction::Menu)).unwrap();
        m.set(27, Some(ButtonAction::RotationLock)).unwrap();
        let v = serde_json::to_value(m).unwrap();
        assert_eq!(v, serde_json::json!({"2": "menu", "27": "rotation_lock"}));
        assert_eq!(serde_json::from_value::<ButtonMap>(v).unwrap(), m);
        assert_eq!(serde_json::to_value(ButtonMap::EMPTY).unwrap(), serde_json::json!({}));
    }

    #[test]
    fn bad_entries_are_dropped_one_by_one() {
        let m: ButtonMap = serde_json::from_str(
            r#"{"1": "fit", "2": "explode", "0": "menu", "33": "menu", "-1": "menu", "x": "menu", "3.5": "menu", "4": null,
                "5": 3, "6": ["fit"], "7": {"a": 1}, " 8 ": "view_top", "99999999999999999999": "fit", "32": "pan_lock"}"#,
        )
        .unwrap();
        assert_eq!(m.iter().collect::<Vec<_>>(), [(1, ButtonAction::Fit), (8, ButtonAction::ViewTop), (32, ButtonAction::PanLock)]);
        for not_a_map in ["3", "\"fit\"", "[1, 2]", "null", "true", "[{\"1\": \"fit\"}]"] {
            assert_eq!(serde_json::from_str::<ButtonMap>(not_a_map).unwrap(), ButtonMap::EMPTY, "{not_a_map}");
        }
    }

    #[test]
    fn presses_are_the_press_edges_only() {
        assert_eq!(presses(0b1, 0b1).collect::<Vec<_>>(), [1]);
        // Button 2 pressed while 1 is held: only 2 is a press.
        assert_eq!(presses(0b11, 0b10).collect::<Vec<_>>(), [2]);
        // A release is no press; a held button with nothing changed is no press.
        assert_eq!(presses(0b01, 0b10).count(), 0);
        assert_eq!(presses(0b11, 0).count(), 0);
        // Several at once, the highest bit, every bit.
        assert_eq!(presses(0x8000_0005, 0x8000_0005).collect::<Vec<_>>(), [1, 3, 32]);
        assert_eq!(presses(u32::MAX, u32::MAX).count(), 32);
    }
}
