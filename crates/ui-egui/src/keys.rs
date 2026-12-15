//! FieldCraft's keyboard shortcuts for the actions it shares with an app it is docked in
//! (SolidCraft's docs/docking-protocol.md, Keys): its own keys, or while docked the host's for
//! each action the host gave keys to. A key is taken only with exactly its modifiers.

use std::collections::BTreeMap;

use egui::{Key, KeyboardShortcut, Modifiers};
use fieldcraft_render::StandardView;

/// An action FieldCraft has a command for, by the protocol's id ([`Action::id`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    Undo,
    Redo,
    Delete,
    New,
    Open,
    Save,
    SaveAs,
    Fit,
    Home,
    View(StandardView),
    Search,
}

const COMMAND: Modifiers = Modifiers { command: true, ..Modifiers::NONE };
const COMMAND_SHIFT: Modifiers = Modifiers { command: true, shift: true, ..Modifiers::NONE };

// FieldCraft's own keys for each action ([`Action::own`]).
const UNDO: &[KeyboardShortcut] = &[KeyboardShortcut::new(COMMAND, Key::Z)];
const REDO: &[KeyboardShortcut] = &[KeyboardShortcut::new(COMMAND_SHIFT, Key::Z), KeyboardShortcut::new(COMMAND, Key::Y)];
const DELETE: &[KeyboardShortcut] = &[KeyboardShortcut::new(Modifiers::NONE, Key::Delete), KeyboardShortcut::new(Modifiers::NONE, Key::Backspace)];
const NEW: &[KeyboardShortcut] = &[KeyboardShortcut::new(COMMAND, Key::N)];
const OPEN: &[KeyboardShortcut] = &[KeyboardShortcut::new(COMMAND, Key::O)];
const SAVE: &[KeyboardShortcut] = &[KeyboardShortcut::new(COMMAND, Key::S)];
const SAVE_AS: &[KeyboardShortcut] = &[KeyboardShortcut::new(COMMAND_SHIFT, Key::S)];
const FIT: &[KeyboardShortcut] = &[KeyboardShortcut::new(Modifiers::NONE, Key::F)];
const SEARCH: &[KeyboardShortcut] = &[KeyboardShortcut::new(COMMAND, Key::K), KeyboardShortcut::new(Modifiers::NONE, Key::S)];

impl Action {
    /// Every action, in the protocol's order.
    pub const ALL: [Action; 17] = [
        Action::Undo,
        Action::Redo,
        Action::Delete,
        Action::New,
        Action::Open,
        Action::Save,
        Action::SaveAs,
        Action::Fit,
        Action::Home,
        Action::View(StandardView::Front),
        Action::View(StandardView::Back),
        Action::View(StandardView::Left),
        Action::View(StandardView::Right),
        Action::View(StandardView::Top),
        Action::View(StandardView::Bottom),
        Action::View(StandardView::Iso),
        Action::Search,
    ];

    /// The protocol's id of the action (craft-dock's `keys::actions`).
    pub fn id(self) -> &'static str {
        match self {
            Action::Undo => "edit.undo",
            Action::Redo => "edit.redo",
            Action::Delete => "edit.delete",
            Action::New => "file.new",
            Action::Open => "file.open",
            Action::Save => "file.save",
            Action::SaveAs => "file.save_as",
            Action::Fit => "view.fit",
            Action::Home => "view.home",
            Action::View(StandardView::Front) => "view.front",
            Action::View(StandardView::Back) => "view.back",
            Action::View(StandardView::Left) => "view.left",
            Action::View(StandardView::Right) => "view.right",
            Action::View(StandardView::Top) => "view.top",
            Action::View(StandardView::Bottom) => "view.bottom",
            Action::View(StandardView::Iso) => "view.isometric",
            Action::Search => "commands.search",
        }
    }

    /// The action of protocol id `id`, when FieldCraft has one.
    pub fn of_id(id: &str) -> Option<Action> {
        Action::ALL.into_iter().find(|action| action.id() == id)
    }

    /// The command that runs it, as the ribbon lists it, where it has one a host may own.
    pub fn command(self) -> Option<&'static str> {
        match self {
            Action::New => Some("file.new"),
            Action::Open => Some("file.open"),
            Action::Save => Some("file.save"),
            Action::SaveAs => Some("file.save_as"),
            _ => None,
        }
    }

    /// FieldCraft's own keys for it: the command search's S as in SolidCraft, Fit's F (over the
    /// view), and the platform's command key for the document's.
    pub fn own(self) -> &'static [KeyboardShortcut] {
        match self {
            Action::Undo => UNDO,
            Action::Redo => REDO,
            Action::Delete => DELETE,
            Action::New => NEW,
            Action::Open => OPEN,
            Action::Save => SAVE,
            Action::SaveAs => SAVE_AS,
            Action::Fit => FIT,
            Action::Home | Action::View(_) => &[],
            Action::Search => SEARCH,
        }
    }
}

/// The keys of each action: the host's, for the actions it gave keys to while docked; FieldCraft's
/// own for the rest.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Keys {
    /// The host's keys by action id.
    host: BTreeMap<&'static str, Vec<KeyboardShortcut>>,
}

impl Keys {
    /// The keys `action` runs from now.
    pub fn of(&self, action: Action) -> &[KeyboardShortcut] {
        self.host.get(action.id()).map_or(action.own(), Vec::as_slice)
    }

    /// The host's keys, which replace FieldCraft's own for each action given.
    pub fn set_host(&mut self, host: impl IntoIterator<Item = (Action, Vec<KeyboardShortcut>)>) {
        self.host = host.into_iter().map(|(action, keys)| (action.id(), keys)).collect();
    }

    /// FieldCraft's own keys again: it is no longer docked.
    pub fn clear_host(&mut self) {
        self.host.clear();
    }

    /// Whether one of `action`'s keys was pressed this frame, with exactly its modifiers; the press
    /// is consumed.
    pub fn consume(&self, ctx: &egui::Context, action: Action) -> bool {
        let shortcuts = self.of(action);
        if shortcuts.is_empty() {
            return false;
        }
        ctx.input_mut(|input| {
            let at = input.events.iter().position(|event| match event {
                egui::Event::Key { key, pressed: true, modifiers, .. } => {
                    shortcuts.iter().any(|s| s.logical_key == *key && solidcraft_ui_kit::exact_modifiers(*modifiers, s.modifiers))
                }
                _ => false,
            });
            at.map(|at| input.events.remove(at)).is_some()
        })
    }

    /// The text of each of `action`'s keys, the first the one menus show.
    pub fn labels(&self, action: Action) -> Vec<String> {
        self.of(action).iter().map(|s| label(*s)).collect()
    }

    /// The text of `action`'s first key, as menus and fields show it (`Ctrl+K`, `Cmd+K`, `S`); empty
    /// when it has none.
    pub fn label(&self, action: Action) -> String {
        self.of(action).first().map_or_else(String::new, |s| label(*s))
    }
}

/// A shortcut's text: the platform's command key as `Cmd` (macOS) or `Ctrl`, then Control on
/// macOS, Alt and Shift, then the key.
pub fn label(shortcut: KeyboardShortcut) -> String {
    let m = shortcut.modifiers;
    let mac = cfg!(target_os = "macos");
    let mut parts = Vec::new();
    if m.command || m.mac_cmd {
        parts.push(if mac { "Cmd" } else { "Ctrl" });
    }
    if m.ctrl && (m.mac_cmd || !m.command) {
        parts.push("Ctrl");
    }
    if m.alt {
        parts.push("Alt");
    }
    if m.shift {
        parts.push("Shift");
    }
    parts.push(shortcut.logical_key.name());
    parts.join("+")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn press(key: Key, modifiers: Modifiers) -> egui::Event {
        egui::Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers }
    }

    /// Whether `keys` takes `event` for `action` in one frame.
    fn takes(keys: &Keys, action: Action, event: egui::Event) -> bool {
        let ctx = egui::Context::default();
        let mut taken = false;
        let mut out = ctx.run_ui(egui::RawInput { events: vec![event], ..Default::default() }, |ui| taken = keys.consume(ui.ctx(), action));
        out.textures_delta.clear();
        taken
    }

    /// FieldCraft's own keys work on its own; the host's replace them for the actions it gave,
    /// and the rest keep FieldCraft's.
    #[test]
    fn the_hosts_keys_replace_fieldcrafts_own() {
        let mut keys = Keys::default();
        assert!(takes(&keys, Action::Undo, press(Key::Z, COMMAND)));
        assert!(!takes(&keys, Action::Undo, press(Key::Z, COMMAND_SHIFT)), "Shift+Z is redo's, not undo's");
        let mac_cmd_ctrl = Modifiers { mac_cmd: true, command: true, ctrl: true, ..Modifiers::NONE };
        assert!(!takes(&keys, Action::Undo, press(Key::Z, mac_cmd_ctrl)), "Control besides Command is another shortcut");
        assert!(takes(&keys, Action::Redo, press(Key::Z, COMMAND_SHIFT)));
        let alt = Modifiers { alt: true, ..Modifiers::NONE };
        keys.set_host([(Action::Undo, vec![KeyboardShortcut::new(alt, Key::U)])]);
        assert!(takes(&keys, Action::Undo, press(Key::U, alt)));
        assert!(!takes(&keys, Action::Undo, press(Key::Z, COMMAND)), "its own key no longer undoes");
        assert!(takes(&keys, Action::Redo, press(Key::Y, COMMAND)), "an action the host did not give keeps its own");
        keys.clear_host();
        assert!(takes(&keys, Action::Undo, press(Key::Z, COMMAND)), "on its own again");
    }

    /// Every action has a distinct protocol id, read back by [`Action::of_id`].
    #[test]
    fn every_action_reads_back_from_its_id() {
        for action in Action::ALL {
            assert_eq!(Action::of_id(action.id()), Some(action));
        }
        assert_eq!(Action::of_id("edit.select_all"), None);
    }

    /// The search's key reads as the ribbon has always shown it.
    #[test]
    fn labels_read_as_the_ribbon_shows_them() {
        assert_eq!(Keys::default().label(Action::Search), crate::appbar::shortcut("K"));
        assert_eq!(label(KeyboardShortcut::new(Modifiers::NONE, Key::End)), "End");
        assert_eq!(Keys::default().label(Action::Home), "");
    }
}
