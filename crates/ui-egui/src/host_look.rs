//! The host's look and keys (craft-dock features `look`, `keys`), which FieldCraft takes as its own
//! while it has a host: docked in its window on the desktop or framed in its page on the web.

use crate::ModelApp;

/// The host's look (feature `look`) as FieldCraft takes it: every table the host's theme sets
/// (colours, radii, border roles, icon colours), read by the kit's own reader over its dark or
/// light, a name FieldCraft's kit does not have ignored, a value that does not read refused with
/// its name.
pub(crate) fn look_tokens(look: &craft_dock::protocol::Look) -> Result<crate::theme::HostLook, String> {
    use solidcraft_ui_kit::theme_files::{LookTables, look_of_tables};
    let tables =
        LookTables { colors: look.colors.clone(), radii: look.radii.clone(), borders: look.borders.clone(), icon_palette: look.icon_palette.clone() };
    let (tokens, icons) = look_of_tables(look.dark, &tables)?;
    Ok(crate::theme::HostLook { custom: solidcraft_theme::Custom { dark: look.dark, tokens }, icons })
}

/// The host's keys (feature `keys`) as FieldCraft's: each action FieldCraft has runs from the
/// host's keys instead of its own. The answer lists the actions taken and, with why, the rest: one
/// FieldCraft has no command for, one none of whose keys it can read, one whose command the host
/// owns now (`owned`; whether the host owns it is checked again at each press, [`ModelApp::pressed`]).
pub(crate) fn host_keys(
    bindings: &craft_dock::protocol::Bindings,
    owned: impl Fn(crate::keys::Action) -> bool,
) -> (Vec<(crate::keys::Action, Vec<egui::KeyboardShortcut>)>, craft_dock::protocol::KeysTaken) {
    let mut keys = Vec::new();
    let mut taken = craft_dock::protocol::KeysTaken::default();
    for (id, chords) in bindings {
        let Some(action) = crate::keys::Action::of_id(id) else {
            taken.refused.insert(id.clone(), "FieldCraft has no command for it".to_owned());
            continue;
        };
        let read: Vec<egui::KeyboardShortcut> = chords.iter().filter_map(craft_dock::input::shortcut_of).collect();
        if read.is_empty() && !chords.is_empty() {
            taken.refused.insert(id.clone(), format!("none of its keys reads: {chords:?}"));
            continue;
        }
        keys.push((action, read));
        if owned(action) {
            taken.refused.insert(id.clone(), "the host's own command runs it".to_owned());
        } else {
            taken.applied.push(id.clone());
        }
    }
    (keys, taken)
}

impl ModelApp {
    /// Take the host's look as FieldCraft's own (feature `look`), from the next appearance pass on,
    /// and answer it.
    pub(crate) fn take_host_look(&mut self, ctx: &egui::Context) {
        let Some((req, look)) = craft_dock::look::take(ctx) else { return };
        let result = look_tokens(&look).map(|host| self.host_look = Some(host));
        if let Err(reason) = &result {
            log::warn!("the host's look was not taken: {reason}");
        }
        craft_dock::look::answer(ctx, req, result.map_err(craft_dock::look::refused));
    }

    /// Take the host's keys for the actions both apps have in place of FieldCraft's own (feature
    /// `keys`), and answer which FieldCraft follows.
    pub(crate) fn take_host_keys(&mut self, ctx: &egui::Context) {
        let Some((req, bindings)) = craft_dock::keys::take(ctx) else { return };
        let (keys, taken) = host_keys(&bindings, |action| self.host_owns_action(action));
        self.keys.set_host(keys);
        craft_dock::keys::answer(ctx, req, taken);
    }
}

#[cfg(test)]
mod look_tests {
    use super::*;

    /// The host's colours go in by name over the kit's own; an unknown name is ignored, and a
    /// colour that does not read refuses the look.
    #[test]
    fn the_hosts_colours_become_the_kits() {
        let look = |accent: &str| craft_dock::protocol::Look {
            dark: true,
            colors: [("accent".to_owned(), vec![accent.to_owned()]), ("not_a_token".to_owned(), vec!["#000000ff".to_owned()])].into_iter().collect(),
            ..Default::default()
        };
        let host = look_tokens(&look("#3d7eeaff")).expect("the look reads");
        assert!(host.custom.dark);
        assert_eq!(host.custom.tokens.accent, egui::Color32::from_rgb(0x3d, 0x7e, 0xea));
        assert_eq!(host.custom.tokens.panel, solidcraft_theme::Tokens::dark().panel, "a colour not sent is the kit's own");
        assert!(look_tokens(&look("blue")).is_err());
    }

    /// A custom theme that sets radii, border roles and icon colours, sent as SolidCraft builds its
    /// look (every table its theme sets, `theme_files::look_tables`), is the host's palette and
    /// icon colours in FieldCraft.
    #[test]
    fn a_custom_themes_radii_borders_and_icons_reach_fieldcraft() {
        use solidcraft_ui_kit::theme_files;
        let file = theme_files::from_value(&serde_json::json!({"format": theme_files::FORMAT, "name": "Workshop", "base": "dark",
            "colors": {"panel": "#2b2520", "accent": "#c0562f"},
            "radii": {"radius_md": 1, "control_radius": 0},
            "borders": {"control": {"width": 2, "color": "#6a5f50"}},
            "icon_palette": {"solid": ["#c0562f", "#a8461f", "#e08a63"]}}))
        .expect("the theme reads");
        let host = theme_files::resolve(&file);
        let icons = theme_files::resolve_icon_palette(&file, &Default::default());
        let theme_files::LookTables { colors, radii, borders, icon_palette } = theme_files::look_tables(&host, icons);
        let taken = look_tokens(&craft_dock::protocol::Look { dark: true, colors, radii, borders, icon_palette }).expect("the look reads");
        assert_eq!(taken.custom.tokens.panel, host.panel, "colours");
        assert_eq!((taken.custom.tokens.radius_md, taken.custom.tokens.control_radius), (host.radius_md, host.control_radius), "radii");
        assert_eq!(taken.custom.tokens.borders, host.borders, "border roles");
        assert_eq!(taken.custom.tokens, host, "the whole palette");
        assert_eq!(taken.icons, icons, "icon colours");
    }
}

#[cfg(test)]
mod keys_tests {
    use craft_dock::keys::actions;
    use craft_dock::protocol::Chord;

    use super::*;
    use crate::keys::Action;

    /// The host's keys replace FieldCraft's for the actions it has; an action it has no command
    /// for, whose command the host owns, or none of whose keys reads, is refused with why.
    #[test]
    fn the_hosts_keys_are_taken_for_fieldcrafts_actions() {
        let alt_u = Chord { key: "u".into(), alt: true, ..Chord::default() };
        let bindings = [
            (actions::UNDO.to_owned(), vec![alt_u]),
            (actions::SAVE.to_owned(), vec![Chord { key: "s".into(), command: true, ..Chord::default() }]),
            (actions::SELECT_ALL.to_owned(), vec![Chord { key: "a".into(), command: true, ..Chord::default() }]),
        ]
        .into();
        let (keys, taken) = host_keys(&bindings, |action| action == Action::Save);
        let alt = egui::Modifiers { alt: true, ..egui::Modifiers::NONE };
        let save = egui::KeyboardShortcut::new(egui::Modifiers::COMMAND, egui::Key::S);
        assert_eq!(keys, vec![(Action::Undo, vec![egui::KeyboardShortcut::new(alt, egui::Key::U)]), (Action::Save, vec![save])]);
        assert_eq!(taken.applied, vec![actions::UNDO.to_owned()]);
        assert_eq!(taken.refused.keys().map(String::as_str).collect::<Vec<_>>(), vec![actions::SELECT_ALL, actions::SAVE]);
    }

    /// An action none of whose keys reads is refused; one whose keys were taken away has none.
    #[test]
    fn an_action_with_no_key_that_reads_is_refused() {
        let bindings =
            [(actions::REDO.to_owned(), vec![Chord { key: "NoSuchKey".into(), ..Chord::default() }]), (actions::UNDO.to_owned(), Vec::new())].into();
        let (keys, taken) = host_keys(&bindings, |_| false);
        assert_eq!(keys, vec![(Action::Undo, Vec::new())]);
        assert_eq!((taken.applied, taken.refused.contains_key(actions::REDO)), (vec![actions::UNDO.to_owned()], true));
    }

    /// Every action FieldCraft has is one of the protocol's.
    #[test]
    fn fieldcrafts_actions_are_the_protocols() {
        for action in Action::ALL {
            assert!(actions::ALL.contains(&action.id()), "{}", action.id());
        }
    }
}
