//! FieldCraft's macOS menu bar (#2382): its entries as kit menu items
//! (`solidcraft_ui_kit::window_chrome::native_menu`), each with an id, run through the same
//! actions as the application bar's File and Help menus. Laid out as SolidCraft's: FieldCraft
//! (Settings… and Quit among the system's entries), File, Edit (the system's entries only),
//! Window and Help.
//!
//! Only macOS has the menu bar; the entries and their ids also build for the tests of every system.

use fieldcraft_engine::catalogue::CATALOGUE;
use serde_json::{Value, json};
use solidcraft_ui_kit::Item;
use solidcraft_ui_kit::window_chrome::native_menu::{self, EditLabels, MenuBar};

use crate::ModelApp;
use crate::files::Prompt;

/// The Recent submenu, refilled when the recent files change.
const RECENT: &str = "menu.file.recent";
const OPEN_RECENT: &str = "file.open_recent";
/// Recent files listed, as in the application bar's File menu.
const RECENT_COUNT: usize = 6;

/// What a menu entry does.
#[derive(Debug, Clone, PartialEq)]
enum Entry {
    Settings,
    Quit,
    New,
    Open,
    Samples,
    OpenRecent(String),
    Save,
    SaveAs,
    SavePacked,
    ReadDeck,
    RunScript,
    /// Write a deck of this format.
    WriteDeck(String),
    Recover,
    StartPage,
    ReportBug,
    CheckUpdates,
    Reinstall,
    CrashReports,
}

/// The entries with a fixed id: the id, the label and the key.
const FIXED: [(Entry, &str, &str, &str); 16] = [
    (Entry::Settings, "ui.settings", "Settings…", "Cmd+,"),
    (Entry::Quit, "app.quit", "Quit FieldCraft", "Cmd+Q"),
    (Entry::New, "file.new", "New", "Cmd+N"),
    (Entry::Open, "file.open", "Open…", "Cmd+O"),
    (Entry::Samples, "file.sample", "Samples…", ""),
    (Entry::Save, "file.save", "Save", "Cmd+S"),
    (Entry::SaveAs, "file.save_as", "Save As…", "Cmd+Shift+S"),
    (Entry::SavePacked, "file.save_packed", "Save With Geometry Embedded…", ""),
    (Entry::ReadDeck, "deck.read", "Read Deck…", ""),
    (Entry::RunScript, "file.script", "Run Script…", ""),
    (Entry::Recover, "file.recover", "Recover…", ""),
    (Entry::StartPage, "ui.start_page", "Start Page", ""),
    (Entry::ReportBug, "help.report_bug", "Report a Bug…", ""),
    (Entry::CheckUpdates, "help.check_updates", "Check for Updates", ""),
    (Entry::Reinstall, "help.reinstall", "Reinstall FieldCraft…", ""),
    (Entry::CrashReports, "help.crash_reports", "Crash Reports…", ""),
];

/// The deck formats FieldCraft writes: the command's id, the format and the label.
fn decks() -> impl Iterator<Item = (&'static str, String, String)> {
    CATALOGUE.iter().filter(|c| c.command() == Some("deck.write")).filter_map(|c| {
        let format = c.preset().get("format").and_then(Value::as_str)?.to_string();
        Some((c.id, format, format!("{}…", c.label)))
    })
}

/// The menu item of an entry with a fixed id.
fn item(entry: &Entry) -> Item {
    let (id, label, key) = FIXED.iter().find(|(e, ..)| e == entry).map_or(("-", "", ""), |(_, id, label, key)| (*id, *label, *key));
    Item::action(id, label, "").key(key)
}

/// The entry with `id` and `params`; `None` for one this menu doesn't have.
fn entry_of(id: &str, params: Option<&Value>) -> Option<Entry> {
    let text = |key: &str| params.and_then(|p| p.get(key)).and_then(Value::as_str).map(str::to_string);
    if id == OPEN_RECENT {
        return text("path").map(Entry::OpenRecent);
    }
    if let Some(format) = text("format") {
        return decks().find(|(deck, f, _)| *deck == id && *f == format).map(|(_, f, _)| Entry::WriteDeck(f));
    }
    FIXED.iter().find(|(_, fixed, ..)| *fixed == id).map(|(entry, ..)| entry.clone())
}

impl Entry {
    /// Whether it would do something now. A question, Settings or a file chooser is answered first,
    /// as it is for a click on the application bar; Quit asks about unsaved changes itself.
    fn enabled(&self, app: &ModelApp) -> bool {
        let free = app.prompt.is_none() && app.picker.is_none() && !app.settings.open && !app.asks_workspace_mode() && app.node_drag.is_none();
        match self {
            Entry::Quit => true,
            Entry::SavePacked => free && (app.session.design.is_some() || !app.session.surfaces.is_empty()),
            Entry::CheckUpdates | Entry::Reinstall => free && app.updates_available(),
            _ => free,
        }
    }

    /// Do it, as the application bar's menus do.
    fn run(self, app: &mut ModelApp, ctx: &egui::Context) {
        if !self.enabled(app) {
            return;
        }
        app.ui.menu = None;
        match self {
            Entry::Settings => app.open_settings(),
            Entry::Quit => {
                app.quit_requested = true;
                ctx.send_viewport_cmd_to(egui::ViewportId::ROOT, egui::ViewportCommand::Close);
            }
            Entry::New => app.new_model(),
            Entry::Open => app.open_dialog(None),
            Entry::Samples => app.prompt = Some(Prompt::Samples),
            Entry::OpenRecent(path) => app.open_path(&path),
            Entry::Save => {
                app.save();
            }
            Entry::SaveAs => {
                app.save_as();
            }
            Entry::SavePacked => {
                app.save_packed();
            }
            Entry::ReadDeck => {
                let _ = app.start("deck.read");
            }
            Entry::RunScript => app.run_script_dialog(),
            Entry::WriteDeck(format) => app.write_deck(&format),
            Entry::Recover => app.prompt = Some(Prompt::Recover),
            Entry::StartPage => app.open_start(),
            Entry::ReportBug => app.report_bug(None),
            Entry::CheckUpdates => app.check_for_updates(),
            Entry::Reinstall => app.reinstall(),
            Entry::CrashReports => app.open_crash_reports(),
        }
    }
}

fn submenu(id: &str, label: &str, children: Vec<Item>) -> Item {
    let mut menu = Item::action(id, label, "");
    menu.children = children;
    menu
}

/// The recent files listed now.
fn recent(app: &ModelApp) -> Vec<String> {
    app.recent.paths.iter().take(RECENT_COUNT).cloned().collect()
}

/// A single `&` in a menu's label marks a key and is not shown, so a path's are doubled.
fn recent_items(paths: &[String]) -> Vec<Item> {
    paths.iter().map(|path| Item::action(OPEN_RECENT, &path.replace('&', "&&"), "").with(json!({ "path": path }))).collect()
}

fn menu_bar(app: &ModelApp) -> MenuBar {
    let decks = decks().map(|(id, format, label)| Item::action(id, &label, "").with(json!({ "format": format }))).collect();
    let file = vec![
        item(&Entry::New),
        item(&Entry::Open),
        submenu(RECENT, "Recent", recent_items(&recent(app))),
        item(&Entry::Samples),
        Item::sep(),
        item(&Entry::Save),
        item(&Entry::SaveAs),
        item(&Entry::SavePacked),
        Item::sep(),
        item(&Entry::ReadDeck),
        submenu("menu.file.write_deck", "Write Deck", decks),
        item(&Entry::RunScript),
        Item::sep(),
        item(&Entry::Recover),
    ];
    let mut help = vec![item(&Entry::ReportBug)];
    if app.updates_available() {
        help.extend([item(&Entry::CheckUpdates), item(&Entry::Reinstall)]);
    }
    help.push(item(&Entry::CrashReports));
    MenuBar {
        title: "FieldCraft".into(),
        version: crate::VERSION.into(),
        app: vec![item(&Entry::Settings)],
        quit: item(&Entry::Quit),
        menus: vec![
            submenu("menu.file", "File", file),
            submenu(native_menu::EDIT, "Edit", Vec::new()),
            submenu(native_menu::WINDOW, "Window", vec![item(&Entry::StartPage)]),
            submenu("menu.help", "Help", help),
        ],
        edit_labels: EditLabels {
            undo: "Undo".into(),
            redo: "Redo".into(),
            cut: "Cut".into(),
            copy: "Copy".into(),
            paste: "Paste".into(),
            select_all: "Select All".into(),
        },
    }
}

/// An Edit menu entry chosen with the mouse (its key comes as a key press).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MenuEdit {
    Undo,
    Redo,
    Cut,
    Copy,
    Paste,
    SelectAll,
}

/// Which Edit entries would do something now.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct EditState {
    pub undo: bool,
    pub redo: bool,
    /// Cut, Paste and Select All: a text field has the keyboard.
    pub text: bool,
    /// Copy: a text field has the keyboard, or label text (a message, say) is selected.
    pub copy: bool,
}

/// The Edit menu's state: a text field's own editing, else the model's undo and redo. All off while
/// a panel's own window has the keyboard: its text fields take the keys, and the menu would act on
/// the main window.
pub fn edit_state(app: &ModelApp, ctx: &egui::Context) -> EditState {
    if ctx.input(|i| i.raw.viewports.iter().any(|(id, v)| *id != egui::ViewportId::ROOT && v.focused == Some(true))) {
        return EditState::default();
    }
    let text = ctx.text_edit_focused();
    let copy = text || ctx.plugin::<egui::text_selection::LabelSelectionState>().lock().has_selection();
    let model = app.busy().is_none() && Entry::Save.enabled(app) && !app.start_shown();
    EditState { undo: text || (model && app.session.can_undo()), redo: text || (model && app.session.can_redo()), text, copy }
}

/// Do an Edit entry chosen with the mouse: what its key does.
pub fn menu_edit(app: &mut ModelApp, ctx: &egui::Context, raw: &mut egui::RawInput, edit: MenuEdit) {
    let state = edit_state(app, ctx);
    let mut key = |key: egui::Key, shift: bool| {
        let modifiers = egui::Modifiers { command: true, mac_cmd: cfg!(target_os = "macos"), shift, ..Default::default() };
        raw.events.extend([true, false].map(|pressed| egui::Event::Key { key, physical_key: None, pressed, repeat: false, modifiers }));
    };
    match edit {
        MenuEdit::Undo if state.text => key(egui::Key::Z, false),
        MenuEdit::Redo if state.text => key(egui::Key::Z, true),
        MenuEdit::SelectAll if state.text => key(egui::Key::A, false),
        MenuEdit::Undo if state.undo => drop(app.run("edit.undo", json!({}))),
        MenuEdit::Redo if state.redo => drop(app.run("edit.redo", json!({}))),
        MenuEdit::Cut if state.text => ctx.send_viewport_cmd_to(raw.viewport_id, egui::ViewportCommand::RequestCut),
        MenuEdit::Copy if state.copy => ctx.send_viewport_cmd_to(raw.viewport_id, egui::ViewportCommand::RequestCopy),
        MenuEdit::Paste if state.text => ctx.send_viewport_cmd_to(raw.viewport_id, egui::ViewportCommand::RequestPaste),
        _ => {}
    }
}

/// The menu bar, owned and updated on eframe's main thread.
#[cfg(target_os = "macos")]
pub struct NativeMenu {
    menu: native_menu::NativeMenu,
    recent: Vec<String>,
}

#[cfg(target_os = "macos")]
impl NativeMenu {
    pub fn new(app: &ModelApp, ctx: &egui::Context) -> Result<Self, String> {
        // The system's About and Hide entries are labelled here, outside any frame's language.
        let _lang = crate::i18n::scope(&app.prefs.language);
        let native = Self { menu: native_menu::NativeMenu::new(&menu_bar(app), ctx)?, recent: recent(app) };
        native.update(app);
        Ok(native)
    }

    /// Run the entries chosen since the last frame.
    pub fn run_chosen(&mut self, app: &mut ModelApp, ctx: &egui::Context) {
        for (id, params) in self.menu.events() {
            match entry_of(&id, params.as_ref()) {
                Some(entry) => entry.run(app, ctx),
                None => log::warn!("menu bar: no entry `{id}`"),
            }
        }
    }

    /// Follow the app: the recent files, and which entries would do something.
    pub fn tick(&mut self, app: &ModelApp) {
        let now = recent(app);
        if self.recent != now {
            if let Err(e) = self.menu.replace(RECENT, &recent_items(&now)) {
                log::warn!("menu bar, recent files: {e}");
            }
            self.recent = now;
        }
        self.update(app);
    }

    fn update(&self, app: &ModelApp) {
        self.menu.update(|id, params| entry_of(id, params).is_some_and(|entry| entry.enabled(app)));
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_engine::Session;

    use super::*;

    fn leaves(items: &[Item], out: &mut Vec<Item>) {
        for item in items {
            if item.children.is_empty() {
                out.push(item.clone());
            } else {
                leaves(&item.children, out);
            }
        }
    }

    /// Every entry that can be chosen, with its id and parameters.
    fn entries(app: &ModelApp) -> Vec<Item> {
        let bar = menu_bar(app);
        let mut all = vec![];
        leaves(&bar.app, &mut all);
        leaves(std::slice::from_ref(&bar.quit), &mut all);
        leaves(&bar.menus, &mut all);
        all.retain(|i| !i.is_sep() && !i.id.starts_with("menu."));
        all
    }

    #[test]
    fn every_entry_of_the_menu_bar_runs_its_own_action() {
        let mut app = ModelApp::new(Session::default());
        app.recent.paths = vec!["/work/a.fieldcraft".into()];
        let mut seen: Vec<Entry> = vec![];
        for item in entries(&app) {
            let entry = entry_of(&item.id, item.params.as_ref()).unwrap_or_else(|| panic!("`{}` {:?} runs nothing", item.id, item.params));
            assert!(!item.label.is_empty() && !seen.contains(&entry), "{entry:?} has a label and is listed once");
            seen.push(entry);
        }
        assert!(seen.contains(&Entry::OpenRecent("/work/a.fieldcraft".into())));
        assert!(seen.iter().any(|e| matches!(e, Entry::WriteDeck(_))), "the deck formats are listed");
        for (id, params) in [
            (OPEN_RECENT, None),
            ("deck.write.abaqus", Some(json!({"format": "nothing"}))),
            ("solid.nothing", None),
            (RECENT, None),
            (native_menu::WINDOW, None),
            (native_menu::EDIT, None),
        ] {
            assert_eq!(entry_of(id, params.as_ref()), None, "{id} {params:?}");
        }
    }

    #[test]
    fn settings_opens_from_the_menu_and_a_question_comes_first() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.prompt = Some(Prompt::Samples);
        for (entry, ..) in FIXED.iter().filter(|(e, ..)| *e != Entry::Quit) {
            assert!(!entry.enabled(&app), "{entry:?} waits for the question");
        }
        Entry::Settings.run(&mut app, &ctx);
        assert!(!app.settings.open, "the question is answered first");
        app.prompt = None;
        Entry::Settings.run(&mut app, &ctx);
        assert!(app.settings.open);
        assert!(!Entry::New.enabled(&app) && Entry::Quit.enabled(&app), "only Quit acts behind Settings");
    }

    #[test]
    fn the_edit_menu_undoes_the_model_or_the_text_being_typed() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        let mut raw = egui::RawInput::default();
        assert_eq!(edit_state(&app, &ctx), EditState { undo: false, redo: false, text: false, copy: false });
        app.run("mesh.node.add", json!({"label": 1, "xyz": [0.0, 0.0, 0.0]})).unwrap();
        assert!(edit_state(&app, &ctx).undo);
        menu_edit(&mut app, &ctx, &mut raw, MenuEdit::Undo);
        assert_eq!((app.session.can_undo(), app.session.can_redo()), (false, true), "Undo acts on the model");
        menu_edit(&mut app, &ctx, &mut raw, MenuEdit::Redo);
        assert!(app.session.can_undo() && raw.events.is_empty(), "no key press is made up");
    }

    #[test]
    fn the_file_menu_waits_for_an_open_file_chooser() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.services.pick_file = Some(Box::new(|_| Box::pin(std::future::pending())));
        assert!(Entry::New.enabled(&app));
        Entry::SaveAs.run(&mut app, &ctx);
        assert!(app.picker.is_some());
        assert!(!Entry::New.enabled(&app) && !Entry::OpenRecent("/work/a.fc".into()).enabled(&app));
    }

    #[test]
    fn the_edit_menu_edits_the_text_field_with_the_keyboard() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.run("mesh.node.add", json!({"label": 1, "xyz": [0.0, 0.0, 0.0]})).unwrap();
        let mut text = "abc".to_string();
        for _ in 0..2 {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| ui.text_edit_singleline(&mut text).request_focus());
            out.textures_delta.clear();
        }
        assert_eq!(edit_state(&app, &ctx), EditState { undo: true, redo: true, text: true, copy: true });
        let mut raw = egui::RawInput::default();
        menu_edit(&mut app, &ctx, &mut raw, MenuEdit::Undo);
        menu_edit(&mut app, &ctx, &mut raw, MenuEdit::SelectAll);
        let pressed: Vec<egui::Key> =
            raw.events.iter().filter_map(|e| if let egui::Event::Key { key, pressed: true, .. } = e { Some(*key) } else { None }).collect();
        assert_eq!(pressed, [egui::Key::Z, egui::Key::A], "the field gets its keys");
        assert!(app.session.can_undo(), "the model keeps its last change");
    }

    #[test]
    fn the_edit_menu_is_off_while_a_panel_window_has_the_keyboard() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        app.run("mesh.node.add", json!({"label": 1, "xyz": [0.0, 0.0, 0.0]})).unwrap();
        let mut raw = egui::RawInput::default();
        let panel = egui::ViewportInfo { focused: Some(true), ..Default::default() };
        raw.viewports.insert(egui::ViewportId::from_hash_of("panel"), panel);
        let _ = ctx.run_ui(raw.clone(), |_| {});
        assert_eq!(edit_state(&app, &ctx), EditState::default());
        menu_edit(&mut app, &ctx, &mut raw, MenuEdit::Undo);
        assert!(app.session.can_undo(), "the model keeps its last change");
    }

    #[test]
    fn a_recent_file_keeps_the_ampersand_in_its_name() {
        let items = recent_items(&["/work/R&D/beam.fc".into()]);
        assert_eq!(items[0].label, "/work/R&&D/beam.fc");
        assert_eq!(entry_of(&items[0].id, items[0].params.as_ref()), Some(Entry::OpenRecent("/work/R&D/beam.fc".into())));
    }

    #[test]
    fn every_key_belongs_to_one_entry() {
        let keys: Vec<&str> = FIXED.iter().map(|(.., key)| *key).filter(|k| !k.is_empty()).collect();
        assert_eq!(keys, ["Cmd+,", "Cmd+Q", "Cmd+N", "Cmd+O", "Cmd+S", "Cmd+Shift+S"]);
    }
}
