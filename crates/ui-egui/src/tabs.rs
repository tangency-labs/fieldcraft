//! Several models open in one window, each in a tab of the title bar's strip ([`crate::appbar`]).
//!
//! The model shown is [`ModelApp::session`], as with one model; the others are kept whole beside it ([`Parked`]: the
//! session with its results and undo history, the camera, the picks, the tab of the ribbon and an open form) and trade places with
//! it when their tab is chosen. What the window drew of the model before goes as when a command opens another one
//! ([`ModelApp::document_replaced`]).
//!
//! A background job or an open file chooser belongs to the model shown: tabs change once it has ended.

use fieldcraft_engine::Session;
use fieldcraft_render::Camera;
use serde_json::{Value, json};

use crate::files::{self, Prompt, Replace};
use crate::selection::Selection;
use crate::{ModelApp, ParamsDialog, Tab, Workspace, reply};

/// Models open at once in a window.
pub const MOST: usize = 32;

/// The tabs beside the one shown.
#[derive(Default)]
pub(crate) struct Tabs {
    /// The others, in the strip's order.
    parked: Vec<Parked>,
    /// The models given up in the question before restarting to update, by their tabs' numbers: they stay open until the
    /// window closes, as another answer may call the restart off.
    given_up: Vec<u64>,
    /// A Ctrl+Tab to follow at the next frame's start: whether to the next tab, else to the previous one.
    turn: Option<bool>,
    /// The shown one's place among them.
    at: usize,
    /// The shown one's number ([`ModelApp::documents`]).
    id: u64,
    /// The numbers given out so far.
    made: u64,
    /// The model shown came back with something drawn, and is not drawn yet: its first picture is not fitted, as a
    /// model's that was empty is.
    pub(crate) as_left: bool,
}

/// A model whose tab is not shown.
struct Parked {
    id: u64,
    session: Session,
    cam: Camera,
    workspace: Workspace,
    tab: Tab,
    dialog: Option<ParamsDialog>,
    reply: Option<reply::Reply>,
    /// What was picked, which an open form follows, and the picks' generation.
    picks: (Selection, u64),
    /// Something of it was drawn.
    drawn: bool,
    /// [`ModelApp::imported_document`] of this model.
    imported: Option<u64>,
    /// The imported results its view was fitted to, so coming back does not fit it again.
    external_fit: Option<(u64, usize, u64, Option<String>)>,
}

/// What the strip and the control channel say of a tab.
pub(crate) struct Row {
    pub(crate) name: String,
    pub(crate) path: Option<String>,
    pub(crate) unsaved: bool,
    /// Its tooltip: the file, and what opening it migrated.
    pub(crate) place: String,
}

fn row(s: &Session) -> Row {
    let migrated = s.migrated_from.map(|n| format!(" (from format {n})")).unwrap_or_default();
    let mut place = s.path.clone().unwrap_or_else(|| "Not saved yet".into());
    if let Some(n) = s.migrated_from {
        place.push_str(&format!("\nOpened from a format {n} file: the first save keeps that file as a copy beside it"));
        for note in &s.migration_notes {
            place.push_str(&format!("\n{note}"));
        }
    }
    Row { name: format!("{}{migrated}", files::model_name(s)), path: s.path.clone(), unsaved: s.is_dirty(), place }
}

impl ModelApp {
    /// The tabs, in the strip's order, and which is shown.
    pub(crate) fn tab_rows(&self) -> (Vec<Row>, usize) {
        let at = self.tabs.at.min(self.tabs.parked.len());
        let mut rows: Vec<Row> = self.tabs.parked.iter().map(|p| row(&p.session)).collect();
        rows.insert(at, row(&self.session));
        (rows, at)
    }

    /// Every open model with its tab's number, which stays its own while it is open; the one shown last. The host
    /// autosaves each.
    pub fn documents(&self) -> impl Iterator<Item = (u64, &Session)> {
        self.tabs.parked.iter().map(|p| (p.id, &p.session)).chain([(self.tabs.id, &self.session)])
    }

    /// A tab, in the strip's order, whose model is not shown and has unsaved work.
    fn unsaved_tab(&self) -> Option<usize> {
        self.find_unsaved(|_| true)
    }

    fn find_unsaved(&self, asked: impl Fn(&Parked) -> bool) -> Option<usize> {
        let j = self.tabs.parked.iter().position(|p| files::unsaved_work(&p.session, p.imported) && asked(p))?;
        Some(if j < self.tabs.at { j } else { j + 1 })
    }

    /// Whether any open model has unsaved work.
    pub(crate) fn any_unsaved_work(&self) -> bool {
        self.has_unsaved_work() || self.unsaved_tab().is_some()
    }

    /// Ask about the unsaved work of each open model in turn before restarting to update. Returns whether the restart waits:
    /// for an answer, or for a job (the status says so).
    pub(crate) fn ask_before_update(&mut self) -> bool {
        self.tabs.given_up.clear();
        // Asking about several models shows each in turn.
        if self.unsaved_tab().is_some() && self.ready_to_switch().is_err() {
            return true;
        }
        if self.has_unsaved_work() {
            self.prompt = Some(Prompt::Unsaved(Replace::Update));
            return true;
        }
        self.ask_about_next()
    }

    /// The shown model was saved or given up before restarting to update: on to the next with unsaved work, if any.
    /// Returns whether one is left to ask about. All stay open until the window closes: the next answer may be Cancel.
    pub(crate) fn next_before_update(&mut self) -> bool {
        self.tabs.given_up.push(self.tabs.id);
        if self.unanswered_tab().is_none() {
            return false;
        }
        self.stays(Replace::Update) || self.ask_about_next()
    }

    /// Show the next model with unsaved work that is not given up, and ask about it. Returns whether the restart waits.
    fn ask_about_next(&mut self) -> bool {
        let Some(i) = self.unanswered_tab() else { return false };
        if self.show_tab(i).is_ok() {
            self.prompt = Some(Prompt::Unsaved(Replace::Update));
        }
        true
    }

    /// [`Self::unsaved_tab`] among the models not given up.
    fn unanswered_tab(&self) -> Option<usize> {
        self.find_unsaved(|p| !self.tabs.given_up.contains(&p.id))
    }

    /// The shown model was saved or given up before closing its tab.
    pub(crate) fn close_answered(&mut self) {
        if !self.stays(Replace::CloseTab) {
            self.close_shown();
        }
    }

    /// Whether the shown model cannot go yet, a job having started while the question was open: its result would come to
    /// another tab's model. The question about `next` stays open, if it still has unsaved work.
    fn stays(&mut self, next: Replace) -> bool {
        let busy = self.ready_to_switch().is_err();
        if busy && self.has_unsaved_work() {
            self.prompt = Some(Prompt::Unsaved(next));
        }
        busy
    }

    /// `Err` (and the status says why) while the shown model has to stay: a job works on it, or a file is being chosen
    /// for it.
    fn ready_to_switch(&mut self) -> Result<(), String> {
        self.ensure_idle()?;
        if self.picker.is_some() {
            let e = "a file is being chosen for this model: finish or cancel that first".to_string();
            self.set_status(e.clone(), true);
            return Err(e);
        }
        Ok(())
    }

    /// Show `next` in place of the shown model, which is returned.
    fn swap(&mut self, next: Parked) -> Parked {
        let Parked { id, mut session, cam, workspace, tab, mut dialog, reply, picks: (picked, seen), drawn, imported, external_fit } = next;
        // The window's preferences may have changed since this model was shown.
        session.origin = self.session.origin;
        session.usage = self.session.usage.clone();
        session.default_units = self.session.default_units.clone();
        session.spacemouse = self.session.spacemouse;
        let before = Parked {
            id: std::mem::replace(&mut self.tabs.id, id),
            session: std::mem::replace(&mut self.session, session),
            cam: std::mem::replace(&mut self.cam, cam),
            workspace: self.ui.workspace,
            tab: self.ui.tab,
            dialog: self.dialog.take(),
            reply: self.reply.take(),
            picks: (std::mem::take(&mut self.pick.selection), self.pick.generation),
            drawn: !self.display.1.bounds.is_empty(),
            imported: std::mem::replace(&mut self.imported_document, imported),
            external_fit: self.external_fit.take(),
        };
        // Resets what the window holds of the model before.
        self.model_changed();
        // The model comes back as it was left, not framed anew.
        self.camera_seen = self.session.camera_requests();
        self.reframe = None;
        self.tabs.as_left = drawn;
        // Its picks too: to a form that follows them they are the ones it has seen, not a change.
        self.pick.selection = picked;
        self.pick.generation = self.pick.generation.wrapping_add(1);
        if let Some(d) = &mut dialog {
            d.picks_seen = d.picks_seen.filter(|g| *g == seen).map(|_| self.pick.generation);
        }
        self.ui.workspace = workspace;
        self.ui.tab = tab;
        self.dialog = dialog;
        self.reply = reply;
        self.external_fit = external_fit;
        // Results it had, imported ones too, are not new: they do not bring up their ribbon tab.
        self.results_shown = self.session.results_view.is_some() || self.external_fit.is_some();
        self.shape_shown = self.session.results_view.as_ref().map(|v| (v.step.clone(), v.mode));
        before
    }

    /// Open an empty model in a tab of its own, after the others.
    pub fn new_tab(&mut self) -> Result<(), String> {
        self.ready_to_switch()?;
        if self.tabs.parked.len() + 1 >= MOST {
            let e = format!("{MOST} models are open: close one first");
            self.set_status(e.clone(), true);
            return Err(e);
        }
        self.tabs.made = self.tabs.made.saturating_add(1);
        let empty = Parked {
            id: self.tabs.made,
            session: self.session.empty_like(),
            cam: self.cam,
            workspace: self.ui.workspace,
            tab: self.ui.tab,
            dialog: None,
            reply: None,
            picks: Default::default(),
            drawn: false,
            imported: None,
            external_fit: None,
        };
        let before = self.swap(empty);
        let at = self.tabs.at.min(self.tabs.parked.len());
        self.tabs.parked.insert(at, before);
        self.tabs.at = self.tabs.parked.len();
        self.load_new();
        Ok(())
    }

    /// Show the model of tab `i`, counted from 0 in the strip's order.
    pub fn show_tab(&mut self, i: usize) -> Result<(), String> {
        let at = self.tabs.at;
        if i == at {
            return Ok(());
        }
        if i > self.tabs.parked.len() {
            return Err(format!("there is no tab {i} ({} open, counted from 0)", self.tabs.parked.len() + 1));
        }
        self.ready_to_switch()?;
        let next = self.tabs.parked.remove(if i < at { i } else { i - 1 });
        let before = self.swap(next);
        let place = if at < i { at } else { at - 1 };
        self.tabs.parked.insert(place.min(self.tabs.parked.len()), before);
        self.tabs.at = i;
        Ok(())
    }

    /// Ctrl+Tab shows the next tab and Ctrl+Shift+Tab the previous one, going round at the ends, also while a text field
    /// has the keyboard. It is Control on a Mac too, where Cmd+Tab switches applications.
    ///
    /// The tab changes when the next frame starts ([`Self::turn_tab`]): a field gives the keyboard up in this one, so
    /// what was typed goes to its own model.
    pub(crate) fn tab_keys(&mut self, ctx: &egui::Context) {
        // Settings and a question are modal: the model they are over stays.
        if self.tabs.parked.is_empty() || self.settings.open || self.prompt.is_some() {
            return;
        }
        let ctrl = egui::Modifiers::CTRL;
        let (previous, next) = ctx.input_mut(|i| {
            // Shift first: the plain shortcut matches it too.
            let previous = i.consume_key(ctrl | egui::Modifiers::SHIFT, egui::Key::Tab);
            (previous, i.consume_key(ctrl, egui::Key::Tab))
        });
        if !previous && !next {
            return;
        }
        if let Some(id) = ctx.memory(|m| m.focused()) {
            ctx.memory_mut(|m| m.surrender_focus(id));
        }
        self.tabs.turn = Some(next);
        ctx.request_repaint_of(egui::ViewportId::ROOT);
    }

    /// Show the tab the last frame's Ctrl+Tab asked for ([`Self::tab_keys`]).
    pub(crate) fn turn_tab(&mut self) {
        let Some(next) = self.tabs.turn.take() else { return };
        // What was typed may have brought up a question about this model.
        if self.prompt.is_some() {
            return;
        }
        let (at, n) = (self.tabs.at, self.tabs.parked.len() + 1);
        self.close_start();
        // A refusal (a job runs, a file is being chosen) is told in the status line.
        let _ = self.show_tab(if next { (at + 1) % n } else { (at + n - 1) % n });
    }

    /// Close tab `i`, asking first about unsaved changes (and showing the model they are of). The last tab's place is
    /// taken by an empty model.
    pub fn close_tab(&mut self, i: usize) -> Result<(), String> {
        self.ready_to_switch()?;
        if self.tabs.parked.is_empty() {
            self.new_model();
            return Ok(());
        }
        if i != self.tabs.at {
            let j = if i < self.tabs.at { i } else { i - 1 };
            let Some(p) = self.tabs.parked.get(j) else { return Err(format!("there is no tab {i}")) };
            if !files::unsaved_work(&p.session, p.imported) {
                let closed = self.tabs.parked.remove(j);
                if i < self.tabs.at {
                    self.tabs.at -= 1;
                }
                files::off_thread("fieldcraft drop".into(), move || drop(closed));
                return Ok(());
            }
            self.show_tab(i)?;
        }
        if self.has_unsaved_work() {
            self.prompt = Some(Prompt::Unsaved(Replace::CloseTab));
        } else {
            self.close_shown();
        }
        Ok(())
    }

    /// Ctrl/Cmd+W closes the shown model's tab as its × does, asking first about unsaved changes; not behind a question,
    /// which is about this model already.
    pub(crate) fn close_key(&mut self, ctx: &egui::Context) {
        if self.prompt.is_none() && ctx.input_mut(|i| i.consume_key(egui::Modifiers::COMMAND, egui::Key::W)) {
            // A refusal (a job runs, a file is being chosen) is told in the status line.
            let _ = self.close_tab(self.tabs.at);
        }
    }

    /// Close the shown model's tab, whatever it holds: the one after it is shown, else the one before.
    pub(crate) fn close_shown(&mut self) {
        let n = self.tabs.parked.len();
        if n == 0 {
            self.load_new();
            return;
        }
        let i = self.tabs.at.min(n - 1);
        let next = self.tabs.parked.remove(i);
        let closed = self.swap(next);
        self.tabs.at = i;
        // It may be large: freed off the window thread.
        files::off_thread("fieldcraft drop".into(), move || drop(closed));
    }

    /// Move tab `from` to place `to` of the strip.
    pub(crate) fn move_tab(&mut self, from: usize, to: usize) {
        let at = self.tabs.at.min(self.tabs.parked.len());
        let mut order: Vec<Option<Parked>> = std::mem::take(&mut self.tabs.parked).into_iter().map(Some).collect();
        order.insert(at, None);
        if from < order.len() {
            let moved = order.remove(from);
            order.insert(to.min(order.len()), moved);
        }
        self.tabs.at = order.iter().position(Option::is_none).unwrap_or(0);
        self.tabs.parked = order.into_iter().flatten().collect();
    }

    /// `ui.tab`: open, show or close a tab, and say which are open. It asks nothing: closing unsaved changes needs
    /// `discard`.
    pub(crate) fn tab_action(&mut self, p: &Value) -> Result<Value, String> {
        let place = |key: &str| match p.get(key) {
            None | Some(Value::Null) => Ok(None),
            Some(v) => v.as_u64().and_then(|i| usize::try_from(i).ok()).map(Some).ok_or_else(|| format!("`{key}` must be a tab's place, from 0")),
        };
        let flag = |key: &str| match p.get(key) {
            None | Some(Value::Null) => Ok(false),
            Some(v) => v.as_bool().ok_or_else(|| format!("`{key}` must be true or false")),
        };
        let (new, show, close, discard) = (flag("new")?, place("show")?, place("close")?, flag("discard")?);
        if usize::from(new) + usize::from(show.is_some()) + usize::from(close.is_some()) > 1 {
            return Err("give one of `new`, `show` and `close`".into());
        }
        if new {
            self.new_tab()?;
        } else if let Some(i) = show {
            self.show_tab(i)?;
        } else if let Some(i) = close {
            self.ready_to_switch()?;
            let shown = self.tabs.at;
            // As the reply says it, a body hidden or a camera saved included.
            let unsaved = self.tab_rows().0.get(i).ok_or_else(|| format!("there is no tab {i}"))?.unsaved;
            if unsaved && !discard {
                return Err(format!("tab {i} has unsaved changes: save them, or close it with `discard`"));
            }
            self.show_tab(i)?;
            self.close_shown();
            // Back to the tab that was shown, one place to the left of a closed one.
            if i != shown {
                self.show_tab(if i < shown { shown - 1 } else { shown })?;
            }
        }
        Ok(self.tabs_json())
    }

    /// The tabs for the control channel.
    pub(crate) fn tabs_json(&self) -> Value {
        let (rows, shown) = self.tab_rows();
        let tabs: Vec<Value> = rows.iter().map(|r| json!({"name": r.name, "path": r.path, "unsaved": r.unsaved})).collect();
        json!({"tabs": tabs, "shown": shown})
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::files::Answer;

    fn named(app: &mut ModelApp, name: &str) {
        app.run("model.material.create", json!({"name": name, "elastic": {"type": "isotropic", "young": 210_000, "poisson": 0.3}})).unwrap();
    }

    /// The materials of the model shown.
    fn shown(app: &ModelApp) -> Vec<String> {
        app.session.model.materials().keys().cloned().collect()
    }

    fn names(app: &ModelApp) -> usize {
        app.tab_rows().0.len()
    }

    /// Three models in one window: each keeps its definitions, its undo history and its camera.
    #[test]
    fn each_tab_keeps_its_model_its_history_and_its_view() {
        let mut app = ModelApp::new(Session::default());
        named(&mut app, "A");
        app.cam.yaw = 11.0;
        app.new_tab().unwrap();
        assert!(shown(&app).is_empty() && app.session.journal.is_empty(), "a new tab is an empty model");
        named(&mut app, "B");
        app.cam.yaw = 22.0;
        app.ui.select_tab(Tab::View);
        app.new_tab().unwrap();
        named(&mut app, "C");
        for (i, name, yaw) in [(0, "A", Some(11.0)), (1, "B", Some(22.0)), (2, "C", None), (1, "B", Some(22.0)), (0, "A", Some(11.0))] {
            app.show_tab(i).unwrap();
            assert_eq!((app.tab_rows().1, shown(&app)), (i, vec![name.to_string()]));
            if let Some(yaw) = yaw {
                assert_eq!((app.cam.yaw, app.reframe.is_none()), (yaw, true), "{name}'s view is as it was left");
            }
            app.run("edit.undo", json!({})).unwrap();
            assert!(shown(&app).is_empty(), "undo is {name}'s own");
            app.run("edit.redo", json!({})).unwrap();
        }
        app.show_tab(1).unwrap();
        assert_eq!(app.ui.tab, Tab::View, "the ribbon is as it was left");
        assert!(app.show_tab(3).is_err() && app.tab_rows().1 == 1);
    }

    /// A tab keeps its number wherever it stands, and the host is given every model.
    #[test]
    fn documents_keep_their_numbers() {
        let mut app = ModelApp::new(Session::default());
        named(&mut app, "A");
        app.new_tab().unwrap();
        named(&mut app, "B");
        app.new_tab().unwrap();
        named(&mut app, "C");
        let list = |app: &ModelApp| {
            let mut v: Vec<(u64, String)> = app.documents().map(|(id, s)| (id, s.model.materials().keys().next().unwrap().clone())).collect();
            v.sort();
            v
        };
        let before = list(&app);
        assert_eq!(before.len(), 3);
        app.show_tab(0).unwrap();
        app.move_tab(0, 2);
        assert_eq!((app.tab_rows().1, shown(&app)), (2, vec!["A".to_string()]), "a moved tab stays the one shown");
        assert_eq!(list(&app), before);
        app.move_tab(1, 0);
        app.show_tab(0).unwrap();
        assert_eq!(shown(&app), ["C"]);
        app.move_tab(9, 0);
        assert_eq!(list(&app), before, "no such tab: nothing moves");
    }

    /// Closing a tab asks about unsaved changes, shows the model they are of, and leaves the others open.
    #[test]
    fn closing_a_tab_asks_about_its_own_unsaved_changes() {
        let mut app = ModelApp::new(Session::default());
        named(&mut app, "A");
        app.new_tab().unwrap();
        app.close_tab(1).unwrap();
        assert_eq!((names(&app), shown(&app), app.prompt.clone()), (1, vec!["A".to_string()], None), "an untouched one just closes");
        app.new_tab().unwrap();
        named(&mut app, "B");
        app.close_tab(0).unwrap();
        assert_eq!((app.prompt.clone(), shown(&app)), (Some(Prompt::Unsaved(Replace::CloseTab)), vec!["A".to_string()]));
        app.answer_unsaved(Answer::Cancel);
        assert_eq!(names(&app), 2);
        app.close_tab(0).unwrap();
        app.answer_unsaved(Answer::Discard);
        assert_eq!((names(&app), shown(&app), app.tab_rows().1), (1, vec!["B".to_string()], 0));
        // The last tab: an empty model takes its place, as File › New.
        app.close_tab(0).unwrap();
        assert_eq!(app.prompt, Some(Prompt::Unsaved(Replace::New)));
        app.answer_unsaved(Answer::Discard);
        assert_eq!((names(&app), shown(&app).len()), (1, 0));
    }

    /// Restarting to update asks about every open model with unsaved work, not only the one shown.
    #[test]
    fn a_restart_asks_about_every_tab() {
        let mut app = ModelApp::new(Session::default());
        named(&mut app, "A");
        app.new_tab().unwrap();
        assert!(!app.has_unsaved_work() && app.any_unsaved_work());
        assert!(app.ask_before_update());
        assert_eq!((app.prompt.clone(), shown(&app)), (Some(Prompt::Unsaved(Replace::Update)), vec!["A".to_string()]));
        app.prompt = None;
        assert!(!app.next_before_update(), "no other model is left to ask about");
    }

    /// Giving up one model's changes and then calling the restart off loses nothing; asked again, all are asked about.
    #[test]
    fn a_restart_called_off_loses_nothing() {
        let mut app = ModelApp::new(Session::default());
        for name in ["A", "B", "C"] {
            if name != "A" {
                app.new_tab().unwrap();
            }
            named(&mut app, name);
        }
        for last in [Answer::Cancel, Answer::Discard] {
            app.show_tab(0).unwrap();
            assert!(app.ask_before_update());
            for name in ["A", "B", "C"] {
                assert_eq!((app.prompt.clone(), shown(&app)), (Some(Prompt::Unsaved(Replace::Update)), vec![name.to_string()]));
                app.answer_unsaved(if name == "C" { last } else { Answer::Discard });
            }
            assert_eq!((names(&app), app.prompt.clone()), (3, None));
            assert!(app.tab_rows().0.iter().all(|r| r.unsaved), "each keeps its changes");
        }
        for (i, name) in ["A", "B", "C"].into_iter().enumerate() {
            app.show_tab(i).unwrap();
            assert_eq!(shown(&app), [name]);
        }
    }

    /// Imported results are no news when their tab comes back: it keeps its ribbon tab.
    #[test]
    fn imported_results_keep_the_ribbon_tab() {
        let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/recipes/vtu-bending-strip/bending.pvd");
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        app.run("results.import.vtu", json!({"path": source})).unwrap();
        app.logic(&ctx);
        app.ui.select_tab(Tab::Export);
        app.new_tab().unwrap();
        app.logic(&ctx);
        app.show_tab(0).unwrap();
        app.logic(&ctx);
        assert_eq!(app.ui.tab, Tab::Export);
    }

    /// The control channel closes no tab it calls unsaved, a hidden body's included, without `discard`.
    #[test]
    fn a_tab_called_unsaved_needs_discard() {
        let mut app = ModelApp::new(Session::default());
        app.run("mesh.node.add", json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        let dir = std::env::temp_dir().join(format!("fieldcraft-tab-view-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("m.fieldcraft").to_string_lossy().to_string();
        // As an imported deck's: nothing in its history.
        app.session.journal.clear();
        app.run("file.save_as", json!({"path": path})).unwrap();
        app.run("file.open", json!({"path": path})).unwrap();
        let unsaved = |app: &ModelApp| app.tab_rows().0[0].unsaved;
        assert!(!unsaved(&app) && app.session.journal.is_empty());
        app.run("view.save", json!({"name": "V", "camera": {"yaw": -70, "pitch": 18, "distance": 300}})).unwrap();
        assert!(unsaved(&app));
        assert!(app.tab_action(&json!({"close": 0})).unwrap_err().contains("unsaved changes"));
        app.tab_action(&json!({"close": 0, "discard": true})).unwrap();
        assert!(!unsaved(&app) && app.session.path.is_none());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A model that comes back is drawn as it was left, not fitted as one that was empty.
    #[test]
    fn a_tab_drawn_again_keeps_its_view() {
        let mut app = ModelApp::new(Session::default());
        for (label, x) in [(1, 0), (2, 1000)] {
            app.run("mesh.node.add", json!({"label": label, "xyz": [x, 0, 0]})).unwrap();
        }
        app.run("mesh.element.add", json!({"label": 1, "kind": "rod2", "nodes": [1, 2]})).unwrap();
        app.display();
        assert!(app.reframe.is_some(), "a model's first picture is fitted");
        app.reframe = None;
        app.new_tab().unwrap();
        app.display();
        app.show_tab(0).unwrap();
        app.display();
        assert!(!app.display().bounds.is_empty() && app.reframe.is_none());
        // Emptied and filled again, it is fitted as ever.
        for command in ["edit.undo", "edit.redo"] {
            for _ in 0..3 {
                app.run(command, json!({})).unwrap();
            }
            app.display();
        }
        assert!(app.reframe.is_some());
    }

    /// The picks a form holds come back with it: the frame after does not take them for a change.
    #[test]
    fn a_form_keeps_its_picks_in_its_tab() {
        let mut app = ModelApp::new(Session::default());
        let ctx = egui::Context::default();
        let dir = std::env::temp_dir().join(format!("fieldcraft-tab-picks-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].clone();
        let face = fieldcraft_model::geometry::GeometryRef::face(body.name.clone(), body.faces()[0].name.clone()).unwrap();
        app.start("mesh.seed.face").unwrap();
        app.logic(&ctx);
        app.select([crate::selection::Item::Geometry(face)], crate::selection::Mode::Replace);
        app.logic(&ctx);
        let text = |app: &ModelApp| serde_json::from_str::<Value>(&app.dialog.as_ref().unwrap().text).unwrap();
        let (held, picked) = (text(&app), app.pick.selection.clone());
        assert_eq!(held["faces"].as_array().map(Vec::len), Some(1), "{held}");
        app.new_tab().unwrap();
        app.logic(&ctx);
        assert!(app.pick.selection.is_empty(), "the other model has its own");
        app.show_tab(0).unwrap();
        app.logic(&ctx);
        assert_eq!((text(&app), &app.pick.selection), (held, &picked));
        // Clearing them still takes them out.
        app.clear_selection();
        app.logic(&ctx);
        assert!(text(&app).get("faces").is_none());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A model a job works on stays shown, also when the job started while its question was open: the result is its own.
    #[test]
    fn a_running_job_keeps_its_tab() {
        let mut app = ModelApp::new(Session::default());
        named(&mut app, "A");
        app.new_tab().unwrap();
        named(&mut app, "B");
        for (next, ask) in [(Replace::CloseTab, false), (Replace::Update, true)] {
            if ask {
                assert!(app.ask_before_update());
            } else {
                app.close_tab(1).unwrap();
            }
            assert_eq!(app.prompt, Some(Prompt::Unsaved(next.clone())));
            app.start_job("model.info", json!({})).unwrap();
            app.answer_unsaved(Answer::Discard);
            assert_eq!((names(&app), shown(&app), app.prompt.clone()), (2, vec!["B".to_string()], Some(Prompt::Unsaved(next))));
            app.prompt = None;
            assert!(app.ask_before_update() && app.prompt.is_none(), "nothing is asked while it runs");
            app.wait_loaded();
            assert_eq!(shown(&app), ["B"]);
        }
        app.show_tab(0).unwrap();
        assert_eq!(shown(&app), ["A"]);
    }

    /// A form left open stays where it is.
    #[test]
    fn a_form_waits_in_its_tab() {
        let mut app = ModelApp::new(Session::default());
        app.open_form("model.material.create", json!({}));
        app.dialog.as_mut().unwrap().text = r#"{"name": "half typed"}"#.into();
        app.new_tab().unwrap();
        assert!(app.dialog.is_none());
        app.show_tab(0).unwrap();
        assert!(app.dialog.as_ref().is_some_and(|d| d.text.contains("half typed")));
    }

    /// Draw a frame of the window with these events.
    fn draw(app: &mut ModelApp, ctx: &egui::Context, events: Vec<egui::Event>) {
        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))),
            events,
            ..Default::default()
        };
        let mut out = ctx.run_ui(raw, |ui| {
            app.logic(&ui.ctx().clone());
            app.ui(ui);
        });
        out.textures_delta.clear();
    }

    /// Press a key in the window, and draw the frame after.
    fn press_key(app: &mut ModelApp, ctx: &egui::Context, key: egui::Key, modifiers: egui::Modifiers) {
        let event = |pressed| egui::Event::Key { key, physical_key: None, pressed, repeat: false, modifiers };
        draw(app, ctx, vec![event(true), event(false)]);
        draw(app, ctx, vec![]);
    }

    /// Ctrl+Tab and Ctrl+Shift+Tab go round the tabs, also from a text field, which gives up the keyboard first; not
    /// behind a question.
    #[test]
    fn ctrl_tab_goes_round_the_tabs() {
        let mut app = ModelApp::new(Session::default());
        named(&mut app, "A");
        for name in ["B", "C"] {
            app.new_tab().unwrap();
            named(&mut app, name);
        }
        let ctx = egui::Context::default();
        let (ctrl, shift) = (egui::Modifiers::CTRL, egui::Modifiers::SHIFT);
        let press = |app: &mut ModelApp, modifiers| {
            press_key(app, &ctx, egui::Key::Tab, modifiers);
            (app.tab_rows().1, shown(app).concat())
        };
        draw(&mut app, &ctx, vec![]);
        assert_eq!(press(&mut app, ctrl), (0, "A".into()), "after the last tab, the first");
        assert_eq!(press(&mut app, ctrl), (1, "B".into()));
        assert_eq!(press(&mut app, ctrl | shift), (0, "A".into()));
        assert_eq!(press(&mut app, ctrl | shift), (2, "C".into()), "before the first tab, the last");
        for other in [egui::Modifiers::NONE, shift] {
            assert_eq!(press(&mut app, other).0, 2, "Tab alone moves between fields");
        }
        let field = egui::Id::unique("a text field");
        ctx.memory_mut(|m| m.request_focus(field));
        assert_eq!(press(&mut app, ctrl), (0, "A".into()));
        assert!(!ctx.memory(|m| m.has_focus(field)));
        app.prompt = Some(Prompt::Unsaved(Replace::CloseTab));
        assert_eq!(press(&mut app, ctrl).0, 0, "the model asked about stays shown");
        app.prompt = None;
        assert_eq!(press(&mut app, ctrl).0, 1, "the key behind the question is not kept");
    }

    /// Ctrl+W closes the shown tab: at once when nothing is unsaved, else after asking. A text field keeps the key.
    #[test]
    fn ctrl_w_closes_the_tab_and_asks_about_unsaved_work() {
        let mut app = ModelApp::new(Session::default());
        named(&mut app, "A");
        app.new_tab().unwrap();
        named(&mut app, "B");
        app.new_tab().unwrap();
        let ctx = egui::Context::default();
        let press = |app: &mut ModelApp| press_key(app, &ctx, egui::Key::W, egui::Modifiers::COMMAND);
        draw(&mut app, &ctx, vec![]);
        ctx.memory_mut(|m| m.request_focus(egui::Id::unique("a text field")));
        press(&mut app);
        assert_eq!(names(&app), 3, "a text field deletes a word with it");
        ctx.memory_mut(|m| m.surrender_focus(egui::Id::unique("a text field")));
        press(&mut app);
        assert_eq!((names(&app), shown(&app), app.prompt.clone()), (2, vec!["B".to_string()], None), "an empty model goes at once");
        let asks = Some(Prompt::Unsaved(Replace::CloseTab));
        for answer in [Answer::Cancel, Answer::Discard] {
            press(&mut app);
            assert_eq!((names(&app), shown(&app), app.prompt.clone()), (2, vec!["B".to_string()], asks.clone()));
            press(&mut app);
            assert_eq!((names(&app), app.prompt.clone()), (2, asks.clone()), "the question waits for its answer");
            app.answer_unsaved(answer);
            // The question's buttons give the keyboard up.
            for _ in 0..2 {
                draw(&mut app, &ctx, vec![]);
            }
        }
        assert_eq!((names(&app), shown(&app), app.prompt.clone()), (1, vec!["A".to_string()], None));
        // The last tab: asked about too, then an empty model takes its place.
        press(&mut app);
        assert_eq!((shown(&app), app.prompt.clone()), (vec!["A".to_string()], Some(Prompt::Unsaved(Replace::New))));
        app.answer_unsaved(Answer::Discard);
        assert_eq!((names(&app), shown(&app).len(), app.prompt.clone()), (1, 0, None));
    }

    /// The control channel opens, shows and closes tabs without a question; wrong parameters change nothing.
    #[test]
    fn the_control_channel_works_the_tabs() {
        let mut app = ModelApp::new(Session::default());
        named(&mut app, "A");
        let r = app.tab_action(&json!({"new": true})).unwrap();
        assert_eq!((r["tabs"].as_array().unwrap().len(), r["shown"].as_u64()), (2, Some(1)));
        for p in [
            json!({"show": 2}),
            json!({"show": -1}),
            json!({"show": "0"}),
            json!({"show": u64::MAX}),
            json!({"close": 7}),
            json!({"new": 1}),
            json!({"new": true, "show": 0}),
            json!({"close": 0}),
        ] {
            assert!(app.tab_action(&p).is_err(), "{p}");
            assert_eq!((names(&app), app.tab_rows().1, app.prompt.clone()), (2, 1, None), "{p}");
        }
        let r = app.tab_action(&json!({"close": 0, "discard": true})).unwrap();
        assert_eq!((r["tabs"].as_array().unwrap().len(), r["shown"].as_u64()), (1, Some(0)));
        assert!(shown(&app).is_empty(), "the tab that was shown still is");
        for _ in 1..MOST {
            app.tab_action(&json!({"new": true})).unwrap();
        }
        assert!(app.tab_action(&json!({"new": true})).unwrap_err().contains("close one"));
        assert_eq!(names(&app), MOST);
    }
}
