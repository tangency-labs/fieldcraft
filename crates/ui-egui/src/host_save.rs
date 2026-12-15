//! The host's File › Save saves FieldCraft's model too (craft-dock feature `document`), docked in
//! its window on the desktop or framed in its page on the web: the model is saved to its file (on
//! the web, the browser storage its own Save writes to), or, when it has none yet, Save As chooses
//! one; the host hears how it went.

use craft_dock::document::{answer_save, take_save_request, write_failed};
use craft_dock::envelope::Failure;
use craft_dock::protocol::SaveOutcome;
use serde_json::json;

use crate::ModelApp;

/// The ribbon entries that save: the host's File › Save saves the model.
pub(crate) const SAVE: &[&str] = &["file.save", "file.save_as"];

impl ModelApp {
    /// Whether ribbon entry `id` is the host's to offer, not FieldCraft's: its menus, bar and keys
    /// leave it out. Docked, or in a window of its own beside the host
    /// ([`crate::docked::host_owns`]); or in a host's page that saves FieldCraft's work with its own
    /// (Save and Save As).
    pub(crate) fn host_owns(&self, id: &str) -> bool {
        #[cfg(not(target_arch = "wasm32"))]
        if self.docked {
            return crate::docked::host_owns(id, self.host_design.is_some());
        }
        self.host_saves && SAVE.contains(&id)
    }

    /// Take the host's save requests and answer each, and tell the host whether the model has
    /// unsaved changes (it counts them as its own). Called every pass while FieldCraft has a host.
    pub(crate) fn answer_host_saves(&mut self, ctx: &egui::Context) {
        // A Save As started for the host: its chooser has closed, saved or cancelled.
        if let Some(req) = self.host_save
            && self.picker.is_none()
        {
            self.host_save = None;
            answer_save(ctx, req, Ok(self.host_save_outcome()));
        }
        while let Some(request) = take_save_request(ctx) {
            if let Some(outcome) = self.save_for_host(request.req) {
                answer_save(ctx, request.req, outcome);
            }
        }
        // After this pass's saves: a save answered here goes out with the state it left.
        craft_dock::document::set_modified(ctx, self.session.is_dirty());
    }

    /// Save the model for the host's request `req`: its answer, or `None` while a Save As chooser
    /// that opened waits for the user.
    pub(crate) fn save_for_host(&mut self, req: u64) -> Option<Result<SaveOutcome, Failure>> {
        Some(if let Some(path) = self.session.path.clone() {
            match self.run("file.save", json!({})) {
                Ok(_) => {
                    self.recent.add(&path);
                    Ok(SaveOutcome::Saved { path })
                }
                Err(reason) => Err(write_failed(reason)),
            }
        } else if self.host_save.is_some() || self.picker.is_some() {
            Err(write_failed("a file chooser is already open in FieldCraft"))
        } else if self.has_save_picker() {
            // The model has no file yet: Save As chooses one. A chooser that answers at once (the
            // browser's) has saved; one that opens leaves the answer waiting for it.
            if self.save_as() {
                Ok(self.host_save_outcome())
            } else if self.picker.is_some() {
                self.host_save = Some(req);
                return None;
            } else {
                Err(write_failed("FieldCraft's Save As did not save"))
            }
        } else {
            Err(write_failed("the model has no file yet and no file chooser is available"))
        })
    }

    /// How a Save As done for the host ended: saved when the model now has a file holding all of
    /// it, else the user cancelled it.
    fn host_save_outcome(&self) -> SaveOutcome {
        match self.session.path.clone() {
            Some(path) if !self.session.is_dirty() => SaveOutcome::Saved { path },
            _ => SaveOutcome::Cancelled,
        }
    }
}

#[cfg(test)]
mod tests {
    use craft_dock::protocol::SaveOutcome;
    use fieldcraft_engine::Session;

    use crate::ModelApp;
    use crate::files::Filter;
    use crate::keys::Action;

    /// In a host's page that saves FieldCraft's work, Save and Save As are the host's: out of the
    /// ribbon, and their keys go to the host; Undo stays FieldCraft's. A page whose host does not
    /// save leaves them FieldCraft's.
    #[test]
    fn a_page_host_that_saves_owns_save() {
        let mut app = ModelApp::new(Session::default());
        app.host_commands = true;
        assert!(!app.host_owns("file.save") && app.listed("file.save"), "a host that does not save owns nothing");
        app.host_saves = true;
        assert!(app.host_owns("file.save") && app.host_owns("file.save_as") && !app.listed("file.save"));
        assert!(app.host_owns_action(Action::Save) && !app.host_owns_action(Action::Undo));
        assert!(!app.host_owns("file.open"), "the host gives no design on the web");
    }

    /// The host's save of a model with no file yet, where the chooser answers at once (the
    /// browser's), saves it and says where.
    #[test]
    fn a_host_save_of_an_untitled_model_with_a_chooser_that_answers_at_once_saves_it() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-host-save-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("a folder");
        let target = dir.join("study.fieldcraft").to_string_lossy().into_owned();
        let mut app = ModelApp::new(Session::default());
        let answer = target.clone();
        app.services.pick_save = Some(Box::new(move |_: &str, _: &[Filter]| Some(answer.clone())));
        app.run_script(&fieldcraft_engine::sample::script()).expect("a model");
        assert_eq!(app.save_for_host(1), Some(Ok(SaveOutcome::Saved { path: target })));
        assert!(app.host_save.is_none() && !app.session.is_dirty());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
