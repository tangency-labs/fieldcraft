//! The workspace mode ([`WorkspaceMode`]): its setter, the first start's question (the design's
//! Workspace Mode card, three mode options over the viewport) and the pictures on its options.
//! Settings › General keeps the same choice as a row of segments ([`crate::settings`]).

use egui::{Color32, Painter, Rect, pos2};

use crate::ModelApp;
use crate::components;
use crate::shell::WorkspaceMode;
use crate::theme::Tokens;

/// The first start's mode option width (the design's Mode Option).
const OPTION_WIDTH: f32 = 220.0;

impl ModelApp {
    /// Use `mode` and keep it as the user's choice: the preferences save it (and keep trying
    /// while a save fails). Agentic hides the browser (it opens again from View or `ui.set`); the
    /// other modes show it.
    pub fn set_workspace_mode(&mut self, mode: WorkspaceMode) {
        if self.ui.workspace_mode != mode {
            self.ui.show_tree = mode != WorkspaceMode::Agentic;
        }
        self.ui.workspace_mode = mode;
        self.workspace_mode_chosen = true;
        self.save_prefs();
    }

    /// Whether the first start's question is up: the host asked for it and no mode is chosen yet.
    pub fn asks_workspace_mode(&self) -> bool {
        self.ask_workspace_mode && !self.workspace_mode_chosen
    }
}

/// The first start's question: the kit's window with an option per mode; a click on an option
/// picks that mode, "Use Mixed" (or closing the window) the default.
pub fn first_start(app: &mut ModelApp, ctx: &egui::Context) {
    if !app.asks_workspace_mode() {
        return;
    }
    let t = Tokens::get(app.ui.dark);
    let k = solidcraft_theme::Tokens::get();
    let mut picked = None;
    let (closed, action) =
        crate::frame::window(egui::Id::unique("fc_workspace_mode"), "ui.views", "How do you want to work?", crate::frame::Width::Wide)
            .actions("", "Use Mixed", None)
            .show(ctx, true, |ui| {
                ui.label(
                    egui::RichText::new("Same model, same commands. Pick how much is icons and how much is the agent.")
                        .size(k.font_body)
                        .color(t.text_dim),
                );
                ui.add_space(k.space_12);
                ui.horizontal_top(|ui| {
                    ui.spacing_mut().item_spacing.x = k.space_12;
                    for mode in WorkspaceMode::ALL {
                        let r = components::mode_option(ui, OPTION_WIDTH, mode.label(), mode.about(), app.ui.workspace_mode == mode, |p, r| {
                            thumb(p, r, mode, &t)
                        });
                        if r.clicked() {
                            picked = Some(mode);
                        }
                    }
                });
                ui.add_space(k.space_8);
                ui.label(egui::RichText::new("Change it any time in Settings › General").size(k.font_small).color(t.text_dim));
            });
    if let Some(r) = crate::frame::drawn(ctx, egui::Id::unique("fc_workspace_mode")) {
        app.place("workspace_mode", r);
    }
    if picked.is_none() && (action == solidcraft_ui_kit::Action::Ok || crate::files::dismissed(closed, action)) {
        picked = Some(WorkspaceMode::Mixed);
    }
    if let Some(mode) = picked {
        app.set_workspace_mode(mode);
    }
}

/// A mode's picture: the window's cards in outline, the parts the mode shows filled.
pub fn thumb(p: &Painter, r: Rect, mode: WorkspaceMode, t: &Tokens) {
    let unit = r.width() / 20.0;
    let card = |x0: f32, y0: f32, x1: f32, y1: f32, fill: Color32| {
        let rect = Rect::from_min_max(pos2(r.left() + x0 * unit, r.top() + y0 * unit), pos2(r.left() + x1 * unit, r.top() + y1 * unit));
        p.rect_filled(rect, unit * 0.3, fill);
    };
    let (shown, faint) = (t.field, t.border);
    let ribbon_bottom = if mode.ribbon() { 3.5 } else { 0.6 };
    if mode.ribbon() {
        card(0.6, 0.6, 19.4, ribbon_bottom, shown);
    }
    if mode != WorkspaceMode::Agentic {
        card(0.6, ribbon_bottom + 0.5, 5.0, 11.2, shown);
    }
    let study_left = match mode {
        WorkspaceMode::Icons => 15.6,
        WorkspaceMode::Mixed => 14.0,
        WorkspaceMode::Agentic => 11.0,
    };
    card(study_left, ribbon_bottom + 0.5, 19.4, 11.2, if mode == WorkspaceMode::Icons { faint } else { t.accent_soft });
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_engine::Session;

    /// Picking a mode keeps it, Agentic hides the browser and Icons shows it again.
    #[test]
    fn a_mode_is_kept_and_agentic_hides_the_browser() {
        let mut app = ModelApp::new(Session::default());
        assert_eq!(app.ui.workspace_mode, WorkspaceMode::Mixed, "Mixed is the default");
        app.set_workspace_mode(WorkspaceMode::Agentic);
        assert_eq!((app.prefs.workspace_mode, app.ui.show_tree), (Some(WorkspaceMode::Agentic), false));
        app.set_workspace_mode(WorkspaceMode::Icons);
        assert_eq!((app.prefs.workspace_mode, app.ui.show_tree), (Some(WorkspaceMode::Icons), true));
    }

    /// Mixed chosen at the first start (the default already) is saved: the next run does not ask.
    #[test]
    fn the_default_mode_chosen_is_kept() {
        use std::{cell::RefCell, rc::Rc};
        type Kept = Rc<RefCell<Option<Vec<u8>>>>;
        let services = |kept: &Kept| {
            let (load, save) = (kept.clone(), kept.clone());
            let store = crate::files::PrefsStore {
                load: Box::new(move || load.borrow().clone()),
                save: Box::new(move |b| {
                    *save.borrow_mut() = Some(b.to_vec());
                    Ok(())
                }),
            };
            crate::files::Services { prefs: Some(store), ..Default::default() }
        };
        let kept = Kept::default();
        let mut app = ModelApp::new(Session::default()).with_services(services(&kept));
        app.ask_workspace_mode = true;
        assert!(app.asks_workspace_mode());
        app.set_workspace_mode(WorkspaceMode::Mixed);
        let mut next = ModelApp::new(Session::default()).with_services(services(&kept));
        next.ask_workspace_mode = true;
        assert!(!next.asks_workspace_mode(), "the choice was saved");
        assert_eq!(next.ui.workspace_mode, WorkspaceMode::Mixed);
    }

    /// Agentic hides the ribbon: `ui.toolbar` has none of its controls once it is gone.
    #[test]
    fn a_hidden_ribbon_leaves_no_controls() {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        let frame = |app: &mut ModelApp| {
            let raw = egui::RawInput { screen_rect: Some(Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1400.0, 900.0))), ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
            out.textures_delta.clear();
        };
        frame(&mut app);
        assert!(!app.toolbar_rects.is_empty() && !app.panel_rects.is_empty());
        app.set_workspace_mode(WorkspaceMode::Agentic);
        frame(&mut app);
        assert!(app.toolbar_rects.is_empty() && app.panel_rects.is_empty());
    }

    /// The first start asks only when the host asked for it and nothing is chosen yet.
    #[test]
    fn the_question_waits_for_the_host_and_goes_once_answered() {
        let mut app = ModelApp::new(Session::default());
        assert!(!app.asks_workspace_mode(), "tests and scripts are never asked");
        app.ask_workspace_mode = true;
        assert!(app.asks_workspace_mode());
        app.set_workspace_mode(WorkspaceMode::Mixed);
        assert!(!app.asks_workspace_mode());
    }
}
