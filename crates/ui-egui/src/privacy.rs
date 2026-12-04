//! Anonymous usage sharing (docs/privacy.md): the question the first run asks once; Settings ›
//! Privacy ([`crate::settings`]) changes it. The choice is kept in the preferences
//! ([`crate::files::Prefs`]); the events are [`fieldcraft_engine::usage`]'s, and the host sends them.
//!
//! The window records only when the host says this run may ([`ModelApp::with_usage`]: the build
//! has an analytics key, and neither `FIELDCRAFT_TELEMETRY=0`, CI nor automation turned it off)
//! and the user said yes.

use std::sync::Arc;

use fieldcraft_engine::usage::{self, Event, Identity, Origin};

use crate::ModelApp;
use crate::files::{Prompt, dismissed, message, note};
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

/// What is sent, event by event.
pub const PRIVACY_URL: &str = "https://github.com/tangency-labs/fieldcraft/blob/main/docs/privacy.md";
/// The question, as the first run asks it.
pub const QUESTION: &str = "Help improve FieldCraft by sharing anonymous usage: which tools you use, nothing from your models.";
const DETAIL: &str = "Counted: the commands you run (their names, how long they took, whether they failed), the steps from a design to results, \
                      the samples you open, and the version, OS and a random id for this install. Never sent: file names or paths, geometry, model \
                      contents, parameter values or messages.";

/// What the host provides when this run may share usage.
pub struct UsageHost {
    /// `desktop` or `web`.
    pub platform: &'static str,
    pub os: &'static str,
    pub arch: &'static str,
    /// A new random install id; `None` when there is no randomness to make one.
    pub new_id: Box<dyn Fn() -> Option<String>>,
    /// Where this window records events (`None` keeps an isolated per-app recorder; desktop and
    /// web pass their own `Arc<Recorder>` so their senders read from it).
    pub recorder: Option<Arc<usage::Recorder>>,
}

impl ModelApp {
    /// This run may share usage (the host checked the build's key and the environment): ask the
    /// user once, or record if they already agreed.
    pub fn with_usage(mut self, host: UsageHost) -> Self {
        if let Some(recorder) = &host.recorder {
            self.session.usage = Some(Arc::clone(recorder));
        }
        self.usage = Some(host);
        self.apply_usage();
        self
    }

    /// The user's preferences as last saved.
    pub fn prefs(&self) -> &crate::files::Prefs {
        &self.prefs
    }

    /// Whether this run can share usage at all.
    pub fn usage_available(&self) -> bool {
        self.usage.is_some()
    }

    /// Whether this window is currently recording usage events.
    pub fn usage_enabled(&self) -> bool {
        self.session.usage.as_deref().is_some_and(usage::Recorder::enabled)
    }

    /// Usage events waiting to be sent from this window's recorder.
    pub fn usage_queued(&self) -> usize {
        self.session.usage.as_deref().map_or(0, usage::Recorder::queued)
    }

    /// This window's usage recorder.
    pub fn usage_recorder(&self) -> Option<&usage::Recorder> {
        self.session.usage.as_deref()
    }

    /// Start or stop recording as the preferences say.
    fn apply_usage(&mut self) {
        let (Some(host), Some(recorder)) = (&self.usage, self.session.usage.as_deref()) else { return };
        if self.prefs.usage_sharing != Some(true) {
            recorder.disable();
            return;
        }
        if self.prefs.install_id.is_empty() {
            let Some(id) = (host.new_id)() else {
                log::warn!("usage sharing: no random install id could be made");
                return;
            };
            self.prefs.install_id = id;
        }
        let identity = Identity {
            install_id: self.prefs.install_id.clone(),
            platform: host.platform,
            os: host.os,
            arch: host.arch,
            app_version: crate::VERSION,
        };
        recorder.enable(identity, self.prefs.usage_automation);
    }

    /// Change the choices (the consent question, Settings › Privacy, `ui.settings`) and keep them.
    pub fn set_usage(&mut self, sharing: bool, automation: bool) {
        self.put_usage(Some(sharing), automation);
    }

    /// Put the choices as they were, unanswered included (Settings' Cancel), and keep them.
    pub(crate) fn put_usage(&mut self, sharing: Option<bool>, automation: bool) {
        self.prefs.usage_sharing = sharing;
        self.prefs.usage_automation = automation;
        // Agreeing makes the install id, which is kept with the choice.
        self.apply_usage();
        self.prefs.save(self.services.prefs.as_ref());
    }

    /// Answer the first run's question.
    pub fn answer_consent(&mut self, share: bool) {
        if self.prompt == Some(Prompt::Consent) {
            self.prompt = None;
        }
        self.set_usage(share, self.prefs.usage_automation);
    }

    /// The window is closing: the session's length.
    pub fn usage_closing(&self) {
        if self.usage.is_some()
            && let Some(recorder) = &self.session.usage
        {
            recorder.closing();
        }
    }

    /// Ask the question once, when nothing else is being asked.
    pub(crate) fn ask_consent(&mut self) {
        if self.usage.is_some() && self.prefs.usage_sharing.is_none() && self.prompt.is_none() && !self.settings.open && !self.consent_asked {
            self.consent_asked = true;
            self.prompt = Some(Prompt::Consent);
        }
    }

    /// Record something the user did in the window (not a script or an agent driving it).
    pub(crate) fn record_ui(&self, event: Event) {
        if !self.session.origin.is_some_and(Origin::automated)
            && let Some(recorder) = &self.session.usage
        {
            recorder.record(event);
        }
    }

    /// Run `f` with the session's commands counted as coming from `origin`.
    pub fn with_origin<R>(&mut self, origin: Origin, f: impl FnOnce(&mut Self) -> R) -> R {
        let before = self.session.origin.replace(origin);
        let r = f(self);
        self.session.origin = before;
        r
    }

    /// Open `url` in the browser through the host's opener. A click the control channel sent, or
    /// a script or agent's request, opens nothing: the status names the link instead.
    pub(crate) fn open_link(&mut self, ctx: &egui::Context, url: &str) {
        if self.driven || self.session.origin.is_some_and(Origin::automated) {
            self.set_status(format!("{url} opens in the browser only from a click in the window"), false);
            return;
        }
        match &self.services.open_url {
            Some(open) => {
                if let Err(e) = open(url) {
                    self.set_status(format!("Could not open the browser: {e}"), true);
                }
            }
            None => ctx.open_url(egui::OpenUrl::new_tab(url)),
        }
    }
}

/// The consent question, when open.
pub fn show(app: &mut ModelApp, ctx: &egui::Context) {
    if app.prompt != Some(Prompt::Consent) {
        return;
    }
    let (mut link, mut updates) = (false, None);
    let (closed, action) = crate::frame::window(egui::Id::unique("fc_consent"), "ui.help", "Help Improve FieldCraft", crate::frame::Width::Normal)
        .actions("Share Anonymous Usage", "Don't Share", None)
        .show(ctx, true, |ui| {
            message(ui, QUESTION);
            note(ui, DETAIL);
            note(ui, "You can change this any time in Settings › Privacy.");
            link = ui.link("What is sent (docs/privacy.md)").backing_on_hover_text(PRIVACY_URL).clicked();
            if app.updates_available() {
                updates = update_check(ui, app.prefs.update_check);
            }
        });
    if link {
        app.open_link(ctx, PRIVACY_URL);
    }
    if let Some(on) = updates {
        app.set_update_prefs(on, None);
    }
    if action == kit::Action::Ok {
        app.answer_consent(true);
    } else if dismissed(closed, action) {
        app.answer_consent(false);
    }
}

/// The automatic update check's checkbox; the new value when it was clicked.
fn update_check(ui: &mut egui::Ui, on: bool) -> Option<bool> {
    let mut checked = on;
    let changed = kit::checkbox(ui, "Check for updates automatically", &mut checked)
        .backing_on_hover_text(
            "At start-up, at most once a day, FieldCraft asks GitHub Releases for the latest version. Nothing installs until you choose Install.",
        )
        .changed();
    note(ui, "The check sends only the request (your IP address and the FieldCraft version reach GitHub); off means no check.");
    changed.then_some(checked)
}

#[cfg(test)]
mod tests {
    use fieldcraft_engine::Session;
    use serde_json::json;

    use super::*;
    use crate::files::{PrefsStore, Services};

    struct TempPrefs(std::path::PathBuf);

    impl TempPrefs {
        fn new(name: &str) -> TempPrefs {
            let dir = std::env::temp_dir().join(format!("fieldcraft-privacy-{}-{name}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            TempPrefs(dir.join("prefs.json"))
        }
    }

    impl Drop for TempPrefs {
        fn drop(&mut self) {
            if let Some(dir) = self.0.parent() {
                let _ = std::fs::remove_dir_all(dir);
            }
        }
    }

    fn host() -> UsageHost {
        UsageHost {
            platform: "desktop",
            os: "test",
            arch: "test",
            new_id: Box::new(|| Some("11111111-2222-4333-8444-555555555555".into())),
            recorder: None,
        }
    }

    fn app(file: &std::path::Path) -> ModelApp {
        ModelApp::new(Session::default()).with_services(Services { prefs: Some(PrefsStore::file(file.to_path_buf())), ..Default::default() })
    }

    /// The first run asks once; nothing is recorded before the answer or after a no, and the
    /// answer is kept: the next run neither asks again nor forgets it.
    #[test]
    fn consent_is_asked_once_and_kept() {
        let prefs = TempPrefs::new("consent");
        // Without the host's go-ahead (no key, automation, FIELDCRAFT_TELEMETRY=0) nothing asks.
        let mut a = app(&prefs.0);
        a.ask_consent();
        assert_eq!(a.prompt, None);

        let mut a = app(&prefs.0).with_usage(host());
        a.ask_consent();
        assert_eq!(a.prompt, Some(Prompt::Consent));
        let _ = a.run("model.info", json!({}));
        assert_eq!(a.usage_queued(), 0, "nothing before the answer");
        a.answer_consent(false);
        assert_eq!(a.prompt, None);
        let _ = a.run("model.info", json!({}));
        assert!(!a.usage_enabled() && a.usage_queued() == 0);
        a.ask_consent();
        assert_eq!(a.prompt, None, "asked once");

        let mut again = app(&prefs.0).with_usage(host());
        again.ask_consent();
        assert_eq!((again.prompt.clone(), again.prefs.usage_sharing), (None, Some(false)));

        // Settings › Privacy turns it on: the install id is made and kept, and commands count.
        again.set_usage(true, true);
        assert!(again.usage_enabled());
        let _ = again.run("model.info", json!({}));
        let events: Vec<Event> = std::iter::from_fn(|| again.usage_recorder().and_then(|r| r.take_batch())).flat_map(|b| b.events).collect();
        assert!(events.contains(&Event::AppStarted), "{events:?}");
        assert!(events.iter().any(|e| matches!(e, Event::CommandRun { command: "model.info", from: Origin::Ui, .. })), "{events:?}");
        let kept = crate::files::Prefs::load(Some(&PrefsStore::file(prefs.0.clone())));
        assert_eq!((kept.usage_sharing, kept.install_id.as_str()), (Some(true), "11111111-2222-4333-8444-555555555555"));
    }

    /// A cancelled form and a command clicked before the model is ready are counted, by command
    /// id and the requirements' names; the control channel's are not the user's.
    #[test]
    fn cancelled_forms_and_unavailable_clicks_are_counted() {
        let prefs = TempPrefs::new("events");
        let mut a = app(&prefs.0).with_usage(host());
        a.set_usage(true, true);
        let _ = std::iter::from_fn(|| a.usage_recorder().and_then(|r| r.take_batch())).count();
        let _ = a.start("solve.run");
        a.start("model.material.create").unwrap();
        a.close_dialog();
        a.with_origin(Origin::Script, |a| {
            let _ = a.start("solve.run");
        });
        let events: Vec<Event> = std::iter::from_fn(|| a.usage_recorder().and_then(|r| r.take_batch())).flat_map(|b| b.events).collect();
        let unavailable: Vec<_> = events.iter().filter(|e| matches!(e, Event::UnavailableClicked { command: "solve.run", .. })).collect();
        assert_eq!(unavailable.len(), 1, "{events:?}");
        assert!(events.contains(&Event::FormCancelled { command: "model.material.create" }), "{events:?}");
        assert_eq!(a.session.origin, Some(Origin::Ui));
    }

    /// When a host passes a dedicated `Arc<Recorder>`, the window and its session drive that
    /// recorder as desktop and web do, leaving any other recorder untouched.
    #[test]
    fn with_usage_host_recorder_wires_host_and_session() {
        let prefs = TempPrefs::new("host");
        let shared = Arc::new(usage::Recorder::new());
        let other = Arc::new(usage::Recorder::new());
        let mut custom_host = host();
        custom_host.recorder = Some(Arc::clone(&shared));
        let mut a = app(&prefs.0).with_usage(custom_host);
        assert!(!shared.enabled());
        a.set_usage(true, true);
        assert!(shared.enabled());
        assert!(!other.enabled());
        let _ = a.run("model.info", json!({}));
        a.usage_closing();
        let events: Vec<Event> = std::iter::from_fn(|| shared.take_batch()).flat_map(|b| b.events).collect();
        assert!(events.contains(&Event::AppStarted), "{events:?}");
        assert!(events.iter().any(|e| matches!(e, Event::CommandRun { command: "model.info", .. })), "{events:?}");
        assert!(events.iter().any(|e| matches!(e, Event::AppClosed { .. })), "{events:?}");
        assert_eq!(other.queued(), 0);
        a.set_usage(false, false);
        assert!(!shared.enabled());
    }
}
