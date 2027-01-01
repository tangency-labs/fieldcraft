use fieldcraft_engine::Session;
use serde_json::json;
use solidcraft_ui_registry as registry;

use super::*;
use crate::files::{PrefsStore, Services};
use crate::privacy::UsageHost;

/// The window a test draws.
const SCREEN: egui::Vec2 = egui::vec2(1400.0, 1000.0);

/// A widget the frame drew: its accessible label, its hover text and its centre.
struct Drawn {
    label: String,
    hover: Option<String>,
    at: egui::Pos2,
}

/// A temporary preferences file, its folder removed when dropped.
struct Temp(std::path::PathBuf);

impl Temp {
    fn new(name: &str) -> Temp {
        let dir = std::env::temp_dir().join(format!("fieldcraft-settings-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Temp(dir.join("prefs.json"))
    }

    fn store(&self) -> PrefsStore {
        PrefsStore::file(self.0.clone())
    }

    fn saved(&self) -> Prefs {
        Prefs::load(Some(&self.store()))
    }
}

impl Drop for Temp {
    fn drop(&mut self) {
        if let Some(dir) = self.0.parent() {
            let _ = std::fs::remove_dir_all(dir);
        }
    }
}

/// An app whose preferences live in `prefs`, that may share usage and check for updates.
fn app(prefs: &Temp) -> ModelApp {
    let (_tx, events) = crate::inbox::channel();
    ModelApp::new(Session::default())
        .with_services(Services { prefs: Some(prefs.store()), ..Default::default() })
        .with_usage(UsageHost {
            platform: "desktop",
            os: "test",
            arch: "test",
            new_id: Box::new(|| Some("11111111-2222-4333-8444-555555555555".into())),
            recorder: None,
        })
        .with_updates(crate::updates::UpdateHost {
            unsupported: None,
            automatic: false,
            start: Box::new(|_| {}),
            events,
            now: Box::new(|| 0),
            open_file: Box::new(|_| Ok(())),
        })
}

/// One frame of the whole window with `events`; what it drew.
fn frame(app: &mut ModelApp, ctx: &egui::Context, events: Vec<egui::Event>) -> Vec<Drawn> {
    ctx.enable_accesskit();
    let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, SCREEN)), focused: true, events, ..Default::default() };
    let mut out = ctx.run_ui(raw, |ui| {
        app.logic(ui.ctx());
        app.ui(ui);
    });
    out.textures_delta.clear();
    let ppp = f64::from(ctx.pixels_per_point());
    out.platform_output
        .accesskit_update
        .iter()
        .flat_map(|u| u.nodes.iter().map(|(_, n)| n))
        .filter_map(|n| {
            let b = n.bounds()?;
            Some(Drawn {
                label: n.label().or(n.value()).unwrap_or_default().to_string(),
                hover: n.description().map(str::to_string),
                at: egui::pos2(((b.x0 + b.x1) / 2.0 / ppp) as f32, ((b.y0 + b.y1) / 2.0 / ppp) as f32),
            })
        })
        .collect()
}

fn frames(app: &mut ModelApp, ctx: &egui::Context, n: usize) -> Vec<Drawn> {
    (0..n).map(|_| frame(app, ctx, Vec::new())).last().unwrap_or_default()
}

/// A click at `at`, then frames for it to settle; what the last drew.
fn click_at(app: &mut ModelApp, ctx: &egui::Context, at: egui::Pos2) -> Vec<Drawn> {
    let press = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: egui::Modifiers::NONE };
    frame(app, ctx, vec![egui::Event::PointerMoved(at), press(true)]);
    frame(app, ctx, vec![press(false)]);
    frames(app, ctx, 2)
}

/// Click what the kit published under `name`.
fn click(app: &mut ModelApp, ctx: &egui::Context, name: &str) -> Vec<Drawn> {
    let at = registry::rect_of(name).map(|r| r.center()).or_else(|| registry::handle_at(name)).unwrap_or_else(|| panic!("{name} is published"));
    click_at(app, ctx, at)
}

/// Click the widget labelled `label` inside the window.
fn click_label(app: &mut ModelApp, ctx: &egui::Context, drawn: &[Drawn], label: &str) -> Vec<Drawn> {
    let window = app.layout.get("settings").copied().expect("Settings is drawn");
    let at =
        drawn.iter().find(|d| d.label == label && window.contains(d.at)).map(|d| d.at).unwrap_or_else(|| panic!("{label} is not drawn in Settings"));
    click_at(app, ctx, at)
}

fn type_text(app: &mut ModelApp, ctx: &egui::Context, text: &str) {
    frame(app, ctx, vec![egui::Event::Text(text.into())]);
    frames(app, ctx, 2);
}

fn key(app: &mut ModelApp, ctx: &egui::Context, key: egui::Key) {
    let event = |pressed| egui::Event::Key { key, physical_key: None, pressed, repeat: false, modifiers: egui::Modifiers::NONE };
    frame(app, ctx, vec![event(true), event(false)]);
    frames(app, ctx, 2);
}

/// Ctrl/Cmd+, opens Settings at the page it last showed, over the model and over the start page;
/// not over a prompt or the first start's question.
#[test]
fn the_comma_shortcut_opens_settings_at_its_last_page() {
    let prefs = Temp::new("shortcut");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    frames(&mut app, &ctx, 3);
    let press = |app: &mut ModelApp| {
        let modifiers =
            egui::Modifiers { command: true, ctrl: cfg!(not(target_os = "macos")), mac_cmd: cfg!(target_os = "macos"), ..Default::default() };
        let event = |pressed| egui::Event::Key { key: egui::Key::Comma, physical_key: None, pressed, repeat: false, modifiers };
        frame(app, &ctx, vec![event(true), event(false)]);
        frames(app, &ctx, 2);
    };

    assert_eq!(app.prompt, Some(crate::files::Prompt::Consent), "the first run asks its question");
    press(&mut app);
    assert!(!app.settings.open, "a prompt is answered first");
    app.prompt = None;

    app.ask_workspace_mode = true;
    frames(&mut app, &ctx, 2);
    press(&mut app);
    assert!(app.asks_workspace_mode(), "the first start's question stays up");
    assert!(!app.settings.open, "the first start's question is answered first");
    app.ask_workspace_mode = false;
    frames(&mut app, &ctx, 2);

    key(&mut app, &ctx, egui::Key::Comma);
    assert!(!app.settings.open, "a comma alone is no shortcut");

    app.settings.section = 2;
    press(&mut app);
    assert!(app.settings.open && registry::rect_of("prefs:window").is_some(), "it opens over the model");
    assert_eq!(app.settings.section, 2, "at the page it last showed");
    click(&mut app, &ctx, "prefs:cancel");
    assert!(!app.settings.open);

    app.open_start();
    frames(&mut app, &ctx, 2);
    press(&mut app);
    assert!(app.settings.open && app.start_shown(), "it opens over the start page");
}

/// The comma shortcut is exactly Ctrl/Cmd+,, and waits for a text field, an open menu and a Move
/// Nodes drag; from a detached panel's window it brings the main one, where Settings shows, forward.
#[test]
fn the_comma_shortcut_waits_its_turn() {
    use egui::{Modifiers, ViewportCommand, ViewportId};
    // One pass of the shortcuts alone in the window `viewport`, after `before`; whether Settings
    // opened, and whether the main window was asked to the front.
    let press = |viewport: ViewportId, modifiers: Modifiers, before: &dyn Fn(&mut ModelApp, &egui::Context)| {
        let ctx = egui::Context::default();
        let mut app = ModelApp::new(Session::default());
        let event = egui::Event::Key { key: egui::Key::Comma, physical_key: None, pressed: true, repeat: false, modifiers };
        let mut raw = egui::RawInput { viewport_id: viewport, events: vec![event], ..Default::default() };
        raw.viewports.insert(viewport, Default::default());
        let mut out = ctx.run_ui(raw, |ui| {
            before(&mut app, ui.ctx());
            app.shortcuts(ui.ctx());
        });
        out.textures_delta.clear();
        let root = out.viewport_output.get(&ViewportId::ROOT);
        (app.settings.open, root.is_some_and(|v| v.commands.iter().any(|c| matches!(c, ViewportCommand::Focus))))
    };
    let root = ViewportId::ROOT;
    assert_eq!(press(root, Modifiers::COMMAND, &|_, _| {}), (true, false), "it opens");
    assert_eq!(press(ViewportId::from_hash_of("panel"), Modifiers::COMMAND, &|_, _| {}), (true, true), "the main window comes forward");

    for held in [Modifiers::ALT, Modifiers::SHIFT] {
        assert!(!press(root, Modifiers::COMMAND | held, &|_, _| {}).0, "{held:?} makes it another chord");
    }
    let field = |_: &mut ModelApp, ctx: &egui::Context| ctx.memory_mut(|m| m.request_focus(egui::Id::unique("a text field")));
    assert!(!press(root, Modifiers::COMMAND, &field).0, "a text field keeps its keys");
    let menu = |_: &mut ModelApp, ctx: &egui::Context| {
        kit::Menu::record_open(ctx, egui::Id::unique("a menu"), egui::Rect::EVERYTHING, egui::LayerId::background());
    };
    assert!(!press(root, Modifiers::COMMAND, &menu).0, "an open menu keeps its keys");
    for name in ["file", "help"] {
        let bar = |app: &mut ModelApp, _: &egui::Context| app.ui.menu = Some(name.into());
        assert!(!press(root, Modifiers::COMMAND, &bar).0, "so does the app bar's {name} menu");
    }
    let drag = |app: &mut ModelApp, _: &egui::Context| {
        app.node_drag = Some(crate::node_move::Drag { start: crate::Vec3::ZERO, normal: crate::Vec3::Z });
    };
    assert!(!press(root, Modifiers::COMMAND, &drag).0, "a drag ends first");
}

/// Every page is in the list and shows when its tab is clicked; a word from each page's settings
/// finds it from another page, outlines the match, and Enter opens the page with the row outlined.
#[test]
fn every_page_is_reachable_from_the_list_and_through_search() {
    let prefs = Temp::new("reach");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    app.open_settings();
    frames(&mut app, &ctx, 3);
    for (index, page) in PAGES.iter().enumerate().rev() {
        let Page::Host(page) = page;
        click(&mut app, &ctx, page.handle);
        assert_eq!(app.settings.section, index, "{} shows its page", page.handle);
    }
    for (word, index, row) in [
        ("units", 0, "Display units"),
        ("scale", 1, "Interface scale"),
        ("two-finger", 2, "Two-finger scroll pans"),
        ("dead", 3, "Dead zone"),
        ("anonymous", 4, "Share anonymous usage"),
        ("automatically", 5, "Check for updates automatically"),
    ] {
        let other = (index + 1) % PAGES.len();
        app.settings.section = other;
        frames(&mut app, &ctx, 2);
        type_text(&mut app, &ctx, word);
        let (query, _, hits) = kit::settings_search::nav(&ctx);
        assert_eq!(query, word);
        let found: Vec<(usize, &str)> = hits.iter().map(|h| (h.page, h.label.as_str())).collect();
        assert!(found.iter().all(|(page, _)| *page == index), "{word} finds only its page's settings: {found:?}");
        let at = found.iter().position(|hit| *hit == (index, row)).unwrap_or_else(|| panic!("{word} finds {row}: {found:?}"));
        assert!(registry::handle_at("prefs:search:current").is_some(), "{word}: the match is outlined");
        for _ in 0..at {
            key(&mut app, &ctx, egui::Key::ArrowDown);
        }
        assert_eq!(kit::settings_search::nav(&ctx).1, at, "{word}: the arrows reach {row}");
        key(&mut app, &ctx, egui::Key::Enter);
        assert_eq!((app.settings.section, app.settings.filter.as_str()), (index, ""), "{word}: Enter opens the page");
        assert!(registry::handle_at("prefs:revealed").is_some(), "{word}: the opened row is outlined");
    }
}

/// Cancel puts back what the window found, through every setter: the units, History's dock and a
/// usage question never answered, changed by clicks and by `ui.settings`; on screen, in the
/// session, in recording and on disk.
#[test]
fn cancel_restores_the_snapshot_down_to_an_unanswered_question() {
    let prefs = Temp::new("cancel");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    assert_eq!(app.prefs.usage_sharing, None, "never asked");
    let before = Snapshot::of(&app);
    app.open_settings();
    frames(&mut app, &ctx, 3);
    let drawn = click(&mut app, &ctx, "prefs:page:Privacy");
    click_label(&mut app, &ctx, &drawn, "Share anonymous usage");
    assert_eq!(app.prefs.usage_sharing, Some(true), "the click shares");
    assert!(app.usage_enabled());
    from_control(&mut app, &json!({"set": {"units": "m-kg-s-N-Pa", "history_dock": "top", "update_check": false}})).unwrap();
    frames(&mut app, &ctx, 2);
    assert_ne!(Snapshot::of(&app), before);
    assert_eq!(prefs.saved().history_dock, HistoryDock::Top, "a change is kept as it is made");

    click(&mut app, &ctx, "prefs:cancel");
    assert!(!app.settings.open && registry::rect_of("prefs:window").is_none(), "Cancel closes");
    assert_eq!(Snapshot::of(&app), before, "Cancel puts everything back");
    assert_eq!(app.session.default_units, before.units, "the session shows the old units again");
    assert!(!app.usage_enabled(), "nothing is recorded again");
    let saved = prefs.saved();
    assert_eq!((saved.usage_sharing, saved.units, saved.history_dock, saved.update_check), (None, before.units, before.history_dock, true));
    app.ask_consent();
    assert_eq!(app.prompt, Some(crate::files::Prompt::Consent), "the question is still to be asked");
}

/// Apply keeps the changes and the window; the saved preferences, read back, equal the window's.
/// OK closes keeping them: changes are kept as they are made (the kit's OK does not call Apply).
#[test]
fn apply_and_ok_keep_the_changes_on_disk() {
    let prefs = Temp::new("apply");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    app.open_settings();
    frames(&mut app, &ctx, 3);
    from_control(&mut app, &json!({"set": {"units": "mm-kg-ms-kN-GPa", "history_dock": "top", "update_check": false, "update_skip": "9.9.9"}}))
        .unwrap();
    frames(&mut app, &ctx, 2);
    assert!(window::apply_pending(&app));
    click(&mut app, &ctx, "prefs:apply");
    assert!(app.settings.open && !window::apply_pending(&app), "Apply keeps the window with nothing left to apply");
    let saved = prefs.saved();
    assert_eq!(saved, app.prefs, "what is saved reads back as the window has it");
    assert_eq!(
        (saved.units.preset(), saved.history_dock, saved.update_check, saved.update_skip.as_str()),
        (Preset::MmKgMs, HistoryDock::Top, false, "9.9.9")
    );

    let drawn = click(&mut app, &ctx, "prefs:page:General");
    click_label(&mut app, &ctx, &drawn, "Translucent browser");
    click(&mut app, &ctx, "prefs:ok");
    assert!(!app.settings.open);
    let saved = prefs.saved();
    assert!(saved.browser_float, "OK keeps a change clicked after the last Apply");
    let again = ModelApp::new(Session::default()).with_services(Services { prefs: Some(prefs.store()), ..Default::default() });
    assert_eq!(Snapshot::of(&again), Snapshot::of(&app), "the next run starts with them");
}

/// Restore Defaults puts back only the page shown.
#[test]
fn restore_defaults_resets_the_page_shown() {
    let prefs = Temp::new("defaults");
    let mut app = app(&prefs);
    from_control(&mut app, &json!({"page": "general", "set": {"units": "in-lbf-s-psi", "status_bar": true, "update_check": false}})).unwrap();
    from_control(&mut app, &json!({"press": "defaults"})).unwrap();
    let d = Prefs::default();
    assert_eq!((app.prefs.units.clone(), app.ui.status_bar, app.prefs.update_check), (d.units, d.status_bar, false));
}

/// With Settings open, typing goes to its search: the window's shortcuts (S, the command search)
/// do not act on the model behind it.
#[test]
fn typing_in_settings_searches_and_leaves_the_model_alone() {
    let prefs = Temp::new("typing");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    app.open_settings();
    frames(&mut app, &ctx, 3);
    let s = |pressed| egui::Event::Key { key: egui::Key::S, physical_key: None, pressed, repeat: false, modifiers: egui::Modifiers::NONE };
    frame(&mut app, &ctx, vec![s(true), egui::Event::Text("s".into()), s(false)]);
    frames(&mut app, &ctx, 2);
    assert!(!app.ui.palette, "S does not open the command search over Settings");
    assert_eq!(app.settings.filter, "s");
}

/// No page shows JSON, a command id or a message id the catalogue lacks: every label and hover on
/// every page, and in a search over them all.
#[test]
fn no_page_shows_json_or_ids() {
    let ids: Vec<&str> = fieldcraft_engine::commands().iter().map(|c| c.id).collect();
    let id_like = |t: &str| t.contains('.') && t.split('.').all(|w| !w.is_empty() && w.chars().all(|c| c.is_ascii_lowercase() || c == '_'));
    let prefs = Temp::new("words");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    app.prefs.update_skip = "9.9.9".into();
    app.open_settings();
    frames(&mut app, &ctx, 3);
    let mut texts = Vec::new();
    for Page::Host(page) in PAGES {
        let drawn = click(&mut app, &ctx, page.handle);
        let window = app.layout.get("settings").copied().expect("Settings is drawn");
        texts.extend(drawn.into_iter().filter(|d| window.contains(d.at)).flat_map(|d| std::iter::once(d.label).chain(d.hover)));
    }
    type_text(&mut app, &ctx, "e");
    let window = app.layout.get("settings").copied().expect("Settings is drawn");
    texts.extend(frames(&mut app, &ctx, 1).into_iter().filter(|d| window.contains(d.at)).flat_map(|d| std::iter::once(d.label).chain(d.hover)));
    for reached in
        ["Display units", "Translucent browser", "Appearance", "Share anonymous usage", "Check for updates automatically", "FieldCraft 9.9.9"]
    {
        assert!(texts.iter().any(|t| t == reached), "{reached} not drawn: {texts:?}");
    }
    let bad: Vec<&String> =
        texts.iter().filter(|t| t.contains('{') || t.contains('"') || id_like(t) || ids.iter().any(|id| t.contains(id))).collect();
    assert!(bad.is_empty(), "{bad:?}");
}

/// The window's gear and every page's icon have artwork in FieldCraft's set.
#[test]
fn the_window_and_its_pages_have_icons() {
    let names = std::iter::once("settings").chain(PAGES.iter().map(|Page::Host(p)| match p.icon {
        kit::Icon::Kit(name) => name,
        _ => "",
    }));
    for name in names {
        assert!(!crate::icons::SET.resolve(name).placeholder, "{name} has no artwork");
    }
}

/// `ui.settings` checks everything before it changes anything: an unknown page, button or
/// setting, a skipped version that is none, and usage in a run that cannot share are refused.
#[test]
fn hostile_settings_requests_change_nothing() {
    let prefs = Temp::new("hostile");
    let mut app = ModelApp::new(Session::default()).with_services(Services { prefs: Some(prefs.store()), ..Default::default() });
    assert!(from_control(&mut app, &json!({"press": "ok"})).is_err(), "nothing to press while closed");
    from_control(&mut app, &json!({})).unwrap();
    let before = Snapshot::of(&app);
    for bad in [
        json!({"page": "graphics"}),
        json!({"page": 3}),
        json!({"press": "close"}),
        json!({"set": {"units": "furlongs"}}),
        json!({"set": {"history_dock": "left", "status_bar": true}}),
        json!({"set": {"theme": "neon"}}),
        json!({"set": {"theme_day": "system"}}),
        json!({"set": {"accent": "teal", "status_bar": true}}),
        json!({"set": {"ui_scale": 9.0}}),
        json!({"set": {"ui_font": "Comic Sans"}}),
        json!({"set": {"color_vision": "sepia"}}),
        json!({"set": {"update_skip": "x".repeat(1 << 16)}}),
        json!({"set": {"usage_sharing": true, "status_bar": true}}),
    ] {
        assert!(from_control(&mut app, &bad).is_err(), "{bad} is refused");
        assert_eq!(Snapshot::of(&app), before, "{bad} changed nothing");
    }
    let reply = from_control(&mut app, &json!({"page": "updates"})).unwrap();
    assert_eq!((reply["open"].clone(), reply["page"].clone()), (json!(true), json!("updates")));
}

/// Settings opened from the start page closes on Esc and leaves the page up: the page's own Esc
/// (Back) waits while Settings is over it.
#[test]
fn esc_closes_settings_over_the_start_page_and_keeps_the_page() {
    let prefs = Temp::new("esc-start");
    let mut app = app(&prefs);
    let ctx = egui::Context::default();
    app.open_start();
    frames(&mut app, &ctx, 2);
    app.open_settings();
    frames(&mut app, &ctx, 2);
    key(&mut app, &ctx, egui::Key::Escape);
    frames(&mut app, &ctx, 2);
    assert!(!app.settings.open, "Esc closes Settings");
    assert!(app.start_shown(), "and the start page stays");
}

/// Restore Defaults never answers the first run's question: on Privacy, an answered question goes
/// back to unanswered and an unanswered one stays so; on Updates, the update choices go back to
/// theirs.
#[test]
fn restore_defaults_never_answers_the_usage_question() {
    let prefs = Temp::new("defaults-usage");
    let mut app = app(&prefs);
    assert_eq!(app.prefs.usage_sharing, None, "never asked");
    from_control(&mut app, &json!({"page": "privacy"})).unwrap();
    from_control(&mut app, &json!({"press": "defaults"})).unwrap();
    assert_eq!(app.prefs.usage_sharing, None, "an unanswered question stays unanswered");
    from_control(&mut app, &json!({"set": {"usage_sharing": true, "usage_automation": false}})).unwrap();
    from_control(&mut app, &json!({"press": "defaults"})).unwrap();
    let d = Prefs::default();
    assert_eq!((app.prefs.usage_sharing, app.prefs.usage_automation), (None, d.usage_automation), "Defaults unanswer, never answer");
    assert_eq!(prefs.saved().usage_sharing, None, "and keep it so");
    from_control(&mut app, &json!({"page": "updates", "set": {"update_check": false, "update_skip": "9.9.9"}})).unwrap();
    from_control(&mut app, &json!({"press": "defaults"})).unwrap();
    assert_eq!((app.prefs.update_check, app.prefs.update_skip.as_str()), (d.update_check, d.update_skip.as_str()), "Updates' defaults");
}

/// Changing only what is counted (`usage_automation`) leaves the first run's question unanswered.
#[test]
fn counting_scripts_does_not_answer_the_usage_question() {
    let prefs = Temp::new("automation-only");
    let mut app = app(&prefs);
    assert_eq!(app.prefs.usage_sharing, None, "never asked");
    from_control(&mut app, &json!({"page": "privacy"})).unwrap();
    from_control(&mut app, &json!({"set": {"usage_automation": false}})).unwrap();
    assert_eq!((app.prefs.usage_sharing, app.prefs.usage_automation), (None, false), "the question stays open");
    assert!(!app.usage_enabled(), "nothing is recorded");
}

/// Selecting Hebrew (or legacy `iw`) in Settings persists `"he"`, renders Hebrew headings,
/// restores `"en"` on Cancel, and rejects unknown language tags without mutating state.
#[test]
fn language_preference_switches_to_hebrew_and_restores_on_cancel() {
    let prefs = Temp::new("language");
    let ctx = egui::Context::default();
    let mut app = ModelApp::new(Session::default()).with_services(Services { prefs: Some(prefs.store()), ..Default::default() });
    assert_eq!(app.prefs.language, "en");
    let before = Snapshot::of(&app);

    app.open_settings();
    frames(&mut app, &ctx, 2);
    assert!(from_control(&mut app, &json!({"set": {"language": "xx"}})).is_err());
    assert_eq!(Snapshot::of(&app), before);

    from_control(&mut app, &json!({"set": {"language": "iw"}})).unwrap();
    assert_eq!(app.prefs.language, "he");
    assert_eq!(prefs.saved().language, "he");
    let drawn = frames(&mut app, &ctx, 2);
    let he_heading = {
        let _lang = crate::i18n::scope("he");
        solidcraft_ui_text::tr("settings.general").to_owned()
    };
    assert!(drawn.iter().any(|d| d.label == he_heading), "expected Hebrew heading {he_heading:?} in drawn labels");

    click(&mut app, &ctx, "prefs:cancel");
    assert_eq!(app.prefs.language, "en");
    assert_eq!(prefs.saved().language, "en");
}

#[test]
fn reset_layout_in_settings_persists_across_cancel_and_history_dock_syncs() {
    let prefs = Temp::new("reset-layout");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);

    // Non-default layout + Settings fields before opening Settings.
    app.ui.browser_width = 340.0;
    app.with_panels(|_, panels| {
        let _ = panels.set_browser_width(340.0);
    });
    app.set_history_dock(HistoryDock::Top);
    app.ui.browser_float = true;
    app.save_prefs();

    app.open_settings();
    let drawn = frames(&mut app, &ctx, 3);
    assert!(!window::apply_pending(&app));

    // Modify status_bar in Settings, then click the immediate Reset Layout button.
    let drawn = click_label(&mut app, &ctx, &drawn, "Status bar");
    assert!(app.ui.status_bar);
    let window_rect = app.layout.get("settings").copied().expect("Settings is drawn");
    let reset_at = drawn
        .iter()
        .filter(|d| d.label == "Reset Layout" && window_rect.contains(d.at))
        .max_by(|a, b| a.at.x.total_cmp(&b.at.x))
        .expect("Reset Layout button drawn")
        .at;
    click_at(&mut app, &ctx, reset_at);

    assert_eq!(app.ui.history_dock, HistoryDock::Bottom);
    assert!(!app.ui.browser_float);
    assert_eq!(app.ui.browser_width, crate::browser::WIDTH);
    assert_eq!(app.panels.as_ref().unwrap().history_dock(), HistoryDock::Bottom);

    // Cancel reverts status_bar (edited in Settings) while Reset Layout persists.
    click(&mut app, &ctx, "prefs:cancel");
    assert!(!app.ui.status_bar, "status_bar reverts on Cancel");
    assert_eq!(app.ui.history_dock, HistoryDock::Bottom, "Reset Layout persists across Cancel");
    assert!(!app.ui.browser_float, "browser_float reset persists across Cancel");
    assert_eq!(app.ui.browser_width, crate::browser::WIDTH);
    let saved = prefs.saved();
    assert_eq!(saved.history_dock, HistoryDock::Bottom);
    assert!(!saved.browser_float);

    // Changing history_dock via Settings control updates PanelHost and Cancel puts it back.
    from_control(&mut app, &json!({"page": "general", "set": {"history_dock": "top"}})).unwrap();
    assert_eq!(app.panels.as_ref().unwrap().history_dock(), HistoryDock::Top);
    from_control(&mut app, &json!({"press": "cancel"})).unwrap();
    assert_eq!(app.panels.as_ref().unwrap().history_dock(), HistoryDock::Bottom);
}

#[test]
fn reset_layout_baseline_survives_subsequent_history_and_float_edits_on_cancel() {
    let prefs = Temp::new("reset-layout-cancel-baseline");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);

    app.set_history_dock(HistoryDock::Top);
    app.ui.browser_float = true;
    app.save_prefs();

    app.open_settings();
    let drawn = frames(&mut app, &ctx, 3);

    // Click Reset Layout (now Bottom, false).
    let window_rect = app.layout.get("settings").copied().expect("Settings is drawn");
    let reset_at = drawn
        .iter()
        .filter(|d| d.label == "Reset Layout" && window_rect.contains(d.at))
        .max_by(|a, b| a.at.x.total_cmp(&b.at.x))
        .expect("Reset Layout button drawn")
        .at;
    click_at(&mut app, &ctx, reset_at);
    assert_eq!(app.ui.history_dock, HistoryDock::Bottom);
    assert!(!app.ui.browser_float);

    // Edit History dock and browser_float after Reset Layout, then Cancel:
    // Cancel must restore to the post-reset baseline (Bottom, false), not the pre-reset values.
    from_control(&mut app, &json!({"page": "general", "set": {"history_dock": "top", "browser_float": true}})).unwrap();
    assert_eq!(app.ui.history_dock, HistoryDock::Top);
    assert!(app.ui.browser_float);

    click(&mut app, &ctx, "prefs:cancel");
    assert_eq!(app.ui.history_dock, HistoryDock::Bottom);
    assert_eq!(app.panels.as_ref().unwrap().history_dock(), HistoryDock::Bottom);
    assert!(!app.ui.browser_float);
    let saved = prefs.saved();
    assert_eq!(saved.history_dock, HistoryDock::Bottom);
    assert!(!saved.browser_float);
}

#[test]
fn cancel_restores_floating_history_placement_after_dock_change() {
    use solidcraft_panel_layout::{Destination, InstanceId, Mutation, Point, SectionId, SectionLocation, Size, Zone};

    let prefs = Temp::new("cancel-floating-history");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);

    let history = InstanceId::new(crate::panels::PANEL_HISTORY).unwrap();
    app.with_panels(|_, panels| {
        panels
            .apply_mutations(
                vec![Mutation::Move {
                    instance: history.clone(),
                    destination: Destination::NewSection {
                        section: SectionId::new("sec-history-float-test").unwrap(),
                        index: 0,
                        location: SectionLocation::Floating { origin: Point { x: 90.0, y: 140.0 } },
                        size: Size { width: 520.0, height: 180.0 },
                    },
                }],
                true,
            )
            .unwrap();
    });
    app.save_prefs();

    app.open_settings();
    frames(&mut app, &ctx, 2);

    from_control(&mut app, &json!({"page": "general", "set": {"history_dock": "top"}})).unwrap();
    assert_eq!(app.ui.history_dock, HistoryDock::Top);
    app.with_panels(|_, panels| {
        let snap = panels.history_placement_snapshot().unwrap();
        assert_eq!(snap.section.unwrap().1.zone(), Zone::Bottom);
    });

    click(&mut app, &ctx, "prefs:cancel");
    assert_eq!(app.ui.history_dock, HistoryDock::Bottom);
    app.with_panels(|_, panels| {
        let snap = panels.history_placement_snapshot().unwrap();
        assert_eq!(snap.section.unwrap().1, SectionLocation::Floating { origin: Point { x: 90.0, y: 140.0 } });
    });
}

/// The 3D Mouse page: a click changes the setting at once (in the session and on disk), the
/// page's Restore Defaults and Cancel put it back, and `ui.inspect` reports it.
#[test]
fn the_3d_mouse_page_changes_restores_and_reports() {
    let prefs = Temp::new("mouse3d");
    let ctx = egui::Context::default();
    let mut app = ModelApp::new(Session::default()).with_services(Services { prefs: Some(prefs.store()), ..Default::default() });
    let reply = from_control(&mut app, &json!({"page": "mouse3d"})).unwrap();
    assert_eq!(reply["page"], "mouse3d");
    let drawn = frames(&mut app, &ctx, 3);
    for label in ["Use a 3D mouse", "Overall speed", "Dead zone", "Response curve", "Smooth the motion", "Reset 3D mouse settings"] {
        assert!(drawn.iter().any(|d| d.label == label), "{label} is drawn");
    }
    assert!(drawn.iter().any(|d| d.label == "Use a 3D mouse" && d.hover.is_some()), "a setting has its hover");
    // The page scrolls: the switch at its top is in view.
    click_label(&mut app, &ctx, &drawn, "Use a 3D mouse");
    assert!(!app.prefs.spacemouse.enabled, "the click applies");
    assert!(!app.session.spacemouse.enabled, "the commands see it");
    assert!(!prefs.saved().spacemouse.enabled, "and it is kept");
    // The page's Restore Defaults (the footer's, as the in-page button does) puts every setting back.
    app.session.execute("view.spacemouse.set", &json!({"smoothing": {"enabled": false}})).unwrap();
    frames(&mut app, &ctx, 2);
    assert!(!app.prefs.spacemouse.motion.smoothing.enabled);
    from_control(&mut app, &json!({"press": "defaults"})).unwrap();
    assert_eq!(app.prefs.spacemouse, fieldcraft_spacemouse::DevicePrefs::default());
    assert_eq!(prefs.saved().spacemouse, fieldcraft_spacemouse::DevicePrefs::default());
    // A command's change shows on the page and is kept, Cancel included: Cancel puts back the
    // window's own changes since it, never a change a command reported as done.
    app.session.execute("view.spacemouse.set", &json!({"speed": 2.5})).unwrap();
    let drawn = frames(&mut app, &ctx, 2);
    assert_eq!(prefs.saved().spacemouse.motion.speed, 2.5);
    click_label(&mut app, &ctx, &drawn, "Use a 3D mouse");
    assert!(!app.prefs.spacemouse.enabled, "the page's own change");
    click(&mut app, &ctx, "prefs:cancel");
    // The smoothing a command switched off earlier stays off too: the page's Restore Defaults
    // after it was the window's own change.
    let mut commanded =
        fieldcraft_spacemouse::DevicePrefs { motion: fieldcraft_spacemouse::Settings { speed: 2.5, ..Default::default() }, ..Default::default() };
    commanded.motion.smoothing.enabled = false;
    assert_eq!(app.prefs.spacemouse, commanded);
    assert_eq!(prefs.saved().spacemouse, commanded);
    let inspect = crate::spacemouse_settings::describe(&app);
    assert_eq!(inspect["status"], "unavailable", "no device reader in tests");
    assert_eq!(inspect["settings"]["speed"], 2.5);
    assert_eq!(describe(&app)["values"]["spacemouse"]["enabled"], true);
    // The other order: the page's change first, then a command's on another setting. Cancel
    // undoes the page's change and keeps the command's.
    from_control(&mut app, &json!({"page": "mouse3d"})).unwrap();
    let drawn = frames(&mut app, &ctx, 3);
    click_label(&mut app, &ctx, &drawn, "Use a 3D mouse");
    assert!(!app.prefs.spacemouse.enabled, "the page's own change");
    app.session.execute("view.spacemouse.set", &json!({"dead_zone": 0.1})).unwrap();
    frames(&mut app, &ctx, 2);
    assert!(!app.prefs.spacemouse.enabled && app.prefs.spacemouse.motion.dead_zone == 0.1);
    click(&mut app, &ctx, "prefs:cancel");
    commanded.motion.dead_zone = 0.1;
    assert_eq!(app.prefs.spacemouse, commanded, "the page's switch is undone, the command's dead zone kept");
    assert_eq!(prefs.saved().spacemouse, commanded);
}

/// A 3D mouse setting that cannot be written: the page waits before it tries again, OK and
/// Apply report it and keep the window open and editable, and once the store works again Apply
/// keeps the edit (it is not lost to a failed restore).
#[test]
fn a_3d_mouse_setting_that_cannot_be_saved_is_retried_later_and_kept_once_it_can() {
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    let broken = std::sync::Arc::new(AtomicBool::new(true));
    let writes = std::sync::Arc::new(AtomicUsize::new(0));
    let (b, w) = (broken.clone(), writes.clone());
    let store = PrefsStore {
        load: Box::new(|| None),
        save: Box::new(move |_| {
            w.fetch_add(1, Ordering::SeqCst);
            if b.load(Ordering::SeqCst) { Err("disk full".into()) } else { Ok(()) }
        }),
    };
    let ctx = egui::Context::default();
    let mut app = ModelApp::new(Session::default()).with_services(Services { prefs: Some(store), ..Default::default() });
    from_control(&mut app, &json!({"page": "mouse3d"})).unwrap();
    frames(&mut app, &ctx, 2);
    let mut p = app.prefs.spacemouse;
    p.motion.speed = 3.0;
    app.preview_spacemouse_prefs(p);
    frames(&mut app, &ctx, 1);
    let tried = writes.load(Ordering::SeqCst);
    assert!(tried >= 1, "the page settled the change");
    // What the page does each frame, straight after the failure (frames could take longer than
    // the first pause on a slow machine).
    let (_, next) = app.spacemouse_retry.unwrap();
    app.settle_spacemouse_prefs_soon(next - web_time::Duration::from_millis(1));
    assert_eq!(writes.load(Ordering::SeqCst), tried, "no write before the pause is over");
    app.settle_spacemouse_prefs_soon(next);
    assert_eq!(writes.load(Ordering::SeqCst), tried + 1, "then one more try");
    // OK and Apply try at once, fail, and leave the window open with its Cancel snapshot.
    assert!(from_control(&mut app, &json!({"press": "apply"})).is_err());
    assert!(from_control(&mut app, &json!({"press": "ok"})).is_err());
    assert!(app.settings.open);
    assert!(app.settings.restore_error().is_none(), "a save failure is no failed restore");
    // The store works again: Apply keeps the edit, and OK closes without putting the old value back.
    broken.store(false, Ordering::SeqCst);
    from_control(&mut app, &json!({"press": "apply"})).unwrap();
    from_control(&mut app, &json!({"press": "ok"})).unwrap();
    assert!(!app.settings.open);
    assert_eq!(app.prefs.spacemouse.motion.speed, 3.0);
}

/// The Roll row shows only while the cap can roll the view: with Settings › Navigation's Free
/// orbit style, not with the turntable.
#[test]
fn the_3d_mouse_roll_row_follows_the_orbit_style() {
    let prefs = Temp::new("mouse3d-roll");
    let ctx = egui::Context::default();
    let mut app = ModelApp::new(Session::default()).with_services(Services { prefs: Some(prefs.store()), ..Default::default() });
    from_control(&mut app, &json!({"page": "mouse3d"})).unwrap();
    let drawn = frames(&mut app, &ctx, 3);
    assert!(drawn.iter().any(|d| d.label == "Tilt"), "the motion rows are drawn: {:?}", drawn.iter().map(|d| &d.label).collect::<Vec<_>>());
    assert!(!drawn.iter().any(|d| d.label == "Roll"), "no Roll row with the turntable");
    app.ui.navigation.free_orbit = true;
    let drawn = frames(&mut app, &ctx, 3);
    assert!(drawn.iter().any(|d| d.label == "Roll"), "the Roll row with Free orbit");
}

/// The 3D Mouse page drawn without a window (`ui.capture`'s path). With
/// `FIELDCRAFT_SETTINGS_CAPTURE` naming a PNG file the picture is written there.
#[test]
fn the_3d_mouse_page_draws_offscreen() {
    let prefs = Temp::new("mouse3d-capture");
    let mut app = ModelApp::new(Session::default()).with_services(Services { prefs: Some(prefs.store()), ..Default::default() });
    from_control(&mut app, &json!({"page": "mouse3d"})).unwrap();
    let size = crate::capture::CaptureSize { width: SCREEN.x, height: SCREEN.y, scale: 1.0 };
    let image = app.capture(size).expect("the window draws offscreen");
    assert_eq!(image.resolution(), [SCREEN.x as usize, SCREEN.y as usize]);
    if let Ok(path) = std::env::var("FIELDCRAFT_SETTINGS_CAPTURE") {
        let reply = crate::control::capture_to(&mut app, size, Some(&path));
        assert_eq!(reply["ok"], true, "{reply}");
    }
}

/// The texts the frame drew inside Settings: labels and hovers.
fn texts_in_settings(app: &ModelApp, drawn: Vec<Drawn>) -> Vec<String> {
    let window = app.layout.get("settings").copied().expect("Settings is drawn");
    drawn.into_iter().filter(|d| window.contains(d.at)).flat_map(|d| std::iter::once(d.label).chain(d.hover)).collect()
}

/// A preferences file from before the Appearance page (FieldCraft 0.9.1's keys, and one it no
/// longer knows) loads as it did, with the Appearance page's defaults: the window opens in
/// FieldCraft's Dark theme. Appearance values this version cannot read take their defaults
/// one by one; the readable ones and every other preference are kept.
#[test]
fn an_old_preferences_file_keeps_the_dark_theme() {
    let prefs = Temp::new("old-appearance");
    std::fs::write(
        &prefs.0,
        br#"{"nav_preset": "solidworks", "reverse_zoom": true, "units": "m-kg-s-N-Pa", "language": "fr", "status_bar": true, "show_setup": false}"#,
    )
    .unwrap();
    let saved = prefs.saved();
    assert_eq!(saved.appearance(), AppearanceSettings::default());
    assert_eq!((saved.nav_preset.as_str(), saved.reverse_zoom, saved.language.as_str(), saved.status_bar), ("solidworks", true, "fr", true));
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    assert!(app.ui.dark, "the window opens dark");
    frames(&mut app, &ctx, 2);
    assert!(app.ui.dark);
    assert_eq!(solidcraft_theme::Tokens::get().accent, crate::theme::kit(true).accent, "FieldCraft's Dark");
    assert_eq!(crate::theme::Tokens::get(true), crate::theme::Tokens::dark());

    std::fs::write(
        &prefs.0,
        br#"{"nav_preset": "fusion", "theme": "light", "accent": 5, "color_vision": "sepia", "ui_scale": "big", "theme_night": ["x"], "future": 1}"#,
    )
    .unwrap();
    let saved = prefs.saved();
    let d = AppearanceSettings::default();
    assert_eq!(saved.appearance(), AppearanceSettings { theme: "light".into(), ..d.clone() }, "only the readable theme is kept");
    assert_eq!(saved.nav_preset, "fusion");
    std::fs::write(&prefs.0, br##"{"ui_scale": 40.0, "theme": "dark", "color_vision": "tritan"}"##).unwrap();
    let saved = prefs.saved();
    assert_eq!(
        (saved.ui_scale, saved.color_vision),
        (d.ui_scale, solidcraft_theme::ColorVision::Tritan),
        "a scale out of the kit's range is not read"
    );
}

/// The Appearance settings are saved under the kit's keys, at the top level as SolidCraft keeps
/// them, and read back.
#[test]
fn the_appearance_settings_are_saved_under_the_kits_keys() {
    let prefs = Temp::new("appearance-keys");
    let mut app = app(&prefs);
    from_control(
        &mut app,
        &json!({"page": "appearance", "set": {"theme": "system", "theme_night": "dark", "color_vision": "tritan", "ui_scale": 1.25}}),
    )
    .unwrap();
    let text = std::fs::read_to_string(&prefs.0).unwrap();
    let saved: serde_json::Value = serde_json::from_str(&text).unwrap();
    for key in kit::prefs_appearance::FIELDS {
        assert!(saved.get(key).is_some(), "{key} is saved: {text}");
    }
    assert_eq!((saved["theme"].clone(), saved["color_vision"].clone(), saved["ui_scale"].clone()), (json!("system"), json!("tritan"), json!(1.25)));
    assert_eq!(prefs.saved().appearance(), app.appearance);
    // The reply gives them under the same keys, as `set` takes them.
    let values = from_control(&mut app, &json!({})).unwrap()["values"].clone();
    assert_eq!((values["theme"].clone(), values["ui_scale"].clone()), (json!("system"), json!(1.25)), "{values}");
    assert!(values.get("appearance").is_none(), "{values}");
}

/// A change of the Appearance settings is kept once the pointer is let go, not at each frame a
/// pointer is held (a dragged scale slider).
#[test]
fn the_appearance_is_kept_once_the_pointer_is_let_go() {
    let prefs = Temp::new("appearance-held");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    frames(&mut app, &ctx, 2);
    let at = egui::pos2(700.0, 600.0);
    let press = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Secondary, pressed, modifiers: egui::Modifiers::NONE };
    frame(&mut app, &ctx, vec![egui::Event::PointerMoved(at), press(true)]);
    let scaled = AppearanceSettings { ui_scale: 1.25, ..app.appearance.clone() };
    AppearanceHost::set_appearance(&mut app, scaled);
    frames(&mut app, &ctx, 2);
    assert!((app.appearance.ui_scale - 1.25).abs() < 1e-6, "in effect at once");
    assert!((prefs.saved().ui_scale - 1.0).abs() < 1e-6, "not written while the pointer is held");
    frame(&mut app, &ctx, vec![press(false)]);
    frames(&mut app, &ctx, 1);
    assert!((prefs.saved().ui_scale - 1.25).abs() < 1e-6, "written once it is let go");
}

/// Cancel puts back only what Settings changed: the app bar's theme and a zoom key, changed while
/// the window is open, stay.
#[test]
fn cancel_keeps_what_settings_did_not_change() {
    let prefs = Temp::new("appearance-cancel-outside");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    app.open_settings();
    frames(&mut app, &ctx, 3);
    app.ui.dark = false;
    frames(&mut app, &ctx, 2);
    let plus = |pressed| egui::Event::Key { key: egui::Key::Plus, physical_key: None, pressed, repeat: false, modifiers: egui::Modifiers::COMMAND };
    frame(&mut app, &ctx, vec![plus(true), plus(false)]);
    frames(&mut app, &ctx, 2);
    assert!(!window::apply_pending(&app), "Settings changed nothing");

    from_control(&mut app, &json!({"page": "appearance", "set": {"color_vision": "deutan"}})).unwrap();
    assert!(window::apply_pending(&app));
    from_control(&mut app, &json!({"press": "cancel"})).unwrap();
    frames(&mut app, &ctx, 2);
    assert_eq!(
        (app.appearance.theme.as_str(), app.appearance.color_vision),
        ("light", solidcraft_theme::ColorVision::Off),
        "the colour vision is put back, the app bar's Light stays"
    );
    assert!((app.appearance.ui_scale - 1.1).abs() < 1e-6, "{}", app.appearance.ui_scale);
    assert!(!app.ui.dark);
    let saved = prefs.saved();
    assert_eq!((saved.theme.as_str(), saved.color_vision), ("light", solidcraft_theme::ColorVision::Off));
}

/// The Appearance page draws only what FieldCraft puts into effect: the theme browser, the
/// interface scale and colour vision; no Font row (FieldCraft has no font
/// chooser), no Import (it keeps no theme files) and no theme options badge; there is no Layout or
/// Graphics page.
#[test]
fn offers_filtering_hides_the_rows_fieldcraft_does_not_have() {
    let prefs = Temp::new("offers");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    app.open_settings();
    frames(&mut app, &ctx, 3);
    let drawn = click(&mut app, &ctx, "prefs:page:Appearance");
    assert_eq!(app.settings.section, 1);
    let texts = texts_in_settings(&app, drawn);
    let tr = |id: &str| solidcraft_ui_text::tr_by_id(id).to_owned();
    assert!(texts.contains(&tr("prefs.structure.appearance")), "the page is drawn: {texts:?}");
    // The rows below the window's fold are drawn too: the kit publishes them.
    for name in ["prefs:theme_tile:light", "prefs:theme_tile:dark", "prefs:scale"] {
        assert!(registry::rect_of(name).is_some(), "{name} is drawn");
    }
    for hidden in [tr("prefs.font"), tr("prefs.picker.import"), tr("prefs.appearance.viewport_logo")] {
        assert!(!texts.contains(&hidden), "{hidden} is not drawn: {texts:?}");
    }
    assert!(registry::rect_of("prefs:theme_import").is_none(), "no Import tile");
    for theme in kit::theme_files::builtin() {
        assert!(registry::rect_of(&format!("prefs:theme_options_badge:{}", theme.id)).is_none(), "{} has no options badge", theme.id);
    }

    // Nor found by the search, on any page.
    type_text(&mut app, &ctx, "font");
    let (_, _, hits) = kit::settings_search::nav(&ctx);
    assert!(hits.is_empty(), "no font row to find: {:?}", hits.iter().map(|h| h.label.as_str()).collect::<Vec<_>>());
    app.settings.clear_search();
    frames(&mut app, &ctx, 2);
    for page in ["prefs:page:Layout", "prefs:page:Graphics"] {
        assert!(PAGES.iter().all(|Page::Host(p)| p.handle != page) && registry::rect_of(page).is_none(), "no {page}");
    }
    assert!(!AppearanceHost::offers(&app, "ui_font") && AppearanceHost::offers(&app, "theme"));
    assert!(!AppearanceHost::theme_files_offered(&app) && !AppearanceHost::has_theme_options(&app));
}

/// A click on a theme in the kit's browser chooses it at once and keeps it; the window turns
/// light at the next frame. Colour vision and the scale `ui.settings` sets take effect
/// too, and Cancel puts the Dark theme back, on screen and on disk.
#[test]
fn appearance_changes_take_effect_and_cancel_puts_them_back() {
    let prefs = Temp::new("appearance-cancel");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    let before = Snapshot::of(&app);
    app.open_settings();
    frames(&mut app, &ctx, 3);
    click(&mut app, &ctx, "prefs:page:Appearance");
    click(&mut app, &ctx, "prefs:theme_tile:light");
    assert_eq!(app.appearance.theme, "light", "the click chooses Light");
    assert_eq!(prefs.saved().theme, "light", "and keeps it");
    assert!(!app.ui.dark, "the window is light");
    assert_eq!(solidcraft_theme::Tokens::get().accent, crate::theme::kit(false).accent, "FieldCraft's Light");

    from_control(&mut app, &json!({"set": {"color_vision": "deutan", "ui_scale": 1.25}})).unwrap();
    frames(&mut app, &ctx, 3);
    assert_eq!(solidcraft_theme::vision(), solidcraft_theme::ColorVision::Deutan);
    assert!((ctx.zoom_factor() - 1.25).abs() < 1e-6, "{}", ctx.zoom_factor());
    assert!(window::apply_pending(&app));

    click(&mut app, &ctx, "prefs:cancel");
    frames(&mut app, &ctx, 3);
    assert_eq!(Snapshot::of(&app), before, "Cancel puts everything back");
    assert_eq!(prefs.saved().appearance(), AppearanceSettings::default());
    assert!(app.ui.dark);
    assert_eq!(solidcraft_theme::Tokens::get().accent, crate::theme::kit(true).accent, "FieldCraft's Dark again");
    assert_eq!(solidcraft_theme::custom(), Some(solidcraft_theme::Custom { dark: true, tokens: crate::theme::kit(true) }));
    assert!((ctx.zoom_factor() - 1.0).abs() < 1e-6);
}

/// Restore Defaults on Appearance puts back the kit's defaults (FieldCraft's Dark).
#[test]
fn restore_defaults_on_appearance() {
    let prefs = Temp::new("appearance-defaults");
    let mut app = app(&prefs);
    from_control(&mut app, &json!({"page": "appearance", "set": {"theme": "light", "color_vision": "deutan", "ui_scale": 1.5}})).unwrap();
    from_control(&mut app, &json!({"press": "defaults"})).unwrap();
    assert_eq!(app.appearance, AppearanceSettings::default());
    assert_eq!(prefs.saved().appearance(), AppearanceSettings::default());
}

/// The app bar's Light/Dark theme (and `ui.set {dark}`) is a theme choice: kept as the Appearance
/// theme, so the next run opens in it. The zoom shortcuts change the interface scale and keep it.
#[test]
fn the_app_bar_theme_and_the_zoom_keys_are_kept() {
    let prefs = Temp::new("appbar-theme");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    frames(&mut app, &ctx, 2);
    app.ui.dark = false;
    frames(&mut app, &ctx, 2);
    assert!(!app.ui.dark);
    assert_eq!(prefs.saved().theme, "light");
    let again = ModelApp::new(Session::default()).with_services(Services { prefs: Some(prefs.store()), ..Default::default() });
    assert!(!again.ui.dark, "the next run opens light");
    // `ui.set {dark}` chooses Light or Dark even when a theme following the system shows that
    // tone already.
    from_control(&mut app, &json!({"page": "appearance", "set": {"theme": "system", "theme_day": "light"}})).unwrap();
    frames(&mut app, &ctx, 2);
    let (tx, _rx) = std::sync::mpsc::channel();
    let dark = app.ui.dark;
    crate::control::handle(&mut app, &ctx, &crate::ControlRequest::new("ui.set", json!({"dark": dark}), tx));
    assert_eq!(app.appearance.theme, if app.ui.dark { "dark" } else { "light" }, "the tone shown, now as the theme");

    let plus = |pressed| egui::Event::Key { key: egui::Key::Plus, physical_key: None, pressed, repeat: false, modifiers: egui::Modifiers::COMMAND };
    frame(&mut app, &ctx, vec![plus(true), plus(false)]);
    frames(&mut app, &ctx, 2);
    assert!((app.appearance.ui_scale - 1.1).abs() < 1e-6, "{}", app.appearance.ui_scale);
    assert!((prefs.saved().ui_scale - 1.1).abs() < 1e-6);
    assert!((ctx.zoom_factor() - 1.1).abs() < 1e-6, "{}", ctx.zoom_factor());
}

/// The kit's words reach the Appearance page and its rows in the kit's French.
#[test]
fn the_kits_words_are_present_in_french() {
    let prefs = Temp::new("words-fr");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    app.set_language("fr".into());
    app.open_settings();
    frames(&mut app, &ctx, 3);
    let drawn = click(&mut app, &ctx, "prefs:page:Appearance");
    let texts = texts_in_settings(&app, drawn);
    assert!(texts.iter().any(|t| t == "Apparence"), "Apparence is drawn: {texts:?}");
    // Rows below the window's fold, found by the search.
    type_text(&mut app, &ctx, "interface");
    let (_, _, hits) = kit::settings_search::nav(&ctx);
    let found: Vec<(usize, &str)> = hits.iter().map(|h| (h.page, h.label.as_str())).collect();
    assert!(found.contains(&(1, "Échelle de l'interface")), "interface finds the scale: {found:?}");
}

fn ui_set(app: &mut ModelApp, ctx: &egui::Context, params: serde_json::Value) {
    let (tx, rx) = std::sync::mpsc::channel();
    let _ = crate::control::handle(app, ctx, &crate::ControlRequest::new("ui.set", params, tx));
    let _ = rx.try_recv();
}

/// Cancel restores only the Appearance fields Settings changed (leaving an explicit `ui.set
/// {dark}` theme choice intact), and still restores Settings' own theme edit when nothing
/// external changed it.
#[test]
fn cancel_preserves_explicit_theme_choice_after_settings_colour_vision_edit() {
    let prefs = Temp::new("appearance-cancel-theme");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    frames(&mut app, &ctx, 2);
    assert!(app.ui.dark);

    // 1. Change only the colour vision in Settings, then explicitly set light via ui.set before Cancel.
    from_control(&mut app, &json!({"page": "appearance", "set": {"color_vision": "deutan"}})).unwrap();
    ui_set(&mut app, &ctx, json!({"dark": false}));
    frames(&mut app, &ctx, 2);
    assert_eq!((app.ui.dark, app.appearance.theme.as_str(), app.appearance.color_vision), (false, "light", solidcraft_theme::ColorVision::Deutan));

    from_control(&mut app, &json!({"press": "cancel"})).unwrap();
    frames(&mut app, &ctx, 2);
    assert_eq!(app.appearance.color_vision, solidcraft_theme::ColorVision::Off, "colour vision is restored");
    assert_eq!(app.appearance.theme, "light", "external theme choice stays");
    assert!(!app.ui.dark);
    assert_eq!(prefs.saved().theme, "light");

    // 2. When Settings itself changes the theme (with no external override), Cancel restores it.
    from_control(&mut app, &json!({"page": "appearance", "set": {"theme": "dark"}})).unwrap();
    frames(&mut app, &ctx, 2);
    assert!(app.ui.dark);
    from_control(&mut app, &json!({"press": "cancel"})).unwrap();
    frames(&mut app, &ctx, 2);
    assert_eq!(app.appearance.theme, "light");
    assert!(!app.ui.dark);

    // 3. When an external ui.set overrides a theme that Settings edited, Cancel preserves it.
    from_control(&mut app, &json!({"page": "appearance", "set": {"theme": "dark", "color_vision": "deutan"}})).unwrap();
    ui_set(&mut app, &ctx, json!({"dark": false}));
    from_control(&mut app, &json!({"press": "cancel"})).unwrap();
    frames(&mut app, &ctx, 2);
    assert_eq!((app.appearance.theme.as_str(), app.appearance.color_vision), ("light", solidcraft_theme::ColorVision::Off));
}

/// Without an OS theme observation (`ctx.system_theme() == None`), `system_dark` keeps the
/// previous frame's OS tone instead of deriving from `self.ui.dark` and strobing each frame.
#[test]
fn missing_system_theme_keeps_last_observed_tone_without_alternating() {
    let prefs = Temp::new("system-theme-no-strobe");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    from_control(&mut app, &json!({"page": "appearance", "set": {"theme": "system", "theme_day": "dark", "theme_night": "light"}})).unwrap();

    // No OS observation: stays on day theme ("dark") across consecutive frames.
    for _ in 0..4 {
        frame(&mut app, &ctx, Vec::new());
        assert!(app.ui.dark, "must not alternate Light and Dark when OS theme is None");
        assert!(!app.system_dark);
    }

    // Observe OS Dark -> night theme ("light"), then drop OS observation -> stays night ("light").
    let with_os = |app: &mut ModelApp, theme: Option<egui::Theme>| {
        let raw =
            egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, SCREEN)), system_theme: theme, ..Default::default() };
        let mut out = ctx.run_ui(raw, |ui| {
            app.logic(ui.ctx());
            app.ui(ui);
        });
        out.textures_delta.clear();
    };
    with_os(&mut app, Some(egui::Theme::Dark));
    assert!(app.system_dark && !app.ui.dark);
    for _ in 0..3 {
        with_os(&mut app, None);
        assert!(app.system_dark && !app.ui.dark, "keeps last-observed OS Dark tone");
    }

    with_os(&mut app, Some(egui::Theme::Light));
    assert!(!app.system_dark && app.ui.dark);
    with_os(&mut app, None);
    assert!(!app.system_dark && app.ui.dark, "keeps last-observed OS Light tone");
}

/// Unrelated preference saves (such as the status bar) while a pointer is held do not flush an
/// in-progress `ui_scale` drag to disk; the final scale is saved once the pointer is released.
#[test]
fn another_save_during_pointer_drag_does_not_flush_in_progress_scale() {
    let prefs = Temp::new("scale-drag-nav-save");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    frames(&mut app, &ctx, 2);

    let at = egui::pos2(700.0, 600.0);
    let press = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Secondary, pressed, modifiers: egui::Modifiers::NONE };
    frame(&mut app, &ctx, vec![egui::Event::PointerMoved(at), press(true)]);
    let next = AppearanceSettings { ui_scale: 1.25, ..app.appearance.clone() };
    AppearanceHost::set_appearance(&mut app, next);
    frames(&mut app, &ctx, 1);

    // Changing another preference saves while the pointer is still held.
    from_control(&mut app, &json!({"page": "general", "set": {"status_bar": false}})).unwrap();
    let saved = prefs.saved();
    assert!(!saved.status_bar, "the other change is written");
    assert!((saved.ui_scale - 1.0).abs() < 1e-6, "in-progress scale must not be copied during drag: {}", saved.ui_scale);

    frame(&mut app, &ctx, vec![press(false)]);
    frames(&mut app, &ctx, 1);
    assert!((prefs.saved().ui_scale - 1.25).abs() < 1e-6, "final scale saves on pointer release");
}

/// `ui.render` in the control drain that `ui.settings` chose Light in draws as the next frame
/// will (the same picture as after that frame), not in the Dark of the last one.
#[test]
fn ui_render_after_settings_in_one_drain_draws_the_chosen_theme() {
    let prefs = Temp::new("render-same-drain");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    frames(&mut app, &ctx, 2);
    let path = prefs.0.with_file_name("render.png");
    let render = |app: &mut ModelApp| {
        let (tx, _rx) = std::sync::mpsc::channel();
        let params = json!({"path": path.to_string_lossy(), "width": 64, "height": 48});
        let _ = crate::control::handle(app, &ctx, &crate::ControlRequest::new("ui.render", params, tx));
        std::fs::read(&path).unwrap()
    };
    let dark = render(&mut app);
    from_control(&mut app, &json!({"page": "appearance", "set": {"theme": "light"}})).unwrap();
    assert!(app.ui.dark, "no frame has run since the choice");
    let same_drain = render(&mut app);
    assert_ne!(same_drain, dark, "drawn in Light");
    frames(&mut app, &ctx, 2);
    assert!(!app.ui.dark);
    assert_eq!(render(&mut app), same_drain, "as the frame after draws it");
}

/// A scale save that fails is tried again at its retry time with no input: a frame is asked for
/// then (the desktop's only timed wake is the autosave one, which a missing data folder lacks).
#[test]
fn a_failed_appearance_save_asks_for_a_frame_at_its_retry_time() {
    let prefs = Temp::new("save-retry-frame");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    frames(&mut app, &ctx, 2);
    // The preferences file's folder is a file now: the save fails.
    let dir = prefs.0.parent().unwrap().to_owned();
    std::fs::remove_dir_all(&dir).unwrap();
    std::fs::write(&dir, b"").unwrap();
    app.keep_appearance(AppearanceSettings { ui_scale: 1.25, ..app.appearance.clone() });
    let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, SCREEN)), ..Default::default() };
    let out = ctx.run_ui(raw, |ui| app.logic(ui.ctx()));
    assert!(app.prefs_retry.is_some(), "the save failed");
    let delay = out.viewport_output.get(&egui::ViewportId::ROOT).map(|v| v.repaint_delay).unwrap();
    assert!(delay < std::time::Duration::from_secs(3600), "a frame is asked for at the retry time: {delay:?}");
    std::fs::remove_file(&dir).unwrap();
    std::fs::create_dir_all(&dir).unwrap();
}

/// `ui.set` of a Settings-owned field while Settings is open takes it from Cancel: the outside
/// value stays.
#[test]
fn cancel_keeps_a_status_bar_set_outside_settings() {
    let prefs = Temp::new("cancel-outside-status-bar");
    let ctx = egui::Context::default();
    let mut app = app(&prefs);
    frames(&mut app, &ctx, 2);
    let was = app.ui.status_bar;
    from_control(&mut app, &json!({"page": "general", "set": {"status_bar": !was}})).unwrap();
    ui_set(&mut app, &ctx, json!({"status_bar": was}));
    ui_set(&mut app, &ctx, json!({"status_bar": !was}));
    from_control(&mut app, &json!({"press": "cancel"})).unwrap();
    assert_eq!(app.ui.status_bar, !was, "the outside value stays");
}

/// The Appearance settings in the reply's `values` go back through `set` as they are (`ui_font`,
/// which `set` refuses, is not among them).
#[test]
fn the_replied_appearance_values_round_trip_through_set() {
    let prefs = Temp::new("values-round-trip");
    let mut app = app(&prefs);
    let reply = from_control(&mut app, &json!({"page": "appearance"})).unwrap();
    assert!(reply["values"].get("ui_font").is_none(), "{}", reply["values"]);
    let appearance: serde_json::Map<String, serde_json::Value> =
        kit::prefs_appearance::FIELDS.iter().filter_map(|k| Some(((*k).to_owned(), reply["values"].get(*k)?.clone()))).collect();
    assert!(appearance.contains_key("theme") && appearance.contains_key("ui_scale"));
    from_control(&mut app, &json!({"set": appearance})).unwrap();
}

/// A theme following the system opens in its day theme until the window says the system is dark.
#[test]
fn the_window_opens_in_the_day_theme_while_the_system_is_unknown() {
    let prefs = Temp::new("startup-system");
    std::fs::write(&prefs.0, br#"{"theme": "system", "theme_day": "light", "theme_night": "dark"}"#).unwrap();
    let app = app(&prefs);
    assert!(!app.ui.dark, "no Dark-to-Light flash");
}

/// Settings › Units lists each quantity with its units (#1592): a density override survives a
/// change of preset, and an override back to the new preset's own unit is none.
#[test]
fn unit_overrides_follow_a_change_of_preset() {
    let kg = DisplaySystem::default().with_override(Quantity::Density, "kg/m³").unwrap().with_override(Quantity::Energy, "J").unwrap();
    let si = with_preset(&kg, Preset::MKgS);
    assert_eq!(si.symbol(Quantity::Density), "kg/m³");
    assert_eq!(si, DisplaySystem::new(Preset::MKgS), "SI's own units are no overrides");
    let ms = with_preset(&kg, Preset::MmKgMs);
    assert_eq!((ms.symbol(Quantity::Density), ms.symbol(Quantity::Energy), ms.symbol(Quantity::Length)), ("kg/m³", "J", "mm"));
    assert_eq!(quantity_label(Quantity::SpecificHeat), "Specific heat");
    assert_eq!(quantity_label(Quantity::Density), "Density");
}

/// The quantity pickers draw for every quantity and change nothing until one is picked.
#[test]
fn the_quantity_pickers_draw_without_changing_the_units() {
    let ctx = egui::Context::default();
    let units = DisplaySystem::default().with_override(Quantity::Density, "lb/ft³").unwrap().with_override(Quantity::Frequency, AUTO).unwrap();
    let mut changed = Some(DisplaySystem::default());
    let _ = ctx.run_ui(egui::RawInput::default(), |ui| changed = quantity_units(ui, &units));
    assert_eq!(changed, None);
}

/// A per-degree quantity's picker starts from the unit it inherits (#1592): under mm-t-s with
/// temperatures in °F, ΔT's first entry is °F, the system's, and K is a choice of its own that
/// stays picked and survives a change of preset; the first entry clears it again.
#[test]
fn a_per_degree_picker_starts_from_the_inherited_unit() {
    let q = Quantity::TemperatureDifference;
    let f = DisplaySystem::new(Preset::MmTonneS).with_override(Quantity::Temperature, "°F").unwrap();
    let (values, labels, selected) = unit_picker(&f, q);
    assert_eq!((values.first(), selected), (Some(&None), 0));
    assert!(labels.first().is_some_and(|l| l.starts_with("°F (")), "{labels:?}");
    let k = values.iter().position(|v| v.as_deref() == Some("K")).unwrap();
    let picked = f.clone().with_override(q, "K").unwrap();
    assert_eq!(picked.symbol(q), "K");
    assert_eq!(unit_picker(&picked, q).2, k);
    let si = with_preset(&picked, Preset::MKgS);
    assert_eq!((si.symbol(q), si.symbol(Quantity::SpecificHeat)), ("K", "J/(kg·°F)"));
    let cleared = picked.without_override(q);
    assert_eq!((cleared.symbol(q), unit_picker(&cleared, q).2), ("°F", 0));
}
