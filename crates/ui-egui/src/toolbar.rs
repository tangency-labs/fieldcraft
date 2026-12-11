//! The ribbon: the workspace switcher, the workspace's tabs, and the current tab's panels, all
//! from the capability catalogue (`fieldcraft_engine::catalogue`), drawn by the kit's ribbon
//! (`solidcraft_ui_kit::ribbon`) as SolidCraft's is.
//!
//! Each panel shows its entries, ready and coming soon (greyed, with their milestone), as labelled
//! buttons over its label: all of them up to [`MAX_BUTTONS`], else the first [`SHOWN_WITH_MORE`]
//! and a More button that opens the drop-down. The label opens
//! the panel's drop-down, which lists every entry of the panel: ready ones with their related
//! commands (edit, delete…) under them, coming-soon ones greyed with their milestone. When the
//! window is too narrow the kit's fitting narrows the buttons, hands them to the drop-down,
//! collapses panels into one button and moves the last ones into its » menu. Nothing is dropped.
//!
//! A ready entry starts its command ([`ModelApp::start`]); a coming-soon entry does nothing and
//! its tooltip says when it comes. The milestone badge is FieldCraft's; the drop-downs hang from
//! their panel labels as SolidCraft's do (the kit's menu, `kit::Menu::popup`), without its pinning.

use egui::{FontId, Rect, pos2, vec2};
use fieldcraft_engine::catalogue::{self, Capability, Tab, Workspace};
use fieldcraft_engine::requirement::Unavailable;
use serde::Serialize;
use solidcraft_theme::TabAccent;
use solidcraft_ui_kit::{self as kit, BackingTooltipExt as _, app_bar, ribbon};

use crate::ModelApp;
use crate::theme::Tokens;

/// The ribbon card's height: the tab row, then the panels, with their buttons' labels (the kit's;
/// SolidCraft's `RIBBON_HEIGHT`) or as one slim row of icons.
pub const fn card_height(labels: bool) -> f32 {
    TABS_HEIGHT + if labels { ribbon::GROUP_HEIGHT } else { ribbon::ICON_GROUP_HEIGHT } + 1.0
}
/// The band the cards take under the app bar: the kit's shell gap above them, then the cards.
/// What is below them (the browser card) starts its own gap under them.
pub const fn height(labels: bool) -> f32 {
    kit::SHELL_GAP + card_height(labels)
}
/// The tab row's height (the kit's).
const TABS_HEIGHT: f32 = ribbon::TAB_ROW_HEIGHT;
/// Most entries a panel shows as buttons: the design's longest group, Materials, shows 9.
pub const MAX_BUTTONS: usize = 9;
/// Buttons a longer panel shows before its More button.
pub const SHOWN_WITH_MORE: usize = 8;
/// The workspace switcher card's width (SolidCraft's `WORKSPACE_WIDTH`).
const WORKSPACE_WIDTH: f32 = 88.0;
/// Room a group's label needs beside its text: the drop-down arrow and the group's insets.
const LABEL_ROOM: f32 = 30.0;

/// Where the ribbon publishes its parts in the widget registry.
const HANDLES: ribbon::Handles<'static> = ribbon::Handles {
    button: &["ribbon:"],
    button_rect: "ribbon_rect:",
    split: "ribbon_split:",
    cell: &["ribbon_cell:"],
    collapsed: "ribbon_collapsed:",
    section: "ribbon_section:",
    section_target: "ribbon_section_rect:",
    group: "ribbon_group:",
    running: "ribbon_running:",
    reveal: "ribbon_reveal",
    more: "ribbon_more",
    more_row: "ribbon_more:",
    collapsed_count: "ribbon_collapsed_count",
    more_count: "ribbon_more_count",
    trimmed_count: "ribbon_trimmed_count",
    drag: "ribbon_drag",
    drag_remove: "ribbon_drag_remove",
};

/// Where an entry is on a toolbar that may be too narrow for every panel (`ui.toolbar`'s `fit`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Fit {
    /// A button of its panel.
    Full,
    /// Its panel is one button that opens the drop-down.
    Collapsed,
    /// Its panel is in the » menu.
    More,
    /// In its panel's drop-down (a row while it is open).
    Menu,
}

/// The buttons a panel shows: every entry up to [`MAX_BUTTONS`], else its first [`SHOWN_WITH_MORE`]
/// (the rest are in the drop-down, opened by the More button).
pub fn buttons(entries: &'static [Capability]) -> Vec<&'static Capability> {
    buttons_of(entries, |_| true)
}

/// [`buttons`] among the entries `listed` accepts.
fn buttons_of(entries: &'static [Capability], listed: impl Fn(&str) -> bool) -> Vec<&'static Capability> {
    let all: Vec<_> = entries.iter().filter(|c| !c.row_only && listed(c.id)).collect();
    let shown = if all.len() <= MAX_BUTTONS { all.len() } else { SHOWN_WITH_MORE };
    all.into_iter().take(shown).collect()
}

/// The key of a panel's drop-down in [`crate::UiState::menu`]: `<tab>/<panel>`.
pub fn panel_key(tab: Tab, panel: &str) -> String {
    format!("{}/{panel}", tab.id())
}

/// The empty icon master a coming-soon entry without art draws (no icon, as the design shows it).
const NO_ICON: &str = "ui.blank";

/// The icon a button draws: the entry's own, or [`NO_ICON`] for a coming-soon entry (its greyed
/// label and milestone badge say what it will be).
fn icon_of(c: &Capability) -> &'static str {
    if c.milestone().is_some() { NO_ICON } else { c.id }
}

/// The id of panel `key`'s More button, which opens its drop-down.
fn more_id(key: &str) -> String {
    format!("{key}{MORE_SUFFIX}")
}

/// The label of a panel's More button, and what ends its id.
const MORE_LABEL: &str = "More";
const MORE_SUFFIX: &str = "#more";

/// The kit's ribbon icon's side (it is centred across the button).
const ICON_SIDE: f32 = 26.0;

/// Where a milestone badge `size` goes on the button `whole`: in its top-right corner, moved right
/// of the icon when the button is too narrow for both (it never covers the icon).
fn badge_rect(whole: Rect, size: egui::Vec2) -> Rect {
    let k = solidcraft_theme::Tokens::get();
    let icon_right = whole.center().x + ICON_SIDE / 2.0;
    let left = (whole.right() - k.space_2 - size.x).max(icon_right + k.space_2);
    Rect::from_min_size(pos2(left, whole.top() + k.space_2), size)
}

/// A milestone badge ("M5") on the button `whole` ([`badge_rect`]).
fn badge(p: &egui::Painter, t: &Tokens, whole: Rect, m: &str) {
    let k = solidcraft_theme::Tokens::get();
    let text = p.layout_no_wrap(m.to_string(), FontId::proportional(k.font_badge), t.text_dim);
    let pad = k.space_2;
    let r = badge_rect(whole, text.size() + vec2(2.0 * pad, 0.0));
    p.rect_filled(r, k.radius_sm, t.panel_header);
    p.rect_stroke(r, k.radius_sm, k.primary_border(t.border), egui::StrokeKind::Inside);
    p.galley(r.min + vec2(pad, 0.0), text, t.text_dim);
}

/// A planned button's greyed label in the middle of `whole`, for a ribbon that draws no labels.
fn planned_label(p: &egui::Painter, t: &Tokens, whole: Rect, label: &str) {
    let k = solidcraft_theme::Tokens::get();
    let text = p.layout(label.to_string(), FontId::proportional(k.font_small), t.text_dim, whole.width() - ribbon::BUTTON_LABEL_PADDING);
    p.galley(whole.center() - text.size() / 2.0, text, t.text_dim);
}

/// Widest a button grows to show its label whole: twice the kit's widest.
const WHOLE_LABEL_MAX: f32 = 2.0 * ribbon::BUTTON_MAX_WIDTH;

/// Whether `label` shows whole (two lines at most, nothing cut) on a button `width` wide.
fn label_whole(painter: &egui::Painter, label: &str, width: f32) -> bool {
    let shown: String = ribbon::button_lines(painter, label, width - ribbon::BUTTON_LABEL_PADDING).concat();
    shown.chars().filter(|c| !c.is_whitespace()).eq(label.chars().filter(|c| !c.is_whitespace()))
}

/// A button's width: the kit's, widened only as far as its label needs to show whole on its two
/// lines (FieldCraft's labels run longer than the kit's widest button). The ribbon still narrows
/// buttons, and cuts their labels, when the window has no room for them.
fn button_width(painter: &egui::Painter, label: &str) -> f32 {
    let mut width = ribbon::button_width(painter, label);
    while width < WHOLE_LABEL_MAX && !label_whole(painter, label, width) {
        width = (width + 2.0).min(WHOLE_LABEL_MAX);
    }
    width
}

/// One entry as the ribbon shows it: can it run now, is its form open, and its hover text.
struct State {
    enabled: bool,
    running: bool,
    tip: String,
}

fn state(app: &ModelApp, c: &Capability) -> State {
    let missing = app.unavailable(c.id);
    State {
        enabled: c.command().is_some() && missing.is_none(),
        running: app.dialog.as_ref().is_some_and(|d| d.entry.unwrap_or(d.command) == c.id),
        tip: Unavailable::tip(&c.tooltip(), missing.as_ref()),
    }
}

pub fn toolbar(app: &mut ModelApp, ui: &mut egui::Ui) {
    let t = Tokens::get(app.ui.dark);
    let labels = app.ui.workspace_mode.ribbon().unwrap_or(true);
    #[cfg(not(target_arch = "wasm32"))]
    if embedded_ribbon(app, ui, labels, &t) {
        return;
    }
    let mut start: Option<&'static str> = None;
    // The workspace switcher and the ribbon are two chrome cards over the viewport, as
    // SolidCraft's floating shell lays them out (`toolbar::toolbar`, `ui_kit::Cards`): `ui`'s
    // available space is the window below the application bar, which the viewport fills.
    let host = kit::Container::new(ui.ctx(), kit::Surface::Chrome);
    let available = ui.available_rect_before_wrap();
    let cards = kit::Cards::new(available, kit::LayoutMode::current(ui.ctx()), card_height(labels), WORKSPACE_WIDTH);
    // The band the cards take, from the application bar down to the cards' bottom.
    let band = Rect::from_min_max(available.min, pos2(available.right(), cards.ribbon.bottom()));
    let frame = host.frame(ui.ctx(), t.toolbar, kit::frame::Side::Left);
    app.place("ribbon", band);
    app.place("ribbon:card", cards.ribbon);
    app.shell.cards = vec![cards.workspace, cards.ribbon];
    app.toolbar_rects.clear();
    app.panel_rects.clear();
    // One area per card, each exactly its card (an area takes the clicks over all of its rect):
    // the gaps around the cards are the view's, as SolidCraft shields only its cards from the
    // view's input (`shell::covered_rects`).
    host.area(egui::Id::unique("fc_toolbar_workspace")).fixed_pos(cards.workspace.min).show(ui.ctx(), |ui| {
        ui.set_min_size(cards.workspace.size());
        host.paint_background(ui.painter(), frame, cards.workspace);
        workspace_switcher(app, ui, cards.workspace);
    });
    host.area(egui::Id::unique("fc_toolbar")).fixed_pos(cards.ribbon.min).show(ui.ctx(), |ui| {
        ui.set_min_size(cards.ribbon.size());
        host.paint_background(ui.painter(), frame, cards.ribbon);
        start = ribbon_body(app, ui, cards.ribbon, labels, &t, true);
        for card in [cards.workspace, cards.ribbon] {
            kit::Container::paint_inset(ui.painter(), frame.widget_rect(card), frame);
        }
    });
    if let Some(id) = start {
        app.ui.menu = None;
        // Errors already show in the status bar.
        let _ = app.start(id);
    }
}

/// The ribbon's tabs and panels in `r`: the ribbon card's contents, in FieldCraft's window or, inside
/// another app that shows FieldCraft's ribbon in its own ([`embedded_ribbon`]), on their own;
/// `search`: with the command search at the tab row's end (the host's search is the one there).
/// Returns the command a button started.
fn ribbon_body(app: &mut ModelApp, ui: &mut egui::Ui, r: Rect, labels: bool, t: &Tokens, search: bool) -> Option<&'static str> {
    let mut start: Option<&'static str> = None;
    {
        let host = kit::Container::new(ui.ctx(), kit::Surface::Chrome);
        // Tabs: the kit's tab row, in the main accent, with the command search at its end.
        let search_key = crate::appbar::shortcut("K");
        // A tab none of whose entries applies to the shown step is left out; the active tab moves
        // to the first one left.
        let tabs: Vec<Tab> =
            app.ui.workspace.tabs().iter().copied().filter(|t| catalogue::tab_entries(*t).iter().any(|c| app.listed(c.id))).collect();
        if !tabs.contains(&app.ui.tab)
            && let Some(&first) = tabs.first()
        {
            app.ui.tab = first;
        }
        let accent = TabAccent::current(ui.ctx());
        let row = ribbon::Tabs {
            tabs: tabs.iter().map(|tab| ribbon::Tab { id: tab.id(), label: tab.label(), accent, contextual: false, aliases: &[] }).collect(),
            active: app.ui.tab.id(),
            add: None,
            menu_open_from: &|_| false,
            search_width: if search { kit::CommandSearch::closed_width(ui.ctx(), Some(&search_key)) } else { 0.0 },
            buttons: Vec::new(),
            floating: host.floating(),
            underline: None,
            handles: ribbon::TabHandles { tab: "tab:", tab_rect: "tab_rect:", add: "tab_add", action: "tab_action:" },
        };
        let row_rect = Rect::from_min_max(r.left_top(), pos2(r.right(), r.top() + TABS_HEIGHT));
        let tabs_out = ribbon::tabs(ui, &row, row_rect);
        // The command search at the tab row's right end, as SolidCraft's (`SearchPlace::Ribbon`).
        if search {
            search_field(app, ui, tabs_out.search, &search_key);
            app.place("ribbon:search", tabs_out.search);
        }
        for action in tabs_out.actions {
            if let ribbon::TabAction::Select { index, .. } = action
                && let Some(&tab) = tabs.get(index)
            {
                app.ui.tab = tab;
                app.ui.menu = None;
            }
        }
        // Panels: the kit's ribbon row, one group per panel.
        let tab = app.ui.tab;
        let top = r.top() + TABS_HEIGHT;
        // A panel none of whose entries applies to the shown step is left out.
        let panels: Vec<&'static [Capability]> = catalogue::panels(tab).filter(|p| p.iter().any(|c| app.listed(c.id))).collect();
        let shown: Vec<Vec<&'static Capability>> = panels.iter().map(|p| buttons_of(p, |id| app.listed(id))).collect();
        let keys: Vec<String> = panels.iter().map(|p| panel_key(tab, p.first().map_or("", |c| c.panel))).collect();
        let more_ids: Vec<String> = keys.iter().map(|k| more_id(k)).collect();
        let states: Vec<Vec<State>> = panels.iter().map(|p| p.iter().map(|c| state(app, c)).collect()).collect();
        let painter = ui.painter().clone();
        let groups = panels
            .iter()
            .zip(&shown)
            .zip(keys.iter().zip(&states))
            .zip(&more_ids)
            .map(|(((entries, shown), (key, states)), more_id)| {
                let panel = entries.first().map_or("", |c| c.panel);
                let of = |c: &Capability| entries.iter().position(|e| e.id == c.id).and_then(|i| states.get(i));
                // A group is as wide as its buttons; its label (and its arrow) must fit under them,
                // so a short group's buttons widen to its label ("Boundary Conditions" over one
                // button would run into the next group's label).
                let has_more = shown.len() < entries.iter().filter(|c| !c.row_only && app.listed(c.id)).count();
                let mut widths: Vec<f32> = shown.iter().map(|c| button_width(&painter, c.button_label())).collect();
                if has_more {
                    widths.push(button_width(&painter, MORE_LABEL));
                }
                let k = solidcraft_theme::Tokens::get();
                let label = painter.layout_no_wrap(panel.to_string(), kit::type_face::semibold(k.font_caption), k.text_dim).size().x;
                let need = label + LABEL_ROOM;
                let row = widths.iter().sum::<f32>() + widths.len().saturating_sub(1) as f32 * ribbon::BUTTON_GAP + 8.0;
                let extra = if widths.is_empty() { 0.0 } else { (need - row).max(0.0) / widths.len() as f32 };
                ribbon::Group {
                    key,
                    name: panel,
                    label: panel,
                    tip: panel,
                    buttons: shown
                        .iter()
                        .zip(&widths)
                        .map(|(c, width)| ribbon::Button {
                            id: c.id,
                            run: c.id,
                            label: c.button_label(),
                            name: c.label,
                            icon: icon_of(c),
                            size: ribbon::ButtonSize { width: width + extra, min_width: ribbon::BUTTON_MIN_WIDTH + extra },
                            enabled: of(c).is_some_and(|s| s.enabled),
                            planned: false,
                            pressed: of(c).is_some_and(|s| s.running),
                            exit: false,
                            split: None,
                            app_paints: false,
                            covers: &[],
                        })
                        .chain(has_more.then(|| ribbon::Button {
                            id: more_id,
                            run: more_id,
                            label: MORE_LABEL,
                            name: MORE_LABEL,
                            icon: NO_ICON,
                            size: ribbon::ButtonSize {
                                width: widths.last().copied().unwrap_or_default() + extra,
                                min_width: ribbon::BUTTON_MIN_WIDTH + extra,
                            },
                            enabled: true,
                            planned: false,
                            pressed: false,
                            exit: false,
                            split: None,
                            app_paints: false,
                            covers: &[],
                        }))
                        .collect(),
                    cells: Vec::new(),
                    commands: entries.iter().map(|c| c.id).filter(|id| app.listed(id)).collect(),
                    icon: shown.first().map(|c| c.id),
                    enabled: true,
                    open: app.ui.menu.as_deref() == Some(key.as_str()),
                    running: None,
                    more: entries
                        .iter()
                        .zip(states)
                        .filter(|(c, _)| app.listed(c.id))
                        .map(|(c, s)| kit::Item { tip: Some(s.tip.clone()), ..kit::Item::action(c.id, c.label, c.id).on(s.enabled) })
                        .collect(),
                }
            })
            .collect();
        let row =
            ribbon::Row { groups, labels, small_icons: false, accent, exit: false, reveal: None, more_tip: "More toolbar panels", handles: HANDLES };
        let out = ribbon::show(ui, &row, Rect::from_min_max(pos2(r.left(), top), r.max), &mut |_| None);
        // FieldCraft's part of each button: its hover text and milestone badge.
        for d in &out.buttons {
            let Some(c) = shown.get(d.group).and_then(|s| s.get(d.index)) else { continue };
            let s = panels.get(d.group).and_then(|p| p.iter().position(|e| e.id == c.id)).and_then(|i| states.get(d.group)?.get(i));
            if let Some(m) = c.milestone() {
                // A planned button has no icon, so an icons-only ribbon still names it.
                if !labels {
                    planned_label(ui.painter(), t, d.whole, c.button_label());
                }
                badge(ui.painter(), t, d.whole, m);
            }
            if let Some(s) = s {
                let _ = d.response.clone().backing_on_hover_text(&s.tip);
            }
            app.toolbar_rects.push((c.id, d.whole, Fit::Full));
        }
        let mut anchors: Vec<(usize, Rect)> = Vec::new();
        for g in &out.groups {
            let (Some(entries), Some(key)) = (panels.get(g.group), keys.get(g.group)) else { continue };
            app.panel_rects.push((key.clone(), g.label));
            let (rect, fit) = if g.collapsed { (g.rect, Fit::Collapsed) } else { (Rect::NOTHING, Fit::Menu) };
            let rest: Vec<&'static str> = entries.iter().map(|c| c.id).filter(|id| !app.toolbar_rects.iter().any(|(on, ..)| on == id)).collect();
            app.toolbar_rects.extend(rest.into_iter().map(|id| (id, rect, fit)));
            anchors.push((g.group, if g.collapsed { g.rect } else { g.label }));
        }
        for (gi, entries) in panels.iter().enumerate() {
            if !out.groups.iter().any(|g| g.group == gi) {
                for c in entries.iter() {
                    app.toolbar_rects.push((c.id, Rect::NOTHING, Fit::More));
                }
            }
        }
        let mut opened = None;
        for action in &out.actions {
            match action {
                // A disabled button's click starts nothing: its tooltip already says why.
                ribbon::Action::Run { id, .. } => match more_ids.iter().position(|m| m == id) {
                    Some(group) => {
                        if let Some(key) = keys.get(group) {
                            app.toggle_menu(key);
                            opened = Some(group);
                        }
                    }
                    None => start = panels.iter().flat_map(|p| p.iter()).find(|c| c.id == id && state(app, c).enabled).map(|c| c.id),
                },
                ribbon::Action::Section { group } | ribbon::Action::Open { group } => {
                    if let Some(key) = keys.get(*group) {
                        app.toggle_menu(key);
                        opened = Some(*group);
                    }
                }
                ribbon::Action::Menu { .. } | ribbon::Action::Drop { .. } => {}
            }
        }
        for (group, anchor) in anchors {
            let (Some(entries), Some(key)) = (panels.get(group), keys.get(group)) else { continue };
            if let Some(id) = dropdown(app, ui, key, entries, anchor, opened == Some(group)) {
                start = Some(id);
            }
        }
    }
    start
}

/// Inside another Craft app that shows FieldCraft's ribbon in its own ribbon (craft-embed feature
/// `surfaces`, RFC 0005): the ribbon is drawn on its own, there, and FieldCraft's window shows no
/// cards: the host's workspace switcher and tabs choose what it shows. Returns false when the host
/// does not show it, and the window draws its cards as usual.
#[cfg(not(target_arch = "wasm32"))]
fn embedded_ribbon(app: &mut ModelApp, ui: &egui::Ui, labels: bool, t: &Tokens) -> bool {
    if !app.embedded {
        return false;
    }
    let ctx = ui.ctx().clone();
    let mut start = None;
    let shown = craft_embed::surfaces::show(&ctx, craft_embed::protocol::Role::Ribbon, |ui| {
        let r = ui.max_rect();
        ui.painter().rect_filled(r, 0.0, t.toolbar);
        start = ribbon_body(app, ui, r, labels, t, false);
    });
    if shown {
        app.shell.cards = Vec::new();
        app.toolbar_rects.clear();
        app.panel_rects.clear();
        if let Some(id) = start {
            app.ui.menu = None;
            let _ = app.start(id);
        }
    }
    shown
}

/// The command search's closed field (the kit's) at `rect`, opening the command palette when
/// clicked, from the next frame. While the search is open its own field is drawn over it
/// (`palette::popup`): the kit's one search editor, drawn once per frame.
fn search_field(app: &mut ModelApp, ui: &mut egui::Ui, rect: Rect, key: &str) {
    if app.ui.palette || !rect.is_positive() {
        return;
    }
    let geometry = kit::SearchFieldGeometry { height: rect.height(), radius: kit::CommandSearch::field_radius(0.0, false), progress: 0.0 };
    let mut field = ui.new_child(egui::UiBuilder::new().max_rect(rect).id_salt("fc_ribbon_search"));
    let mut empty = String::new();
    kit::CommandSearch::field(&mut field, &mut empty, false, false, false, geometry, Some(key), 0);
    let resp = ui.interact(rect, ui.scope_id().with("fc_ribbon_search_open"), egui::Sense::click());
    resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, "Search commands"));
    // Opened next frame (`ModelApp::logic`): this frame has drawn the field here already.
    if resp.backing_on_hover_text(format!("Search commands (S or {key})")).clicked() {
        app.search_opening = true;
        ui.ctx().request_repaint();
    }
}

/// The message ids of a workspace's line and tab list in the kit's workspace menu; their text is
/// FieldCraft's ([`Workspace::about`] and its tabs, `crate::theme`'s catalogue).
pub fn workspace_ids(w: Workspace) -> (&'static str, &'static str) {
    match w {
        Workspace::Mesh => ("workspace.mesh.about", "workspace.mesh.tabs"),
        Workspace::Model => ("workspace.model.about", "workspace.model.tabs"),
        Workspace::Results => ("workspace.results.about", "workspace.results.tabs"),
    }
}

/// The workspace switcher: the kit's switcher on its card `ws`, left of the ribbon's; it opens the
/// kit's workspace menu.
fn workspace_switcher(app: &mut ModelApp, ui: &mut egui::Ui, ws: Rect) {
    let floating = kit::Container::new(ui.ctx(), kit::Surface::Chrome).floating();
    let w = app.ui.workspace;
    let switcher = app_bar::Switcher {
        name: w.label(),
        caption: "Workspace",
        icon: w.icon(),
        tip: "Change workspace",
        open: app.ui.menu.as_deref() == Some("workspace"),
        floating,
        labels: true,
        folded: false,
        stage: false,
        accent: solidcraft_theme::Tokens::get().accent,
        handle_rect: "workspace_switcher",
        handle_target: "ribbon:workspace",
    };
    app.place("workspace_switcher", ws);
    let clicked = app_bar::switcher(ui, &switcher, ws).picked;
    if clicked {
        app.toggle_menu("workspace");
    }
    let current = app.ui.workspace;
    let out = open_menu(app, ui, "workspace", egui::Id::unique("fc_workspace_menu"), ws, clicked, || workspace_rows(current));
    if let Some(w) = out.and_then(|o| o.picked).and_then(|item| Workspace::ALL.into_iter().find(|w| w.label() == item.id)) {
        app.ui.select_workspace(w);
    }
}

/// Menu `key` while it is open: the kit's menu of `items` hanging from `anchor`, `opened` the
/// pass it opened. A pick, a click outside it or Escape closes it.
fn open_menu(
    app: &mut ModelApp,
    ui: &egui::Ui,
    key: &str,
    id: egui::Id,
    anchor: Rect,
    opened: bool,
    items: impl FnOnce() -> Vec<kit::Item>,
) -> Option<kit::MenuOutput> {
    if app.ui.menu.as_deref() != Some(key) {
        return None;
    }
    let out = kit::Menu::popup(ui.ctx(), id, kit::MenuAnchor::Rect(anchor), &items(), opened);
    if out.close || out.picked.is_some() {
        app.ui.menu = None;
    }
    Some(out)
}

/// The workspace menu's rows, as SolidCraft's: its heading, then each workspace as a large row
/// with its line and its tabs, the one you are in badged Current.
fn workspace_rows(current: Workspace) -> Vec<kit::Item> {
    let tr = solidcraft_ui_text::tr;
    let mut rows = vec![kit::Item::heading(tr("ui.ribbon_workspace"))];
    rows.extend(Workspace::ALL.into_iter().map(|w| {
        let (about, tabs) = workspace_ids(w);
        let mut item = kit::Item::action(w.label(), w.label(), w.icon()).alias(&format!("workspace:menu:{}", w.label()));
        if w == current {
            item.shortcut = "current".into();
        }
        item.detail(kit::ItemDetail {
            lines: vec![tr(about).to_string(), tr(tabs).to_string()],
            badge: (w == current).then(|| tr("ui.workspace_current").to_string()),
            ramp: None,
        })
    }));
    rows
}

/// One row of a panel's drop-down.
struct Row {
    id: &'static str,
    label: &'static str,
    /// A kit icon name ("" for none).
    icon: &'static str,
    /// The milestone of a coming-soon entry, where SolidCraft shows the shortcut.
    note: String,
    enabled: bool,
    /// Its hover text: what it does, or what its command is missing.
    tip: String,
    /// A catalogue entry (not one of its related commands).
    entry: bool,
}

/// The rows of a panel's drop-down: every entry with its related commands (edit, delete…) under
/// it without an icon, coming-soon entries greyed with their milestone.
fn rows(app: &ModelApp, entries: &'static [Capability]) -> Vec<Row> {
    let mut rows = Vec::new();
    for c in entries.iter().filter(|c| app.listed(c.id)) {
        let missing = app.unavailable(c.id);
        rows.push(Row {
            id: c.id,
            label: c.label,
            icon: c.id,
            note: c.milestone().map(|m| format!("soon · {m}")).unwrap_or_default(),
            enabled: c.command().is_some() && missing.is_none(),
            tip: Unavailable::tip(&c.tooltip(), missing.as_ref()),
            entry: true,
        });
        for id in c.more.iter().filter(|id| app.listed(id)) {
            let missing = app.unavailable(id);
            rows.push(Row {
                id,
                label: crate::command_label(id),
                icon: "",
                note: String::new(),
                enabled: missing.is_none(),
                tip: Unavailable::tip(crate::command_label(id), missing.as_ref()),
                entry: false,
            });
        }
    }
    rows
}

/// A drop-down row as the kit's menu item: its label, icon and note, its hover text, off when it
/// is not ready or its command misses something.
fn item(row: &Row) -> kit::Item {
    kit::Item { tip: Some(row.tip.clone()), ..kit::Item::action(row.id, row.label, row.icon).key(&row.note).on(row.enabled) }
}

/// The menu id of the drop-down `key`.
fn dropdown_id(key: &str) -> egui::Id {
    egui::Id::unique(("fc_panel_menu", key))
}

/// Panel `key`'s drop-down of its [`rows`], as SolidCraft's, hanging from `anchor` (its label or
/// collapsed button): the command of the row picked.
fn dropdown(app: &mut ModelApp, ui: &egui::Ui, key: &str, entries: &'static [Capability], anchor: Rect, opened: bool) -> Option<&'static str> {
    if app.ui.menu.as_deref() != Some(key) {
        return None;
    }
    let rows = rows(app, entries);
    let out = open_menu(app, ui, key, dropdown_id(key), anchor, opened, || rows.iter().map(item).collect())?;
    // The first pass measures the menu unseen: its geometry is not where it will be drawn.
    if !out.sizing {
        if let Some(rect) = out.rect {
            app.place("toolbar_dropdown", rect);
        }
        for (shown, response) in &out.rows {
            if let Some(row) = rows.iter().find(|r| r.entry && r.id == shown.id) {
                app.toolbar_rects.push((row.id, response.rect, Fit::Menu));
            }
        }
    }
    out.picked.and_then(|picked| rows.iter().find(|r| r.id == picked.id)).map(|r| r.id)
}

/// The toolbar as the control channel reports it: the workspaces and tabs, the current ones, the
/// panels' labels (screen points, last frame), the open menu, and every entry with its status
/// (`enabled`, and `unavailable`: what its command is missing, `Unavailable::to_json`) and where
/// it is: a button (`full`), a collapsed panel, the » menu, or its panel's drop-down
/// (`menu`, with the row's rect while the drop-down is open).
pub fn describe(app: &ModelApp) -> serde_json::Value {
    let rect = |r: &Rect| {
        if r.is_finite() && r.is_positive() { serde_json::json!([r.left(), r.top(), r.width(), r.height()]) } else { serde_json::Value::Null }
    };
    let entries: Vec<serde_json::Value> = catalogue::CATALOGUE
        .iter()
        .map(|c| {
            let shown = app.toolbar_rects.iter().rev().find(|(id, ..)| *id == c.id);
            let missing = app.unavailable(c.id);
            serde_json::json!({
                "id": c.id,
                "label": c.label,
                "tab": c.tab,
                "panel": c.panel,
                "command": c.command(),
                "more": c.more,
                "covers": c.covers,
                "coming_soon": c.milestone(),
                "enabled": c.command().is_some() && missing.is_none(),
                "unavailable": missing.map(|u| u.to_json()),
                "rect": shown.map(|(_, r, _)| rect(r)),
                "fit": shown.map(|(.., f)| f),
            })
        })
        .collect();
    let panels: Vec<serde_json::Value> = app.panel_rects.iter().map(|(k, r)| serde_json::json!({"menu": k, "rect": rect(r)})).collect();
    serde_json::json!({
        "workspace": app.ui.workspace,
        "workspaces": Workspace::ALL,
        "tab": app.ui.tab,
        "tabs": app.ui.workspace.tabs(),
        "menu": app.ui.menu,
        "panels": panels,
        "entries": entries,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Results ribbon lists the commands of the shown step's kind: a flow step's, without the solid ones; a linear
    /// static step's, without the flow ones.
    #[test]
    fn the_results_ribbon_lists_the_shown_steps_commands() {
        let mut app = ModelApp::new(crate::results::tests::solved_fv_channel([8, 4, 1]));
        app.ui.select_workspace(Workspace::Results);
        for id in ["results.deformed", "results.modes", "results.reactions", "results.linearize", "results.openfoam"] {
            assert!(!app.listed(id), "{id}");
        }
        for id in ["results.contour", "results.streamlines", "results.fluid.forces"] {
            assert!(app.listed(id), "{id}");
        }
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        app.run("results.deformed", serde_json::json!({"step": "Load"})).unwrap();
        app.ui.select_workspace(Workspace::Results);
        assert!(app.listed("results.deformed") && app.listed("results.reactions") && !app.listed("results.streamlines"));
    }

    #[test]
    fn panels_show_every_entry_up_to_the_longest_group_then_the_first_few() {
        for tab in Tab::ALL {
            for p in catalogue::panels(tab) {
                let b = buttons(p);
                let on_buttons: Vec<&Capability> = p.iter().filter(|c| !c.row_only).collect();
                let want = if on_buttons.len() <= MAX_BUTTONS { on_buttons.len() } else { SHOWN_WITH_MORE };
                assert_eq!(b.len(), want, "{tab:?} {}", p[0].panel);
                assert!(b.iter().zip(&on_buttons).all(|(c, e)| c.id == e.id), "catalogue order");
            }
        }
        assert_eq!(panel_key(Tab::Loads, "Loads"), "loads/Loads");
    }

    /// A coming-soon entry draws the empty master, art or not; a ready one its own icon.
    #[test]
    fn a_planned_entry_draws_no_icon() {
        for planned in ["results.vectors", "mesh.size.global"] {
            let c = catalogue::find(planned).unwrap();
            assert!(c.milestone().is_some(), "{planned} is planned");
            assert_eq!(icon_of(c), NO_ICON, "{planned}");
        }
        assert!(!crate::icons::SET.resolve(NO_ICON).placeholder, "the empty master exists");
        let ready = catalogue::find("mesh.size.growth").unwrap();
        assert_eq!(icon_of(ready), ready.id);
    }

    /// An icons-only ribbon still names its planned buttons, which have no icon.
    #[test]
    fn planned_buttons_keep_their_label_without_labels() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.ui.workspace_mode = crate::shell::WorkspaceMode::Mixed;
        app.ui.select_tab(Tab::Materials);
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let mut texts = Vec::new();
        for _ in 0..2 {
            texts = crate::components::test_support::texts(&crate::components::test_support::frame(&ctx, 1600.0, vec![], |ui| toolbar(&mut app, ui)));
        }
        let label = |id: &str| catalogue::find(id).map_or("", |c| c.button_label());
        assert!(texts.iter().any(|t| t == label("model.material.eos")), "{texts:?}");
        assert!(!texts.iter().any(|t| t == label("model.material.plasticity")), "ready buttons stay icons only: {texts:?}");
    }

    /// The Run group shows Solve and Check; the planned solvers are rows of its drop-down only.
    #[test]
    fn the_run_group_is_solve_and_check() {
        let run = catalogue::panels(Tab::Steps).find(|p| p.first().is_some_and(|c| c.panel == "Run")).unwrap_or_default();
        assert_eq!(buttons(run).iter().map(|c| c.id).collect::<Vec<_>>(), ["solve.run", "model.check"]);
        let app = ModelApp::new(fieldcraft_engine::Session::default());
        let rows: Vec<&str> = rows(&app, run).iter().filter(|r| r.entry).map(|r| r.id).collect();
        assert!(rows.contains(&"solve.blast") && rows.contains(&"solve.fsi"), "{rows:?}");
    }

    /// Every ribbon label shows whole on its button while the toolbar has room (A3-2).
    #[test]
    fn ribbon_labels_show_whole() {
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let mut cut = Vec::new();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let painter = ui.painter();
            for c in catalogue::CATALOGUE.iter() {
                if !label_whole(painter, c.button_label(), button_width(painter, c.button_label())) {
                    cut.push(c.button_label());
                }
            }
            assert!(!label_whole(painter, "Fluid Measurements", ribbon::BUTTON_MAX_WIDTH), "the kit's widest cuts it");
        });
        out.textures_delta.clear();
        assert!(cut.is_empty(), "cut labels: {cut:?}");
    }

    /// A panel's drop-down is the kit's menu hanging from the panel's label, a kit row for every
    /// entry, Down moving the kit's cursor to its first enabled row.
    #[test]
    fn a_drop_down_is_the_kits_menu_under_its_panel_label() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.ui.select_tab(Tab::Mesh);
        let key = panel_key(Tab::Mesh, "Mesh");
        app.ui.menu = Some(key.clone());
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let screen = Rect::from_min_size(pos2(0.0, 0.0), vec2(1400.0, 900.0));
        let run = |app: &mut ModelApp, events: Vec<egui::Event>| {
            let raw = egui::RawInput { screen_rect: Some(screen), events, ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| toolbar(app, ui));
            out.textures_delta.clear();
        };
        run(&mut app, Vec::new());
        run(&mut app, Vec::new());
        let menu = app.layout.get("toolbar_dropdown").copied().unwrap_or_else(|| panic!("drop-down not drawn"));
        let label = app.panel_rects.iter().find(|(k, _)| *k == key).map(|(_, r)| *r).unwrap_or_else(|| panic!("no Mesh label"));
        // Within the pixel the area is rounded to.
        assert!((menu.left_top() - label.left_bottom()).length() < 0.5, "menu {menu:?}, label {label:?}");
        let entries = catalogue::panels(Tab::Mesh).find(|p| p.first().is_some_and(|c| c.panel == "Mesh")).unwrap_or_default();
        let rows = rows(&app, entries);
        for c in entries.iter() {
            let row = app.toolbar_rects.iter().rev().find(|(id, _, f)| *id == c.id && *f == Fit::Menu).map(|(_, r, _)| *r);
            let item = rows.iter().find(|r| r.id == c.id).map(item).unwrap_or_else(|| panic!("{}: no row", c.id));
            // The kit's height for this row alone: its menu's height less the menu frame's margins.
            let height = kit::Menu::height(std::slice::from_ref(&item)) - kit::Menu::frame().total_margin().sum().y;
            assert!(row.is_some_and(|r| (r.height() - height).abs() < 0.5 && menu.contains_rect(r)), "{}: {row:?}, kit row {height}", c.id);
        }
        let first = rows.iter().position(|r| r.enabled).unwrap_or_else(|| panic!("no enabled row"));
        let down =
            egui::Event::Key { key: egui::Key::ArrowDown, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::default() };
        run(&mut app, vec![down]);
        run(&mut app, Vec::new());
        assert_eq!(kit::Menu::cursor(&ctx, dropdown_id(&key), 0), Some(first));
        assert_eq!(app.ui.menu.as_deref(), Some(key.as_str()));
    }

    /// The workspace switcher and the ribbon are SolidCraft's two cards (`ui_kit::Cards`): inset
    /// from the window's edges and from the app bar by the kit's shell gap, the switcher
    /// SolidCraft's width and the ribbon a gap right of it, both the ribbon's height. The band they
    /// take ends at the cards, so what is below starts a gap under them; the viewport runs under
    /// them, so they are recorded as the shell's cards.
    #[test]
    fn the_switcher_and_the_ribbon_are_inset_cards() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let labels = app.ui.workspace_mode.ribbon().unwrap_or(true);
        let ctx = egui::Context::default();
        crate::theme::apply(&ctx, true);
        let screen = Rect::from_min_size(pos2(0.0, 0.0), vec2(1400.0, 900.0));
        for _ in 0..2 {
            let raw = egui::RawInput { screen_rect: Some(screen), ..Default::default() };
            let mut out = ctx.run_ui(raw, |ui| toolbar(&mut app, ui));
            out.textures_delta.clear();
        }
        let at = |k: &str| app.layout.get(k).copied().unwrap_or_else(|| panic!("{k} not drawn"));
        let (band, ws, card) = (at("ribbon"), at("workspace_switcher"), at("ribbon:card"));
        let gap = kit::SHELL_GAP;
        let near = |a: f32, b: f32| (a - b).abs() < 0.5;
        assert!(near(band.top(), 0.0) && near(band.height(), height(labels)) && near(band.bottom(), card.bottom()), "{band:?} {card:?}");
        assert!(near(ws.left(), gap) && near(ws.top(), gap) && near(ws.width(), WORKSPACE_WIDTH), "{ws:?}");
        assert!(near(card.left(), ws.right() + gap) && near(card.top(), gap) && near(card.right(), screen.right() - gap), "{card:?}");
        assert!(near(card.height(), card_height(labels)) && near(ws.bottom(), card.bottom()), "{ws:?} {card:?}");
        assert_eq!(app.shell.cards, vec![ws, card], "the viewport keeps its overlays clear of both cards");
        // The command search ends the tab row, inside the ribbon card, as SolidCraft's.
        let search = at("ribbon:search");
        assert!(card.contains_rect(search) && search.bottom() <= card.top() + TABS_HEIGHT + 0.5, "{search:?} in {card:?}");
        assert!(card.right() - search.right() < 16.0, "at the row's end: {search:?} in {card:?}");
        let buttons: Vec<Rect> = app.toolbar_rects.iter().filter(|(.., f)| *f == Fit::Full).map(|(_, r, _)| *r).collect();
        assert!(!buttons.is_empty() && buttons.iter().all(|r| card.contains_rect(*r)), "{buttons:?} outside {card:?}");
    }

    /// A milestone badge keeps clear of its button's icon, even on the narrowest button (A3-15).
    #[test]
    fn badges_keep_off_the_icon() {
        // The kit centres the icon this far below the button's top.
        const ICON_CENTRE: f32 = 16.0;
        for width in [ribbon::BUTTON_MIN_WIDTH, 70.0, ribbon::BUTTON_MAX_WIDTH, 120.0] {
            let whole = Rect::from_min_size(pos2(100.0, 40.0), vec2(width, ribbon::BUTTON_HEIGHT));
            let icon = Rect::from_center_size(pos2(whole.center().x, whole.top() + ICON_CENTRE), vec2(ICON_SIDE, ICON_SIDE));
            let badge = badge_rect(whole, vec2(20.0, 12.0));
            assert!(!badge.intersects(icon), "{width}: badge {badge:?}, icon {icon:?}");
        }
    }
}
