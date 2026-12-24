//! The command search (S or Cmd/Ctrl+K), where commands are typed, as SolidCraft's.
//!
//! The search lists every catalogue entry and related command by name, id or tip; coming-soon
//! entries are listed greyed with their milestone, and commands missing what they need greyed
//! with what is missing. Enter starts the first that can run. A command typed with its parameters
//! (`mesh.node.add {"label": 1, "xyz": [0, 0, 0]}`) is offered to run as typed. Adapted from
//! SolidCraft's `crates/ui-egui/src/palette.rs` (MIT OR Apache-2.0), see ATTRIBUTION.md.

use egui::Rect;
use fieldcraft_engine::catalogue::{self, CATALOGUE};
use serde_json::Value;
use solidcraft_ui_kit::BackingTooltipExt as _;

use crate::ModelApp;

use solidcraft_ui_kit as kit;

/// Most results the search lists.
const MAX_RESULTS: usize = 60;
/// The longest query the search field takes, in characters.
const MAX_QUERY: usize = 4096;

/// Most labels one search finds (`elements 1-200000` is refused, not listed).
const MAX_FOUND: usize = 100_000;

/// Mesh items typed by number in the search: `3445`, `e 3445`, `elements 3445-3460, 3500`,
/// `n 12` (what a check or a reply names by its number).
#[derive(Clone, Debug, PartialEq)]
pub enum Find {
    Elements(Vec<u32>),
    Nodes(Vec<u32>),
}

impl Find {
    /// The search row's text.
    pub fn label(&self) -> String {
        let (one, many, labels) = match self {
            Find::Elements(l) => ("element", "elements", l),
            Find::Nodes(l) => ("node", "nodes", l),
        };
        let shown: Vec<u64> = labels.iter().map(|&l| u64::from(l)).collect();
        let noun = if labels.len() == 1 { one } else { many };
        format!("Show {noun} {}", crate::fields::format_labels(&shown))
    }
}

/// What a line typed in the search finds by number: a word naming elements or nodes (`e`,
/// `element(s)`, `n`, `node(s)`) before the numbers finds those; numbers alone find either,
/// elements first. Nothing when the line is not numbers.
pub fn find_query(line: &str) -> Vec<Find> {
    let line = line.trim();
    let first = line.split(|c: char| c.is_whitespace() || c.is_ascii_digit()).next().unwrap_or("").to_lowercase();
    let (kinds, rest): (&[bool], &str) = match first.as_str() {
        "" => (&[true, false], line),
        "e" | "el" | "elem" | "element" | "elements" => (&[true], line.get(first.len()..).unwrap_or("")),
        "n" | "node" | "nodes" => (&[false], line.get(first.len()..).unwrap_or("")),
        _ => return Vec::new(),
    };
    let Some(labels) = crate::fields::parse_labels(rest, MAX_FOUND) else { return Vec::new() };
    let Ok(mut labels) = labels.into_iter().map(u32::try_from).collect::<Result<Vec<u32>, _>>() else { return Vec::new() };
    // Each once, in overlapping ranges too: what is selected and counted.
    labels.sort_unstable();
    labels.dedup();
    if labels.is_empty() {
        return Vec::new();
    }
    kinds.iter().map(|&elements| if elements { Find::Elements(labels.clone()) } else { Find::Nodes(labels.clone()) }).collect()
}

/// Select and frame what `find` names, saying in the status what a hidden body has and what the
/// mesh does not have.
pub fn show_found(app: &mut ModelApp, find: &Find) {
    let model = &app.session.model;
    let (have, missing, what): (Vec<u32>, Vec<u32>, &str) = match find {
        Find::Elements(l) => {
            let (have, missing) = l.iter().partition(|&&e| model.element(e).is_some());
            (have, missing, "element")
        }
        Find::Nodes(l) => {
            let (have, missing) = l.iter().partition(|&&n| model.node(n).is_some());
            (have, missing, "node")
        }
    };
    let listed = |l: &[u32]| crate::fields::format_labels(&l.iter().map(|&x| u64::from(x)).collect::<Vec<_>>());
    if have.is_empty() {
        app.set_status(format!("the mesh has no {what} {}", listed(&missing)), true);
        return;
    }
    if app.external_drawn().is_some() {
        app.set_status("The view shows an imported result, not the model: hide it to find elements and nodes", true);
        return;
    }
    // What only a hidden body has, or a results plot leaves out (a grid solve's draws its cells),
    // is not drawn: it is named, not selected where nothing shows.
    let plot = app.plot();
    let (drawn, hidden): (Vec<u32>, Vec<u32>) = match find {
        Find::Elements(_) => {
            let hidden = app.session.hidden_elements();
            let model = &app.session.model;
            let plotted =
                |e: u32| plot.as_ref().is_none_or(|p| model.element(e).is_some_and(|e| e.nodes.iter().any(|n| p.node_position(*n).is_some())));
            have.iter().partition(|&&e| !hidden.contains(&e) && plotted(e))
        }
        Find::Nodes(_) => {
            let display = app.display();
            have.iter().partition(|&&n| plot.as_ref().map_or_else(|| display.node_position(n), |p| p.node_position(n)).is_some())
        }
    };
    let plural = |n: usize| if n == 1 { "" } else { "s" };
    let mut said = Vec::new();
    if !drawn.is_empty() {
        // Shown means seen: a mesh switched off comes back with what was asked for.
        app.ui.show_mesh = true;
        match find {
            Find::Elements(_) => app.show_elements(&drawn),
            Find::Nodes(_) => app.show_nodes(&drawn),
        }
        said.push(format!("Showing {} {what}{}", drawn.len(), plural(drawn.len())));
    }
    if !hidden.is_empty() {
        let whose = if plot.is_some() { "in a hidden body or not in the result shown" } else { "in a hidden body (show it in the browser)" };
        said.push(format!("{what}{} {} {whose}", plural(hidden.len()), listed(&hidden)));
    }
    if !missing.is_empty() {
        said.push(format!("the mesh has no {what} {}", listed(&missing)));
    }
    app.set_status(said.join("; "), !(hidden.is_empty() && missing.is_empty()));
}

/// One search result.
#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    /// What starting it starts: a catalogue entry or a command.
    pub id: &'static str,
    pub label: &'static str,
    /// Where it is on the toolbar: `Tab › Panel`.
    pub place: String,
    /// The icon (its catalogue entry's).
    pub icon: &'static str,
    /// The milestone that brings it, while it is coming soon.
    pub soon: Option<&'static str>,
}

/// Every entry and related command matching `query` (by label, id, panel or tip), best first:
/// labels starting with it, then ids starting with it, then the rest, ready before coming soon.
pub fn matches(query: &str) -> Vec<Hit> {
    let q = query.trim().to_lowercase();
    let mut hits: Vec<(u8, Hit)> = Vec::new();
    let rank = |label: &str, id: &str| -> u8 {
        if label.to_lowercase().starts_with(&q) {
            0
        } else if id.starts_with(&q) {
            1
        } else {
            2
        }
    };
    for c in CATALOGUE {
        let place = format!("{} › {}", c.tab.label(), c.panel);
        let text = format!("{} {} {} {}", c.label, c.id, c.panel, c.tip).to_lowercase();
        if q.is_empty() || text.contains(&q) {
            let soon = c.milestone();
            hits.push((
                rank(c.label, c.id) + if soon.is_some() { 3 } else { 0 },
                Hit { id: c.id, label: c.label, place: place.clone(), icon: c.id, soon },
            ));
        }
        for m in c.more.iter().chain(c.covers) {
            let label = crate::command_label(m);
            if q.is_empty() || format!("{label} {m}").to_lowercase().contains(&q) {
                hits.push((rank(label, m), Hit { id: m, label, place: place.clone(), icon: c.id, soon: None }));
            }
        }
    }
    hits.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.label.cmp(b.1.label)));
    hits.dedup_by(|a, b| a.1.id == b.1.id);
    hits.into_iter().map(|(_, h)| h).collect()
}

/// Run a typed line: `id {json}` runs the command with those parameters, `id` starts it, anything
/// else starts the best match.
pub fn submit(app: &mut ModelApp, line: &str) {
    app.with_origin(fieldcraft_engine::usage::Origin::Palette, |app| submit_line(app, line));
}

/// A line split into its first word and the rest (`id {json}`).
fn split_line(line: &str) -> (&str, &str) {
    let line = line.trim();
    match line.find(|c: char| c.is_whitespace() || c == '{') {
        Some(i) => (line.get(..i).unwrap_or(line), line.get(i..).unwrap_or("").trim()),
        None => (line, ""),
    }
}

fn is_command(id: &str) -> bool {
    fieldcraft_engine::find_command(id).is_some() || catalogue::find(id).is_some()
}

/// The command a line typed into the search names with its parameters (`id {json}`), which the
/// search offers to run as typed instead of searching for it.
pub fn typed_command(line: &str) -> Option<&str> {
    let (id, rest) = split_line(line);
    (is_command(id) && !rest.is_empty()).then_some(id)
}

fn submit_line(app: &mut ModelApp, line: &str) {
    let line = line.trim();
    if line.is_empty() {
        return;
    }
    let (id, rest) = split_line(line);
    if is_command(id) {
        if rest.is_empty() {
            let _ = app.start(id);
        } else {
            match serde_json::from_str::<Value>(rest) {
                Ok(p) => {
                    let _ = app.run(id, p);
                }
                Err(e) => app.set_status(format!("the parameters must be JSON: {e}"), true),
            }
        }
        return;
    }
    if let Some(find) = find_query(line).first() {
        show_found(app, find);
        return;
    }
    match matches(line).into_iter().find(|h| h.soon.is_none()) {
        Some(h) => {
            let _ = app.start(h.id);
        }
        None => app.set_status(format!("no command matches `{line}`"), true),
    }
}

/// Keep the search field and its results inside the viewport, even when a phone
/// or the on-screen keyboard leaves less room than the usual popup width.
fn field_rect(screen: Rect, field: Rect) -> Rect {
    let padding = solidcraft_theme::Tokens::get().space_8.min(screen.width().max(0.0) * 0.5);
    let left = screen.left() + padding;
    let width = kit::CommandSearch::width().min((screen.width() - 2.0 * padding).max(0.0));
    let x = (field.right() - width).clamp(left, (screen.right() - padding - width).max(left));
    Rect::from_min_size(egui::pos2(x, field.top()), egui::vec2(width, field.height()))
}

/// The command search: the kit's search field opened where the ribbon's closed field is, with
/// the kit's results sheet under it, as SolidCraft's command search opens.
pub fn popup(app: &mut ModelApp, ctx: &egui::Context) {
    if !app.ui.palette {
        return;
    }
    let mut picked: Option<&'static str> = None;
    let mut run_typed = false;
    let mut found: Option<Find> = None;
    let k = solidcraft_theme::Tokens::get();
    let width = kit::CommandSearch::width();
    // Opened over the ribbon's field, its right edge kept; centred near the top without one.
    let screen = ctx.content_rect();
    let field = app
        .layout
        .get("ribbon:search")
        .copied()
        .unwrap_or_else(|| Rect::from_center_size(egui::pos2(screen.center().x, 60.0), egui::vec2(width, 26.0)));
    let field_bounds = field_rect(screen, field);
    let width = field_bounds.width();
    let at = field_bounds.min;
    let key = crate::appbar::shortcut("K");
    // An anchored popup host over the ribbon's field.
    let host = kit::Container::new(ctx, kit::Surface::Popup);
    let shown = host.area(egui::Id::unique("fc_search")).order(egui::Order::Foreground).fixed_pos(at).show(ctx, |ui| {
        ui.set_width(width);
        ui.spacing_mut().item_spacing.y = 0.0;
        let geometry = kit::SearchFieldGeometry { height: field.height(), radius: kit::CommandSearch::field_radius(1.0, false), progress: 1.0 };
        kit::CommandSearch::field(ui, &mut app.palette_text, false, true, true, geometry, Some(&key), MAX_QUERY);
        // Enter while the search is open, as SolidCraft's search reads it: the field holds the focus
        // (it asks for it every frame), so its own lost-focus never reports the key.
        let entered = ui.input(|i| i.key_pressed(egui::Key::Enter));
        // Searched again only when the query changes.
        if app.search.as_ref().is_none_or(|(q, _)| *q != app.palette_text) {
            app.search = Some((app.palette_text.clone(), std::sync::Arc::new(matches(&app.palette_text))));
        }
        let list = app.search.as_ref().map(|(_, l)| l.clone()).unwrap_or_default();
        // `id {json}` typed here (say, typing began with no field focused) runs as typed.
        let typed = typed_command(&app.palette_text).is_some();
        let finds = if typed { Vec::new() } else { find_query(&app.palette_text) };
        if entered {
            if typed {
                run_typed = true;
            } else if let Some(f) = finds.first() {
                found = Some(f.clone());
            } else {
                picked = list.iter().find(|h| h.soon.is_none() && app.unavailable(h.id).is_none()).map(|h| h.id);
            }
        }
        ui.add_space(k.space_4);
        let query = app.palette_text.clone();
        kit::CommandSearch::sheet(ui, width, 1.0, typed, |ui| {
            egui::ScrollArea::vertical().id_salt("fc_search_results").max_height(360.0).auto_shrink([false, true]).show(ui, |ui| {
                if typed {
                    let text = format!("Run {}", query.trim());
                    let mut row = kit::MenuItem::new("search:run_typed", &text, "");
                    row.shortcut = "Enter";
                    row.highlighted = true;
                    if row.search_row(ui, "", "Runs the command with these parameters", None).clicked() {
                        run_typed = true;
                    }
                }
                for (i, f) in finds.iter().enumerate() {
                    let text = f.label();
                    let mut row = kit::MenuItem::new(if i == 0 { "search:find0" } else { "search:find1" }, &text, "");
                    row.highlighted = i == 0;
                    if i == 0 {
                        row.shortcut = "Enter";
                    }
                    if row.search_row(ui, "", "Selects them and zooms the view to them", None).clicked() {
                        found = Some(f.clone());
                    }
                }
                kit::CommandSearch::heading(ui, "search.commands", list.len().min(MAX_RESULTS));
                // Enter starts the first command that can run: lit as the keyboard's row.
                let first = if finds.is_empty() {
                    list.iter().take(MAX_RESULTS).position(|h| h.soon.is_none() && app.unavailable(h.id).is_none())
                } else {
                    None
                };
                for (i, h) in list.iter().take(MAX_RESULTS).enumerate() {
                    // Coming soon, or missing what its command needs: listed, greyed, with why.
                    let missing = app.unavailable(h.id);
                    let enabled = h.soon.is_none() && missing.is_none();
                    let path = match (h.soon, &missing) {
                        (Some(m), _) => format!("{} · soon ({m})", h.place),
                        (None, Some(u)) => u.missing.first().map_or_else(|| h.place.clone(), |m| format!("needs {}", m.0.what())),
                        (None, None) => h.place.clone(),
                    };
                    let mut row = kit::MenuItem::new(h.id, h.label, h.icon);
                    row.enabled = enabled;
                    row.highlighted = !typed && first == Some(i);
                    let tip = fieldcraft_engine::requirement::Unavailable::tip(h.label, missing.as_ref());
                    if row.search_row(ui, &query, &path, None).backing_on_hover_text(tip).clicked() {
                        picked = Some(h.id);
                    }
                }
                if list.is_empty() && !typed && finds.is_empty() {
                    kit::status_line(ui, &solidcraft_ui_text::format("search.no_match", &[("query", query.trim())]), kit::StatusTone::Dim);
                }
            });
        });
    });
    app.place("palette", shown.response.rect);
    let clicked_outside =
        ctx.input(|i| i.pointer.any_click() && i.pointer.interact_pos().is_some_and(|p| !shown.response.rect.contains(p) && !field.contains(p)));
    if let Some(f) = found {
        app.palette_text.clear();
        app.ui.palette = false;
        show_found(app, &f);
    } else if run_typed {
        let line = std::mem::take(&mut app.palette_text);
        app.ui.palette = false;
        submit(app, &line);
    } else if let Some(id) = picked {
        app.palette_text.clear();
        app.ui.palette = false;
        let _ = app.with_origin(fieldcraft_engine::usage::Origin::Palette, |app| app.start(id));
    } else if clicked_outside || ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
        app.ui.palette = false;
        app.palette_text.clear();
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_engine::Session;

    use super::*;

    #[test]
    fn search_fits_narrow_and_offset_viewports() {
        let field = Rect::from_min_size(egui::pos2(300.0, 50.0), egui::vec2(100.0, 30.0));
        for width in [0.0, 8.0, 204.0, 336.0, 400.0, 1200.0] {
            let screen = Rect::from_min_size(egui::pos2(25.0, 0.0), egui::vec2(width, 600.0));
            let popup = field_rect(screen, field);
            assert!(popup.left() >= screen.left() && popup.right() <= screen.right());
            assert_eq!(popup.top(), field.top());
        }
    }

    #[test]
    fn search_finds_entries_and_related_commands_ready_first() {
        let hits = matches("material");
        assert_eq!(hits.first().map(|h| h.id), Some("model.material.create"));
        assert!(hits.iter().any(|h| h.id == "model.material.delete"), "related commands are found");
        let soon = hits.iter().position(|h| h.soon.is_some()).unwrap();
        assert!(hits.iter().skip(soon).all(|h| h.soon.is_some()), "coming soon last");
        assert_eq!(matches("").len(), {
            let mut ids: Vec<&str> = CATALOGUE.iter().flat_map(|c| std::iter::once(c.id).chain(c.more.iter().chain(c.covers).copied())).collect();
            ids.sort();
            ids.dedup();
            ids.len()
        });
        assert!(matches("no such thing at all").is_empty());
    }

    #[test]
    fn a_typed_line_runs_ids_with_json_and_starts_names() {
        let mut app = ModelApp::new(Session::default());
        submit(&mut app, r#"mesh.node.add {"label": 4, "xyz": [1, 2, 3]}"#);
        assert!(app.session.model.node(4).is_some());
        submit(&mut app, "mesh.node.add");
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("mesh.node.add"));
        app.dialog = None;
        submit(&mut app, "material");
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("model.material.create"));
        submit(&mut app, "mesh.node.add {not json");
        assert!(app.status.as_ref().is_some_and(|s| s.error));
        submit(&mut app, "zzzz qqqq");
        assert!(app.status.as_ref().is_some_and(|s| s.error && s.text.contains("no command")));
    }

    /// Numbers typed in the search find elements or nodes: a word says which, numbers alone
    /// offer both, elements first; anything else is searched for as a command.
    #[test]
    fn the_search_finds_elements_and_nodes_by_number() {
        assert_eq!(find_query("3445"), vec![Find::Elements(vec![3445]), Find::Nodes(vec![3445])]);
        assert_eq!(find_query("e 3445-3447, 3500"), vec![Find::Elements(vec![3445, 3446, 3447, 3500])]);
        assert_eq!(find_query("elements3445"), vec![Find::Elements(vec![3445])]);
        assert_eq!(find_query(" Node 12 "), vec![Find::Nodes(vec![12])]);
        assert_eq!(find_query("n 1-10,5-15"), vec![Find::Nodes((1..=15).collect())], "each once");
        for not in ["", "e", "material", "e 0", "e 5-3", "e 1-200000", "e 1,2,1-18446744073709551615", "mesh.node.add", "n 99999999999"] {
            assert!(find_query(not).is_empty(), "{not}");
        }
        assert_eq!(Find::Elements(vec![1, 2, 3, 7]).label(), "Show elements 1-3, 7");
        assert_eq!(Find::Nodes(vec![12]).label(), "Show node 12");
        // Enter shows them: selected, and what the mesh lacks is said.
        let mut app = ModelApp::new(Session::default());
        for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0])] {
            app.session.execute("mesh.node.add", &serde_json::json!({"label": label, "xyz": xyz})).unwrap();
        }
        app.session.execute("mesh.element.add", &serde_json::json!({"label": 7, "kind": "tri3", "nodes": [1, 2, 3]})).unwrap();
        submit(&mut app, "e 7, 8");
        assert_eq!(app.pick.selection.items().iter().cloned().collect::<Vec<_>>(), vec![crate::selection::Item::Element(7)]);
        assert!(app.status.as_ref().is_some_and(|s| s.error && s.text.contains("no element 8")), "{:?}", app.status);
        submit(&mut app, "n 2");
        assert_eq!(app.pick.selection.items().iter().cloned().collect::<Vec<_>>(), vec![crate::selection::Item::Node(2)]);
        submit(&mut app, "e 99");
        assert!(app.status.as_ref().is_some_and(|s| s.error && s.text.contains("no element 99")));
        // A mesh switched off is shown again, but not for what it lacks.
        for (line, shown) in [("e 99", false), ("e 7", true)] {
            app.ui.show_mesh = false;
            submit(&mut app, line);
            assert_eq!(app.ui.show_mesh, shown, "{line}");
        }
    }

    /// A node found while a deformed step shows is framed where the plot draws it.
    #[test]
    fn the_search_frames_a_deformed_node_where_it_is_drawn() {
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        app.run("results.deformed", serde_json::json!({"scale": "auto"})).unwrap();
        app.ui.select_workspace(fieldcraft_engine::catalogue::Workspace::Results);
        let plot = app.plot().unwrap();
        let off = |p: fieldcraft_render::Vec3, at: [f64; 3]| (p.x - at[0]).hypot(p.y - at[1]).hypot(p.z - at[2]);
        let nodes = app.session.model.nodes().iter();
        let drawn = nodes.filter_map(|(l, n)| Some((*l, n.xyz, plot.node_position(*l)?)));
        let (label, place, at) = drawn.max_by(|x, y| off(x.2, x.1).total_cmp(&off(y.2, y.1))).unwrap();
        let by = off(at, place);
        assert!(by > 0.0);
        submit(&mut app, &format!("n {label}"));
        // The view turns about where the node is drawn, not about its place in the model.
        let t = app.cam.target;
        assert!(off(t, [at.x, at.y, at.z]) < 0.5 * by && off(t, place) > 0.5 * by, "{t:?} for a node drawn at {at:?}, {by} off {place:?}");
    }

    /// An imported result in the view covers the model: the search says so and leaves the view.
    #[test]
    fn the_search_does_not_claim_to_show_the_model_under_an_imported_result() {
        let mut app = ModelApp::new(crate::results::tests::solved_cantilever());
        let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/recipes/vtu-bending-strip/bending.pvd");
        app.run("results.import.vtu", serde_json::json!({"path": source})).unwrap();
        app.ui.select_workspace(fieldcraft_engine::catalogue::Workspace::Results);
        assert!(app.external_drawn().is_some());
        let label = *app.session.model.nodes().keys().next().unwrap();
        let before = app.cam;
        submit(&mut app, &format!("n {label}"));
        assert!(app.status.as_ref().is_some_and(|s| s.error && s.text.contains("imported result")), "{:?}", app.status);
        assert!(app.pick.selection.is_empty() && app.cam == before);
    }

    /// What only a hidden body has is not drawn: the search says so, and the selection stays.
    #[test]
    fn the_search_names_what_a_hidden_body_has() {
        let mut app = ModelApp::new(crate::results::tests::hanging_block());
        for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0]), (4, [0.0, 0.0, 1.0])] {
            app.session.execute("mesh.node.add", &serde_json::json!({"label": label, "xyz": xyz})).unwrap();
        }
        app.session.execute("mesh.element.add", &serde_json::json!({"label": 7, "kind": "tet4", "nodes": [1, 2, 3, 4]})).unwrap();
        app.run("mesh.tag", serde_json::json!({"geometry": {"body": "Block"}, "elements": [7]})).unwrap();
        submit(&mut app, "n 2");
        assert!(app.status.as_ref().is_some_and(|s| !s.error && s.text == "Showing 1 node"), "{:?}", app.status);
        app.run("view.hide", serde_json::json!({"items": [{"kind": "body", "name": "Block"}]})).unwrap();
        app.select([crate::selection::Item::Node(1)], crate::selection::Mode::Replace);
        for (line, named) in [("n 2, 3", "nodes 2, 3 in a hidden body"), ("e 7", "element 7 in a hidden body")] {
            submit(&mut app, line);
            assert!(app.status.as_ref().is_some_and(|s| s.error && s.text.contains(named) && !s.text.contains("Showing")), "{:?}", app.status);
            assert_eq!(app.pick.selection.items().iter().cloned().collect::<Vec<_>>(), vec![crate::selection::Item::Node(1)]);
        }
    }

    #[test]
    fn the_search_offers_to_run_a_typed_command() {
        assert_eq!(typed_command(r#"results.contour {"field":"von_mises"}"#), Some("results.contour"));
        assert_eq!(typed_command(r#"  mesh.node.add{"label": 1}"#), Some("mesh.node.add"));
        assert_eq!(typed_command("mesh.node.add"), None, "an id alone is searched for");
        assert_eq!(typed_command("material steel"), None);
    }

    /// Commands are typed in the search, as SolidCraft's: Enter runs a command typed with its
    /// parameters, and starts the first match for a name.
    #[test]
    fn enter_in_the_search_runs_a_typed_command_or_starts_the_first_match() {
        let enter = |app: &mut ModelApp, line: &str| {
            let ctx = egui::Context::default();
            app.ui.palette = true;
            app.palette_text = line.into();
            let key = egui::Event::Key { key: egui::Key::Enter, physical_key: None, pressed: true, repeat: false, modifiers: Default::default() };
            for events in [vec![], vec![], vec![key]] {
                let raw = egui::RawInput {
                    screen_rect: Some(Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))),
                    events,
                    ..Default::default()
                };
                let mut out = ctx.run_ui(raw, |ui| app.ui(ui));
                out.textures_delta.clear();
            }
        };
        let mut app = ModelApp::new(Session::default());
        enter(&mut app, r#"mesh.node.add {"label": 4, "xyz": [1, 2, 3]}"#);
        assert!(app.session.model.node(4).is_some() && !app.ui.palette);
        enter(&mut app, "material");
        assert_eq!(app.dialog.as_ref().map(|d| d.command), Some("model.material.create"));
    }
}
