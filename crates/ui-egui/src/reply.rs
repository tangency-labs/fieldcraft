//! What a command run from the UI answered, made readable: a one-line summary for the status bar
//! ([`summary`]) and, when the reply holds more than that line, the whole reply in the context
//! panel ([`show`]): Check Model as a list of its diagnostics with a way to each fix, the Step
//! Table as a grid of steps, S-parameters as a chart over frequency, any other reply as labelled rows and tables. Programmatic callers
//! (the control channel's `engine.execute`, MCP, scripts) still get the reply's JSON.

use egui::{RichText, vec2};
use serde::Deserialize as _;
use serde_json::{Map, Value};

use crate::browser::{self, Def};
use crate::describe::sig3;
use crate::results::{components, count, number, number_in, with_unit};
use crate::theme::Tokens;
use crate::{ModelApp, Tab};
use fieldcraft_engine::results::{Quantity, with_unit as titled};
use fieldcraft_model::DisplaySystem;
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

/// The reply shown in the context panel.
#[derive(Clone, Debug, PartialEq)]
pub struct Reply {
    pub command: String,
    pub label: String,
    pub params: Value,
    pub value: Value,
    pub can_rerun: bool,
}

/// The solvers whose reply is a step's summary ([`solve_summary`]).
const SOLVES: [&str; 8] =
    ["solve.static", GRID_SOLVE, "solve.nonlinear", "solve.heat", "solve.frequency", "solve.buckle", "solve.explicit", "solve.implicit_dynamic"];

/// The solve with no mesh. Its summary says where its peaks are, what it was solved on and, in
/// its warnings, what the solver did other than what was asked.
pub(crate) const GRID_SOLVE: &str = "solve.static.grid";

/// Commands whose reply never offers "Run again": clearing meshes fails on the bodies it just cleared.
pub const NO_RERUN: [&str; 1] = ["mesh.clear"];

/// Replies that only read the model, refreshed when it changes; any other reply closes then.
pub const LIVE: [&str; 5] = ["model.check", "model.activity", "geometry.defeature.propose", "results.sparameters", "results.requirements"];

/// The status line's text (after the command's label) is cut to this many characters.
const MAX_LINE: usize = 120;
/// Table rows shown before "… n more".
pub(crate) const MAX_ROWS: usize = 200;
/// Table columns shown at most.
const MAX_COLUMNS: usize = 8;
/// Nesting shown at most; deeper values are compact text.
const MAX_DEPTH: usize = 4;

/// The unit of `q` in `units`; `None` without a system or for a plain number.
fn unit(q: Quantity, units: Option<&DisplaySystem>) -> Option<String> {
    units.and_then(|d| fieldcraft_engine::results::unit_of(q, d))
}

/// One line saying what `command` answered, in `units`: the sentence its reply makes
/// ([`known`]), else where its details are. Never JSON, never its keys.
pub fn summary_in(command: &str, v: &Value, units: &DisplaySystem) -> String {
    known(command, v, units).unwrap_or_else(|| if is_rich(v) { "Details in the panel" } else { "Nothing to report" }.to_string())
}

/// [`summary_in`] in the default units.
pub fn summary(command: &str, v: &Value) -> String {
    summary_in(command, v, &DisplaySystem::default())
}

/// The sentence `command`'s reply makes: a file or history sentence, a command's own
/// ([`crate::message`]), the reply's `summary`, a solve's, a well-known query's, else the
/// sentence its well-known keys make. `None` when it says nothing well known.
pub fn known(command: &str, v: &Value, units: &DisplaySystem) -> Option<String> {
    if let Some(line) = sentence(command, v).or_else(|| crate::message::own(command, v)) {
        return Some(one_line(&line));
    }
    if let Some(s) = v.get("summary").and_then(Value::as_str) {
        return Some(one_line(s));
    }
    if SOLVES.contains(&command) {
        return Some(one_line(&solve_line(v, Some(units))));
    }
    let count = |key: &str| v.get(key).map_or(0, |x| x.as_array().map(Vec::len).or_else(|| x.as_object().map(Map::len)).unwrap_or(0));
    let line = match command {
        "model.check" => {
            let (e, w) = (v["errors"].as_u64().unwrap_or(0), v["warnings"].as_u64().unwrap_or(0));
            Some(if e + w == 0 { "ready to solve, no issues".to_string() } else { format!("{}, {}", plural(e, "error"), plural(w, "warning")) })
        }
        "model.activity" => Some(format!(
            "{}, {}, {}",
            plural(count("steps") as u64, "step"),
            plural(count("boundary_conditions") as u64, "boundary condition"),
            plural(count("loads") as u64, "load")
        )),
        "geometry.features" => {
            let bodies = v["bodies"].as_array().map(Vec::as_slice).unwrap_or_default();
            let n: usize = bodies.iter().map(|b| b["features"].as_array().map_or(0, Vec::len)).sum();
            Some(format!(
                "{} building {}",
                plural(n as u64, "feature"),
                if bodies.len() == 1 { "1 body".to_string() } else { format!("{} bodies", bodies.len()) }
            ))
        }
        "geometry.bodies" => v.as_array().map(Vec::len).map(|n| match n {
            0 => "no bodies (open a design first)".to_string(),
            1 => "1 body".to_string(),
            n => format!("{n} bodies"),
        }),
        "model.info" => {
            let elements: u64 = v["elements"].as_object().into_iter().flatten().filter_map(|(_, n)| n.as_u64()).sum();
            Some(format!(
                "{}, {}, units {}",
                plural(v["nodes"].as_u64().unwrap_or(0), "node"),
                plural(elements, "element"),
                v["display_units"].as_str().unwrap_or("—")
            ))
        }
        "model.mass" => {
            let expected = v["expected"]["relative_difference"].as_f64().map(|d| match v["expected"]["agrees"].as_bool() {
                Some(true) => ", as expected".to_string(),
                _ => format!(", {} from the expected mass", percent(d)),
            });
            let missing = if v["complete"] == false { ", not complete" } else { "" };
            amount(&v["mass"], Quantity::Mass, units).map(|m| format!("mass {m}{missing}{}", expected.unwrap_or_default()))
        }
        "interaction.contact.find" => {
            Some(format!("{} among {}", plural(count("touching") as u64, "touching pair"), plural(v["parts"].as_u64().unwrap_or(0), "part")))
        }
        "geometry.open" => crate::message::opened(v).map(|held| match import_headline(&import_notes(v)) {
            Some(h) => format!("{held}; {}", h.trim_end_matches(" (details in the panel)")),
            None => held,
        }),
        "results.requirements" => {
            let n = |key: &str| v["summary"][key].as_u64().unwrap_or(0);
            Some(format!("{} met, {} not met, {} not evaluated", n("met"), n("not_met"), n("not_evaluated")))
        }
        "results.reactions" => serde_json::from_value::<Vec<f64>>(v["total"]["force"].clone())
            .ok()
            .map(|f| format!("total reaction force ({})", with_unit(components(&f, 0.0), unit(Quantity::Force, Some(units)).as_deref()))),
        _ => None,
    };
    line.or_else(|| crate::message::general(v, units)).map(|l| one_line(&l))
}

/// The line a command run from the window leaves, in `units`: what it shows now, else the
/// sentence its reply makes, else the definition it added, changed or deleted, then its
/// warnings; a reply that says none of these points to the `panel` its details open in, or says
/// the command is done.
pub fn line(command: &str, label: &str, params: &Value, v: &Value, units: &DisplaySystem, panel: bool) -> String {
    let line = displayed(command, params, v, units)
        .or_else(|| known(command, v, units))
        .or_else(|| definition(command, params))
        .unwrap_or_else(|| if panel { "Details in the panel".to_string() } else { format!("{label} done") });
    match crate::message::warnings(v) {
        Some(w) if !line.contains(&w) => one_line(&format!("{line} — {w}")),
        _ => line,
    }
}

/// The sentence a file or history command finishes with, in place of its reply's fields: "Saved
/// box.fc (with results)", "Wrote box.k (LS-DYNA, mm-t-s-N-MPa)", "Undid Octree Hex
/// Mesh". `None` for other commands.
pub fn sentence(command: &str, v: &Value) -> Option<String> {
    let file = || v.get("path").and_then(Value::as_str).map(crate::files::file_name);
    match command {
        "file.save" | "file.save_as" => {
            let results = v["contents"].as_array().into_iter().flatten().filter_map(Value::as_str).any(|c| c.starts_with("the results of"));
            Some(format!("Saved {}{}", file()?, if results { " (with results)" } else { "" }))
        }
        "deck.write" => {
            let format = v["format"].as_str()?;
            let entry = fieldcraft_engine::catalogue::find(&format!("deck.write.{format}"));
            let name = entry.map_or(format, |c| c.label.trim_end_matches(" Deck"));
            let units = v["units"].as_str().map(|u| format!(", {u}")).unwrap_or_default();
            Some(format!("Wrote {} ({name}{units})", file()?))
        }
        "results.fluid.forces" => forces_sentence(v),
        "edit.undo" => v["undone"].as_str().map(|c| format!("Undid {}", crate::command_label(c))),
        "edit.redo" => v["redone"].as_str().map(|c| format!("Redid {}", crate::command_label(c))),
        "edit.journal.step" => v["command"].as_str().map(|c| format!("Updated {}", crate::command_label(c))),
        _ => None,
    }
}

/// `results.fluid.forces`' sentence: the start time of the average in the reply's time unit, the rule it came from and
/// the walls averaged.
fn forces_sentence(v: &Value) -> Option<String> {
    let from = v.get("from").and_then(Value::as_f64)?;
    let unit = v.pointer("/units/time").and_then(Value::as_str);
    let rule = match v.get("from_rule").and_then(Value::as_str) {
        Some("start-up ramp") => " (after the start-up ramp)",
        _ => "",
    };
    let walls = v["walls"].as_array().map_or(0, Vec::len);
    let plural = if walls == 1 { "" } else { "s" };
    Some(format!("Forces averaged from t = {}{rule} on {walls} wall{plural}", with_unit(number(from), unit)))
}

/// What the results display shows after `command`, written for the person rather than from the
/// command's label: "Showing Load deformed ×2", "Mode 2: 1637 Hz", "Solved Load". `None` for
/// commands that change no display.
fn displayed(command: &str, params: &Value, v: &Value, units: &DisplaySystem) -> Option<String> {
    let view = v.get("view").filter(|x| x.is_object());
    let step = view.and_then(|x| x["step"].as_str()).unwrap_or("the step");
    match command {
        "results.deformed" if view.is_some_and(|x| x["deformed"] == false) => Some(format!("Showing {step} undeformed")),
        "results.deformed" => {
            let scale = view.and_then(|x| x["scale"].as_f64()).map(|f| format!(" ×{}", crate::describe::quantity(f))).unwrap_or_default();
            Some(format!("Showing {step} deformed{scale}"))
        }
        "results.contour" => Some(match v.pointer("/contour/label").and_then(Value::as_str) {
            Some(field) => format!("Showing {field} on {step}"),
            None => format!("Contours off on {step}"),
        }),
        "results.modes" => {
            let mode = view.and_then(|x| x["mode"].as_u64()).unwrap_or(1);
            let hz = v
                .get("modes")
                .and_then(Value::as_array)
                .and_then(|m| m.iter().find(|m| m["mode"].as_u64() == Some(mode)))
                .and_then(|m| m["frequency"].as_f64());
            Some(match hz {
                Some(hz) => {
                    format!("Mode {mode}: {}", frequency_in(hz, Some(units)))
                }
                None => format!("Showing mode {mode} of {step}"),
            })
        }
        "results.animate" => Some(if view.is_some_and(|x| x["animate"] == true) { "Animating" } else { "Animation stopped" }.to_string()),
        "results.frame" => Some(match view.and_then(|x| x["frame"].as_u64()) {
            Some(f) => format!("Showing {step} frame {f}"),
            None => format!("Showing {step}, last frame"),
        }),
        "results.slice" => Some(match (v["slice"]["axis"].as_str(), v["slice"]["position"].as_f64()) {
            (Some(axis), Some(at)) => {
                let field = v.pointer("/contour/label").and_then(Value::as_str).unwrap_or("The flow");
                format!("{field} on a slice at {axis} = {}", crate::describe::quantity(at))
            }
            _ if v["slice"]["normal"].is_array() => {
                let field = v.pointer("/contour/label").and_then(Value::as_str).unwrap_or("The flow");
                format!("{field} on a tilted slice")
            }
            _ => format!("Slice off on {step}"),
        }),
        "results.surface" => Some(if v["surface"] == true { "Obstacles coloured by the flow" } else { "Obstacles in their own colours" }.to_string()),
        "results.streamlines" => Some(match v.pointer("/traced/streamlines").and_then(Value::as_u64) {
            Some(n) => format!("Traced {}", plural(n, "streamline")),
            None => "Streamlines off".to_string(),
        }),
        "results.view.save" => match (v["vorticity_range"].as_f64(), v["bound"].as_f64()) {
            (Some(multiple), Some(bound)) => {
                let unit = v.pointer("/units/strain_rate").and_then(Value::as_str).unwrap_or("1/s");
                let q = crate::describe::quantity;
                Some(format!("Saved ±{} U/D = ±{} {unit} into {}", q(multiple), q(bound), v["step"].as_str().unwrap_or(step)))
            }
            _ => None,
        },
        "results.clear" => Some("Back to the model".to_string()),
        "results.xy" => {
            let points = v.get("points").and_then(Value::as_u64).unwrap_or(0);
            let what = v.pointer("/y/label").and_then(Value::as_str).unwrap_or("the series");
            Some(format!("Plotted {what}: {}", plural(points, "point")))
        }
        "file.sample" => {
            let label = v.get("sample").and_then(Value::as_str).and_then(fieldcraft_engine::sample::find).map(|s| s.label);
            label.map(|l| format!("Opened the {l} sample"))
        }
        "solve.run" => v.get("steps").and_then(Value::as_array).map(|s| format!("Solved {}", plural(s.len() as u64, "step"))),
        "edit.undo" | "edit.redo" | "edit.journal.step" => sentence(command, v),
        c if c.starts_with("solve.") => Some(format!("Solved {step}", step = params["step"].as_str().unwrap_or("the step"))),
        _ => None,
    }
}

/// A definition added, changed or deleted, by its kind and name: "Added load Push".
fn definition(command: &str, params: &Value) -> Option<String> {
    let name = params.get("name").and_then(Value::as_str)?;
    let (kind, verb) = Def::ALL
        .into_iter()
        .find_map(|kind| ["create", "edit", "delete"].into_iter().find(|verb| kind.command(verb) == command).map(|verb| (kind, verb)))?;
    let did = match verb {
        "create" => "Added",
        "edit" => "Changed",
        _ => "Deleted",
    };
    Some(format!("{did} {} {name}", kind.label().to_lowercase()))
}

/// Whether the reply says more than its summary line, so it is worth the panel.
pub fn is_rich(v: &Value) -> bool {
    match v {
        Value::Object(m) => m.iter().any(|(k, x)| k != "summary" && !x.is_null()),
        Value::Array(a) => !a.is_empty(),
        _ => false,
    }
}

fn plural(n: u64, word: &str) -> String {
    if n == 1 { format!("1 {word}") } else { format!("{n} {word}s") }
}

/// `s` on one line of at most [`MAX_LINE`] characters.
fn one_line(s: &str) -> String {
    let s = s.split_whitespace().collect::<Vec<_>>().join(" ");
    crate::elide::words(&s, MAX_LINE).into_owned()
}

/// What a click in the panel asks for, done after drawing.
enum Act {
    Select(Def, String),
    Start(&'static str),
    Tab(Tab),
    Rerun,
    /// Pick a design entity in the viewport (a body, face or edge from the Bodies list).
    Pick(fieldcraft_model::GeometryRef),
    /// Open or close a Feature Graph row's details: (body, feature id).
    Open((String, u64)),
    /// Select these faces in the viewport (a Feature Graph row's).
    Faces(Vec<crate::selection::Item>),
    /// Select elements in the viewport and frame them (Mesh Quality's worst and invalid ones).
    Elements(Vec<u32>),
    /// Open Relax Nodes round an element (Mesh Quality's worst).
    Relax(u32),
    /// Switch a feature on (kept in the mesh) or off (defeatured by the named defeature).
    Defeature {
        name: String,
        feature: u64,
        on: bool,
    },
    /// Defeature the proposed features with the named defeature.
    Propose {
        name: String,
        features: Vec<u64>,
    },
    /// Show where a requirement's value is: its step, its field and the node.
    Governing {
        requirement: String,
        step: String,
        node: u32,
        frame: Option<u64>,
    },
    /// Switch a linear static step to a small-sliding, one-increment nonlinear static step.
    MakeStepNonlinear(String),
}

/// The reply's section of the context panel.
pub fn show(app: &mut ModelApp, ui: &mut egui::Ui, t: &Tokens) {
    let Some(reply) = app.reply.clone() else { return };
    let mut acts = Vec::new();
    // One form: the kit's buttons and rows, the rows sharing one label column sized to the
    // longest key.
    kit::scope(ui, |ui| {
        ui.add_space(4.0);
        if reply.can_rerun
            && kit::button(ui, "Run again", kit::Button::Normal)
                .backing_on_hover_text(format!("{} again, with the same parameters", reply.label))
                .clicked()
        {
            acts.push(Act::Rerun);
        }
        ui.add_space(4.0);
        kit::status_line(ui, &summary_in(&reply.command, &reply.value, app.session.units()), kit::StatusTone::Dim);
        ui.add_space(4.0);
        let units = Some(app.session.units());
        match reply.command.as_str() {
            "deck.read" => {
                kit::status_line(ui, &deck_read_notice(&reply.value), kit::StatusTone::Dim);
                value(ui, t, egui::Id::unique("fc_deck_read"), &reply.value, 0);
            }
            "model.check" => diagnostics(app, ui, &reply.value, &mut acts),
            // A reopened model's design brings the same notes as opening the design.
            "geometry.open" | "file.open" => import_panel(ui, t, &reply.value),
            c if SOLVES.contains(&c) => {
                // Only a solve on a grid names faces.
                let words = if c == GRID_SOLVE { app.face_words() } else { std::sync::Arc::default() };
                let face = |body: &str, face: &str| words.get(&(body.to_string(), face.to_string())).cloned().unwrap_or_else(|| face.to_string());
                solve_summary(ui, t, &reply.value, units, &face);
            }
            "model.activity" => activity(ui, t, &reply.value),
            "model.mass" => mass_summary(ui, t, &reply.value, app.session.units()),
            "results.requirements" => requirements(ui, t, &reply.value, &mut acts),
            "geometry.bodies" => bodies(ui, t, &reply.value, app.session.units(), &mut acts),
            "mesh.quality" => quality(ui, t, &reply.value, app.session.units(), &mut acts),
            "mesh.check.duplicates" => duplicates(ui, t, &reply.value),
            "results.sparameters" => crate::sparameters::show(ui, t, &reply.value, app.session.units()),
            "model.fluid_region.check" => fluid_check(ui, t, &reply.value),
            "geometry.defeature.propose" => defeature_list(ui, t, &reply.value, app.session.units(), &mut acts),
            "geometry.features" => {
                let hovered = feature_graph(ui, t, &reply.value, &app.features_open, &mut acts);
                app.set_feature_hover(hovered);
            }
            _ => value(ui, t, egui::Id::unique("fc_reply"), &reply.value, 0),
        }
    });
    for a in acts {
        match a {
            // A row's Show selects what it names and the report stays open with its other rows.
            Act::Select(kind, name) => crate::context::mark_selected(app, Some((kind, name))),
            Act::Start(id) => {
                let _ = app.start(id);
            }
            Act::Tab(tab) => app.ui.select_tab(tab),
            Act::Rerun if reply.command == "deck.read" => {
                app.open_form("deck.read", reply.params.clone());
                app.submit_dialog();
            }
            // Opening a model again asks about unsaved changes, as any open does; opening a CAD
            // file again runs in the background, with the parameters it was opened with.
            Act::Rerun if reply.command == "file.open" => {
                if let Some(path) = reply.params["path"].as_str() {
                    app.open_model(path);
                }
            }
            Act::Rerun if reply.command == "model.mass" => app.run_or_start("model.mass", reply.params.clone()),
            Act::Rerun if reply.command == "geometry.open" => {
                if let Err(e) = app.start_job("geometry.open", reply.params.clone()) {
                    app.set_status(e, true);
                }
            }
            Act::Rerun => {
                let _ = app.run(&reply.command, reply.params.clone());
            }
            Act::Pick(g) => app.select([crate::selection::Item::Geometry(g)], crate::selection::Mode::Replace),
            Act::Open(key) => {
                if !app.features_open.remove(&key) {
                    app.features_open.insert(key);
                }
            }
            Act::Faces(items) => app.select(items, crate::selection::Mode::Replace),
            Act::Elements(labels) => app.show_elements(&labels),
            Act::Relax(element) => {
                app.show_elements(&[element]);
                app.open_form("mesh.node.relax", serde_json::json!({"around_element": element}));
            }
            Act::Defeature { name, feature, on } => {
                let mut features = defeatured(app, &name);
                features.retain(|f| *f != feature);
                if !on {
                    features.push(feature);
                }
                let _ = set_defeature(app, &name, features);
            }
            Act::Propose { name, features } => {
                let mut all = defeatured(app, &name);
                for f in features {
                    if !all.contains(&f) {
                        all.push(f);
                    }
                }
                let _ = set_defeature(app, &name, all);
            }
            Act::Governing { requirement, step, node, frame } => show_governing(app, &requirement, &step, node, frame),
            Act::MakeStepNonlinear(step) => {
                let _ = app.make_step_nonlinear(&step);
            }
        }
    }
}

/// One of a CAD file's import notes (`geometry.open`'s `import_notes`), as the app shows it.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ImportNote {
    pub text: String,
    /// Something may be missing or wrong: look before meshing (else handled, nothing to do).
    pub check: bool,
    /// The reader's own lines behind it.
    pub details: Vec<String>,
}

/// The import notes of a reply (none when it has none).
pub(crate) fn import_notes(v: &Value) -> Vec<ImportNote> {
    let strings = |x: &Value| x.as_array().into_iter().flatten().filter_map(Value::as_str).map(str::to_string).collect::<Vec<_>>();
    v.get("import_notes")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|n| {
            Some(ImportNote { text: n.get("text")?.as_str()?.to_string(), check: n["level"] == "check", details: strings(&n["details"]) })
        })
        .collect()
}

/// What the status line says of a CAD file's import notes: how many, and whether any needs a
/// look. `None` without notes.
pub(crate) fn import_headline(notes: &[ImportNote]) -> Option<String> {
    if notes.is_empty() {
        return None;
    }
    let all = plural(notes.len() as u64, "note");
    let check = notes.iter().filter(|n| n.check).count();
    Some(if check == 0 {
        format!("{all} on the file, nothing to act on (details in the panel)")
    } else {
        format!("{all} on the file, {check} to check before meshing (details in the panel)")
    })
}

/// A CAD file's import notes: each in plain words, marked to check or handled, then the reader's
/// own lines, folded.
fn import_panel(ui: &mut egui::Ui, t: &Tokens, v: &Value) {
    let notes = import_notes(v);
    for (i, n) in notes.iter().enumerate() {
        let status = if n.check { kit::CheckStatus::Warning } else { kit::CheckStatus::Ok };
        kit::check_status_line(ui, &format!("fc_import_note:{i}"), &n.text, status);
        ui.add_space(4.0);
    }
    // Warnings of the open that are not import notes (a changed linked file, a stale name).
    for (i, text) in crate::message::other_warnings(v).into_iter().enumerate() {
        kit::check_status_line(ui, &format!("fc_import_warning:{i}"), text, kit::CheckStatus::Warning);
        ui.add_space(4.0);
    }
    let lines: Vec<&str> = notes.iter().flat_map(|n| n.details.iter().map(String::as_str)).collect();
    if !lines.is_empty() {
        kit::section_count(ui, "fc_import_reader", "What the file reader said", false, Some(lines.len()), |ui| {
            for (i, line) in lines.iter().enumerate() {
                kit::text(ui, line, kit::Text::Note(&format!("fc_import_reader:{i}")));
            }
        });
    }
    // The rest of the reply (design errors, renamed and stale names) as any reply's.
    let rest: serde_json::Map<String, Value> = v
        .as_object()
        .into_iter()
        .flatten()
        .filter(|(k, x)| {
            !matches!(k.as_str(), "import_notes" | "warnings" | "name" | "bodies" | "model" | "related")
                && !x.is_null()
                && x.as_array().is_none_or(|a| !a.is_empty())
                && x.as_object().is_none_or(|o| o.values().any(|y| y.as_array().is_none_or(|a| !a.is_empty())))
        })
        .map(|(k, x)| (k.clone(), x.clone()))
        .collect();
    if !rest.is_empty() {
        value(ui, t, egui::Id::unique("fc_import_rest"), &Value::Object(rest), 1);
    }
}

fn deck_read_notice(reply: &Value) -> String {
    let steps = reply.get("steps").and_then(Value::as_u64).unwrap_or(0);
    if steps == 0 {
        "Model data only. Analysis history was not imported; review unread keywords and warnings before solving.".into()
    } else {
        format!(
            "Model data and {steps} analysis {} imported; review unread keywords and warnings before solving.",
            if steps == 1 { "step" } else { "steps" }
        )
    }
}

/// The features the defeature `name` takes out (none when the model has no such defeature).
fn defeatured(app: &ModelApp, name: &str) -> Vec<u64> {
    app.session.model.defeatures().iter().find(|d| d.name == name).map(|d| d.features.clone()).unwrap_or_default()
}

/// Give the defeature `name` these features (none: delete it).
fn set_defeature(app: &mut ModelApp, name: &str, features: Vec<u64>) -> Result<Value, String> {
    match features.is_empty() {
        true if defeatured(app, name).is_empty() => Ok(Value::Null),
        true => app.run("geometry.defeature.delete", serde_json::json!({"name": name})),
        false => app.run("geometry.defeature", serde_json::json!({"name": name, "features": features})),
    }
}

/// Propose Defeaturing: each candidate with a switch (on: in the mesh; off: defeatured), its
/// kind, size and the defeature that takes it out, and a button that defeatures the proposal.
/// The symbol of geometry quantity `q` in `units` (a reply's numbers are in them).
fn geometry_unit(units: &DisplaySystem, q: fieldcraft_model::units::Quantity) -> &str {
    units.symbol(q)
}

fn defeature_list(ui: &mut egui::Ui, t: &Tokens, v: &Value, units: &DisplaySystem, acts: &mut Vec<Act>) {
    use fieldcraft_model::units::Quantity as Q;
    let name = v["name"].as_str().unwrap_or("Defeature").to_string();
    let body = v["body"].as_str().unwrap_or_default();
    let candidates = v["candidates"].as_array().map(Vec::as_slice).unwrap_or_default();
    let proposal: Vec<u64> = v["proposal"].as_array().into_iter().flatten().filter_map(Value::as_u64).collect();
    let pending: Vec<u64> = candidates.iter().filter(|c| c["proposed"] == true && c["suppressed"] != true).filter_map(|c| c["id"].as_u64()).collect();
    if !proposal.is_empty() {
        let button = kit::button(ui, format!("Defeature the {} proposed", pending.len()), kit::Button::Enabled(!pending.is_empty()));
        if button.backing_on_hover_text(format!("Take them out with defeature {name}")).clicked() {
            acts.push(Act::Propose { name: name.clone(), features: pending });
        }
        ui.add_space(4.0);
    }
    let columns = [
        kit::Column::new("In mesh", 0.0).min_content_width(kit::row_height()),
        kit::Column::new("Feature", 2.0).flex(),
        kit::Column::new("Kind", 1.0).flex(),
        kit::Column::new("Size", 1.0).flex(),
    ];
    kit::table_custom(ui, "fc_defeature", &columns, "", |ui, table| {
        table.headers(ui, |_, _| false);
        for c in candidates.iter().take(MAX_ENTITIES) {
            let Some(id) = c["id"].as_u64() else { continue };
            table.row(ui, &format!("F{id}"), false, |row| {
                let mut on = c["suppressed"] != true;
                let by = c["by"].as_str().unwrap_or(&name).to_string();
                let hover = if on { format!("Switch off: defeature {name} takes it out") } else { format!("Switch on: defeature {by} keeps it") };
                row.cell(|ui| {
                    if kit::checkbox(ui, "", &mut on).backing_on_hover_text(hover).changed() {
                        acts.push(Act::Defeature { name: if on { by } else { name.clone() }, feature: id, on });
                    }
                });
                // A proposed feature says so in words, not only in a colour.
                let proposed = if c["proposed"] == true { " · proposed" } else { "" };
                let label = format!("F{id} {}{proposed}", c["name"].as_str().unwrap_or_default());
                row.cell(|ui| match c["faces"].as_array().and_then(|f| f.first()).and_then(Value::as_str).filter(|_| on) {
                    Some(face) => {
                        if kit::text_button(ui, &label, true).backing_on_hover_text("Pick its face in the viewport").clicked() {
                            let entity = fieldcraft_model::Entity::Face(face.to_string());
                            acts.push(Act::Pick(fieldcraft_model::GeometryRef { body: body.to_string(), entity }));
                        }
                    }
                    None => {
                        kit::text(ui, &label, kit::Text::Cell);
                    }
                });
                let method = match c["method"].as_str() {
                    Some("virtual") => " (virtual)",
                    _ => "",
                };
                row.cell(|ui| kit::text(ui, &format!("{}{method}", c["category"].as_str().unwrap_or_default()), kit::Text::Cell));
                let size = format!("{} {}", crate::describe::quantity(sig3(c["size"].as_f64().unwrap_or(0.0))), geometry_unit(units, Q::Length));
                row.cell(|ui| kit::text(ui, &size, kit::Text::Cell));
            });
        }
    });
    more_than(ui, t, candidates.len(), MAX_ENTITIES);
}

/// The faces of `body` named `faces`, as selection items.
fn face_items(body: &str, faces: &[String]) -> Vec<crate::selection::Item> {
    faces
        .iter()
        .take(MAX_ENTITIES)
        .filter_map(|f| fieldcraft_model::GeometryRef::new(body, fieldcraft_model::Entity::Face(f.clone())).ok())
        .map(crate::selection::Item::Geometry)
        .collect()
}

/// The Feature Graph: per body, its timeline's features in order, each with its glyph, name and
/// what it does in words; a click selects the faces it made and opens its details. Returns the
/// faces of the row under the pointer, to highlight.
fn feature_graph(
    ui: &mut egui::Ui,
    t: &Tokens,
    v: &Value,
    opened: &std::collections::BTreeSet<(String, u64)>,
    acts: &mut Vec<Act>,
) -> Vec<crate::selection::Item> {
    use crate::feature_graph::{describe, paint_glyph};
    let mut hovered = Vec::new();
    let radius = solidcraft_theme::Tokens::get().radius_sm;
    let bodies = v["bodies"].as_array().map(Vec::as_slice).unwrap_or_default();
    for (bi, b) in bodies.iter().enumerate() {
        let body = b["body"].as_str().unwrap_or_default();
        let nodes = b["features"].as_array().map(Vec::as_slice).unwrap_or_default();
        kit::section_count(ui, ("fc_features_body", bi), body, true, Some(nodes.len()), |ui| {
            for (fi, node) in nodes.iter().take(MAX_ENTITIES).enumerate() {
                let f = describe(node, v["units"]["length"].as_str().unwrap_or_default());
                let id = ui.scope_id().with(("fc_feature", bi, fi));
                let key = (body.to_string(), f.id);
                let open = opened.contains(&key);
                let bg = ui.painter().add(egui::Shape::Noop);
                let inner = egui::Frame::NONE.inner_margin(egui::Margin::symmetric(4, 4)).show(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.horizontal_top(|ui| {
                        let (rect, _) = ui.allocate_exact_size(vec2(18.0, 18.0), egui::Sense::hover());
                        let accent = if f.error.is_some() { t.error } else { t.accent };
                        paint_glyph(ui.painter(), rect, f.kind, t.icon, accent);
                        ui.vertical(|ui| {
                            ui.horizontal(|ui| {
                                ui.add(egui::Label::new(RichText::new(&f.name).strong().color(t.text)).truncate());
                                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                    ui.label(RichText::new(format!("F{}", f.id)).small().color(t.text_dim));
                                });
                            });
                            ui.add(egui::Label::new(RichText::new(&f.summary).color(t.text)).wrap());
                            if let Some(e) = &f.error {
                                ui.add(egui::Label::new(RichText::new(e).color(t.error)).wrap());
                            }
                            if open {
                                ui.add_space(2.0);
                                ui.spacing_mut().item_spacing.y = 0.0;
                                ui.spacing_mut().interact_size.y = 0.0;
                                for (k, val) in &f.details {
                                    ui.horizontal_wrapped(|ui| {
                                        ui.spacing_mut().item_spacing.x = 6.0;
                                        ui.label(RichText::new(k).small().color(t.text_dim));
                                        ui.label(RichText::new(val).small());
                                    });
                                }
                            }
                        });
                    });
                });
                let rect = inner.response.rect;
                let resp = ui.interact(rect, id.with("row"), egui::Sense::click());
                let hover_text = if f.faces.is_empty() { "Show its details" } else { "Select the faces it made; show its details" };
                let resp = resp.backing_on_hover_text(hover_text);
                if resp.hovered() {
                    ui.painter().set(bg, egui::Shape::rect_filled(rect, radius, t.hover));
                    hovered = face_items(body, &f.faces);
                } else if open {
                    ui.painter().set(bg, egui::Shape::rect_filled(rect, radius, t.subheading_bg));
                }
                if resp.clicked() {
                    acts.push(Act::Open(key));
                    if !f.faces.is_empty() {
                        acts.push(Act::Faces(face_items(body, &f.faces)));
                    }
                }
            }
            more_than(ui, t, nodes.len(), MAX_ENTITIES);
        });
    }
    hovered
}

/// The definition a diagnostic's subject names (``section `web` ``), when the model has it.
fn subject_definition(app: &ModelApp, subject: &str) -> Option<(Def, String)> {
    let (kind, rest) = subject.split_once(" `")?;
    let name = rest.strip_suffix('`')?;
    let kind: Def = serde_json::from_value(Value::String(kind.replace(' ', "_"))).ok()?;
    browser::definition(&app.session.model, kind, name).map(|_| (kind, name.to_string()))
}

/// Where a whole-model diagnostic is fixed: a button's text, tooltip and what it does.
fn model_fix(message: &str) -> Option<(&'static str, Act)> {
    if message.contains("mesh has no elements") {
        Some(("Mesh…", Act::Tab(Tab::Mesh)))
    } else if message.contains("no unit system") {
        Some(("Units…", Act::Start("model.units")))
    } else if message.contains("no analysis step") {
        Some(("Step…", Act::Start("model.step.create")))
    } else if message.contains("have no section") {
        Some(("Section…", Act::Start("model.section.create")))
    } else {
        None
    }
}

/// Whether a `model.check` diagnostic is about contact in a linear static step.
fn is_contact_linear_step_diagnostic(message: &str) -> bool {
    message.contains(fieldcraft_model::check::CONTACT_LINEAR_STEP_HINT)
}

/// Check Model: each diagnostic with its severity, the item it is about and its message, and a
/// button to where it is fixed.
fn diagnostics(app: &ModelApp, ui: &mut egui::Ui, v: &Value, acts: &mut Vec<Act>) {
    let list = v["diagnostics"].as_array().map(Vec::as_slice).unwrap_or_default();
    if list.is_empty() {
        kit::check_status_line(ui, "fc_check:ready", "The model is ready to solve.", kit::CheckStatus::Ok);
        return;
    }
    for (i, d) in list.iter().enumerate() {
        let error = d["severity"] == "error";
        let subject = d["subject"].as_str().unwrap_or_default();
        let message = d["message"].as_str().unwrap_or_default();
        let (status, tip) = if error { (kit::CheckStatus::Error, "Error: blocks solving") } else { (kit::CheckStatus::Warning, "Warning") };
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Min), |ui| {
            let def = subject_definition(app, subject);
            if let Some((kind, name)) = &def {
                if kit::button(ui, "Show", kit::Button::Small).backing_on_hover_text(format!("Select {subject} to see and edit it")).clicked() {
                    acts.push(Act::Select(*kind, name.clone()));
                }
            } else if subject == "model"
                && let Some((text, act)) = model_fix(message)
            {
                if kit::button(ui, text, kit::Button::Small).clicked() {
                    acts.push(act);
                }
                // The message lists a few of them: Show selects and frames them all.
                if message.contains("have no section")
                    && kit::button(ui, "Show", kit::Button::Small).backing_on_hover_text("Select and frame every element without a section").clicked()
                {
                    let mut l = app.session.model.unsectioned_elements();
                    l.truncate(MAX_SELECT);
                    acts.push(Act::Elements(l));
                }
            }
            ui.with_layout(egui::Layout::top_down(egui::Align::Min), |ui| {
                kit::check_status_line(ui, &format!("fc_check:{i}"), subject, status).backing_on_hover_text(tip);
                kit::text(ui, message, kit::Text::Report("fc_check:message", false));
                if let Some((Def::Step, step_name)) = &def
                    && is_contact_linear_step_diagnostic(message)
                    && app.session.model.step(step_name).is_some_and(|s| matches!(s.procedure, fieldcraft_model::Procedure::Static {}))
                {
                    ui.add_space(4.0);
                    if kit::button(ui, format!("Switch `{step_name}` to nonlinear static"), kit::Button::Normal)
                        .backing_on_hover_text("Change this step's procedure to nonlinear static (small sliding, one increment)")
                        .clicked()
                    {
                        acts.push(Act::MakeStepNonlinear(step_name.clone()));
                    }
                }
            });
        });
        if i + 1 < list.len() {
            kit::divider(ui, &format!("fc_check:{i}"));
        }
    }
}

/// Faces or edges listed under a body at most.
const MAX_ENTITIES: usize = 500;

/// Geometry › Bodies: one entry per body, its name first, then volume, area, face and edge counts
/// and its size; a click on the name picks the body, and its faces and edges unfold, by
/// persistent name (edges with their lengths), each picked by a click: the names the seed and set
/// forms ask for. Design geometry is in millimetres.
/// Mesh Quality's metrics: key, label, and whether a low value is the bad end.
const METRICS: [(&str, &str, bool); 4] = [
    ("scaled_jacobian", "Scaled Jacobian", true),
    ("jacobian_ratio", "Jacobian ratio", true),
    ("shape", "Shape", true),
    ("edge_ratio", "Edge ratio", false),
];

/// Elements a Select button selects at most.
const MAX_SELECT: usize = 10_000;

/// `mesh.quality`'s count rows, then the mesh's volume (a surface mesh's area) in the display
/// units, as the Bodies panel writes them: key, text and whether it is an error.
fn quality_rows(v: &Value, units: &DisplaySystem) -> Vec<(&'static str, String, bool)> {
    use fieldcraft_model::units::Quantity as Q;
    let n = |k: &str| v.get(k).and_then(Value::as_u64).unwrap_or(0);
    let (invalid, undetermined) =
        (v.pointer("/invalid/count").and_then(Value::as_u64).unwrap_or(0), v.pointer("/undetermined/count").and_then(Value::as_u64).unwrap_or(0));
    let mut rows = vec![("Elements", count(n("measured")), false), ("Valid", count(n("valid")), false), ("Invalid", count(invalid), invalid > 0)];
    if undetermined > 0 {
        rows.push(("Undetermined", count(undetermined), false));
    }
    let measure = |x: f64, q: Q| format!("{} {}", crate::describe::quantity(sig3(x)), units.symbol(q));
    if let Some(vol) = v.get("volume").and_then(Value::as_f64).filter(|x| *x > 0.0) {
        rows.push(("Volume", measure(vol, Q::Volume), false));
    }
    // A surface mesh's area; a solid mesh has none to show.
    if let Some(area) = v.get("area").and_then(Value::as_f64).filter(|x| *x > 0.0) {
        rows.push(("Area", measure(area, Q::Area), false));
    }
    rows
}

/// `mesh.quality`'s reply: the counts, then each metric's range, histogram and worst element (a
/// click selects and frames it), buttons selecting the invalid and undetermined elements, and
/// Relax around worst element (#398).
fn quality(ui: &mut egui::Ui, t: &Tokens, v: &Value, units: &DisplaySystem, acts: &mut Vec<Act>) {
    let labels = |k: &str| -> Vec<u32> {
        v.pointer(&format!("/{k}/labels"))
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
            .filter_map(|l| l.as_u64()?.try_into().ok())
            .take(MAX_SELECT)
            .collect()
    };
    for (k, text, error) in quality_rows(v, units) {
        kit::row(ui, k, |ui| kit::text(ui, &text, kit::Text::Value("fc_quality_counts", error)));
    }
    for (key, what) in [("invalid", "invalid"), ("undetermined", "undetermined")] {
        let l = labels(key);
        if !l.is_empty()
            && kit::button(ui, format!("Select the {} {what} elements", count(l.len() as u64)), kit::Button::Normal)
                .backing_on_hover_text("Select and frame them in the viewport")
                .clicked()
        {
            acts.push(Act::Elements(l));
        }
    }
    if let Some(worst) = v.pointer("/metrics/scaled_jacobian/worst").and_then(Value::as_u64).and_then(|w| u32::try_from(w).ok())
        && kit::button(ui, "Relax around worst element", kit::Button::Normal)
            .backing_on_hover_text("Open Relax Nodes with its sphere round the element of smallest scaled Jacobian; preview, then OK")
            .clicked()
    {
        acts.push(Act::Relax(worst));
    }
    for (key, label, low_bad) in METRICS {
        let Some(m) = v.pointer(&format!("/metrics/{key}")).filter(|m| m.is_object()) else { continue };
        let f = |k: &str| m.get(k).and_then(Value::as_f64);
        ui.add_space(6.0);
        kit::text(ui, label, kit::Text::Heading("fc_quality_metric"));
        let range = format!(
            "min {} · mean {} · max {}",
            f("min").map_or("—".into(), number),
            f("mean").map_or("—".into(), number),
            f("max").map_or("—".into(), number)
        );
        kit::status_line(ui, &range, kit::StatusTone::Dim);
        let counts: Vec<u64> = m.pointer("/histogram/counts").and_then(Value::as_array).into_iter().flatten().filter_map(Value::as_u64).collect();
        let range: Vec<f64> = m.pointer("/histogram/range").and_then(Value::as_array).into_iter().flatten().filter_map(Value::as_f64).collect();
        if let ([lo, hi], false) = (range.as_slice(), counts.is_empty()) {
            histogram(ui, t, &counts, (*lo, *hi), low_bad);
        }
        if let Some(worst) = m.get("worst").and_then(Value::as_u64).and_then(|w| u32::try_from(w).ok()) {
            let value = if low_bad { f("min") } else { f("max") };
            let text = format!("Worst: element {worst}{}", value.map(|x| format!(" ({})", number(x))).unwrap_or_default());
            if kit::text_button(ui, &text, true).backing_on_hover_text("Select and frame it in the viewport").clicked() {
                acts.push(Act::Elements(vec![worst]));
            }
        }
    }
    if let Some(skipped) = v.get("skipped").and_then(Value::as_object).filter(|s| !s.is_empty()) {
        ui.add_space(6.0);
        let text: Vec<String> =
            skipped.iter().map(|(k, n)| format!("{k}: {}", n.as_u64().map_or_else(|| crate::context::value_text(n), count))).collect();
        kit::status_line(ui, &format!("Not measured: {}", text.join(", ")), kit::StatusTone::Dim);
    }
}

/// A check row's tone, from its status.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tone {
    Ok,
    Warn,
    Error,
}

/// One check row as shown: its label, its value with the unit of its quantity, its tone and its note.
#[derive(Clone, Debug, PartialEq)]
pub struct CheckLine {
    pub label: String,
    pub value: String,
    pub tone: Tone,
    pub note: String,
}

/// The quantity a check's dimensional value (its key in `values`) is shown in.
fn check_quantity(key: &str) -> Option<&'static str> {
    use fieldcraft_model::units::Quantity as Q;
    Some(match key {
        "cell_volume_min" | "cell_volume_max" => Q::Volume.name(),
        "depth" => Q::Length.name(),
        "max_non_orthogonality" => Q::Angle.name(),
        "sound_speed" => Q::Velocity.name(),
        "time_step" | "ramp" | "end_time" => Q::Time.name(),
        _ => return None,
    })
}

/// `model.fluid_region.check`'s rows as shown: errors first, then warnings, then the rest, each group in the reply's order.
pub fn check_lines(v: &Value) -> Vec<CheckLine> {
    let mut lines: Vec<CheckLine> = v
        .get("rows")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|r| {
            let label = r.get("label")?.as_str()?.to_string();
            let tone = match r.get("status")?.as_str()? {
                "ok" => Tone::Ok,
                "warn" => Tone::Warn,
                _ => Tone::Error,
            };
            let value = match (r.get("value").and_then(Value::as_f64), r.get("of").and_then(Value::as_str)) {
                (Some(x), _) => number(x),
                (None, Some(key)) => {
                    let unit = check_quantity(key).and_then(|q| v.pointer(&format!("/units/{q}"))).and_then(Value::as_str);
                    v.pointer(&format!("/values/{key}")).and_then(Value::as_f64).map_or_else(String::new, |x| with_unit(number(x), unit))
                }
                _ => String::new(),
            };
            let note = r.get("note").and_then(Value::as_str).unwrap_or_default().to_string();
            Some(CheckLine { label, value, tone, note })
        })
        .collect();
    lines.sort_by_key(|l| match l.tone {
        Tone::Error => 0,
        Tone::Warn => 1,
        Tone::Ok => 2,
    });
    lines
}

fn tone_color(t: &Tokens, tone: Tone) -> egui::Color32 {
    match tone {
        Tone::Ok => t.ok,
        Tone::Warn => t.warm,
        Tone::Error => t.error,
    }
}

/// `model.fluid_region.check`'s reply: a row per check, its value in its tone, its note on hover; errors first.
fn fluid_check(ui: &mut egui::Ui, t: &Tokens, v: &Value) {
    for line in check_lines(v) {
        kit::row(ui, &line.label, |ui| {
            let response = ui.add(egui::Label::new(RichText::new(&line.value).color(tone_color(t, line.tone))));
            if line.note.is_empty() { response } else { response.on_hover_text(&line.note) }
        });
    }
}

/// A histogram of `counts` over `range`, its bars shaded from the bad end (warm) to the good
/// one (accent); the range's ends under it.
fn histogram(ui: &mut egui::Ui, t: &Tokens, counts: &[u64], range: (f64, f64), low_bad: bool) {
    let width = ui.available_width().clamp(120.0, 320.0);
    let (rect, resp) = ui.allocate_exact_size(vec2(width, 48.0), egui::Sense::hover());
    let p = ui.painter_at(rect);
    p.rect_filled(rect, solidcraft_theme::Tokens::get().radius_sm, t.panel_header);
    let top = counts.iter().copied().max().unwrap_or(0).max(1) as f32;
    let w = rect.width() / counts.len() as f32;
    let bins = counts.len().max(1) as f32;
    for (i, c) in counts.iter().enumerate() {
        let h = (*c as f32 / top).sqrt() * (rect.height() - 2.0);
        let x = rect.left() + i as f32 * w;
        let good = if low_bad { (i as f32 + 0.5) / bins } else { 1.0 - (i as f32 + 0.5) / bins };
        let color = if good < 0.3 { t.warm } else { t.accent };
        if *c > 0 {
            p.rect_filled(
                egui::Rect::from_min_max(egui::pos2(x + 1.0, rect.bottom() - h.max(1.0)), egui::pos2(x + w - 1.0, rect.bottom())),
                0.0,
                color,
            );
        }
    }
    let step = (range.1 - range.0) / bins as f64;
    resp.backing_on_hover_ui(|ui| {
        for (i, c) in counts.iter().enumerate() {
            let a = range.0 + step * i as f64;
            ui.label(format!("{} – {}: {}", number(a), number(a + step), count(*c)));
        }
    });
    ui.horizontal(|ui| {
        ui.label(RichText::new(number(range.0)).small().color(t.text_dim));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| ui.label(RichText::new(number(range.1)).small().color(t.text_dim)));
    });
}

fn bodies(ui: &mut egui::Ui, t: &Tokens, v: &Value, units: &DisplaySystem, acts: &mut Vec<Act>) {
    use fieldcraft_model::units::Quantity as Q;
    let (length, area, volume) = (geometry_unit(units, Q::Length), geometry_unit(units, Q::Area), geometry_unit(units, Q::Volume));
    let q = crate::describe::quantity;
    let pick = |body: &str, entity: fieldcraft_model::Entity| fieldcraft_model::GeometryRef { body: body.to_string(), entity };
    for (i, b) in v.as_array().into_iter().flatten().enumerate() {
        let name = b["name"].as_str().unwrap_or_default();
        let faces = b["faces"].as_array().map(Vec::as_slice).unwrap_or_default();
        let edges = b["edges"].as_array().map(Vec::as_slice).unwrap_or_default();
        let corner = |k: usize| -> Option<[f64; 3]> { serde_json::from_value(b["bbox"][k].clone()).ok() };
        let size = corner(0)
            .zip(corner(1))
            .map(|(lo, hi)| format!("{} × {} × {} {length}", q(sig3(hi[0] - lo[0])), q(sig3(hi[1] - lo[1])), q(sig3(hi[2] - lo[2]))));
        let id = egui::Id::unique(("fc_reply_body", i));
        if kit::text_button(ui, name, true).backing_on_hover_text("Pick this body in the viewport").clicked() {
            acts.push(Act::Pick(pick(name, fieldcraft_model::Entity::Body)));
        }
        let row = |ui: &mut egui::Ui, k: &str, text: String| {
            kit::row(ui, k, |ui| kit::text(ui, &text, kit::Text::Cell));
        };
        if let Some(v) = b["volume"].as_f64() {
            row(ui, "Volume", format!("{} {volume}", q(sig3(v))));
        }
        if let Some(a) = b["area"].as_f64() {
            row(ui, "Area", format!("{} {area}", q(sig3(a))));
        }
        row(ui, "Faces, edges", format!("{}, {}", faces.len(), edges.len()));
        if let Some(size) = size {
            row(ui, "Size", size);
        }
        body_list(ui, t, id.with("faces"), "Faces", faces, &|f| (f["name"].as_str().unwrap_or_default().to_string(), None), name, length, acts);
        body_list(
            ui,
            t,
            id.with("edges"),
            "Edges",
            edges,
            &|e| (e["name"].as_str().unwrap_or_default().to_string(), e["length"].as_f64()),
            name,
            length,
            acts,
        );
        kit::divider(ui, &format!("fc_reply_body_{i}"));
    }
}

/// A body's faces or edges, folded: each name picks it in the viewport (edges with their length).
#[allow(clippy::too_many_arguments)]
fn body_list(
    ui: &mut egui::Ui,
    t: &Tokens,
    id: egui::Id,
    title: &str,
    items: &[Value],
    read: &dyn Fn(&Value) -> (String, Option<f64>),
    body: &str,
    length_unit: &str,
    acts: &mut Vec<Act>,
) {
    if items.is_empty() {
        return;
    }
    kit::section_count(ui, id, title, false, Some(items.len()), |ui| {
        for item in items.iter().take(MAX_ENTITIES) {
            let (name, length) = read(item);
            ui.horizontal(|ui| {
                if kit::text_button(ui, &name, true).backing_on_hover_text("Pick it in the viewport").clicked() {
                    let entity =
                        if title == "Edges" { fieldcraft_model::Entity::Edge(name.clone()) } else { fieldcraft_model::Entity::Face(name.clone()) };
                    acts.push(Act::Pick(fieldcraft_model::GeometryRef { body: body.to_string(), entity }));
                }
                if let Some(l) = length {
                    ui.label(RichText::new(format!("{} {length_unit}", crate::describe::quantity(sig3(l)))).color(t.text_dim));
                }
            });
        }
        more_than(ui, t, items.len(), MAX_ENTITIES);
    });
}

fn more_than(ui: &mut egui::Ui, t: &Tokens, n: usize, max: usize) {
    if n > max {
        ui.label(RichText::new(format!("… {} more", n - max)).small().color(t.text_dim));
    }
}

/// The Step Table: each boundary condition and load against the steps, ticked where active.
fn activity(ui: &mut egui::Ui, t: &Tokens, v: &Value) {
    let steps: Vec<&str> = v["steps"].as_array().into_iter().flatten().filter_map(|s| s["name"].as_str()).collect();
    if steps.is_empty() {
        ui.label(RichText::new("No analysis steps yet: Steps › Step creates one.").color(t.text_dim));
        return;
    }
    let procedures: Vec<&str> = v["steps"].as_array().into_iter().flatten().map(|s| s["procedure"].as_str().unwrap_or_default()).collect();
    let columns: Vec<kit::Column<'_>> =
        std::iter::once(kit::Column::new("", 2.0).flex()).chain(steps.iter().map(|s| kit::Column::new(s, 1.0).flex())).collect();
    kit::table_custom(ui, "fc_reply_activity", &columns, "", |ui, table| {
        table.headers(ui, |ui, i| {
            let Some((step, procedure)) = i.checked_sub(1).and_then(|i| steps.get(i).zip(procedures.get(i))) else { return false };
            kit::text(ui, step, kit::Text::NameCell(true)).backing_on_hover_text(*procedure);
            true
        });
        for (key, kind) in [("boundary_conditions", "BC"), ("loads", "Load")] {
            for (name, active) in v[key].as_object().into_iter().flatten() {
                table.row(ui, &format!("{key}:{name}"), false, |row| {
                    row.cell(|ui| kit::text(ui, name, kit::Text::NameCell(false)).backing_on_hover_text(kind));
                    for s in &steps {
                        let on = active.as_array().is_some_and(|a| a.iter().any(|x| x == *s));
                        row.cell(|ui| {
                            if on {
                                kit::check_status_line(ui, &format!("fc_reply_activity:{name}:{s}"), "Active", kit::CheckStatus::Ok);
                            } else {
                                kit::text(ui, "—", kit::Text::Cell).backing_on_hover_text("Not active in this step");
                            }
                        });
                    }
                });
            }
        }
    });
}

/// The rows of `results.requirements` in the order they need a look: those not met, the largest
/// shortfall first, those not evaluated, then those met, the smallest margin first.
fn requirement_rows(v: &Value) -> Vec<&Value> {
    let mut rows: Vec<&Value> = v["rows"].as_array().into_iter().flatten().collect();
    let place = |r: &Value| match r["status"].as_str() {
        Some("not_met") => 0,
        Some("met") => 2,
        _ => 1,
    };
    // Without a margin: a limit of 0 not met comes first, a value on the safe side last.
    let margin = |r: &Value| r["margin"].as_f64().unwrap_or(if place(r) == 0 { f64::NEG_INFINITY } else { f64::INFINITY });
    rows.sort_by(|a, b| place(a).cmp(&place(b)).then(margin(a).total_cmp(&margin(b))));
    rows
}

/// A margin as a signed percentage: `+12.5 %`, 0 % exactly met.
fn margin_text(r: &Value) -> String {
    r["margin"].as_f64().map_or_else(
        || "∞".into(),
        |m| {
            let shown = crate::describe::quantity(sig3(100.0 * m));
            // A no-break space: the sign stays with its number.
            if m > 0.0 { format!("+{shown}\u{a0}%") } else { format!("{shown}\u{a0}%") }
        },
    )
}

/// The requirements against the solved steps, an entry each as Check Model lists its findings: the
/// requirement, its step and margin, then what was reached against the limit, or why there is no
/// answer; Show goes to where the value is.
fn requirements(ui: &mut egui::Ui, t: &Tokens, v: &Value, acts: &mut Vec<Act>) {
    let rows = requirement_rows(v);
    for (i, r) in rows.iter().take(MAX_ROWS).enumerate() {
        let name = r["requirement"].as_str().unwrap_or_default().to_string();
        let step = r["step"].as_str().map(str::to_string);
        let (status, tip) = match r["status"].as_str() {
            Some("met") => (kit::CheckStatus::Ok, "Met"),
            Some("not_met") => (kit::CheckStatus::Error, "Not met"),
            _ => (kit::CheckStatus::Warning, "Not evaluated"),
        };
        // How a stress was averaged, which a limit check has to say.
        let tip = r["averaged"].as_str().map_or_else(|| tip.to_string(), |how| format!("{tip}: {how}"));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Min), |ui| {
            if let (Some(step), Some(node)) = (&step, r["node"].as_u64().and_then(|n| u32::try_from(n).ok()))
                && kit::button(ui, "Show", kit::Button::Small).backing_on_hover_text(format!("Show node {node}, where the value is")).clicked()
            {
                acts.push(Act::Governing { requirement: name.clone(), step: step.clone(), node, frame: r["frame"].as_u64() });
            }
            ui.with_layout(egui::Layout::top_down(egui::Align::Min), |ui| {
                let title = step.as_ref().map_or_else(|| name.clone(), |step| format!("{name} · {step}"));
                kit::check_status_line(ui, &format!("fc_requirement:{i}"), &title, status).backing_on_hover_text(tip);
                kit::text(ui, &requirement_line(r), kit::Text::Report("fc_requirement:line", false));
            });
        });
        if i + 1 < rows.len() {
            kit::divider(ui, &format!("fc_requirement:{i}"));
        }
    }
    more(ui, t, rows.len());
    ui.add_space(4.0);
    if kit::button(ui, "New requirement", kit::Button::Normal).clicked() {
        acts.push(Act::Start("model.requirement.create"));
    }
}

/// What a requirement's row says under its name: `151 MPa, at most 200 MPa with factor 1.5;
/// margin −11.7 %`, or why it was not evaluated.
fn requirement_line(r: &Value) -> String {
    let unit = r["unit"].as_str();
    let amount = |x: &Value| match x.as_f64() {
        Some(n) => with_unit(number(n), unit),
        None => "∞".into(),
    };
    let side = if r["bound"] == "min" { "at least" } else { "at most" };
    let factor =
        r["factor"].as_f64().filter(|f| *f != 1.0).map(|f| format!(" with factor {}", crate::describe::quantity(sig3(f)))).unwrap_or_default();
    let limit = format!("{side} {}{factor}", amount(&r["limit"]));
    match r["reason"].as_str() {
        Some(reason) => format!("Not evaluated ({limit}): {reason}"),
        None if r["margin"].is_null() => format!("{}, {limit}", amount(&r["value"])),
        None => format!("{}, {limit}; margin {}", amount(&r["value"]), margin_text(r)),
    }
}

/// Contour the field requirement `name` limits in `step` and probe the node that governs it.
fn show_governing(app: &mut ModelApp, name: &str, step: &str, node: u32, frame: Option<u64>) {
    let Some(fieldcraft_model::LimitedQuantity::Field { field, .. }) = app.session.model.design_requirement(name).map(|r| r.quantity.clone()) else {
        return;
    };
    // The table stays open beside what it points to.
    let kept = app.reply.clone();
    let shown = app.run("results.contour", serde_json::json!({"step": step, "field": field})).is_ok()
        && frame.is_none_or(|k| app.run("results.frame", serde_json::json!({"step": step, "frame": k})).is_ok());
    if shown {
        let _ = app.probe_node(node);
    }
    app.reply = kept;
}

/// A solved step's peaks in one line: `max |U| 0.05063 mm, max Mises 1,368 MPa, 115,665 DOFs`.
fn solve_line(v: &Value, units: Option<&DisplaySystem>) -> String {
    let mut parts = Vec::new();
    let peak = |key: &str| v.get(key).and_then(|p| p.get("value")).and_then(Value::as_f64);
    for (key, what, q) in [
        ("max_displacement", "max |U|", Quantity::Length),
        ("max_von_mises", "max Mises", Quantity::Pressure),
        ("max_temperature", "max T", Quantity::Temperature),
    ] {
        if let Some(x) = peak(key) {
            parts.push(format!("{what} {}", with_unit(number(x), unit(q, units).as_deref())));
        }
    }
    if let Some(m) = v["modes"].as_array().and_then(|m| m.first()) {
        if let Some(f) = m["frequency"].as_f64() {
            parts.push(format!("mode 1 at {}", frequency_in(f, units)));
        } else if let Some(l) = m["load_factor"].as_f64() {
            parts.push(format!("first load factor {}", number(l)));
        }
    }
    if let Some(n) = v["dofs"].as_u64() {
        parts.push(format!("{} DOFs", count(n)));
    }
    parts.join(", ")
}

/// What a solve summary's row shows: a number of a quantity, a node's peak, a vector, a count,
/// or text.
enum Row {
    Number(Quantity),
    Peak(Quantity),
    Vector(Quantity),
    Count,
    Text,
}

/// A solve's summary: the step's peaks and totals with their units first, round-off as 0, rows
/// that do not apply left out (a steady step's end time), counts with thousands separators;
/// lists (modes, contacts) as tables, and the solver's internals folded under Details. A solve
/// on a grid ([`GRID_SOLVE`]) says where its peaks are (`face` words a face of a body), what it
/// was solved on, and lists its bodies, bonds and reactions ([`grid_tables`]).
fn solve_summary(ui: &mut egui::Ui, t: &Tokens, v: &Value, units: Option<&DisplaySystem>, face: &dyn Fn(&str, &str) -> String) {
    let Some(m) = v.as_object() else { return value(ui, t, egui::Id::unique("fc_reply_solve"), v, 0) };
    let steady = m.get("frames").and_then(Value::as_u64).is_some_and(|n| n <= 1);
    // A grid solve of several bodies lists what is each body's own under `parts`, and names a
    // face with its body.
    let several = m.contains_key("parts");
    let place = |body: &str, name: &str| {
        let word = face(body, name);
        if several { format!("{word} of {body}") } else { word }
    };
    let rows: [(&str, &str, Row); 31] = [
        ("step", "Step", Row::Text),
        ("body", "Body", Row::Text),
        ("material", "Material", Row::Text),
        ("max_displacement", "Max |U|", Row::Peak(Quantity::Length)),
        ("max_von_mises", "Max Mises", Row::Peak(Quantity::Pressure)),
        ("max_temperature", "Max T", Row::Peak(Quantity::Temperature)),
        ("min_temperature", "Min T", Row::Peak(Quantity::Temperature)),
        ("highest_temperature", "Highest T reached", Row::Peak(Quantity::Temperature)),
        ("lowest_temperature", "Lowest T reached", Row::Peak(Quantity::Temperature)),
        ("max_plastic_strain", "Max plastic strain", Row::Peak(Quantity::Dimensionless)),
        ("applied_total", "Applied force", Row::Vector(Quantity::Force)),
        ("reaction_total", "Reaction force", Row::Vector(Quantity::Force)),
        ("heat_supplied", "Heat flow through", Row::Number(Quantity::Power)),
        ("total_mass", "Total mass", Row::Number(Quantity::Mass)),
        ("load_factor", "Load factor", Row::Number(Quantity::Dimensionless)),
        ("time", "Time reached", Row::Number(Quantity::Time)),
        ("end_time", "End time", Row::Number(Quantity::Time)),
        ("completed", "Completed", Row::Text),
        ("energy_balance", "Energy balance error", Row::Number(Quantity::Dimensionless)),
        ("dofs", "Degrees of freedom", Row::Count),
        ("elements", "Elements", Row::Count),
        ("frames", "Frames", Row::Count),
        // A solve on a grid: what it was solved on, and the body's volume as the cells hold it
        // beside the volume its surface encloses.
        ("cell_size", "Cell size", Row::Number(Quantity::Length)),
        ("degree", "Degree", Row::Count),
        ("refine", "Refinement levels", Row::Count),
        ("adapt", "Adaptive rounds", Row::Count),
        ("unknowns", "Unknowns", Row::Count),
        ("solved_by", "Solved by", Row::Text),
        ("volume", "Volume in the cells", Row::Number(Quantity::Volume)),
        ("surface_volume", "Volume of the body", Row::Number(Quantity::Volume)),
        ("strain_energy", "Strain energy", Row::Number(Quantity::Energy)),
    ];
    let mut shown: Vec<&str> = Vec::new();
    {
        for (key, label, row) in &rows {
            let Some(x) = m.get(*key).filter(|x| !x.is_null()) else { continue };
            shown.push(key);
            // A steady step has no time, and one frame.
            if steady && matches!(*key, "end_time" | "frames") {
                continue;
            }
            let text = match row {
                Row::Number(q) => x.as_f64().map(|f| with_unit(number(f), unit(*q, units).as_deref())),
                Row::Peak(q) => x["value"].as_f64().map(|f| {
                    let at = x["node"].as_u64().map_or_else(String::new, |n| format!(" at node {n}"));
                    format!("{}{at}", with_unit(number(f), unit(*q, units).as_deref()))
                }),
                Row::Vector(q) => {
                    serde_json::from_value::<Vec<f64>>(x.clone()).ok().map(|c| with_unit(components(&c, 0.0), unit(*q, units).as_deref()))
                }
                Row::Count => x.as_u64().map(count),
                Row::Text => inline(x),
            };
            if let Some(text) = text {
                kit::row(ui, label, |ui| kit::text(ui, &text, kit::Text::Cell));
            }
            if matches!(row, Row::Peak(_)) {
                // A face's name can be long: a value row wraps.
                for (label, text) in peak_place(x, *key == "max_von_mises", units, &place) {
                    kit::value_row(ui, label, &text);
                }
            }
        }
    }
    // Heat removed is the supplied flow with the other sign: one row says it.
    shown.push("heat_removed");
    // One body is named in its row, several in their table.
    if m.contains_key("body") || several {
        shown.push("bodies");
    }
    if let Some(modes) = m.get("modes").and_then(Value::as_array).filter(|a| !a.is_empty()) {
        shown.push("modes");
        kit::section_count(ui, "fc_reply_solve_modes", "Modes", true, Some(modes.len()), |ui| {
            let buckling = modes.iter().any(|x| x.get("load_factor").is_some());
            let rows: Vec<Vec<String>> = modes
                .iter()
                .take(MAX_ROWS)
                .map(|x| {
                    vec![
                        x["mode"].as_u64().map_or_else(String::new, |n| n.to_string()),
                        x.get(if buckling { "load_factor" } else { "frequency" }).and_then(Value::as_f64).map_or("—".into(), number),
                    ]
                })
                .collect();
            text_table(ui, "fc_reply_solve_modes", &["Mode", if buckling { "Load factor" } else { "Frequency [Hz]" }], &rows);
            more(ui, t, modes.len());
        });
    }
    grid_tables(ui, t, m, units, &place, &mut shown);
    shown.push("warnings");
    warning_lines(ui, "fc_reply_solve_warning", m);
    // The rest: the solver's internals (equations, factor entries, Lanczos vectors…) and lists.
    let rest: serde_json::Map<String, Value> = m
        .iter()
        .filter(|(k, x)| !shown.contains(&k.as_str()) && !x.is_null() && x.as_array().is_none_or(|a| !a.is_empty()))
        .map(|(k, x)| (k.clone(), x.clone()))
        .collect();
    if !rest.is_empty() {
        kit::section(ui, "fc_reply_solve_details", "Details", false, |ui| {
            let rest = Value::Object(rest.into_iter().map(|(k, x)| (k, x.as_u64().map_or(x.clone(), |n| Value::String(count(n))))).collect());
            value(ui, t, egui::Id::unique("fc_reply_solve_details"), &rest, 1);
        });
    }
}

/// A line for each of a reply's `warnings`.
fn warning_lines(ui: &mut egui::Ui, id: &str, m: &Map<String, Value>) {
    for (i, x) in m.get("warnings").and_then(Value::as_array).into_iter().flatten().enumerate() {
        let text = inline(x).unwrap_or_else(|| crate::context::value_text(x));
        kit::check_status_line(ui, &format!("{id}:{i}"), &text, kit::CheckStatus::Warning);
    }
}

/// The number `v` as a quantity `q` in `units`.
fn amount(v: &Value, q: Quantity, units: &DisplaySystem) -> Option<String> {
    v.as_f64().map(|x| with_unit(number(x), unit(q, Some(units)).as_deref()))
}

/// A fraction as a signed percentage: `+1.29 %`, and round-off as `0 %`.
fn percent(fraction: f64) -> String {
    let text = number_in(100.0 * fraction, 100.0);
    format!("{}{text} %", if fraction > 0.0 && text != "0" { "+" } else { "" })
}

/// The numbers of the list `v` as components of a quantity `q` in `units`.
fn amounts(v: &Value, q: Quantity, units: &DisplaySystem) -> Option<String> {
    Vec::<f64>::deserialize(v).ok().map(|c| with_unit(components(&c, 0.0), unit(q, Some(units)).as_deref()))
}

/// A row of each value there is.
fn rows_of<const N: usize>(ui: &mut egui::Ui, rows: [(&str, Option<String>); N]) {
    for (label, text) in rows {
        if let Some(text) = text {
            kit::value_row(ui, label, &text);
        }
    }
}

/// The mass, volume, centre and inertia of the model, one of its groups or a point mass: what `v`
/// has of them.
fn mass_rows(ui: &mut egui::Ui, v: &Value, units: &DisplaySystem) {
    let tensor = |key: &str, from: usize| {
        let j = Vec::<f64>::deserialize(&v[key]).ok().filter(|j| j.len() == 6)?;
        Some(with_unit(components(j.get(from..from + 3)?, 0.0), unit(Quantity::RotaryInertia, Some(units)).as_deref()))
    };
    let rows = [
        ("Mass", amount(&v["mass"], Quantity::Mass, units)),
        ("Volume", amount(&v["volume"], Quantity::Volume, units)),
        ("Centre of mass", amounts(&v["center_of_mass"], Quantity::Length, units)),
        ("Ixx, Iyy, Izz", tensor("inertia", 0)),
        ("Ixy, Ixz, Iyz", tensor("inertia", 3)),
        ("Principal moments", amounts(&v["principal_inertia"], Quantity::RotaryInertia, units)),
        ("Point P", amounts(&v["about"], Quantity::Length, units)),
        ("Ixx, Iyy, Izz at P", tensor("inertia_about", 0)),
        ("Ixy, Ixz, Iyz at P", tensor("inertia_about", 3)),
    ];
    rows_of(ui, rows);
}

/// The unit vectors of the principal moments, in their order.
fn axis_rows(ui: &mut egui::Ui, v: &Value) {
    let axis = |k: usize| Vec::<f64>::deserialize(&v["principal_axes"][k]).ok().map(|a| components(&a, 0.0));
    rows_of(ui, [("Principal axis 1", axis(0)), ("Principal axis 2", axis(1)), ("Principal axis 3", axis(2))]);
}

/// The model's mass, centre and inertia, whether it is the expected mass, what is not counted or
/// not meshed, then the design's bodies, the groups asked for and the point masses, a table each.
/// The rest of the reply is under Details.
fn mass_summary(ui: &mut egui::Ui, t: &Tokens, v: &Value, units: &DisplaySystem) {
    let Some(m) = v.as_object() else { return };
    mass_rows(ui, v, units);
    let expected = &v["expected"];
    if let (Some(mass), Some(d)) = (amount(&expected["mass"], Quantity::Mass, units), expected["relative_difference"].as_f64()) {
        let agrees = expected["agrees"] == true;
        let status = if agrees { kit::CheckStatus::Ok } else { kit::CheckStatus::Error };
        let word = if agrees { "Agrees with" } else { "Differs from" };
        kit::check_status_line(ui, "fc_reply_mass_expected", &format!("{word} the expected {mass}: {}", percent(d)), status);
    }
    warning_lines(ui, "fc_reply_mass_warning", m);
    let without_mesh: Vec<&str> = v["design"]["without_mesh"].as_array().into_iter().flatten().filter_map(Value::as_str).collect();
    if !without_mesh.is_empty() {
        let names = fieldcraft_model::first_few(without_mesh.iter().map(|n| n.to_string()));
        let text = format!("Bodies of the design without a mesh or a section: {names}");
        kit::check_status_line(ui, "fc_reply_mass_without_mesh", &text, kit::CheckStatus::Warning);
    }
    let cell = |x: Option<String>| x.unwrap_or_else(|| "—".into());
    let name = |x: &Value| x["name"].as_str().unwrap_or("(none)").to_string();
    let center = |x: &Value| cell(Vec::<f64>::deserialize(&x["center_of_mass"]).ok().map(|c| components(&c, 0.0)));
    let heading = |label: &str, q| titled(label, unit(q, Some(units)).as_deref());
    let (mass, at) = (heading("Mass", Quantity::Mass), heading("Centre", Quantity::Length));
    fn list(x: &Value) -> Option<&Vec<Value>> {
        x.as_array().filter(|a| !a.is_empty())
    }
    if let Some(bodies) = list(&v["design"]["bodies"]) {
        let headings = ["Body", "Design", "Mesh", "Difference"];
        list_table(ui, t, "fc_reply_mass_design", &heading("Volume of the design", Quantity::Volume), &headings, bodies, |x| {
            let volume = |key: &str| cell(x[key].as_f64().map(number));
            vec![name(x), volume("volume"), volume("mesh_volume"), cell(x["volume_difference"].as_f64().map(percent))]
        });
    }
    let (by, by_detail) = match v["by"].as_str() {
        Some("body") => ("Bodies", "Bodies in detail"),
        Some("instance") => ("Part instances", "Part instances in detail"),
        _ => ("Sections", "Sections in detail"),
    };
    if let Some(groups) = list(&v["groups"]) {
        list_table(ui, t, "fc_reply_mass_groups", by, &["Name", &mass, &at], groups, |x| {
            vec![name(x), cell(x["mass"].as_f64().map(number)), center(x)]
        });
    }
    if let Some(points) = list(&v["point_masses"]) {
        list_table(ui, t, "fc_reply_mass_points", "Point masses", &["Name", "Nodes", &mass, &at], points, |x| {
            vec![name(x), cell(x["nodes"].as_u64().map(count)), cell(x["mass"].as_f64().map(number)), center(x)]
        });
    }
    kit::section(ui, "fc_reply_mass_details", "Details", false, |ui| {
        rows_of(ui, [("Elements", v["elements"].as_u64().map(count))]);
        axis_rows(ui, v);
        // Each item of a list under its name, with all the reply has of it.
        let each = |ui: &mut egui::Ui, id: &str, title: &str, items: &Value, rows: &dyn Fn(&mut egui::Ui, &Value)| {
            let Some(items) = list(items) else { return };
            kit::section_count(ui, id, title, false, Some(items.len()), |ui| {
                for (i, x) in items.iter().take(MAX_ROWS).enumerate() {
                    kit::text(ui, &name(x), kit::Text::NameCell(true));
                    rows(ui, x);
                    kit::divider(ui, &format!("{id}_{i}"));
                }
                more(ui, t, items.len());
            });
        };
        if list(&v["design"]["bodies"]).is_some_and(|b| b.len() > 1) {
            kit::section(ui, "fc_reply_mass_design_total", "Design and mesh, all bodies", false, |ui| design_rows(ui, &v["design"], units));
        }
        each(ui, "fc_reply_mass_design_detail", "Design and mesh in detail", &v["design"]["bodies"], &|ui, x| design_rows(ui, x, units));
        let item = |ui: &mut egui::Ui, x: &Value| {
            mass_rows(ui, x, units);
            axis_rows(ui, x);
            rows_of(ui, [("Elements", x["elements"].as_u64().map(count)), ("Nodes", x["nodes"].as_u64().map(count))]);
        };
        each(ui, "fc_reply_mass_group_detail", by_detail, &v["groups"], &item);
        each(ui, "fc_reply_mass_point_detail", "Point masses in detail", &v["point_masses"], &item);
    });
}

/// Two centres closer than this fraction of their distance from the origin are at one point: each is
/// a sum over the elements or faces of its body, whose rounding is 1e-15 to 1e-13 of it, as that of
/// the products of inertia (`fieldcraft_solver::RigidMass::principal`). [`number_in`]'s limit is for
/// values read beside each other and would drop a real distance far from the origin: 0.05 mm at 1e8 mm.
const CENTER_ROUND_OFF: f64 = 1e-12; // unit-factors: relative to the centres' distance from the origin

/// The distance between the centres of a body of the design and of its mesh, 0 when it is round-off.
fn center_distance(v: &Value) -> Option<f64> {
    let distance = v["center_distance"].as_f64()?;
    let centers = ["center_of_mass", "mesh_center_of_mass"].iter().filter_map(|key| v[key].as_array()).flatten().filter_map(Value::as_f64);
    let farthest = centers.fold(0.0, |m: f64, c| m.max(c.abs()));
    Some(if distance <= CENTER_ROUND_OFF * farthest { 0.0 } else { distance })
}

/// A body of the design beside its mesh, or all of them.
fn design_rows(ui: &mut egui::Ui, v: &Value, units: &DisplaySystem) {
    let distance = center_distance(v).map(|d| with_unit(number(d), unit(Quantity::Length, Some(units)).as_deref()));
    let rows = [
        ("Design volume", amount(&v["volume"], Quantity::Volume, units)),
        ("Mesh volume", amount(&v["mesh_volume"], Quantity::Volume, units)),
        ("Volume difference", v["volume_difference"].as_f64().map(percent)),
        ("Design mass", amount(&v["mass"], Quantity::Mass, units)),
        ("Mesh mass", amount(&v["mesh_mass"], Quantity::Mass, units)),
        ("Mass difference", v["mass_difference"].as_f64().map(percent)),
        ("Design centre", amounts(&v["center_of_mass"], Quantity::Length, units)),
        ("Mesh centre", amounts(&v["mesh_center_of_mass"], Quantity::Length, units)),
        ("Centre distance", distance),
        // The mesh's values are then of a part of the body.
        ("Elements without a section", v["without_section"].as_u64().filter(|n| *n > 0).map(count)),
    ];
    rows_of(ui, rows);
}

/// Where the peak `x` of a solve on a grid is, in rows under its own: the point, the face it is
/// on (`place` words a face of a body) and, under a stress (`stress`), how much of its cell holds
/// material: the stress of a cell that holds little is the least accurate. A mesh solve's peak is
/// at a node, which its row names, and has none of these.
fn peak_place(x: &Value, stress: bool, units: Option<&DisplaySystem>, place: &dyn Fn(&str, &str) -> String) -> Vec<(&'static str, String)> {
    let Some(at) = x.get("at").and_then(|at| serde_json::from_value::<Vec<f64>>(at.clone()).ok()) else { return Vec::new() };
    let mut rows = vec![("at", with_unit(components(&at, 0.0), unit(Quantity::Length, units).as_deref()))];
    if let (Some(body), Some(name)) = (x["body"].as_str(), x["face"].as_str()) {
        rows.push(("on", place(body, name)));
    }
    if stress && let Some(fraction) = x["fraction"].as_f64() {
        rows.push(("cell filled", format!("{} %", number(100.0 * fraction))));
    }
    rows
}

/// A list of the reply as a counted section `title` that holds a table: a row of each of its
/// first [`MAX_ROWS`] items, and how many more there are.
fn list_table(ui: &mut egui::Ui, t: &Tokens, id: &str, title: &str, headings: &[&str], list: &[Value], row: impl Fn(&Value) -> Vec<String>) {
    kit::section_count(ui, id, title, true, Some(list.len()), |ui| {
        let rows: Vec<Vec<String>> = list.iter().take(MAX_ROWS).map(row).collect();
        text_table(ui, id, headings, &rows);
        more(ui, t, list.len());
    });
}

/// The lists of a solve on a grid, each a table: the bodies with what each was solved on (of
/// several: one body's are rows of the summary), the bonds that hold them to each other with the
/// area each joins, headed "Bonds found" when the solve found them where faces touch, and the
/// force every supported face carries (`place` words a face of a body).
/// What `parts` holds beyond its table (each body's cells, volumes and fallbacks) stays under
/// Details.
fn grid_tables(
    ui: &mut egui::Ui,
    t: &Tokens,
    m: &Map<String, Value>,
    units: Option<&DisplaySystem>,
    place: &dyn Fn(&str, &str) -> String,
    shown: &mut Vec<&str>,
) {
    let list = |key: &str| m.get(key).and_then(Value::as_array).filter(|a| !a.is_empty());
    let text = |x: &Value| x.as_str().unwrap_or_default().to_string();
    let real = |x: &Value| x.as_f64().map_or("—".into(), number);
    let heading = |text: &str, q: Quantity| titled(text, unit(q, units).as_deref());
    if let Some(parts) = list("parts") {
        let size = heading("Cell size", Quantity::Length);
        list_table(ui, t, "fc_reply_solve_bodies", "Bodies", &["Body", "Material", &size, "Unknowns"], parts, |x| {
            vec![text(&x["body"]), text(&x["material"]), real(&x["cell_size"]), x["unknowns"].as_u64().map_or("—".into(), count)]
        });
    }
    if let Some(bonds) = list("bonds") {
        shown.push("bonds");
        let area = heading("Area joined", Quantity::Area);
        // Bonds the solve found where faces touch are none of the model's: the heading says so.
        let title = if bonds.iter().all(|x| x["found"] == true) { "Bonds found" } else { "Bonds" };
        list_table(ui, t, "fc_reply_solve_bonds", title, &["Bond", &area], bonds, |x| vec![text(&x["name"]), real(&x["area"])]);
    }
    // Every reaction of a grid solve names the face that carries it.
    if let Some(reactions) = list("reactions").filter(|a| a.iter().all(|x| x["face"].is_string())) {
        shown.push("reactions");
        // Round-off is read against the largest force of them all: a face that only slides
        // carries what rounding leaves of the others.
        let forces = |x: &Value| serde_json::from_value::<Vec<f64>>(x["force"].clone()).ok();
        let largest = reactions.iter().filter_map(forces).flatten().map(f64::abs).filter(|c| c.is_finite()).fold(0.0, f64::max);
        let force = heading("Force", Quantity::Force);
        list_table(ui, t, "fc_reply_solve_reactions", "Reactions", &["Face", &force], reactions, |x| {
            let on = place(x["body"].as_str().unwrap_or_default(), x["face"].as_str().unwrap_or_default());
            vec![on, forces(x).map_or("—".into(), |f| components(&f, largest))]
        });
    }
}

/// Any reply: objects as labelled rows, lists of objects as tables, nested parts folded.
/// Check Duplicates' counts, in this order, with their words; a count the reply adds after
/// these follows by its key.
const DUPLICATE_COUNTS: [(&str, &str); 4] =
    [("coincident", "Coincident nodes"), ("duplicate_elements", "Duplicate elements"), ("cracks", "Crack faces"), ("free_edges", "Free edges")];

/// Check Duplicates' report: every count, zero as 0, the free faces and the tolerance, then
/// each list found, one finding a line (a coincident pair and how far apart, on one line).
fn duplicates(ui: &mut egui::Ui, t: &Tokens, v: &Value) {
    let unit = v.pointer("/units/length").and_then(Value::as_str);
    let length = |x: f64| match unit {
        Some(u) => format!("{} {u}", crate::describe::quantity(sig3(x))),
        None => crate::describe::quantity(sig3(x)),
    };
    let counts = v.get("counts").and_then(Value::as_object);
    let known = |k: &str| DUPLICATE_COUNTS.iter().find(|(key, _)| *key == k).map(|(_, label)| (*label).to_string());
    let mut keys: Vec<String> = DUPLICATE_COUNTS.iter().map(|(k, _)| (*k).to_string()).collect();
    keys.extend(counts.into_iter().flat_map(|c| c.keys()).filter(|k| known(k).is_none()).cloned());
    for key in &keys {
        let n = counts.and_then(|c| c.get(key)).and_then(Value::as_u64).unwrap_or(0);
        let label = known(key).unwrap_or_else(|| key_label(key));
        kit::row(ui, &label, |ui| kit::text(ui, &n.to_string(), kit::Text::Cell));
    }
    if let Some(n) = v.get("free_faces").and_then(Value::as_u64) {
        kit::row(ui, "Free faces", |ui| kit::text(ui, &n.to_string(), kit::Text::Cell));
    }
    let tolerance = v.get("tolerance").and_then(Value::as_f64);
    if let Some(tol) = tolerance {
        kit::row(ui, "Tolerance", |ui| kit::text(ui, &length(tol), kit::Text::Cell));
    }
    let id = egui::Id::unique("fc_duplicates");
    for key in &keys {
        let Some(list) = v.get(key.as_str()).and_then(Value::as_array).filter(|l| !l.is_empty()) else { continue };
        let total = counts.and_then(|c| c.get(key)).and_then(Value::as_u64).unwrap_or(list.len() as u64);
        let title = format!("{} ({total})", known(key).unwrap_or_else(|| key_label(key)));
        kit::section(ui, id.with(key), &title, true, |ui| {
            for item in list.iter().take(MAX_ROWS) {
                kit::text(ui, &finding(key, item, &length, tolerance.unwrap_or(0.0)), kit::Text::Cell);
            }
            more(ui, t, list.len());
        });
    }
}

/// One finding of Check Duplicates' list `key` on one line: "3001 and 38, 0 mm apart" (a
/// coincident pair, the distance in `length`, 0 below the check's `tolerance`, where positions
/// cannot be told apart), "12, 13" (labels), "element 7, face 2".
fn finding(key: &str, item: &Value, length: &dyn Fn(f64) -> String, tolerance: f64) -> String {
    match (key, item) {
        ("coincident", Value::Array(p)) if p.len() == 3 => {
            let at = |i: usize| p.get(i).and_then(scalar).unwrap_or_default();
            let apart = p.get(2).and_then(Value::as_f64).unwrap_or(0.0);
            format!("{} and {}, {} apart", at(0), at(1), length(if apart < tolerance { 0.0 } else { apart }))
        }
        (_, Value::Array(labels)) => labels.iter().filter_map(scalar).collect::<Vec<_>>().join(", "),
        (_, Value::Object(o)) => {
            o.iter().map(|(k, x)| format!("{} {}", k.replace('_', " "), scalar(x).unwrap_or_default())).collect::<Vec<_>>().join(", ")
        }
        (_, other) => scalar(other).unwrap_or_default(),
    }
}

/// A reply key as a row label, in sentence case: `shell_free_edges` → "Shell free edges".
fn key_label(key: &str) -> String {
    let words = key.replace('_', " ");
    let mut chars = words.chars();
    chars.next().map_or_else(String::new, |first| first.to_uppercase().chain(chars).collect())
}

fn value(ui: &mut egui::Ui, t: &Tokens, id: egui::Id, v: &Value, depth: usize) {
    match v {
        Value::Object(m) => {
            for (k, x) in m.iter().filter(|(k, x)| k.as_str() != "summary" && inline(x).is_some()) {
                let text = inline(x).unwrap_or_default();
                kit::row(ui, &key_label(k), |ui| kit::text(ui, &text, kit::Text::Cell));
            }
            for (k, x) in m.iter().filter(|(_, x)| inline(x).is_none()) {
                let title = match x {
                    Value::Array(a) => format!("{} ({})", key_label(k), a.len()),
                    _ => key_label(k),
                };
                kit::section(ui, id.with(k), &title, depth == 0, |ui| {
                    value(ui, t, id.with(k), x, depth + 1);
                });
            }
        }
        Value::Array(a) if depth < MAX_DEPTH && a.iter().all(Value::is_object) => table(ui, t, id, a),
        Value::Array(a) if depth < MAX_DEPTH => {
            for (i, x) in a.iter().take(MAX_ROWS).enumerate() {
                value(ui, t, id.with(i), x, depth + 1);
            }
            more(ui, t, a.len());
        }
        other => {
            ui.add(egui::Label::new(inline(other).unwrap_or_else(|| crate::context::value_text(other))).wrap());
        }
    }
}

/// A scalar as one cell's text: yes or no, a whole or rounded number, or the string.
fn scalar(v: &Value) -> Option<String> {
    match v {
        Value::Bool(b) => Some(if *b { "yes" } else { "no" }.into()),
        Value::Number(n) => Some(
            n.as_u64().map(|u| u.to_string()).or_else(|| n.as_i64().map(|i| i.to_string())).unwrap_or_else(|| number(n.as_f64().unwrap_or(f64::NAN))),
        ),
        Value::String(s) => Some(s.clone()),
        _ => None,
    }
}

/// A value short enough for one cell: scalars, and lists of up to four scalars.
fn inline(v: &Value) -> Option<String> {
    match v {
        Value::Null => Some("—".into()),
        Value::Array(a) if a.len() <= 4 && a.iter().all(|x| !x.is_object() && !x.is_array()) => {
            Some(a.iter().filter_map(scalar).collect::<Vec<_>>().join(", "))
        }
        Value::Array(_) | Value::Object(_) => None,
        other => scalar(other),
    }
}

/// A list of objects as a table: the columns are their keys (first seen first).
fn table(ui: &mut egui::Ui, t: &Tokens, id: egui::Id, rows: &[Value]) {
    let mut columns: Vec<&str> = Vec::new();
    for r in rows.iter().take(MAX_ROWS) {
        for k in r.as_object().into_iter().flat_map(Map::keys) {
            if !columns.contains(&k.as_str()) && columns.len() < MAX_COLUMNS {
                columns.push(k);
            }
        }
    }
    let headings: Vec<String> = columns.iter().map(|c| c.replace('_', " ")).collect();
    let headings: Vec<&str> = headings.iter().map(String::as_str).collect();
    let cells: Vec<Vec<String>> = rows
        .iter()
        .take(MAX_ROWS)
        .map(|r| columns.iter().map(|c| r.get(*c).map_or_else(String::new, |x| inline(x).unwrap_or_else(|| crate::context::value_text(x)))).collect())
        .collect();
    text_table(ui, &format!("fc_reply_table_{}", id.value()), &headings, &cells);
    more(ui, t, rows.len());
}

/// A read-only kit table: `headings` over columns that share the width, one text cell per value.
/// An unnamed first column holds the rows' names.
pub(crate) fn text_table(ui: &mut egui::Ui, id: &str, headings: &[&str], rows: &[Vec<String>]) {
    let columns: Vec<kit::Column<'_>> = headings.iter().map(|h| kit::Column::new(h, 1.0).flex()).collect();
    let named = headings.first().is_some_and(|h| h.is_empty());
    kit::table_custom(ui, id, &columns, "", |ui, table| {
        table.headers(ui, |_, _| false);
        for (i, row) in rows.iter().enumerate() {
            table.row(ui, &i.to_string(), false, |cells| {
                for (c, text) in row.iter().enumerate().take(headings.len()) {
                    cells.cell(|ui| kit::text(ui, text, if c == 0 && named { kit::Text::NameCell(false) } else { kit::Text::Cell }));
                }
            });
        }
    });
}

pub(crate) fn more(ui: &mut egui::Ui, t: &Tokens, n: usize) {
    if n > MAX_ROWS {
        ui.label(RichText::new(format!("… {} more", n - MAX_ROWS)).small().color(t.text_dim));
    }
}

/// A frequency given in the reply's display units, shown as the system shows frequencies
/// ([`crate::results::frequency_text`], an `auto` unit included). A reply without a system gives
/// SI, so hertz.
fn frequency_in(value: f64, units: Option<&DisplaySystem>) -> String {
    use fieldcraft_model::units::Quantity;
    let Some(d) = units else { return format!("{} Hz", crate::describe::quantity(value)) };
    match d.to_si(Quantity::Frequency, value) {
        Ok(hz) => crate::results::frequency_text(hz, d),
        Err(_) => format!("{} {}", crate::describe::quantity(value), d.symbol(Quantity::Frequency)),
    }
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    /// A check's rows list the errors first, each with its tone, and a dimensional value in the reply's unit.
    /// The forces toast says from when the average runs and on how many walls, in the reply's time unit.
    #[test]
    fn the_forces_toast_says_from_when_and_on_which_walls() {
        let v = json!({"from": 1.435, "from_rule": "start-up ramp", "units": {"time": "s"}, "walls": [{"wall": "cylinder"}]});
        assert_eq!(sentence("results.fluid.forces", &v).as_deref(), Some("Forces averaged from t = 1.435 s (after the start-up ramp) on 1 wall"));
        let given = json!({"from": 0.0, "from_rule": "given", "units": {"time": "s"}, "walls": [{"wall": "a"}, {"wall": "b"}]});
        assert_eq!(sentence("results.fluid.forces", &given).as_deref(), Some("Forces averaged from t = 0 s on 2 walls"));
    }

    #[test]
    fn the_check_lists_errors_first_with_tones_and_units() {
        let v = json!({"ok": false, "rows": [
            {"id": "cells", "label": "Cells", "value": 8, "status": "ok", "note": ""},
            {"id": "convective_number", "label": "Convective number", "value": 0.7, "status": "warn", "note": "above a half"},
            {"id": "viscous_number", "label": "Viscous number", "value": 2.5, "status": "error", "note": "refused"},
            {"id": "time_step", "label": "Time step", "of": "time_step", "status": "ok", "note": "viscous limit"}],
            "values": {"time_step": 0.0018}, "units": {"time": "ms"}});
        let lines = check_lines(&v);
        assert_eq!(lines.iter().map(|l| l.tone).collect::<Vec<_>>(), [Tone::Error, Tone::Warn, Tone::Ok, Tone::Ok]);
        assert_eq!(lines[0].label, "Viscous number");
        assert_eq!(lines[1].note, "above a half");
        assert_eq!(lines[3].value, format!("{} ms", number(0.0018)));
    }

    /// Saving, writing a deck, undo and redo say what they did in one sentence, never the
    /// reply's raw fields (A4-6).
    #[test]
    fn files_and_history_say_what_they_did() {
        let saved = json!({"path": "/tmp/x/box.fieldcraft", "bytes": 1725091, "contents": ["the model", "the results of 2 steps (Load, Modes)"]});
        assert_eq!(sentence("file.save_as", &saved).as_deref(), Some("Saved box.fieldcraft (with results)"));
        let plain = json!({"path": "/tmp/x/box.fieldcraft", "bytes": 10, "contents": ["the model"]});
        assert_eq!(sentence("file.save", &plain).as_deref(), Some("Saved box.fieldcraft"));
        let deck = json!({"format": "lsdyna", "path": "/tmp/x/box.k", "bytes": 735896, "units": "mm-t-s-N-MPa", "warnings": []});
        assert_eq!(sentence("deck.write", &deck).as_deref(), Some("Wrote box.k (LS-DYNA, mm-t-s-N-MPa)"));
        assert_eq!(sentence("edit.undo", &json!({"undone": "mesh.hex.octree", "undo": 0, "redo": 1})).as_deref(), Some("Undid Octree Hex Mesh"));
        assert_eq!(sentence("edit.redo", &json!({"redone": "mesh.hex.octree", "undo": 1, "redo": 0})).as_deref(), Some("Redid Octree Hex Mesh"));
        assert_eq!(
            line(
                "results.view.save",
                "Save View",
                &json!({}),
                &json!({"step": "Flow", "vorticity_range": 3.0, "bound": 45.2, "units": {"strain_rate": "1/s"}}),
                &DisplaySystem::default(),
                false
            ),
            "Saved ±3 U/D = ±45.2 1/s into Flow"
        );
        assert_eq!(
            line("edit.undo", "Undo", &json!({}), &json!({"undone": "mesh.hex.octree"}), &DisplaySystem::default(), false),
            "Undid Octree Hex Mesh"
        );
        assert_eq!(sentence("model.info", &json!({})), None);
    }

    /// Propose Defeaturing stays in the panel and follows the model: switching the plate's hole
    /// off fills it in the viewport's bodies and the list shows it off; on again brings it back.
    #[test]
    fn the_feature_graph_reads_a_plate_in_words_and_selects_a_features_faces() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-features-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.run("geometry.features", json!({})).unwrap();
        let reply = app.reply.clone().expect("the graph is shown");
        assert!(summary("geometry.features", &reply.value).contains("building 1 body"));
        let body = reply.value["bodies"][0]["body"].as_str().unwrap().to_string();
        let features: Vec<_> =
            reply.value["bodies"][0]["features"].as_array().unwrap().iter().map(|f| crate::feature_graph::describe(f, "mm")).collect();
        assert!(!features.is_empty());
        for f in &features {
            assert!(!f.summary.contains('{') && !f.summary.is_empty(), "{f:?}");
        }
        let last = features.iter().rev().find(|f| !f.faces.is_empty()).expect("a feature made faces");
        let items = face_items(&body, &last.faces);
        assert!(!items.is_empty());
        app.select(items.clone(), crate::selection::Mode::Replace);
        assert_eq!(app.pick.selection.len(), items.len());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_defeature_list_switches_a_hole_off_and_on() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-defeature-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].name.clone();
        app.run("geometry.defeature.propose", json!({"body": body, "below": {"hole_diameter": 12}})).unwrap();
        let hole = app.reply.as_ref().unwrap().value["proposal"][0].as_u64().unwrap();
        let faces = |app: &ModelApp| app.session.design.as_ref().unwrap().bodies[0].faces().len();
        set_defeature(&mut app, "Defeature", vec![hole]).unwrap();
        let reply = app.reply.as_ref().expect("the list stays open");
        assert_eq!((faces(&app), reply.value["candidates"][0]["suppressed"].as_bool()), (6, Some(true)));
        assert_eq!(defeatured(&app, "Defeature"), [hole]);
        set_defeature(&mut app, "Defeature", Vec::new()).unwrap();
        assert_eq!((faces(&app), app.reply.as_ref().unwrap().value["candidates"][0]["suppressed"].as_bool()), (7, Some(false)));
        assert!(app.session.model.defeatures().is_empty());
        std::fs::remove_dir_all(&dir).ok();
    }

    /// A live reply runs again in the units it was asked in: a defeature proposal below half an
    /// inch still lists the plate's hole after the display switches to millimetres.
    #[test]
    fn a_live_reply_keeps_its_units_when_the_display_changes() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-ui-live-units-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("plate.solidcraft");
        std::fs::write(&design, fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap()).unwrap();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        app.run("model.units", json!({"system": "in-lbf-s-psi"})).unwrap();
        let body = app.session.design.as_ref().unwrap().bodies[0].name.clone();
        app.run("geometry.defeature.propose", json!({"body": body, "below": {"hole_diameter": 0.5}})).unwrap();
        let proposal = |app: &ModelApp| app.reply.as_ref().map(|r| r.value["proposal"].clone());
        let before = proposal(&app);
        assert_eq!(before.as_ref().and_then(|p| p.as_array()).map(Vec::len), Some(1), "{before:?}");
        app.run("model.units", json!({"system": "mm-t-s-N-MPa"})).unwrap();
        assert_eq!(proposal(&app), before);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Mesh Quality's reply draws as counts, histograms and worst elements, and a worst element
    /// is selected and framed (#113).
    #[test]
    fn mesh_quality_shows_its_metrics_and_frames_the_worst_element() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.open_sample("cantilever");
        app.wait_loaded();
        app.run("mesh.quality", json!({})).unwrap();
        assert_eq!(app.reply.as_ref().map(|r| r.command.as_str()), Some("mesh.quality"));
        let t = Tokens::get(false);
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| show(&mut app, ui, &t));
        out.textures_delta.clear();
        let worst = app.reply.as_ref().and_then(|r| r.value.pointer("/metrics/scaled_jacobian/worst")?.as_u64()).unwrap() as u32;
        let before = app.cam;
        app.show_elements(&[worst]);
        assert_eq!(app.pick.selection.summary(), "1 element");
        assert_ne!(app.cam, before, "framed");
    }

    /// Mesh Quality's volume and area carry their unit and read as the Bodies panel's do (A4-11).
    #[test]
    fn mesh_quality_measures_have_units() {
        let units = DisplaySystem::default();
        let rows = quality_rows(&json!({"measured": 3125, "valid": 3125, "volume": 9552.3, "area": 0.0}), &units);
        let text: Vec<(&str, &str)> = rows.iter().map(|(k, v, _)| (*k, v.as_str())).collect();
        assert_eq!(text, [("Elements", "3,125"), ("Valid", "3,125"), ("Invalid", "0"), ("Volume", "9,550 mm³")]);
    }

    /// A3-5: a reply's key/value rows share one value column, sized to its longest key.
    #[test]
    fn reply_rows_share_one_value_column() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let value = json!({"nodes": 12, "elements": 4, "boundary conditions": 2, "steps": 1});
        app.reply = Some(Reply { command: "model.info".into(), label: "Model Info".into(), params: json!({}), value, can_rerun: true });
        let t = Tokens::get(false);
        let ctx = egui::Context::default();
        for _ in 0..2 {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                ui.allocate_ui(vec2(320.0, 2000.0), |ui| show(&mut app, ui, &t));
            });
            out.textures_delta.clear();
        }
        let left = |row: &str| solidcraft_ui_registry::rect_of(&format!("dialog:control:{row}")).map(|r| r.left());
        let first = left("Nodes").expect("the nodes row");
        for row in ["Elements", "Boundary conditions", "Steps"] {
            assert_eq!(left(row), Some(first), "{row}'s value starts elsewhere");
        }
    }

    /// Check Duplicates shows every count, zero as 0, and a coincident pair on one line.
    #[test]
    fn duplicates_show_every_count_and_a_pair_a_line() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let value = json!({"tolerance": 5.385e-5, "coincident": [[3001, 38, 0.0]], "duplicate_elements": [], "free_faces": 1432, "cracks": [],
            "free_edges": [], "counts": {"coincident": 20, "duplicate_elements": 0, "cracks": 0, "free_edges": 0}, "units": {"length": "mm"}});
        app.reply =
            Some(Reply { command: "mesh.check.duplicates".into(), label: "Check Duplicates".into(), params: json!({}), value, can_rerun: true });
        let t = Tokens::get(false);
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| show(&mut app, ui, &t));
        out.textures_delta.clear();
        for row in ["Coincident nodes", "Duplicate elements", "Crack faces", "Free edges", "Free faces", "Tolerance"] {
            assert!(solidcraft_ui_registry::rect_of(&format!("dialog:control:{row}")).is_some(), "{row}");
        }
        let mm = |x: f64| format!("{} mm", crate::describe::quantity(sig3(x)));
        assert_eq!(finding("coincident", &json!([3001, 38, 0.0]), &mm, 5.39e-5), "3001 and 38, 0 mm apart");
        assert_eq!(finding("coincident", &json!([3100, 1950, 1.78e-15]), &mm, 5.39e-5), "3100 and 1950, 0 mm apart");
        assert_eq!(finding("free_edges", &json!([4, 9]), &mm, 5.39e-5), "4, 9");
        assert_eq!(finding("cracks", &json!({"element": 7, "face": 2}), &mm, 5.39e-5), "element 7, face 2");
        assert_eq!(key_label("shell_free_edges"), "Shell free edges");
    }

    /// S-parameters open as a chart: both of the port's curves with their keys, and the numbers under it.
    #[test]
    fn s_parameters_show_as_a_chart_with_their_numbers() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let point = |f: f64, s11: f64| json!({"frequency": f, "db": [[s11, -0.1], [-0.1, s11]], "phase": [[10.0, 170.0], [170.0, 10.0]]});
        let value =
            json!({"step": "Sweep", "stale": true, "ports": [1, 2], "modes": ["TE10", "TE10"], "points": [point(8.0e9, -20.0), point(9.0e9, -31.5)]});
        app.reply = Some(Reply { command: "results.sparameters".into(), label: "S-Parameters".into(), params: json!({}), value, can_rerun: true });
        let texts = shown_texts(&mut app);
        for row in ["Step", "S-parameter", "Quantity", "S11", "S21"] {
            assert!(solidcraft_ui_registry::rect_of(&format!("dialog:control:{row}")).is_some(), "{row}");
        }
        assert!(texts.iter().any(|x| x.contains("-31.5")), "{texts:?}");
        assert!(texts.iter().any(|x| x.contains("has changed since")), "a stale result says so: {texts:?}");
    }

    /// `results.sparameters` run in the app opens the chart's card, which names its step and stays on it.
    #[test]
    fn s_parameters_asked_for_open_their_card() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let corners = json!([[0, 0, 0], [1, 0, 0], [1, 0.5, 0], [0, 0.5, 0], [0, 0, 1], [1, 0, 1], [1, 0.5, 1], [0, 0.5, 1]]);
        let faces = json!({"1": "z0", "2": "z1", "3": "y0", "4": "x1", "5": "y1", "6": "x0"});
        let sides: Vec<Value> = ["x0", "x1", "y0", "y1"].iter().map(|f| json!({"body": "Box", "face": f})).collect();
        // A 1 m × 0.5 m guide at 1.5 times its TE10 cut-off, c / 2a.
        let f = 2.25e8;
        for (id, params) in [
            ("model.units", json!({"system": "m-kg-s-N-Pa"})),
            ("mesh.block", json!({"body": "Box", "kind": "tet4", "corners": corners, "divisions": [2, 1, 2], "faces": faces})),
            ("model.set.create", json!({"name": "all", "geometry": [{"body": "Box"}]})),
            ("model.set.create", json!({"name": "sides", "geometry": sides})),
            ("model.set.create", json!({"name": "in", "geometry": [{"body": "Box", "face": "z0"}]})),
            ("model.set.create", json!({"name": "out", "geometry": [{"body": "Box", "face": "z1"}]})),
            ("model.material.create", json!({"name": "Air", "electromagnetic": {}})),
            ("model.section.create", json!({"name": "air", "set": "all", "material": "Air", "kind": {"type": "solid"}})),
            ("model.boundary_condition.create", json!({"name": "pec", "type": "perfect_conductor", "target": {"set": "sides"}})),
            ("model.boundary_condition.create", json!({"name": "p1", "type": "waveguide_port", "target": {"set": "in"}, "port": 1})),
            ("model.boundary_condition.create", json!({"name": "p2", "type": "waveguide_port", "target": {"set": "out"}, "port": 2})),
            (
                "model.step.create",
                json!({"name": "Sweep", "procedure": {"type": "driven", "start_hz": f, "stop_hz": f}, "boundary_conditions": ["pec", "p1", "p2"]}),
            ),
            ("solve.driven", json!({"step": "Sweep"})),
            ("results.sparameters", json!({})),
        ] {
            app.run(id, params).unwrap_or_else(|e| panic!("{id}: {e}"));
        }
        let reply = app.reply.as_ref().expect("the reply's card");
        assert_eq!((reply.command.as_str(), &reply.params["step"]), ("results.sparameters", &json!("Sweep")));
        app.run("results.sparameters", json!({"step": ""})).unwrap();
        assert_eq!(app.reply.as_ref().unwrap().params["step"], "Sweep", "a picker left blank");
        let texts = shown_texts(&mut app);
        assert!(texts.iter().any(|x| x == "Sweep") && texts.iter().any(|x| x.contains("S21")), "{texts:?}");
    }

    /// A3-18: "Run again" is the kit's ordinary button, as tall and as rounded as the others,
    /// not its small square one.
    #[test]
    fn run_again_is_the_kits_ordinary_button() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.reply =
            Some(Reply { command: "model.info".into(), label: "Model Info".into(), params: json!({}), value: json!({"nodes": 1}), can_rerun: true });
        let t = Tokens::get(false);
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| show(&mut app, ui, &t));
        out.textures_delta.clear();
        let button = solidcraft_ui_registry::rect_of("dialog:button::Run again").expect("the Run again button");
        let height = solidcraft_theme::Tokens::get().control_height;
        assert!(button.height() >= height - 0.5, "Run again is {} pt tall, the kit's buttons {height}", button.height());
    }

    /// The requirements that need a look come first; a click shows the governing node in the step's
    /// contour, with the table still open; an edit of the model reads them again.
    #[test]
    fn requirements_lead_with_what_is_not_met() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run_script(&fieldcraft_engine::sample::cantilever_mesh()).unwrap();
        let step = app.session.model.steps()[0].name.clone();
        let field = |name: &str, limit: f64| json!({"name": name, "quantity": {"type": "field", "field": "displacement", "take": "max"}, "bound": "max", "limit": limit, "steps": [step]});
        app.run("model.requirement.create", field("Loose", 1e6)).unwrap();
        app.run("model.requirement.create", field("Tight", 1e-9)).unwrap();
        app.run("results.requirements", json!({})).unwrap();
        let rows = |app: &ModelApp| -> Vec<(String, String)> {
            let v = &app.reply.as_ref().expect("the table is open").value;
            requirement_rows(v).iter().map(|r| (r["requirement"].as_str().unwrap().into(), r["status"].as_str().unwrap().into())).collect()
        };
        assert!(rows(&app).iter().all(|(_, s)| s == "not_evaluated"), "nothing is solved");
        app.run("solve.static", json!({"step": step})).unwrap();
        app.run("results.requirements", json!({})).unwrap();
        assert_eq!(rows(&app), [("Tight".into(), "not_met".into()), ("Loose".into(), "met".into())]);
        let v = app.reply.as_ref().unwrap().value.clone();
        let line = requirement_line(&json!({"value": 151.0, "bound": "max", "limit": 200.0, "factor": 1.5, "unit": "MPa", "margin": -0.117}));
        assert!(line.contains(", at most ") && line.contains(" with factor 1.5; margin ") && line.ends_with("11.7\u{a0}%"), "{line}");
        assert_eq!(summary("results.requirements", &v), "1 met, 1 not met, 0 not evaluated");
        let t = Tokens::get(false);
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| show(&mut app, ui, &t));
        out.textures_delta.clear();

        let node = u32::try_from(requirement_rows(&v)[0]["node"].as_u64().unwrap()).unwrap();
        show_governing(&mut app, "Tight", &step, node, None);
        let view = app.session.results_view.as_ref().unwrap();
        assert_eq!(view.contour, Some(fieldcraft_engine::results::Field::Displacement));
        assert_eq!(app.probe.as_ref().map(|p| p.node), Some(node));
        assert_eq!(rows(&app).len(), 2, "the table stays open");

        let load = app.session.model.loads().keys().next().unwrap().clone();
        app.run("model.step.activate", json!({"step": step, "loads": [load], "active": false})).unwrap();
        assert!(rows(&app).iter().all(|(_, s)| s == "not_evaluated"), "a changed model has no answer until it is solved");
    }

    #[test]
    fn summaries_are_sentences() {
        let check = json!({"ready": false, "errors": 2, "warnings": 1, "diagnostics": []});
        assert_eq!(summary("model.check", &check), "2 errors, 1 warning");
        assert_eq!(summary("model.check", &json!({"errors": 0, "warnings": 0})), "ready to solve, no issues");
        let activity = json!({"boundary_conditions": {"Clamp": ["Load"]}, "loads": {}, "steps": [{"name": "Load"}]});
        assert_eq!(summary("model.activity", &activity), "1 step, 1 boundary condition, 0 loads");
        assert_eq!(summary("geometry.bodies", &json!([])), "no bodies (open a design first)");
        assert_eq!(summary("geometry.bodies", &json!([{}, {}])), "2 bodies");
        assert_eq!(summary("mesh.info", &json!({"dofs": 945, "modes": [1, 2], "x": {"y": 1}})), "Details in the panel");
        let solved = json!({"dofs": 115665, "max_displacement": {"node": 17, "value": 0.0506333}, "max_von_mises": {"node": 3, "value": 1368.07}});
        assert_eq!(
            summary_in("solve.static", &solved, &DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS)),
            "max |U| 0.05063 mm, max Mises 1,368 MPa, 115,665 DOFs"
        );
        assert_eq!(summary("any", &json!({"summary": "a\nb"})), "a b");
        assert_eq!(summary("any", &json!({})), "Nothing to report");
        assert!(summary("any", &json!({"summary": "x".repeat(500)})).chars().count() <= MAX_LINE + 1);
    }

    /// A grid solve's peak says where it is: the point, the face it is on, and under a stress how full its cell is.
    #[test]
    fn a_grid_solves_peak_says_where_it_is() {
        let mm = DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS);
        let peak = json!({"value": 213.4, "at": [12.5, 1e-14, 40.0], "body": "Bracket", "face": "F3:side", "fraction": 0.3725});
        let place = |body: &str, face: &str| format!("{face} of {body}");
        // Round-off in a coordinate is 0; a stress says how much of its cell holds material.
        let rows = |stress| peak_place(&peak, stress, Some(&mm), &place);
        let (at, on) = (("at", "12.50, 0, 40.00 mm".to_string()), ("on", "F3:side of Bracket".to_string()));
        assert_eq!(rows(true), [at.clone(), on.clone(), ("cell filled", "37.25 %".into())]);
        assert_eq!(rows(false), [at, on]);
        // A mesh solve's peak is at a node: its row names it, and no row follows.
        assert!(peak_place(&json!({"node": 17, "value": 0.05}), true, Some(&mm), &place).is_empty());
    }

    /// The reply shown in a panel high enough for all of it: every text it draws.
    fn shown_texts(app: &mut ModelApp) -> Vec<String> {
        shown_with(app, &[])
    }

    /// [`shown_texts`] once each of `sections` was clicked, in this order.
    fn shown_with(app: &mut ModelApp, sections: &[&str]) -> Vec<String> {
        let t = Tokens::get(false);
        let ctx = egui::Context::default();
        let mut frame = |events: Vec<egui::Event>| {
            let mut out = ctx.run_ui(egui::RawInput { events, ..Default::default() }, |ui| {
                ui.allocate_ui(vec2(320.0, 2000.0), |ui| show(app, ui, &t));
            });
            out.textures_delta.clear();
            crate::components::test_support::texts(&out.shapes.into_iter().map(|c| c.shape).collect::<Vec<_>>())
        };
        frame(Vec::new());
        for section in sections {
            let pos =
                solidcraft_ui_registry::rect_of(&format!("dialog:section:{section}")).unwrap_or_else(|| panic!("no section {section}")).center();
            frame(vec![egui::Event::PointerMoved(pos)]);
            for pressed in [true, false] {
                frame(vec![egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() }]);
            }
            frame(Vec::new());
        }
        frame(Vec::new())
    }

    fn bar_with_motor() -> fieldcraft_engine::Session {
        let mut s = fieldcraft_engine::Session::default();
        for (command, params) in [
            (
                "mesh.block",
                json!({"body": "Bar", "kind": "hex8", "divisions": [4, 1, 1],
                    "corners": [[0,0,0],[200,0,0],[200,20,0],[0,20,0],[0,0,20],[200,0,20],[200,20,20],[0,20,20]]}),
            ),
            ("model.set.create", json!({"name": "bar", "geometry": [{"body": "Bar"}]})),
            ("model.material.create", json!({"name": "Steel", "density": 7.85e-9})),
            ("model.section.create", json!({"name": "Bar", "set": "bar", "material": "Steel", "kind": {"type": "solid"}})),
            ("model.reference_point.create", json!({"name": "RP", "xyz": [100, 10, 10]})),
            ("model.mass.create", json!({"name": "Motor", "target": {"reference_point": "RP"}, "mass": 1e-4})),
        ] {
            s.execute(command, &params).unwrap();
        }
        s
    }

    #[test]
    fn mass_properties_follow_the_display_but_rerun_with_the_original_inputs() {
        use fieldcraft_model::units::Preset;
        let mut app = ModelApp::new(bar_with_motor());
        let params = json!({"by": "section", "about": [5, 0, 0], "expected": {"mass": 7e-4, "tolerance": 0.05}});
        app.start_job("model.mass", params).unwrap();
        let (send, receive) = std::sync::mpsc::channel();
        app.loading.as_mut().unwrap().waiters.push(send);
        app.set_default_units(DisplaySystem::new(Preset::MKgS));
        app.wait_loaded();
        let report = app.reply.as_ref().unwrap();
        let v = &report.value;
        assert_eq!(receive.try_recv().unwrap()["result"], *v);
        assert_eq!(v["units"]["mass"], "kg");
        assert_eq!(v["units"]["length"], "m");
        let close = |v: &Value, want: f64| assert!((v.as_f64().unwrap() - want).abs() < 1e-12, "{v} vs {want}");
        close(&v["mass"], 0.728);
        close(&v["point_masses"][0]["mass"], 0.1);
        close(&v["groups"][0]["mass"], 0.628);
        close(&v["about"][0], 0.005);
        close(&v["expected"]["mass"], 0.7);
        assert_eq!(v["expected"]["agrees"], true);
        assert!(app.status.as_ref().unwrap().text.contains(" kg, as expected"));
        let rerun = report.params.clone();
        assert_eq!(rerun["about"][0]["unit"], "mm");
        assert_eq!(rerun["expected"]["mass"]["unit"], "t");
        assert!(shown_texts(&mut app).iter().any(|text| text == "Mass [kg]"));

        // Run again in SI, then switch the display a second time before collecting its reply.
        app.run_or_start("model.mass", rerun);
        app.set_default_units(DisplaySystem::new(Preset::MmGMs));
        app.wait_loaded();
        let again = app.reply.as_ref().unwrap();
        assert_eq!(again.value["units"]["mass"], "g");
        close(&again.value["mass"], 728.0);
        close(&again.value["about"][0], 5.0);
        close(&again.value["expected"]["mass"], 700.0);
        assert_eq!(again.value["expected"]["agrees"], true);
    }

    /// Mass Properties shows the numbers with their units, whether the expected mass is met, what is
    /// not counted, and a table each for the sections and the point masses.
    #[test]
    fn mass_properties_show_units_the_expected_mass_and_tables() {
        let mut app = ModelApp::new(bar_with_motor());
        app.open_form("model.mass", json!({"by": "section", "about": [5, 0, 0], "expected": {"mass": 7e-4, "tolerance": 0.05}}));
        app.submit_dialog();
        assert_eq!(app.loading.as_ref().unwrap().command, "model.mass");
        app.wait_loaded();
        let reply = app.reply.clone().expect("the reply is open");
        let line = summary(&reply.command, &reply.value);
        assert_eq!(line, "mass 7.280e-4 t, as expected");
        let texts = shown_texts(&mut app);
        for text in ["7.280e-4 t", "80,000 mm³", "5.000, 0, 0 mm", "Motor", "Bar", "Mass [t]"] {
            assert!(texts.iter().any(|t| t == text), "{text} is not among {texts:?}");
        }
        assert!(texts.iter().any(|t| t.starts_with("Agrees with the expected 7.000e-4 t: +4.000 %")), "{texts:?}");
        for row in ["Mass", "Volume", "Centre of mass", "Ixx, Iyy, Izz", "Ixy, Ixz, Iyz", "Principal moments", "Point P", "Ixx, Iyy, Izz at P"] {
            assert!(solidcraft_ui_registry::rect_of(&format!("dialog:control:{row}")).is_some(), "{row}");
        }

        let mut s = app.session;
        s.execute("model.material.edit", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        let missing = s.execute("model.mass", &json!({"expected": {"mass": 7e-4, "tolerance": 0.05}})).unwrap();
        assert_eq!(summary("model.mass", &missing), "mass 1.000e-4 t, not complete, -85.71 % from the expected mass");
    }

    /// Beside a design, Mass Properties names the bodies without a mesh in the summary. Its Details,
    /// closed at first, hold the rest of the reply: the principal axes, the volume and inertia of each
    /// section and point mass, and the design's bodies beside their meshes.
    #[test]
    fn mass_properties_name_unmeshed_bodies_and_hold_the_rest_in_details() {
        let dir = std::env::temp_dir().join(format!("fc-reply-mass-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let design = dir.join("bars.solidcraft");
        let boxes = json!([
            {"command": "solid.box", "params": {"corner": [0, 0, 0], "length": 200, "width": 20, "height": 20, "body_name": "Bar"}},
            {"command": "solid.box", "params": {"corner": [0, 0, 50], "length": 30, "width": 20, "height": 10, "body_name": "Foot", "operation": "new"}},
            {"command": "solid.box", "params": {"corner": [0, 0, 90], "length": 5, "width": 5, "height": 5, "body_name": "Spare", "operation": "new"}},
        ]);
        std::fs::write(&design, fieldcraft_geometry::script_design(&json!({"commands": boxes}).to_string()).unwrap()).unwrap();
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.run("geometry.open", json!({"path": design.to_string_lossy()})).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        for (command, params) in [
            ("mesh.hex.generate", json!({"body": "Bar", "size": 10})),
            ("mesh.hex.generate", json!({"body": "Foot", "size": 10})),
            ("model.material.create", json!({"name": "Steel", "density": 7.85e-9})),
            ("model.set.create", json!({"name": "bars", "geometry": [{"body": "Bar"}, {"body": "Foot"}]})),
            ("model.section.create", json!({"name": "Bars", "set": "bars", "material": "Steel", "kind": {"type": "solid"}})),
            ("model.reference_point.create", json!({"name": "RP", "xyz": [100, 10, 10]})),
            ("model.mass.create", json!({"name": "Motor", "target": {"reference_point": "RP"}, "mass": 1e-4, "inertia": [1, 2, 3, 0, 0, 0]})),
        ] {
            app.run(command, params).unwrap();
        }
        app.open_form("model.mass", json!({"by": "body"}));
        app.submit_dialog();
        assert_eq!(app.loading.as_ref().unwrap().command, "model.mass");
        app.wait_loaded();

        let shown = |texts: &[String], text: &str| texts.iter().any(|t| t == text);
        let closed = shown_texts(&mut app);
        assert!(shown(&closed, "Bodies of the design without a mesh or a section: Spare"), "{closed:?}");
        assert!(shown(&closed, "DETAILS") && !shown(&closed, "Principal axis 1") && !shown(&closed, "Design mass"), "{closed:?}");

        let open = shown_with(&mut app, &["Details"]);
        for text in ["Principal axis 1", "Principal axis 2", "Principal axis 3", "Elements", "DESIGN AND MESH, ALL BODIES"] {
            assert!(shown(&open, text), "{text} is not among {open:?}");
        }
        let all = shown_with(&mut app, &["Details", "Design and mesh, all bodies"]);
        for text in ["Design volume", "86,000 mm³", "Mesh mass", "6.751e-4 t", "Mass difference", "Centre distance"] {
            assert!(shown(&all, text), "{text} is not among {all:?}");
        }
        let design = shown_with(&mut app, &["Details", "Design and mesh in detail"]);
        for text in ["Foot", "6,000 mm³", "4.710e-5 t", "15.00, 10.00, 55.00 mm", "0 %", "0 mm"] {
            assert!(shown(&design, text), "{text} is not among {design:?}");
        }
        // Foot: m (b² + c²)/12 = 4.71e-5 · 500/12 t·mm².
        let bodies = shown_with(&mut app, &["Details", "Bodies in detail"]);
        for text in ["Foot", "6,000 mm³", "0.001962, 0.003925, 0.005102 t·mm²"] {
            assert!(shown(&bodies, text), "{text} is not among {bodies:?}");
        }
        let points = shown_with(&mut app, &["Details", "Point masses in detail"]);
        assert!(shown(&points, "Motor") && shown(&points, "1.000, 2.000, 3.000 t·mm²"), "{points:?}");
    }

    /// Only round-off between the centres of a body and its mesh reads as 0, however far from the
    /// origin the body is.
    #[test]
    fn centers_far_from_the_origin_keep_their_distance() {
        let at = |x: f64, d: f64| {
            center_distance(&json!({"center_of_mass": [x, 0.0, 0.0], "mesh_center_of_mass": [x + d, 0.0, 0.0], "center_distance": d}))
        };
        for x in [0.0, 100.0, 1e8, -1e8] {
            assert_eq!(at(x, 0.05), Some(0.05), "at {x}");
        }
        // One unit in the last place of the coordinate.
        assert_eq!((at(1e8, 1.5e-8), at(100.0, 1.4e-14)), (Some(0.0), Some(0.0)));
        // Without a density there is no centre and no distance.
        assert_eq!(center_distance(&json!({"center_of_mass": null, "mesh_center_of_mass": null, "center_distance": null})), None);
    }

    /// A grid solve run from its form opens its summary beside the result, read from its reply.
    #[test]
    fn a_grid_solve_from_its_form_shows_its_summary() {
        let mut app = ModelApp::new(crate::results::tests::hanging_block());
        app.open_form(GRID_SOLVE, json!({"cell_size": 5, "degree": 2, "max_dofs": 4000}));
        app.submit_dialog();
        assert_eq!(app.reply.as_ref().map(|r| r.command.as_str()), Some(GRID_SOLVE), "the summary is open");
        let ctx = egui::Context::default();
        // In the window the result is on show, and the summary's card is above the results card. The cards
        // take the heights of what they drew over a few frames; the summary's card gets what the results
        // card leaves of the column, which in a window this high is room for its first rows.
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(1600.0, 1000.0));
        for _ in 0..8 {
            let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), ..Default::default() }, |ui| app.ui(ui));
            out.textures_delta.clear();
        }
        assert_eq!(app.ui.workspace, fieldcraft_engine::catalogue::Workspace::Results);
        let card = app.layout.get("context:reply").copied().expect("the summary's card is open");
        let row = solidcraft_ui_registry::rect_of("dialog:control:Material").expect("the summary is drawn in the window");
        assert!(card.contains_rect(row), "{row:?} in {card:?}");
        // Every row reads a key the command's reply has.
        shown_texts(&mut app);
        let rows = ["Step", "Body", "Material", "Max |U|", "Max Mises", "at", "on", "cell filled", "Applied force", "Reaction force"];
        let grid = ["Cell size", "Degree", "Refinement levels", "Adaptive rounds", "Unknowns", "Solved by"];
        let held = ["Volume in the cells", "Volume of the body", "Strain energy"];
        for row in rows.iter().chain(&grid).chain(&held) {
            assert!(solidcraft_ui_registry::rect_of(&format!("dialog:control:{row}")).is_some(), "{row}");
        }
        let drawn: Vec<String> = solidcraft_ui_registry::rects("").into_iter().map(|(name, _)| name).collect();
        assert!(drawn.iter().any(|name| name.contains("fc_reply_solve_reactions")), "{drawn:?}");
    }

    /// A grid solve of several bodies lists them, their bonds and the reactions by body.
    #[test]
    fn a_grid_solve_of_several_bodies_lists_them_and_their_bonds() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let value = json!({
            "step": "Load",
            "bodies": ["Base", "Cap"],
            "unknowns": 66495,
            "parts": [
                {"body": "Base", "material": "Steel", "cell_size": 11.4, "unknowns": 7068},
                {"body": "Cap", "material": "Bronze", "cell_size": 2.3, "unknowns": 59427},
            ],
            "bonds": [{"name": "Base to Cap", "found": true, "grip": "bonded", "area": 187.4}],
            "reactions": [{"body": "Base", "face": "F1:bottom", "force": [-200.0, 0.0, 500.0]}],
            "warnings": [],
        });
        app.reply =
            Some(Reply { command: GRID_SOLVE.into(), label: "Solve Static Step on a Grid".into(), params: json!({}), value, can_rerun: false });
        let texts = shown_texts(&mut app);
        let drawn: Vec<String> = solidcraft_ui_registry::rects("").into_iter().map(|(name, _)| name).collect();
        for table in ["fc_reply_solve_bodies", "fc_reply_solve_bonds", "fc_reply_solve_reactions"] {
            assert!(drawn.iter().any(|name| name.contains(table)), "{table} is not drawn: {drawn:?}");
        }
        // Of several bodies a face is named with its body: no design is open, so by its own name.
        assert!(texts.iter().any(|text| text == "F1:bottom of Base"), "{texts:?}");
        // Bonds the solve found are headed so; the model's own are headed "Bonds".
        let headed = |texts: &[String], title: &str| texts.iter().any(|text| text.eq_ignore_ascii_case(title));
        assert!(headed(&texts, "Bonds found") && !headed(&texts, "Bonds") && texts.iter().any(|text| text == "Base to Cap"), "{texts:?}");
        if let Some(reply) = app.reply.as_mut() {
            reply.value["bonds"] = json!([{"name": "Glue", "found": false, "grip": "bonded", "area": 187.4}]);
        }
        let texts = shown_texts(&mut app);
        assert!(headed(&texts, "Bonds") && !headed(&texts, "Bonds found"), "{texts:?}");
        // The names are in the Bodies table, and no row repeats them.
        assert!(solidcraft_ui_registry::rect_of("dialog:control:Body").is_none(), "{drawn:?}");
    }

    /// A change of the default units closes a kept summary, whose numbers are in the units before, and reads a live reply again.
    #[test]
    fn a_kept_reply_follows_a_change_of_the_default_units() {
        use fieldcraft_model::units::{DisplaySystem, Preset};
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let kept = |command: &str| Reply {
            command: command.into(),
            label: String::new(),
            params: json!({}),
            value: json!({"kept": true}),
            can_rerun: false,
        };
        let other =
            |app: &ModelApp| Preset::ALL.into_iter().map(DisplaySystem::new).find(|units| units != app.session.units()).expect("another preset");
        app.reply = Some(kept(GRID_SOLVE));
        // The units it is shown in already: nothing changes, and it stays.
        app.set_default_units(app.session.units().clone());
        assert_eq!(app.reply, Some(kept(GRID_SOLVE)));
        app.set_default_units(other(&app));
        assert_eq!(app.reply, None, "a summary kept with the labels of other units");
        // A reply that reads the model is read again, so its numbers are in the new units.
        assert!(LIVE.contains(&"model.check"));
        app.reply = Some(kept("model.check"));
        app.set_default_units(other(&app));
        let read = app.reply.as_ref().map(|r| (r.command.as_str(), r.value.get("kept").is_some()));
        assert_eq!(read, Some(("model.check", false)), "the check was not read again");
    }

    /// A CAD file's import notes are counted on the status line, never quoted there (#1480).
    #[test]
    fn import_notes_are_counted_and_say_whether_to_act() {
        let note = |level: &str| json!({"level": level, "text": format!("a {level} note"), "solids": [], "details": ["raw"]});
        let handled = json!({"bodies": ["A", "B"], "import_notes": [note("info"), note("info")]});
        assert_eq!(import_headline(&import_notes(&handled)).unwrap(), "2 notes on the file, nothing to act on (details in the panel)");
        assert_eq!(summary("geometry.open", &handled), "2 bodies; 2 notes on the file, nothing to act on");
        let check = json!({"bodies": ["A"], "import_notes": [note("check"), note("info")]});
        assert_eq!(import_headline(&import_notes(&check)).unwrap(), "2 notes on the file, 1 to check before meshing (details in the panel)");
        assert!(import_notes(&check)[0].check && !import_notes(&check)[1].check);
        assert_eq!(import_headline(&import_notes(&json!({"bodies": ["A"]}))), None);
        assert_eq!(summary("geometry.open", &json!({"bodies": ["A"], "import_notes": []})), "1 body");
    }

    #[test]
    fn deck_read_notice_describes_imported_history() {
        assert_eq!(
            deck_read_notice(&serde_json::json!({"steps": 1})),
            "Model data and 1 analysis step imported; review unread keywords and warnings before solving."
        );
        assert_eq!(
            deck_read_notice(&serde_json::json!({"steps": 3})),
            "Model data and 3 analysis steps imported; review unread keywords and warnings before solving."
        );
    }

    #[test]
    fn deck_read_notice_keeps_model_only_text_without_history() {
        assert_eq!(
            deck_read_notice(&serde_json::json!({"steps": 0})),
            "Model data only. Analysis history was not imported; review unread keywords and warnings before solving."
        );
        assert_eq!(
            deck_read_notice(&serde_json::json!({"history_imported": false})),
            "Model data only. Analysis history was not imported; review unread keywords and warnings before solving."
        );
    }

    #[test]
    fn model_level_diagnostics_lead_to_their_fix() {
        let mut s = fieldcraft_engine::Session::default();
        let check = s.execute("model.check", &json!({})).unwrap();
        let messages: Vec<&str> = check["diagnostics"].as_array().unwrap().iter().filter_map(|d| d["message"].as_str()).collect();
        assert!(messages.len() >= 2, "{check}");
        for m in messages {
            assert!(model_fix(m).is_some(), "no fix for `{m}`");
        }
    }
}
