//! `study.run`: a parameter study. Each value is put into the parameters of ordinary commands that edit the model, the
//! model is solved, and chosen numbers of ordinary replies are tabulated against the value.
//!
//! Every point runs on its own copy of the session, so the points do not see each other, the model and its results stay as
//! they were, and a point that fails (an edit refused, a solve that does not converge) is a row of the table saying why
//! rather than the end of the study. Cancelling ends the study.

use serde::Deserialize;
use serde_json::{Map, Value, json};

use super::results::{Cell, Table, titled};
use super::{file_param, opt, req};
use crate::requirement::Requirement;
use crate::schema::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, find_command};

/// Points of a study at most: each one is a solve.
pub const MAX_POINTS: usize = 200;
/// Edits per point, and outputs per point, at most.
pub const MAX_COMMANDS: usize = 50;
/// The text in an edit's parameters that a point's value replaces.
pub const PLACEHOLDER: &str = "$value";
/// Warnings kept per point, and the length errors and names are cut to.
const MAX_WARNINGS: usize = 20;
const MAX_TEXT: usize = 500;
const MAX_NAME: usize = 100;

pub const RUN: CommandSpec = CommandSpec {
    id: "study.run",
    label: "Run Parameter Study",
    params: r#"{"parameter"?: "Tip force", "values": [1, 2, "0.5 kN"] | "range": {"from": 1, "to": 5, "count": 5} (ends included, evenly spaced), "edits": [{"command": "model.load.edit", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, "$value"]}}], "solve"?: {"command": "solve.run", "params": {}}, "outputs": [{"name": "deflection", "command"?: "solve.probe", "params"?: {…}, "value": "/max_displacement/value", "unit"?: "/units/displacement"}], "path"?: "study.csv"} — solves the model once per value and tabulates chosen results against it. For each value, on a copy of the model: runs `edits` (commands that change the model or its mesh, as from this state, with every "$value" in their parameters replaced by the value; a bare number is in the display units, a string carries its own), then `solve` (any solve.* solver, solve.run by default), then reads each output: the number at the JSON pointer `value` in the reply of its results.* or solve.probe, solve.history, model.info or mesh.quality `command`, or in the solve's reply when it names none. `unit` points at the text of the number's unit. The model and its results stay as they were. A point that fails is a row with the command and its error, and the study goes on; at most 200 points, 50 edits and 50 outputs. Replies {parameter, points: [{value, status: "completed" | "diverged" | "incomplete" (it stopped at a limit) | "failed", failed_at?, error?, within_study_envelope? (a fluid solve's sampled validity), warnings, outputs: {name: number | null}, missing?}], completed, failed, csv}; an output that is not in the reply is null and listed in `missing` with the reason. `path` writes the table as CSV. No command in a study may name a file of its own"#,
    form: Some(super::forms::STUDY_RUN),
    kind: CommandKind::Session,
    requires: &[Requirement::Step],
    run,
};

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct Call {
    command: String,
    #[serde(default)]
    params: Map<String, Value>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct Output {
    name: String,
    command: Option<String>,
    #[serde(default)]
    params: Map<String, Value>,
    value: String,
    unit: Option<String>,
}

#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
struct Range {
    from: f64,
    to: f64,
    count: usize,
}

/// What a command does in a study.
#[derive(Clone, Copy, PartialEq)]
enum Role {
    Edit,
    Solve,
    Output,
}

fn cut(s: &str, max: usize) -> String {
    s.chars().take(max).collect()
}

/// Refuse a command that does not fit its `role`, or that names a file: every point would read or write the same one.
fn check_call(input: &fieldcraft_model::DisplaySystem, path: &str, command: &str, params: &Map<String, Value>, role: Role) -> Result<()> {
    let spec = find_command(command).ok_or_else(|| EngineError::invalid(path, format!("unknown command `{}`", cut(command, MAX_NAME))))?;
    let solves = crate::solver_diagnostic::is_solve(spec.id);
    let other = ["model.units", "file.", "edit.", "study.", "deck.", "solve.", "results.", "view."];
    let (fits, wants) = match role {
        Role::Edit => (
            spec.kind == CommandKind::Model && !other.iter().any(|p| spec.id.starts_with(p)),
            "a command that changes the model, its geometry or its mesh",
        ),
        Role::Solve => (solves, "a solver (solve.run, solve.static, …)"),
        Role::Output => (
            spec.id.starts_with("results.") || matches!(spec.id, "solve.probe" | "solve.history" | "model.info" | "mesh.quality"),
            "a results.* command, solve.probe, solve.history, model.info or mesh.quality",
        ),
    };
    if !fits {
        return Err(EngineError::invalid(path, format!("must be {wants}, not {}", spec.id)));
    }
    crate::check_keys(spec, &Value::Object(params.clone())).map_err(|e| EngineError::invalid(path, e.to_string()))?;
    if role == Role::Solve && params.get("estimate").is_some_and(|v| *v == Value::Bool(true)) {
        return Err(EngineError::invalid(path, format!("{} with `estimate` solves nothing: leave it out", spec.id)));
    }
    let file = spec.form.unwrap_or_default().iter().find(|f| matches!(f.kind, Kind::Path { .. }) && params.get(f.key).is_some_and(|v| !v.is_null()));
    if let Some(f) = file {
        let why = format!("{} may not name a file (`{}`) in a study: every point would use the same one", spec.id, f.key);
        return Err(EngineError::invalid(path, why));
    }
    // What an edit's parameters are is known only with the value in them.
    if role != Role::Edit
        && let Some(form) = spec.form
    {
        // As the command reads them: a value with its unit is a number by then.
        let read = crate::units::convert_params(form, &Value::Object(params.clone()), input, input)
            .map_err(|e| EngineError::invalid(path, format!("{}: {e}", spec.id)))?;
        if let Some(problem) = crate::schema::problems(form, &read).into_iter().next() {
            return Err(EngineError::invalid(path, format!("{}: {}", spec.id, problem.for_agents())));
        }
    }
    Ok(())
}

/// `v` with every [`PLACEHOLDER`] replaced by `value`, counting them.
fn substitute(v: &Value, value: &Value, found: &mut usize) -> Value {
    match v {
        Value::String(s) if s == PLACEHOLDER => {
            *found += 1;
            value.clone()
        }
        Value::Array(a) => Value::Array(a.iter().map(|x| substitute(x, value, found)).collect()),
        Value::Object(o) => Value::Object(o.iter().map(|(k, x)| (k.clone(), substitute(x, value, found))).collect()),
        v => v.clone(),
    }
}

/// The study's values, from `values` or `range`.
fn values(p: &Value) -> Result<Vec<Value>> {
    let values = match (opt::<Vec<Value>>(p, "values")?, opt::<Range>(p, "range")?) {
        (Some(v), None) => v,
        (None, Some(r)) => {
            if !(r.from.is_finite() && r.to.is_finite() && (r.to - r.from).is_finite()) {
                return Err(EngineError::invalid("range", "must go between two finite numbers"));
            }
            if !(2..=MAX_POINTS).contains(&r.count) {
                return Err(EngineError::invalid("range/count", format!("must be 2 to {MAX_POINTS} points")));
            }
            let last = (r.count - 1) as f64;
            // The last point is `to` itself, not what the step rounds to.
            (0..r.count).map(|i| if i + 1 == r.count { json!(r.to) } else { json!(r.from + (r.to - r.from) * (i as f64 / last)) }).collect()
        }
        _ => return Err(EngineError::Params("give either `values` or `range`".into())),
    };
    if !(1..=MAX_POINTS).contains(&values.len()) {
        return Err(EngineError::invalid("values", format!("must be 1 to {MAX_POINTS} values, not {}", values.len())));
    }
    match values.iter().position(|v| !(v.is_number() || v.as_str().is_some_and(|s| !s.trim().is_empty() && s.len() <= MAX_NAME))) {
        Some(i) => Err(EngineError::invalid(format!("values/{i}"), "must be a number, or a text such as \"2 m/s\"")),
        None => Ok(values),
    }
}

/// What one point gave.
struct Point {
    reply: Value,
    status: &'static str,
    /// Per output: its number and its unit.
    outputs: Vec<(Option<f64>, Option<String>)>,
    /// Why the point failed, or what it lacks.
    note: String,
}

/// The replies of the solved steps in a solver's reply: solve.run lists them, any other solver gives its own.
fn summaries(reply: &Value) -> Vec<&Value> {
    match reply.get("steps").and_then(Value::as_array) {
        Some(steps) => steps.iter().filter_map(|s| s.get("summary")).collect(),
        None => vec![reply],
    }
}

/// How a point's solves ended: a flow that blew up `diverged`; one that stopped before its end, at a limit on its
/// increments or its work, is `incomplete`.
fn ended(summaries: &[&Value]) -> &'static str {
    // The finite-volume solver's reasons ([`fieldcraft_fv::result::StopReason`]); a steady rule's own stop is an end.
    let stopped = |r: &Value, reasons: &[&str]| r["stop"]["reason"].as_str().is_some_and(|s| reasons.contains(&s));
    if summaries.iter().any(|r| r["execution"] == "diverged" || stopped(r, &["unstable"])) {
        "diverged"
    } else if summaries.iter().any(|r| r["completed"] == false || stopped(r, &["limit", "cancelled"])) {
        "incomplete"
    } else {
        "completed"
    }
}

/// The table's header of these columns, a repeated one numbered: a name with its unit can be another column's name.
fn header(columns: impl Iterator<Item = String>) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for column in columns {
        let again = (2..).map(|n| format!("{column} ({n})"));
        let own = std::iter::once(column.clone()).chain(again).find(|c| !out.contains(c));
        out.push(own.unwrap_or(column));
    }
    out
}

fn point(base: &Session, value: &Value, edits: &[Call], solve: &Call, outputs: &[Output]) -> Result<Point> {
    let mut s = base.clone();
    let failed = |command: &str, e: &EngineError| {
        let error = cut(&e.to_string(), MAX_TEXT);
        let nulls: Map<String, Value> = outputs.iter().map(|o| (o.name.clone(), Value::Null)).collect();
        Point {
            reply: json!({"value": value, "status": "failed", "failed_at": command, "error": error, "warnings": [], "outputs": nulls}),
            status: "failed",
            outputs: vec![(None, None); outputs.len()],
            note: format!("{command}: {error}"),
        }
    };
    for edit in edits {
        let params = substitute(&Value::Object(edit.params.clone()), value, &mut 0);
        match s.execute(&edit.command, &params) {
            Ok(_) => {}
            Err(e) if e.is_cancelled() => return Err(e),
            Err(e) => return Ok(failed(&edit.command, &e)),
        }
    }
    let solved = match s.execute(&solve.command, &Value::Object(solve.params.clone())) {
        Ok(r) => r,
        Err(e) if e.is_cancelled() => return Err(e),
        Err(e) => return Ok(failed(&solve.command, &e)),
    };
    let summaries = summaries(&solved);
    let status = ended(&summaries);
    let envelope: Vec<bool> = summaries.iter().filter_map(|r| r["validity"]["within_study_envelope"].as_bool()).collect();
    let warnings: Vec<String> = summaries
        .iter()
        .filter_map(|r| r["warnings"].as_array())
        .flatten()
        .filter_map(Value::as_str)
        .take(MAX_WARNINGS)
        .map(|w| cut(w, MAX_TEXT))
        .collect();

    let mut found = Vec::new();
    let mut missing = Map::new();
    for o in outputs {
        let own = match &o.command {
            None => None,
            Some(command) => match s.execute(command, &Value::Object(o.params.clone())) {
                Ok(r) => Some(r),
                Err(e) if e.is_cancelled() => return Err(e),
                Err(e) => {
                    missing.insert(o.name.clone(), json!(cut(&e.to_string(), MAX_TEXT)));
                    found.push((None, None));
                    continue;
                }
            },
        };
        let reply = own.as_ref().unwrap_or(&solved);
        let number = reply.pointer(&o.value).and_then(Value::as_f64).filter(|x| x.is_finite());
        if number.is_none() {
            let why = match reply.pointer(&o.value) {
                None => "is not in the reply",
                Some(Value::Null) => "is null in the reply",
                Some(_) => "is not a number",
            };
            missing.insert(o.name.clone(), json!(format!("{} {why}", o.value)));
        }
        found.push((number, o.unit.as_ref().and_then(|u| reply.pointer(u)).and_then(Value::as_str).map(|u| cut(u, MAX_NAME))));
    }
    let numbers: Map<String, Value> = outputs.iter().zip(&found).map(|(o, (x, _))| (o.name.clone(), json!(x))).collect();
    let mut notes: Vec<String> = missing.iter().map(|(name, why)| format!("{name}: {}", why.as_str().unwrap_or_default())).collect();
    let mut reply = json!({"value": value, "status": status, "warnings": warnings, "outputs": numbers});
    if !envelope.is_empty() {
        let within = envelope.iter().all(|b| *b);
        reply["within_study_envelope"] = json!(within);
        if !within {
            notes.push("outside the study envelope of its sampled validity".into());
        }
    }
    if !missing.is_empty() {
        reply["missing"] = Value::Object(missing);
    }
    Ok(Point { reply, status, outputs: found, note: notes.join("; ") })
}

/// The table's columns after the parameter and the outputs: how the point ended, and why.
const TABLE_COLUMNS: [&str; 2] = ["status", "note"];

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let parameter = opt::<String>(p, "parameter")?.map(|n| cut(n.trim(), MAX_NAME)).filter(|n| !n.is_empty()).unwrap_or_else(|| "value".into());
    let values = values(p)?;
    let edits: Vec<Call> = req(p, "edits")?;
    let solve = opt::<Call>(p, "solve")?.unwrap_or_else(|| Call { command: "solve.run".into(), params: Map::new() });
    let outputs: Vec<Output> = req(p, "outputs")?;
    // Everything the call itself has wrong is refused before the first solve.
    for (key, n) in [("edits", edits.len()), ("outputs", outputs.len())] {
        if !(1..=MAX_COMMANDS).contains(&n) {
            return Err(EngineError::invalid(key, format!("must be 1 to {MAX_COMMANDS}, not {n}")));
        }
    }
    let input = s.input_units().clone();
    let mut uses = 0;
    for (i, e) in edits.iter().enumerate() {
        check_call(&input, &format!("edits/{i}/command"), &e.command, &e.params, Role::Edit)?;
        substitute(&Value::Object(e.params.clone()), &Value::Null, &mut uses);
    }
    if uses == 0 {
        return Err(EngineError::invalid("edits", format!("must use the study's value somewhere: write \"{PLACEHOLDER}\" where it goes")));
    }
    check_call(&input, "solve/command", &solve.command, &solve.params, Role::Solve)?;
    // The table's own columns, which no other may be named as.
    if TABLE_COLUMNS.contains(&parameter.as_str()) {
        return Err(EngineError::invalid("parameter", format!("must not be `{parameter}`, a column the table has of its own")));
    }
    let mut names = vec![parameter.as_str()];
    names.extend(TABLE_COLUMNS);
    for (i, o) in outputs.iter().enumerate() {
        if o.name.trim().is_empty() || o.name.len() > MAX_NAME || names.contains(&o.name.as_str()) {
            return Err(EngineError::invalid(
                format!("outputs/{i}/name"),
                format!("must be a name of its own, not `status` or `note`, at most {MAX_NAME} bytes"),
            ));
        }
        names.push(&o.name);
        if let Some(command) = &o.command {
            check_call(&input, &format!("outputs/{i}/command"), command, &o.params, Role::Output)?;
        } else if !o.params.is_empty() {
            return Err(EngineError::invalid(format!("outputs/{i}/params"), "belong to a `command`; without one the solve's reply is read"));
        }
        for (key, pointer) in [("value", Some(&o.value)), ("unit", o.unit.as_ref())] {
            if pointer.is_some_and(|p| !p.starts_with('/')) {
                return Err(EngineError::invalid(format!("outputs/{i}/{key}"), "must be a JSON pointer such as /max_displacement/value"));
            }
        }
    }
    let path = match p.get("path") {
        Some(_) => Some(file_param(s, p, "path", fieldcraft_io::roots::Access::Write)?),
        None => None,
    };

    // The points start from the model alone, and leave no trace of their own outside the reply.
    let mut base = s.clone();
    base.results.clear();
    base.result_inputs.clear();
    base.results_view = None;
    base.history = Default::default();
    base.crash_journal = false;
    base.solver_diagnostics = None;
    base.origin = None;
    base.usage = None;

    let mut points = Vec::new();
    for (i, value) in values.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        fieldcraft_model::progress::step(&format!("{parameter} {}", shown(value)), i + 1, values.len());
        points.push(point(&base, value, &edits, &solve, &outputs)?);
    }
    fieldcraft_model::progress::check()?;

    let unit = |k: usize| points.iter().find_map(|p| p.outputs.get(k).and_then(|(_, u)| u.clone()));
    let named = outputs.iter().enumerate().map(|(k, o)| titled(&o.name, unit(k).as_deref()));
    let header = header(std::iter::once(parameter.clone()).chain(named).chain(TABLE_COLUMNS.map(String::from)));
    let rows = values
        .iter()
        .zip(&points)
        .map(|(v, p)| {
            let mut row = vec![v.as_f64().map_or_else(|| Cell::Text(shown(v)), Cell::Number)];
            row.extend(p.outputs.iter().map(|(x, _)| x.map_or(Cell::Empty, Cell::Number)));
            row.push(Cell::Text(p.status.into()));
            row.push(if p.note.is_empty() { Cell::Empty } else { Cell::Text(p.note.clone()) });
            row
        })
        .collect();
    let csv = Table { header, rows }.csv();
    let failed = points.iter().filter(|p| p.status == "failed").count();
    let mut reply = json!({
        "parameter": parameter,
        "completed": points.iter().filter(|p| p.status == "completed").count(),
        "failed": failed,
        "points": points.into_iter().map(|p| p.reply).collect::<Vec<_>>(),
        "csv": csv,
    });
    if let Some(path) = path {
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), csv.as_bytes())?;
        reply["path"] = json!(path);
    }
    Ok(reply)
}

/// A value as the table and the progress line show it.
fn shown(v: &Value) -> String {
    v.as_str().map_or_else(|| v.to_string(), str::to_string)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::solve::tests::{cantilever, couette};

    fn force_study(values: Value) -> Value {
        json!({
            "parameter": "Tip force",
            "values": values,
            "edits": [{"command": "model.load.edit", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, "$value"]}}],
            "solve": {"command": "solve.static"},
            "outputs": [{"name": "deflection", "value": "/max_displacement/value"}, {"name": "nodes", "command": "model.info", "value": "/nodes"}],
        })
    }

    /// A linear model's deflection is proportional to its load, and the study leaves the session as it was.
    #[test]
    fn a_linear_response_is_proportional_and_the_session_is_untouched() {
        let mut s = Session::default();
        cantilever(&mut s);
        let single = s.execute("solve.static", &json!({})).unwrap()["max_displacement"]["value"].as_f64().unwrap();
        let (model, journal, revision, undo) = (s.model.clone(), s.journal.len(), s.revision(), s.undo_depth());
        let solved = format!("{:?}", s.solved_steps().collect::<Vec<_>>());
        let r = s.execute(RUN.id, &force_study(json!([-1, -2, -4.0, "0.001 kN"]))).unwrap();
        assert_eq!((r["completed"].clone(), r["failed"].clone()), (json!(4), json!(0)), "{r}");
        for (point, factor) in r["points"].as_array().unwrap().iter().zip([1.0, 2.0, 4.0, 1.0]) {
            let d = point["outputs"]["deflection"].as_f64().unwrap();
            assert!((d - factor * single).abs() < 1e-9 * d, "{point}: {factor} x {single}");
        }
        assert_eq!((s.journal.len(), s.revision(), s.undo_depth()), (journal, revision, undo));
        assert!(s.model == model);
        assert_eq!(format!("{:?}", s.solved_steps().collect::<Vec<_>>()), solved, "its own result stays");
        // The same study again gives the same table.
        assert_eq!(s.execute(RUN.id, &force_study(json!([-1, -2, -4.0, "0.001 kN"]))).unwrap(), r);
    }

    #[test]
    fn a_solve_that_did_not_reach_its_end_is_not_completed() {
        let of = |replies: &[Value]| ended(&replies.iter().collect::<Vec<_>>());
        assert_eq!(of(&[json!({}), json!({"completed": true}), json!({"execution": "completed", "stop": {"reason": "steady"}})]), "completed");
        assert_eq!(of(&[json!({}), json!({"completed": false})]), "incomplete");
        assert_eq!(of(&[json!({"stop": {"reason": "limit"}})]), "incomplete");
        assert_eq!(of(&[json!({"completed": false}), json!({"stop": {"reason": "unstable"}})]), "diverged");
        assert_eq!(of(&[json!({"execution": "diverged"})]), "diverged");
    }

    /// Parameters checked before the solve are read as the command reads them: with their units, and lists as lists.
    #[test]
    fn an_output_takes_what_its_command_takes() {
        let mut s = Session::default();
        cantilever(&mut s);
        let (step, element) = (s.model.steps()[0].name.clone(), *s.model.elements().iter().next().unwrap().0);
        let mut p = force_study(json!([-1]));
        p["outputs"] = json!([{"name": "a", "command": "solve.probe", "params": {"step": step, "at": [["10 mm", 0, 0]], "elements": [element]}, "value": "/nodes/0/von_mises"}]);
        let r = s.execute(RUN.id, &p).unwrap();
        assert!(r["points"][0]["outputs"]["a"].is_number(), "{r}");
    }

    #[test]
    fn a_repeated_column_is_numbered() {
        let columns = ["u [mm]", "u [mm]", "v", "u [mm]"].map(String::from);
        assert_eq!(header(columns.into_iter()), ["u [mm]", "u [mm] (2)", "v", "u [mm] (3)"]);
    }

    /// The issue's checks (#841): a point's numbers are those of its own solve, and a failure at one point is reported
    /// while the rest complete.
    #[test]
    fn a_failed_point_is_a_row_and_the_others_match_their_own_solves() {
        let mut s = Session::default();
        couette(&mut s);
        let wall = |v: Value| json!({"domain": "Gap", "at": "y_max", "condition": {"type": "moving_wall", "velocity": [v, 0, 0]}});
        let dir = std::env::temp_dir().join(format!("fieldcraft-study-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("wall.csv");
        let study = json!({
            "parameter": "Wall speed",
            "values": [0.05, "3 kg", 0.1],
            "edits": [{"command": "model.fluid_domain.boundary", "params": wall(json!("$value"))}],
            "outputs": [{"name": "speed", "value": "/steps/0/summary/max_speed"}, {"name": "absent", "value": "/steps/0/nothing"}],
            "path": path,
        });
        let r = s.execute(RUN.id, &study).unwrap();
        let points = r["points"].as_array().unwrap();
        for (k, v) in [(0, 0.05), (2, 0.1)] {
            let mut own = s.clone();
            own.execute("model.fluid_domain.boundary", &wall(json!(v))).unwrap();
            let expected = own.execute("solve.run", &json!({})).unwrap()["steps"][0]["summary"].clone();
            assert_eq!(points[k]["outputs"]["speed"], expected["max_speed"], "{}", points[k]);
            assert_eq!(points[k]["status"], "completed");
            assert_eq!(points[k]["within_study_envelope"], expected["validity"]["within_study_envelope"]);
            assert!(points[k]["missing"]["absent"].as_str().unwrap().contains("not in the reply"));
        }
        assert_eq!((&points[1]["status"], &points[1]["failed_at"]), (&json!("failed"), &json!("model.fluid_domain.boundary")));
        assert!(points[1]["error"].as_str().is_some_and(|e| !e.is_empty()) && points[1]["outputs"]["speed"].is_null());
        let csv = std::fs::read_to_string(&path).unwrap();
        assert_eq!(json!(csv), r["csv"]);
        let lines: Vec<&str> = csv.lines().collect();
        assert_eq!((lines.len(), lines[0]), (4, "Wall speed,speed,absent,status,note"));
        assert!(lines[2].starts_with("3 kg,,,failed,"), "{csv}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_range_includes_both_ends() {
        let v = values(&json!({"range": {"from": 0.1, "to": 0.7, "count": 4}})).unwrap();
        assert_eq!((v.len(), &v[0], &v[3]), (4, &json!(0.1), &json!(0.7)));
        assert!((v[1].as_f64().unwrap() - 0.3).abs() < 1e-15);
    }

    #[test]
    fn a_study_that_cannot_run_is_refused_before_it_solves() {
        let mut s = Session::default();
        cantilever(&mut s);
        let mut refused = |change: &dyn Fn(&mut Value), what: &str| {
            let mut p = force_study(json!([1, 2]));
            change(&mut p);
            let e = s.execute(RUN.id, &p).unwrap_err().to_string();
            assert!(e.contains(what), "{what}: {e}");
        };
        // The table's own columns.
        refused(&|p| p["parameter"] = json!("status"), "column the table has of its own");
        refused(&|p| p["outputs"][0]["name"] = json!("note"), "name of its own");
        refused(&|p| p["values"] = json!([]), "values");
        refused(&|p| p["values"] = json!(vec![1; MAX_POINTS + 1]), "200");
        refused(&|p| p["values"] = json!([1, [2]]), "values/1");
        refused(&|p| p["range"] = json!({"from": 0, "to": 1, "count": 3}), "either");
        for count in [0_u64, 1, 1_000_000_000_000] {
            assert!(values(&json!({"range": {"from": 0, "to": 1, "count": count}})).is_err(), "{count}");
        }
        assert!(values(&json!({"range": {"from": -1e308, "to": 1e308, "count": 3}})).is_err() && values(&json!({})).is_err());
        refused(&|p| p["edits"] = json!([]), "edits");
        refused(&|p| p["edits"][0]["params"]["vector"] = json!([0, 0, 1]), "$value");
        for command in ["file.new", "study.run", "solve.run", "edit.undo", "nope", "results.contour", "model.units"] {
            refused(&|p| p["edits"][0]["command"] = json!(command), "edits/0/command");
        }
        refused(&|p| p["solve"]["command"] = json!("model.info"), "solve/command");
        refused(&|p| p["outputs"][1]["command"] = json!("file.new"), "outputs/1/command");
        refused(&|p| p["edits"][0]["params"]["vectr"] = json!([0, 0, 1]), "vectr");
        refused(&|p| p["solve"] = json!({"command": "solve.static", "params": {"stepp": "Load"}}), "stepp");
        refused(&|p| p["outputs"][1] = json!({"name": "a", "command": "model.info", "params": {"what": 1}, "value": "/rows"}), "what");
        refused(&|p| p["solve"] = json!({"command": "solve.fluid", "params": {"estimate": true}}), "estimate");
        refused(&|p| p["outputs"][1] = json!({"name": "a", "command": "results.export.csv", "params": {"path": "x.csv"}, "value": "/rows"}), "file");
        refused(&|p| p["outputs"][1] = json!({"name": "a", "command": "results.animate", "params": {"on": "yes"}, "value": "/view"}), "`on`");
        refused(&|p| p["outputs"][1]["name"] = json!("deflection"), "outputs/1/name");
        refused(&|p| p["outputs"][0]["value"] = json!("max_displacement"), "JSON pointer");
        assert_eq!(s.solved_steps().count(), 0);
    }
}
